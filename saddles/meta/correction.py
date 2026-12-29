# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Correct a coarse meta-GGA response using observed target residual changes.

We transport the occupied and virtual frames along each orbital rotation.
All history matrices use these frames. The tangent preconditioner alone
uses semicanonical axes. Only full fine-grid measurements can accept a step.
"""

from time import perf_counter, process_time
import numpy as np
from pyscf import scf, lib
from solve import evaluate, solve, CONTROLS, TOL
from fifth import global_factor, TauGrid, Start, Response, joint
from common import check, rks
from validate import room
from routes import good, original
from linear import rotate, semicanonical, cg

TRIALS = ("long", "history", "split", "frozen", "double")
ALL = (*CONTROLS, *TRIALS)


def project(history, rhs):
    if not history:
        return np.zeros_like(rhs), rhs, 0
    S, Y = zip(*history)
    Y = np.column_stack([z.ravel() for z in Y])
    norm = np.linalg.norm(Y, axis=0)
    if np.min(norm) <= 1e-14:
        return np.zeros_like(rhs), rhs, 0
    c, _, rank, _ = np.linalg.lstsq(Y / norm, rhs.ravel(), rcond=1e-7)
    alpha = c / norm
    x = sum(v * t for v, t in zip(S, alpha, strict=True))
    left = rhs - (Y @ alpha).reshape(rhs.shape)
    if np.linalg.norm(x) > 30 * np.linalg.norm(rhs):
        return np.zeros_like(rhs), rhs, 0
    return -x, left, int(rank)


def unpack64(mf):
    b = mf.with_df._cderi
    n = mf.mol.nao
    if n * n * len(b) * 8 > 384e6:
        raise MemoryError("FP64 comparison exceeds the cache limit")
    ans = np.empty((n, len(b), n))
    for u in range(0, len(b), 48):
        ans[:, u : u + 48, :] = lib.unpack_tril(b[u : u + 48]).transpose(1, 0, 2)
    return ans.reshape(n * len(b), n)


def correct(mf, C, V, h, grid, aux, trace, scheme):
    use_history = scheme != "long"
    fixed = scheme == "frozen"
    S = mf.get_ovlp()
    op = None
    recent = []
    cache = unpack64(mf) if scheme == "double" else aux.cache.b
    E, F, G, r, g = evaluate(mf, C, V, h, False, trace)
    prev_r = r
    for j in range(8):
        if good(r, g, E):
            return E, F, G, C, V
        if g <= 0 or not r < 0.2:
            raise ArithmeticError("outside correction domain")
        room()
        t = perf_counter()
        rhs = V.T @ F @ C
        dx, rem, rank = project(recent, rhs)
        first = op is None or not fixed
        if first:
            op = None
            c, v, den, _ = semicanonical(C, V, F)
            oc = C.T @ S @ c
            ov = V.T @ S @ v
            dtype = np.float64 if scheme == "double" else np.float32
            op = Response(grid, cache, c, v, den, dtype=dtype)
            op.jk = op.xc = op.mb = None
        op.calls = 0
        before = float(2 * np.linalg.norm(rem))
        goal = max(1.5e-7, min(1e-5, 0.001 * before))
        if before > goal:
            dc, stats, _ = cg(op, ov.T @ rem @ oc, goal=goal, maximum=16)
            dx += ov @ dc @ oc.T
            working = stats["residuals"]
        else:
            working = [before]
        if not np.isfinite(dx).all() or np.linalg.norm(dx) > 0.2:
            raise ArithmeticError("unstable rotation")
        C, V = rotate(C, V, dx)
        # Forecast the last target evaluation from contraction on the previous
        # accepted correction. A premature gradient is discarded and charged.
        fuse = bool(
            scheme != "split" and j and r * max(0.005, r / prev_r) <= 0.65 * TOL
        )
        trace.append(
            dict(
                stage="update",
                s=perf_counter() - t,
                history=rank,
                working=working,
                new_response=first,
                calls=op.calls,
                step=float(np.linalg.norm(dx)),
            )
        )
        prev_r = r
        E, F, G, r, g = evaluate(mf, C, V, h, fuse, trace)
        if r > 0.95 * prev_r:
            recent = []
            op = None
        elif use_history:
            recent.append((dx, V.T @ F @ C - rhs))
            recent = recent[-5:]
    if not good(r, g, E):
        raise ArithmeticError("fine-grid residual or gap")
    return E, F, G, C, V


def run(mol, xc, scheme, level=3):
    if scheme in (*CONTROLS, "ref"):
        return solve(mol, xc, scheme, level)
    if scheme not in TRIALS:
        raise ValueError("method")
    room()
    wall, cpu = perf_counter(), process_time()
    seed = scf.hf.init_guess_by_minao(mol)
    mf = rks(mol, xc, level)
    global_factor(mf)
    h = mf.get_hcore()
    G = fallback = None
    trace = []
    try:
        t = perf_counter()
        grid = TauGrid(mf)
        cheap = Start(mf, grid)
        C, V, ok, n = cheap.run(seed)
        trace.append(
            dict(
                stage="start",
                s=perf_counter() - t,
                iterations=n,
                converged=ok,
                grid_MB=grid.mb,
                cache_MB=cheap.cache.mb,
                updates=dict(cheap.cache.counts),
                **cheap.hstats,
            )
        )
        if not ok:
            raise ArithmeticError("coarse solution")
        E, F, G, C, V = correct(mf, C, V, h, grid, cheap, trace, scheme)
    except (ArithmeticError, np.linalg.LinAlgError) as exc:
        fallback = str(exc)
        mf = rks(mol, xc, level)
        E, F, C, V = original(mf, seed, TOL, trace, "fallback")
    r, g = check(F, C, V)
    if not good(r, g, E):
        raise ArithmeticError("fine-grid acceptance failed")
    if G is None:
        t = perf_counter()
        _, _, G, stats = joint(mf, C, h, F)
        trace.append(dict(stage="gradient", s=perf_counter() - t, **stats))
    assert np.all(np.isfinite(G))
    return dict(
        method=scheme,
        xc=xc,
        level=level,
        n=mol.nao,
        energy=float(E),
        gradient=G.tolist(),
        residual=r,
        gap=g,
        fallback=fallback,
        trace=trace,
        wall_s=perf_counter() - wall,
        cpu_s=process_time() - cpu,
    )
