# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Matched hybrid meta-GGA solvers for energy plus a moving-grid gradient."""

from time import perf_counter, process_time
import numpy as np
from fifth import Start, TauGrid, Response, global_factor, joint
from validate import room
from common import rks, check, exact
from linear import trial_density, rotate, semicanonical, cg
from terminal import stationary
from routes import original, soscf, good, TOL
from pyscf import scf

CONTROLS = ("native", "native-fast", "grid", "restart", "ciah")
METHODS = (*CONTROLS, "separate", "joint")
LIMITS = {"energy_error": 1e-8, "gradient_error": 1e-6, "residual": 1e-6}


def evaluate(mf, C, V, h, fuse, trace):
    t = perf_counter()
    stats = {}
    if fuse:
        E, F, G, stats = joint(mf, C, h)
    else:
        E, F = exact(mf, C, h)
        G = None
    r, g = check(F, C, V)
    trace.append(
        dict(
            stage="fused" if fuse else "target",
            s=perf_counter() - t,
            e=E,
            grad=r,
            gap=g,
            **stats,
        )
    )
    return E, F, G, r, g


def tangent(mf, C, V, h, grid, aux, trace, fuse):
    E, F, G, r, g = evaluate(mf, C, V, h, False, trace)
    for _ in range(3):
        if good(r, g, E):
            break
        if not g > 0 or not r < 0.2:
            raise ArithmeticError("outside local step region")
        room()
        t = perf_counter()
        C, V, den, rhs = semicanonical(C, V, F)
        op = Response(grid, aux.cache.b, C, V, den)
        # Only the joint duration and CG residuals are used. The sibling
        # loop also accepts these optional instrumentation fields.
        op.jk = op.xc = op.mb = None
        dx, stats, _ = cg(op, rhs, goal=1.5e-7, maximum=14)
        del op
        if not np.isfinite(dx).all() or np.linalg.norm(dx) > 0.2:
            raise ArithmeticError("unstable rotation")
        C, V = rotate(C, V, dx)
        trace.append(
            dict(
                stage="response32",
                s=perf_counter() - t,
                iterations=stats["iterations"],
                residuals=stats["residuals"],
                step=stats["step_norm"],
            )
        )
        E, F, G, r, g = evaluate(mf, C, V, h, fuse and r < 4e-5, trace)
    if not good(r, g, E):
        raise ArithmeticError("fine residual or gap")
    return E, F, G, C, V


def solve(mol, fun, scheme, level=3, seed=None, keep=False):
    if scheme not in (*METHODS, "ref"):
        raise ValueError("Unknown route")
    room()
    wall, cpu = perf_counter(), process_time()
    trace = []
    if seed is None:
        seed = scf.hf.init_guess_by_minao(mol)
    mf = rks(mol, fun, level)
    global_factor(mf)
    h = mf.get_hcore()
    G = fallback = None
    tol = 3e-9 if scheme == "ref" else TOL
    if scheme in ("native", "native-fast", "ref"):
        E, F, C, V = original(mf, seed, tol, trace)
    else:
        try:
            t = perf_counter()
            grid = TauGrid(mf)
            cheap = Start(mf, grid, mode="native" if scheme == "grid" else "delta")
            C, V, ok, n = cheap.run(seed)
            trace.append(
                dict(
                    stage="start",
                    s=perf_counter() - t,
                    iterations=n,
                    converged=ok,
                    cache_MB=cheap.cache.mb if cheap.cache else 0,
                    updates=dict(cheap.cache.counts) if cheap.cache else {},
                    **cheap.hstats,
                )
            )
            if not ok:
                raise ArithmeticError("unconverged coarse solution")
            if scheme in ("grid", "restart"):
                E, F, C, V = original(mf, trial_density(C), tol, trace, "restart")
            elif scheme == "ciah":
                E, F, C, V = soscf(mf, C, V, grid, h, trace)
                if not good(*check(F, C, V), E, tol):
                    raise ArithmeticError("CIAH residual or gap")
            else:
                E, F, G, C, V = tangent(
                    mf, C, V, h, grid, cheap, trace, scheme == "joint"
                )
        except (ArithmeticError, np.linalg.LinAlgError) as err:
            fallback = str(err)
            mf = rks(mol, fun, level)
            E, F, C, V = original(mf, seed, tol, trace, "fallback")
            G = None
    r, g = check(F, C, V)
    if not good(r, g, E, tol):
        raise ArithmeticError("full target acceptance failed")
    if G is None:
        t = perf_counter()
        if scheme in ("native", "ref"):
            G = stationary(mf, C, V, F)
            trace.append(dict(stage="native_gradient", s=perf_counter() - t))
        else:
            _, _, G, stats = joint(mf, C, h, F)
            trace.append(dict(stage="gradient", s=perf_counter() - t, **stats))
    assert np.all(np.isfinite(G))
    out = dict(
        method=scheme,
        xc=fun,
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
    if keep:
        return out, trial_density(C)
    return out


def errors(row, ref):
    out = dict(
        energy_error=abs(row["energy"] - ref["energy"]),
        gradient_error=float(
            np.max(np.abs(np.array(row["gradient"]) - ref["gradient"]))
        ),
        residual=row["residual"],
    )
    out["passed"] = bool(row["gap"] > 0 and all(out[k] <= v for k, v in LIMITS.items()))
    return out
