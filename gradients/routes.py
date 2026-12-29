"""Energy + analytic gradient routes with common RKS state and acceptance."""

from __future__ import annotations
from types import SimpleNamespace, FunctionType
from time import perf_counter as now
import numpy as np
import scipy.linalg as la
from pyscf import dft, scf, lib
from deltak import solve as v1_solve
from common import check, rks, split, exact
from linear import Grid, Cheap, Tangent, cg, rotate, trial_density, semicanonical
from terminal import projected, stationary

TOL = 1.0e-6
ETOL = 1.0e-8
GTOL = 1.0e-6


def good(r, gap, e, tol=TOL):
    return np.isfinite([r, gap, e]).all() and r <= tol and gap > 0


def original(mf, seed, tol, trace, suffix="fine"):
    """Track, and reuse, the last native potential instead of re-evaluating."""
    mf.conv_tol_grad = tol
    mf.conv_tol = max(2.0e-12, min(1.0e-9, 10.0 * tol**2))
    orig = mf.get_veff
    old = vars(mf).get("get_veff")
    call = {}

    def get(*a, **kw):
        v = orig(*a, **kw)
        dm = a[1] if len(a) > 1 else kw["dm"]
        call["d"] = np.asarray(dm)
        call["v"] = np.asarray(v)
        call["calls"] = call.get("calls", 0) + 1
        return v

    mf.get_veff = get
    t = now()
    try:
        mf.kernel(dm0=seed)
    finally:
        if old is None:
            del mf.get_veff
        else:
            mf.get_veff = old
    o, v = split(mf.mo_coeff, mf.mo_occ)
    assert np.max(np.abs(2.0 * o @ o.T - call["d"])) < 1.0e-10
    F = mf.get_hcore() + call["v"]
    r, g = check(F, o, v)
    trace.append(
        dict(
            stage=suffix,
            s=now() - t,
            e=mf.e_tot,
            grad=r,
            gap=g,
            iterations=int(mf.cycles),
            accepted_native=bool(mf.converged),
            fine_calls=call["calls"],
        )
    )
    if not good(r, g, mf.e_tot, tol):
        raise ArithmeticError((r, g, mf.e_tot))
    return mf.e_tot, F, o, v


def baseline_v1(mol, xc, level, seed, mode, trace, target="df"):
    """Unchanged solver code. Observe the final density, potential and orbitals.
    Retains the fine-grid PySCF instance at return, just for nuclear gradients."""
    calls = {}

    def observe(mf):
        orig = mf.get_veff

        def potential(*a, **kw):
            V = orig(*a, **kw)
            if mf.grids.level == level:
                calls["mf"] = mf
                calls["d"] = np.asarray(a[1] if len(a) > 1 else kw["dm"])
                calls["v"] = np.asarray(V)
            return V

        mf.get_veff = potential
        return mf

    def rks_factory(*a, **kw):
        mf = dft.RKS(*a, **kw)

        def attach(**params):
            obj = mf.density_fit(**params)
            return observe(obj) if target == "df" else obj

        if calls.get("created"):
            return observe(mf)
        calls["created"] = True
        return SimpleNamespace(density_fit=attach)

    glob = dict(v1_solve.__globals__)
    glob["dft"] = SimpleNamespace(RKS=rks_factory, gen_grid=dft.gen_grid)
    func = FunctionType(
        v1_solve.__code__,
        glob,
        v1_solve.__name__,
        v1_solve.__defaults__,
        v1_solve.__closure__,
    )
    func.__kwdefaults__ = v1_solve.__kwdefaults__
    info, dm = func(
        mol,
        xc,
        method=mode,
        level=level,
        target=target,
        grad=TOL,
        dm0=seed,
        memory=1200,
        cap_mb=384,
    )
    mf = calls["mf"]
    assert np.max(np.abs(dm - calls["d"])) < 1.0e-10
    F = mf.get_hcore() + calls["v"]
    o, v = split(mf.mo_coeff, mf.mo_occ)
    assert np.max(np.abs(2.0 * o @ o.T - dm)) < 1.0e-10
    r, g = check(F, o, v)
    assert abs(r - info["grad"]) < 1.0e-10 and good(r, g, info["energy"])
    trace.append(
        dict(
            stage="v1",
            iterations=sum(s["cycles"] for s in info["stages"]),
            fine_calls=info["fine_calls"],
            coarse_calls=info["coarse_calls"],
            s=info["seconds"],
            grad=r,
            gap=g,
            e=info["energy"],
            accepted=info["accepted"],
            cache_MB=info.get("cache_MB"),
            disabled=info["disabled_reason"],
            path=info["stages"],
        )
    )
    return mf, info["energy"], F, o, v


def evaluate(mf, C, V, h, use_fusion, trace):
    t = now()
    G = None
    stats = {}
    if use_fusion:
        E, F, G, stats = projected(mf, C, h)
    else:
        E, F = exact(mf, C, h)
    r, g = check(F, C, V)
    trace.append(
        dict(
            stage="joint" if use_fusion else "anchor",
            s=now() - t,
            e=E,
            grad=r,
            gap=g,
            passed=bool(good(r, g, E)),
            fine_calls=1,
            **stats,
        )
    )
    return E, F, G, r, g


def grade(mf, C, V, F, E, h, fast, trace):
    t = now()
    if fast:
        energy, _, G, stats = projected(mf, C, h, F)
        if abs(energy - E) > 1.0e-8:
            raise ArithmeticError("independent energy mismatch in gradient")
    else:
        G = stationary(mf, C, V, F)
        stats = {}
    trace.append(
        dict(stage="new_force" if fast else "native_force", s=now() - t, **stats)
    )
    return G


def soscf(mf, C, V, grid, h, trace):
    t = now()
    mf.set_second_grids(grid.native)
    solver = mf.newton()
    solver.conv_tol = 1.0e-11
    solver.conv_tol_grad = TOL
    solver.max_cycle = 25
    solver.canonicalization = False
    calls = {}
    original = mf.get_veff

    def tap(*a, **kw):
        value = original(*a, **kw)
        calls["d"] = np.asarray(a[1] if len(a) > 1 else kw["dm"])
        calls["v"] = np.asarray(value)
        calls["count"] = calls.get("count", 0) + 1
        return value

    mf.get_veff = tap
    try:
        solver.kernel(
            np.hstack((C, V)), np.r_[np.full(C.shape[1], 2.0), np.zeros(V.shape[1])]
        )
    finally:
        del mf.get_veff
    C, V = split(solver.mo_coeff, solver.mo_occ)
    d = trial_density(C)
    # Some versions end on a trial. The Fock must correspond to the returned state.
    matched = "d" in calls and np.max(np.abs(calls["d"] - d)) < 1.0e-13
    if matched:
        F = h + calls["v"]
        E = solver.e_tot
    else:
        E, F = exact(mf, C, h)
    r, g = check(F, C, V)
    trace.append(
        dict(
            stage="ciah",
            s=now() - t,
            e=E,
            grad=r,
            gap=g,
            solver_ok=bool(solver.converged),
            fine_calls=calls.get("count", 0) + int(not matched),
            reused=matched,
        )
    )
    return E, F, C, V


def execute(mol, xc, level, route, seed=None, keep=False):
    start = now()
    trace = []
    if seed is None:
        seed = scf.hf.init_guess_by_minao(mol)
    G = None
    fallback = None
    fast = route.endswith("+pull") or route.endswith("+joint")
    scheme = route.split("+")[0]
    tol = 3.0e-9 if scheme == "ref" else TOL
    if scheme in ("grid", "delta", "mixed"):
        mf, E, F, C, V = baseline_v1(mol, xc, level, seed, scheme, trace)
        if trace[-1]["accepted"] == "fallback":
            fallback = "v1"
        h = mf.get_hcore() if fast else None
    else:
        mf = rks(mol, xc, level)
        h = mf.get_hcore()
        if scheme in ("ref", "native"):
            E, F, C, V = original(mf, seed, tol, trace)
        else:
            t = now()
            grid = Grid(mf)
            cheap = Cheap(mf, grid)
            response64 = None
            C, V, ok, nit = cheap.run(seed)
            trace.append(
                dict(
                    stage="start",
                    s=now() - t,
                    iterations=nit,
                    converged=ok,
                    cache_MB=cheap.cache.mb,
                    grid_MB=grid.mb,
                    updates=dict(cheap.cache.counts),
                    **cheap.hstats,
                )
            )
            coarse_d = trial_density(C)
            if not ok:
                fallback = "coarse_unconverged"
            elif scheme == "restart":
                E, F, C, V = original(mf, coarse_d, TOL, trace, "restart")
            elif scheme == "ciah":
                E, F, C, V = soscf(mf, C, V, grid, h, trace)
                if not good(*check(F, C, V), E):
                    fallback = "ciah_residual"
            else:
                E, F, G, r, g = evaluate(mf, C, V, h, False, trace)
                for j in range(2):
                    if good(r, g, E):
                        break
                    if g <= 0 or r > 0.2:
                        fallback = "bad_anchor"
                        break
                    t = now()
                    if scheme == "diag":
                        _, U = mf.eig(F, mf.get_ovlp())
                        C, V = split(U, mf.mo_occ)
                        trace.append(dict(stage="diag", s=now() - t))
                    elif scheme == "match":
                        # Match the target functional by a first-order change at
                        # the current point. Full DF used on fine anchors.
                        d = trial_density(C)
                        ex, vc = grid.gga(d)
                        J, K = mf.get_jk(mol, d, 1, True, True)
                        cheap.cache.anchor(d, K)
                        shift = F - h - (J - 0.5 * cheap.hyb * K + vc)
                        C, V, ok, nit = cheap.run(d, g=1.5e-7, shift=shift, tail=8.0e-5)
                        trace.append(
                            dict(
                                stage="match", s=now() - t, iterations=nit, converged=ok
                            )
                        )
                        if not ok:
                            fallback = "failed_match"
                            break
                    elif scheme in ("response", "response64"):
                        C, V, den, rhs = semicanonical(C, V, F)
                        try:
                            if scheme == "response64":
                                if response64 is None:
                                    n = mol.nao
                                    b = mf.with_df._cderi
                                    response64 = np.empty((n, len(b), n), dtype=float)
                                    for u in range(0, len(b), 48):
                                        response64[:, u : u + 48, :] = lib.unpack_tril(
                                            b[u : u + 48]
                                        ).transpose(1, 0, 2)
                                    response64 = response64.reshape(-1, n)
                                action = Tangent(
                                    grid, response64, C, V, den, np.float64
                                )
                            else:
                                action = Tangent(grid, cheap.cache.b, C, V, den)
                            x, info, _ = cg(action, rhs)
                            del action
                        except ArithmeticError:
                            fallback = "nonpositive_curvature"
                            break
                        if not np.isfinite(x).all() or la.norm(x) > 0.12:
                            fallback = "large_step"
                            break
                        C, V = rotate(C, V, x)
                        trace.append(dict(stage="response", s=now() - t, **info))
                    else:
                        raise ValueError(scheme)
                    together = route.endswith("+joint") and (j == 1 or r <= 8.0e-5)
                    E, F, G, r, g = evaluate(mf, C, V, h, together, trace)
                    if scheme == "diag":
                        break
                if not good(r, g, E):
                    fallback = fallback or (
                        "diag_restarted" if scheme == "diag" else "residual"
                    )
            if fallback:
                G = None
                E, F, C, V = original(
                    mf, trial_density(C) if ok else seed, TOL, trace, "fallback"
                )
    r, gap = check(F, C, V)
    if not good(r, gap, E, tol):
        raise ArithmeticError((route, r, gap, E))
    if G is None:
        G = grade(mf, C, V, F, E, h, fast, trace)
    elapsed = now() - start
    assert np.isfinite(G).all()
    row = dict(
        route=route,
        s=elapsed,
        E=E,
        G=G,
        grad=r,
        gap=gap,
        trace=trace,
        fine_calls=sum(z.get("fine_calls", 0) for z in trace),
        fallback=fallback,
        translation=float(la.norm(G.sum(axis=0))),
    )
    if keep:
        row.update(C=C, V=V, F=F)
    return row
