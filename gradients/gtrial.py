"""Can two fine Focks suffice? Fresh state per trial, true final recheck."""

from time import perf_counter as now
import os, sys, gc
import numpy as np
from pyscf import scf
import psutil
from common import setup, rks, meta, environment, check, split, write, OUT
from linear import Grid, Cheap, semicanonical, Tangent, cg, rotate, trial_density
from routes import original, good, evaluate, TOL, grade, execute as regular
import bench


def correction(C, V, F, cheap, trace, stage="response"):
    t = now()
    C, V, den, rhs = semicanonical(C, V, F)
    if den.min() <= 0 or 2 * np.linalg.norm(rhs) > 0.2:
        raise ArithmeticError("bad_anchor")
    op = Tangent(cheap.grid, cheap.cache.b, C, V, den)
    x, info, _ = cg(op, rhs)
    if not np.isfinite(x).all() or np.linalg.norm(x) > 0.12:
        raise ArithmeticError("large_step")
    C, V = rotate(C, V, x)
    trace.append(dict(stage=stage, s=now() - t, **info))
    return C, V


def shifted(mf, C, W, F, grid, trace):
    t = now()
    d0 = trial_density(C)
    d1 = trial_density(W)
    J, K = mf.get_jk(mf.mol, np.asarray(d1) - np.asarray(d0), 1, True, True)
    hyb = mf._numint.rsh_and_hybrid_coeff(mf.xc, spin=0)[2]
    model = F + (J - 0.5 * hyb * K) + (grid.gga(d1)[1] - grid.gga(d0)[1])
    trace.append(dict(stage="frozen_difference", s=now() - t, level=grid.native.level))
    return model


def execute(mol, xc, level, route, seed=None, keep=False, probe=False):
    style = route.split("+")[0]
    if style in ("response", "ciah", "delta", "ref", "grid", "native"):
        return regular(mol, xc, level, route, seed, keep)
    if style not in ("once", "diag1", "pre", "fixed0", "fixed1"):
        raise ValueError(style)
    if level <= 1 and style in ("pre", "fixed1"):
        raise ValueError("Need a finer target")
    start = now()
    trace = []
    if seed is None:
        seed = scf.hf.init_guess_by_minao(mol)
    mf = rks(mol, xc, level)
    h = mf.get_hcore()
    t = now()
    grid = Grid(mf)
    cheap = Cheap(mf, grid)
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
    G = None
    fallback = None
    try:
        if not ok:
            raise ArithmeticError("coarse_unconverged")
        if style in ("pre", "fixed1"):
            t = now()
            mid = Grid(mf, 1)
            trace.append(dict(stage="medium_setup", s=now() - t, grid_MB=mid.mb))
        if style == "pre":
            t = now()
            d0 = trial_density(C)
            J, K = mf.get_jk(mol, d0, 1, True, True)
            fmid = h + mid.gga(d0)[1] + J - 0.5 * cheap.hyb * K
            trace.append(dict(stage="medium", s=now() - t, grad=check(fmid, C, V)[0]))
            C, V = correction(C, V, fmid, cheap, trace, "medium_step")
            del mid
        E, F, _, r, g = evaluate(mf, C, V, h, False, trace)
        if not good(r, g, E):
            if style == "diag1":
                t = now()
                _, U = mf.eig(F, mf.get_ovlp())
                C, V = split(U, mf.mo_occ)
                trace.append(dict(stage="diag", s=now() - t))
            else:
                C0 = C
                C, V = correction(C, V, F, cheap, trace)
                if style in ("fixed0", "fixed1"):
                    approx = shifted(
                        mf, C0, C, F, grid if style == "fixed0" else mid, trace
                    )
                    if style == "fixed1":
                        del mid
                    C, V = correction(C, V, approx, cheap, trace, "frozen_step")
            E, F, G, r, g = evaluate(mf, C, V, h, not probe, trace)
        if probe:
            return dict(
                route=route, grad=r, gap=g, E=E, passed=bool(good(r, g, E)), trace=trace
            )
        if not good(r, g, E):
            # Failure pays for the joint check, no second Fock on the same point.
            C, V = correction(C, V, F, cheap, trace, "repair")
            E, F, G, r, g = evaluate(mf, C, V, h, True, trace)
            if not good(r, g, E):
                raise ArithmeticError("residual")
    except ArithmeticError as ex:
        if probe:
            return dict(route=route, error=str(ex), passed=False, trace=trace)
        fallback = str(ex)
        E, F, C, V = original(
            mf, trial_density(C) if ok else seed, TOL, trace, "fallback"
        )
        G = None
    if G is None:
        G = grade(mf, C, V, F, E, h, True, trace)
    r, gap = check(F, C, V)
    if not good(r, gap, E) or not np.isfinite(G).all():
        raise ArithmeticError("final check")
    ans = dict(
        route=route,
        s=now() - start,
        E=E,
        G=G,
        grad=r,
        gap=gap,
        trace=trace,
        fine_calls=sum(t.get("fine_calls", 0) for t in trace),
        fallback=fallback,
        translation=np.linalg.norm(G.sum(axis=0)),
    )
    if keep:
        ans.update(C=C, V=V, F=F)
    return ans


def probe(key):
    path = "grid-probe-" + key + ".json"
    if (OUT / path).is_file():
        raise FileExistsError(path)
    before = bench.guard()
    mol, xc, level = setup(key)
    rows = []
    for style in ["diag1", "once", "fixed0"] + (
        [] if level <= 1 else ["fixed1", "pre"]
    ):
        gc.collect()
        v = execute(mol, xc, level, style, probe=True)
        rows.append(v)
        print(key, style, v.get("grad"), v["passed"], flush=True)
    write(
        path,
        dict(
            model=meta(key),
            before=before,
            environment=environment("linear.py", "routes.py", "gtrial.py"),
            rows=rows,
        ),
    )


if __name__ == "__main__":
    core = int(os.environ.get("SK_CORE", "-1"))
    if core >= 0:
        psutil.Process().cpu_affinity([core])
    if sys.argv[1] == "probe":
        for key in sys.argv[2:]:
            probe(key)
    else:
        tags = sys.argv[1].split(",")
        orig = bench.environment
        bench.environment = lambda *files: orig(*files, "gtrial.py")
        bench.execute = execute
        bench.PANELS["middle"] = [tag + "+joint" for tag in tags]
        for key in sys.argv[2:]:
            bench.run(key, "middle", 3)
