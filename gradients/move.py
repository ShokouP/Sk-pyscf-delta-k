"""CPU experiment M. Correct the predicted orbitals before rebuilding a coarse SCF.
The six routes share the entire first point. No reference data enter this module.
"""

from __future__ import annotations

from time import perf_counter, process_time
from types import SimpleNamespace
import numpy as np
import scipy.linalg as la
from scipy.optimize import minimize
from pyscf import dft
from common import setup, rks, check
from routes import execute, evaluate, grade, original, good, soscf, TOL
from linear import Grid, Cheap, Tangent, cg, rotate, trial_density, semicanonical

METHODS = ("native", "delta", "ciah", "restart", "past", "direct")
STOP = 3.0e-5


def initial(key):
    mol, xc, level = setup(key)
    p = mol.atom_coords()
    if key == "water":
        p[1:, 1] *= 1.08
        p[1:, 2] *= 1.04
    elif key == "form-b3":
        p[1, 2] *= 1.05
        p[2:, 0] *= 1.04
        p[2:, 2] *= 0.95
    else:
        raise ValueError(key)
    return mol, xc, level, p


def root_pair(S):
    s, u = la.eigh(S)
    if np.min(s) <= 1.0e-9:
        raise ArithmeticError("Dependent basis")
    return (u * np.sqrt(s)) @ u.T, (u / np.sqrt(s)) @ u.T


def predict(history, h, inv, last_only):
    """A local G-Ext variant. Use differences to the last AO core Hamiltonian.
    All occupied frames are represented in their respective Loewdin coordinates.
    """
    H0, C0, V0, p0 = history[-1]
    info = dict(n=len(history), kind="last", step=0.0, weight=0.0, defect=None)
    C, V = C0, V0
    if not last_only and len(history) > 1:
        hist = history[:-1]
        B = np.column_stack([(old - H0).ravel() for old, *rest in hist])
        b = (h - H0).ravel()
        U, s, W = la.svd(B, full_matrices=False)
        z = W.T @ ((s / (s * s + 1.0e-14)) * (U.T @ b))
        info.update(
            weight=la.norm(z, 1), defect=la.norm(B @ z - b) / max(1.0e-18, la.norm(b))
        )
        if info["weight"] <= 5.0:
            tangent = np.zeros((V0.shape[1], C0.shape[1]))
            for a, (_, X, _, _) in zip(z, hist, strict=True):
                P = C0.T @ X
                if la.svdvals(P)[-1] < 0.75:
                    info["kind"] = "last_angle"
                    break
                Z = la.solve(P.T, (V0.T @ X).T).T
                w, d, vt = la.svd(Z, full_matrices=False)
                tangent += a * (w * np.arctan(d)) @ vt
            else:
                mag = la.norm(tangent)
                if mag <= 0.25:
                    C, V = rotate(C0, V0, tangent)
                    info.update(kind="grassmann", step=mag)
                else:
                    info["kind"] = "last_norm"
        else:
            info["kind"] = "last_weight"
    return inv @ C, inv @ V, info


def solve_warm(mf, h, C, V, tag):
    trace = []
    fb = None
    G = None
    if tag == "ciah":
        # Supply the previous orbitals directly to the installed second-order solver.
        grid = dft.gen_grid.Grids(mf.mol)
        grid.level = 0
        grid.build(with_non0tab=True)
        E, F, C, V = soscf(mf, C, V, SimpleNamespace(native=grid), h, trace)
        if not good(*check(F, C, V), E):
            fb = "ciah_residual"
    else:
        assert tag in ("direct", "past")
        E, F, G, r, g = evaluate(mf, C, V, h, False, trace)
        cg_grid = None
        for i in range(3):
            if good(r, g, E):
                break
            if g <= 0 or r > 0.2:
                fb = "poor_prediction"
                break
            t = perf_counter()
            if cg_grid is None:
                cg_grid = Grid(mf)
                cheap = Cheap(mf, cg_grid)
            C, V, den, rhs = semicanonical(C, V, F)
            try:
                action = Tangent(cg_grid, cheap.cache.b, C, V, den)
                x, meta, _ = cg(action, rhs)
                del action
            except ArithmeticError:
                fb = "nonpositive_curvature"
                break
            if not np.isfinite(x).all() or la.norm(x) > 0.18:
                fb = "large_step"
                break
            C, V = rotate(C, V, x)
            trace.append(dict(stage="response", s=perf_counter() - t, **meta))
            E, F, G, r, g = evaluate(mf, C, V, h, i == 2 or r <= 8.0e-5, trace)
        if not good(r, g, E):
            fb = fb or "residual"
    if fb:
        G = None
        E, F, C, V = original(mf, trial_density(C), TOL, trace, "fallback")
    q, gap = check(F, C, V)
    if not good(q, gap, E):
        raise ArithmeticError((q, gap, E))
    if G is None:
        G = grade(mf, C, V, F, E, h, True, trace)
    if not np.isfinite(G).all():
        raise ArithmeticError("Gradient")
    return dict(
        C=C,
        V=V,
        E=E,
        G=G,
        trace=trace,
        grad=q,
        gap=gap,
        fallback=fb,
        fine_calls=sum(item.get("fine_calls", 0) for item in trace),
    )


def optimize(key, tag):
    assert tag in METHODS
    wall = perf_counter()
    cpu = process_time()
    model, xc, level, p = initial(key)
    hist = []
    rows = []

    def evaluate_xy(flat):
        t = perf_counter()
        xy = flat.reshape(p.shape).copy()
        mol = model.set_geom_(xy, unit="Bohr", inplace=False)
        if np.max(abs(mol.atom_coords() - xy)) > 1e-12:
            raise ValueError("Wrong length unit")
        mf = rks(mol, xc, level)
        S = mf.get_ovlp()
        A, inv = root_pair(S)
        h = mf.get_hcore()
        if not hist:
            v = execute(mol, xc, level, "response+joint", keep=True)
            desc = dict(n=0, kind="initial")
        else:
            C, V, desc = predict(hist, h, inv, tag == "past")
            desc["displacement"] = la.norm(hist[-1][-1] - xy)
            W = np.hstack((C, V))
            desc["orthogonality"] = abs(W.T @ S @ W - np.eye(S.shape[0])).max()
            if desc["orthogonality"] > 1.0e-9:
                raise ArithmeticError("orthogonality")
            if tag in ("native", "delta", "restart"):
                rt = {
                    "native": "native+pull",
                    "delta": "delta+pull",
                    "restart": "response+joint",
                }[tag]
                v = execute(mol, xc, level, rt, seed=trial_density(C), keep=True)
            else:
                v = solve_warm(mf, h, C, V, tag)
        hist.append((h, A @ v.pop("C"), A @ v.pop("V"), xy))
        if len(hist) > 7:
            del hist[0]
        v.pop("F", None)
        rows.append(dict(point=xy, guess=desc, elapsed=perf_counter() - t, **v))
        return v["E"], v["G"].ravel().copy()

    try:
        sol = minimize(
            evaluate_xy,
            p.ravel().copy(),
            jac=True,
            method="BFGS",
            options=dict(maxiter=30, gtol=STOP, norm=np.inf),
        )
        q = sol.x.reshape(p.shape)
        j = next(
            i for i in reversed(range(len(rows))) if np.array_equal(rows[i]["point"], q)
        )
        assert sol.nfev == len(rows) and float(rows[j]["E"]) == float(sol.fun)
        end = abs(rows[j]["G"]).max()
        extra = dict(
            status="complete",
            success=bool(sol.success and end <= STOP),
            message=str(sol.message),
            nit=sol.nit,
            stop_g=end,
            index=j,
        )
    except Exception as ex:
        import traceback

        extra = dict(
            status="error",
            success=False,
            message=repr(ex),
            stack=traceback.format_exc(),
        )
    return dict(
        method=tag,
        wall=perf_counter() - wall,
        process=process_time() - cpu,
        records=rows,
        nfev=len(rows),
        **extra,
    )
