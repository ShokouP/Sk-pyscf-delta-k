"""M2. Use the preceding target XC integration defect as an external potential
in this geometry's coarse SCF. All energies, residuals and derivatives at
acceptance are newly constructed in the current geometry.
"""

from __future__ import annotations
from time import perf_counter as now, process_time
from math import sqrt
import scipy.linalg as la
from scipy.optimize import minimize
import numpy as np
from pyscf import gto, scf
from common import rks, check
from terminal import fused_xc, df_jk, one_electron
from routes import good, original, TOL, grade, evaluate, execute
from move import initial, root_pair, predict, STOP
from linear import Cheap, Grid, trial_density
from gtrial import correction, execute as mid_run

METHODS = ("restart", "fixed1", "pre", "zero", "carry", "affine")
LIMIT = 1.5e-3


def prepare(key):
    if key in ("water", "form-b3"):
        return initial(key)
    if key == "ammonia":
        r = 1.02
        z = 0.43
        y = sqrt(3.0) * r / 2
        mol = gto.M(
            atom=[
                ("N", (0, 0, 0)),
                ("H", (r, 0, z)),
                ("H", (-r / 2, y, z)),
                ("H", (-r / 2, -y, z)),
            ],
            basis="def2-svp",
            unit="Angstrom",
            verbose=0,
            max_memory=1200,
        )
        return mol, "PBE0", 3, mol.atom_coords()
    raise KeyError(key)


class Auxiliary(Cheap):
    def apply(self, mol, dm, *args, **kw):
        val = super().apply(mol, dm, *args, **kw)
        # Ensure even the trial auxiliary energy includes Tr[D B].
        if isinstance(self.shift, np.ndarray):
            val.exc += float(np.einsum("ij,ij", self.shift, dm))
        return val


def predict_difference(entries, xy, mode, info):
    info["memory"] = len(entries)
    if not entries or mode == "zero":
        info["rule"] = "none"
        return 0.0
    p0, B0 = entries[-1]
    if mode == "carry" or len(entries) == 1:
        info["rule"] = "carry"
        return B0
    assert mode == "affine"
    x = (xy - p0).ravel()
    T = np.column_stack([(p - p0).ravel() for p, d in entries[:-1]])
    U, s, W = la.svd(T, full_matrices=False)
    a = W.T @ ((s / (s * s + 1.0e-10)) * (U.T @ x))
    info.update(sum_abs=la.norm(a, 1), fit=la.norm(T @ a - x), displacement=la.norm(x))
    if la.norm(a, 1) > 3.0 or la.norm(T @ a - x) > 0.8 * la.norm(x):
        info["rule"] = "carry_guard"
        return B0
    info["rule"] = "affine"
    return B0 + sum(c * (d - B0) for c, (p, d) in zip(a, entries[:-1], strict=True))


def endpoint(mf, C, V, h, hyb, trace):
    """Same contractions as terminal.projected, expose the already computed Vxc."""
    start = now()
    dm = 2 * C @ C.T
    exc, vxc, gxc, ng = fused_xc(mf, dm)
    te = now()
    ej, j, g2 = df_jk(mf, C, hyb, True)
    tg = now()
    F = h + vxc + j
    G = one_electron(mf, C, F) + gxc + g2
    E = mf.energy_nuc() + np.einsum("ij,ij", h, dm) + exc + ej
    r, g = check(F, C, V)
    t = now()
    trace.append(
        dict(
            stage="joint",
            s=t - start,
            xc_s=te - start,
            jk_s=tg - te,
            other_s=t - tg,
            points=ng,
            grad=r,
            gap=g,
            passed=bool(good(r, g, E)),
            e=E,
            fine_calls=1,
        )
    )
    return E, F, G, r, g, vxc


def transported(mol, xc, level, seed, mode, entries, xy):
    trace = []
    info = {}
    t = now()
    if seed is None:
        seed = scf.hf.init_guess_by_minao(mol)
    mf = rks(mol, xc, level)
    h = mf.get_hcore()
    grid = Grid(mf)
    cheap = Auxiliary(mf, grid)
    shift = predict_difference(entries, xy, mode, info)
    C, V, ok, nit = cheap.run(seed, shift=shift)
    trace.append(
        dict(stage="start", s=now() - t, iterations=nit, converged=ok, **cheap.hstats)
    )
    G = None
    vxc = None
    fb = None
    try:
        if not ok:
            raise ArithmeticError("coarse")
        E, F, _, r, g = evaluate(mf, C, V, h, False, trace)
        for i in range(2):
            if good(r, g, E):
                break
            C, V = correction(C, V, F, cheap, trace)
            if i == 1 or r <= LIMIT:
                E, F, G, r, g, vxc = endpoint(mf, C, V, h, cheap.hyb, trace)
            else:
                E, F, G, r, g = evaluate(mf, C, V, h, False, trace)
        if not good(r, g, E):
            raise ArithmeticError("residual")
    except ArithmeticError as ex:
        fb = str(ex)
        E, F, C, V = original(
            mf, trial_density(C) if ok else seed, TOL, trace, "fallback"
        )
        G = None
        vxc = None
    if G is None:
        G = grade(mf, C, V, F, E, h, True, trace)
    q, gap = check(F, C, V)
    if not good(q, gap, E) or not np.isfinite(G).all():
        raise ArithmeticError("final check")
    if mode != "zero":
        t = now()
        d = trial_density(C)
        if vxc is None:
            # A final F supplied by PySCF, no separately retained Vxc.
            J, K = mf.get_jk(mol, d, 1, True, True)
            vxc = F - h - J + 0.5 * cheap.hyb * K
        new = vxc - grid.gga(d)[1]
        info.update(error=la.norm(new - shift), size=la.norm(new))
        entries.append((xy, new))
        if len(entries) > (7 if mode == "affine" else 1):
            del entries[0]
        info["time"] = now() - t
    return dict(
        C=C,
        V=V,
        E=E,
        G=G,
        grad=q,
        gap=gap,
        trace=trace,
        fallback=fb,
        fine_calls=sum(z.get("fine_calls", 0) for z in trace),
        difference=info,
    )


def optimize(key, tag, system=None):
    if tag not in METHODS:
        raise ValueError(tag)
    wall = now()
    cpu = process_time()
    model, xc, level, p = prepare(key) if system is None else system
    hist = []
    entries = []
    rows = []

    def visit(x):
        t = now()
        xy = x.reshape(p.shape).copy()
        mol = model.set_geom_(xy, unit="Bohr", inplace=False)
        if abs(xy - mol.atom_coords()).max() > 1e-12:
            raise ValueError("Unit")
        mf = rks(mol, xc, level)
        S = mf.get_ovlp()
        A, inv = root_pair(S)
        h = mf.get_hcore()
        seed = None
        desc = dict(n=0, kind="initial")
        if hist:
            C, V, desc = predict(hist, h, inv, False)
            W = np.hstack((C, V))
            desc["orthogonality"] = abs(W.T @ S @ W - np.eye(S.shape[0])).max()
            if desc["orthogonality"] > 1.0e-9:
                raise ArithmeticError("orthogonality")
            seed = trial_density(C)
        if tag == "restart":
            v = execute(mol, xc, level, "response+joint", seed=seed, keep=True)
        elif tag in ("fixed1", "pre"):
            v = mid_run(mol, xc, level, tag + "+joint", seed=seed, keep=True)
        else:
            v = transported(mol, xc, level, seed, tag, entries, xy)
        hist.append((h, A @ v.pop("C"), A @ v.pop("V"), xy))
        if len(hist) > 7:
            del hist[0]
        v.pop("F", None)
        rows.append(dict(point=xy, guess=desc, elapsed=now() - t, **v))
        return v["E"], v["G"].ravel().copy()

    try:
        sol = minimize(
            visit,
            p.ravel().copy(),
            jac=True,
            method="BFGS",
            options=dict(maxiter=30, gtol=STOP, norm=np.inf),
        )
        q = sol.x.reshape(p.shape)
        j = next(
            i for i in reversed(range(len(rows))) if np.array_equal(rows[i]["point"], q)
        )
        assert sol.nfev == len(rows) and rows[j]["E"] == float(sol.fun)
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
        wall=now() - wall,
        process=process_time() - cpu,
        records=rows,
        nfev=len(rows),
        **extra,
    )
