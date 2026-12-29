"""Cold-start CPU isotope ratios from two sets of nuclear coordinates.
No reference gradients, spectra, or experimental data are inputs to solve().
"""

from time import perf_counter as now, process_time
import numpy as np
from system_d3 import molecule, available
from transfer_ops import design, reconstruct
from cycles import Centre, EPS, compact
from pyscf import scf
from common import rks, check
from linear import Grid, Cheap, Tangent, cg, rotate, semicanonical
from routes import original, grade, evaluate, good
from move import root_pair
from rates import partial, ratio


class Quick(Centre):
    """Obtain the tight central electronic solution by corrections on the target grid.
    Retain the last small-angle trial operator as a displacement solver.
    """

    def __init__(self, d, x):
        t = now()
        self.d = d
        self.x = x
        self.mol = mol = molecule(d, x)
        self.mf = mf = rks(mol, d["xc"], d["level"])
        seed = scf.hf.init_guess_by_minao(mol)
        h = mf.get_hcore()
        trace = []
        fb = None
        self.shared = None
        try:
            a = now()
            grid = Grid(mf)
            aux = Cheap(mf, grid)
            C, V, ok, n = aux.run(seed)
            trace.append(dict(stage="coarse", s=now() - a, iterations=n))
            if not ok or aux.cache.b is None:
                raise ArithmeticError("auxiliary")
            E, F, G, r, g = evaluate(mf, C, V, h, False, trace)
            for j in range(4):
                if good(r, g, E, EPS):
                    break
                if r > 0.15 or not np.isfinite(r) or g <= 0:
                    raise ArithmeticError("bad anchor")
                a = now()
                C, V, den, rhs = semicanonical(C, V, F)
                action = Tangent(grid, aux.cache.b, C, V, den)
                dx, info, _ = cg(
                    action, rhs, goal=max(0.18 * EPS, 1e-5 * r), maximum=20
                )
                if not np.isfinite(dx).all() or np.linalg.norm(dx) > 0.12:
                    raise ArithmeticError("large step")
                C, V = rotate(C, V, dx)
                trace.append(
                    dict(
                        stage="cg",
                        iterations=action.calls,
                        s=now() - a,
                        step_norm=info["step_norm"],
                    )
                )
                E, F, G, r, g = evaluate(mf, C, V, h, r < 1.0e-6 or j == 3, trace)
                if good(r, g, E, EPS) and info["step_norm"] < 1e-5:
                    self.shared = action
                    self.den = den
            if not good(r, g, E, EPS):
                raise ArithmeticError("residual")
        except (ArithmeticError, MemoryError) as exc:
            fb = type(exc).__name__
            self.shared = None
            G = None
            E, F, C, V = original(mf, seed, EPS, trace, "fallback")
        if G is None:
            G = grade(mf, C, V, F, E, h, True, trace)
        if self.shared is None:
            C, V, self.den, _ = semicanonical(C, V, F)
        self.C, self.V, self.g = C, V, G
        self.A, _ = root_pair(mf.get_ovlp())
        self.c0 = self.A @ C
        self.v0 = self.A @ V
        r, g = check(F, C, V)
        if not good(r, g, E, EPS) or not np.isfinite(G).all():
            raise ArithmeticError("centre")
        self.meta = dict(
            energy=E,
            gradient=G,
            residual=r,
            gap=g,
            fallback=fb,
            retained=self.shared is not None,
            seconds=now() - t,
            fine_calls=sum(a.get("fine_calls", 0) for a in trace),
            steps=[compact(a) for a in trace],
        )


def build(inp, kind, one):
    available()
    t = now()
    d = inp["model"]
    x = np.asarray(inp["xyz"])
    cc = (Quick if kind == "C" else Centre)(d, x)
    L = design(inp)
    if np.max(abs(cc.g)) > 1e-5:
        raise ArithmeticError("large nuclear gradient")
    X = L["X"]
    h = 0.00003 if one else 0.003
    Y = np.empty_like(X)
    method = (
        ("fresh" if kind == "A" else "shared")
        if one
        else ("fresh-mirror" if kind == "A" else "mirror")
    )
    pts = []
    for j, w in enumerate(X.T):
        b = h * w.reshape(x.shape)
        left, state = cc.sample(b, method)
        pts.append(left)
        if one:
            Y[:, j] = ((left["G"] - cc.g) / h).ravel()
        else:
            right, _ = cc.sample(-b, method, None if left["fallback"] else state)
            pts.append(right)
            Y[:, j] = ((left["G"] - right["G"]) / (2 * h)).ravel()
    H = reconstruct(L, Y)
    return dict(
        tag=d["tag"],
        H=H,
        h=h,
        centre=cc.meta,
        points=pts,
        X=X,
        fallbacks=int(cc.meta.get("fallback") is not None)
        + sum(p["fallback"] is not None for p in pts),
        calls=cc.meta["fine_calls"] + sum(p["fine_calls"] for p in pts),
        seconds=now() - t,
    )


def solve(inputs, route, T=300.0):
    if route not in ("A", "B", "C", "A1", "B1", "C1"):
        raise ValueError(route)
    if len(inputs) != 2 or T <= 0:
        raise ValueError("inputs")
    t0 = process_time()
    t = now()
    parts = []
    models = []
    for j, c in enumerate(inputs):
        assert c["model"]["charge"] == -j and len(c["xyz"]) == 5 + j
        s = build(c, route[0], route.endswith("1"))
        parts.append(s)
        models.append(partial(c, s["H"], T, False, j, False))
    obs = ratio(*models)
    wall = now() - t
    return dict(
        route=route,
        wall=wall,
        cpu=process_time() - t0,
        T=T,
        rate=obs,
        models=models,
        molecules=parts,
        fine_calls=sum(p["calls"] for p in parts),
        fallbacks=sum(p["fallbacks"] for p in parts),
        displaced=sum(len(p["points"]) for p in parts),
    )
