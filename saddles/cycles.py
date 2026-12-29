"""Cold-centre frequency steps with a stationary-gradient comparison.
All reported steps begin from molecular coordinates, without a stored density.
"""

from time import perf_counter as now, process_time
import numpy as np
from system_d3 import available, molecule
from frame_ops import layout, solve, modes, sym
from pyscf import scf
from common import rks, check
from routes import original, grade, evaluate, good
from linear import Grid, Cheap, Tangent, cg, rotate, trial_density, semicanonical
from move import root_pair

EPS = 3e-9
H = 0.003
SMALL = 0.0003


def compact(t):
    return {
        k: v
        for k, v in t.items()
        if k
        in [
            "s",
            "stage",
            "grad",
            "gap",
            "iterations",
            "fine_calls",
            "step_norm",
            "outer",
        ]
    }


class Centre:
    def __init__(self, d, x):
        self.d = d
        self.x = x
        tick = now()
        self.mol = mol = molecule(d, x)
        self.mf = mf = rks(mol, d["xc"], d["level"])
        seed = scf.hf.init_guess_by_minao(mol)
        trace = []
        E, F, C, V = original(mf, seed, EPS, trace)
        self.C, self.V, self.den, _ = semicanonical(C, V, F)
        self.g = grade(mf, C, V, F, E, mf.get_hcore(), True, trace)
        self.A, _ = root_pair(mf.get_ovlp())
        self.c0 = self.A @ self.C
        self.v0 = self.A @ self.V
        residual, gap = check(F, C, V)
        self.meta = dict(
            energy=E,
            gradient=self.g,
            residual=residual,
            gap=gap,
            fine_calls=sum(u.get("fine_calls", 0) for u in trace),
            seconds=now() - tick,
        )
        self.shared = None

    def build(self, mf, C, V, den):
        grid = Grid(mf)
        cache = Cheap(mf, grid).cache
        if cache.b is None:
            raise MemoryError("Insufficient auxiliary cache")
        return Tangent(grid, cache.b, C, V, den)

    def sample(self, dx, method, reflect=None):
        available()
        t = now()
        d = self.d
        mol = molecule(d, self.x + dx)
        mf = rks(mol, d["xc"], d["level"])
        h = mf.get_hcore()
        A, inv = root_pair(mf.get_ovlp())
        if reflect is None:
            C, V = inv @ self.c0, inv @ self.v0
        else:
            # Geodesic reflection about the centre occupied projector.
            # Virtual sign keeps the centre gauge for the frozen response.
            def reflect_frame(U):
                return 2 * self.c0 @ (self.c0.T @ U) - U

            C, V = inv @ reflect_frame(reflect[0]), -inv @ reflect_frame(reflect[1])
        trace = []
        fb = None
        G = None
        if method == "native":
            E, F, C, V = original(mf, trial_density(C), EPS, trace)
        else:
            if method not in ("fresh", "shared", "mirror", "fresh-mirror"):
                raise ValueError(method)
            E, F, G, r, g = evaluate(mf, C, V, h, False, trace)
            grid = cheap = None
            for j in range(4):
                if good(r, g, E, EPS):
                    break
                if r > 0.1 or g <= 0 or not np.isfinite(r):
                    fb = "anchor"
                    break
                tick = now()
                try:
                    if method in ("shared", "mirror"):
                        if self.shared is None:
                            self.shared = self.build(self.mf, self.C, self.V, self.den)
                        act = self.shared
                        rhs = V.T @ F @ C
                    else:
                        if grid is None:
                            grid = Grid(mf)
                            cheap = Cheap(mf, grid)
                        C, V, den, rhs = semicanonical(C, V, F)
                        if cheap.cache.b is None:
                            raise MemoryError("DF factors")
                        act = Tangent(grid, cheap.cache.b, C, V, den)
                    old = act.calls
                    u, info, _ = cg(
                        act, rhs, goal=max(0.18 * EPS, 1.0e-5 * r), maximum=20
                    )
                    if not np.isfinite(u).all() or np.linalg.norm(u) > 0.15:
                        fb = "step"
                        break
                    C, V = rotate(C, V, u)
                    trace.append(
                        dict(
                            stage="cg",
                            iterations=act.calls - old,
                            s=now() - tick,
                            step_norm=info["step_norm"],
                        )
                    )
                except (ArithmeticError, MemoryError):
                    fb = "response"
                    break
                E, F, G, r, g = evaluate(mf, C, V, h, r < 1.0e-6 or j == 3, trace)
            if not good(r, g, E, EPS):
                fb = fb or "max_steps"
                G = None
                E, F, C, V = original(mf, trial_density(C), EPS, trace, "fallback")
        residual, gap = check(F, C, V)
        if G is None:
            G = grade(mf, C, V, F, E, h, True, trace)
        if not good(residual, gap, E, EPS) or not np.isfinite(G).all():
            raise ArithmeticError((residual, gap))
        return dict(
            energy=E,
            G=G,
            grad=residual,
            gap=gap,
            fallback=fb,
            seconds=now() - t,
            fine_calls=sum(u.get("fine_calls", 0) for u in trace),
            steps=[compact(u) for u in trace],
        ), (A @ C, A @ V)


def step(d, x, route, selected=None):
    a, b = process_time(), now()
    cc = Centre(d, x)
    L = layout(d, x, selected)
    records = []
    args = route.split(":")
    method = args[0]
    scheme = args[1] if len(args) > 1 else "central"
    step = H
    X = L["X"]
    if method == "analytic":
        obj = cc.mf.Hessian()
        obj.grid_response = False
        obj.auxbasis_response = 2
        hh = obj.kernel()
        Hhat = sym(hh.transpose(0, 2, 1, 3).reshape(x.size, x.size))
        step = None
    else:
        assert scheme in ("central", "forward", "tiny")
        if scheme == "forward":
            step = SMALL
        if scheme == "tiny":
            step = SMALL / 10
        Y = np.empty_like(X)
        for k, v in enumerate(X.T):
            shift = step * v.reshape(x.shape)
            first, previous = cc.sample(shift, method)
            records.append(first)
            if scheme == "central":
                starting = (
                    previous
                    if method in ("mirror", "fresh-mirror") and not first["fallback"]
                    else None
                )
                last, _ = cc.sample(-shift, method, starting)
                records.append(last)
                Y[:, k] = ((first["G"] - last["G"]) / (2 * step)).ravel()
            else:
                Y[:, k] = ((first["G"] - cc.g) / step).ravel()
        Hhat = solve(Y, L)
    spec = modes(Hhat, L["W"])
    wall = now() - b
    cpu = process_time() - a
    return dict(
        route=route,
        grid_group=L["name"],
        q=L["q"],
        h=step,
        wall=wall,
        cpu=cpu,
        centre=cc.meta,
        points=records,
        spec=spec,
        Hhat=Hhat,
        displaced=len(records),
        fallbacks=sum(v["fallback"] is not None for v in records),
        fine_calls=cc.meta["fine_calls"] + sum(v["fine_calls"] for v in records),
    )
