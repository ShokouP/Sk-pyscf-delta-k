"""Interleaved stopping-rule comparison. Reuse routes.execute without mutating imported solvers."""

from types import FunctionType
import sys
import numpy as np
import bench
import routes
from linear import cg
from minimax import iterate

TAGS = ["response", "relax", "early", "last", "harmonic", "best"]


def extrapolate(op, r, style):
    history = [2.0 * np.linalg.norm(r)]
    for x, p, rz, s, t in iterate(op, r):
        history.append(2.0 * np.linalg.norm(s))
        if history[-1] <= 1.2e-6:
            break
    else:
        if len(history) == 1:
            raise ArithmeticError("zero input")
    if t.failure is None:
        if style == "last":
            x = x + t.last * p
        elif style == "harmonic":
            x = x + (2 * t.mu * t.nu / (t.mu + t.nu)) * p
        elif style == "best":
            x, _ = t.best(x, p, rz)
        else:
            raise ValueError(style)
    return (
        x,
        dict(
            residuals=history,
            iterations=op.calls,
            action_jk_s=op.jk,
            action_xc_s=op.xc,
            tmp_MB=op.mb,
            step_norm=np.linalg.norm(x),
            endpoint_error=t.failure,
            mu=t.mu,
            nu=t.nu,
            bounds=[t.m, t.M],
            last=t.last,
            kappa=t.kappa,
        ),
        [],
    )


def execute(mol, xc, lev, route, seed=None, keep=False):
    style = route.split("+")[0]
    if style not in TAGS or style == "response":
        return routes.execute(mol, xc, lev, route, seed, keep)
    count = 0

    def policy(action, rhs):
        nonlocal count
        count += 1
        if count == 1:
            return cg(action, rhs, goal=1e-5)
        if style in ("early", "relax"):
            return cg(action, rhs, goal=1.2e-6 if style == "early" else 7.5e-7)
        return extrapolate(action, rhs, style)

    # Clone only the solver namespace. No change to the baseline function.
    fn = routes.execute
    instance = FunctionType(
        fn.__code__, {**fn.__globals__, "cg": policy}, fn.__name__, fn.__defaults__
    )
    result = instance(mol, xc, lev, "response+joint", seed, keep)
    result["route"] = route
    return result


if __name__ == "__main__":
    original_env = bench.environment
    bench.environment = lambda *a: original_env(*a, "minimax.py", "ktrial.py")
    bench.execute = execute
    bench.PANELS["tail"] = [tag + "+joint" for tag in TAGS]
    for key in sys.argv[1:]:
        bench.run(key, "tail", 3)
