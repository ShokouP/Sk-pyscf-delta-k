# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Check carried grid kernels against fresh native induced potentials."""

import argparse
from pathlib import Path
from full import (
    prepare,
    write,
    configuration,
    norm,
    molecular,
    molecule,
    compare,
    timed,
)
from carry import Carry
from dense import native_action
from engine import matrix, variational


def trial(key, xc, level, goal, cap):
    m = molecule(key)
    mf, info = molecular(m, xc, level)
    run = Carry(cap_mb=cap)
    (H, stats, parts), clock = timed(matrix, mf, tol=goal, response=run, keep=True)
    explicit, F, S, X, Y, raw = parts
    exact = native_action(mf, mf.mo_coeff, mf.mo_occ)(X)
    diff = norm(Y - exact)
    corr, test, _ = variational(mf.mo_energy, mf.mo_occ, F, S, X, exact)
    base, base_info = matrix(mf)
    current = compare(H, base, m)
    ordinary = compare(raw, base, m)
    force = compare(explicit + corr, base, m)
    passed = (
        diff <= 1.0e-8
        and test["residual"] <= goal
        and current["max_abs"] <= 1.0e-6
        and current["cm_max"] <= 0.1
        and current["negative"] == current["reference_negative"]
    )
    print(
        key,
        xc,
        level,
        cap,
        "diff",
        diff,
        "r",
        test["residual"],
        "raw",
        ordinary["max_abs"],
        "checked",
        current["max_abs"],
        "cm",
        current["cm_max"],
        "captured",
        stats["wall"],
        "native",
        base_info["wall"],
        stats["used_fallback"],
        passed,
        flush=True,
    )
    return dict(
        case=configuration(m, key, xc, level, None, 3.0e-10),
        cap=cap,
        goal=goal,
        time=clock,
        scf=info,
        stats=stats,
        target_action_error=diff,
        native_info=base_info,
        actual=test,
        carried=current,
        ordinary=ordinary,
        rechecked=force,
        passed=bool(passed),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--case", nargs="+", default=["formaldehyde"])
    p.add_argument("--xc", nargs="+", default=["PBE0", "M06-2X", "TPSSh"])
    p.add_argument("--level", type=int, default=1)
    p.add_argument("--goal", type=float, default=1.0e-4)
    p.add_argument("--cap", type=float, default=240)
    p.add_argument("--save", type=Path)
    a = p.parse_args()
    prepare()
    data = [trial(k, f, a.level, a.goal, a.cap) for k in a.case for f in a.xc]
    if a.save:
        write(a.save, data)
    if not all(t["passed"] for t in data):
        raise ArithmeticError("Capture target missed")
