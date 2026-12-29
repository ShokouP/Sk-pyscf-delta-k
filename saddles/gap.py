# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Retrospective norm budget needed to move a harmonic isotope ratio.
All estimates use the fixed packed PBE0 geometries, no experimental fitting step.
"""

import argparse
import json
from pathlib import Path
import numpy as np
from isotopes import ROOT, proj, operators, encode, matrix
from rates import sym, partial, ratio
from sensitivity import assess, CASES, op
from rounding import derivative, load
from score import OBS


def group(c, A):
    return sym(sum(t @ A @ t.T for t in operators(c)) / 6)


def inverse(c, K, T, j):
    P = proj(len(c["xyz"]))
    # Sign of the *pulled back* sensitivity. Project out roundoff on its kernel.
    G = group(c, derivative(c, K, T))
    e, U = np.linalg.eigh(G)
    A = sym((U * np.where(abs(e) > 1.0e-10, np.sign(e), 0.0)) @ U.T)
    A = group(c, P @ A @ P)
    A /= op(A)
    assert (
        np.linalg.norm(P @ A @ P - A) < 1.0e-10
        and np.linalg.norm(A - group(c, A)) < 1.0e-10
    )
    return A if not j else -A


def calculate(inputs, T, target):
    """Smallest necessary budget and a feasible point on one trial ray."""
    P = [proj(len(c["xyz"])) for c, _ in inputs]
    reference = assess([(c, H, H) for c, H in inputs], T)
    base = reference["base"]
    critical = min(reference["R"]["critical"], reference["S"]["critical"])
    assert 0 < target < base
    limit = 0.995 * critical
    grad = [inverse(c, H, T, j) for j, (c, H) in enumerate(inputs)]
    needed = np.log(target / base)

    def ball(eps, dependent):
        # An identity on the translation quotient has spectral norm eps.
        # The uniform bound returned by assess uses only that budget.
        rec = assess(
            [(c, H, H + eps * W) for (c, H), W in zip(inputs, P, strict=True)], T
        )
        assert abs(rec["kappa"] - eps / critical) < 1.0e-9
        lo = rec["ball"][0]
        if not dependent:
            lo -= rec["independent"] - rec["shared"]
        return lo

    def lower(dependent):
        lo, hi = 0.0, limit
        for _ in range(25):
            mid = (lo + hi) / 2
            if ball(mid, dependent) > needed + 1.0e-9:
                lo = mid
            else:
                hi = mid
        assert lo > 0 and ball(lo, dependent) > needed
        return lo

    def trial(eps):
        data = [
            partial(c, H + eps * U, T, False, j)
            for j, ((c, H), U) in enumerate(zip(inputs, grad, strict=True))
        ]
        return ratio(*data)["k_H_over_k_D"]

    lb = lower(True)
    independent = lower(False)
    assert lb + 1.0e-11 >= independent
    # A crossing supplies a witness. Global monotonicity is not required.
    prev = 0.0
    upper = None
    for a in np.geomspace(lb, limit, 35):
        if trial(a) < target - 1.0e-9:
            for _ in range(28):
                mid = (prev + a) / 2
                if trial(mid) < target - 1.0e-9:
                    a = mid
                else:
                    prev = mid
            upper = a
            break
        prev = a
    y = trial(upper) if upper is not None else None
    if upper is not None:
        assert lb < upper < critical and y < target and trial(prev) >= target - 2.0e-9
    return dict(
        original=base,
        target=target,
        independent=independent,
        lower=lb,
        upper=upper,
        critical=critical,
        witness_ratio=y,
    )


def report(root, case, include_cart=False):
    inputs, T = load(root, case, "pbe0")
    r, s, t = CASES[case]
    _, y, u = (302, 0.9, 0.02) if case == "fcl" else OBS[case[:-2]]
    assert T == t
    out = dict(
        case=case, T=T, center=calculate(inputs, T, y), edge=calculate(inputs, T, y + u)
    )
    if include_cart:
        obs = []
        for tag, (c, H) in zip((r, s), inputs, strict=True):
            _, K = matrix(root, tag + "-vert-svpd", "cart")
            P = proj(len(c["xyz"]))
            obs.append(op(sym(P @ (K - H) @ P)))
        out["reconstruction"] = max(obs)
        for k in ("center", "edge"):
            out[k]["vs_observed"] = out[k]["lower"] / max(obs)
    return out


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=ROOT)
    p.add_argument("--cart", action="store_true")
    p.add_argument("cases", nargs="*", default=list(CASES))
    a = p.parse_args()
    for case in a.cases:
        print(json.dumps(report(a.data, case, a.cart), default=encode, allow_nan=False))
