# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""A posteriori oscillator intervals using the old eigenbasis, before direct readout.
The formulas use exact real arithmetic. Their numerical evaluation is diagnostic.
"""

from decimal import Decimal, localcontext
from pathlib import Path
import argparse
import json
import numpy as np
from review import basis
from rates import C2, sym, partial, ratio
from isotopes import variants, proj, ROOT, encode
from sensitivity import CASES, WAVE, quantize
from rounding import load, choose


def moments(d, b, J):
    # Higher precision here is inexpensive and avoids cancellation at an E doublet.
    with localcontext() as ctx:
        ctx.prec = 55
        pi = Decimal("3.14159265358979323846264338327950288419716939937510582097494")
        b = Decimal.from_float(float(b))
        c = (2 * pi / b) ** 2
        vals = [Decimal.from_float(float(value)) for value in d]
        F = []
        diagonal = []
        for x in vals:
            h = x.sqrt()
            t = (b * h).exp()
            coth = (t + 1) / (t - 1)
            F.append(
                b * coth / (4 * h)
                - 1 / (2 * x)
                - sum(1 / (x + c * j * j) for j in range(1, J + 1))
            )
            term = (
                b * coth / (8 * x * h)
                + b * b * t / (4 * x * (t - 1) ** 2)
                - 1 / (2 * x * x)
            )
            diagonal.append(
                term - sum(1 / (x + c * j * j) ** 2 for j in range(1, J + 1))
            )
        G = np.array(
            [
                [
                    diagonal[i] if x == y else (F[i] - F[k]) / (y - x)
                    for k, y in enumerate(vals)
                ]
                for i, x in enumerate(vals)
            ],
            dtype=float,
        )
        assert min(F) > 0 and G.min() > 0
        return np.array(F, dtype=float), G, float(c)


def loss(old, B, b, saddle, J):
    if J < 0 or saddle not in (0, 1) or b <= 0:
        raise ValueError("domain")
    assert np.allclose(B, B.T) and old.shape[0] == len(B)
    assert min(abs(old)) > 0 and np.count_nonzero(old < 0) == saddle
    d = old[saddle:]
    C = B[saddle:, saddle:]
    M = np.diag(d) + C
    np.linalg.cholesky(M)
    I = np.eye(len(M))
    if saddle:
        r = B[1:, 0]
        p = old[0] + B[0, 0]

        def negupdate(x):
            return -p + r @ np.linalg.solve(M + x * I, r)

        if negupdate(0) <= 0:
            raise ArithmeticError("No negative root in this splitting")
        lo = max(0.0, -p)
        hi = negupdate(lo)
        for _ in range(3):
            lo = max(lo, negupdate(hi))
            hi = min(hi, negupdate(lo))
        if hi + 1.0e-14 < lo:
            raise ArithmeticError("Bad negative root bracket")
        lo, hi = min(lo, hi), max(lo, hi)
    F, G, c = moments(d, b, J)
    tstar = c * (J + 1) ** 2

    def scaled(t):
        z = 1 / np.sqrt(d + t)
        return z[:, None] * C * z[None, :]

    Ct = scaled(tstar)
    theta = min(np.linalg.norm(Ct), np.abs(Ct).sum(axis=1).max())
    if theta >= 1:
        raise ArithmeticError("Larger prefix required")
    exact = 0.0
    for j in range(J + 1):
        R = np.linalg.cholesky(I + scaled(c * j * j))
        exact += (1 if j == 0 else 2) * np.log(np.diag(R)).sum()
    T1 = np.diag(C) @ F
    T2 = np.sum(C * C * G)
    det = exact + T1 - T2 / 2 + theta * T2 / 3 * np.array([-1 / (1 - theta), 1.0])
    if not saddle:
        return det
    if not np.any(r):
        return det

    def coupling(x):
        z = np.linalg.solve(M + x * I, r)
        total = 0.0
        for j in range(J + 1):
            beta = r @ np.linalg.solve(M + c * j * j * I, z)
            assert beta >= -1.0e-14
            total += (0.5 if j == 0 else 1) * np.log1p(beta)
        Gram = (C.T @ C) * G
        Nr, Nz = r @ Gram @ r, z @ Gram @ z
        assert Nr >= -1.0e-18 and Nz >= -1.0e-18
        main = (r * z) @ F - r @ (C * G) @ z
        err = np.sqrt(max(Nr, 0) * max(Nz, 0)) / tstar
        upper = (r @ z) / tstar
        chord = np.log1p(upper) / upper if upper > 0 else 1.0
        limits = np.array([chord * max(0.0, main - err), main + err])
        assert limits[0] <= limits[1] + 1.0e-14
        return total + limits

    return det + np.array([coupling(hi)[0], coupling(lo)[1]])


def interval(triples, T, J=0):
    """Uses the new Cartesian entries but no eigendecomposition of a new matrix."""
    change = np.zeros(2)
    initial = []
    losses = {}
    for j, (c, K, H) in enumerate(triples):
        x = np.asarray(c["xyz"])
        P = proj(len(x))
        orig = sym(P @ K @ P)
        delta = sym(P @ (H - K) @ P)
        initial.append(partial(c, orig, T, False, j, False))
        masses = dict(variants(c))
        for iso, key in enumerate(("d0", "d3")):
            W = basis(x, masses[key])[1]
            e, U = np.linalg.eigh(sym(W.T @ orig @ W))
            B = sym(U.T @ W.T @ delta @ W @ U)
            a = loss(e, B, C2 * WAVE / T, j, J)
            losses[("R", "S")[j] + ("H", "D")[iso]] = a
            change += a if j == iso else -a[::-1]
    base = ratio(*initial)["k_H_over_k_D"]
    final = base * np.exp(change)
    assert final[0] <= final[1] + 5.0e-13
    return dict(
        base=base,
        losses=losses,
        log_change=change,
        endpoints=final,
        absolute_limit=max(abs(base * np.expm1(change))),
        same_side=bool((base < 1 and final[1] < 1) or (base > 1 and final[0] > 1)),
    )


def evaluate(triples, T, J):
    bounds = interval(triples, T, J)
    # Comparison external to the estimator, after the decision.
    new = [partial(c, H, T, False, j) for j, (c, K, H) in enumerate(triples)]
    v = ratio(*new)["k_H_over_k_D"]
    a, b = bounds["endpoints"]
    if not a - 1.0e-10 <= v <= b + 1.0e-10:
        raise ArithmeticError(("Outside numerical allowance", v, a, b))
    return dict(**bounds, actual=v, width=b - a, J=J)


def test():
    b = 2 * np.pi
    for j in [0, 1, 4]:
        assert np.array_equal(
            loss(np.array([-1.0, 1.0]), np.diag([0.1, 0.0]), b, 1, j), [0.0, 0.0]
        )
        for r in (0.01, 0.05, 0.1):
            s = np.sqrt(1 + r * r)
            old = np.array([-1.0, 1.0])
            val = loss(old, np.array([[0, r], [r, 0.0]]), b / np.sqrt(s), 1, j)
            exact = np.log(np.sinh(b / 2) / np.sinh(b / np.sqrt(s) / 2))
            assert val[0] - 2.0e-12 < exact < val[1] + 2.0e-12
    print("zero terms and negative-root resonance checks passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=ROOT)
    p.add_argument("--prefix", type=int, default=0)
    p.add_argument("--storage", choices=["fp16", "fp32", "two"], default="fp16")
    p.add_argument("--json", action="store_true")
    p.add_argument("--test", action="store_true")
    p.add_argument("cases", nargs="*", default=list(CASES))
    a = p.parse_args()
    if a.test:
        test()
    else:
        for case in a.cases:
            inputs, T = load(a.data, case, "pbe0")
            checks = [
                (
                    c,
                    H,
                    choose(c, H, T)["two"][0]
                    if a.storage == "two"
                    else quantize(H, a.storage),
                )
                for c, H in inputs
            ]
            rec = evaluate(checks, T, a.prefix)
            if a.json:
                print(
                    json.dumps(dict(case=case, **rec), default=encode, allow_nan=False)
                )
            else:
                print(
                    case,
                    rec["base"],
                    *rec["endpoints"],
                    rec["actual"],
                    rec["same_side"],
                    rec["absolute_limit"],
                )
