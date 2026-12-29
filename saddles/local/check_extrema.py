# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Synthetic completion checks. Full spectra never enter the estimate."""

import argparse
import json
import math
from pathlib import Path
import numpy as np
from extrema import observe, estimate
from oxygen import direct, sym


def value(A, D, b, bell):
    a, d = np.linalg.eigvalsh(A), np.linalg.eigvalsh(D)
    v = direct(a, d, b)
    if bell and a[0] < 0:
        c = lambda u: b * math.sqrt(-u) / 2
        q = lambda z: math.log(z / math.sin(z))
        v += q(c(d[0])) - q(c(a[0]))
    return v


def run(n=240, seed=29124):
    rng = np.random.default_rng(seed)
    out = dict(
        seed=seed,
        repeats=n,
        cases=0,
        models=0,
        saddle=0,
        identical=0,
        positive_order=0,
        narrow=0,
        root_narrow=0,
        worst_miss=0.0,
        end_error=0.0,
        stable_sine_cases=0,
    )

    def test(V, A, D, saddle, identity, ordered):
        a, d = (observe(V, X @ V, saddle) for X in (A, D))
        first = max(a["root"][1], d["root"][1]) if saddle else 1.0
        b = rng.uniform(0.2, 0.97) * 2 * math.pi / math.sqrt(first)
        out["models"] += 1
        out["saddle"] += int(saddle)
        out["identical"] += int(identity)
        out["positive_order"] += int(ordered)
        if saddle and b * math.sqrt(first) > math.pi:
            out["stable_sine_cases"] += 1
        for bell in [False, True] if saddle else [False]:
            h = estimate(a, d, b, bell)
            truth = value(A, D, b, bell)
            old = h["separate"]
            lo, hi = h["log_rho"]
            out["cases"] += 1
            out["narrow"] += int(hi - lo + 1e-10 < old[1] - old[0])
            out["root_narrow"] += int(
                np.ptp(h["mode"]) + 1e-10 < np.ptp(h["separate_mode"])
            )
            assert old[0] - 1e-9 <= lo <= hi <= old[1] + 1e-9
            escaped = float(max(lo - truth, truth - hi, 0.0))
            out["worst_miss"] = max(out["worst_miss"], escaped)
            assert escaped < 5e-9, (h, truth)
            if identity:
                assert np.ptp(h["mode"]) < 1e-9
                assert abs(truth) < 1e-10
            if ordered:
                p = V.shape[1]
                t = A[:p, :p]
                c = A[p:, :p] @ np.linalg.solve(t, A[:p, p:])
                # Independent lower endpoint, evaluated through nonzero spectra.
                vals = []
                for X in [A, D]:
                    F = X.copy()
                    F[p:, p:] = c
                    vals.append(np.linalg.eigvalsh(F)[-p:])
                lower = direct(*vals, b)
                upper = direct(a["e"], d["e"], b)
                diff = max(0.0, lower - truth, truth - upper, lo - lower, upper - hi)
                out["end_error"] = max(out["end_error"], float(diff))
                assert diff < 5e-9

    V = np.eye(2, 1)
    A = np.array([[-1.0, 1.0], [1.0, 2.0]])
    S = np.diag([1 / math.sqrt(2), 1.0])
    one, two = (observe(V, T @ V, True) for T in (A, S @ A @ S))
    example = estimate(one, two, 1.0, True)
    ratio = np.exp(example["root"]["log"])
    assert np.max(abs(ratio - [0.5, 0.75])) < 1e-12
    out["example_ratio"] = ratio.tolist()

    for z in range(n):
        p = int(rng.integers(1, 9))
        q = int(rng.integers(1, 14))
        V = np.eye(p + q, p)
        saddle = bool(z % 2)
        vals = rng.uniform(0.3, 2.0, p)
        if saddle:
            vals[0] = -rng.uniform(0.2, 1.3)
        U = np.linalg.qr(rng.normal(size=(p, p)))[0]
        T = sym((U * vals) @ U.T)
        Z = rng.normal(size=(q, p)) * 0.14
        G = sym(Z @ np.linalg.solve(T, Z.T))
        R = rng.normal(size=(q, q))
        C = G + R @ R.T / q + rng.uniform(0.02, 1.2) * np.eye(q)
        X = np.block([[T, Z.T], [Z, C]])
        # Ordered mass update, a direct copy, and two unrelated admissible restrictions.
        W = np.linalg.qr(rng.normal(size=(p, p)))[0]
        P = sym((W * rng.uniform(0.68, 1.0, p)) @ W.T)
        E = np.eye(p + q)
        E[:p, :p] = P
        test(V, X, sym(E @ X @ E), saddle, False, not saddle)
        if z % 5 == 0:
            test(V, X, X, saddle, True, False)
        U2 = np.linalg.qr(rng.normal(size=(p, p)))[0]
        t = sym((U2 * (vals * rng.uniform(0.6, 1.2, p))) @ U2.T)
        W = rng.normal(size=(q, p)) * 0.14
        h = np.linalg.eigvalsh(W @ np.linalg.solve(t, W.T) - C)[-1]
        M = C + (max(0.0, h) + 0.07) * np.eye(q)
        test(
            V,
            np.block([[T, Z.T], [Z, M]]),
            np.block([[t, W.T], [W, M]]),
            saddle,
            False,
            False,
        )
    return out


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--save", type=Path)
    a = p.parse_args()
    report = run()
    print(report)
    if a.save:
        with a.save.open("x", encoding="utf8", newline="\n") as f:
            f.write(json.dumps(report, allow_nan=False, indent=2) + "\n")
