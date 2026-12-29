# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Coordinate adjacent FP16 rounding decisions for a fixed H/D log partition ratio.
Raw gradients and readout use FP64. This is storage, not an FP16 electronic solve.
"""

import argparse
import json
import math
from itertools import combinations
from pathlib import Path
import numpy as np
from review import basis
from isotopes import ROOT, operators, proj, variants, matrix, encode
from rates import sym, C2
from sensitivity import assess, CASES, WAVE, quantize


def derivative(c, K, T):
    P = proj(len(c["xyz"]))
    H = sym(P @ K @ P)
    b = C2 * WAVE / T

    def pull(m):
        W = basis(np.asarray(c["xyz"]), m)[1]
        e, U = np.linalg.eigh(sym(W.T @ H @ W))
        assert min(abs(e)) > 1.0e-12 and sum(e < 0) == -c["model"]["charge"]
        x = np.sqrt(e[e > 0])
        z = P @ W @ U[:, e > 0]
        v = -b / (4 * x * np.tanh(b * x / 2))
        return sym((z * v) @ z.T)

    masses = dict(variants(c))
    return pull(masses["d0"]) - pull(masses["d3"])


def orbits(c):
    # All spatial operations here are unsigned permutations. A sign-changing
    # point group would require a different rule for equivalent entries.
    assert c["model"]["orientation"] == "vert"
    maps = []
    for op in operators(c):
        assert np.min(op) == 0 and np.all(op.sum(axis=0) == 1)
        maps.append(op.argmax(axis=0))
    n = maps[0].size
    seen = set()
    for i in range(n):
        for j in range(i, n):
            if (i, j) in seen:
                continue
            pairs = {(int(u[a]), int(u[b])) for u in maps for a, b in ((i, j), (j, i))}
            assert not (seen & pairs)
            seen.update(pairs)
            yield tuple(np.asarray(sorted(pairs), dtype=int).T)
    assert len(seen) == n * n


def choose(c, K, T):
    """No perturbed spectra, partner molecule, or measurements enter this step."""
    G = derivative(c, K, T)
    groups = list(orbits(c))
    near = np.empty_like(K)
    switches = []
    for num, loc in enumerate(groups):
        v = math.fsum(K[loc]) / len(loc[0])
        h = np.float16(v)
        if not np.isfinite(h):
            raise ArithmeticError("Outside binary16 range")
        near[loc] = h
        if float(h) != v:
            end = np.float16(np.inf if v > float(h) else -np.inf)
            q = float(np.nextafter(h, end))
            if not math.isfinite(q):
                raise ArithmeticError("No finite neighbor")
            assert (v - q) * (v - float(h)) <= 0
            impact = (q - float(h)) * math.fsum(G[loc])
            penalty = len(loc[0]) * ((q - v) ** 2 - (float(h) - v) ** 2)
            switches.append((num, q, impact, max(0.0, penalty)))
    base = float(np.sum(G * (near - K)))
    result = {}
    best = (abs(base), 0.0, ())
    for count, label in enumerate(("nearest", "one", "two")):
        for pick in combinations(switches, count):
            score = abs(base + math.fsum(t[2] for t in pick))
            candidate = (score, math.fsum(t[3] for t in pick), pick)
            if candidate < best:
                best = candidate
        A = near.copy()
        for num, value, _, _ in best[2]:
            A[groups[num]] = value
        assert np.array_equal(A, A.T) and np.array_equal(A.astype(np.float16), A)
        assert all(np.array_equal(op @ A @ op.T, A) for op in operators(c))
        first = float(np.sum(G * (A - K)))
        assert abs(abs(first) - best[0]) < 1.0e-12
        result[label] = (
            A,
            dict(
                first=first,
                changed_groups=[p[0] for p in best[2]],
                eligible_groups=len(switches),
                groups=len(groups),
                upper_triangle_size=len(A) * (len(A) + 1) // 2,
            ),
        )
    return result


def load(root, case, method):
    r, s, T = CASES[case]
    if method == "pbe0":
        inputs = [matrix(root, t + "-vert-svpd", "packed") for t in (r, s)]
    else:
        from mp_check import load as read_mp

        inputs = [read_mp(root, t + "-mp2-" + method, "packed") for t in (r, s)]
    return inputs, T


def analyze(root, case, method="pbe0", temperature=None):
    inputs, T = load(root, case, method)
    if temperature is not None:
        if not (temperature > 0 and np.isfinite(temperature)):
            raise ValueError(temperature)
        T = temperature
    choices = [choose(c, K, T) for c, K in inputs]
    for label in ("fp16", "nearest", "one", "two", "fp32"):
        q = []
        info = []
        for (c, K), options in zip(inputs, choices, strict=True):
            if label in options:
                A, meta = options[label]
            else:
                A = quantize(K, label)
                meta = {}
            q.append((c, K, A))
            info.append(meta)
        a = assess(q, T)
        for species, meta in zip(("R", "S"), info, strict=True):
            if meta:
                assert abs(meta["first"] - a[species]["first"]) < 1e-10
        if a["valid"]:
            y = a["base"]
            a["sign_preserved"] = bool((y - 1) * (y + a["delta"] - 1) > 0)
            a["sign_bounded"] = False
            if "bounds" in a:
                lo, hi = a["bounds"] + np.log(y)
                a["sign_bounded"] = bool((y > 1 and lo > 0) or (y < 1 and hi < 0))
            assert not a["sign_bounded"] or a["sign_preserved"]
        yield dict(case=case, T=T, method=method, storage=label, rounding=info, **a)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path)
    p.add_argument("--method", default="pbe0", choices=["pbe0", "6d", "5d", "svpd"])
    p.add_argument("--temperature", type=float)
    p.add_argument("--json", action="store_true")
    p.add_argument("cases", nargs="*")
    a = p.parse_args()
    folder = a.data or (ROOT if a.method == "pbe0" else ROOT.parent / "controls")
    cases = a.cases or (list(CASES) if a.method == "pbe0" else ["fcl"])
    for k in cases:
        for row in analyze(folder, k, a.method, a.temperature):
            if a.json:
                print(json.dumps(row, default=encode, allow_nan=False))
            else:
                print(
                    k,
                    row["storage"],
                    *[
                        f"{row[n]:.6g}" if row.get(n) is not None else "-"
                        for n in ("max_cm1", "delta", "limit")
                    ],
                    row["passed"],
                    row.get("sign_preserved"),
                    row["certified"],
                    row.get("sign_bounded"),
                )
