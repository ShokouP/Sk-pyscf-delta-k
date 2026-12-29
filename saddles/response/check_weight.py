# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Numerical verification of the Becke kernel against independent weight values."""

from partition import partition
import numpy as np
import json, argparse
from pathlib import Path


def test(seed=12518):
    rng = np.random.default_rng(seed)
    summary = {
        "seed": seed,
        "cases": 0,
        "weight": 0.0,
        "first": 0.0,
        "second": 0.0,
        "translation": 0.0,
        "symmetry": 0.0,
    }

    def track(k, a):
        summary[k] = max(summary[k], float(np.max(abs(a))))

    for n in [1, 2, 3, 5, 8, 14]:
        R = rng.normal(size=(n, 3)) * 1.9
        radii = rng.uniform(0.5, 1.8, n)
        adj = np.clip(
            0.25 * (radii[None, :] / radii[:, None] - radii[:, None] / radii[None, :]),
            -0.5,
            0.5,
        )
        for k in sorted(set((0, n // 2, n - 1))):
            delta = rng.normal(size=(53, 3))
            eps = rng.normal(size=len(delta))
            vol = rng.uniform(0.1, 1, len(delta))

            def evaluate(x):
                p = x[k] + delta
                dist = np.linalg.norm(x[:, None] - x[None], axis=-1)
                np.fill_diagonal(dist, 1.0)
                return partition(k, x, p, vol, 1 / dist, adj, eps)

            def direct(x):
                p = x[k] + delta
                r = np.linalg.norm(x[:, None] - p[None], axis=-1)
                q = np.ones_like(r)
                for i in range(n):
                    for j in range(i):
                        u = (r[i] - r[j]) / np.linalg.norm(x[i] - x[j])
                        u += adj[i, j] * (1 - u * u)
                        for _ in range(3):
                            u = 0.5 * u * (3 - u * u)
                        q[i] *= 0.5 * (1 - u)
                        q[j] *= 0.5 * (1 + u)
                return q[k] * vol / q.sum(axis=0)

            w, J, H = evaluate(R)
            track("weight", direct(R) - w)
            track("translation", J.reshape(n, 3, -1).sum(axis=0))
            track("translation", H.reshape(n, 3, -1).sum(axis=0))
            track("symmetry", H - H.T)
            for q in range(3):
                v = rng.normal(size=R.shape)
                v /= np.linalg.norm(v)
                h = 2.0e-4
                points = [R + a * h * v for a in (-2, -1, 1, 2)]
                c = np.array([1, -8, 8, -1]) / (12 * h)
                grad = sum(a * direct(p) for a, p in zip(c, points, strict=True))
                deriv = sum(
                    a * (evaluate(p)[1] @ eps) for a, p in zip(c, points, strict=True)
                )
                track("first", grad - v.ravel() @ J)
                track("second", deriv - H @ v.ravel())
                summary["cases"] += 1
    return summary


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--save", type=Path)
    a = p.parse_args()
    r = test()
    r["passed"] = all(
        r[k] <= cap
        for k, cap in dict(
            weight=1.0e-12,
            first=1.0e-7,
            second=1.0e-6,
            translation=1.0e-10,
            symmetry=1.0e-10,
        ).items()
    )
    print(r)
    if a.save:
        a.save.parent.mkdir(parents=True, exist_ok=True)
        with a.save.open("x", encoding="utf8", newline="\n") as f:
            f.write(json.dumps(r, indent=2, allow_nan=False) + "\n")
    if not r["passed"]:
        raise ArithmeticError("weight check")
