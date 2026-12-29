# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""One occupied orbital at a time. Lower bounds on the uniform residual."""

from pathlib import Path
import argparse
import numpy as np
import scipy.linalg as la
from full import prepare, write, norm


def rows(D, W, o=18, v=36, r=18):
    assert v > r and len(D) == o * v and W.shape == D.shape
    evals = la.eigvalsh(D)
    lower, upper = evals[0], evals[-1]
    if lower <= 0 or norm(D @ W - np.eye(len(D))) > 1e-9:
        raise ValueError("Positive restriction and accurate inverse required")
    coh = 2 * np.sqrt(lower * upper) / (lower + upper)
    out = []
    for j in range(o):
        idx = np.arange(v) * o + j
        K = W[idx, :]
        B = K @ K.T
        C = K[:, idx]
        R = C - np.eye(v)
        T = la.cholesky(B, lower=True)
        fixed = la.svdvals(la.solve_triangular(T, R, lower=True))[r]
        w = la.eigvalsh(C)
        exact = min(w[k + v - r - 1] - w[k] for k in range(r + 1)) / 2
        damping = exact / np.sqrt(la.eigvalsh(B)[-1])
        # Requires only the original Hessian and bounds on its extreme eigenvalues.
        panel = la.eigvalsh(D[np.ix_(idx, idx)])
        priori = coh * max(0.0, 1 - panel[r])
        assert fixed + 1.0e-9 >= max(priori, damping)
        out.append(
            dict(
                occupied=j,
                prior=priori,
                fixed=fixed,
                damping=damping,
                max_low=panel[r],
                fixed_unscaled=la.svdvals(R)[r],
                denominator=np.sqrt(la.eigvalsh(B)[-1]),
                damping_error=exact,
            )
        )
    return dict(
        eigen_range=[lower, upper],
        coherence=coh,
        rank=r,
        rows=out,
        maxima={k: max(row[k] for row in out) for k in ("fixed", "damping", "prior")},
    )


def cached(src, folder):
    with np.load(src, allow_pickle=False) as f:
        q = rows(f["D"], f["W"])
    write(folder / (src.stem + ".json"), q)
    print(src.stem, q["maxima"], flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    prepare()
    files = sorted(a.cache.glob("s66-*.npz"))
    if not files:
        p.error("First run transfer.py with --cache")
    for src in files:
        cached(src, a.output)
