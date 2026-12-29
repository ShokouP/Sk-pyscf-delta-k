# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Conditional network exclusions for uniform static orbital response.

Compare a square-geometry correlation screen with ordinary flattening
and slice-rank screens. The test does not apply to one particular RHS.
"""

import math
from itertools import product
import argparse
from pathlib import Path
import numpy as np
import scipy.linalg as la
from full import configuration, write, prepare, molecular, molecule, norm
from dense import dense, native_action
from deltak.atg import H as POWER


def tails(X):
    s = np.linalg.svd(X, compute_uv=False)
    z = np.sum(s.reshape(-1, s.shape[-1]) ** 2, axis=0)
    return np.sqrt(np.r_[np.cumsum(z[::-1])[::-1], 0.0])


def lower_table(Z):
    # Z[i,a,j,b]. Each family of matrix slices partitions all entries.
    m, n, _, _ = Z.shape
    d = n * m
    return [
        tails(Z.reshape(d, d)),
        tails(Z.transpose(0, 3, 2, 1).reshape(d, d)),
        tails(Z.transpose(0, 2, 1, 3).reshape(m * m, n * n)),
        *(tails(np.moveaxis(Z, k, 0).reshape(Z.shape[k], -1)) for k in range(4)),
        tails(Z.transpose(0, 2, 1, 3)),
        tails(Z.transpose(1, 3, 0, 2)),
        *(
            tails(Z.transpose(*p))
            for p in [(0, 1, 2, 3), (0, 3, 2, 1), (2, 3, 0, 1), (2, 1, 0, 3)]
        ),
    ]


def caps(m, n, s, x, y):
    # Each of two terms has two side wires of dimension s.
    # Its diagonal occupied and virtual wires have dimension x and y.
    a = min(m, s * x)
    b = min(n, s * y)
    flat = min(m * n, x * y, m * s * y, n * s * x, a * b) + min(
        m * n, s * s * x * y, m * s * y, n * s * x, a * b
    )
    # For fixed i,a, the first term is sum of s outer products
    # in j,b. The opposite term can have full min(m,n) rank.
    return [
        flat,
        flat,
        2 * s * s,
        2 * a,
        2 * b,
        2 * a,
        2 * b,
        2 * y * min(s, x),
        2 * x * min(s, y),
        *[min(m, n, s) + min(m, n, a, b)] * 4,
    ]


def polar(A):
    U, _, V = np.linalg.svd(A, full_matrices=False)
    return U @ V


def orientation(Z):
    m, n, _, _ = Z.shape
    score = 0.0
    # Any orthogonal product gives a valid witness. These iterations need
    # no global optimality claim. Use the same sum of dimensions on both cuts.
    for u in (np.eye(m), np.diag((-1.0) ** np.arange(m))):
        for _ in range(5):
            v = polar(np.einsum("iajb,ij->ab", Z, u))
            w = np.einsum("iajb,ab->ij", Z, v)
            u = polar(w)
            score = max(score, float(np.sum(u * w)))
    return score


def compare(Z, denominator, targets):
    m, n, _, _ = Z.shape
    d = m * n
    f = float(np.linalg.norm(Z))
    if not f > 1.0e-14:
        raise ArithmeticError("zero target")
    spectral = lower_table(Z)
    cosine = min(1.0, orientation(Z) / (math.sqrt(d) * f))
    options = []
    # Increasing a dimension past its leg size can still affect charges.
    # This is a finite grid of architectures, not an optimization over networks.
    for s, x, y in product(
        range(1, min(12, n, m) + 1), range(1, m + 1), range(1, n + 1)
    ):
        cost = 2 * s * (x * y) ** POWER
        q = min(1.0, cost / d**POWER)
        e = max(0.0, cosine * math.sqrt(1 - q) - math.sqrt(q * (1 - cosine**2)))
        rank = max(
            t[min(r, len(t) - 1)]
            for t, r in zip(spectral, caps(m, n, s, x, y), strict=True)
        )
        options.append((s, x, y, cost, e * f / denominator, rank / denominator))
    summary = {}
    for eps in targets:
        atg = [q for q in options if q[4] > eps + 1.0e-10]
        svd = [q for q in options if q[5] > eps + 1.0e-10]
        more = [q for q in atg if q[5] <= eps]
        summary[str(eps)] = dict(
            atg=len(atg),
            simple=len(svd),
            increment=len(more),
            example=max(more, key=lambda t: t[4]) if more else None,
        )
    largest = max(options, key=lambda t: t[4] - t[5])
    return dict(
        occupied=m,
        virtual=n,
        dimension=d,
        cosine=cosine,
        projected=f,
        denominator=denominator,
        network_options=len(options),
        summary=summary,
        best_difference=largest,
        delta=largest[4] - largest[5],
        max_conditional=max(q[4] for q in options),
    )


def test(A, no, targets):
    d = len(A)
    nv = d // no
    W = la.cho_solve(la.cho_factor(A), np.eye(d))
    out = dict(
        eigenvalues=np.linalg.eigvalsh(A)[[0, -1]],
        inverse_error=norm(W @ A - np.eye(d)),
    )

    def tensor(u, v, table):
        # A,W use (virtual,occupied) order.
        X = np.kron(u, np.eye(no))
        Y = np.kron(v, np.eye(no))
        Z = X.T @ table @ Y
        p = u.shape[1]
        return compare(
            Z.reshape(p, no, p, no).transpose(1, 0, 3, 2),
            float(np.linalg.norm(X.T @ W)),
            targets,
        )

    out["fixed"] = tensor(np.eye(nv), np.eye(nv), W - np.eye(d))
    reduced = np.einsum("aibi->ab", W.reshape(nv, no, nv, no))
    V = np.linalg.eigh(reduced)[1]
    r = nv // 2
    u, v = V[:, :r], V[:, ::-1][:, :r]
    X = (u + v) / math.sqrt(2)
    Y = (u - v) / math.sqrt(2)
    assert norm(X.T @ Y) < 1.0e-11
    out["damped"] = tensor(X, Y, W)
    return out


def run(key, fun, level):
    m = molecule(key)
    mf, info = molecular(m, fun, level)
    C, e, occ = mf.mo_coeff, mf.mo_energy, mf.mo_occ
    o = int(sum(occ > 0))
    gap = e[o:, None] - e[:o]
    K, record = dense(mf, C, o, None, np.float64, cap=1700)
    root = np.sqrt(gap.ravel())
    A = np.eye(len(root)) + K[o * o :, o * o :] / (root[:, None] * root[None, :])
    # Check the dense response against the original operator on normalized probes.
    V = np.random.default_rng(911).normal(size=(5, len(root)))
    V /= np.linalg.norm(V, axis=1)[:, None]
    X = np.zeros((len(V), len(C), o))
    X[:, o:] = (V / root).reshape(len(V), *gap.shape)
    z = native_action(mf, C, occ)(X)[:, o:].reshape(len(V), -1) / root
    err = norm(V @ A.T - V - z)
    if err > 1.0e-8:
        raise ArithmeticError("operator test")
    numbers = test(A, o, [0.0, 0.001, 0.01, 0.025, 0.05, 0.1])
    for k in ("fixed", "damped"):
        w = numbers[k]
        print(
            key,
            fun,
            k,
            "cos",
            w["cosine"],
            "gap",
            w["delta"],
            "increment",
            [q["increment"] for q in w["summary"].values()],
            flush=True,
        )
    return dict(
        config=configuration(m, key, fun, level, None, 3e-10),
        scf=info,
        metadata=record,
        operator_error=err,
        results=numbers,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--case", nargs="+", default=["formaldehyde"])
    p.add_argument("--xc", nargs="+", default=["PBE0", "M06-2X", "TPSSh"])
    p.add_argument("--level", type=int, default=0)
    p.add_argument("--save", type=Path)
    a = p.parse_args()
    prepare()
    rows = [run(key, x, a.level) for key in a.case for x in a.xc]
    if a.save:
        write(a.save, rows)
