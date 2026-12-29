# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Deterministic necessary tests for the fixed-background model of TWO-TERM.md.

W is the dense inverse, with virtual-major, occupied-minor order. Each pair
is (occupied_output_vector, occupied_input_vector). Vectors are normalized.
The caller checks the supplied Hessian, inverse accuracy, and the hypotheses
of the budget classification. No quantities below have directed rounding.
False means unresolved. All functions are independent of PySCF and file I/O.
"""

from itertools import product
import warnings

import numpy as np
from scipy.optimize import OptimizeWarning, linprog


def _real(a):
    if not np.isrealobj(a):
        raise ValueError("Real data required")
    b = np.asarray(a, dtype=np.float64)
    if not np.isfinite(b).all():
        raise ValueError("Nonfinite data")
    return b


def _unit(a):
    a = _real(a)
    norm = np.linalg.norm(a)
    if a.ndim != 1 or not 0 < norm < np.inf:
        raise ValueError("Nonzero finite vector required")
    return a / norm


def _sym(a):
    return (a + a.T) * 0.5


def _data(W, pairs, n, tau, guard):
    W = _real(W)
    if W.ndim != 2 or W.shape[0] != W.shape[1] or len(pairs) != n:
        raise ValueError("Expected square W and the stated number of pairs")
    if not (0 <= tau < 1 and 0 <= guard < np.inf):
        raise ValueError("Invalid tolerance or guard")
    p = np.stack([[_unit(l), _unit(r)] for l, r in pairs])
    o = p.shape[-1]
    v, rem = divmod(len(W), o)
    if rem or not v:
        raise ValueError("Inconsistent dimensions")
    L = np.einsum("aip,ji->jap", W.reshape(v, o, v * o), p[:, 0])
    B = L @ L.transpose(0, 2, 1)
    C = np.einsum("jabi,ji->jab", L.reshape(n, v, v, o), p[:, 1])
    C -= np.einsum("ji,ji->j", p[:, 0], p[:, 1])[:, None, None] * np.eye(v)
    return p, L, B, C


def positive_margin(wmin, wmax, tau):
    """Strictly positive output implies sym(T)>0 under the stated spectral bounds."""
    if not (0 < wmin <= wmax < np.inf and 0 <= tau < 1):
        raise ValueError("Supply positive eigenvalue bounds on W")
    mu = min(wmax, max(wmin, 1 + 0.5 * tau**2 * (wmin + wmax)))
    diff = (mu - 1)**2 - tau**2 * ((wmin + wmax) * mu - wmin * wmax)
    return min(wmin - 1, diff)


def _cover(P, b, depth, guard):
    """Require > b positive eigenvalues at every t. P holds Bernstein controls."""
    stack = [(0.0, 1.0, 0, *P)]
    cells = []
    while stack:
        lo, hi, level, A, B, C = stack.pop()
        left, right = (A + B) / 2, (B + C) / 2
        mid = (left + right) / 2
        d, Q = np.linalg.eigh(_sym(mid))
        Q = Q[:, -(b + 1):]
        m = min(float(np.linalg.eigvalsh(_sym(Q.T @ H @ Q))[0])
                for H in (A, B, C))
        if m > guard:
            cells.append((lo, hi, m))
            continue
        t = (lo + hi) / 2
        if level >= depth or d[-(b + 1)] <= guard:
            return dict(excluded=False, unresolved_interval=(lo, hi),
                        center=t, center_eigenvalue=float(d[-(b + 1)]))
        stack.append((t, hi, level + 1, right, C))
        stack.append((lo, t, level + 1, A, left))
    return dict(excluded=True, cells=cells, minimum=min(c[2] for c in cells))


def pencil(W, pairs, tau, b=18, depth=10, guard=1e-11, positive=False):
    """Exclude one product plus a correction of common virtual support <= b.

    positive=True requires a separate proof of sym(T)>0 and identical left
    and right vectors within each pair. It discards one impossible sign.
    """
    p, L, B, C = _data(W, pairs, 2, tau, guard)
    if not (isinstance(b, (int, np.integer)) and 0 <= b < B.shape[1]
            and isinstance(depth, (int, np.integer)) and 0 <= depth <= 30):
        raise ValueError("Invalid support dimension or subdivision depth")
    if positive and not np.array_equal(p[:, 0], p[:, 1]):
        raise ValueError("Sign reduction requires diagonal contractions")
    P0, P1 = C @ C.transpose(0, 2, 1) - tau**2 * B
    result = {}
    for s in ([-1] if positive else [-1, 1]):
        if np.array_equal(p[0, 1], p[1, 1]):
            K = s * _sym(L[0] @ L[1].T)
        elif np.array_equal(p[0, 0], p[1, 0]):
            K = s * (p[0, 1] @ p[1, 1]) * B[0]
        else:
            K = (B[0] + B[1]) / 2
        Pm = s * _sym(C[0] @ C[1].T) - tau**2 * K
        result[s] = _cover((P0, Pm, P1), b, depth, guard)
    return dict(excluded=all(z["excluded"] for z in result.values()),
                support=int(b), signs=result)


def _witness(p, signed, B, tau):
    """Choose x,y for a trial convex combination. Validity needs no optimality."""
    M = np.einsum("i,iab->ab", p, signed)
    P = M @ M.T
    H = np.einsum("i,iab->ab", p, B)
    best = None
    for _ in range(4):
        x = np.linalg.eigh(_sym(P - tau**2 * H))[1][:, -1]
        y = M.T @ x
        if np.linalg.norm(y) == 0:
            y = x.copy()
        y = _unit(y)
        h = np.sqrt(np.maximum(0.0, np.einsum("a,iab,b->i", x, B, x)))
        row = np.einsum("a,iab,b->i", x, signed, y) - tau * h
        score = float(row @ p)
        if best is None or score > best[0]:
            best = (score, row, x, y)
        if h.min() <= 0:
            break
        H = (p @ h) * np.einsum("i,iab->ab", p / h, B)
    return best[1:]


def _simplex(signed, B, tau, steps, guard):
    n = len(signed)
    cuts = [_witness(p, signed, B, tau) for p in np.eye(n)]
    for _ in range(steps):
        A = np.stack([c[0] for c in cuts])
        # min z subject to A p <= z, p >= 0, sum p = 1.
        with warnings.catch_warnings():
            warnings.filterwarnings(
                "ignore",
                message=(r"^Unrecognized options detected: \{"
                         r"(?:'threads': 1(?:, 'parallel': False)?|'parallel': False)"
                         r"\}\. These will be passed to HiGHS verbatim\.$"),
                category=OptimizeWarning,
            )
            res = linprog(np.r_[np.zeros(n), 1.0],
                          A_ub=np.column_stack([A, -np.ones(len(A))]),
                          b_ub=np.zeros(len(A)), A_eq=[np.r_[np.ones(n), 0.0]],
                          b_eq=[1.0], bounds=[(0, None)] * n + [(None, None)],
                          method="highs", options={"threads": 1, "parallel": False})
        if not res.success:
            return dict(excluded=False, reason=str(res.message))
        # Only the explicitly reconstructed convex average proves exclusion.
        q = np.maximum(0.0, -res.ineqlin.marginals)
        if q.sum() > 0:
            q /= q.sum()
            lower = q @ A
            if lower.min() > guard:
                return dict(excluded=True, margins=lower.tolist(),
                            witnesses=[(float(w), x.tolist(), y.tolist())
                                       for w, (_, x, y) in zip(q, cuts) if w > 0])
        p = np.maximum(0.0, res.x[:n])
        p /= p.sum()
        cut = _witness(p, signed, B, tau)
        if cut[0] @ p <= guard:
            return dict(excluded=False, trial=p.tolist())
        cuts.append(cut)
    return dict(excluded=False, reason="cut limit")


def two_products(W, pairs, tau, steps=32, guard=1e-10):
    """Three occupied contractions. Exclusion applies to any two products."""
    _, _, B, C = _data(W, pairs, 3, tau, guard)
    results = []
    for s, t in product((-1, 1), repeat=2):
        signs = np.array([1, s, t])
        row = _simplex(signs[:, None, None] * C, B, tau, steps, guard)
        results.append(dict(signs=signs.tolist(), **row))
    return dict(excluded=all(z["excluded"] for z in results), cases=results)
