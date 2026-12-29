# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Posterior intervals for a pair of mass projections at a minimum or saddle.

The theorems use exact arithmetic. Here all small dense operations, including
signs of eigenvalues, use ordinary binary64. No full spectral endpoint is read.
"""

import math
import numpy as np
from oxygen import sym
from paired import ritz, psi, root_term


def observe(V, Y, saddle):
    row = ritz(V, Y, saddle)
    # Keep the positive eigenvectors in the same measured coordinate frame.
    # The original Ritz routine stores the rotated residual columns.
    if saddle and row["root"] is not None:
        e, O = np.linalg.eigh(sym(V.T @ Y))
        assert np.allclose(e, row["e"], rtol=2e-11, atol=1e-13)
        row.update(O=O[:, 1:], U=(Y - V @ sym(V.T @ Y)) @ O)
    return row


def views(family, saddle):
    return {
        k: observe(family.V, family.image(k), saddle)
        for k in ["light", *family.updates]
    }


def white(B):
    # L L^T=B. A congruence with L^-1 gives ordinary eigenvalues.
    L = np.linalg.cholesky(sym(B))
    return np.linalg.solve(L, np.eye(L.shape[0]))


def generalized(A, B):
    R = white(B)
    return np.linalg.eigvalsh(sym(R @ A @ R.T))


def positive_log(A, B):
    w = generalized(A, B)
    return float(np.log1p(w[w > 0]).sum())


def residual_pair(a, d, need_q=False):
    Z = np.column_stack((a["U"], d["U"]))
    if need_q:
        Q, R = np.linalg.qr(Z, mode="reduced")
    else:
        Q, R = None, np.linalg.qr(Z, mode="r")
    X, Y = np.hsplit(R, 2)
    return Q, X, Y


def L(U, e, t=0):
    return sym((U / (e + t)) @ U.T)


def sumpsi(e, b):
    return math.fsum(psi(e, b))


def separate(e, X, b, G):
    # Lower completion has nonzero eigenvalues from a p-by-p restriction.
    R = np.linalg.qr(np.vstack([np.diag(e), X]), mode="r")
    low = np.linalg.eigvalsh(L(R, e))
    gap = sumpsi(e, b) + sumpsi(np.linalg.eigvalsh(G), b) - sumpsi(low, b)
    if gap < -1e-9:
        raise ArithmeticError("negative individual log correction")
    return max(0.0, gap)


def tail(a, d, u, v, t0, top, terms, order=3):
    # All modes can be used. No numerical rank decision in the bound.
    c = 1 - top / (t0 * (terms + 1) ** 2)
    total = 0.0
    for j in range(order + 1):
        if j < order:
            D = (a * u**j) @ a.T - (d * v**j) @ d.T
            z = np.sum(abs(np.linalg.eigvalsh(sym(D)))) / c
        else:
            z = (np.sum(a**2 @ abs(u) ** j) + np.sum(d**2 @ abs(v) ** j)) / c**2
        total += z / (t0 ** (j + 2) * (2 * j + 3) * terms ** (2 * j + 3))
    return total


def heat(a, d, X, Y, b, terms=8):
    t1 = (2 * math.pi / b) ** 2
    top = max([0.0] + [z["root"][1] for z in (a, d) if z["root"] is not None])
    if not 0 <= top < t1:
        raise ArithmeticError("unresolved thermal pole")
    u, v = a["e"], d["e"]
    base = sumpsi(u, b) - sumpsi(v, b)
    if a["U"].shape[0] == len(u):
        return base, np.zeros(2), np.zeros(2)
    G0, G1 = L(X, u), L(Y, v)
    ind = np.array([-separate(u, X, b, G0), separate(v, Y, b, G1)])
    band = np.zeros(2)
    I = np.eye(X.shape[0])
    for k in range(1, terms + 1):
        t = t1 * k * k
        A, B = L(X, u, t), L(Y, v, t)
        # log det(C+t-A) - log det(C+t-B).
        band += np.array(
            [-positive_log(A - B, G0 + t * I - A), positive_log(B - A, G1 + t * I - B)]
        )
    rem = tail(X, Y, u, v, t1, top, terms)
    band += np.array([-rem, rem])
    return base, band, ind


def lifting(state, X):
    e = state["e"]
    theta = -e[0]
    W = X[:, 1:]
    O = state["O"]
    w = X[:, 0] / math.sqrt(theta)
    Z = W @ O.T
    T = sym((O * e[1:]) @ O.T)
    N = np.block([[np.outer(w, w), Z], [Z.T, T]])
    return dict(
        w=w, N=N, G=L(X, e), theta=theta, W=W, e=e[1:], h=theta / state["root"][1]
    )


def upper(i, j):
    # If x_i >= x_j, (s_i/theta_i)/(s_j/theta_j) - 1 <= the
    # positive trace of a whitened rank-two matrix.
    a, b = i["theta"], j["theta"]
    n = len(i["w"])
    D = np.zeros_like(i["N"])
    D[:n, :n] = i["G"]
    I = np.eye(len(D))
    U = i["N"] + D + a * I
    W = j["N"] + D + b * I
    k = max(1.0, b / a, generalized(W, U)[-1])
    h = i["h"]
    # Schur complement at C=G_j and h=theta_i/U_i.
    Z, e = j["W"], j["e"]
    P = b * np.eye(n) + (Z * (h * b / (e * (b + h * e)))) @ Z.T
    R = white(P)
    z, t = R @ i["w"], R @ j["w"]
    # Only the positive eigenvalue is needed. Work in the two-vector span.
    q = np.linalg.qr(np.column_stack([z, t]), mode="r")
    val = np.linalg.eigvalsh(sym((q * np.array([k, -1.0])) @ q.T))[-1]
    result = math.log1p(max(0.0, val))
    # Optional scalar refinement in shared_roots.md, equation (7).
    alpha = b / (a + np.trace(i["N"] + D))
    det = float(np.linalg.det(q) ** 2) if q.shape == (2, 2) else 0.0
    A = 1 + alpha * (z @ z)
    B = t @ t - k * (z @ z) + alpha * det
    C = k * det
    disc = math.sqrt(B * B + 4 * A * C)
    positive = (disc - B) / (2 * A) if B <= 0 else 2 * C / (B + disc)
    phi1 = max(0.0, np.linalg.eigvalsh(sym((q * np.array([1.0, -1.0])) @ q.T))[-1])
    cutoff = max(phi1, positive)
    if cutoff < 1:
        result = min(result, -math.log1p(-cutoff))
    return result, float(k)


def intersect(*bands):
    lo = max(z[0] for z in bands)
    hi = min(z[1] for z in bands)
    if hi < lo - 2e-10:
        raise ArithmeticError(("inconsistent numerical intervals", lo, hi))
    return np.array([min(lo, hi), max(lo, hi)])


def root_box(a, d, X, Y, b, bell):
    old = root_term(d["root"], b, bell) - root_term(a["root"], b, bell)[::-1]
    if a["root"] is None:
        return old, old, None
    p, q = lifting(a, X), lifting(d, Y)
    right, k1 = upper(q, p)
    left, k0 = upper(p, q)
    log0 = math.log(q["theta"] / p["theta"])
    lr = intersect(
        log0 + np.array([-left, right]), np.log(d["root"]) - np.log(a["root"])[::-1]
    )
    if bell:
        box = lr / 2
    else:
        # At fixed ratio, the log-sine difference is monotone in the
        # overall scale. At fixed scale its only internal extremum is a maximum.
        vals = []
        for t in a["root"]:
            w = t * np.exp(lr)
            if b * math.sqrt(w[1]) / 2 >= math.pi:
                return old, old, dict(k=[k0, k1], log=lr)
            vals.append(root_term(w, b, False) - root_term([t, t], b, False))
        box = np.array([min(x[0] for x in vals), max(x[1] for x in vals)])
    return intersect(box, old), old, dict(k=[k0, k1], log=lr)


def estimate(a, d, b, bell=False, terms=8):
    _, X, Y = residual_pair(a, d)
    value, band, ind = heat(a, d, X, Y, b, terms)
    r, r0, info = root_box(a, d, X, Y, b, bell)
    h = intersect(band, ind)
    return dict(
        log_rho=value + h + r,
        heat=h,
        heat_only=band,
        separate_heat=ind,
        mode=r,
        separate_mode=r0,
        separate=value + ind + r0,
        root=info,
        compressed=value,
    )


def common_direction(a, d, b):
    # Heuristic only. Choose the complement direction of largest absolute
    # change of the first shifted Schur matrix.
    Q, X, Y = residual_pair(a, d, True)
    t = (2 * math.pi / b) ** 2
    A = L(X, a["e"], t) - L(Y, d["e"], t)
    w, V = np.linalg.eigh(A)
    return Q @ V[:, np.argmax(abs(w))]
