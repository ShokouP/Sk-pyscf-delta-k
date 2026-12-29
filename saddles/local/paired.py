# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Local isotope updates on a common internal space.
Assumes the exact indices of the light and heavier matrices. The inequalities
are evaluated numerically in double precision without directed rounding.
"""

import math
import numpy as np
from oxygen import frames, sym


def orth(X, Q=None, tol=2e-12):
    """Remove an existing space. SVD drops near-dependent residuals."""
    if Q is not None:
        for _ in range(2):
            X = X - Q @ (Q.T @ X)
    u, s, _ = np.linalg.svd(X, full_matrices=False)
    return u[:, s > tol]


def invsqrt(A):
    w, V = np.linalg.eigh(sym(A))
    assert w[0] > 0
    return (V / np.sqrt(w)) @ V.T


class Family:
    """Inputs to 'action' and its results are Cartesian vectors in columns.
    An action on each of b vectors counts as b, even in one matrix call.
    """

    def __init__(self, action, xyz, reference, labels, sites):
        R, B = frames(xyz, reference)
        self.B = B
        self.dim = B.shape[1]
        self.action = action
        S = orth(B.reshape(len(reference), 3, -1)[sites].reshape(-1, self.dim).T)
        self.seed = S
        KR = action(R)
        KBS = action(B @ S)
        self.calls = R.shape[1] + S.shape[1]
        self.V = S.copy()
        self.Y = B.T @ KBS
        self.width = [S.shape[1]]
        self.updates = {}
        for name, mass in labels.items():
            if name == "light":
                assert np.array_equal(mass, reference)
                continue
            M = np.repeat(mass, 3)[:, None]
            X = -np.linalg.solve(R.T @ (M * R), R.T @ (M * (B @ S)))
            Z = B @ S + R @ X
            T = invsqrt(Z.T @ (M * Z))
            # New mass-orthonormal basis is B + J S^T.
            J = Z @ T - B @ S
            KJ = (KBS + KR @ X) @ T - KBS
            C = B + J @ S.T
            assert np.linalg.norm(C.T @ (M * C) - np.eye(self.dim)) < 1e-10
            assert np.linalg.norm(R.T @ (M * C)) < 1e-10
            self.updates[name] = (B.T @ KJ, sym(J.T @ KJ))

    def add(self, directions, limit=None):
        W = orth(directions, self.V)
        if limit is not None:
            W = W[:, :limit]
        if not W.shape[1]:
            return False
        self.V = np.column_stack([self.V, W])
        self.Y = np.column_stack([self.Y, self.B.T @ self.action(self.B @ W)])
        self.width.append(W.shape[1])
        self.calls += W.shape[1]
        assert self.V.shape[1] <= self.dim
        return True

    def image(self, name):
        if name == "light":
            return self.Y
        U, C = self.updates[name]
        S = self.seed
        V = self.V
        k = S.T @ V
        return self.Y + U @ k + S @ (U.T @ V + C @ k)

    def states(self, saddle, sharp=True):
        return {
            tag: ritz(self.V, self.image(tag), saddle, sharp)
            for tag in ["light", *self.updates]
        }


def ritz(V, Y, saddle, sharp=True):
    T = sym(V.T @ Y)
    e, X = np.linalg.eigh(T)
    p = V.shape[1]
    Z = Y - V @ T
    W = Z @ X
    r = W[:, 0]
    ans = dict(e=e, U=W, root=None, negative=None, res=r)
    if not saddle:
        if e[0] <= 0:
            raise ArithmeticError("Expected positive restriction")
        return ans
    if e[0] >= -1e-12:
        return ans
    if p > 1 and e[1] <= 0:
        raise ArithmeticError("Index larger than one")
    theta = -e[0]
    upper = theta + (r @ r) / theta
    ans["simple"] = upper
    if sharp:
        # Smallest admissible completion has the same nonzero eigenvalues as
        # R inv(T) R^T for Y=Q R. Every higher completion is Loewner larger.
        R = np.linalg.qr(Y, mode="r")
        u = -np.linalg.eigvalsh(sym((R @ X / e) @ (R @ X).T))[0]
        assert u >= theta - 5e-12
        upper = max(theta, min(u, upper))
    ans["root"] = np.array([theta, upper])
    ans["negative"] = V @ X[:, 0]
    return ans


def psi(e, b):
    z = (b / 2) * np.sqrt(abs(e))
    y = np.ones_like(e)
    k = e > 0
    y[k] = np.sinh(z[k]) / z[k]
    k = e < 0
    if np.any(z[k] >= math.pi):
        raise ValueError("Shift below the unknown negative pole")
    y[k] = np.sin(z[k]) / z[k]
    return np.log(y)


def root_term(root, b, bell):
    if root is None:
        return np.zeros(2)
    l, h = root
    if bell:
        return np.log(root) / 2
    v = b * np.sqrt(root) / 2
    assert 0 < v[0] <= v[1] < math.pi
    y = np.sin(v)
    return np.log([min(y), 1.0 if v[0] <= math.pi / 2 <= v[1] else max(y)]) - math.log(
        b / 2
    )


def schur(a, d, first, top, terms=8, power=3):
    """Error in the light minus heavy log determinant sums at positive shifts.
    The pre-compressed tail block is common, the two off-diagonal blocks may differ.
    """
    if not 0 <= top < first:
        raise ValueError("First thermal shift not certified")
    X, Y = a["U"], d["U"]
    u, v = a["e"], d["e"]
    dim = X.shape[0] - len(u)
    if not dim:
        return np.zeros(2)
    rank = min(dim, 2 * len(u))
    r = math.sqrt(rank)
    band = np.zeros(2)
    for j in range(1, terms + 1):
        t = first * j * j
        diff = (Y / (t + v)) @ Y.T - (X / (t + u)) @ X.T
        band += (np.trace(diff) + np.array([-r, r]) * np.linalg.norm(diff)) / (
            2 * (t - top)
        )
    # Absolute tail from a finite geometric identity and an integral bound.
    c = 1 - top / (first * (terms + 1) ** 2)
    rem = 0.0
    for k in range(power + 1):
        if k < power:
            diff = (Y * (v**k)) @ Y.T - (X * (u**k)) @ X.T
            factor = r * np.linalg.norm(diff) / c
        else:
            factor = sum(np.sum(Z**2 @ abs(e) ** k) for Z, e in ((X, u), (Y, v))) / c**2
        rem += factor / (first ** (k + 2) * (2 * k + 3) * terms ** (2 * k + 3))
    return band + np.array([-rem, rem])


def bound(a, d, b, bell=False):
    """Log rho_light->heavy. Translation/rotation use the frequency product convention."""
    first = (2 * math.pi / b) ** 2
    top = max(0.0, *[h["root"][1] if h["root"] is not None else 0.0 for h in [a, d]])
    err = schur(a, d, first, top)
    value = math.fsum(psi(a["e"], b) - psi(d["e"], b))
    mode = root_term(d["root"], b, bell) - root_term(a["root"], b, bell)[::-1]
    return dict(log_rho=value + err + mode, compressed=value, schur=err, root_term=mode)


def span(X):
    return float(X[1] - X[0])


def summaries(states, b, saddle):
    if saddle and any(t["root"] is None for t in states.values()):
        return None
    first = (2 * math.pi / b) ** 2
    if saddle and max(t["root"][1] for t in states.values()) >= first:
        return None
    return {k: bound(states["light"], v, b) for k, v in states.items() if k != "light"}
