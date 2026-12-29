"""Conditional minimax residual. Assumes a positive spectrum in the stated interval."""

from __future__ import annotations
import math
import numpy as np


def dot(x, y):
    return float(np.vdot(x, y).real)


def sym(x):
    return (x + x.T) * 0.5


def interval(V, Y, m, M):
    """Dense exact-data diagnostic. Caller must check data compatibility."""
    n = V.shape[0]

    def end(c):
        W = Y - c * V
        return sym(
            c * np.eye(n) + W @ np.linalg.pinv(sym(V.T @ W), hermitian=True) @ W.T
        )

    A, B = end(m), end(M)
    if (
        not (0 < m <= M)
        or np.linalg.eigvalsh(B - A)[0] < -2e-9 * M
        or max(np.linalg.norm(h @ V - Y) for h in (A, B))
        > 1e-8 * (1 + np.linalg.norm(Y))
    ):
        raise ValueError("Inconsistent columns or ill-conditioned diagnostic")
    return (B + A) / 2, (B - A) / 2


def dense(C, D, b, certificate=False):
    """General C,D formula and optional pair of worst completions."""
    w, V = np.linalg.eigh(D)
    if w[0] < -1e-10 or np.linalg.eigvalsh(C - D)[0] <= 0:
        raise ValueError("A positive definite lower end and PSD width are required")
    lam = max(0.0, w[-1])
    L = lam * np.eye(len(w)) - D
    x = np.linalg.solve(C + L @ np.linalg.solve(C, D), b)
    z = np.linalg.solve(C, D @ x)
    rho2 = lam * dot(b, z)
    if not certificate:
        return x, max(0.0, rho2)
    S = (V * np.sqrt(w.clip(min=0))) @ V.T
    u = S @ x
    if np.linalg.norm(u) < 1e-13:
        return x, max(0.0, rho2), [(1.0, C)]
    v = V[:, -1]
    t = S @ z
    center = dot(v, t)
    width = math.sqrt(center**2 + dot(u, u) - dot(t, t))
    lo, hi = center - width, center + width
    pair = []
    for alpha, prob in ((lo, hi / (hi - lo)), (hi, -lo / (hi - lo))):
        diff = u + t - alpha * v
        Q = np.eye(len(b))
        if np.linalg.norm(diff) > 1e-14 * np.linalg.norm(u):
            Q -= 2 * np.outer(diff, diff) / dot(diff, diff)
        pair.append((prob, sym(C + S @ Q @ S)))
    return x, max(0.0, rho2), pair


class Tail:
    """One MR vector plus two Gauss-Radau coefficients. No implicit matvecs."""

    def __init__(self, x, m=0.5, M=5.0):
        if not (0 < m <= M < np.inf):
            raise ValueError("Invalid spectral interval")
        self.m, self.M = m, M
        self.mu, self.nu = 1.0 / m, 1.0 / M
        self.mr = np.zeros_like(x)
        self.kappa = 0.0
        self.k = 0
        self.n = x.size
        self.failure = None
        self.last = 0.0

    def update(self, x, alpha, beta):
        self.k += 1
        self.kappa = beta * (1 + self.kappa)
        self.mr += (x - self.mr) / (1 + self.kappa)
        self.last = alpha
        if self.failure is not None:
            return
        if beta == 0:
            self.failure = "solved"
            return
        p, q = self.mu - alpha, self.nu - alpha
        c, d = self.m * p + beta, self.M * q + beta
        if not (0 < p and 0 < c and q < 0 and d < 0):
            self.failure = "endpoint sign"
            return
        self.mu, self.nu = p / c, q / d
        if not (
            1 / self.M <= self.nu <= self.mu <= 1 / self.m
            and (self.mu - self.nu) * (1 + self.kappa)
            <= 1 / self.m - 1 / self.M + 2e-13 / self.m
        ):
            self.failure = "endpoint order or width"

    def coefficients(self):
        B = self.M - self.m if self.n > self.k + 1 else 1 / self.nu - 1 / self.mu
        q0 = (self.mu - self.nu) * B
        omega = q0 / (4 + q0)
        v = 2 * (self.mu + self.nu) / (4 + q0)
        return omega, v

    def best(self, x, p, rz):
        if self.failure is not None:
            return x, None
        omega, v = self.coefficients()
        T = 1 + omega * self.kappa
        ans = x + (omega * (1 + self.kappa) / T) * (self.mr - x) + (v / T) * p
        return ans, math.sqrt(max(0.0, omega * rz / T))

    def variants(self, x, p, rz):
        base = {
            "cg": x,
            "mr": self.mr,
            "unit": x + p,
            "last": x + self.last * p,
            "mr_fixed": self.mr + (2 / ((self.m + self.M) * (1 + self.kappa))) * p,
        }
        best, rho = self.best(x, p, rz)
        if self.failure is not None:
            return {
                **base,
                **{k: x for k in ("center", "harmonic", "line", "mr_line", "best")},
            }, rho
        _, v = self.coefficients()
        return {
            **base,
            "center": x + ((self.mu + self.nu) / 2) * p,
            "harmonic": x + (2 * self.mu * self.nu / (self.mu + self.nu)) * p,
            "line": x + v * p,
            "mr_line": self.mr + (v / (1 + self.kappa)) * p,
            "best": best,
        }, rho


def iterate(op, r, maxsteps=12, m=0.5, M=5.0):
    """Preconditioned CG, emitting snapshots. 'r' is the input gradient / 2 in norm.
    Arrays are valid until the iterator advances. Preconditioner is op.den.
    """
    x = np.zeros_like(r)
    h = -r.copy()
    z = h / op.den
    p = z.copy()
    rz = dot(h, z)
    if rz == 0:
        return
    tail = Tail(x, m, M)
    for _ in range(maxsteps):
        y = op.apply(p)
        curvature = dot(p, y)
        if not np.isfinite(curvature) or curvature <= 0:
            raise ArithmeticError("nonpositive curvature")
        alpha = rz / curvature
        x += alpha * p
        h -= alpha * y
        z = h / op.den
        val = dot(h, z)
        beta = val / rz
        p = z + beta * p
        rz = val
        tail.update(x, alpha, beta)
        yield x, p, rz, h, tail
        if rz == 0:
            break
