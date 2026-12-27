"""Optional two-pair screen and protected DF channels for the residual response.

The network score is an obstruction to a *uniform* approximation, never a
lower bound on CPU time or the cost of applying K to a single density.
See THEORY.md. The screen is evaluated numerically in double precision.
"""

import numpy as np
from pyscf import lib


def network_floor(m, n, cosine_lower, error):
    """Square placement, two crossing shared labels. Return a budget lower bound."""
    if min(m, n) < 1 or not (0 <= error < 1):
        raise ValueError("invalid block dimensions or relative error")
    c = np.clip(cosine_lower, 0.0, 1.0)
    gain = np.maximum(0.0, c * np.sqrt(1.0 - error**2) - error * np.sqrt(1.0 - c * c))
    return (m * n) ** (1.0 / np.sqrt(2.0)) * gain**2


def atom_screen(packed, overlap, groups, *, budget=4.0, error=0.10):
    """Obtain the identity-pair witnesses and lower bounds without any n^4 table."""
    n = len(overlap)
    ii = np.arange(n)
    diag = np.diag(overlap)
    if np.any(diag <= 0):
        raise ValueError("overlap diagonal is not positive")
    w, norms, sizes = [], [], []
    for a, b in groups:
        a, b = int(a), int(b)
        if not 0 <= a < b <= n:
            raise ValueError("invalid atom slice")
        idx = ii[a:b]
        sizes.append(b - a)
        w.append(packed[:, idx * (idx + 1) // 2 + idx] @ (1.0 / diag[idx]))
        i, j = np.tril_indices(b - a)
        i, j = i + a, j + a
        part = packed[:, i * (i + 1) // 2 + j]
        scale = np.where(i == j, 1.0, 2.0) / (diag[i] * diag[j])
        # ||A^T B||_F^2 <= ||A^T A||_F ||B^T B||_F, sharper than
        # ||A||_F^2 ||B||_F^2. The small self Gram is exact on A=B.
        part = part * np.sqrt(scale)
        norms.append(float(np.linalg.norm(part.T @ part)))
    sizes = np.array(sizes)
    w = np.column_stack(w)
    norm = np.sqrt(sizes * np.array(norms))
    denom = norm[:, None] * norm[None, :]
    cos_lb = np.divide(np.abs(w.T @ w), denom, out=np.zeros_like(denom), where=denom > 0.0)
    floor = np.zeros_like(cos_lb)
    for i, m in enumerate(sizes):
        for j, k in enumerate(sizes):
            if m >= 2 and k >= 2:
                floor[i, j] = network_floor(int(m), int(k), cos_lb[i, j], error)
    return w, floor, np.max(floor, axis=1) > budget * (1.0 + 1.0e-10)


class ProtectedResponse:
    """Project the DF Coulomb Gram matrix onto selected atom trace probes."""

    def __init__(self, packed, overlap, groups, budget=4.0, error=0.10, all_groups=False):
        if all_groups:
            # The all-atoms control must not pay the cost of running the screen.
            diag = np.diag(overlap)
            idx = np.arange(len(diag))
            charges = packed[:, idx * (idx + 1) // 2 + idx] / diag
            w = np.column_stack([charges[:, a:b].sum(axis=1) for a, b in groups])
            selected = np.ones(w.shape[1], dtype=bool)
            floor = np.zeros((len(selected), len(selected)))
        else:
            w, floor, selected = atom_screen(packed, overlap, groups, budget=budget, error=error)
        self.report = dict(
            budget=float(budget),
            relative_error=float(error),
            lower_bounds=floor.tolist(),
            all_groups=bool(all_groups),
            selected=np.flatnonzero(selected).tolist(),
        )
        self.z = None
        self.gain = 1.0
        if not selected.any():
            self.report.update(rank=0, tail_multiplier=1.0)
            return
        u, values, _ = np.linalg.svd(w[:, selected], full_matrices=False)
        q = u[:, values > 1.0e-12 * values[0]]
        z = q.T @ packed
        self.z = lib.unpack_tril(np.ascontiguousarray(z))
        # Norm loss in normalized AO coordinates, used only to scale a trial
        # tolerance. This is not an SCF or a floating-point certificate.
        i, j = np.tril_indices(len(overlap))
        diag = np.diag(overlap)
        weights = np.where(i == j, 1.0, 2.0) / (diag[i] * diag[j])

        def mass(b):
            return float(np.einsum("pi,pi->i", b, b) @ weights)

        loss = max(0.0, 1.0 - mass(z) / mass(packed))
        self.gain = 1.0 / max(loss, 0.25)
        self.report.update(
            rank=int(q.shape[1]),
            residual_mass_fraction=loss,
            residual_trace_fraction=float(
                np.linalg.norm(w[:, selected] - q @ (q.T @ w[:, selected]))
                / np.linalg.norm(w[:, selected])
            ),
            tail_multiplier=float(self.gain),
        )

    def __call__(self, delta):
        """Apply the protected part of the exact exchange map to a density tail."""
        if self.z is None:
            raise RuntimeError("no protected modes")
        return ((self.z @ delta) @ self.z).sum(axis=0)


class CollectiveResponse:
    """Protect a single global AO trace, optionally fitting the remaining diagonals."""

    def __init__(self, packed, overlap, root, gram, budget=4.0, error=0.10, *, schur=True):
        n = len(overlap)
        idx = np.arange(n)
        diag = np.diag(overlap)
        w = packed[:, idx * (idx + 1) // 2 + idx] @ (1.0 / diag)
        i, j = np.tril_indices(n)
        weights = np.where(i == j, 1.0, 2.0) / (diag[i] * diag[j])
        mass = float(np.einsum("pi,pi->i", packed, packed) @ weights)
        # ||A.T A||_F <= ||A||_F^2 for normalized, vectorized factors A.
        w2 = float(w @ w)
        cosine = w2 / (n * mass) if mass > 0.0 else 0.0
        floor = float(network_floor(n, n, cosine, error))
        self.report = dict(
            budget=float(budget),
            relative_error=float(error),
            lower_bounds=[[floor]],
            selected=[],
            collective=True,
            schur=bool(schur),
            cosine_lower=float(cosine),
            rank=0,
            tail_multiplier=1.0,
        )
        self.z = self.g_res = None
        self.gain = 1.0
        if w2 == 0.0 or floor <= budget * (1.0 + 1.0e-10):
            return
        q = w / np.sqrt(w2)
        z = q @ packed
        self.z = lib.unpack_tril(np.ascontiguousarray(z))
        loss = max(0.0, 1.0 - float(z**2 @ weights) / mass)
        self.gain = 1.0 / max(loss, 0.25)
        if schur:
            # Each residual factor must have zero trace against diag(1/S_ii).
            # In the basis {root e_i e_i.T root} the trace functional is h.
            # Projecting on both sides preserves the protected partial trace.
            a = np.diag(self.z) / diag
            h = (root**2).T @ (1.0 / diag)
            h /= np.linalg.norm(h)
            residual = gram - np.outer(a, a)
            row = residual @ h
            row -= 0.5 * (row @ h) * h
            self.g_res = residual - np.outer(row, h) - np.outer(h, row)
            self.root = root
        self.report.update(
            selected=[0],
            rank=1,
            residual_mass_fraction=loss,
            residual_trace_fraction=float(np.linalg.norm(w - q * (q @ w)) / np.sqrt(w2)),
            tail_multiplier=float(self.gain),
        )

    def __call__(self, delta, x=None):
        if self.z is None:
            raise RuntimeError("no protected modes")
        result = self.z @ delta @ self.z
        if self.g_res is not None:
            if x is None:
                x = self.root @ delta @ self.root
            result += self.root @ (self.g_res * x) @ self.root
        return result
