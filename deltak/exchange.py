"""Mixed-precision exchange updates for real spin-summed AO densities.

The pair tensor must be the real, metric-orthogonalized, lower-packed
three-index tensor used by PySCF DF. No transformations of raw Coulomb
integrals or user-owned arrays are performed in place.
"""

from collections import Counter
from time import perf_counter

import numpy as np
from pyscf import lib


def dot(a, b):
    return float(np.einsum("ij,ji->", a, b))


class DeltaK:
    """One mutable cache per fixed molecule and basis, used by one SCF at a time.

    The reference is the *represented* density, not the last requested one.
    Only the retained part of an increment is committed to the state.
    A Löwdin-coordinate Schur model predicts the uncommitted tail.
    """

    def __init__(
        self,
        packed,
        overlap,
        *,
        cap_mb=384,
        rank_fraction=0.75,
        policy="incremental",
        groups=None,
        budget=4.0,
        screen_error=0.10,
    ):
        if policy not in (
            "incremental",
            "rebuild",
            "witness",
            "all_traces",
            "collective",
            "one_trace",
        ):
            raise ValueError("unknown exchange policy")
        if not 0 <= screen_error < 1 or not budget >= 0:
            raise ValueError("need 0 <= screen_error < 1 and a nonnegative budget")
        if not (0 <= rank_fraction <= 1):
            raise ValueError("rank_fraction must be in [0,1]")
        if not isinstance(packed, np.ndarray) or packed.ndim != 2:
            raise ValueError("an in-memory DF tensor is required")
        n = len(overlap)
        p, width = packed.shape
        size = n * n * p * 4
        if size > cap_mb * 1e6:
            raise MemoryError(f"expanded factors require {size / 1e6:.1f} MB")
        if (
            width != n * (n + 1) // 2
            or p < 1
            or n < 2
            or packed.dtype != np.float64
            or overlap.shape != (n, n)
            or not np.isrealobj(overlap)
        ):
            raise ValueError("invalid packed DF or overlap matrix")
        self.policy = policy
        self.rank_fraction = rank_fraction
        self.n = n
        self.p = p
        self.mb = size / 1.0e6
        self.counts = Counter()
        self.log = []
        t = perf_counter()
        # Layout allows both the per-auxiliary multiplication and the
        # symmetric rank-k update to run as BLAS operations without a shuffle.
        buf = np.empty((n, p, n), dtype=np.float32)
        for i in range(0, p, 32):
            block = lib.unpack_tril(np.ascontiguousarray(packed[i : i + 32]))
            buf[:, i : i + 32, :] = block.transpose(1, 0, 2)
        self.b = buf.reshape(n * p, n)
        self.fresh = False
        self.protected = None
        if policy != "rebuild":
            eig, u = np.linalg.eigh(overlap)
            if eig[0] <= 1.0e-9 or not np.isfinite(eig).all():
                raise ValueError("overlap is singular or ill-conditioned")
            self.condition = float(eig[-1] / eig[0])
            self.s = (u * np.sqrt(eig)) @ u.T
            self.i = (u / np.sqrt(eig)) @ u.T
            ii = np.arange(n)
            z = packed[:, ii * (ii + 1) // 2 + ii] / np.diag(overlap)
            self.g = z.T @ z
            if policy in ("witness", "all_traces"):
                from .witness import ProtectedResponse

                self.protected = ProtectedResponse(
                    packed,
                    overlap,
                    groups,
                    budget=budget,
                    error=screen_error,
                    all_groups=policy == "all_traces",
                )
            if policy in ("collective", "one_trace"):
                from .witness import CollectiveResponse

                self.protected = CollectiveResponse(
                    packed,
                    overlap,
                    self.s,
                    self.g,
                    budget=budget,
                    error=screen_error,
                    schur=policy == "collective",
                )
        self.setup_s = perf_counter() - t
        self.ref = self.k = None

    def _contract(self, c):
        if not c.shape[1]:
            return np.zeros((self.n, self.n), dtype=np.float64)
        z = (self.b @ np.ascontiguousarray(c, dtype=np.float32)).reshape(self.n, -1)
        return (z @ z.T).astype(np.float64)

    def _signed(self, u, w):
        pos = w > 0
        neg = w < 0
        if len(w) <= 24 and pos.any() and neg.any():
            # For small signed updates, stream the integral tensor only once.
            c = np.ascontiguousarray(u * np.sqrt(np.abs(w)), dtype=np.float32)
            z = (self.b @ c).reshape(self.n, -1, len(w))
            zs = z * np.sign(w).astype(np.float32)
            k = z.reshape(self.n, -1) @ zs.reshape(self.n, -1).T
            return (k.astype(np.float64) + k.T) * 0.5
        return self._contract(u[:, pos] * np.sqrt(w[pos])) - self._contract(
            u[:, neg] * np.sqrt(-w[neg])
        )

    def anchor(self, d, k):
        """Replace the accumulated result by an externally computed FP64 build."""
        self.ref = np.array(d, dtype=np.float64, copy=True)
        self.k = np.array(k, dtype=np.float64, copy=True)
        self.fresh = True
        self.counts["native"] += 1

    def _reset(self, d, c):
        if c is None:
            w, u = np.linalg.eigh(d)
            take = np.abs(w) > 1.0e-13
            k = self._signed(u[:, take], w[take])
            r = int(take.sum())
        else:
            k = self._contract(c)
            r = c.shape[1]
        self.k = k
        self.fresh = False
        self.ref = np.array(d, copy=True)
        return k, "build", r, 0.0

    def _step(self, d, c, tol):
        if self.ref is None:
            return self._reset(d, c)
        if np.array_equal(d, self.ref):
            return self.k, "reuse", 0, 0.0
        if self.policy == "rebuild" or c is None:
            return self._reset(d, c)
        delta = d - self.ref
        x = self.s @ delta @ self.s
        norm = float(np.linalg.norm(x))
        projected = self.protected is not None and self.protected.z is not None
        if projected:
            tol *= self.protected.gain
        if norm > max(0.04, 40 * tol):
            return self._reset(d, c)
        rank = 0
        if norm > tol:
            # Spectral truncation minimizes the Frobenius error at each rank.
            w, v = np.linalg.eigh(x)
            order = np.argsort(w * w)
            discard = int(np.searchsorted(np.cumsum(w[order] ** 2), tol**2, side="right"))
            keep = order[discard:]
            rank = len(keep)
            protect = self.condition >= 1.0e5 and self.fresh and norm <= 0.002
            if not protect and rank > int(self.rank_fraction * c.shape[1]):
                return self._reset(d, c)
            w, v = w[keep], v[:, keep]
            u = self.i @ v
            self.k = self.k + self._signed(u, w)
            self.ref += (u * w) @ u.T
            x -= (v * w) @ v.T
            norm = float(np.linalg.norm(x))
        # This term is deliberately never accumulated in the cache.
        if projected:
            if self.policy in ("collective", "one_trace"):
                tail = self.protected(d - self.ref, x)
            else:
                tail = self.protected(d - self.ref)
        else:
            tail = self.s @ (self.g * x) @ self.s
        return self.k + tail, "low_rank" if rank else "tail", rank, norm

    def update(self, dm, tol=2.0e-5):
        """Return unscaled K(D); mo_coeff/mo_occ must be consistent if present.

        The tolerance limits the residual density norm in orthonormal
        coordinates, not an energy, K error or SCF convergence tolerance.
        """
        tic = perf_counter()
        d = np.asarray(dm)
        if (
            d.shape != (self.n, self.n)
            or d.dtype != np.float64
            or not np.isfinite(d).all()
            or not np.allclose(d, d.T, atol=1.0e-11, rtol=0)
            or not 0 <= tol < 1
        ):
            raise ValueError("need a finite real symmetric float64 AO density and 0 <= tol < 1")
        c = None
        if getattr(dm, "mo_coeff", None) is not None:
            occ = np.asarray(dm.mo_occ)
            mask = occ > 0
            c = np.asarray(dm.mo_coeff)[:, mask] * np.sqrt(occ[mask])
            if (
                not np.isrealobj(c)
                or (occ < 0).any()
                or not np.allclose(c @ c.T, d, rtol=1.0e-10, atol=1.0e-11)
            ):
                raise ValueError("inconsistent orbital tags")
        k, kind, r, tail = self._step(d, c, tol)
        out = (k + k.T) * 0.5
        if not np.isfinite(out).all():
            raise FloatingPointError("non-finite exchange build")
        self.counts[kind] += 1
        self.log.append(dict(kind=kind, rank=r, tail_F=tail, seconds=perf_counter() - tic))
        return out
