# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Reuse fixed-coefficient XC data for target-grid induced potentials.
One Carry instance per Hessian. Capture overhead is inside the explicit step.
"""

from time import perf_counter
import numpy as np
from scipy.linalg import cho_solve
from grid2 import parameters
from dense import packed_jk, dense, propose, rhs, residual
from mfree import _xc
from engine import native_response
from validate import room


class Carry:
    def __init__(self, cap_mb=240, dtype=np.float32, maxiter=4, cap_pairs=1600):
        self.cap = int(cap_mb * 1.0e6)
        if self.cap <= 0 or dtype not in (np.float32, np.float64) or maxiter < 0:
            raise ValueError("Invalid grid cache")
        self.dtype = dtype
        self.cap_pairs = cap_pairs
        self.maxiter = maxiter
        self.bytes = 0
        self.grid = []
        self.mf = None
        self.done = False
        self.capture_s = 0.0
        self.reason = None

    def capture(self, mf, ao, phi, w, f):
        start = perf_counter()
        if self.done or self.mf is not None and self.mf is not mf:
            raise RuntimeError("Never share a capture between states")
        n = ao.shape[-1]
        no = phi.shape[-1]
        if self.mf is None:
            self.mf = mf
            typ, self.hyb = parameters(mf)
            self.nt = 4 if typ == "GGA" else 5
            if n * no > self.cap_pairs:
                self.reason = "pair cap"
        if self.reason is not None:
            return
        required = 8 * len(w) * (self.nt**2 + 4 * n)
        if self.bytes + required > self.cap:
            self.reason = "grid cap"
            self.grid.clear()
            return
        # Preserve the occupied values and use the same spatial AO derivatives.
        U = np.empty((4, len(w), n))
        U[:, :, :no] = phi
        U[:, :, no:] = ao @ mf.mo_coeff[:, no:]
        F = f[: self.nt, : self.nt] * (4 * w)
        # Fourth-root balance, applied on both sides of the point Hessian.
        s = np.max(abs(F), axis=(0, 1))
        s[s == 0] = 1.0
        U *= np.sqrt(np.sqrt(s))[None, :, None]
        F /= s[None, None, :]
        self.grid.append((U, F))
        self.bytes += U.nbytes + F.nbytes
        self.capture_s += perf_counter() - start

    def apply(self, B, X):
        # B contains the signed DF Coulomb and exchange response, no orbital gaps.
        n = X.shape[1]
        t = np.ascontiguousarray(X.transpose(1, 0, 2))
        work = (X.reshape(len(X), -1) @ B.T).reshape(X.shape)
        y = np.zeros_like(t)
        for U, F in self.grid:
            if U.shape[2] != n:
                raise ArithmeticError("grid dimension mismatch")
            y += _xc(U, F, t)
        return work + y.transpose(1, 0, 2)

    def __call__(self, mf, C, e, occ, F, S, tol):
        if self.done or mf is not self.mf:
            raise ValueError("Missing or incompatible grid capture")
        self.done = True
        stats = dict(
            grid_cache_MB=self.bytes / 1.0e6,
            capture_s=self.capture_s,
            grid_blocks=len(self.grid),
            updates=[],
            used_fallback=False,
            coarse_dtype=np.dtype(self.dtype).name,
        )

        def backup(why):
            self.grid.clear()
            room()
            X, Y, info = native_response(mf, C, e, occ, F, S, min(1.0e-10, tol * 0.01))
            r = float(np.linalg.norm(residual(X, Y, *rhs(e, F, S))))
            if not r <= tol:
                raise ArithmeticError("Tight solve missed physical residual")
            stats.update(
                used_fallback=True, fallback_reason=why, native=info, verified=True
            )
            return X, Y, stats

        if self.reason or not self.grid:
            return backup(self.reason or "empty grid")
        no = F.shape[-1]
        try:
            t = perf_counter()
            B = packed_jk(mf, C, no, self.hyb, np.float64)
            t1 = perf_counter()
            A, details = dense(mf, C, no, 0, self.dtype, self.cap_pairs, base=B)
            X, factor, _ = propose(A, e, F, S)
            stats.update(jk_s=t1 - t, trial_s=perf_counter() - t1, coarse=details)
            del A
            gap, b = rhs(e, F, S)
            for j in range(self.maxiter + 1):
                room()
                t = perf_counter()
                Y = self.apply(B, X)
                R = residual(X, Y, gap, b)
                r = float(np.linalg.norm(R))
                stats["updates"].append(dict(residual=r, wall_s=perf_counter() - t))
                stats["calls"] = j + 1
                if np.isfinite(Y).all() and r <= tol:
                    stats.update(verified=True, action_source="captured")
                    self.grid.clear()
                    return X, Y, stats
                if (
                    not np.isfinite(r)
                    or j == self.maxiter
                    or (j and r >= 0.95 * stats["updates"][-2]["residual"])
                ):
                    break
                X[:, no:] += cho_solve(factor, R.reshape(len(R), -1).T).T.reshape(
                    R.shape
                )
        except (np.linalg.LinAlgError, ArithmeticError) as err:
            return backup(str(err))
        return backup("insufficient improvement")
