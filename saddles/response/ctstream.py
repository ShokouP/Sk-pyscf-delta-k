# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Streaming residual test for the real RHF restriction of transfer.py (2026-12-29).

    op = CT(mf.with_df, O, A, gap)
    w = 1.0 / op.diagonal()            # illustrative candidate, check signs first
    Ecols = op.columns(w, [0, 8, 11])
    Q = op.action(w, Ecols, transpose=True)
    info = op.bounds(w, Q)

D is the symmetric gap-normalized matrix in transfer.normalized. The tested
matrix is R = I - D diag(w) - U V.T, with optional subtract=(U,V). For an
inverse correction L V.T, use subtract=(op.operator(L),V). For a right
projection of E=I-D diag(w), use (op.action(w,Q),Q) with orthonormal Q.
All vectors use virtual-major, occupied-minor order. Trial column stacks
are (d,k). Only the occupied-to-virtual subspace specified by O,A is active.

The bounds are deterministic in exact arithmetic for ANY supplied subspace.
These FP64 evaluations have no directed-rounding guarantee. Use a margin
and independent verification for close decisions. No molecular test is
claimed here. The code does not check SCF convergence, orbital selection or
the DF fit against an independent response. There is no XC term.
"""

import operator as _operator

import numpy as np
from pyscf import lib


def _array(x):
    x = np.asarray(x)
    if not np.isrealobj(x):
        raise ValueError("Real inputs required")
    x = np.asarray(x, dtype=np.float64)
    if not np.all(np.isfinite(x)):
        raise ValueError("Nonfinite input")
    return x


def _norm(x):
    return float(np.linalg.svd(x, compute_uv=False)[0])


class _Envelope:
    """Upper bounds on ||Z||_2 from a stream of disjoint row panels.

    The squared norm is at most the sum of squared panel norms. For a
    matching column partition form B_ij = ||Z_ij||_2. Applying the triangle
    inequality to each output block gives ||Z||_2 <= ||B||_2. The other
    two bounds are Frobenius and sqrt(||Z||_1 ||Z||_inf).
    """

    def __init__(self, d, width):
        self.cols = np.zeros(d)
        self.squares = np.zeros(d)
        self.width = width
        n = (d + width - 1) // width
        self.comp = np.empty((n, n)) if width > 1 else None
        self.panel_sq = self.row_max = self.low = 0.0

    def add(self, start, Z):
        s = _norm(Z)
        self.panel_sq += s * s
        self.low = max(self.low, s)
        self.squares += np.einsum("ij,ij->j", Z, Z)
        za = np.abs(Z)
        self.row_max = max(self.row_max, float(za.sum(axis=1).max()))
        self.cols += za.sum(axis=0)
        if self.comp is not None:
            i = start // self.width
            for j in range(len(self.comp)):
                k = j * self.width
                self.comp[i, j] = _norm(Z[:, k : k + self.width])

    def report(self):
        caps = dict(
            frobenius=float(np.sqrt(self.squares.sum())),
            schur=float(np.sqrt(self.row_max * self.cols.max())),
            stacked=float(np.sqrt(self.panel_sq)),
        )
        if self.comp is not None:
            caps["comparison"] = _norm(self.comp)
        if not np.isfinite(list(caps.values())).all():
            raise ArithmeticError("Nonfinite residual diagnostic")
        return dict(
            lower=max(self.low, float(np.sqrt(self.squares.max()))),
            upper=min(caps.values()),
            **caps,
        )


class CT:
    """Use the density-fitting object's whitened real packed AO factors.

    panel counts virtual orbitals per row slab. block counts auxiliary
    functions per DF batch. By default each panel replays the DF iterator.
    cache=True stores all projected DF factors on first use. This can exceed
    d*d storage even though neither D nor its inverse is ever built.
    """

    def __init__(self, df, O, A, gap, panel=2, block=48, cache=False):
        self.df = df
        self.O = _array(O).copy()
        self.A = _array(A).copy()
        gap = _array(gap)
        n, o = self.O.shape
        v = self.A.shape[1]
        if (
            self.A.shape != (n, v)
            or v < 2
            or o < 1
            or n < v + o
            or gap.shape != (v, o)
            or gap.min() <= 0
        ):
            raise ValueError(
                "Require compatible O, A and positive (virtual,occupied) gaps"
            )
        self.o, self.v, self.d = o, v, o * v
        self.panel = min(_operator.index(panel), v - 1)
        self.block = _operator.index(block)
        if min(self.panel, self.block) <= 0:
            raise ValueError("Positive panel and block sizes required")
        self.scale = 1.0 / np.sqrt(gap.ravel())
        self.cache = bool(cache)
        self._stored = None
        self._naux = None
        self._counts = dict(
            factor_scans=0,
            df_passes=0,
            df_batches=0,
            packed_entries_read=0,
            projected_entries_built=0,
            projected_entries_used=0,
        )
        self._peak_batch = 0

    def _project(self):
        self._counts["df_passes"] += 1
        total = 0
        for packed in self.df.loop(blksize=self.block):
            packed = _array(packed)
            n = len(self.O)
            if packed.ndim != 2 or packed.shape[1] != n * (n + 1) // 2:
                raise ValueError("Wrong packed AO width")
            if not len(packed):
                continue
            self._counts["df_batches"] += 1
            self._counts["packed_entries_read"] += int(packed.size)
            M = lib.unpack_tril(np.ascontiguousarray(packed))
            MO = M @ self.O
            T = self.A.T @ MO
            X = self.A.T @ (M @ self.A)
            Y = self.O.T @ MO
            # In exact arithmetic X and Y are symmetric. Enforce this for
            # the matrix-free transpose and column formulas as well.
            X = (X + X.swapaxes(1, 2)) * 0.5
            Y = (Y + Y.swapaxes(1, 2)) * 0.5
            total += len(M)
            self._peak_batch = max(self._peak_batch, len(M))
            self._counts["projected_entries_built"] += int(T.size + X.size + Y.size)
            del M, MO
            yield T, X, Y
        if total == 0 or (self._naux is not None and total != self._naux):
            raise ValueError("Empty or inconsistent DF iterator")
        self._naux = total

    def _factors(self):
        if self.cache and self._stored is None:
            self._stored = tuple(self._project())
        self._counts["factor_scans"] += 1
        for T, X, Y in self._stored if self.cache else self._project():
            self._counts["projected_entries_used"] += int(T.size + X.size + Y.size)
            yield T, X, Y

    @property
    def stats(self):
        """Cumulative logical counts in real entries, excluding BLAS workspace."""
        t = self.d + self.v**2 + self.o**2
        return dict(
            self._counts,
            d=self.d,
            naux=self._naux,
            projected_cache_entries=(self._naux or 0) * t if self.cache else 0,
            largest_projected_batch_entries=self._peak_batch * t,
            one_panel_entries=self.panel * self.o * self.d,
        )

    def _weights(self, w):
        w = _array(w)
        if w.ndim == 0:
            return np.full(self.d, float(w))
        if w.shape not in ((self.d,), (self.v, self.o)):
            raise ValueError("Supply the diagonal vector, scalar or gap-shaped weights")
        return w.ravel()

    def _stack(self, Z):
        Z = _array(Z)
        if Z.ndim == 1:
            Z = Z[:, None]
        if Z.ndim != 2 or len(Z) != self.d or not 0 < Z.shape[1] < self.d:
            raise ValueError("Expected a d-vector or d by k stack with 0 < k < d")
        return Z

    def _pair(self, subtract):
        if subtract is None:
            return None
        U, V = subtract
        U, V = self._stack(U), self._stack(V)
        if U.shape != V.shape:
            raise ValueError("Mismatched low-rank factors")
        return U, V

    def diagonal(self):
        """Diagonal of D. No assumption that the restricted state is stable."""
        y = np.zeros((self.v, self.o))
        for T, X, Y in self._factors():
            y += 3 * np.einsum("pai,pai->ai", T, T)
            y -= X.diagonal(axis1=1, axis2=2).T @ Y.diagonal(axis1=1, axis2=2)
        return 1 + self.scale**2 * y.ravel()

    def operator(self, Z):
        """D Z in one DF scan using Kz = sum_P 4<T,z>T - T z.T T - X z Y."""
        vector = np.ndim(Z) == 1
        Z = self._stack(Z)
        z = self.scale[:, None] * Z
        out = np.zeros_like(z)
        for T, X, Y in self._factors():
            t = T.reshape(len(T), self.d)
            out += 4 * (t.T @ (t @ z))
            for j in range(z.shape[1]):
                h = z[:, j].reshape(self.v, self.o)
                out[:, j] -= ((T @ h.T) @ T).sum(axis=0).ravel()
                out[:, j] -= ((X @ h) @ Y).sum(axis=0).ravel()
        out = Z + self.scale[:, None] * out
        return out[:, 0] if vector else out

    def action(self, w, Z, transpose=False, subtract=None):
        """Apply R or R.T. The diagonal w generally does not commute with D."""
        vector = np.ndim(Z) == 1
        Z = self._stack(Z)
        w = self._weights(w)[:, None]
        pair = self._pair(subtract)
        out = Z - (w * self.operator(Z) if transpose else self.operator(w * Z))
        if pair is not None:
            U, V = pair[::-1] if transpose else pair
            out -= U @ (V.T @ Z)
        return out[:, 0] if vector else out

    def columns(self, w, indices, subtract=None):
        """Return R[:, indices] in one DF scan. Indices are zero based."""
        w = self._weights(w)
        pair = self._pair(subtract)
        idx = np.atleast_1d(np.asarray(indices))
        if (
            idx.ndim != 1
            or idx.dtype.kind not in "iu"
            or not 0 < len(idx) < self.d
            or idx.min() < 0
            or idx.max() >= self.d
        ):
            raise ValueError("Request between 1 and d-1 valid integer columns")
        idx = idx.astype(np.intp)
        a, i = divmod(idx, self.o)
        R = np.zeros((self.d, len(idx)))
        for T, X, Y in self._factors():
            t = T.reshape(len(T), self.d)
            R += 4 * (t.T @ t[:, idx])
            # One batched v by o output per selected column.
            cross = T[:, :, i].transpose(2, 1, 0) @ T[:, a, :].transpose(1, 0, 2)
            cross += X[:, :, a].transpose(2, 1, 0) @ Y[:, :, i].transpose(2, 0, 1)
            R -= cross.reshape(len(idx), self.d).T
        R *= -self.scale[:, None] * (self.scale[idx] * w[idx])
        R[idx, np.arange(len(idx))] += 1 - w[idx]
        if pair is not None:
            U, V = pair
            R -= U @ V[idx].T
        return R

    def panels(self, w, subtract=None):
        """Yield (row slice, R[rows,:]) in order. Consume and release each panel."""
        w = self._weights(w)
        pair = self._pair(subtract)
        o, v = self.o, self.v
        for a in range(0, v, self.panel):
            b = min(v, a + self.panel)
            rows = slice(a * o, b * o)
            h = b - a
            K = np.zeros((h * o, self.d))
            for T, X, Y in self._factors():
                m = len(T)
                # Swapping the occupied labels in J stays within this slab.
                J = T[:, a:b].reshape(m, -1).T @ T.reshape(m, -1)
                K += 4 * J
                K -= J.reshape(h, o, v, o).transpose(0, 3, 2, 1).reshape(K.shape)
                del J
                G = X[:, a:b].reshape(m, -1).T @ Y.reshape(m, -1)
                K -= G.reshape(h, v, o, o).transpose(0, 2, 1, 3).reshape(K.shape)
                del G
            K *= -self.scale[rows, None]
            K *= (w * self.scale)[None, :]
            idx = np.arange(h * o)
            K[idx, idx + rows.start] += 1 - w[rows]
            if pair is not None:
                U, V = pair
                K -= U[rows] @ V.T
            yield rows, K

    def bounds(self, w, Q=None, subtract=None):
        """Bound ||R||_2, the largest eigenvalue of R.T R and the right tail.

        For any orthonormal Q let P=I-QQ.T, S=RQ, Z=RP, B=S.T S, F=Z.T S.
        The Gram matrix in these orthogonal coordinates has diagonal blocks
        B and Z.T Z on range(P). If ||Z||^2 <= gamma, replace the latter by
        gamma I in Loewner order. A thin QR F=U L gives the small upper
        matrix [[B,L.T],[L,gamma I]]. This remains valid for deficient F:
        for a unit input Qx+y with Q.T y=0, the mixed term is 2 y.T F x.
        Only U.T y couples, and the unused squared length costs at most
        gamma. The largest eigenvalue of the small matrix is >= gamma.
        Restricting the input to Q gives the lower bound lambda_max(B).
        Both bounds use exactly the same streamed panels, no normal matrix.

        'tail' refers to R(I-QQ.T). Its upper bound also bounds singular
        value k+1 of R. 'lower' and 'upper' are on the operator norm of R,
        not the spectral radius. For positive w and no subtraction the
        similar symmetric matrix I-sqrt(w) D sqrt(w) also gives an interval
        for eigenvalues of D, and upper<1 implies positive definiteness.
        """
        w = self._weights(w)
        pair = self._pair(subtract)
        base = self._counts.copy()
        d = self.d
        width = self.panel * self.o
        raw = _Envelope(d, width)
        k = 0
        if Q is not None:
            Q = self._stack(Q)
            k = Q.shape[1]
            if 2 * k > d:
                raise ValueError("Use a subspace with at most d/2 columns")
            # QR completion of a dependent input is allowed by the bound.
            Q = np.linalg.qr(Q, mode="reduced")[0]
            B = np.zeros((k, k))
            F = np.zeros((d, k))
            tail = _Envelope(d, width)
        for rows, R in self.panels(w, pair):
            raw.add(rows.start, R)
            if k:
                S = R @ Q
                B += S.T @ S
                R -= S @ Q.T
                F += R.T @ S
                tail.add(rows.start, R)
        full = raw.report()
        lo, hi = full["lower"], full["upper"]
        details = dict(raw=full, frobenius=full["frobenius"])
        if k:
            rem = tail.report()
            gamma = rem["upper"] ** 2
            L = np.linalg.qr(F, mode="r")
            small = np.block([[B, L.T], [L, gamma * np.eye(k)]])
            ritz = float(np.linalg.eigvalsh(B)[-1])
            arrow = float(np.linalg.eigvalsh(small)[-1])
            lo = max(lo, float(np.sqrt(max(0.0, ritz))), rem["lower"])
            hi = min(hi, float(np.sqrt(max(0.0, arrow))))
            details.update(
                tail=rem, ritz_sq=ritz, coupled_upper_sq=arrow, coupling=_norm(L)
            )
        if not np.isfinite([hi, lo]).all() or lo > hi + 1e-10 * max(1.0, hi):
            raise ArithmeticError("Inconsistent spectral diagnostics")
        hi = max(hi, lo)
        if pair is None and w.min() > 0:
            # Congruence of (1-hi)I <= sqrt(w) D sqrt(w) <= (1+hi)I.
            details.update(
                D_lower=float((1 - hi) / (w.max() if hi <= 1 else w.min())),
                D_upper=float((1 + hi) / w.min()),
            )
        counts = {name: self._counts[name] - start for name, start in base.items()}
        rank = 0 if pair is None else pair[0].shape[1]
        counts.update(
            diagonal_entries=d,
            subtraction_factor_entries=2 * d * rank,
            probe_entries=d * k,
            panel_rows=width,
            panel_count=(d + width - 1) // width,
            one_panel_entries=width * d,
            comparison_entries_each=0 if raw.comp is None else int(raw.comp.size),
            projected_cache_entries=self.stats["projected_cache_entries"],
            naux=self._naux,
        )
        return dict(
            lower=lo,
            upper=hi,
            gram_lower=lo**2,
            gram_upper=hi**2,
            subspace=k,
            subtraction_rank_cap=rank,
            counts=counts,
            **details,
        )
