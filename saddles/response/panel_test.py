# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Panel-only two-sided spectral norm test, 29 December 2026.

See PANEL-TEST.md for the deterministic inequalities. The last scan alone
certifies its input given any orthonormal right frame. Floating-point
evaluation with a diagnostic margin is not verified interval arithmetic.
The input generator must yield the actual final residual in original row
order. No symmetry, Kronecker structure or approximate inverse is assumed.
"""

import hashlib
import math
import operator
import numpy as np
from threadpoolctl import threadpool_limits


_SEED = 20261229
_EPS = np.finfo(float).eps


def _norm(X):
    return float(np.linalg.svd(X, compute_uv=False)[0])


def _panels(stream, d, width, digests):
    """Validate a contiguous partition, including a possible short last panel."""
    expected = 0
    digest = hashlib.sha256()
    for sl, block in stream():
        if not isinstance(sl, slice) or sl.step not in (1, None):
            raise ValueError("Expected a contiguous row slice")
        lo = 0 if sl.start is None else operator.index(sl.start)
        hi = d if sl.stop is None else min(d, operator.index(sl.stop))
        if lo != expected or lo >= d or hi != min(d, lo+width):
            raise ValueError("Missing, overlapping or misordered panel")
        if np.shape(block) != (hi-lo, d) or not np.isrealobj(block):
            raise ValueError("Expected a real (panel rows, d) array")
        rows = np.ascontiguousarray(block, dtype=np.float64)
        if not np.isfinite(rows).all():
            raise ArithmeticError("Nonfinite residual panel")
        digest.update(memoryview(rows).cast("B"))
        yield lo, rows
        expected = hi
    if expected != d:
        raise ValueError("Incomplete row stream")
    digests.append(digest.hexdigest())


def _frame(stream, d, width, k, steps, digests):
    """One R.T R block action per scan, retaining earlier Krylov directions."""
    limit = max(1, (d-1)//3)
    k = min(k, limit)
    rng = np.random.default_rng(_SEED)
    Q = np.linalg.qr(rng.standard_normal((d, k)), mode="reduced")[0]
    blocks, actions = [k], []
    for _ in range(steps):
        room = limit-Q.shape[1]
        if room <= 0:
            break
        U = Q[:, -blocks[-1]:]
        W = np.zeros_like(U)
        for _, P in _panels(stream, d, width, digests):
            W += P.T @ (P @ U)
        actions.append(U.shape[1])
        norm = np.linalg.norm(W)
        for _ in range(2):
            W -= Q @ (Q.T @ W)
        left, s, _ = np.linalg.svd(W, full_matrices=False)
        r = min(room, int(np.count_nonzero(s > 64*_EPS*d*norm)))
        if not r:
            break
        Q = np.linalg.qr(np.column_stack((Q, left[:, :r])), mode="reduced")[0]
        blocks.append(r)
    return Q, blocks, actions


class _Bounds:
    """Frobenius, row/column, stacked-panel and block comparison bounds."""

    def __init__(self, d, width):
        self.width = width
        nb = (d+width-1)//width
        self.grid = np.empty((nb, nb)) if nb <= 96 and nb < d else None
        self.col_abs, self.col_sq = np.zeros(d), np.zeros(d)
        self.row_abs = self.stack = self.low = 0.0

    def update(self, start, Z):
        val = _norm(Z)
        self.stack += val*val
        self.low = max(self.low, val)
        self.col_sq += np.einsum("ij,ij->j", Z, Z)
        A = np.abs(Z)
        self.col_abs += A.sum(axis=0)
        self.row_abs = max(self.row_abs, float(A.sum(axis=1).max()))
        if self.grid is not None:
            w = self.width
            for j in range(len(self.grid)):
                self.grid[start//w, j] = _norm(Z[:, j*w:(j+1)*w])

    def finish(self):
        caps = dict(frobenius=math.sqrt(self.col_sq.sum()),
                    schur=math.sqrt(self.row_abs*self.col_abs.max()),
                    stacked=math.sqrt(self.stack))
        if self.grid is not None:
            caps["comparison"] = _norm(self.grid)
        if not all(map(math.isfinite, caps.values())):
            raise ArithmeticError("Nonfinite norm estimates")
        return dict(lower=max(self.low, math.sqrt(self.col_sq.max())),
                    upper=min(caps.values()), **caps)


def _shrink(sketch, Z, ell):
    """One batched Frequent Directions update. Return the squared shift."""
    if ell == 0:
        return sketch, _norm(Z)**2
    Y = np.vstack((sketch, Z))
    if len(Y) <= ell:
        return Y, 0.0
    _, s, Vt = np.linalg.svd(Y, full_matrices=False)
    cut = float(s[ell])
    # Factor the difference of squares to avoid loss at a clustered cutoff.
    weight = np.sqrt(np.maximum((s[:ell]-cut)*(s[:ell]+cut), 0.0))
    return weight[:, None]*Vt[:ell], cut*cut


def _top(H):
    return math.sqrt(max(0.0, float(np.linalg.eigvalsh(H)[-1])))


def _coupled(B, C, sketch, delta, gamma):
    """Keep exact cross terms and both lower and upper tail approximations."""
    q = len(B)
    # A reduced QR of [C,F.T] gives the coordinates of these columns
    # in some common orthonormal frame. No need to store that frame.
    T = np.linalg.qr(np.column_stack((C, sketch.T)), mode="r")
    J, D = T[:, :q], T[:, q:]
    n = len(J)
    H = np.zeros((q+n, q+n))
    H[:q, :q], H[q:, :q], H[:q, q:] = B, J, J.T
    H[q:, q:] = D @ D.T
    below = _top(H)
    i = np.arange(q, q+n)
    H[i, i] += delta
    above = max(math.sqrt(delta), _top(H))

    # The separate scalar tail cap need only keep the first q QR rows.
    arrow = np.block([[B, J[:q].T], [J[:q], gamma*np.eye(q)]])
    uniform = max(math.sqrt(gamma), _top(arrow))

    # A lower witness on the left is R Q z for a leading Ritz vector z.
    roots, cols = np.linalg.eigh(B)
    theta = max(0.0, float(roots[-1]))
    ritz = math.sqrt(theta)
    left = ritz
    if theta > 0:
        left = math.hypot(ritz, float(np.linalg.norm(C @ cols[:, -1]))/ritz)
    return dict(ritz=ritz, left_witness=left, sketch_lower=below,
                sketch_upper=above, arrow_upper=uniform, coupled_size=q+n,
                arrow_size=2*q, coupling=_norm(J))


def certify(stream, d, width, k=24, steps=2):
    """Return JSON-compatible bounds on ||R||_2 from a repeatable row stream.

    stream() yields (slice, residual_rows) in order, exactly width rows
    except at the end. The solver reads, never writes, the supplied arrays.
    d >= 3, 1 <= width < d. Use steps=0 for a one-pass certificate.
    Earlier scans only select a frame. Their random seed affects tightness.
    """
    d, width, k, steps = map(operator.index, (d, width, k, steps))
    if d < 3 or not 1 <= width < d or k < 1 or steps < 0 or not callable(stream):
        raise ValueError("Invalid panel certificate dimensions")
    digests = []
    with threadpool_limits(limits=1):
        Q, blocks, actions = _frame(stream, d, width, k, steps, digests)
        q = Q.shape[1]
        defect = _norm(Q.T @ Q - np.eye(q))
        if not defect <= 1e-10:
            raise ArithmeticError("Loss of orthogonality")
        # The thin sketch update and both reduced eigenproblems stay below d.
        ell = min(max(2*width, q), d-1-2*q, d-1-width)
        sketch = np.zeros((0, d))
        B, C = np.zeros((q, q)), np.zeros((d, q))
        raw, tail = _Bounds(d, width), _Bounds(d, width)
        shifts = []
        for start, P in _panels(stream, d, width, digests):
            raw.update(start, P)
            S = P @ Q
            Z = P - S @ Q.T
            B += S.T @ S
            C += Z.T @ S
            tail.update(start, Z)
            sketch, shift = _shrink(sketch, Z, ell)
            shifts.append(shift)
        data, rem = raw.finish(), tail.finish()
        delta = math.fsum(shifts)
        sketch_norm = _norm(sketch) if len(sketch) else 0.0
        gamma = min(rem["upper"]**2, sketch_norm**2+delta)
        small = _coupled(B, C, sketch, delta, gamma)

    low = max(data["lower"], rem["lower"], small["ritz"], small["left_witness"],
              small["sketch_lower"])
    high = min(data["upper"], small["arrow_upper"], small["sketch_upper"])
    # A numerical diagnostic margin, not an interval proof for the SVD/BLAS.
    guard = (128*_EPS*(d+len(shifts)+q)+8*defect)*data["frobenius"]
    if not all(map(math.isfinite, (low, high, guard))) or low > high+2*guard:
        raise ArithmeticError("Inconsistent panel bounds")
    scans = len(digests)
    nb = len(shifts)
    counts = dict(
        panels_per_pass=nb, panels=scans*nb, entries_read=scans*d*d,
        krylov_blocks=blocks, gram_action_widths=actions, frame_columns=q,
        sketch_rows=ell, one_panel_entries=width*d, frame_entries=q*d,
        cross_entries=q*d, sketch_entries=ell*d, merged_rows=ell+width,
        comparison_entries_each=0 if raw.grid is None else int(raw.grid.size),
        largest_reduced_eigenproblem=small["coupled_size"],
    )
    return dict(
        lower=max(0.0, low-guard), upper=high+guard, passes=scans, counts=counts,
        raw=data, tail=rem, coupled=small, orthogonality=defect,
        shrink_sq=delta, shifts_sq=shifts, sketch_norm=sketch_norm,
        uniform_tail_sq=gamma, seed=_SEED, fp_margin=guard,
        final_sha256=digests[-1], identical_scans=len(set(digests)) == 1,
        interval_verified=False,
    )
