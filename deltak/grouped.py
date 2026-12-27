"""Reusable real DF singlet TDA exchange in contiguous occupied-orbital groups.

For d=o*v and group dimensions n_i=w_i*v, retain each diagonal square D_i
and one rectangle R_i against all subsequent groups. Real pair symmetry gives
K[ia,jb] = K[jb,ia], so the lower rectangle is exactly R_i.T before rounding.
Each of its two actions uses the same rounded entries. There is no point-group
selection and no deleted coupling. The retained FP32 count is

    sum_i n_i^2 + sum_{i<j} n_i*n_j = (d^2 + sum_i n_i^2)/2.

Balancing integer group widths minimizes this count at fixed group count.
Moving one orbital from a width a to b when a>b+1 lowers the sum of squares
by 2*(a-b-1). The default chooses the fewest balanced groups fitting the
coefficient cap, with at least two groups. It minimizes the number of block
products in this layout. This is not a wall-clock optimality claim.
"""

from operator import index

import numpy as np

from .packed import PackedK, capacity


def plan(o, v, *, cap_mb=384, protected=True, groups=None):
    """Budget every persistent K array, including the two optional FP64 traces."""
    o, v = index(o), index(v)
    bounds = capacity(o, v, cap_mb)
    cap, d = bounds["K_cap_bytes"], o * v
    extra = 8 * (o * o + v * v) if protected else 0
    if groups is not None and not 2 <= index(groups) <= o:
        raise ValueError("need 2 <= groups <= occupied count")
    out = dict(
        dimension=d,
        occ=o,
        virtual=v,
        cap_bytes=cap,
        dense_equivalent_MB=4 * d * d / 1e6,
        trace_bytes=extra,
        protected=bool(protected),
    )
    for g in range(2, o + 1) if groups is None else [groups]:
        q, r = divmod(o, g)
        sum_squares = (g - r) * q**2 + r * (q + 1) ** 2
        size = 2 * (d**2 + v**2 * sum_squares)
        if size + extra <= cap:
            out.update(
                layout="grouped",
                groups=g,
                widths=[q + 1] * r + [q] * (g - r),
                table_bytes=size,
                block_products_per_batch=3 * g - 2,
            )
            break
    else:
        size = bounds["packed_K_bytes"]
        if groups is not None or size + extra > cap:
            raise MemoryError("requested retained K layout exceeds cap")
        out.update(
            layout="double_triangle",
            groups=None,
            table_bytes=size,
            spmv_calls_per_vector=o * o,
        )
    out.update(retained_K_bytes=size + extra, retained_K_MB=(size + extra) / 1e6)
    return out


def _idx(i, j):
    large = np.maximum(i, j)
    return large * (large + 1) // 2 + np.minimum(i, j)


def _rectangle(h, v, i0, i1, j0, j1):
    """Expand only the destination rectangle. Bound the FP64 gather by tiling."""
    width = (j1 - j0) * v
    matrix = np.empty(((i1 - i0) * v, width), dtype=np.float32)
    step = max(1, min(v, 512_000 // width))
    occupied = np.arange(j0, j1)
    virtual = np.arange(v)
    for a in range(0, v, step):
        end = min(a + step, v)
        vi = _idx(virtual[a:end, None], virtual)[:, None, :]
        for i in range(i0, i1):
            oi = _idx(i, occupied)[None, :, None]
            begin = (i - i0) * v
            matrix[begin + a : begin + end] = h[oi, vi].reshape(end - a, width)
    matrix.flags.writeable = False
    return matrix


class GroupedK:
    """FP32 block products, FP64 inter-block sums. All blocks built once."""

    def __init__(self, h, layout):
        o, v = layout["occ"], layout["virtual"]
        self.d = o * v
        self.blocks = []
        i = 0
        for w in layout["widths"]:
            end = i + w
            diag = _rectangle(h, v, i, end, i, end)
            upper = _rectangle(h, v, i, end, end, o) if end < o else None
            self.blocks.append((i * v, end * v, diag, upper))
            i = end
        self.nbytes = sum(
            diag.nbytes + (0 if upper is None else upper.nbytes)
            for _, _, diag, upper in self.blocks
        )
        if i != o or self.nbytes != layout["table_bytes"]:
            raise ArithmeticError("inconsistent grouped layout")

    def __call__(self, z):
        if not np.isrealobj(z):
            raise ValueError("expected real OV amplitudes")
        x = np.ascontiguousarray(z, dtype=np.float32).reshape(-1, self.d)
        y = np.zeros(x.shape, dtype=np.float64)
        for first, end, diag, upper in self.blocks:
            current = x[:, first:end]
            y[:, first:end] += current @ diag.T
            if upper is not None:
                y[:, first:end] += x[:, end:] @ upper.T
                y[:, end:] += current @ upper
        return y


def _indices(n):
    i = np.arange(n)
    diagonal = i * (i + 3) // 2
    weights = np.full(n * (n + 1) // 2, 2.0)
    weights[diagonal] = 1.0
    return diagonal, weights


def _fp32_error(h, wi, wa):
    """Weighted storage error of the residual, before any BLAS products."""
    q2 = 0.0
    step = max(1, 512_000 // h.shape[1])
    for i in range(0, h.shape[0], step):
        block = h[i : i + step]
        err = block - block.astype(np.float32)
        q2 += float(wi[i : i + step] @ np.einsum("ij,ij,j->i", err, err, wa))
    if not np.isfinite(q2):
        raise ArithmeticError("nonfinite rounded residual")
    return q2**0.5


class PackedResponse:
    """Constructor-compatible replacement for deltak.tda.PairResponse.

    mode='witness' reproduces its branch criterion. 'always' protects both
    partial traces without invoking the criterion. 'fp32' uses no correction.
    table_rtol is accepted for the caller's protocol. None of these modes
    requests the separate released adaptive table-precision contract.
    """

    def __init__(
        self,
        mf,
        *,
        mode="witness",
        cap_mb=384.0,
        budget=16.0,
        table_rtol=None,
        groups=None,
    ):
        from .tda import _tensor

        if mode not in ("witness", "always", "fp32"):
            raise ValueError("use witness, always or fp32")
        if (
            not mf.converged
            or not getattr(mf, "with_df", None)
            or mf.mol.spin
            or mf.mol.symmetry
            or getattr(mf, "only_dfj", False)
            or mf.mo_coeff.ndim != 2
            or not np.isrealobj(mf.mo_coeff)
            or not np.isin(mf.mo_occ, (0, 2)).all()
        ):
            raise ValueError("need converged, real DF-JK RKS, spin 0, symmetry=False")
        co = np.ascontiguousarray(mf.mo_coeff[:, mf.mo_occ == 2])
        cv = np.ascontiguousarray(mf.mo_coeff[:, mf.mo_occ == 0])
        self.o, self.v = o, v = co.shape[1], cv.shape[1]
        plan(o, v, cap_mb=cap_mb, protected=mode == "always", groups=groups)
        omega, long, short = mf._numint.rsh_and_hybrid_coeff(mf.xc, spin=0)
        if short <= 0 or (omega and (omega <= 0 or long <= 0)):
            raise ValueError("unsupported exchange coefficients")
        h, self.ov = _tensor(mf.with_df, co, cv, short, True)
        if omega:
            with mf.with_df.range_coulomb(omega) as df:
                h += _tensor(df, co, cv, long - short, False)[0]
        self._build(h, mode, cap_mb, budget, groups)
        self.stats.update(
            omega=float(omega),
            full_weight=float(short),
            lr_additional_weight=float(long - short) if omega else 0.0,
            ov_MB=self.ov.nbytes / 1e6,
        )

    def _build(self, h, mode, cap_mb, budget, groups):
        """h is the private, already weighted output of the DF transforms."""
        o, v = self.o, self.v
        di, wi = _indices(o)
        da, wa = _indices(v)
        norm = float(np.sqrt(wi @ np.einsum("ij,ij,j->i", h, h, wa)))
        trace = float(h[np.ix_(di, da)].sum())
        gamma = float(min(1.0, abs(trace) / (np.sqrt(o * v) * norm))) if norm else 0.0
        floor = None
        if mode == "witness":
            from .witness import network_floor

            floor = float(network_floor(o, v, gamma, 0.1)) if min(o, v) >= 2 else 0.0
        self.protect = mode == "always" or (
            floor is not None and floor > budget * (1 + 1e-10)
        )
        layout = plan(o, v, cap_mb=cap_mb, protected=self.protect, groups=groups)
        trace_bytes = 0
        if self.protect:
            left = h[:, da].mean(axis=1)
            right = h[di].mean(axis=0)
            right[da] -= trace / (o * v)
            ii, aa = np.arange(o), np.arange(v)
            self.left = left[_idx(ii[:, None], ii)]
            self.right = right[_idx(aa[:, None], aa)]
            trace_bytes = self.left.nbytes + self.right.nbytes
            h[:, da] -= left[:, None]
            h[di] -= right[None, :]
        error = _fp32_error(h, wi, wa)
        if layout["layout"] == "grouped":
            self.k = GroupedK(h, layout)
            table_bytes = self.k.nbytes
        else:
            self.k = PackedK(h, o, v, cap_mb=cap_mb)
            table_bytes = self.k.h.nbytes
        if table_bytes + trace_bytes != layout["retained_K_bytes"]:
            raise ArithmeticError("unexpected retained K array footprint")
        self.activity = dict(batches=0, vectors=0)
        self.stats = dict(
            **layout,
            storage_dtype="float32",
            K_F=norm,
            storage_error_F=error,
            relative_storage_F=error / norm if norm else None,
            gamma=gamma,
            budget_floor=floor,
            budget=budget if floor is not None else None,
            dropped_couplings=0,
            partial_traces=mode,
            applications=self.activity,
        )

    def __call__(self, z):
        if not np.isrealobj(z):
            raise ValueError("expected real OV amplitudes")
        x = np.asarray(z, dtype=np.float64).reshape(-1, self.o * self.v)
        j = (x @ self.ov.T) @ self.ov
        k = self.k(x)
        self.activity["batches"] += 1
        self.activity["vectors"] += len(x)
        if self.protect:
            b = x.reshape(-1, self.o, self.v)
            k += (self.left @ b + b @ self.right).reshape(x.shape)
        return 2.0 * j - k
