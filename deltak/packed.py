"""Symmetric-pair FP32 exchange for real restricted singlet TDA, 2026-12-27.

The input is the weighted FP64 OO by VV table from deltak.tda._tensor,
including any range-separated term. No point group, score or fitting is
required. This is an alternative representation of the released plain FP32
exchange, independent of its optional partial-trace correction.

Write T(n)=n(n+1)/2, p(i,j)=T(max(i,j))+min(i,j) for zero-based indices.
Then K[ia,jb]=h[p(i,j),p(a,b)]. Each stored coefficient is rounded once to
FP32, exactly as if it were copied and rounded at every dense position.
For each i>=j, h[p(i,j),:] encodes a symmetric v by v matrix M. The rowwise
lower triangle of M equals its columnwise upper triangle, the default BLAS
SPMV format. Update Y_i += M X_j and, only if j<i, Y_j += M X_i. Each
ordered (i,j) is visited once. Thus Y=K X in exact arithmetic. FP32 sums
can differ from one large matrix product because accumulation order changes.

The persistent exchange coefficients cost 4*T(o)*T(v) bytes instead of
4*(o*v)^2. The fraction is (1+1/o)*(1+1/v)/4. For b vectors there are b*o^2
SPMV calls, or b*o^2*v^2 coefficient-vector terms. Work remains quadratic
in the OV dimension. Extra visible arrays are O(b*o*v) apart from the input
table during setup. These counts imply no wall-clock improvement. All MB
limits below apply to K coefficients alone and use 10^6 bytes per MB.
"""

from math import isqrt
from operator import index

import numpy as np
from scipy.linalg.blas import get_blas_funcs

_spmv = get_blas_funcs("spmv", dtype=np.float32)


def tri(n):
    return n * (n + 1) // 2


def capacity(o, v, cap_mb=384):
    """Exact integer limits for positive occupied and virtual dimensions.

    At 384 MB the dense limit is d<=9797. Packed storage requires
    T(o)*T(v)<=96,000,000. For example (o,v)=(50,200) takes 400,000,000
    dense bytes vs 102,510,000 packed bytes. This is dimension arithmetic.
    """
    o, v = index(o), index(v)
    if min(o, v) <= 0 or not (0 < cap_mb < float("inf")):
        raise ValueError("positive dimensions and a finite positive cap required")
    cap = int(cap_mb * 1_000_000)
    slots = cap // 4
    dense = 4 * (o * v) ** 2
    packed = 4 * tri(o) * tri(v)
    return dict(
        o=o,
        v=v,
        d=o * v,
        K_cap_bytes=cap,
        dense_K_bytes=dense,
        packed_K_bytes=packed,
        packed_over_dense=packed / dense,
        bytes_saved=dense - packed,
        dense_fits=dense <= cap,
        packed_fits=packed <= cap,
        dense_max_d=isqrt(slots),
        dense_max_v_at_o=isqrt(slots) // o,
        packed_max_v_at_o=(isqrt(1 + 8 * (slots // tri(o))) - 1) // 2,
        spmv_calls_per_vector=o * o,
        terms_per_vector=(o * v) ** 2,
    )


class PackedK:
    """Apply positive weighted K. The singlet two-electron action is 2J-K."""

    __slots__ = ("h", "o", "v")

    def __init__(self, h, o, v, *, cap_mb=384):
        self.o, self.v = index(o), index(v)
        if not capacity(self.o, self.v, cap_mb)["packed_fits"]:
            raise MemoryError("packed exchange table exceeds coefficient cap")
        a = np.asarray(h)
        if a.shape != (tri(self.o), tri(self.v)) or a.dtype not in (
            np.float32,
            np.float64,
        ):
            raise ValueError("expected real FP32 or FP64 lower-packed OO by VV")
        self.h = np.array(a, dtype=np.float32, order="C", copy=True)
        if not np.isfinite(self.h).all():
            raise ValueError("nonfinite FP32 exchange coefficient")
        self.h.flags.writeable = False

    def __call__(self, z):
        """Return shape (batch,o*v) in FP64 after FP32 products and sums."""
        o, v, h = self.o, self.v, self.h
        x = np.asarray(z)
        if not np.isrealobj(x) or x.size == 0 or x.size % (o * v):
            raise ValueError("expected one or more real OV vectors")
        x = np.ascontiguousarray(x, dtype=np.float32).reshape(-1, o, v)
        y = np.zeros_like(x)
        for i in range(o):
            base = tri(i)
            for j in range(i + 1):
                block = h[base + j]
                # SciPy's default is the upper triangle in Fortran order.
                # Keep both results even if a BLAS wrapper copies its output.
                for t in range(len(x)):
                    y[t, i] = _spmv(
                        v, 1.0, block, x[t, j], beta=1.0, y=y[t, i], overwrite_y=1
                    )
                    if i != j:
                        y[t, j] = _spmv(
                            v, 1.0, block, x[t, i], beta=1.0, y=y[t, j], overwrite_y=1
                        )
        return y.reshape(-1, o * v).astype(np.float64)
