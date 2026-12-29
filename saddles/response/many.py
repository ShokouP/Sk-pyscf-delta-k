# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Independent preconditioned CG recurrences sharing a batched operator call."""

import numpy as np


def _dot(x, y):
    return np.einsum("bij,bij->b", x, y, dtype=np.float64, optimize=False)


def solve(apply, rhs, diag, tol, maxiter=32, dtype=np.float32):
    """Solve A X = rhs from zero, one independent real SPD system per row.

    rhs is (d,nv,no). The positive diagonal (nv,no) divides each residual.
    apply(P) must leave P unchanged and return the full action including the
    gap on a variable batch (b,nv,no) in the working dtype. Dot products
    accumulate in FP64. tol is an absolute Euclidean norm per right-hand side.

    Return X in the working dtype and a JSON-ready dict. iterations counts
    attempted products per row. failed lists zero-based indices requiring
    fallback. Stopped rows retain their last finite iterate. residual_norm is
    recursive (null if unavailable). Verify rhs - A X externally, including
    rows marked converged, before accepting a solution.
    """
    dtype = np.dtype(dtype)
    if dtype not in (np.dtype(np.float32), np.dtype(np.float64)):
        raise ValueError("dtype must be float32 or float64")
    if not isinstance(maxiter, (int, np.integer)) or maxiter < 0:
        raise ValueError("maxiter must be a nonnegative integer")
    tol = float(tol)
    if not np.isfinite(tol) or tol < 0:
        raise ValueError("tol must be finite and nonnegative")
    if np.iscomplexobj(rhs) or np.iscomplexobj(diag):
        raise ValueError("real inputs required")
    rhs = np.asarray(rhs, dtype=dtype, order="C")
    diag = np.asarray(diag, dtype=dtype, order="C")
    if rhs.ndim != 3 or diag.shape != rhs.shape[1:]:
        raise ValueError("expected rhs (d,nv,no) and diag (nv,no)")
    if not np.isfinite(diag).all() or np.any(diag <= 0):
        raise ValueError("diag must be finite and strictly positive")

    d = len(rhs)
    x = np.zeros_like(rhs)
    norms = np.sqrt(_dot(rhs, rhs))
    status = np.full(d, "maxiter", dtype=object)
    status[norms <= tol] = "converged"
    status[~np.isfinite(norms)] = "nonfinite_rhs"
    iterations = np.zeros(d, dtype=np.int64)
    batches = []
    ids = np.flatnonzero(status == "maxiter")
    r = rhs[ids]
    old_rz = p = None

    for step in range(maxiter):
        if not ids.size:
            break
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            z = r / diag
            rz = _dot(r, z)
            if step:
                assert old_rz is not None and p is not None
                beta = (rz / old_rz).astype(dtype)
                p = z + beta[:, None, None] * p
            else:
                p = z
        ok = (rz > 0) & np.isfinite(rz) & np.isfinite(p).all(axis=(1, 2))
        if not ok.all():
            status[ids[~ok]] = "breakdown"
            ids, r, p, rz = ids[ok], r[ok], p[ok], rz[ok]
            if not ids.size:
                break

        batches.append(int(ids.size))
        iterations[ids] += 1
        ap = np.asarray(apply(p), dtype=dtype)
        if ap.shape != p.shape:
            raise ValueError("apply must preserve the active batch shape")
        curvature = _dot(p, ap)
        valid = np.isfinite(curvature) & (curvature > 0)
        if not valid.all():
            status[ids[~np.isfinite(curvature)]] = "nonfinite_action"
            status[ids[np.isfinite(curvature) & (curvature <= 0)]] = (
                "nonpositive_curvature"
            )
            if not valid.any():
                break
            ids, r, p, ap = ids[valid], r[valid], p[valid], ap[valid]
            rz, curvature = rz[valid], curvature[valid]

        with np.errstate(over="ignore", invalid="ignore"):
            alpha = (rz / curvature).astype(dtype)[:, None, None]
            trial = x[ids] + alpha * p
            r = r - alpha * ap
            rn = np.sqrt(_dot(r, r))
        ok = (
            (alpha[:, 0, 0] > 0) & np.isfinite(rn) & np.isfinite(trial).all(axis=(1, 2))
        )
        status[ids[~ok]] = "breakdown"
        if ok.all():
            x[ids], norms[ids] = trial, rn
        else:
            x[ids[ok]], norms[ids[ok]] = trial[ok], rn[ok]
        status[ids[ok & (rn <= tol)]] = "converged"
        keep = ok & (rn > tol)
        if keep.all():
            old_rz = rz
        else:
            ids, r, p, old_rz = ids[keep], r[keep], p[keep], rz[keep]

    failed = np.flatnonzero(status != "converged").tolist()
    info = dict(
        converged=not failed,
        fallback=bool(failed),
        failed=failed,
        status=status.tolist(),
        iterations=iterations.tolist(),
        residual_norm=[float(v) if np.isfinite(v) else None for v in norms],
        calls=len(batches),
        products=sum(batches),
        batch_sizes=batches,
    )
    return x, info
