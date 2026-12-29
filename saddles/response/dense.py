# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Small-system orbital Hessians and matched final evaluation.

Build the symmetric MO-pair response directly from density-fitted integrals
and a weighted kernel. For a reduced grid this matrix is a preconditioner.
Every accepted candidate uses a fresh action of the original CPU operator.
"""

from time import perf_counter
import numpy as np
import scipy.linalg as la
from pyscf import lib
from pyscf.hessian import rhf
from pyscf.dft import gen_grid
from grid2 import parameters, kernel
from validate import room
from many import solve


def packed_jk(mf, C, no, hyb, dtype=np.float32):
    """4 (ai|bj) - h ((aj|bi) + (ab|ij)) with a,b in all MOs."""
    df = mf.with_df
    if df._cderi is None:
        df.build()
    n = C.shape[1]
    nk = n * no
    k = dtype(hyb)
    acc = np.zeros((nk, nk), dtype=float)
    # Small BLAS blocks. Preserve cancellation before casting to working precision.
    for row in df.loop(blksize=112):
        room()
        mo = (C.T @ (lib.unpack_tril(row) @ C)).astype(dtype)
        ai = np.ascontiguousarray(mo[:, :, :no]).reshape(len(row), nk)
        R = (ai.T @ ai).reshape(n, no, n, no)
        T = 4 * R - k * R.transpose(0, 3, 2, 1)
        if hyb:
            ij = np.ascontiguousarray(mo[:, :no, :no]).reshape(len(row), no**2)
            z = mo.reshape(len(row), n**2).T @ ij
            T -= k * z.reshape(n, n, no, no).transpose(0, 2, 1, 3)
        acc += T.reshape(nk, nk)
    return acc


def transitions(A, B, nt):
    # The derivative of q wrt a real occupied perturbation divided by four.
    # A and B are (value,dx,dy,dz) at the same points in the full & occupied bases.
    g, n, o = A.shape[1], A.shape[2], B.shape[2]
    M = np.empty((nt, g, n, o), dtype=np.float64)
    M[0] = A[0, :, :, None] * B[0, :, None, :]
    for h in range(1, 4):
        M[h] = A[h, :, :, None] * B[0, :, None, :] + A[0, :, :, None] * B[h, :, None, :]
    if nt == 5:
        M[4] = 0.5 * np.einsum("hga,hgi->gai", A[1:], B[1:])
    return M.reshape(nt, g, -1)


def grid_for(mf, level):
    if level is None or level == mf.grids.level:
        return mf.grids
    if not isinstance(level, int) or not 0 <= level <= 9:
        raise ValueError("grid level")
    m = gen_grid.Grids(mf.mol)
    m.level = level
    return m.build(with_non0tab=True)


def dense(mf, C, no, level=None, dtype=np.float32, cap=1600, base=None):
    """Induced potential on all (a,i) columns. The gap is added separately."""
    n = C.shape[1]
    k = n * no
    if k > cap:
        raise MemoryError("dense orbital-pair cap")
    typ, hyb = parameters(mf)
    nt = 4 if typ == "GGA" else 5
    if dtype not in (np.float32, np.float64):
        raise ValueError("precision")
    t = perf_counter()
    if base is not None and (base.shape != (k, k) or base.dtype != np.float64):
        raise ValueError("Invalid cached J/K matrix")
    A = packed_jk(mf, C, no, hyb, dtype) if base is None else base.copy()
    t1 = perf_counter()
    grid = grid_for(mf, level)
    count = 0
    tile = max(56, min(1008, (2800000 // (k * nt * 56)) * 56))
    for j in range(0, len(grid.weights), tile):
        room()
        coords = grid.coords[j : j + tile]
        weights = grid.weights[j : j + tile]
        keep = weights != 0
        if not np.any(keep):
            continue
        w = weights[keep]
        pts = np.ascontiguousarray(coords[keep])
        mask = gen_grid.make_mask(mf.mol, pts)
        AO = mf._numint.eval_ao(mf.mol, pts, deriv=1, non0tab=mask, cutoff=grid.cutoff)
        U = AO @ C
        O = U[:, :, :no]
        f = kernel(mf, typ, O, 2)[2][:nt, :nt]
        # Some tau kernels have very large entries in the tail. Scale the two
        # factors per point in FP64 before reducing the product precision.
        B = transitions(U, O, nt)
        D = 4 * w * f
        scale = np.sqrt(np.max(abs(D), axis=(0, 1)))
        scale[scale == 0] = 1
        W = np.einsum("acg,cgk->agk", D / scale, B)
        B *= scale[None, :, None]
        x = B.reshape(-1, k).astype(dtype, copy=False)
        y = W.reshape(-1, k).astype(dtype, copy=False)
        if not np.isfinite(x).all() or not np.isfinite(y).all():
            raise FloatingPointError("feature overflow")
        A += x.T @ y
        count += len(w)
    stats = dict(
        pair_dim=k,
        points=count,
        jk_s=t1 - t,
        xc_s=perf_counter() - t1,
        asym=float(np.max(abs(A - A.T))),
        matrix_MB=A.nbytes * 1e-6,
        precision=np.dtype(dtype).name,
        level=grid.level,
    )
    if not np.isfinite(A).all():
        raise FloatingPointError("matrix overflow")
    return (A + A.T) * 0.5, stats


def rhs(e, F1, S1):
    no = F1.shape[2]
    return e[no:, None] - e[:no], -(F1 - S1 * e[:no])[:, no:]


def residual(X, Y, gap, b):
    return b - gap * X[:, X.shape[2] :] - Y[:, X.shape[2] :]


def native_action(mf, C, occ):
    op = rhf.gen_vind(mf, C, occ)

    def apply(X):
        room()
        return np.asarray(op(X), dtype=float).reshape(X.shape)

    return apply


def propose(A, e, F1, S1, cg_tol=None, dtype=np.float32):
    no = F1.shape[2]
    q = no**2
    d = len(F1)
    gap, b = rhs(e, F1, S1)
    X = np.zeros_like(F1)
    X[:, :no] = -0.5 * S1[:, :no]
    R = b.reshape(d, -1) - X[:, :no].reshape(d, q) @ A[:q, q:]
    L = A[q:, q:].copy()
    L.flat[:: len(L) + 1] += gap.ravel()
    if cg_tol is not None:
        P = L.astype(dtype)

        def apply(xx):
            return (xx.reshape(len(xx), -1) @ P).reshape(xx.shape)

        target = R.reshape(d, *gap.shape)
        H, info = solve(apply, target, gap, cg_tol, maxiter=48, dtype=dtype)
        X[:, no:] = H
        if info["fallback"]:
            raise ArithmeticError("CG failed: " + str(info["failed"]))
        return X, None, info
    factor = la.cho_factor(L)
    X[:, no:] = la.cho_solve(factor, R.T).T.reshape(d, *gap.shape)
    return X, factor, dict(fallback=False, calls=0)


def direct(
    mf,
    C,
    e,
    occ,
    F1,
    S1,
    tol,
    *,
    level=None,
    dtype=np.float32,
    updates=3,
    cg_tol=None,
    strict=True,
):
    """A trial solve followed by a measured, full-precision, target-grid action.
    tol is the Frobenius norm over all right-hand sides. Native fallback
    is charged in strict mode. The fitted operator is never the final check.
    """
    from engine import native_response

    no = F1.shape[2]
    diag, b = rhs(e, F1, S1)
    stats = dict(verified=False, used_fallback=False, steps=[], target=float(tol))
    try:
        if not np.isfinite(tol) or tol <= 0 or int(updates) != updates or updates < 0:
            raise ValueError("invalid residual controls")
        t = perf_counter()
        A, build = dense(mf, C, no, level, dtype)
        stats.update(build)
        t0 = perf_counter()
        X, factor, solver = propose(A, e, F1, S1, cg_tol, dtype)
        stats.update(solver=solver, trial_s=perf_counter() - t0)
        Ymodel = (X.reshape(len(X), -1) @ A.T).reshape(X.shape)
        del A
        stats["initial_s"] = perf_counter() - t
        apply = native_action(mf, C, occ)
        for j in range(updates + 1):
            t0 = perf_counter()
            Y = apply(X)
            R = residual(X, Y, diag, b)
            val = float(np.linalg.norm(R))
            if j == 0:
                stats["trial_action_error"] = float(np.max(abs(Ymodel - Y)))
            if not np.isfinite(val) or not np.isfinite(Y).all():
                raise ArithmeticError("nonfinite target action")
            stats["steps"].append(
                dict(
                    residual=val,
                    maximum=float(np.max(abs(R))),
                    wall_s=perf_counter() - t0,
                )
            )
            stats["calls"] = len(stats["steps"])
            if val <= tol:
                stats["verified"] = True
                return X, Y, stats
            if j == updates or factor is None:
                break
            if j and val >= 0.95 * stats["steps"][-2]["residual"]:
                break
            X[:, no:] += la.cho_solve(factor, R.reshape(len(R), -1).T).T.reshape(
                R.shape
            )
        if not strict:
            return X, Y, stats
        raise ArithmeticError("trial residual failed")
    except (ArithmeticError, np.linalg.LinAlgError, MemoryError) as error:
        if not strict:
            raise
        room()
        stats.update(used_fallback=True, reason=str(error))
        X, Y, extra = native_response(mf, C, e, occ, F1, S1, min(tol * 0.01, 1.0e-10))
        val = float(np.linalg.norm(residual(X, Y, diag, b)))
        if not np.isfinite(val) or val > tol:
            raise ArithmeticError(
                "both solves failed the physical residual test"
            ) from error
        stats.update(verified=True, native=extra, final_residual=val)
        return X, Y, stats
