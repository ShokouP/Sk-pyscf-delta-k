# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Batched matrix-free DF-RKS induced potentials for trial response solves.

Use the stationary C with occupied columns first. The action has the convention
of pyscf.hessian.rhf.gen_vind, including the occupied rows and no orbital gap.
Recheck the result with the original target operator. A reduced grid or FP32
action is only a preconditioning model.
"""

from time import perf_counter
import numpy as np
from pyscf import lib
from pyscf.dft import gen_grid
from grid2 import parameters, kernel
from dense import grid_for
from validate import room


def _jk(L, u, hyb):
    """u[a,b,i] holds b trial columns. L[p,i,a] stores symmetric MO factors."""
    n, b, o = u.shape
    p = len(L)
    if not hyb:
        # Only occupied rows of L are present.
        M = L.reshape(p, o * n)
        flat = u.transpose(2, 0, 1).reshape(o * n, b)
        return (M.T @ (4 * (M @ flat))).reshape(o, n, b).transpose(1, 2, 0)

    # For each auxiliary index, M=L[:, :o], T=L[:o, :o].
    # The action is 4 M tr(M^T u) - hyb (M u^T M + L u T).
    M = np.ascontiguousarray(L[:, :o]).reshape(p * o, n)
    T = np.ascontiguousarray(L[:, :o, :o]).reshape(p * o, o)
    mu = (M @ u.reshape(n, b * o)).reshape(p, o, b, o)
    tr = np.einsum("pibi->pb", mu)
    # Fold both exchange contractions and the Coulomb term into one L pullback.
    mix = (u.reshape(n * b, o) @ T.T).reshape(n, b, p, o).transpose(2, 0, 1, 3).copy()
    mix[:, :o] += mu.transpose(0, 3, 2, 1)
    mix *= -hyb
    diagonal = np.einsum("pibi->pbi", mix[:, :o])
    diagonal += 4 * tr[:, :, None]
    return (L.reshape(p * n, n).T @ mix.reshape(p * n, b * o)).reshape(n, b, o)


def _xc(A, F, u):
    """Transition features, point kernel, adjoint pull. F includes 4 times w."""
    n, b, o = u.shape
    nt, _, g = F.shape
    phi = A[:, :, :o]
    flat = A.reshape(4 * g, n)
    du = (flat @ u.reshape(n, b * o)).reshape(4, g, b, o)
    dq = np.empty((nt, g, b), dtype=u.dtype)
    np.einsum("hgbi,gi->hgb", du, phi[0], out=dq[:4])
    dq[1:4] += np.einsum("hgi,gbi->hgb", phi[1:], du[0])
    if nt == 5:
        dq[4] = 0.5 * np.einsum("hgbi,hgi->gb", du[1:], phi[1:])
    v = np.einsum("hkg,kgb->hgb", F, dq)
    # Reuse the variation buffer for the adjoint. Tau contributes half on
    # each side, with the common spin/variation factor already in the kernel.
    np.einsum("hgb,hgi->gbi", v[:4], phi, out=du[0])
    for j in range(1, 4):
        np.multiply(v[j, :, :, None], phi[0, :, None, :], out=du[j])
        if nt == 5:
            du[j] += (0.5 * v[4, :, :, None]) * phi[j, :, None, :]
    return (flat.T @ du.reshape(4 * g, b * o)).reshape(n, b, o)


class Approx:
    """Cache MO factors and grid tiles, then stream any uncached tiles.

    cap_mb limits retained transformed arrays in decimal MB. PySCF's own DF
    and grid objects, the reference coefficients, caller inputs, output and
    temporary block workspaces are separate. Keep the SCF model unchanged
    for the lifetime of this operator. stats counts successful applications.
    """

    def __init__(self, mf, C, no, level=0, dtype=np.float32, cap_mb=300):
        start = perf_counter()
        room()
        dt = np.dtype(dtype)
        if dt not in (np.dtype(np.float32), np.dtype(np.float64)):
            raise ValueError("expected float32 or float64")
        if not np.isfinite(cap_mb) or cap_mb < 0:
            raise ValueError("invalid cache budget")
        if (
            np.iscomplexobj(C)
            or np.ndim(C) != 2
            or C.shape[0] != mf.mol.nao
            or not isinstance(no, (int, np.integer))
            or not 0 < no < C.shape[1]
            or 2 * no != mf.mol.nelectron
            or not np.isfinite(C).all()
        ):
            raise ValueError(
                "expected real MO coefficients with occupied columns first"
            )
        self.kind, k = parameters(mf)
        self.mf, self.dtype, self.hyb = mf, dt, dt.type(k)
        self.C = np.array(C, dtype=np.float64, order="C", copy=True)
        self.n, self.no = n, o = C.shape[1], int(no)
        self.nt = nt = 5 if self.kind == "MGGA" else 4
        self.grid = grid_for(mf, level)
        if self.grid.weights is None:
            self.grid.build(with_non0tab=True)
        count = int(np.count_nonzero(self.grid.weights))
        naux = int(mf.with_df.get_naoaux())
        nao = C.shape[0]
        cap = int(cap_mb * 1e6)
        size = dt.itemsize
        work = min(48_000_000, max(2_000_000, cap // 5))
        # Tile lengths account for FP64 AO-to-MO transforms. The inner batch
        # limits bound the large (aux,n,b,o) and (4,grid,b,o) work arrays.
        self.pblock = max(1, min(128, work // (32 * max(nao, n) ** 2)))
        self.gblock = max(
            1, min(1536, work // (8 * (4 * nao + 4 * n + 3 * nt * nt + 64)))
        )
        self.pbatch = max(1, work // (size * (3 * self.pblock + 4) * n * o))
        self.gbatch = max(
            1, work // (size * (self.gblock * (5 * o + 3 * nt) + 4 * n * o))
        )

        full = size * naux * n * (n if self.hyb else o)
        packed = size * naux * n * (n + 1) // 2
        grid_bytes = count * size * (4 * n + nt * nt)
        # Prefer full factors. Pack symmetric hybrid factors if it saves a
        # streamed transform or allows the whole grid to remain resident.
        self.packed = bool(
            self.hyb
            and packed <= cap
            and (full > cap or packed + grid_bytes <= cap < full + grid_bytes)
        )
        self.df_cache = None
        if full <= cap or self.packed:
            self.df_cache = list(self._transform_df(self.packed))
        df_bytes = sum(a.nbytes for a in self.df_cache or ())
        self.grid_cache = []
        self.grid_start = 0
        xc_bytes = cached_points = 0
        for j in range(0, len(self.grid.weights), self.gblock):
            live = int(np.count_nonzero(self.grid.weights[j : j + self.gblock]))
            if df_bytes + xc_bytes + live * size * (4 * n + nt * nt) > cap:
                break
            if live:
                A, F = self._grid_tile(j)
                self.grid_cache.append((A, F))
                xc_bytes += A.nbytes + F.nbytes
                cached_points += live
            self.grid_start = j + self.gblock
        self.stats = dict(
            pair_dim=n * o,
            points=count,
            naux=naux,
            precision=dt.name,
            level=int(self.grid.level),
            calls=0,
            products=0,
            jk_s=0.0,
            xc_s=0.0,
            df_cache="stream"
            if self.df_cache is None
            else "packed"
            if self.packed
            else "full",
            cached_points=cached_points,
            cache_MB=(df_bytes + xc_bytes) * 1e-6,
            df_MB=df_bytes * 1e-6,
            grid_MB=xc_bytes * 1e-6,
            aux_block=self.pblock,
            grid_block=self.gblock,
            aux_batch=self.pbatch,
            grid_batch=self.gbatch,
            build_s=perf_counter() - start,
        )

    def _transform_df(self, packed):
        C = self.C
        lhs = C.T if self.hyb else C[:, : self.no].T
        for row in self.mf.with_df.loop(blksize=self.pblock):
            room()
            if np.iscomplexobj(row):
                raise ValueError("real DF factors required")
            L = lhs @ (lib.unpack_tril(np.asarray(row, dtype=np.float64)) @ C)
            if packed:
                # Pack in double precision before conversion.
                L = lib.pack_tril(L)
            elif self.hyb:
                L = (L + L.transpose(0, 2, 1)) * 0.5
            L = np.ascontiguousarray(L, dtype=self.dtype)
            if not np.isfinite(L).all():
                raise FloatingPointError("nonfinite MO factor")
            yield L

    def _df_tiles(self):
        if self.df_cache is None:
            yield from self._transform_df(False)
        else:
            for block in self.df_cache:
                yield lib.unpack_tril(block) if self.packed else block

    def _grid_tile(self, j):
        room()
        grid, mf = self.grid, self.mf
        weights = grid.weights[j : j + self.gblock]
        live = weights != 0
        coords = np.ascontiguousarray(grid.coords[j : j + self.gblock][live])
        mask = gen_grid.make_mask(mf.mol, coords)
        ao = mf._numint.eval_ao(
            mf.mol, coords, deriv=1, non0tab=mask, cutoff=grid.cutoff
        )
        A = ao @ self.C
        f = kernel(mf, self.kind, A[:, :, : self.no], 2)[2][: self.nt, : self.nt]
        F = f * (4 * weights[live])
        # Two MO values on each side of f_xc. Rescale in FP64 to tame tau
        # tails before storing the four factors in reduced precision.
        scale = np.max(np.abs(F), axis=(0, 1))
        scale[scale == 0] = 1.0
        A *= np.sqrt(np.sqrt(scale))[None, :, None]
        F /= scale[None, None, :]
        A = np.ascontiguousarray(A, dtype=self.dtype)
        F = np.ascontiguousarray(F, dtype=self.dtype)
        if not np.isfinite(A).all() or not np.isfinite(F).all():
            raise FloatingPointError("nonfinite grid cache")
        return A, F

    def _grid_tiles(self):
        yield from self.grid_cache
        for j in range(self.grid_start, len(self.grid.weights), self.gblock):
            if np.any(self.grid.weights[j : j + self.gblock]):
                yield self._grid_tile(j)

    def apply(self, U):
        """Return induced MO potential columns with U's shape and floating dtype."""
        U = np.asarray(U)
        if (
            U.ndim != 3
            or U.shape[1:] != (self.n, self.no)
            or U.dtype not in (np.dtype(np.float32), np.dtype(np.float64))
        ):
            raise ValueError("expected float32/64 U[batch,nmo,no]")
        if not len(U):
            return np.empty_like(U)
        room()
        out = np.zeros(U.shape, dtype=np.float64)
        t = perf_counter()
        for L in self._df_tiles():
            for j in range(0, len(U), self.pbatch):
                sl = slice(j, j + self.pbatch)
                u = np.ascontiguousarray(U[sl].transpose(1, 0, 2), dtype=self.dtype)
                out[sl] += _jk(L, u, self.hyb).transpose(1, 0, 2)
        t1 = perf_counter()
        for A, F in self._grid_tiles():
            for j in range(0, len(U), self.gbatch):
                sl = slice(j, j + self.gbatch)
                u = np.ascontiguousarray(U[sl].transpose(1, 0, 2), dtype=self.dtype)
                out[sl] += _xc(A, F, u).transpose(1, 0, 2)
        out = out.astype(U.dtype, copy=False)
        if not np.isfinite(out).all():
            raise FloatingPointError("nonfinite induced potential")
        self.stats["jk_s"] += t1 - t
        self.stats["xc_s"] += perf_counter() - t1
        self.stats["calls"] += 1
        self.stats["products"] += len(U)
        return out
