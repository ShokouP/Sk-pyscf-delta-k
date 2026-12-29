"""Small, occupied-space CPU action for a coarse-grid RKS linearization.

Only trial directions use single precision. Residuals, rotations, the
semicanonical energy denominators and the target Fock are double precision.
"""

from __future__ import annotations
from time import perf_counter as now
import numpy as np
import scipy.linalg as la
from pyscf import dft, lib
from pyscf.dft import numint
from deltak import DeltaK
from terminal import parameters, density


def dot(x, y):
    return float(np.einsum("ij,ij", x, y))


def trial_density(C):
    return lib.tag_array(2.0 * C @ C.T, mo_coeff=C, mo_occ=np.full(C.shape[1], 2.0))


class Grid:
    def __init__(self, mf, level=0, cap=360):
        self.mf = mf
        grid = dft.gen_grid.Grids(mf.mol)
        grid.level = level
        grid.build(with_non0tab=True)
        if len(grid.weights) * 4 * 8 * mf.mol.nao > cap * 10**6:
            raise MemoryError("Coarse AO cache too large")
        self.native = grid
        self.w = grid.weights
        self.a = mf._numint.eval_ao(
            mf.mol, grid.coords, deriv=1, non0tab=grid.non0tab, cutoff=grid.cutoff
        )
        self.mb = self.a.nbytes * 1.0e-6

    def gga(self, d):
        rho, _ = density(self.a, d)
        e, v = self.mf._numint.eval_xc_eff(self.mf.xc, rho, 1, xctype="GGA")[:2]
        v = v * self.w
        v[0] *= 0.5
        f = self.a[0].T @ numint._scale_ao(self.a, v)
        return float(self.w @ (e * rho[0])), f + f.T

    def kernel(self, C):
        rho, _ = density(self.a, 2.0 * C @ C.T)
        f = self.mf._numint.eval_xc_eff(self.mf.xc, rho, 2, xctype="GGA")[2]
        return f * self.w


class Cheap:
    """One shared level-0 guess, with v1 trial-only DeltaK or native DF.
    Density fitting is fixed by the target. No integral file is modified."""

    def __init__(self, mf, grid, mode="delta", cap=384):
        self.mf = mf
        self.grid = grid
        self.hyb = parameters(mf)
        self.mode = mode
        self.last = None
        self.hstats = dict(calls=0, jk_s=0.0, xc_s=0.0)
        df = mf.with_df
        if df._cderi is None:
            df.build()
        if not isinstance(df._cderi, np.ndarray):
            raise ValueError("Need in-core DF")
        self.cache = None
        if mode != "native":
            self.cache = DeltaK(
                df._cderi,
                mf.get_ovlp(),
                cap_mb=cap,
                policy="incremental" if mode == "delta" else "rebuild",
            )
        self.tail = 4.0e-4
        self.shift = 0.0

    def apply(self, mol, dm, *args, **kw):
        tick = now()
        if self.cache is None:
            J, K = self.mf.get_jk(mol, dm, 1, True, True)
        else:
            J = self.mf.get_jk(mol, dm, 1, True, False)[0]
            K = self.cache.update(dm, self.tail)
        K *= self.hyb
        t = now()
        e, V = self.grid.gga(dm)
        self.last_xc = V
        self.last_e = e
        self.hstats["calls"] += 1
        self.hstats["xc_s"] += now() - t
        self.hstats["jk_s"] += t - tick
        ex = -0.25 * dot(dm, K)
        if self.cache is not None:
            if self.last is not None:
                d0, K0, e0 = self.last
                ex = e0 - 0.25 * dot(dm - d0, K + K0)
            self.last = (np.asarray(dm), K, ex)
        return lib.tag_array(
            V + J - 0.5 * K + self.shift, exc=e + ex, ecoul=0.5 * dot(dm, J), vj=J, vk=K
        )

    def run(self, seed, g=3.0e-5, shift=0.0, tail=4.0e-4):
        self.last = None
        self.shift = shift
        self.tail = tail
        mf = self.mf
        mf.conv_tol = 1.0e-8 if g > 1.0e-5 else max(1.0e-13, 0.2 * g * g)
        mf.conv_tol_grad = g
        mf.get_veff = self.apply
        try:
            mf.kernel(dm0=seed)
        finally:
            del mf.get_veff
        C = mf.mo_coeff
        return (
            np.ascontiguousarray(C[:, mf.mo_occ > 0]),
            np.ascontiguousarray(C[:, mf.mo_occ == 0]),
            bool(mf.converged),
            int(mf.cycles),
        )


def semicanonical(C, V, F):
    eo, Wo = la.eigh(C.T @ F @ C, check_finite=False)
    ev, Wv = la.eigh(V.T @ F @ V, check_finite=False)
    o = C @ Wo
    v = V @ Wv
    den = ev[:, None] - eo
    return o, v, den, v.T @ F @ o


def rotate(C, V, dx):
    # Exponential of the anti-symmetric occupied-virtual block matrix.
    U, w, H = la.svd(dx, full_matrices=False, check_finite=False)
    a, b = (C @ H.T), (V @ U)
    c = np.cos(w) - 1.0
    s = np.sin(w)
    return C + (a * c + b * s) @ H, V + (b * c - a * s) @ U.T


class Tangent:
    """Hessian divided by four in coordinates of an occupied-to-virtual rotation.

    The array B[mu,p,nu] is the resident v1 exchange cache. All right-hand
    sides are projected directly, avoiding a complete O(AO^2) output tensor
    per auxiliary direction. The MGGA and range-separated kernels are excluded.
    """

    def __init__(self, grid, B, C, V, den, typ=np.float32):
        self.typ = typ
        self.hyb = parameters(grid.mf)
        self.den = den
        n, o = C.shape
        p = len(B) // n
        self.B = B
        if B.dtype != typ:
            raise TypeError("Incompatible DF precision")
        self.n = n
        self.o = o
        self.p = p
        self.v = V.astype(typ)
        self.c = C.astype(typ)
        self.z = (B @ self.c).reshape(n, p * o)
        self.oo = (
            (self.c.T @ self.z)
            .reshape(o, p, o)
            .transpose(1, 0, 2)
            .copy()
            .reshape(p * o, o)
        )
        self.w = grid.kernel(C)
        self.g = len(grid.w)
        self.A = np.ascontiguousarray(grid.a, dtype=typ).reshape(4 * self.g, n)
        self.phi = (self.A @ self.c).reshape(4, self.g, o)
        self.calls = 0
        self.jk = self.xc = 0.0
        self.mb = (
            sum(v.nbytes for v in [self.z, self.oo, self.w, self.A, self.phi]) * 1.0e-6
        )

    def apply(self, x):
        self.calls += 1
        t = now()
        n, p, o = self.n, self.p, self.o
        U = self.v @ x.astype(self.typ)
        # t_p = U^T B_p C. delta F_ee C =
        # sum_p [ B_p C (4 tr t_p I - alpha t_p) - alpha B_p U (C^T B_p C) ].
        mix = (U.T @ self.z).reshape(o, p, o).transpose(1, 0, 2).copy()
        tr = np.trace(mix, axis1=1, axis2=2)
        mix *= -self.hyb
        k = np.arange(o)
        mix[:, k, k] += 4.0 * tr[:, None]
        k1 = self.z @ mix.reshape(p * o, o)
        k1 -= self.hyb * ((self.B @ U).reshape(n, p * o) @ self.oo)
        u = now()
        self.jk += u - t
        # First variation of (rho, grad rho); GGA weights pre-multiplied.
        co = self.phi
        xu = (self.A @ U).reshape(4, self.g, o)
        rho = np.einsum("hgi,gi->hg", xu, co[0])
        rho[1:] += np.einsum("hgi,gi->hg", co[1:], xu[0])
        v = (4.0 * np.einsum("khg,hg->kg", self.w, rho)).astype(self.typ)
        # Reuse the direction buffer in the adjoint contraction.
        xu[0] = np.einsum("hg,hgi->gi", v, co)
        np.multiply(v[1:, :, None], co[0], out=xu[1:])
        xc = self.A.T @ xu.reshape(4 * self.g, o)
        ans = x * self.den + (self.v.T @ (k1 + xc)).astype(float)
        self.xc += now() - u
        return ans


def cg(op, r, goal=1.5e-7, maximum=12, collect=False):
    # All convergence statements refer to the working linear system only.
    x = np.zeros_like(r)
    h = -r.copy()
    z = h / op.den
    p = z.copy()
    rz = dot(h, z)
    residuals = [2.0 * la.norm(h)]
    pairs = []
    for j in range(maximum):
        y = op.apply(p)
        if collect:
            pairs.append((p.copy(), y.copy()))
        curvature = dot(p, y)
        if not np.isfinite(curvature) or curvature <= 0:
            raise ArithmeticError("nonpositive curvature")
        alpha = rz / curvature
        x += alpha * p
        h -= alpha * y
        residuals.append(2.0 * la.norm(h))
        if residuals[-1] <= goal:
            break
        z = h / op.den
        val = dot(h, z)
        p = z + (val / rz) * p
        rz = val
    return (
        x,
        dict(
            residuals=residuals,
            iterations=op.calls,
            action_jk_s=op.jk,
            action_xc_s=op.xc,
            tmp_MB=op.mb,
            step_norm=la.norm(x),
        ),
        pairs,
    )
