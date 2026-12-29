# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""An occupied-space contraction for restricted global hybrid meta-GGA.
The five inputs order density, three Cartesian derivatives, then kinetic density.
Requires the sibling gradient library. No Laplacian-dependent terms.
"""

import sys
from pathlib import Path
from time import perf_counter as now
import numpy as np
from pyscf.dft import gen_grid, radi, numint

ROOT = Path(__file__).resolve().parent
if (ROOT.parents[1] / "gradients").is_dir():
    sys.path.insert(0, str(ROOT.parents[1] / "gradients"))
from deltak import DeltaK
from terminal import gather, parts, df_jk, one_electron, density
from linear import Grid, Cheap

D2 = ((4, 5, 6), (5, 7, 8), (6, 8, 9))


def global_factor(mf):
    g = mf.grids
    ni = mf._numint
    code = mf.xc
    omega, lr, k = ni.rsh_and_hybrid_coeff(code, spin=0)
    m = mf.mol
    if (
        m.cart
        or m.spin
        or getattr(m, "_pseudo", None)
        or m.has_ecp()
        or m.symmetry
        or m.omega
        or mf.do_nlc()
        or ni._xc_type(code) != "MGGA"
        or mf.small_rho_cutoff != 0
        or getattr(mf, "only_dfj", False)
        or omega != 0
        or not 0 < k <= 1
        or ni.libxc.needs_laplacian(code)
    ):
        raise ValueError(
            "Need real closed-shell global hybrid tau meta-GGA and full DF-JK"
        )
    if (
        g.becke_scheme is not gen_grid.original_becke
        or g.radii_adjust is not radi.treutler_atomic_radii_adjust
    ):
        raise ValueError("Expected original Becke and Treutler radii")
    if getattr(mf, "with_df", None) is None:
        raise ValueError("DF-JK required")
    return k


def features(phi):
    q = np.empty((5, phi.shape[1]))
    q[:4] = np.einsum("hgi,gi->hg", phi, phi[0])
    q[0] *= 2
    q[1:4] *= 4
    q[4] = np.einsum("hgi,hgi->g", phi[1:], phi[1:])
    return q


def pull(w, phi):
    # Adjoint of the five density features divided by four.
    d = np.empty_like(phi)
    d[0] = np.einsum("hg,hgi->gi", w[:4], phi)
    np.multiply(w[1:4, :, None], phi[0], out=d[1:])
    d[1:] += (0.5 * w[4, :, None]) * phi[1:]
    return d


def variation(phi, xi):
    q = np.empty((5, phi.shape[1]), dtype=phi.dtype)
    q[:4] = np.einsum("hgi,gi->hg", xi, phi[0])
    q[1:4] += np.einsum("hgi,gi->hg", phi[1:], xi[0])
    q[4] = 0.5 * np.einsum("hgi,hgi->g", phi[1:], xi[1:])
    return 4 * q


def potential(ao, w):
    v = w.copy()
    v[0] *= 0.5
    y = ao[0].T @ numint._scale_ao(ao[:4], v[:4])
    # The final symmetrization supplies a second copy of each tau block.
    for a in ao[1:4]:
        y += a.T @ ((0.25 * w[4, :, None]) * a)
    return y + y.T


def xc(mf, C, mode="dense", block=2048):
    """Joint grid energy, nuclear derivative and F, F C, or neither."""
    if mode not in ("dense", "occupied", "known"):
        raise ValueError("Invalid output choice")
    m = mf.mol
    ni = mf._numint
    n, no = C.shape
    G = np.zeros((m.natm, 3))
    GA = np.zeros((n, 3))
    energy = 0.0
    F = None if mode == "known" else np.zeros((n, n if mode == "dense" else no))
    points = 0
    for ia, x, w, back in parts(mf.grids, block):
        mask = gen_grid.make_mask(m, x)
        ao = ni.eval_ao(m, x, deriv=2, non0tab=mask, cutoff=mf.grids.cutoff)
        points += len(w)
        assert ao.shape == (10, len(w), n)
        phi = ao[:4] @ C
        rho = features(phi)
        e, v = ni.eval_xc_eff(mf.xc, rho, 1, xctype="MGGA")[:2]
        ew = np.ascontiguousarray(w * rho[0] * e)
        energy += float(np.sum(ew))
        back(ew, G)
        wv = np.ascontiguousarray(v * w)
        assert wv.shape == (5, len(w))
        z = pull(wv, phi)
        if mode == "dense":
            F += potential(ao, wv)
        elif mode == "occupied":
            for j in range(4):
                F += ao[j].T @ z[j]
        # For each derivative channel, accumulate derivatives by AO center.
        # Translating the integration point adds the opposite of their sum.
        W = (4 * C) @ z.transpose(0, 2, 1)
        for i in range(3):
            g = np.einsum("ng,gn->n", W[0], ao[i + 1])
            for j, k in enumerate(D2[i]):
                g += np.einsum("ng,gn->n", W[j + 1], ao[k])
            G[ia, i] += np.sum(g)
            GA[:, i] -= g
    return energy, F, G + gather(m, GA), points


def joint(mf, C, h, known=None):
    hyb = global_factor(mf)
    tic = now()
    ex, V, g1, ng = xc(mf, C, "dense" if known is None else "known")
    stop = now()
    ej, J, g2 = df_jk(mf, C, hyb, known is None)
    F = h + J + V if known is None else known
    G = one_electron(mf, C, F) + g1 + g2
    E = mf.energy_nuc() + 2 * np.sum((h @ C) * C) + ex + ej
    return E, F, G, dict(points=ng, xc_s=stop - tic, other_s=now() - stop)


class TauGrid(Grid):
    def __init__(self, mf, level=0, cap=360):
        self.hyb = global_factor(mf)
        super().__init__(mf, level, cap)

    def gga(self, d):
        # Cheap.apply supplies a spin-summed density, including DIIS guesses.
        r, _ = density(self.a, d)
        tau = sum(np.einsum("gi,gi->g", a @ d, a) for a in self.a[1:]) * 0.5
        q = np.vstack([r, tau])
        e, v = self.mf._numint.eval_xc_eff(self.mf.xc, q, 1, xctype="MGGA")[:2]
        return float(self.w @ (r[0] * e)), potential(self.a, v * self.w)

    def kernel(self, C):
        q = features(self.a @ C)
        f = self.mf._numint.eval_xc_eff(self.mf.xc, q, 2, xctype="MGGA")[2]
        assert f.shape == (5, 5, len(self.w)) and np.isfinite(f).all()
        return f * self.w


class Start(Cheap):
    def __init__(self, mf, grid, mode="delta", cap=384):
        self.mf = mf
        self.grid = grid
        self.hyb = grid.hyb
        self.mode = mode
        self.last = None
        self.hstats = dict(calls=0, jk_s=0.0, xc_s=0.0)
        df = mf.with_df
        if df._cderi is None:
            df.build()
        if not isinstance(df._cderi, np.ndarray):
            raise MemoryError("In-core DF required")
        self.cache = (
            DeltaK(df._cderi, mf.get_ovlp(), cap_mb=cap, policy="incremental")
            if mode == "delta"
            else None
        )
        self.tail = 4e-4
        self.shift = 0.0


class Response:
    """An inexact subspace response. Only applications use optional reduced precision."""

    def __init__(self, grid, cache, C, V, den, dtype=np.float32):
        self.den = den
        self.hyb = grid.hyb
        self.dtype = dtype
        self.C = C.astype(dtype, copy=False)
        self.V = V.astype(dtype, copy=False)
        self.A = np.ascontiguousarray(grid.a, dtype=dtype)
        self.phi = self.A @ self.C
        self.f = grid.kernel(C)
        n, o = C.shape
        P = len(cache) // n
        self.F = cache.astype(dtype, copy=False)
        self.Z = (self.F @ self.C).reshape(n, P * o)
        self.T = (
            (self.C.T @ self.Z)
            .reshape(o, P, o)
            .transpose(1, 0, 2)
            .copy()
            .reshape(P * o, o)
        )
        self.P = P
        self.calls = 0

    def apply(self, x):
        self.calls += 1
        X = self.V @ x.astype(self.dtype, copy=False)
        n, o = X.shape
        P = self.P
        M = (X.T @ self.Z).reshape(o, P, o).transpose(1, 0, 2).copy()
        tr = np.trace(M, axis1=1, axis2=2)
        M *= -self.hyb
        i = np.arange(o)
        M[:, i, i] += 4 * tr[:, None]
        out = self.Z @ M.reshape(P * o, o)
        out -= self.hyb * ((self.F @ X).reshape(n, P * o) @ self.T)
        drho = variation(self.phi, self.A @ X)
        v = np.einsum("ghp,hp->gp", self.f, drho).astype(self.dtype)
        y = pull(v, self.phi)
        for j in range(4):
            out += self.A[j].T @ y[j]
        return x * self.den + (self.V.T @ out).astype(float)
