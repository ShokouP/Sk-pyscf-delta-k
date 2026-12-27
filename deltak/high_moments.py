"""One-fragment Cartesian and pair moments for identical translated densities.

Use HighMoments(mol, pos, signed, center, degree=12) with two symmetric AO
matrices in PySCF spherical order and a common local origin in bohr. No
two-electron integral is evaluated. Intended for small molecular systems.
"""

from dataclasses import dataclass
from itertools import product
import math

import numpy as np
from pyscf import gto


def _powers(n):
    """PySCF Cartesian order for homogeneous polynomials of degree n."""
    for i in range(n, -1, -1):
        for j in range(n - i, -1, -1):
            yield i, j, n - i - j


@dataclass
class _Shell:
    index: slice
    center: np.ndarray
    exponents: np.ndarray
    powers: np.ndarray
    transform: np.ndarray


def _shells(mol, origin):
    starts = mol.ao_loc_nr()
    coords = mol.atom_coords() - origin
    for i in range(mol.nbas):
        ell = int(mol.bas_angular(i))
        exps = mol.bas_exp(i)
        if ell > 15 or not np.all(np.isfinite(exps) & (exps > 0)):
            raise ValueError("unsupported shell or Gaussian exponent")
        # The Cartesian monomials below have no angular normalization.
        # In particular the s and p constants must be supplied by cart2sph.
        angular = gto.cart2sph(ell, normalized=None)
        radial = mol.bas_ctr_coeff(i) * gto.gto_norm(ell, exps)[:, None]
        transform = np.kron(radial, angular)
        if transform.shape[1] != starts[i+1] - starts[i]:
            raise ValueError("inconsistent spherical AO layout")
        yield _Shell(slice(starts[i], starts[i+1]), coords[mol.bas_atom(i)],
                     exps, np.array(list(_powers(ell))), transform)


def _normal_table(a, b, degree):
    """Return the primitive overlap scale and 1D moments for all three axes."""
    alpha = np.repeat(a.exponents, len(b.exponents))
    beta = np.tile(b.exponents, len(a.exponents))
    g = alpha + beta
    delta = a.center - b.center
    prefactor = (np.pi / g)**1.5 * np.exp(-(alpha / g)*beta*(delta @ delta))
    da = -(beta / g)[:, None] * delta
    db = (alpha / g)[:, None] * delta
    mean = (alpha[:, None]*a.center + beta[:, None]*b.center) / g[:, None]
    var = (0.5/g)[:, None]
    la, lb = int(a.powers[0, 0]), int(b.powers[0, 0])
    # t[i,j,k,p,d] is E[(X-A)^i (X-B)^j X^k] along axis d for pair p.
    t = np.empty((la+1, lb+1, degree+1, len(g), 3))
    t[0, 0, 0] = 1.
    t[0, 0, 1] = mean
    for k in range(2, degree+1):
        t[0, 0, k] = mean*t[0, 0, k-1] + (k-1)*var*t[0, 0, k-2]
    kv = np.arange(1, degree+1)[:, None, None] * var
    for i in range(la+1):
        for j in range(lb+1):
            if not (i or j):
                continue
            u, v, shift = (i-1, j, da) if i else (0, j-1, db)
            row = t[i, j]
            row[:] = shift * t[u, v]
            if u:
                row += u*var*t[u-1, v]
            if v:
                row += v*var*t[u, v-1]
            row[1:] += kv*t[u, v, :-1]
    cols = []
    for d in range(3):
        block = t[a.powers[:, None, d], b.powers[None, :, d], :, :, d]
        cols.append(block.transpose(3, 0, 1, 2).reshape(-1, degree+1))
    return prefactor, cols


def _one_body(mol, densities, center, degree):
    """Eliminate each shell pair immediately after contracting both densities."""
    powers = [p for n in range(degree+1) for p in _powers(n)]
    ix, iy, iz = np.array(powers).T
    shells = list(_shells(mol, center))
    total = np.zeros((2, len(powers)))
    correction = np.zeros_like(total)
    for i, a in enumerate(shells):
        for j in range(i+1):
            b = shells[j]
            block = a.transform @ densities[:, a.index, b.index] @ b.transform.T
            if not np.any(block):
                continue
            na, nb = len(a.exponents), len(b.exponents)
            ca, cb = len(a.powers), len(b.powers)
            weights = block.reshape(2, na, ca, nb, cb).transpose(0, 1, 3, 2, 4)
            weights = weights.reshape(2, na*nb, ca*cb)
            scale, (x, y, z) = _normal_table(a, b, degree)
            weights = (weights * ((1 if i == j else 2)*scale[:, None])).reshape(2, -1)
            for first in range(0, weights.shape[1], 512):
                sl = slice(first, first+512)
                vals = x[sl, :][:, ix] * y[sl, :][:, iy]
                vals *= z[sl, :][:, iz]
                step = np.einsum("dk,kt->dt", weights[:, sl], vals) - correction
                updated = total + step
                correction = (updated - total) - step
                total = updated
    if not np.isfinite(total).all():
        raise ArithmeticError("non-finite Gaussian moment")
    return tuple(dict(zip(powers, row.tolist())) for row in total)


def _pair(raw):
    """Raw moments of x-y. Interchanging the identical copies kills odd orders."""
    result = {}
    for k in raw:
        if sum(k) % 2:
            result[k] = 0.
            continue
        terms = []
        for p in product(*(range(j+1) for j in k)):
            q = tuple(j-i for i, j in zip(p, k))
            if p > q:
                continue
            factor = math.prod(math.comb(j, i) for i, j in zip(p, k))
            if p != q:
                factor *= 2
            terms.append((-1 if sum(p) % 2 else 1)*factor*raw[p]*raw[q])
        result[k] = math.fsum(terms)
    return result


def _radial(raw, degree):
    result = {}
    for h in range(degree//2 + 1):
        result[2*h] = math.fsum(
            math.comb(h, i)*math.comb(h-i, j)*raw[2*i, 2*j, 2*k]
            for i, j, k in _powers(h)
        )
    return result


def _harmonics(raw, axis, degree):
    """Contract r^n P_n(axis.z/r) via its homogeneous polynomial recurrence."""
    prev = {}
    cur = {(0, 0, 0): 1.}
    out = {0: raw[0, 0, 0]}
    for n in range(1, degree+1):
        nxt = {}
        for p in _powers(n):
            parts = []
            for d in range(3):
                q = list(p)
                if p[d]:
                    q[d] -= 1
                    parts.append((2*n-1)*float(axis[d])*cur[tuple(q)])
                if p[d] >= 2:
                    q[d] -= 1
                    parts.append(-(n-1)*prev[tuple(q)])
            nxt[p] = math.fsum(parts) / n
        if n % 2 == 0:
            out[n] = math.fsum(v*raw[p] for p, v in nxt.items())
        prev, cur = cur, nxt
    return out


def _check(label, actual, reference, scales):
    """Check using an absolute floor plus the absolute contraction weight."""
    delta = np.abs(np.asarray(actual) - reference)
    ratio = float(np.max(delta / (1. + np.asarray(scales))))
    if not math.isfinite(ratio) or ratio > 2.e-9:
        raise ArithmeticError(f"{label} mismatch in Gaussian moments ({ratio:.3g})")
    return dict(max_abs=float(np.max(delta)), max_scaled=ratio)


def _validate(mol, densities, center, raw, radial, pair_radial):
    """Independent one-electron operator checks, including every fourth component."""
    ref = []
    checks = {}
    keys = ("int1e_ovlp", "int1e_r", "int1e_rr", "int1e_rrr", "int1e_rrrr")
    with mol.with_common_orig(center):
        for n, key in enumerate(keys):
            mats = mol.intor(key, comp=3**n).reshape(3**n, mol.nao, mol.nao)
            expect = np.einsum("xij,dij->dx", mats, densities)
            scale = np.einsum("xij,dij->dx", abs(mats), abs(densities))
            powers = [tuple(idx.count(d) for d in range(3))
                      for idx in product(range(3), repeat=n)]
            actual = [[row[p] for p in powers] for row in raw]
            checks[key] = _check(key, actual, expect, scale)
            ref.append(expect.reshape((2,) + (3,)*n))
        r4 = mol.intor("int1e_r4")
        fourth = np.einsum("ij,dij->d", r4, densities)
        fourth_scale = np.einsum("ij,dij->d", abs(r4), abs(densities))
        checks["int1e_r4"] = _check("int1e_r4", [radial[4], _radial(raw[1], 4)[4]],
                                    fourth, fourth_scale)
    # The origin need not be the centroid of the positive density.
    m, v, q, t = [a[0] for a in ref[:4]]
    tr = np.trace(q)
    w2 = [2*m*tr, -2*(v @ v)]
    w4 = [2*m*fourth[0], 2*tr**2, 4*np.sum(q*q), -8*v @ np.einsum("ijj->i", t)]
    for n, terms in [(2, w2), (4, w4)]:
        checks[f"W{n}"] = _check(f"W{n}", pair_radial[n], math.fsum(terms),
                                  math.fsum(map(abs, terms)))
    return checks, tuple(a[1] for a in ref)


def _check_angular(ref, e, coeff):
    """Direct Cartesian low-order contractions, including any residual charge."""
    mass, mu, q, t, u = ref
    p = e @ mu
    qe = q @ e
    w = np.einsum("ijj->i", t)
    te = np.einsum("ijk,j,k->i", t, e, e)
    qee = e @ qe
    tr = np.trace(q)
    c2 = [mu @ mu, -3*p*p, 3*mass*qee, -mass*tr]
    b4 = [2*mass*np.einsum("ijkl,i,j,k,l", u, e, e, e, e),
          6*qee*qee, -8*p*(e @ te)]
    b2r2 = [2*mass*np.einsum("ijkk,i,j", u, e, e), 2*qee*tr, 4*(qe @ qe),
            -4*(mu @ te), -4*p*(e @ w)]
    r4 = [2*mass*np.einsum("iijj", u), 2*tr*tr, 4*np.sum(q*q), -8*(mu @ w)]
    c4 = [factor*v/8 for factor, row in [(35, b4), (-30, b2r2), (3, r4)] for v in row]
    for n, terms in [(2, c2), (4, c4)]:
        _check(f"C{n}", coeff[n], math.fsum(terms), math.fsum(map(abs, terms)))


class HighMoments:
    """Monomer moments and moments of the difference of two identical copies.

    pos and signed are symmetric AO density matrices, including any spin
    factors. The caller supplies the positive majorant and the signed probe.
    The origin center is a Cartesian three-vector in bohr. A and W map even
    degrees to radial moments of pos and its pair measure. coefficients(axis)
    returns a dictionary of signed pair coefficients for the same degrees.
    No trace correction, density normalization or moment clipping is applied.
    """

    def __init__(self, mol, pos, signed, center, degree=12):
        if (mol.cart or mol.has_ecp() or getattr(mol, "dimension", 0) != 0
                or mol.nao < 1 or not isinstance(degree, int)
                or not 4 <= degree <= 16 or degree % 2):
            raise ValueError("need a finite all-electron spherical basis and even degree 4..16")
        if not all(np.isrealobj(item) for item in (pos, signed, center)):
            raise ValueError("real densities and origin required")
        center = np.asarray(center, dtype=float)
        densities = np.array([pos, signed], dtype=float)
        if (center.shape != (3,) or not np.isfinite(center).all()
                or densities.shape != (2, mol.nao, mol.nao)
                or not np.isfinite(densities).all()
                or not np.allclose(densities, densities.transpose(0, 2, 1),
                                   atol=1.e-10, rtol=1.e-12)):
            raise ValueError("invalid center or non-symmetric AO density")
        densities = (densities + densities.transpose(0, 2, 1)) * .5
        self.degree = degree
        self.center = center.copy()
        raw = _one_body(mol, densities, center, degree)
        self.pos_raw, self.signed_raw = raw
        self.pos_pair, self.signed_pair = map(_pair, raw)
        self.A = _radial(self.pos_raw, degree)
        self.W = _radial(self.pos_pair, degree)
        for row in (self.pos_pair, self.signed_pair, self.A, self.W):
            if not all(map(math.isfinite, row.values())):
                raise ArithmeticError("non-finite pair or radial moment")
        if min(self.A.values()) < 0. or min(self.W.values()) < 0.:
            raise ArithmeticError("negative moment of the positive measure")
        self.checks, self._ref = _validate(mol, densities, center, raw, self.A, self.W)

    def coefficients(self, axis):
        """Return C[n] for the term C[n]/R**(n+1), using R in bohr."""
        if not np.isrealobj(axis):
            raise ValueError("expected a real direction")
        e = np.asarray(axis, dtype=float)
        if e.shape != (3,) or not np.isfinite(e).all() or not np.any(e):
            raise ValueError("need a nonzero finite three-vector")
        e = e / np.max(abs(e))
        e = e / np.linalg.norm(e)
        out = _harmonics(self.signed_pair, e, self.degree)
        if not all(map(math.isfinite, out.values())):
            raise ArithmeticError("non-finite signed harmonic moment")
        _check_angular(self._ref, e, out)
        return out
