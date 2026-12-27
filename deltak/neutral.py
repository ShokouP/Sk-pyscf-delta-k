"""Absolute error estimates for the direct Coulomb coupling of identical transitions.

Only one-molecule integrals enter this module. Both copies have the same phase
and orientation. All distances passed to plan() are in angstrom. Energy
outputs are in hartree. See NEUTRAL.md for assumptions and proofs.
"""

import math

import numpy as np
from pyscf.data import nist
from scipy.special import gammaincc, gammaln


class NeutralCoupling:
    """Real, symmetric, charge-neutral transition in orthonormal orbitals."""

    def __init__(self, mol, orbitals, transition, *, degree=None):
        self.high = None
        if degree is not None and (
            not isinstance(degree, int) or not 6 <= degree <= 16 or degree % 2
        ):
            raise ValueError("use an even moment degree from 6 to 16")
        c, d = np.asarray(orbitals), np.asarray(transition)
        if (
            mol.cart or mol.has_ecp() or getattr(mol, "dimension", 0) != 0
            or c.ndim != 2 or c.shape[0] != mol.nao or c.shape[1] < 1
            or d.shape != (c.shape[1], c.shape[1])
            or not np.isrealobj(c) or not np.isrealobj(d)
            or not np.isfinite(c).all() or not np.isfinite(d).all()
        ):
            raise ValueError("need a real molecular transition in a spherical basis")
        c = np.asarray(c, dtype=float)
        d = np.asarray(d, dtype=float)
        ident = np.eye(len(d))
        s = mol.intor_symmetric("int1e_ovlp")
        if not np.allclose(c.T @ s @ c, ident, atol=1e-8, rtol=0):
            raise ValueError("orbitals must be orthonormal")
        if not np.allclose(d, d.T, atol=1e-11, rtol=0) or abs(np.trace(d)) > 1e-10:
            raise ValueError("need a symmetric neutral transition")
        self.removed_charge = float(np.trace(d))
        d = (d + d.T) / 2 - (self.removed_charge / len(d)) * ident
        vals, vecs = np.linalg.eigh(d)
        self.mass = float(np.sum(abs(vals)))
        if self.mass == 0:
            return
        v = c @ (vecs * np.sqrt(abs(vals)))
        pos = v @ v.T
        signed = c @ d @ c.T

        def average(p, key, ncomp=1):
            a = mol.intor(key, comp=ncomp)
            return np.einsum("...ij,ji->...", a, p)

        self.vmax = math.sqrt(2 * self.mass * float(average(pos, "int1e_kin")))
        with mol.with_common_orig((0., 0., 0.)):
            self.center = average(pos, "int1e_r", 3) / self.mass
        with mol.with_common_orig(self.center):
            self.mu = average(signed, "int1e_r", 3)
            self.s2 = average(signed, "int1e_rr", 9).reshape(3, 3)
            self.q = average(pos, "int1e_rr", 9).reshape(3, 3)
            self.a4 = float(average(pos, "int1e_r4"))
            self.s3 = average(signed, "int1e_rrr", 27).reshape(3, 3, 3)
            v3 = average(pos, "int1e_rrr", 27).reshape(3, 3, 3)
            self.vnorm = float(np.linalg.norm(np.einsum("ijj->i", v3)))
        self.a2 = float(np.trace(self.q))
        self.qnorm = float(np.linalg.norm(self.q, 2))
        self.w4 = 2 * self.mass * self.a4 + 2 * self.a2**2 + 4 * float(np.sum(self.q**2))
        if not np.isfinite(self.w4) or self.w4 <= 0:
            raise ArithmeticError("invalid moments")
        self.radial = _radial_blocks(mol, self.center, pos)
        if degree is not None:
            from .high_moments import HighMoments
            self.high = HighMoments(mol, pos, signed, self.center, degree=degree)

    def coefficients(self, axis):
        """Return coefficients of R^-3 and R^-5 with R in bohr."""
        e = _unit(axis)
        if self.mass == 0:
            return 0., 0.
        p, q = e @ self.mu, e @ self.s2 @ e
        w = np.einsum("ijj->i", self.s3)
        t = np.einsum("ijk,j,k->i", self.s3, e, e)
        trace = np.trace(self.s2)
        a = 6*q*q - 8*p*(e @ t)
        b = 2*q*trace + 4*np.sum((self.s2 @ e)**2) - 4*(self.mu @ t) - 4*p*(e @ w)
        c = 2*trace**2 + 4*np.sum(self.s2**2) - 8*(self.mu @ w)
        return float(self.mu @ self.mu - 3*p*p), float((35*a - 30*b + 3*c)/8)

    def _bounds(self, r, steps):
        if self.mass == 0:
            return 0., 0.
        knots = np.arange(1, steps + 1) * (0.995 * r / steps)
        b0, b2, b4, b6 = _tail(self.radial, knots / 2)
        m = self.mass
        b0, b2, b4 = np.minimum(b0, m), np.minimum(b2, self.a2), np.minimum(b4, self.a4)
        u0 = np.minimum(m*m, 2*m*b0)
        u2 = np.minimum(2*m*self.a2, 2*(m*b2 + self.a2*b0))
        u4 = np.minimum(self.w4, np.minimum(32*m*b4, 2*(
            m*b4 + (2*self.a2 + 4*self.qnorm)*b2
            + 4*self.vnorm*np.sqrt(b0*b2) + self.a4*b0
        )))
        y = (knots/r)**2
        far = 2*self.vmax*b0 + u0/r + u2/r**3
        base = np.r_[self.w4, u4[:-1]]

        def estimate(f, exterior):
            near = np.cumsum(np.diff(f, prepend=0.0)*base)/r**5
            return float(np.min(near + exterior))

        e4 = estimate(1/(1-y), np.minimum(far, 32*self.vmax*b4/r**4))
        e6 = estimate(y/(1-y), np.minimum(far + u4/r**5, 128*self.vmax*b6/r**6))
        return e4, e6

    def plan(self, distance_A, axis, *, steps=192):
        """Return direct-coupling estimates and the intersection of the error bounds.

        The signs and error bounds assume exact arithmetic. The implementation
        uses floating point without outward-rounded interval arithmetic.
        """
        r = float(distance_A) / nist.BOHR
        if r <= 0 or not math.isfinite(r) or not isinstance(steps, int) or steps < 1:
            raise ValueError("positive finite distance and positive steps required")
        c2, c4 = self.coefficients(axis)
        e4, e6 = self._bounds(r, steps)
        value = c2/r**3
        high = value + c4/r**5
        scale = self.mass * self.vmax if self.mass else 0.
        lo = max(-scale, value-e4, high-e6)
        hi = min(scale, value+e4, high+e6)
        if lo > hi or not np.isfinite([value, high, lo, hi, e4, e6]).all():
            raise ArithmeticError("inconsistent floating-point error estimates")
        plan = dict(
            distance_A=float(distance_A), axis=_unit(axis).tolist(), steps=steps,
            removed_charge=self.removed_charge, C2=c2, C4=c4, dipole_Eh=value,
            through_fourth_Eh=high, lo_Eh=lo, hi_Eh=hi,
            err_dipole_Eh=max(abs(value-lo), abs(value-hi)),
            err_fourth_Eh=max(abs(high-lo), abs(high-hi)),
            sign="positive" if lo > 0 else "negative" if hi < 0 else (
                "zero" if self.mass == 0 else "unresolved"
            ),
        )

        if self.high is not None:
            self._refine(plan, r, axis, steps)
        return plan

    def _refine(self, plan, r, axis, steps):
        coeff = self.high.coefficients(axis)
        degree = self.high.degree
        knots = np.arange(1, steps+1) * (0.995*r / steps)
        tails = _tail(self.radial, knots/2, degree)
        lo, hi = plan["lo_Eh"], plan["hi_Eh"]
        trials = []
        for m in range(6, degree+1, 2):
            # On |x-y|<=s, unroll the geometric remainder through degree.
            inner = sum(self.high.W[k] / r**(k+1) for k in range(m, degree, 2))
            inner += self.high.W[degree] / (r**(degree+1)*(1.-(knots/r)**2))
            outer = (2**(m+1) * self.vmax / r**m) * np.minimum(
                self.high.A[m], tails[m//2]
            )
            j = int(np.argmin(inner+outer))
            err = float(inner[j]+outer[j])
            val = math.fsum(coeff[k]/r**(k+1) for k in range(2, m, 2))
            if not np.isfinite([err, val]).all() or err < 0:
                raise ArithmeticError("invalid high-order estimate")
            lo, hi = max(lo, val-err), min(hi, val+err)
            trials.append(dict(first_omitted=m, value_Eh=val, error_Eh=err,
                               cut_bohr=float(knots[j])))
        if lo > hi:
            raise ArithmeticError("disjoint bounds, check numerical conditioning")
        plan["refined"] = dict(
            degree=degree, lo_Eh=lo, hi_Eh=hi, midpoint_Eh=0.5*(hi+lo),
            sign="positive" if lo > 0 else "negative" if hi < 0 else "unresolved",
            trials=trials,
        )


def _unit(axis):
    if not np.isrealobj(axis):
        raise ValueError("expected a real direction")
    e = np.asarray(axis, dtype=float)
    norm = np.linalg.norm(e)
    if e.shape != (3,) or not np.isfinite(norm) or norm == 0.:
        raise ValueError("need a nonzero finite three-vector")
    return e / norm


def _radial_blocks(mol, center, pos):
    """Precontract same-center shell pairs with the absolute transition."""
    starts = mol.ao_loc_nr()
    blocks = []
    for atom, coord in enumerate(mol.atom_coords()):
        shells = {}
        for i in range(mol.nbas):
            if mol.bas_atom(i) == atom:
                shells.setdefault(mol.bas_angular(i), []).append(i)
        data = []
        for ell, indices in shells.items():
            deg = 2*ell + 1
            alpha = np.concatenate([mol.bas_exp(i) for i in indices])
            pairs = np.add.outer(alpha, alpha)
            norm = 2*np.sqrt(np.outer(alpha, alpha))/pairs
            coef = np.empty_like(pairs)
            u = 0
            for i in indices:
                ci = mol.bas_ctr_coeff(i)
                ix = slice(starts[i], starts[i+1])
                v = 0
                for j in indices:
                    cj = mol.bas_ctr_coeff(j)
                    jx = slice(starts[j], starts[j+1])
                    sub = pos[ix, jx].reshape(ci.shape[1], deg, cj.shape[1], deg)
                    small = np.trace(sub, axis1=1, axis2=3)
                    coef[u:u+len(ci), v:v+len(cj)] = ci @ small @ cj.T
                    v += len(cj)
                u += len(ci)
            nu = ell + 1.5
            data.append((nu, pairs.ravel(), (coef*norm**nu).ravel()))
        blocks.append((float(np.linalg.norm(coord - center)), data))
    return blocks


def _tail(blocks, radius, degree=6):
    """Upper estimates of positive radial moments beyond an array of radii."""
    out = np.zeros((degree//2 + 1, len(radius)))
    for dist, data in blocks:
        local = np.zeros_like(out)
        length2 = np.maximum(0., radius-dist)**2
        for nu, beta, coeff in data:
            x = length2[:, None] * beta
            for k in range(degree+1):
                ratio = np.exp(gammaln(nu+k/2)-gammaln(nu))
                weights = coeff * beta**(-k/2) * ratio
                q = np.maximum(gammaincc(nu+k/2, x), 1.e-290)
                # Damp cancellation in small positive traces. The margin is
                # numerical hygiene, not a proof of an interval enclosure.
                term = q @ weights + 1.e-12 * (q @ abs(weights))
                if np.min(term) < -1.e-11 * max(1., np.max(abs(term))):
                    raise ArithmeticError("negative radial trace")
                for row, j in enumerate(range(0, degree+1, 2)):
                    if j >= k:
                        local[row] += math.comb(j, k)*dist**(j-k)*np.maximum(term, 0.)
        out += np.sqrt(local)
    return out**2
