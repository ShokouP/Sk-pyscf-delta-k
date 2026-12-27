"""Axial bounds on a Coulomb block. See NETWORK.md for the proof."""
import math

import numpy as np
from scipy.special import logsumexp


class Directional:
    """Fourth moments and an exponentially weighted Coulomb square."""

    def __init__(self, mol, p, center):
        starts = mol.ao_loc_nr()
        xyz = mol.atom_coords() - center
        # p = S^{-1}/n. Preserve cancellation across contractions.
        rows = []
        fourth = np.zeros(81)
        start = 0
        for i in range(mol.nbas):
            ell = int(mol.bas_angular(i))
            deg = 2 * ell + 1
            atom = int(mol.bas_atom(i))
            size = int(mol.bas_nctr(i))
            one = slice(starts[i], starts[i + 1])
            sub = p[one, one].reshape(size, deg, size, deg)
            metric = np.trace(sub, axis1=1, axis2=3)
            for alpha, coeff in zip(mol.bas_exp(i), mol.bas_ctr_coeff(i)):
                trace = float(coeff @ metric @ coeff)
                if trace <= 0:
                    if not np.any(coeff):
                        continue
                    raise ArithmeticError("invalid primitive weight")
                log_w = (
                    math.log(trace * deg / (2 * math.pi))
                    + (ell + 1.5) * math.log(2 * alpha)
                    - math.lgamma(ell + 1.5)
                )
                rows.append((2 * alpha, ell, log_w, *xyz[atom]))

            if starts[i + 1] - starts[start] < 56 and i + 1 < mol.nbas:
                continue
            with mol.with_common_orig(center):
                block = mol.intor(
                    "int1e_rrrr", comp=81, shls_slice=(start, i + 1, 0, mol.nbas)
                )
            cols = slice(starts[start], starts[i + 1])
            fourth += np.einsum("aij,ji->a", block, p[:, cols])
            del block
            start = i + 1
        self.tensor = fourth.reshape(3, 3, 3, 3)
        self.primitives = np.asarray(rows)
        if not np.isfinite(self.tensor).all() or not np.isfinite(self.primitives).all():
            raise ArithmeticError("invalid fourth moments or exponents")
        self._cached_axis = None

    def _curve(self, axis):
        """Log bounds on E[exp(t u)/|R e - X + Y|^2], uniform in R."""
        if self._cached_axis is not None and np.array_equal(self._cached_axis, axis):
            return self._cache
        twice, ell, base = self.primitives[:, :3].T
        proj = self.primitives[:, 3:] @ axis
        t = np.r_[0.0, np.geomspace(0.005, 64.0, 240)][:, None]
        best = np.full((len(t), len(ell)), np.inf)
        for frac in (0.20, 0.35, 0.50, 0.62, 0.75, 0.85, 0.92, 0.96, 0.985, 0.997):
            a = np.where(ell > 0, twice * frac, twice)
            power = ell * (np.log(np.maximum(ell, 1) / (twice * (1 - frac))) - 1)
            log_weight = base + power + 1.5 * np.log(math.pi / a)
            b = 0.5 * log_weight + 0.25 * np.log(a) + t**2 / (8 * a)
            np.minimum(best, b, out=best)
        logs = 2 * (logsumexp(best + t * proj / 2, axis=1)
                    + logsumexp(best - t * proj / 2, axis=1))
        self._cached_axis = axis.copy()
        self._cache = t, logs
        return self._cache

    def estimate(self, r, e, var, m4):
        """Bound the L2 error of R/|R e - X + Y| - 1 - u/R."""
        mu4 = float(np.einsum("ijkl,i,j,k,l", self.tensor, e, e, e, e))
        if not (mu4 >= var**2 * (1 - 1e-7) and math.isfinite(mu4)):
            raise ArithmeticError("invalid axial moment")
        u4 = 2 * mu4 + 6 * var**2
        t, logs = self._curve(e)
        cuts = np.linspace(0.0, 0.999 * r, 600)
        z = logs[:, None] - t * cuts
        # Discard unusably large bounds instead of truncating them downward.
        upper = np.exp(np.maximum(z.min(axis=0), -660.0))
        square = m4 / (4 * r**4) + u4 / (2 * r**4) * (
            1.0 + (r / (r - cuts)) ** 2
        ) + r**2 * upper
        j = int(np.argmin(square))
        return dict(
            axial_fourth_bohr4=mu4,
            difference_axial_fourth_bohr4=u4,
            cut_bohr=float(cuts[j]),
            tilt_per_bohr=float(t[z[:, j].argmin(), 0]),
            tilted_tail_upper=float(upper[j]),
            quadratic_scaled_F=math.sqrt(square[j]),
        )
