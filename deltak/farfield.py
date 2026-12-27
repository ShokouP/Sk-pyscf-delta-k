"""A priori Coulomb bounds from one-fragment Gaussian moments.

For two copies of the same molecule, use the full, separately orthonormalized
spatial basis on each. Estimate the direct electron-electron block (ij|ab)
before computing a single two-electron integral. All internal lengths are in
bohr. No intermolecular orthogonalization, exchange or other energy terms.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pyscf
import scipy
import scipy.linalg as sla
from pyscf import gto, lib
from pyscf.data import nist
from scipy.special import gammaincc
from threadpoolctl import threadpool_limits

from .atg import crossed, dense_storage, gate, network_cost


class Moments:
    """One-fragment statistics in a real spherical Gaussian basis."""

    def __init__(self, mol, *, directional=False):
        if (
            mol.cart
            or mol.nao < 2
            or mol.has_ecp()
            or getattr(mol, "dimension", 0) != 0
        ):
            raise ValueError("need a finite all-electron molecule in a spherical basis")
        self.n = n = mol.nao
        s = mol.intor_symmetric("int1e_ovlp")
        ev, u = sla.eigh(s)
        if not np.isfinite(ev).all() or ev[0] <= 1e-10:
            raise ValueError("ill-conditioned AO overlap")
        self.lam = float(ev[0])
        self.c = (u / np.sqrt(ev)) @ u.T
        p = self.c @ self.c.T / n
        self.ortho_max = float(np.max(abs(self.c.T @ s @ self.c - np.eye(n))))
        if self.ortho_max > 5e-6:
            raise ArithmeticError("orthogonality check failed")

        def av(a):
            return np.einsum("ij,...ji->...", p, a)

        self.kinetic = float(av(mol.intor_symmetric("int1e_kin")))
        with mol.with_common_orig((0.0, 0.0, 0.0)):
            self.center = av(mol.intor("int1e_r", comp=3))
        with mol.with_common_orig(self.center):
            self.r = mol.intor("int1e_r", comp=3)
            self.cov = av(mol.intor("int1e_rr", comp=9)).reshape(3, 3)
            self.fourth = float(av(mol.intor_symmetric("int1e_r4")))
        self.cov = (self.cov + self.cov.T) / 2
        self.second = float(np.trace(self.cov))
        if (
            not np.isfinite([self.kinetic, self.second, self.fourth]).all()
            or self.kinetic <= 0
            or np.linalg.eigvalsh(self.cov)[0] <= 0
            or self.fourth < self.second**2 * (1.0 - 1e-7)
        ):
            raise ArithmeticError("invalid coordinate moments")
        self.axial = None
        if directional:
            from .directional import Directional
            self.axial = Directional(mol, p, self.center)
            if not np.isclose(np.einsum("iijj", self.axial.tensor), self.fourth,
                              atol=1e-7, rtol=2e-7):
                raise ArithmeticError("inconsistent traces of fourth moments")
        coords = mol.atom_coords()
        self.shells = []
        for i in range(mol.nbas):
            dist = float(np.linalg.norm(coords[mol.bas_atom(i)] - self.center))
            ell = int(mol.bas_angular(i))
            exp = mol.bas_exp(i)
            coeff = mol.bas_ctr_coeff(i)
            # Normalized primitives, one radial coefficient per contraction.
            g = 2 * np.sqrt(np.outer(exp, exp)) / (exp[:, None] + exp[None, :])
            norms = np.einsum("ic,ij,jc->c", coeff, g ** (ell + 1.5), coeff)
            if not np.allclose(norms, 1.0, atol=1e-9, rtol=1e-8):
                raise ValueError("unsupported primitive normalization")
            self.shells.append((dist, ell, exp, np.abs(coeff)))
        self.basis_radius = max(z[0] for z in self.shells)

    def direction(self, axis=None):
        if axis is None:
            e = np.linalg.eigh(self.cov)[1][:, 0]
            if e[np.argmax(abs(e))] < 0:
                e = -e
        else:
            e = np.asarray(axis, dtype=float)
            if e.shape != (3,) or not np.isfinite(e).all() or np.linalg.norm(e) == 0.0:
                raise ValueError("invalid translation direction")
        return e / np.linalg.norm(e)

    def tail(self, radii):
        """Upper estimates of mean orbital mass outside each sphere."""
        out = np.zeros_like(radii, dtype=float)
        for dist, ell, exp, coef in self.shells:
            r2 = np.maximum(radii - dist, 0.0) ** 2
            p = gammaincc(ell + 1.5, 2 * r2[:, None] * exp)
            # The floor avoids taking a vanishing numerical tail as proof of zero.
            tails = np.sqrt(np.maximum(p, 1e-290)) @ coef
            out += (2 * ell + 1) * np.minimum(1.0, tails**2).sum(axis=1)
        return np.minimum(1.0, out / (self.n * self.lam))

    def factors(self, distance_A, axis=None):
        """One product. Its action on a real pair amplitude X is left @ X @ right.T."""
        r = float(distance_A) / nist.BOHR
        if not math.isfinite(r) or r <= 0:
            raise ValueError("distance must be positive and finite")
        e = self.direction(axis)
        a = self.c.T @ np.einsum("x,xij->ij", e, self.r) @ self.c
        a = (a + a.T) / (2.0 * r)
        i = np.eye(self.n)
        return (i + a) / math.sqrt(r), (i - a) / math.sqrt(r)

    def approximate(self, distance_A, *, rtol=0.10, axis=None, model=None):
        """Return factors satisfying the a priori estimate or raise.

        Inspect plan() first to learn whether this sufficient test succeeded.
        Floating-point diagnostics are not directed-rounding certificates.
        """
        info = self.plan(distance_A, rtol=rtol, axis=axis, model=model)
        if info["preferred"] == "unresolved":
            raise ArithmeticError("neither product meets the sufficient error bound")
        if info["preferred"] == "monopole":
            a = np.eye(self.n) / math.sqrt(distance_A / nist.BOHR)
            return info, a, a.copy()
        return info, *self.factors(distance_A, axis)

    def plan(self, distance_A, *, rtol=0.10, axis=None, model=None, max_ratio=1.05):
        """Compute physical and conditional network bounds, without fitting."""
        r = float(distance_A) / nist.BOHR
        if not math.isfinite(r) or r <= 0 or not 0 < rtol < 1:
            raise ValueError("positive finite distance and tolerance in (0,1) required")
        if not math.isfinite(max_ratio) or max_ratio < 1.0:
            raise ValueError("maximum network cost ratio must be finite and >= 1")
        n = self.n
        k = math.isqrt(n - 1) + 1
        triple = tuple(model) if model is not None else (2 * k, k, k)
        e = self.direction(axis)
        var = float(e @ self.cov @ e)
        # Delta is the difference of two independent centered positions.
        m2 = 2 * self.second
        m4 = 2 * self.fourth + 2 * self.second**2 + 4 * float(np.sum(self.cov**2))
        radii = np.linspace(0.0, 0.499 * r, 300)
        mass = self.tail(radii)
        p = np.minimum(1.0, 2 * mass)
        # On the bad set, use the three-dimensional Hardy inequality.
        weighted = r * np.sqrt(16 * self.kinetic * mass)
        bad0 = np.hypot(weighted, np.sqrt(p))
        bad1 = weighted + np.sqrt(p) + (m4 * p) ** 0.25 / r
        # Legendre expansion on |Delta|<R. The first omitted term is quadratic.
        quad = np.hypot(math.sqrt(m4) / (r * (r - 2 * radii)), bad1)
        simple = np.hypot(math.sqrt(m2) / (r - 2 * radii), bad0)
        z = int(np.argmin(quad))
        y = int(np.argmin(simple))
        dip_bound = float(quad[z])
        axial = None
        if self.axial is not None:
            axial = self.axial.estimate(r, e, var, m4)
            dip_bound = min(dip_bound, axial["quadratic_scaled_F"])
        mono = min(float(simple[y]), math.sqrt(2 * var) / r + dip_bound)
        product = dip_bound + var / r**2
        # Jensen for E[1/|R e - Delta|], then Cauchy on the identity.
        lower = 1 / math.sqrt(1.0 + m2 / r**2)
        norm = n / r * lower
        # Orthogonal projection away from the identity cannot increase error.
        cos = lower / math.hypot(lower, mono)
        if mono < 1:
            cos = max(cos, math.sqrt(max(0.0, 1.0 - mono**2)))
        proof = gate(n, n, cos, rtol, crossed(*triple), norm_lower=norm)
        proof["product_lower_eV"] = proof["product_lower"] * nist.HARTREE2EV
        unit = network_cost([(1, 1, 1, 1, n, n)])
        feasible = min(mono, product) / lower <= rtol
        return dict(
            distance_A=distance_A,
            axis=e.tolist(),
            radius_bohr=float(radii[z]),
            radial_quadratic_scaled_F=float(quad[z]),
            directional=axial,
            max_cost_ratio=max_ratio,
            stop_network_search=bool(
                feasible and unit * (1.0 + 1e-10) <= max_ratio * proof["necessary"]
            ),
            one_fragment_tail=float(mass[z]),
            min_F_Eh=norm,
            cosine_lower=cos,
            quadratic_scaled_F=dip_bound,
            monopole_rel_upper=mono / lower,
            product_rel_upper=product / lower,
            preferred=("monopole" if mono <= product else "dipole_product")
            if feasible
            else "unresolved",
            model=triple,
            crossed=proof,
            feasible_cost=unit if feasible else None,
            cost_ratio_upper=(
                unit / proof["necessary"]
                if feasible and proof["necessary"] > 0
                else None
            ),
        )

    def metadata(self):
        return dict(
            n=self.n,
            lambda_min=self.lam,
            ortho_max=self.ortho_max,
            center_bohr=self.center.tolist(),
            max_atom_radius=self.basis_radius,
            cov_bohr2=self.cov.tolist(),
            mean_r4_bohr4=self.fourth,
            mean_kinetic_Eh=self.kinetic,
            full_f64_TB=8 * self.n**4 / 1e12,
            symmetric_f64_TB=8 * (self.n * (self.n + 1) // 2) ** 2 / 1e12,
            dipole_pair_MB=16 * self.n * self.n / 1e6,
        )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("xyz", type=Path)
    p.add_argument("--basis", default="cc-pv5z")
    p.add_argument(
        "--distances", type=float, nargs="+", default=[18.0, 24.0, 30.0, 40.0, 60.0]
    )
    p.add_argument("--tol", type=float, default=0.1)
    p.add_argument("--axis", type=float, nargs=3)
    p.add_argument("--directional", action="store_true", help="Use additional axial fourth moments and Gaussian tails")
    p.add_argument("--max-ratio", type=float, default=1.05, help="Target ratio to the infimum of the model network cost")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--storage-mb", type=float, default=384., help="Dense four-core coefficient cap in decimal MB")
    p.add_argument("--word-bytes", type=int, default=4, help="Bytes per entry for the four-core test")
    p.add_argument("--diagonal-cap", type=int, help="Limit on x*y in each four-core term, default ceil(sqrt(n))^2")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument(
        "--export", type=Path, help="Save the chosen product at the last distance"
    )
    a = p.parse_args()
    if (
        a.out.exists()
        or a.export
        and (a.export.exists() or a.export.resolve() == a.out.resolve())
        or a.threads < 1
        or any(c in a.basis for c in "/\\:")
    ):
        p.error("use fresh output files, positive threads, and a built-in basis")
    a.out.parent.mkdir(parents=True, exist_ok=True)
    if a.export:
        a.export.parent.mkdir(parents=True, exist_ok=True)
    lib.num_threads(a.threads)
    raw = a.xyz.read_bytes().replace(b"\r\n", b"\n")
    lines = raw.decode("utf-8-sig").splitlines()
    if len([t for t in lines[2:] if t.strip()]) != int(lines[0]):
        p.error("bad XYZ atom count")
    with threadpool_limits(limits=a.threads):
        mol = gto.M(atom="\n".join(lines[2:]), basis=a.basis, verbose=0)
        m = Moments(mol, directional=a.directional)
        output = dict(
            xyz_sha256=hashlib.sha256(raw).hexdigest(),
            basis=a.basis,
            numpy=np.__version__,
            scipy=scipy.__version__,
            pyscf=pyscf.__version__,
            threads=lib.num_threads(),
            geometry=a.xyz.stem,
            moment_data=m.metadata(),
            rows=[],
            scope="Exact-arithmetic bounds evaluated numerically. ATG cost is conditional.",
        )
        print(a.xyz.stem, a.basis, m.n, m.lam, flush=True)
        for d in a.distances:
            row = m.plan(d, rtol=a.tol, axis=a.axis, max_ratio=a.max_ratio)
            limit = (math.isqrt(m.n-1)+1)**2 if a.diagonal_cap is None else a.diagonal_cap
            row["dense_storage"] = dense_storage(
                m.n, m.n, row["cosine_lower"], a.tol, limit,
                word_bytes=a.word_bytes, cap_mb=a.storage_mb,
            )
            output["rows"].append(row)
            print(
                d,
                row["preferred"],
                row["product_rel_upper"],
                row["crossed"]["min_relative_F"],
                row["cost_ratio_upper"],
                "stop" if row["stop_network_search"] else "open",
                row["dense_storage"]["required_MB_lower"], "MB lower",
                flush=True,
            )
        if a.export:
            info, left, right = m.approximate(a.distances[-1], rtol=a.tol, axis=a.axis)
            with a.export.open("xb") as fp:
                np.savez(
                    fp,
                    left=left,
                    right=right,
                    R_A=a.distances[-1],
                    axis=m.direction(a.axis),
                    method=info["preferred"],
                )
        with a.out.open("x", encoding="utf8") as fp:
            fp.write(json.dumps(output, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
