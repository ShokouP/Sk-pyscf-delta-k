"""Numerical and algebraic checks of the 0.2 layouts and conditional gate."""

import unittest
from unittest.mock import patch

import numpy as np
from pyscf import dft, gto, lib
from pyscf.data import nist
from threadpoolctl import threadpool_limits

from deltak.atg import choose, crossed, dense_storage, gate, network_cost
from deltak.farfield import Moments
from deltak.grouped import GroupedK, PackedResponse, plan
from deltak.packed import PackedK
from deltak.tda import PairResponse, _pair_index, roots


class FormulaTests(unittest.TestCase):
    def test_gate_separates_crossing_from_direct(self):
        k = 40
        n = k * k
        spec = crossed(2 * k, k, k)
        tests = gate(n, n, 0.97, 0.10, spec, norm_lower=5.0)
        self.assertTrue(tests["reject"])
        self.assertAlmostEqual(
            tests["cost"] / (n * n) ** np.sqrt(0.5), 4 / k ** (np.sqrt(2) - 1)
        )
        self.assertGreater(tests["min_relative_F"], 0.12)
        self.assertGreater(tests["product_lower"], 0)
        self.assertTrue(
            gate(n, n, 0.97, tests["min_relative_F"] - 1e-5, spec)["reject"]
        )
        self.assertFalse(
            gate(n, n, 0.97, tests["min_relative_F"] + 1e-5, spec)["reject"]
        )
        direct = [(1, 1, 1, 1, n, n)]
        self.assertFalse(gate(n, n, 1.0, 0.0, direct)["reject"])
        self.assertFalse(gate(n, n, 0.97, 0.1, sorted(spec) + direct)["reject"])
        pool = [("cross", spec, None), ("product", direct, None)]
        self.assertEqual(
            [item[0] for item in choose(n, n, 0.97, 0.1, pool)], ["product"]
        )
        self.assertEqual(len(list(choose(n, n, 0.97, 0.1, pool, use_atg=False))), 2)
        with self.assertRaises(ValueError):
            network_cost([(0, 1, 1, 1, n, n)])
        with self.assertRaises(ValueError):
            gate(n, n, float("nan"), 0.01, spec)

    def test_dense_storage_and_cost(self):
        for m, n, t in ((7, 11, (6, 2, 4, 5, 3, 4)), (40, 40, (8, 8, 1, 1, 7, 7))):
            p, q, r, s, x, y = t
            count = m*x*(p*r+q*s) + n*y*(p*s+q*r)
            cost = network_cost([t])
            floor = 4*np.sqrt(m*n)*cost*(x*y)**(0.5-np.sqrt(0.5))
            self.assertLessEqual(floor, count + 1e-8)
            if m == n:
                self.assertAlmostEqual(floor, count)
        kw = dict(m=1824, n=1824, cosine_lower=0.994, rtol=0.1,
                  diagonal_cap=43**2, word_bytes=2)
        row = dense_storage(**kw, cap_mb=112)
        self.assertTrue(row["reject"])
        self.assertGreater(row["min_relative_F"], 0.1)
        self.assertFalse(dense_storage(**kw, cap_mb=121)["reject"])
        with self.assertRaises(ValueError):
            dense_storage(**kw, cap_mb=float("nan"))

    def test_cap_boundaries(self):
        grp = plan(48, 224)
        self.assertEqual(grp["widths"], [24, 24])
        self.assertEqual(grp["retained_K_bytes"], 347236352)
        self.assertEqual(plan(74, 254)["layout"], "double_triangle")
        self.assertEqual(plan(48, 224, cap_mb=300)["groups"], 4)
        self.assertEqual(plan(48, 224, cap_mb=140)["layout"], "double_triangle")
        with self.assertRaises(MemoryError):
            plan(48, 224, cap_mb=100)
        with self.assertRaises(MemoryError):
            plan(48, 224, cap_mb=300, groups=2)

    def test_nonsymmetric_group_sizes(self):
        rng = np.random.default_rng(27)
        for m, n in [(3, 7), (7, 4), (1, 7), (6, 1)]:
            h = rng.normal(size=(m * (m + 1) // 2, n * (n + 1) // 2))
            i, a = np.divmod(np.arange(m * n), n)
            full = h[_pair_index(m)[i[:, None], i], _pair_index(n)[a[:, None], a]]
            z = rng.normal(size=(4, m * n))
            kernels = [PackedK(h, m, n)]
            for g in range(2, m + 1):
                kernels.append(GroupedK(h, plan(m, n, groups=g)))
            for op in kernels:
                np.testing.assert_allclose(op(z), z @ full, rtol=1e-5, atol=6e-6)
                with self.assertRaises(ValueError):
                    op(z.astype(complex))


class MoleculeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.pool = threadpool_limits(limits=1)
        lib.num_threads(1)
        cls.mol = gto.M(
            atom="O 0 0 0; H 0 -.757 .587; H 0 .757 .587", basis="6-31g", verbose=0
        )

    @classmethod
    def tearDownClass(cls):
        cls.pool.restore_original_limits()

    def test_four_center_inequalities(self):
        m = self.mol
        stats = Moments(m, directional=True)
        original = Moments(m)
        n = stats.n
        c = stats.c
        np.testing.assert_allclose(
            c.T @ m.intor("int1e_ovlp") @ c, np.eye(n), atol=1e-10
        )
        for dist, axis in [(14.0, None), (40.0, [1.0, 2.0, -1.0])]:
            ans = stats.plan(dist, axis=axis)
            base = original.plan(dist, axis=axis)
            self.assertLessEqual(ans["product_rel_upper"], base["product_rel_upper"])
            self.assertIsNotNone(ans["directional"])
            u = stats.direction(axis)
            a, b = stats.factors(dist, axis)
            back = m.set_geom_(
                m.atom_coords() + u * dist / nist.BOHR, unit="Bohr", inplace=False
            )
            pair = m + back
            nb = m.nbas
            raw = pair.intor(
                "int2e", aosym="s1", shls_slice=(0, nb, 0, nb, nb, 2 * nb, nb, 2 * nb)
            )
            h = np.einsum(
                "ijab,ip,jq,ar,bs->prqs", raw, c, c, c, c, optimize=True
            ).reshape(n * n, n * n)
            norm = np.linalg.norm(h)
            self.assertLessEqual(ans["min_F_Eh"], norm + 1e-10)
            self.assertGreaterEqual(
                np.trace(h) / (n * norm) + 1e-10, ans["cosine_lower"]
            )
            self.assertLessEqual(
                np.linalg.norm(h - np.kron(a, b)) / norm,
                ans["product_rel_upper"] + 1e-10,
            )
            self.assertLessEqual(
                np.linalg.norm(h - np.eye(n * n) * nist.BOHR / dist) / norm,
                ans["monopole_rel_upper"] + 1e-10,
            )
        self.assertTrue(stats.plan(60.0)["stop_network_search"])
        self.assertFalse(stats.plan(60.0, max_ratio=1.0)["stop_network_search"])
        self.assertFalse(stats.plan(2.0, rtol=1e-5)["stop_network_search"])
        with self.assertRaises(ValueError):
            stats.plan(60.0, max_ratio=0.99)
        with self.assertRaises(ArithmeticError):
            stats.approximate(2.0, rtol=1e-5)
        ans, a, b = stats.approximate(60.0)
        self.assertLessEqual(
            min(ans["monopole_rel_upper"], ans["product_rel_upper"]), 0.1
        )

    def test_high_gaussian_moments(self):
        from deltak.high_moments import HighMoments
        from scipy.special import eval_legendre
        alpha = 0.85
        mol = gto.M(atom="H 0 0 0; H 0 0 2", basis={"H": [[0, (alpha, 1.)]]},
                    unit="Bohr", verbose=0)
        z = np.zeros(3)
        d = np.diag([1., 0.])
        m = HighMoments(mol, d, d, z, degree=16)
        pair = HighMoments(mol, np.eye(2), np.diag([1., -1.]), z, degree=16)
        e = np.array([1., 2., -3.])/np.sqrt(14.)
        coeff = pair.coefficients(e)
        for j in range(1, 9):
            odd = np.prod(np.arange(1, 2*j+2, 2))
            self.assertAlmostEqual(m.A[2*j]*(4*alpha)**j/odd, 1., places=9)
            self.assertAlmostEqual(m.W[2*j]*(2*alpha)**j/odd, 1., places=9)
            self.assertAlmostEqual(coeff[2*j]/(-2.*2**(2*j)),
                                   eval_legendre(2*j, e[2]), places=7)

    def test_neutral_transition(self):
        from deltak.neutral import NeutralCoupling
        m = self.mol
        c = Moments(m).c
        d = np.zeros_like(c)
        d[0, 1] = d[1, 0] = 0.5
        neutral = NeutralCoupling(m, c, d)
        axis = np.array([1., 1., 1.])/np.sqrt(3.)
        ans = neutral.plan(24.0, axis)
        other = m.set_geom_(m.atom_coords() + axis*24/nist.BOHR, unit="Bohr", inplace=False)
        b = m.nbas
        eri = (m+other).intor("int2e", aosym="s1",
                              shls_slice=(0, b, 0, b, b, 2*b, b, 2*b))
        ao = c @ d @ c.T
        val = np.einsum("ij,ijab,ab->", ao, eri, ao)
        self.assertLessEqual(ans["lo_Eh"]-1e-14, val)
        self.assertGreaterEqual(ans["hi_Eh"]+1e-14, val)
        self.assertEqual(NeutralCoupling(m, c, d*0).plan(10, axis)["sign"], "zero")
        with self.assertRaises(ValueError):
            NeutralCoupling(m, c, np.eye(len(d)))
        with self.assertRaises(ValueError):
            neutral.plan(10, np.zeros(3))

    def test_mixed_precision_and_molecular_layouts(self):
        mf = dft.RKS(self.mol, xc="CAM-B3LYP").density_fit()
        mf.grids.level, mf.small_rho_cutoff, mf.chkfile = 1, 0.0, None
        mf.conv_tol = 1e-11
        mf.kernel()
        ref, x = roots(mf, mode="native", nstates=2)
        for mode in ("fp32", "always", "witness"):
            out, y = roots(mf, mode=mode, layout="packed", nstates=2)
            self.assertEqual(out["layout"], "grouped")
            np.testing.assert_allclose(out["eV"], ref["eV"], atol=1e-5, rtol=0)
            self.assertLess(max(out["residual_Eh"]), 4e-6)
        o, v = out["occ"], out["virtual"]
        z = np.random.default_rng(3).normal(size=(4, o * v))
        dense = PairResponse(mf, mode="fp32")
        budget = plan(o, v, cap_mb=384, protected=False)["retained_K_MB"] * 0.63
        op = PackedResponse(mf, mode="fp32", cap_mb=budget)
        np.testing.assert_allclose(op(z), dense(z), atol=2e-6, rtol=2e-6)
        with patch("deltak.witness.network_floor", side_effect=AssertionError):
            always = PackedResponse(mf, mode="always")
        self.assertTrue(always.protect)
        with patch("deltak.tda.network_floor", side_effect=AssertionError):
            dense_always = PairResponse(mf, mode="always")
            plain = PairResponse(mf, mode="fp32")
        self.assertIsNone(dense_always.stats["budget_floor"])
        self.assertFalse(plain.protect)
        np.testing.assert_allclose(dense_always(z), always(z), atol=2e-6, rtol=2e-6)
        with self.assertRaises(ValueError):
            roots(mf, mode="always", layout="sector", nstates=2)
        with self.assertRaises(ValueError):
            roots(mf, layout="packed", validate=False, nstates=2)

    def test_planar_sector(self):
        m = gto.M(atom="H -.37 0 0; H .37 0 0", basis="6-31g", verbose=0)
        mf = dft.RKS(m, xc="PBE0").density_fit()
        mf.grids.level, mf.small_rho_cutoff, mf.chkfile = 1, 0.0, None
        mf.conv_tol = 1e-11
        mf.kernel()
        ref, _ = roots(mf, mode="native", nstates=1)
        out, _ = roots(mf, mode="always", nstates=1, layout="sector", table_rtol=1e-6)
        self.assertLess(out["retained_K_MB"], 1.0)
        self.assertLess(out["relative_representation_F"], 1e-6)
        np.testing.assert_allclose(out["eV"], ref["eV"], atol=1e-5, rtol=0)


if __name__ == "__main__":
    unittest.main()
