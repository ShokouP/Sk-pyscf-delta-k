"""Small, real PySCF regression tests. No external inputs or downloads."""

import unittest
import numpy as np
from pyscf import dft, gto, lib
from threadpoolctl import threadpool_limits
from deltak import solve
from deltak.tda import roots


class PySCFTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.pool = threadpool_limits(limits=1)
        lib.num_threads(1)
        cls.m = gto.M(atom="O 0 0 0; H 0 -.757 .587; H 0 .757 .587", basis="def2-svp", verbose=0)

    @classmethod
    def tearDownClass(cls):
        cls.pool.restore_original_limits()

    def test_ground_states(self):
        for xc, target in (
            ("PBE0", "df"),
            ("CAM-B3LYP", "df"),
            ("M06-2X", "df"),
            ("WB97X", "df"),
            ("B3LYP", "eri"),
            ("CAM-B3LYP", "eri"),
        ):
            with self.subTest(xc=xc, target=target):
                ref = dft.RKS(self.m, xc=xc)
                if target == "df":
                    ref = ref.density_fit()
                ref.grids.level = 2
                ref.small_rho_cutoff = 0.0
                ref.chkfile = None
                ref.conv_tol = 1.0e-11
                e = ref.kernel()
                self.assertTrue(ref.converged)
                for method in ("delta", "witness"):
                    r, d = solve(self.m, xc, method=method, level=2, target=target)
                    self.assertLess(r["grad"], 1.0e-5)
                    self.assertLess(abs(r["energy"] - e), 1.0e-7)
                    self.assertLess(abs(ref.energy_tot(dm=d) - r["energy"]), 1.0e-8)
                    self.assertIsNone(r["disabled_reason"])

    def test_fallback(self):
        info, _ = solve(self.m, method="delta", steps=1, defect=1.0e-15)
        self.assertEqual(info["accepted"], "fallback")
        out, _ = solve(self.m, cap_mb=0)
        self.assertIsNotNone(out["disabled_reason"])
        self.assertLess(abs(info["energy"] - out["energy"]), 1.0e-7)

    def test_bad_input(self):
        m = gto.M(atom="H 0 0 0", basis="sto-3g", spin=1, verbose=0)
        with self.assertRaises(ValueError):
            solve(m)
        for opt in ({"xc": "PBE"}, {"level": 0}, {"method": "unknown"}, {"target": "other"}):
            with self.assertRaises(ValueError):
                solve(self.m, **opt)

    def test_inversion_and_plane(self):
        from photo import planar_characters

        h2 = gto.M(atom="H -.37 0 0; H .37 0 0", basis="sto-3g", verbose=0)
        mf = dft.RKS(h2, xc="PBE0")
        s = mf.get_ovlp()
        c = np.array([[1.0, 1.0], [1.0, -1.0]])
        mf.mo_coeff = c / np.sqrt(np.diag(c.T @ s @ c))
        mf.mo_occ = np.array([2.0, 0.0])
        out = planar_characters(mf, np.ones((1, 1, 1)))
        self.assertEqual(out["C2h"], ["Bu"])
        self.assertAlmostEqual(out["inversion"][0], -1.0)
        self.assertAlmostEqual(out["mirror_xy"][0], 1.0)

    def test_projected_tda(self):
        for xc in ("PBE0", "CAM-B3LYP"):
            mf = dft.RKS(self.m, xc=xc).density_fit()
            mf.grids.level, mf.small_rho_cutoff, mf.chkfile = 1, 0.0, None
            mf.conv_tol = 1.0e-11
            mf.kernel()
            ref, x = roots(mf, mode="native", nstates=2)
            for mode in ("fp64", "fp32", "scalar", "witness", "adaptive"):
                with self.subTest(xc=xc, mode=mode):
                    out, y = roots(mf, mode=mode, nstates=2)
                    np.testing.assert_allclose(out["eV"], ref["eV"], atol=1.0e-5, rtol=0.0)
                    np.testing.assert_allclose(
                        out["oscillator"], ref["oscillator"], atol=1.0e-5, rtol=0.0
                    )
                    self.assertGreater(np.min(abs(np.einsum("xia,xia->x", x, y))), 0.999)
                    self.assertLess(max(out["residual_Eh"]), 4.0e-6)


if __name__ == "__main__":
    unittest.main()
