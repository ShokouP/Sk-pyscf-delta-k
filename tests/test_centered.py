"""Small independent exact-array controls for centered.py."""

import math
import unittest

import numpy as np

from deltak.centered import coupling, projected_storage, rank_one


class BallTests(unittest.TestCase):
    def test_tangent_and_perturbations(self):
        rng = np.random.default_rng(48)
        f = rng.normal(size=(4, 9))
        c = rng.normal(size=(4, 4))
        k = f.T @ c @ f
        norm = np.linalg.norm(k)
        eps = 0.18*norm
        result = rank_one(f @ f.T, c, eps)
        self.assertAlmostEqual(result["norm"], norm)
        p = np.outer(np.array(result["left"]) @ f, np.array(result["right"]) @ f)
        self.assertAlmostEqual(np.linalg.norm(p), 1.)
        self.assertAlmostEqual(np.sum(k*p), np.linalg.svd(k, compute_uv=False)[0])
        fit = result["amplitude"]*p
        upper = result["robust_relative_upper"]
        self.assertLess(upper, 1.)
        away = np.sum(p*k)*k/norm**2-p
        away /= np.linalg.norm(away)
        beta = math.asin(eps/norm)
        h = math.cos(beta)*(math.cos(beta)*k+math.sin(beta)*norm*away)
        self.assertAlmostEqual(np.linalg.norm(k-h), eps)
        self.assertAlmostEqual(np.linalg.norm(h-fit)/np.linalg.norm(h), upper)
        for _ in range(40):
            d = rng.normal(size=k.shape)
            x = k+d*eps*rng.random()/np.linalg.norm(d)
            self.assertLessEqual(np.linalg.norm(x-fit)/np.linalg.norm(x), upper+1.e-12)

    def test_limits(self):
        g = np.eye(2)
        fit = rank_one(g, np.diag((1., 0.)), 0.)
        self.assertAlmostEqual(fit["robust_relative_upper"], 0.)
        fit = rank_one(g, g, 1.1)
        self.assertEqual(fit["robust_relative_upper"], 1.)
        self.assertEqual(fit["amplitude"], 0.)
        with self.assertRaises(ValueError):
            rank_one(g, g, 2.)
        with self.assertRaises(ValueError):
            projected_storage(3, 2, 1., 0., .5, .4, diagonal_cap=1)

    def test_inverting_the_budget(self):
        def decision(cap):
            return projected_storage(4000, 1600, 1., .05, .45, .44,
                                     diagonal_cap=1600, cap_mb=cap)
        critical = decision(0.)["required_MB_lower"]
        self.assertGreater(critical, 0.)
        self.assertAlmostEqual(decision(critical)["cap_relative_lower"], .1)
        self.assertTrue(decision(.99*critical)["reject"])
        self.assertFalse(decision(1.01*critical)["reject"])
        plain = projected_storage(8, 4, 1., 0., .5, .5, diagonal_cap=1,
                                  word_bytes=2, cap_mb=0.)
        self.assertAlmostEqual(plain["cap_relative_lower"], 1.)
        self.assertAlmostEqual(plain["required_MB_lower"],
                               8*8*16**math.sqrt(.5)*.99/1.e6)

    def test_mixed_inputs(self):
        rng = np.random.default_rng(27)
        pair = rng.normal(size=(2, 7, 7)).astype(np.float32)
        a, b = rng.normal(size=pair.shape)
        exact = np.einsum("ij,ab,ij,ab", pair[0].astype(float), pair[1], a, b)
        self.assertAlmostEqual(coupling(pair, a, b, rows=2), exact)
        with self.assertRaises(ValueError):
            coupling(pair.astype(complex), a, b)
        with self.assertRaises(ValueError):
            coupling(pair, a, b[:-1])


if __name__ == "__main__":
    unittest.main()
