"""Independent small dense checks of the neutral correction and svec maps."""
import unittest

import numpy as np

from deltak.local import compress, corrected_coupling, correction, lift, svec


class LocalTests(unittest.TestCase):
    def test_lift(self):
        rng = np.random.default_rng(100)
        o = rng.normal(size=(7,7))
        d = rng.normal(size=o.shape)
        d += d.T.copy()
        self.assertAlmostEqual(np.linalg.norm(svec(d)), np.linalg.norm(d))
        np.testing.assert_allclose(lift(o) @ svec(d), svec(o @ d @ o.T),
                                   rtol=1.e-13, atol=1.e-13)
        with self.assertRaises(ValueError):
            svec(o)

        v = o[:3]
        np.testing.assert_allclose(lift(v) @ svec(d), svec(v @ d @ v.T),
                                   rtol=1.e-13, atol=1.e-13)

    def test_pivots_and_failures(self):
        a = np.diag([1., -3., 8., 0.])
        d, history = compress(a, 1.e-12)
        self.assertEqual(len(history), 4)
        np.testing.assert_allclose(d[0].T @ d[1], a, atol=1.e-12, rtol=0.)
        with self.assertRaises(ArithmeticError):
            compress(a, 1.e-4, max_rank=2)
        z, _ = compress(np.zeros((3,3)), 1.e-9)
        self.assertEqual(z.shape, (2,0,3))

    def test_orthogonal_correction(self):
        rng = np.random.default_rng(371)
        n, m = 9, 4
        w = np.linalg.qr(rng.normal(size=(n,m)))[0]
        pair = rng.normal(size=(2,n,n))
        pair += pair.swapaxes(1,2).copy()
        h = rng.normal(size=(n,n,n,n))
        h += h.swapaxes(0,1).copy()
        h += h.swapaxes(2,3).copy()
        basis = []
        for i in range(m):
            for j in range(i+1):
                u = np.zeros((m,m))
                u[i,j] = u[j,i] = 1. if i == j else 1/np.sqrt(2.)
                basis.append(w @ u @ w.T)
        e = np.asarray(basis).reshape(len(basis), -1)
        full = h.reshape(n*n,n*n)
        core = e @ full @ e.T
        delta = correction(pair, w, core)
        error = full-np.outer(pair[0].ravel(), pair[1].ravel())
        updated = error-e.T @ delta @ e
        self.assertAlmostEqual(np.linalg.norm(error)**2,
                               np.linalg.norm(updated)**2+np.linalg.norm(delta)**2)
        for _ in range(4):
            a, b = rng.normal(size=(2,m,m))
            for x in (a,b):
                x += x.T.copy()
                x -= np.eye(m)*np.trace(x)/m
            d, f = w@a@w.T, w@b@w.T
            ans = corrected_coupling(pair,w,delta,d,f)
            self.assertAlmostEqual(ans, d.ravel() @ full @ f.ravel())
            packed, _ = compress(delta, 1.e-10)
            self.assertAlmostEqual(corrected_coupling(pair,w,packed,d,f), ans, places=8)
        # A local identity component must have no effect even after
        # independent rounding or compression of the local coefficients.
        identity = svec(np.eye(m))
        extra = np.outer(identity, rng.normal(size=len(identity)))
        a = np.eye(n)
        self.assertAlmostEqual(corrected_coupling(pair,w,delta+extra,a,f),
                               corrected_coupling(pair,w,delta,a,f))
        with self.assertRaises(ValueError):
            correction(pair, w*2, core)


if __name__ == "__main__":
    unittest.main()
