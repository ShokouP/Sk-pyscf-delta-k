"""Fast algebra tests, including a non-accumulation and a tag-mismatch test."""

import unittest
import numpy as np
from pyscf import lib
from deltak import DeltaK, frozen_bounds
from deltak.witness import ProtectedResponse, network_floor


class MathTests(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(7281)
        g = rng.normal(size=(9, 8, 8))
        self.b = 0.5 * (g + g.transpose(0, 2, 1))
        self.packed = lib.pack_tril(self.b)
        self.eye = np.eye(8)

    def exact(self, d):
        return (self.b @ d @ self.b).sum(axis=0)

    def density(self, angle):
        c = self.eye.copy()
        c[3, 3], c[4, 3] = np.cos(angle), np.sin(angle)
        c[3, 4], c[4, 4] = -np.sin(angle), np.cos(angle)
        occ = np.array([2.0] * 4 + [0.0] * 4)
        return lib.tag_array((c * occ) @ c.T, mo_coeff=c, mo_occ=occ)

    def test_signed_density_update_and_cache_alias(self):
        drv = DeltaK(self.packed, self.eye)
        a, b = self.density(0), self.density(0.001)
        drv.anchor(a, self.exact(a))
        ans = drv.update(b, 1.0e-9)
        self.assertEqual(drv.log[-1]["kind"], "low_rank")
        self.assertEqual(drv.log[-1]["rank"], 2)
        self.assertLess(np.linalg.norm(ans - self.exact(b)), 2.0e-7)
        ans *= 0.25
        self.assertLess(np.linalg.norm(drv.update(b, 1.0e-9) - self.exact(b)), 2.0e-7)

    def test_tail_carried_forward_not_summed(self):
        a = self.density(0)
        drv = DeltaK(self.packed, self.eye)
        drv.anchor(a, self.exact(a))
        for t in (0.0001, 0.0002, 0.0003):
            drv.update(self.density(t), 0.001)
            np.testing.assert_array_equal(drv.ref, a)
        drv.update(self.density(0.0006), 0.001)
        self.assertEqual(drv.log[-1]["kind"], "low_rank")
        self.assertLess(np.linalg.norm(drv.ref - self.density(0.0006)), 1.0e-10)

    def test_raw_and_invalid(self):
        drv = DeltaK(self.packed, self.eye)
        a = self.density(0)
        np.testing.assert_allclose(drv.update(np.asarray(a)), self.exact(a), atol=2.0e-5)
        b = self.density(0)
        b[0, 0] += 1
        with self.assertRaises(ValueError):
            drv.update(b)
        with self.assertRaises(ValueError):
            drv.update(np.ones((8, 8), dtype=complex))
        with self.assertRaises(MemoryError):
            DeltaK(self.packed, self.eye, cap_mb=0.0)

    def test_identity_witness(self):
        m = len(self.eye)
        packed = lib.pack_tril(self.eye[None, :, :])
        route = ProtectedResponse(packed, self.eye, [(0, m)], budget=3.0, error=0.0)
        self.assertAlmostEqual(route.report["lower_bounds"][0][0], m ** np.sqrt(2.0))
        self.assertAlmostEqual(network_floor(m, m, 1.0, 0.0), m ** np.sqrt(2.0))
        a = self.density(0.2)
        np.testing.assert_allclose(route(a), a, atol=1e-12)

    def test_channels_preserve_self_and_cross_traces(self):
        groups = [(0, 4), (4, 8)]
        route = ProtectedResponse(self.packed, self.eye, groups, all_groups=True)
        z = route.z
        for a, b in groups:
            for c, d in groups:

                def trace_pair(x, a=a, b=b, c=c, d=d):
                    return np.trace(x[:, a:b, a:b], axis1=1, axis2=2) @ np.trace(
                        x[:, c:d, c:d], axis1=1, axis2=2
                    )

                self.assertAlmostEqual(trace_pair(z), trace_pair(self.b), places=10)

    def test_collective_trace_and_remainder(self):
        # Use a non-unit diagonal and a non-diagonal overlap. The full partial
        # trace vanishes on the remainder, for every opposite index pair.
        rng = np.random.default_rng(36)
        t = rng.normal(size=(8, 8))
        s = self.eye + 0.04 * t @ t.T
        b = self.b * 0.1 + s[None, :, :]
        w = 1.0 / np.diag(s)
        expected = np.einsum("pii,i,pjk->jk", b, w, b)
        for mode in ("collective", "one_trace"):
            drv = DeltaK(lib.pack_tril(b), s, policy=mode)
            route = drv.protected
            self.assertEqual(route.report["rank"], 1)
            check = np.einsum("ii,i->", route.z, w) * route.z
            if route.g_res is not None:
                h = (drv.s**2).T @ w
                check += drv.s @ np.diag(route.g_res @ h) @ drv.s
                np.testing.assert_allclose(route.g_res @ h, 0.0, atol=1.0e-11)
            np.testing.assert_allclose(check, expected, atol=1.0e-11)
            d = self.density(0.0)
            drv.anchor(d, (b @ d @ b).sum(axis=0))
            u = self.density(1.0e-6)
            np.testing.assert_allclose(drv.update(u, tol=0.001), drv.k + route(u - d), atol=1e-11)
        drv = DeltaK(lib.pack_tril(b), s, policy="collective", budget=1e5)
        self.assertEqual(drv.protected.report["rank"], 0)
        self.assertIsNone(drv.protected.z)

    def test_frozen_bounds(self):
        rng = np.random.default_rng(5291)
        for o, v in ((1, 1), (2, 4), (5, 3)):
            for noise in (0.0, 1.0e-6, 0.03, 2.0):
                a = -np.diag(np.arange(o, dtype=float))
                c = np.diag(0.2 + np.arange(v, dtype=float))
                b = rng.normal(size=(v, o)) * noise
                f = np.block([[a, b.T], [b, c]])
                w, u = np.linalg.eigh(f)
                p = np.diag(np.r_[np.ones(o), np.zeros(v)])
                q = u[:, :o] @ u[:, :o].T
                bound = frozen_bounds(2 * np.linalg.norm(b), 0.2)
                self.assertGreaterEqual(w[o] - w[o - 1] + 1e-13, 0.2)
                self.assertLessEqual(np.linalg.norm(p - q), bound["projector_F"] + 1e-12)
                self.assertLessEqual(
                    np.linalg.norm(u[o:, :o], ord=2), bound["sin_theta_max"] + 1e-12
                )
                self.assertLessEqual(2 * np.trace(f @ (p - q)), bound["linear_drop_Eh"] + 1e-12)
        with self.assertRaises(ValueError):
            frozen_bounds(0.1, 0.0)

    def test_nonorthogonal_update(self):
        rng = np.random.default_rng(431)
        a = rng.normal(size=(8, 8))
        s = a @ a.T + self.eye * 0.25
        val, u = np.linalg.eigh(s)
        inv = (u / np.sqrt(val)) @ u.T
        d0, d1 = self.density(0), self.density(0.0007)
        q0 = inv @ d0 @ inv
        q1 = lib.tag_array(inv @ d1 @ inv, mo_coeff=inv @ d1.mo_coeff, mo_occ=d1.mo_occ)
        drv = DeltaK(self.packed, s)
        drv.anchor(q0, self.exact(q0))
        self.assertLess(np.linalg.norm(drv.update(q1, 1.0e-8) - self.exact(q1)), 2.0e-7)
        self.assertEqual(drv.log[-1]["rank"], 2)


if __name__ == "__main__":
    unittest.main()
