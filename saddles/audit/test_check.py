# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Synthetic quadratic surfaces with analytically known inertia and modes."""
import json
import math
import unittest
from fractions import Fraction as F
from check import analyze, inertia, CM


def fixture(exchange=False, lowest=-1):
    # Center of mass at zero, diagonal inertia, and an isosceles H triangle.
    xyz = [[0,0,0], [2,0,0], [-1,2,0], [-1,-2,0]]
    symbols, mass = ["N","H","H","H"], [14,1,1,1]
    q = [3,-1,-1,-1]
    if exchange:
        xyz += [[0,0,3], [0,0,-3]]
        symbols, mass = ["C","H","H","H","F","F"], [12,1,1,1,19,19]
        q = [-2,0,0,0,1,1]
    d = 3*len(xyz)
    m = [F(a) for a in mass for i in range(3)]
    H = [[m[i]*int(i == j) for j in range(d)] for i in range(d)]

    def adjust(c, factor):
        denom = sum(x*x/a for x, a in zip(c, m))
        for i in range(d):
            for j in range(d):
                H[i][j] += factor*c[i]*c[j]/denom

    for k in range(3):
        adjust([a*int(j%3 == k) for j, a in enumerate(m)], -1)
        axes = [(0,-z,y) if k == 0 else (z,0,-x) if k == 1 else (-y,x,0) for x,y,z in xyz]
        adjust([m[i]*axes[i//3][i%3] for i in range(d)], -1)
    adjust([q[j//3] if j%3 == 2 else 0 for j in range(d)], lowest-1)
    h = F(1,128)
    def all_gradients(s):
        return [[[s*h*H[3*i+k][j] for k in range(3)] for i in range(d//3)] for j in range(d)]
    energies = [H[j][j]*h*h/2 for j in range(d)]
    return dict(symbols=symbols, mass=mass, xyz=xyz, step=h, gradient=[[0,0,0] for _ in xyz],
                plus=all_gradients(1), minus=all_gradients(-1), energy=0,
                energy_plus=energies, energy_minus=energies)


class TestAudit(unittest.TestCase):
    def test_two_shapes(self):
        for exchange in (False, True):
            x = analyze(fixture(exchange), grad_error=0, third_bound=0)
            self.assertTrue(x["observed_support"])
            self.assertTrue(x["uncertainty"]["conditional_index_one"])
            self.assertAlmostEqual(x["reaction"]["overlap"], 1)
            self.assertEqual(x["energy_diagonal_max_difference"], 0.)
            self.assertEqual(x["energy_gradient_max_difference"], 0.)
            expected = [-CM]+[CM]*(11 if exchange else 5)
            self.assertEqual(len(expected), len(x["signed_cm1"]))
            for a, b in zip(expected, x["signed_cm1"]):
                self.assertAlmostEqual(a,b,places=7)
            self.assertTrue(5140 < CM < 5141)

    def test_observed_only_and_large_error(self):
        data = fixture(True)
        self.assertIsNone(analyze(data)["uncertainty"]["conditional_index_one"])
        self.assertFalse(analyze(data,grad_error=1,third_bound=0)["uncertainty"]["conditional_index_one"])
        data["gradient"][2][0] = 0.1
        self.assertFalse(analyze(data)["observed_support"])

    def test_non_saddles(self):
        for k in (0, 1):
            x = analyze(fixture(lowest=k), grad_error=0, third_bound=0)
            self.assertFalse(x["observed_support"])
            self.assertFalse(x["uncertainty"]["conditional_index_one"])
            self.assertEqual(x["inertia"]["zero"], int(k == 0))
        self.assertEqual(inertia([[F(0), F(1)], [F(1), F(0)]]), (1,0,1))

    def test_skew_contradiction_and_ordering(self):
        data = fixture(True)
        data["plus"][1][0][0] += F(1,500000)
        x = analyze(data,grad_error=0,third_bound=0)
        self.assertFalse(x["uncertainty"]["skew_compatible"])
        self.assertFalse(x["uncertainty"]["conditional_index_one"])
        data["minus"].pop()
        with self.assertRaises(ValueError):
            analyze(data)

    def test_float_input_and_axis_permutation(self):
        data = json.loads(json.dumps(fixture(),default=float))
        for matrix in [data["xyz"],data["gradient"],*data["minus"],*data["plus"]]:
            for row in matrix:
                row[:] = [row[2],row[0],row[1]]
        order = [j//3*3 + (j+2)%3 for j in range(12)]
        for key in ("plus","minus","energy_plus","energy_minus"):
            data[key] = [data[key][i] for i in order]
        x = analyze(data,grad_error=1e-10,third_bound=0)
        self.assertTrue(x["observed_support"])
        self.assertAlmostEqual(x["reaction"]["overlap"],1)
        self.assertLess(x["energy_diagonal_max_difference"],1e-13)
        data["mass"][0] = math.nan
        with self.assertRaises(ValueError):
            analyze(data)


if __name__ == "__main__":
    unittest.main()
