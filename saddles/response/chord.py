# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Rational checks for MOMENT-PLUS.md. Reads a filed moment summary only."""

import argparse
import json
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rational(value):
    return F(str(value))


def twelfth(mom, cov):
    """Return the exact upper bound in bohr^12 and a JSON-safe report."""
    m = mom["monomer_even_upper"]
    b, c, U, V, W, G = (rational(m[str(2 * j)]) / 1000**j for j in range(1, 7))
    require(b > 0 and c > b * b and F(".12") * b <= c * c, "base moments")
    require(all(t > 0 for t in (U, V, W, G)), "upper moments")

    # The covariance enclosure is an input assumption, not an AO error estimate.
    S = [[rational(x) / 1000 for x in row] for row in cov]
    tol = F("1e-12")
    weights = [100, 1, 1]
    rows = [
        sum((abs(S[i][j]) + tol) * weights[j] for j in range(3)) / weights[i]
        for i in range(3)
    ]
    require(b - max(rows) >= F(".0175"), "transverse variance")
    require(S[0][0] - tol > F(".365"), "axial variance")
    # Exhibit one positive definite covariance consistent with that enclosure.
    delta = b - sum(S[i][i] for i in range(3))
    require(abs(delta) <= tol, "covariance trace correction")
    S[2][2] += delta
    for i in range(3):
        require(all(S[i][j] == S[j][i] for j in range(3)), "symmetry")
        require(
            S[i][i] > sum(abs(S[i][j]) for j in range(3) if i != j),
            "positive definiteness of the trace-matched example",
        )

    # The two complete-square bounds on the common odd contribution.
    a, e = F("1.5"), F(".36")
    lam3, lam5 = a**3 - 2 * a * e, a - e / a
    q3 = [a * a - e, a, F(1)]
    q5 = [e / a, F(1)]
    caps = [F(1), b, c, U, V, W, G]

    def squared(q, shift):
        return sum(
            x * y * caps[i + j + shift]
            for i, x in enumerate(q)
            for j, y in enumerate(q)
        )

    def kappa(shift):
        return 110 * squared(q3, shift) / lam3 + 396 * squared(q5, shift) / lam5

    k0, k1 = kappa(1), kappa(0)
    require(k0 < 330 and k1 < 525, "Cauchy multipliers")
    require(F(".72") * k0 <= 240 and F(".28") * k1 <= 150, "convex mixture")
    slopes = [
        924 * (U + F(".12")) - 480 * a + 150 * (a * a + 2 * e),
        990 * c + 240 - 300 * a,
        132 * b - F("1.4") + 150,
        F(2),
    ]
    require(min(slopes) >= 0, "combined polynomial must be increasing")
    # Neither expression below is a separate upper bound for its expectation.
    j0 = V - 2 * a * U + (a * a + 2 * e) * c - 2 * a * e * b + e * e
    j1 = W - 2 * a * V + (a * a + 2 * e) * U - 2 * a * e * c + e * e * b
    upper = (
        2 * G
        + (132 * b - F("1.4")) * W
        + 990 * c * V
        + 924 * U * U
        + 240 * j0
        + 150 * j1
    )
    require(0 < upper < 97, "claimed upper threshold")

    # A two-radius distribution with signs and directions as in MOMENT-PLUS.md.
    high = F("1.25")
    low = (high * b - c) / (high - b)
    p = (b - low) / (high - low)
    require(0 < low < b < high and 0 < p < 1, "two-radius construction")
    moments = [p * high**j + (1 - p) * low**j for j in range(7)]
    require(moments[:3] == caps[:3], "matched lower moments")
    require(all(moments[j] <= caps[j] for j in range(3, 7)), "radial caps")
    axis_mass = (F(".365") - p * high) / low
    require(axis_mass > F(".85") and p > F(".085"), "axial masses")
    root1, root2 = F("1.118"), F(".549")
    require(root1**2 < high and root2**2 < low, "radius minorants")
    lower = 2048 * p * p * high**6 + p * axis_mass * (root1 + root2) ** 12
    require(89 < lower < upper, "lower example threshold")

    return upper * 10**18, {
        "scope": "conditional on the filed normalized moments and covariance enclosure",
        "normalized_covariance_entry_allowance": str(tol),
        "normalized_trace_correction": str(delta),
        "kappa0_upper": str(k0),
        "kappa1_upper": str(k1),
        "combined_slopes": [str(t) for t in slopes],
        "substituted_J0_J1": [str(j0), str(j1)],
        "upper_bohr12_exact": str(upper * 10**18),
        "upper_bohr12_display": float(upper * 10**18),
        "example_lower_bohr12_exact": str(lower * 10**18),
        "example_lower_bohr12_display": float(lower * 10**18),
        "example_scope": "lower bound on the supremum over summary-compatible distributions",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--base",
        type=Path,
        default=Path(__file__).resolve().parents[2] / "experiments" / "observations",
    )
    args = parser.parse_args()
    source = json.loads(
        (args.base / "fifth-beta.json").read_bytes(), parse_float=Decimal
    )
    _, report = twelfth(source["moments"], source["monomer"]["cov_bohr2"])
    print(json.dumps(report, indent=2))
