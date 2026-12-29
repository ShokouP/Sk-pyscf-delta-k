# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Separate the moment estimate from the threshold of a fixed storage test."""

import argparse
import json
import math
from fractions import Fraction as F
from pathlib import Path

import chord
from signed_moment import data, estimate, inputs, sqrtq


def ceiling(source, oldrow, floor, old):
    # Upper bound on the continuous formula for the minimum required bytes.
    # The argument "floor" is a lower bound on a universally valid M12 cap.
    # It does not bound the actual moment of this molecular density below.
    _, N, L, H, _ = inputs(source, oldrow, floor, old)
    I = F(source["interior_scaled_F"])
    O = F(source["exterior_scaled_F"])
    e = sqrtq(I * I * (floor / old) + O * O)[0] / N
    c = H / L
    s = 2 * L / N
    eps = F(1, 10)
    if e**2 + eps**2 >= 1:
        return 0
    t = min(F(1), (eps * sqrtq(1 - e * e)[0] + e * sqrtq(1 - eps * eps)[0]) / s)
    f = max(F(0), c * sqrtq(1 - t * t)[1] - t * sqrtq(1 - c * c)[0])
    # h < 577/816. Pick a rational upper estimate for 1600^h.
    hi = F("184.357")
    assert 2 * 577**2 > 816**2 and hi.numerator**816 > 1600**577 * hi.denominator**816
    return math.ceil(4 * 2 * 3880 * 40 * f**2 * hi)


def solve(base):
    a, b = data(base)
    new, report = chord.twelfth(a["moments"], a["monomer"]["cov_bohr2"])
    old = F(a["moments"]["M12_upper"])
    obstruction = F(report["example_lower_bohr12_exact"])
    rows = []
    for src, oldrow in zip(a["rows"], b["rows"], strict=True):
        row = estimate(src, oldrow, new, old)
        if row["angstrom"] == 70:
            top = ceiling(src, oldrow, obstruction, old)
            assert top < 200_000_000 and math.ceil(F(top, 7760)) * 7760 < 200_000_000
            row["summary_rule_ceiling_bytes"] = top
            low = estimate(src, oldrow, F(35 * 10**18), old)
            high = ceiling(src, oldrow, F(36 * 10**18), old)
            assert low["reject"] and high < 200_000_000
            row["at_35e18_min_bytes"] = low["required_bytes_floor"]
            row["at_36e18_max_rule_bytes"] = high
        if row["angstrom"] == 75:
            assert row["reject"] and row["product_passes"]
        rows.append(row)
    return dict(
        moments=report,
        rows=rows,
        scope="Ceilings concern only the fixed radius-to-storage test under the summary constraints, not actual fit sizes or feasibility.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--base",
        type=Path,
        default=Path(__file__).resolve().parents[2] / "experiments" / "observations",
    )
    p.add_argument("--save", type=Path)
    args = p.parse_args()
    result = solve(args.base)
    for row in result["rows"]:
        if row["angstrom"] in (70, 75, 80):
            print(row)
    if args.save:
        with args.save.open("x", encoding="utf8", newline="\n") as stream:
            stream.write(json.dumps(result, allow_nan=False, indent=2) + "\n")
