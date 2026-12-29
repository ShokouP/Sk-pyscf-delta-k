# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""All-selectivity test at finite conversion for the rhodium panel.

Only the kinetic map from the saved decimal boxes is enclosed here.
The electronic structure and the upstream matrix algebra are not interval calculations.
"""

from decimal import Decimal
from fractions import Fraction as Q
from pathlib import Path
import argparse
import json
import sys

from mixture import SITES, OBS, SE, CONVERSIONS

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from audit.side import decimals, transcend

F = tuple(Q(str(v)) for v in CONVERSIONS)
DATA = {j: (Q(str(OBS[j])), Q(str(SE[j]))) for j in SITES}
PIVOT = Q(83, 20)
MM, MP = Q(95, 100), Q(101, 100)


def boxes(a):
    out = {}
    for j in (*SITES, "C5"):

        def rate(channel):
            lo, hi = map(Q, a[channel][j])
            assert 0 < lo <= hi
            return 1 / hi, 1 / lo

        out[j] = (rate("r3"), rate("s3"))
    return out


def check_slope(b):
    # x+y=2(1-f), x,y>=1-2 max(f). exp(h) >= the cubic Taylor polynomial.
    h = Q(42, 100)
    l = 1 - 2 * max(F)
    assert l > 0 and 1 + h + h * h / 2 + h**3 / 6 > 1 / l
    assert 1 / MP > h and all(0 < f < MM / MP for f in F)
    assert all(MM <= a <= z <= MP for vs in b.values() for a, z in vs)
    (a, aa), (t, tt) = b["C5"]
    assert aa < 1 < t
    upper5 = tt - a
    margins = {}
    for j in ("C1", "C6"):
        (_, u), (v, _) = b[j]
        assert 0 < u < 1 and h * (1 - u) < 1
        lower = v * min(1, 1 - h * (v - 1)) - u / (1 - h * (1 - u))
        margin = MM * lower - MP * upper5
        assert lower > 0 and margin > 0
        margins[j] = str(margin)
    return margins


def survivors(f, s):
    # w^q=x, w^p=y. No transcendental functions in the root bracket.
    p, q = s.numerator, s.denominator
    assert p > 0 and q > 0 and 0 < f < 1
    lo, hi = Q(0), Q(1)
    for _ in range(136):
        w = (lo + hi) / 2
        if w**q + w**p < 2 * (1 - f):
            lo = w
        else:
            hi = w
    x = (lo**q, hi**q)
    y = (lo**p, hi**p)
    assert 0 < x[0] <= x[1] < 1 and 0 < y[0] <= y[1] < 1
    assert x[0] + y[0] <= 2 * (1 - f) <= x[1] + y[1]
    return x, y


def power(z, c, up):
    assert 0 < z < 1 and c > 0
    return transcend(c * transcend(z, "ln", up), "exp", up)


def run(b, f, s):
    x, y = survivors(f, s)

    def yields(j):
        a, t = b[j]
        return tuple(
            1 - (power(x[1 - i], a[i], not i) + power(y[1 - i], t[i], not i)) / 2
            for i in (0, 1)
        )

    r, u = yields("C5")
    assert 0 < r <= u < 1
    L, H = (transcend(1 - f, "ln", up) for up in (False, True))
    assert L <= H < 0
    out = {}
    for j in SITES:
        v, w = yields(j)
        assert 0 < v <= w < 1 and f * w / r < 1
        low = transcend(1 - f * w / r, "ln", False)
        high = transcend(1 - f * v / u, "ln", True)
        assert low <= high < 0
        out[j] = (H / low, L / high)
    return out


def mean(b, s):
    by_f = [run(b, f, s) for f in F]
    return {
        j: tuple(sum(t[j][i] for t in by_f) / len(F) for i in (0, 1)) for j in SITES
    }


def max_deviation(pred):
    return max(abs(v - DATA[j][0]) / DATA[j][1] for j in SITES for v in pred[j])


def solve(raw):
    b = boxes(raw)
    slopes = check_slope(b)
    pivot = mean(b, PIVOT)
    fixed = mean(b, Q("3.3"))
    high_s = (DATA["C1"][0] - pivot["C1"][1]) / DATA["C1"][1]
    low_s = (pivot["C6"][0] - DATA["C6"][0]) / DATA["C6"][1]
    lower = min(high_s, low_s)
    upper = max_deviation(pivot)
    assert 1 < lower <= upper < 2
    assert (
        1 < (fixed["C6"][0] - DATA["C6"][0]) / DATA["C6"][1] <= max_deviation(fixed) < 2
    )
    return dict(
        positive_margins=slopes,
        inf_max_standardized_discrepancy=decimals((lower, upper)),
        minimum_discrepancy_above_pivot=decimals((high_s, high_s))[0],
        minimum_discrepancy_below_pivot=decimals((low_s, low_s))[0],
        pivot={k: decimals(v) for k, v in pivot.items()},
        fixed={k: decimals(v) for k, v in fixed.items()},
    )


def report(path):
    d = json.loads(path.read_bytes(), parse_float=Decimal)
    assert Q(d["ratio"]) == Q("3.3")
    out = dict(f=[str(f) for f in F], pivot=str(PIVOT), fixed="33/10")
    for key in ("estimates", "reference"):
        z = out[key] = solve(d[key]["absolute"])
        print(key, z["inf_max_standardized_discrepancy"])
        for j in ("C1", "C6"):
            print(j, "at pivot", *z["pivot"][j])
    return out


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("file", type=Path)
    m = p.add_mutually_exclusive_group()
    m.add_argument("--save", type=Path)
    m.add_argument("--check", type=Path)
    a = p.parse_args()
    result = report(a.file)
    if a.check:
        if result != json.loads(a.check.read_bytes()):
            raise ValueError("Certificate differs")
    if a.save:
        with a.save.open("x", encoding="utf8", newline="\n") as f:
            f.write(json.dumps(result, sort_keys=True, indent=2) + "\n")
