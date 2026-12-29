# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Paired C1/C6 response from van Dijk, Oxford thesis, Tables S3 and S4.
Rounding cells below pertain only to the printed digits, not to NMR uncertainty.
"""

import argparse
import json
from decimal import Decimal
from fractions import Fraction as Q
from pathlib import Path
from conflict import F, MM, MP, boxes, check_slope, decimals, power, survivors

# Table S4, rows 7 and 8, paired within the three samples ordered as in S3.
PAIRS = (("1.01840", "0.98865"), ("1.00585", "1.00326"), ("1.00473", "1.00304"))
HALF = Q(5, 1000000)


def raw(f, c, d):
    # h_f(c)/h_f(d), monotone decreasing in c, increasing in d.
    def h(k):
        return (
            1 - power(1 - f, 1 / (Q(k) + HALF), True),
            1 - power(1 - f, 1 / (Q(k) - HALF), False),
        )

    x, y = h(c), h(d)
    assert min(x + y) > 0
    return x[0] / y[1], x[1] / y[0]


def predicted(b, f, s):
    x, y = survivors(f, s)

    def twice(j, i):
        a, t = b[j]
        return 2 - power(x[1 - i], a[i], not i) - power(y[1 - i], t[i], not i)

    assert twice("C6", 0) > 0
    return tuple(twice("C1", i) / twice("C6", 1 - i) for i in (0, 1))


def proof(full):
    b = boxes(full)
    check_slope(b)
    h = Q("0.42")
    (l, u), (v, w) = b["C1"]
    (r, t), (m, n) = b["C6"]
    assert 0 < l <= u < r <= t < 1 and n < 1 < v
    lower1 = v * (1 - h * (v - 1)) - u / (1 - h * (1 - u))
    upper6 = n / (1 - h * (1 - n)) - r
    margin = MM * lower1 - MP * max(0, upper6)
    assert lower1 > 0 and margin > 0
    floor = l / t
    out = []
    for i, (f, pair) in enumerate(zip(F, PAIRS, strict=True)):
        o = raw(f, *pair)
        model = predicted(b, f, Q("3.3"))
        row = dict(f=str(f), observed=decimals(o), model=decimals(model))
        if i == 0:
            assert o[1] < floor
            row["result"] = "below arbitrary nonnegative pool mixtures"
        else:
            left, right = [(Q("3.2"), Q("3.4")), (Q("4.3"), Q("4.6"))][i - 1]
            za, zb = predicted(b, f, left), predicted(b, f, right)
            assert za[1] < o[0] and zb[0] > o[1]
            row.update(
                result="unique solution in open bracket",
                bracket=[str(left), str(right)],
                left=decimals(za),
                right=decimals(zb),
            )
        out.append(row)
    return dict(universal_lower=str(floor), margin=str(margin), samples=out)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("file", type=Path)
    m = p.add_mutually_exclusive_group()
    m.add_argument("--save", type=Path)
    m.add_argument("--check", type=Path)
    a = p.parse_args()
    d = json.loads(a.file.read_bytes(), parse_float=Decimal)
    result = {k: proof(d[k]["absolute"]) for k in ("estimates", "reference")}
    print(float(Q(result["estimates"]["universal_lower"])))
    for r in result["estimates"]["samples"]:
        print(r["f"], r["observed"], r["model"], r["result"])
    if a.check and result != json.loads(a.check.read_bytes()):
        raise ValueError("Certificate differs")
    if a.save:
        with a.save.open("x", encoding="utf8", newline="\n") as f:
            f.write(json.dumps(result, sort_keys=True, indent=2) + "\n")
