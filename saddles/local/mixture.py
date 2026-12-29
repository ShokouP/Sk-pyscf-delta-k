# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Carbon isotope competition. A descriptive compatibility calculation.
Data are the rounded means and standard errors in van Dijk's thesis, Table S4.
"""

import argparse
import math
import json
from pathlib import Path

SITES = ("C1", "C2", "C3", "C4", "C6")
OBS = dict(zip(SITES, (1.00966, 0.99516, 1.02445, 1.00844, 0.99832), strict=True))
SE = dict(zip(SITES, (0.00438, 0.00162, 0.00267, 0.00399, 0.00483), strict=True))
CONVERSIONS = (0.10, 0.11, 0.17)


def region(absolute, k=1.0, robust=True):
    """Intersect linear constraints in the S fraction, with positive rates."""
    left, right = 0.0, 1.0
    low, high = None, None

    def push(x, y, label):
        nonlocal left, right, low, high
        # (1-p)*x+p*y >=0
        if x < 0 and y < 0:
            left, right, low, high = 1, 0, label, label
        elif x < 0:
            a = x / (x - y)
            if a > left:
                left, low = a, label
        elif y < 0:
            b = x / (x - y)
            if b < right:
                right, high = b, label

    def difference(t, u, v, upper):
        a = absolute[t]["C5"]
        b = absolute[t][u]
        # factor = (sum y/K5) / (sum y/Kj).
        # Lower edge needs N - v D >= 0, upper edge v D - N >= 0.
        i = int(robust != upper)
        val = 1 / a[i] - v / b[1 - i]
        return -val if upper else val

    for name in SITES:
        for up in [False, True]:
            val = OBS[name] + k * SE[name] * (1 if up else -1)
            push(
                *(difference(t, name, val, up) for t in ("r3", "s3")),
                label=name + (" upper" if up else " lower"),
            )
    valid = left <= right
    return dict(
        nonempty=valid,
        p=[left, right] if valid else None,
        ratio=[p / (1 - p) if p != 1 else "infinity" for p in [left, right]]
        if valid
        else None,
        binding=[low, high],
    )


def smallest(absolute, robust):
    a, b = 0.0, 10.0
    assert region(absolute, b, robust)["nonempty"]
    for _ in range(50):
        t = (a + b) / 2
        if region(absolute, t, robust)["nonempty"]:
            b = t
        else:
            a = t
    return dict(multiplier=b, region=region(absolute, b, robust))


def low(absolute, s):
    def r(label, idx):
        return 1 / absolute["r3"][label][idx] + s / absolute["s3"][label][idx]

    return {tag: [r("C5", 1) / r(tag, 0), r("C5", 0) / r(tag, 1)] for tag in SITES}


def finite(absolute, s, f):
    """First-order competing pools, equal initial concentrations and fixed s."""
    if f == 0:
        return low(absolute, s)
    if not 0 < f < 1 or not 0 < s < math.inf:
        raise ValueError("Conversion and channel ratio")

    def y(x, rateR, rateS):
        return -(math.expm1(-rateR * x) + math.expm1(-rateS * x)) / 2

    a, b = 0.0, -math.log1p(-f) / min(s, 1)
    for _ in range(70):
        x = (a + b) / 2
        if y(x, 1, s) < f:
            a = x
        else:
            b = x
    tau = (a + b) / 2

    def yield_at(tag, index):
        return y(tau, 1 / absolute["r3"][tag][index], s / absolute["s3"][tag][index])

    def app(tag, index):
        z = yield_at(tag, index) / yield_at("C5", 1 - index)
        if not 0 < z * f < 1:
            raise ValueError("Out of domain")
        return math.log1p(-f) / math.log1p(-f * z)

    return {tag: [app(tag, 0), app(tag, 1)] for tag in SITES}


def assess(absolute, s):
    first = low(absolute, s)
    by_run = [finite(absolute, s, f) for f in CONVERSIONS]
    out = {}
    for tag in SITES:
        mean = [math.fsum(z[tag][i] for z in by_run) / len(by_run) for i in (0, 1)]
        shift = [mean[0] - first[tag][1], mean[1] - first[tag][0]]
        out[tag] = dict(
            measured=OBS[tag], se=SE[tag], zero=first[tag], finite=mean, shift=shift
        )
    return dict(
        comparison=out,
        per_conversion=by_run,
        inner=region(absolute, 1, True),
        outer=region(absolute, 1, False),
        twice_inner=region(absolute, 2, True),
        twice_outer=region(absolute, 2, False),
        minimum_inner=smallest(absolute, True),
        minimum_outer=smallest(absolute, False),
    )


def test():
    # No isotope effect, or identical channels that follow the one-pool formula.
    a = {k: {s: [1.01, 1.01] for s in (*SITES, "C5")} for k in ["r3", "s3"]}
    for s in (0.5, 1, 3.3):
        for f in (0, 1e-7, 0.1, 0.9):
            assert abs(finite(a, s, f)["C1"][0] - 1) < 1e-13
    for k in ["r3", "s3"]:
        a[k]["C5"] = [1, 1]
    assert abs(finite(a, 1, 0.2)["C3"][0] - 1.01) < 1e-12
    assert max(abs(x - 1.01) for x in finite(a, 3.3, 1e-9)["C2"]) < 1e-10
    varying = {k: {s: [0.99, 1.04] for s in (*SITES, "C5")} for k in ["r3", "s3"]}
    assert (
        not region(varying, 1, True)["nonempty"]
        and region(varying, 1, False)["nonempty"]
    )


def report(source):
    panel = json.loads(source.read_bytes())
    s = panel["ratio"]
    result = {
        k: assess(panel[k]["absolute"], s)
        for k in ("reference", "estimates", "ordered", "uncorrected")
    }
    for label in SITES:
        for key in ["zero", "finite", "shift"]:
            a, b = result["estimates"]["comparison"][label][key]
            u, v = result["reference"]["comparison"][label][key]
            assert a - 2e-10 <= u <= v <= b + 2e-10
        assert abs(u - v) < 1e-13
        target = panel["reference"]["combined"][label][0]
        assert abs(result["reference"]["comparison"][label]["zero"][0] - target) < 1e-12
    return dict(ratio=s, fractions=CONVERSIONS, models=result)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("file", type=Path)
    p.add_argument("--save", type=Path)
    a = p.parse_args()
    test()
    v = report(a.file)
    x = v["models"]["reference"]
    for tag in SITES:
        r = x["comparison"][tag]
        print(tag, r["measured"], r["se"], r["zero"][0], r["finite"][0], r["shift"][0])
    print("1 SE", x["inner"], "2 SE", x["twice_inner"], "minimum", x["minimum_inner"])
    if a.save:
        with a.save.open("x", encoding="utf8", newline="\n") as f:
            f.write(json.dumps(v, allow_nan=False, sort_keys=True) + "\n")
