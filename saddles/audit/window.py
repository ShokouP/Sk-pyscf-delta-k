# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Extend rational isotope enclosures at 302 K to a temperature band."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

if __package__:
    from .side import C2, oscillator, transcend, decimals
else:
    from side import C2, oscillator, transcend, decimals


def window(rec, start=Q(299), end=Q(305)):
    """All temperature and ratio comparisons operate on exact fractions."""
    center = Q(rec["temperature_K"])
    if not 0 < start <= center <= end or start == end:
        raise ValueError("Temperature range")
    terms = []
    for name in ("neutral", "ts"):
        for iso in ("H", "D"):
            sign = 1 if (name == "ts") == (iso == "H") else -1
            for lo, hi in rec[name][iso]["positive_cm1"]:
                a, b = C2 * Q(lo), C2 * Q(hi)
                assert 0 < a <= b
                terms.append((sign, a, b))

    def thermal(t):
        low = high = Q(0)
        for s, a, b in terms:
            l = oscillator(b / t, False)
            u = oscillator(a / t, True)
            low, high = (low + l, high + u) if s > 0 else (low - u, high - l)
        return low, high

    t0, t1 = thermal(center)
    l0, l1 = map(Q, rec["log_k_H_over_k_D"])
    const_min, const_max = l0 - t1, l1 - t0

    def logratio(t):
        a, b = thermal(t)
        return const_min + a, const_max + b

    def rate(t):
        lo, hi = logratio(t)
        return transcend(lo, "exp", False), transcend(hi, "exp", True)

    def contribution(x, t, upper):
        # x = hc*nu/kB.  T^2 d log(q)/dT = x/2 * coth(x/(2T)).
        y = transcend(-x / t, "exp", upper)
        assert 0 <= y < 1
        return x / 2 * (1 + y) / (1 - y)

    nplus = sum(s > 0 for s, a, b in terms)
    nminus = len(terms) - nplus

    def slope(lo, hi, depth):
        t = (lo + hi) / 2
        l = u = Q(0)
        for s, a, b in terms:
            left = contribution(a, t, False)
            right = contribution(b, t, True)
            l, u = (l + left, u + right) if s > 0 else (l - right, u - left)
        assert l <= u
        # Each unsigned contribution is increasing and 1-Lipschitz in T.
        rad = max(nplus, nminus) * (hi - lo) / 2
        if l > rad or u < -rad or depth == 0:
            return l - rad, u + rad, 1
        a, b, n = slope(lo, t, depth - 1)
        c, d, m = slope(t, hi, depth - 1)
        return min(a, c), max(b, d), n + m

    low, high, count = slope(start, end, 9)
    monotone = 1 if low > 0 else -1 if high < 0 else 0
    left, right = rate(start), rate(end)
    out = dict(
        first=str(start),
        last=str(end),
        T2_dlogK_dT=decimals((low, high)),
        segments=count,
        monotone=monotone,
        first_ratio=decimals(left),
        last_ratio=decimals(right),
    )
    if monotone:
        global_interval = (min(left[0], right[0]), max(left[1], right[1]))
        out["range"] = decimals(global_interval)
        out["side"] = (
            "above_one"
            if global_interval[0] > 1
            else "below_one"
            if global_interval[1] < 1
            else "unresolved"
        )
        if (left[1] < 1 < right[0]) or (right[1] < 1 < left[0]):
            a, b = start, end
            for _ in range(24):
                x = (a + b) / 2
                l, u = logratio(x)
                if l <= 0 <= u:
                    break
                if (l > 0) == (monotone > 0):
                    b = x
                else:
                    a = x
            out["unique_crossing_K"] = decimals((a, b))
    return out


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("files", nargs="+", type=Path)
    p.add_argument("--save", type=Path)
    a = p.parse_args()
    if a.save:
        a.save.mkdir(parents=True, exist_ok=True)
    for f in a.files:
        record = json.loads(f.read_bytes())
        result = window(record["result"])
        print(
            f.name,
            result["segments"],
            result.get("side", "not monotone"),
            result["monotone"],
            *[float(v) for v in result.get("range", [])],
            result.get("unique_crossing_K"),
        )
        if a.save:
            with (a.save / f.name).open("x", encoding="utf8", newline="\n") as out:
                out.write(json.dumps(result, allow_nan=False, sort_keys=True) + "\n")
