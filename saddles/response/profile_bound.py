# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Exact certificate for two thresholds in PROFILE.md. No molecular libraries."""

from fractions import Fraction as Q
from itertools import product
from math import sqrt


def ranks(mode, m, s, x):
    b = min(s, x)
    if mode == "real":
        return [max(0, 2 * b - i // max(s, x)) for i in range(m)]
    if mode != "complex":
        raise ValueError("mode")
    codim = [
        ((s - j) * (x - j) + (s - k) * (x - k), j + k)
        for j, k in product(range(b + 1), repeat=2)
    ]
    return [min(r for c, r in codim if c <= i) for i in range(m)]


def numerator(mode, m, n, s, x, y):
    return sum(min(n, r * y) for r in ranks(mode, m, s, x))


def cap(mode, m, n, s, x, y):
    return Q(min(numerator(mode, m, n, s, x, y), numerator(mode, n, m, s, y, x)), m * n)


def support_lines(mode, m, s, x):
    """Each pair represents a global affine majorant intercept + slope*t."""
    a = min(Q(1), Q(s * x, m))
    yield Q(1), Q(0)
    yield Q(0), 1 + a * Q(s * m, x)
    yield a, Q(1)
    seq = ranks(mode, m, s, x)
    assert seq == sorted(seq, reverse=True)
    for j in range(m + 1):
        yield Q(j, m), Q(sum(seq[j:]), x)


def cover(lines):
    # A lower envelope supplies a short cover by intervals. The proof checks
    # each interval on its own. Correctness does not require a minimal envelope.
    starts = []
    stack = []
    for b, a in sorted(lines, key=lambda v: (-v[1], v[0])):
        if stack and a == stack[-1][1]:
            continue
        while stack:
            u, v = stack[-1]
            cut = (b - u) / (v - a)
            if cut > starts[-1]:
                break
            stack.pop()
            starts.pop()
        starts.append(cut if stack else Q(0))
        stack.append((b, a))
    for left, right, line in zip(starts, starts[1:] + [Q(1)], stack, strict=True):
        if left < 1:
            yield left, min(right, Q(1)), line


def verify(mode, m, s, x):
    lines = set(support_lines(mode, m, s, x))
    prev = Q(0)
    pieces = 0
    for l, r, pair in cover(lines):
        assert pair in lines and l == prev and l < r <= 1
        for t in [l, r]:
            g = pair[0] + pair[1] * t
            assert 0 <= g and g**41 <= (2 * s) ** 41 * t**29, (mode, m, s, x, t, g)
        prev = r
        pieces += 1
    assert prev == 1
    return pieces


def witness(mode, m, n, s, x, y, expected):
    d = m * n
    a, b = min(m, s * x), min(n, s * y)
    assert 2 * a >= m and 2 * b >= n
    assert 2 * y * min(s, x) >= n and 2 * x * min(s, y) >= m
    assert max(x * y, a * b) <= d
    assert min(d, x * y, m * s * y, n * s * x, a * b) == x * y
    assert min(d, s * s * x * y, m * s * y, n * s * x, a * b) == a * b
    values = (
        x * y + a * b,
        numerator(mode, m, n, s, x, y),
        numerator(mode, n, m, s, y, x),
    )
    assert values == expected
    p = Q(min(*values, d), d)
    t = Q(x * y, d)
    assert 0 < t < 1 and (2 * s) ** 99 * t**70 < p**99
    # Only the following printed approximations involve irrational powers.
    q = 2 * s * float(t) ** sqrt(0.5)
    print(
        mode,
        (m, n, s, x, y),
        values,
        "ATG and control distances",
        sqrt(1 - q),
        sqrt(1 - float(p)),
    )


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert 2 * 29**2 > 41**2 and 2 * 70**2 < 99**2
    assert 10**5 * 20**2 > 32**5
    for s in range(5, 10):
        assert (32 * s + 7) ** 5 < 7**5 * (2 * s) ** 7
    for mode, end in (("real", 22), ("complex", 32)):
        sizes = [
            verify(mode, m, s, x)
            for m, s, x in product(range(15, end + 1), range(5, 10), range(1, 7))
        ]
        print(
            mode, len(sizes), "triples and", sum(sizes), "verified rational intervals"
        )
    witness("real", 23, 27, 6, 4, 4, (568, 568, 582))
    witness("complex", 33, 35, 6, 5, 5, (925, 925, 931))
    assert cap("real", 15, 26, 5, 3, 5) == Q(355, 390)
    assert cap("complex", 15, 26, 5, 3, 5) == Q(313, 390)
    assert cap("real", 18, 18, 6, 3, 3) == Q(270, 324)
    assert cap("complex", 18, 18, 6, 3, 3) == Q(240, 324)


if __name__ == "__main__":
    main()
