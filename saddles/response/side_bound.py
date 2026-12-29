# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Extend the rational threshold calculation to the nested side cut."""

from math import sqrt
from side import plan, side, sharp
from profile_bound import numerator


def lines(m, s, x):
    # Intercept b and slope a for an upper bound b+a*z on m times
    # the strongest admissible squared cosine. Here z = y/n.
    a = min(m, s * x)
    yield m, 0
    yield 0, x + s * a
    yield a, x
    # Group equal ranks in the profile of the occupied tests.
    j = m
    total = 0
    for cost in range(2 * min(s, x) + 1):
        p = cost // 2
        q = cost - p
        k = min(m, (s - p) * (x - p) + (s - q) * (x - q))
        if k < j:
            total += cost * (j - k)
            j = k
            yield k, total
    # Each increasing prefix, with or without the first nonzero p,
    # gives a valid bound whether the corresponding q is positive or not.
    for skip in range(2):
        prev = 0
        slope = 0
        for i in range(s + 1):
            p = m - (s - i) * x
            if p <= 0:
                continue
            if skip:
                skip = 0
                continue
            slope += x + (p - prev) * i
            prev = p
            yield m - p, slope


def intervals(pairs, m, x):
    # Find a short cover. All inequalities hold independent of the search
    # method. Every returned line and interval is checked by verify().
    hull = []
    for b, a in sorted(pairs, key=lambda v: (-v[1], v[0])):
        if hull and hull[-1][3] == a:
            continue
        h, k = 0, 1
        while hull:
            p, q, u, v = hull[-1]
            if (b - u) * q > p * (v - a):
                h, k = b - u, v - a
                break
            hull.pop()
        hull.append((h, k, b, a))
    for i, (h, k, b, a) in enumerate(hull):
        if h * x >= m * k:
            break
        right = (m, x)
        if i + 1 < len(hull):
            p, q = hull[i + 1][:2]
            if p * x < m * q:
                right = (p, q)
        yield (h, k), right, (b, a)


def verify(m, s, x):
    pairs = set(lines(m, s, x))
    count = 0
    prev = (0, 1)
    for start, end, pair in intervals(pairs, m, x):
        assert start == prev and pair in pairs
        assert start[0] * end[1] < end[0] * start[1]
        b, a = pair
        for h, k in (start, end):
            assert k > 0 and 0 <= h * x <= m * k and b >= 0 and a >= 0
            assert (b * k + a * h) ** 140 <= (2 * s) ** 140 * (m * k) ** 41 * (
                x * h
            ) ** 99, (m, s, x, pair, h, k)
        prev = end
        count += 1
    assert prev == (m, x)
    return count


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert 2 * 99**2 > 140**2 and 2 * 239**2 < 338**2
    # The proof below 33 is in profile_bound.py.
    ncase = 0
    ns = 0
    for m in range(33, 143):
        s = 5
        while s**5 * (2 * s) ** 2 < m**5:
            x = 1
            while (s * m + x) ** 5 > (2 * s) ** 7 * x**5:
                ns += verify(m, s, x)
                ncase += 1
                x += 1
            s += 1
    print("verified", ncase, "triples", ns, "rational intervals")
    m, n, s, x, y = 143, 155, 21, 9, 9
    d = m * n
    assert (
        s * x >= m and s * y >= n and 2 * x * min(s, y) >= m and 2 * y * min(s, x) >= n
    )
    assert min(m * n, s * s * x * y, m * s * y, n * s * x) == m * n
    assert min(m * n, x * y, m * s * y, n * s * x) == x * y
    for w in [(m, n, s, x, y), (n, m, s, y, x)]:
        assert plan(*w)[0] == sharp(*w)
    u = numerator("complex", m, n, s, x, y)
    v = numerator("complex", n, m, s, y, x)
    g = side(m, n, s, x, y)
    assert (u, v, g) == (17603, 18328, 4561)
    a = min(u, v, d - g)
    assert (2 * s) ** 338 * (x * y) ** 239 * d**99 < a**338
    print("witness", u, v, d - g, "of", d)
    print(
        "illustrative distances",
        sqrt(1 - a / d),
        sqrt(1 - 2 * s * (x * y / d) ** sqrt(0.5)),
    )


if __name__ == "__main__":
    main()
