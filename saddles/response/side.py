# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Optimally select disjoint rectangles in the nested side-bond rule."""

from fractions import Fraction


def plan(m, n, s, x, y):
    if not all(isinstance(i, int) and i >= 1 for i in (m, n, s, x, y)):
        raise ValueError("Positive integer dimensions required")
    p = [max(0, m - (s - i) * x) for i in range(s + 1)]
    q = [max(0, n - i * y) for i in range(s + 1)]
    # Dynamic program over increasing label cuts. The final state n/a
    # permits a path to end at any cut. State 0 has previous p=0.
    dp = [(0, [])]
    for i, (u, v) in enumerate(zip(p, q, strict=True)):
        options = [(0, [])]
        for j, (score, path) in enumerate(dp):
            increment = u - (p[j - 1] if j else 0)
            gain = increment * v - x * y
            if gain > 0:
                options.append((score + gain, path + [(i, increment, v)]))
        dp.append(max(options, key=lambda a: a[0]))
    score, path = max(dp, key=lambda a: a[0])
    assert 0 <= score <= m * n
    assert sum(h * w - x * y for i, h, w in path) == score
    return score, path


def side(m, n, s, x, y):
    return max(plan(m, n, s, x, y)[0], plan(n, m, s, y, x)[0])


def cap(m, n, s, x, y):
    return Fraction(m * n - side(m, n, s, x, y), m * n)


def sharp(m, n, s, x, y):
    # Closed form for the same nested linear rule.
    p = [max(0, m - (s - i) * x) for i in range(s + 1)]
    q = [max(0, n - i * y) for i in range(s + 1)]
    valid = [i for i in range(s + 1) if p[i] > 0 and q[i] > 0]

    def value(seq):
        prev = 0
        result = 0
        for i in seq:
            result += (p[i] - prev) * q[i] - x * y
            prev = p[i]
        return result

    # Interior insertions never decrease the signed score. At the ends
    # a short first column or short last row can be skipped.
    return max([0] + [value(u) for u in (valid, valid[1:], valid[:-1], valid[1:-1])])


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for t in [
        (15, 26, 5, 3, 5),
        (18, 18, 6, 3, 3),
        (23, 27, 6, 4, 4),
        (33, 35, 6, 5, 5),
        (216, 216, 15, 17, 18),
        (246, 246, 12, 21, 25),
    ]:
        m, n, s, x, y = t
        for r in (t, (n, m, s, y, x)):
            assert plan(*r)[0] == sharp(*r)
        print(t, plan(*t), side(*t), cap(*t))
    assert side(18, 18, 6, 3, 3) == 90
    for s in range(2, 50):
        assert side(3 * s, 4 * s, s, 3, 4) == 6 * (s - 1) * (s - 2)


if __name__ == "__main__":
    main()
