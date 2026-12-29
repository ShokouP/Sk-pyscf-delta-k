# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Check integer comparisons for the two-orientation screen and summarize the scan."""

from pathlib import Path
import math, json, argparse


def check():
    # 7/5 < sqrt(2), 707/1000 < 1/sqrt(2) < 17/24.
    assert 7**2 < 2 * 5**2
    assert 2 * 707**2 < 1000**2 and 2 * 17**2 > 24**2
    for s in range(1, 5):
        assert (2 * s) ** 7 > (1 + s * s) ** 5
    assert 5**5 * 10**2 > 12**5
    assert 6**5 * 12**2 > 14**5
    # s=5 implies 3/80 < t < 1/25.
    assert 10**7 > 25**5
    assert 3**7 * 13**24 < 80**7 * 5**24
    assert 10**24 * 3**17 * 75**24 > 80**17 * 73**24
    assert 10 * 15 < 14 * 13 and 1 * 75 + 14 * 25 * 5 == 73 * 25
    assert 26**707 > 10**1000
    # m=15 and n=26, unit target in the projected block.
    m, n, s, x, y = 15, 26, 5, 3, 5
    a, b = min(m, s * x), min(n, s * y)
    ranks = (
        min(m * n, x * y, m * s * y, n * s * x, a * b),
        min(m * n, s * s * x * y, m * s * y, n * s * x, a * b),
    )
    assert sum(ranks) >= m * n
    assert 2 * a >= m and 2 * b >= n and 2 * s * s >= 1
    assert 2 * y * min(s, x) >= n and 2 * x * min(s, y) >= m
    assert min(s, m, n) + min(a, b) >= 1
    q = 10 / 26 ** math.sqrt(0.5)
    return dict(
        legs=[m, n],
        sxy=[s, x, y],
        ranks=list(ranks),
        q=q,
        fixed=math.sqrt(1 - q) / 2,
        damped=math.sqrt((1 - q) / 5),
    )


def scan(data):
    out = []
    for v in data:
        for branch in ("fixed", "damped"):
            r = v["results"][branch]
            assert min(r["virtual"], r["occupied"]) <= 14
            assert r["delta"] <= 1.0e-9
            assert all(g["increment"] == 0 for g in r["summary"].values())
            rec = r["summary"]["0.01"]
            out.append(
                dict(
                    case=v["config"]["key"],
                    xc=v["config"]["xc"],
                    variant=branch,
                    menu=r["network_options"],
                    atg=rec["atg"],
                    elementary=rec["simple"],
                )
            )
    return out


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--data", type=Path, default=Path(__file__).parent / "results" / "atg0.json"
    )
    args = p.parse_args()
    print(check())
    for row in scan(json.loads(args.data.read_bytes())):
        print(row)
