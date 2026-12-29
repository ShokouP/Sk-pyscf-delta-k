# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Reuse the filed beta-carotene moment bounds. No PySCF, new integrals or fit."""

import argparse, hashlib, json, math
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path


def data(base):
    f = base / "fifth-beta.json"
    raw = f.read_bytes()
    src = json.loads(raw, parse_float=Decimal)
    old = json.loads((base / "centered-beta.json").read_bytes(), parse_float=Decimal)
    lf = raw.replace(b"\r\n", b"\n")
    assert old["input_sha256"] in {
        hashlib.sha256(x).hexdigest() for x in (lf, lf.replace(b"\n", b"\r\n"))
    }
    assert (
        src["xyz_sha256"] == old["xyz_sha256"]
        and old["n"] == src["monomer"]["n"] == 3880
    )
    return src, old


def sqrtq(x, bits=96):
    if x < 0:
        raise ArithmeticError("negative argument")
    z = F(x)
    n = math.isqrt((z.numerator << (2 * bits)) // z.denominator)
    l = F(n, 2**bits)
    h = F(n + 1, 2**bits)
    assert l * l <= z < h * h
    return l, h


def twelfth(mom):
    m = [F(mom["monomer_even_upper"][str(j)]) for j in range(0, 13, 2)]
    _, b, c, u, v, w, g = m
    h = min(b * (c - b * b), 3 * u / 8)
    assert h >= 0 and g >= u * u
    # Estimate for - <mu_3,mu_9>. xi=8 in the weighted Young inequality.
    first = 3 * u * h - 4 * h * h + (g - u * u) / 16
    # The square combines with 990*m4*m8 before inserting upper bounds.
    second = (sqrtq(u * w)[1] - v) * 792 * c
    even = 2 * g + 132 * b * w + 990 * c * v + 924 * u * u
    new = even + 440 * first + second
    assert 0 < new < F(mom["M12_upper"])
    return new, dict(
        even=float(even),
        odd_39_contribution=float(440 * first),
        odd_57_combined_change=float(second),
        old=float(mom["M12_upper"]),
        updated=float(new),
        ratio=float(new / F(mom["M12_upper"])),
    )


def inputs(item, oldrow, new, old):
    assert item["distance_A"] == oldrow["distance_A"]
    t = item["decisions"][0]
    assert t["rank"] == 1600
    inner = F(item["interior_scaled_F"])
    outer = F(item["exterior_scaled_F"])
    E = sqrtq(inner**2 * (new / old) + outer**2)[1]
    N = F(t["centered_norm"])
    sigma = F(oldrow["rank_one"]["singular_values"][0])
    assert 0 < sigma < N
    return E, N, F(t["projected_norm"]), F(t["projected_parallel"]), sigma


def estimate(source, oldrow, new, old):
    E, N, L, H, sigma = inputs(source, oldrow, new, old)
    dist = source["distance_A"]
    x = oldrow["budgets"][0]
    out = dict(
        angstrom=float(dist),
        radius=float(E),
        eta=float(E / N),
        old_MB=float(x["required_MB_lower"]),
    )
    if E >= N:
        return out
    c = H / L
    a = sigma / N
    e = E / N
    s = 2 * L / N
    tau = F(1, 10)
    assert 0 < a <= 1 and 0 < c <= 1 and 0 < s <= 1
    # A feasible line is at angle <= asin(tau) + asin(e) from the centre.
    gc = sqrtq(1 - c * c)[1]
    ge = sqrtq(1 - e * e)[1]
    t = (
        min(F(1), (tau * ge + e * sqrtq(1 - tau**2)[1]) / s)
        if tau**2 + e**2 <= 1
        else F(1)
    )
    f = max(F(0), c * sqrtq(1 - t * t)[0] - t * gc)
    # 408/577 < 1/sqrt(2). Use an integer lower estimate in bytes.
    assert 2 * 408**2 < 577**2
    unit = F(4 * 2 * 3880 * 40) * f * f
    power_floor = F(10**8)
    # Exhibit a rational P with P^577 <= 1600^408.
    lo = F(int(1600 ** (408 / 577) * float(power_floor)) - 1, power_floor)
    assert lo > 0 and lo.numerator**577 <= 1600**408 * lo.denominator**577
    cert = unit * lo
    lower = math.floor(cert)
    min_slots = math.ceil(cert / (2 * 3880))
    # Same tolerance estimate as centered.py with the updated remainder.
    q = min(F(1), F(200000000) / (4 * 2 * 3880 * 40 * lo))
    line = max(F(0), s * (c * sqrtq(1 - q)[0] - sqrtq(q)[1] * gc))
    floor = max(F(0), line * sqrtq(1 - e**2)[0] - e * sqrtq(1 - line**2)[1])
    # Unit-leading-product model, using the Chebyshev centre of the ball.
    beta = sqrtq(1 - a * a)[1]
    upper = min(F(1), beta * ge + a * e) if beta * beta + e * e < 1 else F(1)
    # The balanced product has each factor norm <= sqrt(N).
    # Exclude binary32 overflow and use gradual underflow.
    w = sqrtq(N)[1]
    assert w < 2**126
    u = w / F(2**24) + 3880 * F(1, 2**150)
    max32 = upper + (2 * w * u + u * u) / (N - E)
    out.update(
        required_bytes_floor=lower,
        required_MB_estimate=float(unit) * 1600 ** math.sqrt(0.5) / 1e6,
        rounded_minimum_bytes=min_slots * 2 * 3880,
        relative_lower_200MB=float(floor),
        relative_upper_product=float(upper),
        binary32_upper=float(max32),
        classical_feasible=float(e / (1 - e)),
        reject=bool(cert > 200000000),
        product_passes=bool(max32 <= tau),
    )
    return out


def solve(base):
    src, old = data(base)
    new, report = twelfth(src["moments"])
    rows = [
        estimate(q, p, new, F(src["moments"]["M12_upper"]))
        for q, p in zip(src["rows"], old["rows"], strict=True)
    ]
    return dict(
        moments=report,
        rows=rows,
        model="Two-byte untied local arrays with xy <= 1600; free one-body terms",
        scope="Arithmetic certificate conditional on the filed molecular inputs and the specified spectral hypotheses",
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
    a = p.parse_args()
    t = solve(a.base)
    print(t["moments"])
    for row in t["rows"]:
        if row["angstrom"] in [70, 75, 80]:
            print(row)
    if a.save:
        a.save.parent.mkdir(exist_ok=True, parents=True)
        with a.save.open("x", encoding="utf8", newline="\n") as f:
            f.write(json.dumps(t, allow_nan=False, indent=2) + "\n")
