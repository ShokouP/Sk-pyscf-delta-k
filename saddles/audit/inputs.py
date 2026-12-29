# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Exact Cartesian inputs for an isotope-direction test, using only the standard library."""

from pathlib import Path
import argparse
import hashlib
import json
from fractions import Fraction as F
import struct

if __package__:
    from . import halide
else:
    import halide

ROOT = Path(__file__).resolve().parents[1] / "transfer"


def round16(x):
    """Exact nearest binary16 for |x|<=1, subnormals included, ties to even."""
    x = F(x)
    if abs(x) > 1:
        raise ValueError("This test handles magnitudes <=1")
    if not x:
        return F(0)
    u = abs(x)
    e = u.numerator.bit_length() - u.denominator.bit_length()
    if F(2) ** e > u:
        e -= 1
    step = F(2) ** max(-24, e - 10)
    y = round(x / step) * step
    assert F(struct.unpack("<e", struct.pack("<e", float(y)))[0]) == y
    return y


def remove_translations(K):
    X = [halide.project(row) for row in K]
    Y = [halide.project(col) for col in zip(*X)]
    assert all(Y[i][j] == Y[j][i] for i in range(len(K)) for j in range(i))
    return Y


def molecule(folder, name, kind):
    source = folder / "packed" / (name + "-vert-svpd.json")
    data, centre = halide.read_pair(source, None)
    H, labels, mass, xyz, checks = halide.reconstruct(data, centre, kind)
    assert H == remove_translations(H)
    half = [[round16(x) for x in row] for row in H]
    h16 = remove_translations(half)
    # The measured electronic solver saved K as round-trippable binary64 values.
    # Freeze the recovered bit patterns as exact rationals before any projection.
    k64 = [[F.from_float(float(x)) for x in row] for row in data["K"]]
    assert k64 == [list(x) for x in zip(*k64)]
    from64 = [[round16(x) for x in row] for row in k64]
    assert max(abs(x - y) for a, b in zip(H, k64) for x, y in zip(a, b)) < F(1, 10**10)
    if from64 != half:
        raise ArithmeticError(
            "Exact reconstruction and saved binary64 round differently"
        )

    def pack(K):
        upper = [str(v) for i, row in enumerate(K) for v in row[i:]]
        return dict(
            symbols=labels,
            mass=list(map(str, mass)),
            xyz=[list(map(str, v)) for v in xyz],
            upper=upper,
        )

    digests = {}
    for k in ("packed", "centres"):
        obj = folder / k / source.name
        digests[k + "/" + source.name] = hashlib.sha256(
            obj.read_bytes().replace(b"\r\n", b"\n")
        ).hexdigest()
    return pack(H), pack(h16), pack(remove_translations(k64)), digests


def cases(root=ROOT):
    a = molecule(root, "ch3br", "neutral")
    b = molecule(root, "fch3br", "ts")
    for i, label in enumerate(("exact", "binary16", "binary64")):
        yield (
            label,
            dict(
                temperature="302",
                neutral=a[i],
                ts=b[i],
                source_hashes={**a[3], **b[3]},
                method=label,
            ),
        )


def selftest():
    for p in range(-24, 1):
        x = F(2) ** p
        assert round16(x) == x and round16(-x) == -x
    for p in range(-14, 0):
        x = F(2) ** p
        step = F(2) ** (p - 10)
        assert round16(x + step / 2) == x
        assert round16(x + 3 * step / 2) == x + 2 * step
        assert round16(-x - 3 * step / 2) == -x - 2 * step
    assert round16(F(2) ** -25) == 0 and round16(F(3) * F(2) ** -25) == F(2) ** -23


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=ROOT)
    p.add_argument("--save", type=Path, required=True)
    a = p.parse_args()
    selftest()
    a.save.mkdir(parents=True, exist_ok=True)
    for label, data in cases(a.data):
        with (a.save / (label + ".json")).open(
            "x", encoding="utf8", newline="\n"
        ) as out:
            out.write(json.dumps(data, allow_nan=False, sort_keys=True) + "\n")
        print(label, "prepared")
