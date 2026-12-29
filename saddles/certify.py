# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Build and verify one discrete H/D reversal from archived gradient pairs."""

import argparse
from decimal import Decimal
import hashlib
import json
from pathlib import Path
from audit import side
from audit.inputs import ROOT, cases, selftest


def serialized(obj):
    return (
        json.dumps(obj, allow_nan=False, sort_keys=True, separators=(",", ":")) + "\n"
    )


def generate(root, bits):
    selftest()
    results = {}
    for tag, data in cases(root):
        encoded = serialized(data)
        out = side.analyze(data, bits)
        results[tag] = dict(
            model=data,
            model_sha256=hashlib.sha256(encoded.encode()).hexdigest(),
            result=out,
        )
    return results


def verify(results):
    def pair(tag):
        return tuple(Decimal(x) for x in results[tag]["result"]["k_H_over_k_D"])

    if (
        not pair("binary16")[1]
        < Decimal(1)
        < min(pair("binary64")[0], pair("exact")[0])
    ):
        raise ArithmeticError("The intervals do not resolve the expected reversal")
    for key in ("exact", "binary64", "binary16"):
        print(key, *pair(key), results[key]["result"]["side"])


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=ROOT)
    p.add_argument("--bits", type=int, default=48)
    g = p.add_mutually_exclusive_group()
    g.add_argument("--save", type=Path)
    g.add_argument("--check", type=Path)
    a = p.parse_args()
    results = generate(a.data, a.bits)
    verify(results)
    if a.save:
        a.save.mkdir(parents=True, exist_ok=True)
        for tag, d in results.items():
            with (a.save / (tag + ".json")).open(
                "x", encoding="utf8", newline="\n"
            ) as f:
                f.write(serialized(d))
    if a.check:
        for tag, d in results.items():
            old = json.loads((a.check / (tag + ".json")).read_bytes())
            assert (
                old["model_sha256"] == d["model_sha256"] and old["model"] == d["model"]
            )
            # Work counts can depend on the initial approximate roots.
            for rec in (old, d):
                for item in ("neutral", "ts"):
                    for iso in ("H", "D"):
                        rec["result"][item][iso].pop("inertia_evaluations")
            assert serialized(old) == serialized(d)
        print("All rational inputs, eigenvalue brackets and output enclosures match.")


if __name__ == "__main__":
    main()
