# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Recompute every accepted forward result from archived displacements, with NumPy."""

import argparse
import json
from pathlib import Path
from statistics import median
import hashlib
from pair_check import screen
from predict import REAGENTS, tags
from isotopes import ROOT, matrix, encode
from review import read

METHODS = ["A1", "B1", "C1"]


def report(data, ion):
    base = Path(__file__).resolve().parent
    refs = [matrix(data, t, "cart") for t in tags(ion)]
    groups = {route: [] for route in METHODS}
    for rep in range(3):
        expected = METHODS[rep:] + METHODS[:rep]
        if ion == "cl":
            expected.reverse()
        for i, m in enumerate(expected):
            x = read(data / "cold" / ion / f"{rep:02d}-{i:02d}.json")
            c = x["config"]
            assert (
                c["ion"] == ion and c["methods"] == METHODS and c["T"] == REAGENTS[ion]
            )
            assert (c["round"], c["index"], c["route"]) == (rep, i, m)
            for file, digest in c["meta"]["sources"].items():
                if Path(file).name != file:
                    raise ValueError("Input path")
                assert (
                    hashlib.sha256(
                        (base / file).read_bytes().replace(b"\r\n", b"\n")
                    ).hexdigest()
                    == digest
                )
            if x["status"] == "failure":
                print(m, "failed", x["message"])
                continue
            assert x["status"] == "ok"
            u = screen(x, refs)
            u["direction"] = bool((u["K"] - 1) * (u["reference"] - 1) > 0)
            groups[m].append(u)
    for method, items in groups.items():
        row = dict(
            ion=ion,
            route=method,
            completed=len(items),
            accepted=sum(t["passed"] and t["direction"] for t in items),
            direction=sum(t["direction"] for t in items),
            fallback=sum(t["fallbacks"] for t in items),
        )
        if items:
            row.update(
                {
                    k: median(u[k] for u in items)
                    for k in ("wall", "cpu", "Fine", "centers", "K", "reference")
                }
            )
            row.update(
                {k: max(u[k] for u in items) for k in ("ratio_error", "max_cm1")}
            )
            row["walls"] = [v["wall"] for v in items]
        yield row


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=ROOT)
    p.add_argument("--ion", choices=REAGENTS)
    a = p.parse_args()
    for ion in [a.ion] if a.ion else REAGENTS:
        for t in report(a.data, ion):
            print(json.dumps(t, default=encode, allow_nan=False))
