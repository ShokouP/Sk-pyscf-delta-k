# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Score the frozen predictions. Measurements are inputs to this file only."""

from pathlib import Path
import argparse
import json
import math
from predict import ROOT, predict, checksum

# See literature/bromide.md for the source and definition of each uncertainty.
OBS = {"f": (302, 0.98, 0.02), "cl": (300, 0.77, 0.03)}


def score(root):
    rows = []
    for reagent, (temp, exp, err) in OBS.items():
        stored = json.loads(
            (root / "predictions" / f"prediction-{reagent}.json").read_bytes()
        )
        assert (
            stored["reagent"] == reagent
            and stored["T"] == temp
            and stored["source"] == "packed"
        )
        assert all(checksum(root, key) == h for key, h in stored["sha256"].items())
        y = stored["bromine"]["79"]["k_H_over_k_D"]
        new = predict(root, reagent)["bromine"]["79"]["k_H_over_k_D"]
        assert abs(y - new) < 1.0e-9
        rows.append(
            dict(
                incident=reagent,
                T=temp,
                measured=exp,
                reported_error=err,
                frozen=y,
                delta=y - exp,
                abs_error=abs(y - exp),
                baseline_error=abs(1 - exp),
                within_printed_range=abs(y - exp) <= err,
                direction_matches=(y - 1) * (exp - 1) > 0,
                implied_H_to_D_multiplier=exp / y,
                equivalent_kJ_per_mol=(8.31446261815324e-3 * temp * math.log(y / exp)),
            )
        )
    return dict(
        rows=rows,
        **{
            k + "_mean": sum(r[k] for r in rows) / len(rows)
            for k in ("abs_error", "baseline_error")
        },
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=ROOT)
    print(json.dumps(score(p.parse_args().data), indent=2, allow_nan=False))
