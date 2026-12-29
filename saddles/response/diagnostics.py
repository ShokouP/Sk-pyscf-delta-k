# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Read the archived orbital checks with the standard library alone."""

import argparse, json, math
from pathlib import Path


def read(folder):
    def load(key):
        return json.loads((folder / (key + ".json")).read_bytes())

    cases = load("dense0")["cases"]
    assert len(cases) == 3
    assert {t["case"]["xc"] for t in cases} == {"PBE0", "TPSSh", "M06-2X"}
    assert all(
        t["passed"] and t["minimum"] > 0 and t["case"]["level"] == 0 for t in cases
    )
    identity = max(u["theorem_difference"] for t in cases for u in t["trial"].values())
    assert identity < 1e-10
    for p, upper in [("64", 1e-8), ("32", 5e-5)]:
        value = max(r["difference" + p] for r in cases)
        assert value < upper
        print("FP" + p, "dense", value)
    print("maximum stationary identity error", identity)
    for method in cases[0]["trial"]:
        data = [t["trial"][method] for t in cases]
        z = [max(t[k] for t in data) for k in ["uncorrected", "verified"]]
        failures = [
            r["case"]["xc"]
            for r, t in zip(cases, data, strict=True)
            if t["verified"] > 1e-6
        ]
        print(method, "maxima", *z, "above 1e-6", failures)
        if method == "fp32":
            print(
                "same FP32 action for final evaluation",
                max(t["unverified_fp32"] for t in data),
            )

    checks = load("mfree0")["results"]
    for prec, upper in [("float32", 5e-5), ("float64", 1e-8)]:
        data = [
            t for x in checks for t in x["tests"] if t["settings"]["precision"] == prec
        ]
        assert len(data) == 9 and all(
            t["passed"] and t["settings"]["cache_MB"] <= t["cap"] + 1e-10 for t in data
        )
        z = max(t["maximum"] for t in data)
        y = max(t["repeated"] for t in data)
        assert max(z, y) < upper
        print(prec, "matrix-free", z, "changed batch", y)
    for t in load("signed0")["cases"]:
        nums = []
        for order in ["coulomb", "random", "soft"]:
            w = t["scans"][order]
            first = next((v for v in w["tested"] if v["positive"]), None)
            assert w["first_positive"] == (first["queries"] if first else None)
            if first:
                assert 0 < first["lower"] <= t["target"][0] + 1e-8
            nums.append(w["first_positive"])
        print(t["config"]["xc"], "positive bound", nums)
    for t in load("directions0"):
        assert t["eligible"]
        print(
            t["config"]["key"],
            "first sign count and first tenth",
            sorted({(r["first_index"], r["first_tenth_cm"]) for r in t["replays"]}),
        )
    for t in load("cache0"):
        e = t["carried"]
        assert t["passed"] and e["max_abs"] <= 1e-6 and e["cm_max"] <= 0.1
        assert (
            e["negative"] == e["reference_negative"]
            and t["actual"]["residual"] <= t["goal"]
        )
        assert (
            math.isfinite(t["target_action_error"]) and t["target_action_error"] <= 1e-8
        )
        print(
            t["case"]["xc"],
            "cached",
            t["target_action_error"],
            e["max_abs"],
            e["cm_max"],
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "folder",
        type=Path,
        nargs="?",
        default=Path(__file__).resolve().parent / "results",
    )
    assert __debug__, "Run without -O"
    read(p.parse_args().folder)
