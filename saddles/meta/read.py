# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Recompute acceptance, CPU and wall medians using the Python standard library."""

import argparse
import hashlib
import json
import math
from pathlib import Path
from statistics import median, geometric_mean

ROOT = Path(__file__).resolve().parent
CONTROLS = ("native", "native-fast", "grid", "restart", "ciah")
ALL = (*CONTROLS, "long", "history", "split")
LIMITS = {"energy_error": 1e-8, "gradient_error": 1e-6, "residual": 1e-6}


def load(path):
    return json.loads(path.read_bytes())


def check_sources(c):
    for name, expect in c["sources"].items():
        if name not in (
            "bench.py",
            "correction.py",
            "fifth.py",
            "solve.py",
            "study.py",
            "validate.py",
        ):
            raise ValueError("Unknown source")
        assert (
            hashlib.sha256(
                (ROOT / name).read_bytes().replace(b"\r\n", b"\n")
            ).hexdigest()
            == expect
        ), name
    grad = ROOT.parents[1] / "gradients"
    if grad.is_dir():
        for name in ("grid.c", "terminal.py", "linear.py", "routes.py"):
            assert (
                hashlib.sha256(
                    (grad / name).read_bytes().replace(b"\r\n", b"\n")
                ).hexdigest()
                == c["metadata"]["source"][name]
            ), name


def numerical(row, truth):
    d = max(
        abs(x - y)
        for g, h in zip(row["gradient"], truth["gradient"], strict=True)
        for x, y in zip(g, h, strict=True)
    )
    errors = dict(
        energy_error=abs(row["energy"] - truth["energy"]),
        gradient_error=d,
        residual=row["residual"],
    )
    ok = row["gap"] > 0 and all(0 <= errors[k] <= v for k, v in LIMITS.items())
    return dict(passed=ok, **errors)


def sweep(path, rounds=3, check=True):
    ref = load(path / "reference.json")
    c, t = ref["config"], ref["truth"]
    if check:
        check_sources(c)
    assert c["methods"] == list(ALL) and c["limits"] == LIMITS and c["level"] == 3
    assert c["metadata"]["threads"] == 1
    assert t["residual"] <= 3e-9 and t["gap"] > 0
    assert c["key"] == path.parent.name and c["xc"] == path.name
    assert len(c["atoms"]) == len(t["gradient"])
    methods = {m: [] for m in ALL}
    assert len(list(path.glob("??-??-*.json"))) == rounds * len(ALL), path
    for r in range(rounds):
        k = (r * 3) % len(ALL)
        order = ALL[k:] + ALL[:k]
        if r % 2:
            order = order[::-1]
        for i, m in enumerate(order):
            q = load(path / f"{r:02d}-{i:02d}-{m}.json")
            assert q["identity"] == dict(
                method=m, index=i, rep=r, key=c["key"], xc=c["xc"]
            )
            if "row" in q:
                row = q["row"]
                assert row["method"] == m and row["xc"] == c["xc"] and row["level"] == 3
                assert row["n"] == t["n"] and all(
                    math.isfinite(row[x]) and row[x] > 0 for x in ["wall_s", "cpu_s"]
                )
                assert all(len(g) == 3 for g in row["gradient"])
                assert numerical(row, t) == q["checks"]
            else:
                assert q["failure"] and q["checks"]["passed"] is False
            methods[m].append(q)
    stats = {}
    for method, items in methods.items():
        rows = [q["row"] for q in items if "row" in q]
        good = sum(int(q["checks"]["passed"]) for q in items)
        values = {k: [r[k] for r in rows] for k in ("wall_s", "cpu_s")}
        stats[method] = dict(
            passed=good,
            attempted=rounds,
            eligible=good == rounds,
            fallbacks=sum(r["fallback"] is not None for r in rows),
            worst={
                k: max((q["checks"][k] for q in items if "row" in q), default=None)
                for k in LIMITS
            },
            gap_min=min((r["gap"] for r in rows), default=None),
            median={
                k: median(v) if v and good == rounds else None
                for k, v in values.items()
            },
            trials=values,
            corrections=[
                sum(t["stage"] == "update" for t in row["trace"]) for row in rows
            ],
            fused=[sum(t["stage"] == "fused" for t in row["trace"]) for row in rows],
        )
    key = c["key"]
    out = dict(system=key, xc=c["xc"], basis=c["basis"], n=t["n"], methods=stats)
    for clock in ("wall_s", "cpu_s"):
        med = {k: v["median"][clock] for k, v in stats.items() if v["eligible"]}

        def winner(pool):
            allow = [k for k in pool if k in med]
            if not allow or "history" not in med:
                return None
            top = min(allow, key=med.get)
            times = [t for k in allow for t in stats[k]["trials"][clock]]
            return dict(
                method=top,
                t=med[top],
                speed=med[top] / med["history"],
                fastest_over_slowest=min(times)
                / max(stats["history"]["trials"][clock]),
            )

        out[clock] = dict(
            control=winner(CONTROLS),
            alternative=winner([k for k in ALL if k != "history"]),
        )
    return out


def summary(cases):
    allstats = [v for row in cases for v in row["methods"].values()]
    values = [
        row["wall_s"]["control"]["speed"] for row in cases if row["wall_s"]["control"]
    ]
    return dict(
        cases=cases,
        attempted=sum(v["attempted"] for v in allstats),
        passed=sum(v["passed"] for v in allstats),
        fallbacks=sum(v["fallbacks"] for v in allstats),
        speed_cases=len(values),
        geomean=geometric_mean(values) if values else None,
        bounds={
            k: max(v["worst"][k] for v in allstats if v["worst"][k] is not None)
            for k in LIMITS
        },
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use normal Python with assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("runs", nargs="?", type=Path, default=ROOT / "main")
    p.add_argument("--systems", nargs="+", default=["formaldehyde", "uracil", "phno2"])
    p.add_argument("--xc", nargs="+", default=["M06-2X", "TPSSh"])
    p.add_argument("--output", type=Path)
    p.add_argument(
        "--other-source",
        action="store_true",
        help="Skip hash comparison for a local rerun using different code.",
    )
    a = p.parse_args()
    cases = [
        sweep(a.runs / k / f, check=not a.other_source) for k in a.systems for f in a.xc
    ]
    s = summary(cases)
    for row in cases:
        print(row["system"], row["xc"], row["n"], row["wall_s"], flush=True)
        print(
            "wall + CPU",
            [
                (k, *(None if x is None else round(x, 4) for x in v["median"].values()))
                for k, v in row["methods"].items()
            ],
        )
    print({k: v for k, v in s.items() if k != "cases"})
    if a.output:
        with a.output.open("x", encoding="utf8", newline="\n") as f:
            f.write(json.dumps(s, allow_nan=False, sort_keys=True, indent=1) + "\n")
