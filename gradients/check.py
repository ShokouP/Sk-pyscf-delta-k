"""Recompute error tests and median ratios using only the Python standard library."""

from collections import defaultdict
import json, math
from statistics import median, geometric_mean
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CANDIDATE = "response+joint"
CONTROLS = {
    "native",
    "delta",
    "grid",
    "grid+pull",
    "delta+pull",
    "match+pull",
    "restart+pull",
    "ciah+pull",
    "diag+pull",
}


def read(path):
    data = json.loads(path.read_bytes())
    h, ref = data["header"], data["reference"]
    assert h["method"] == "DF" and (h["tol"], h["etol"], h["gtol"]) == (
        1e-6,
        1e-8,
        1e-6,
    )
    assert path.stem == h["code"] + "-" + h["system"]
    assert (
        ref["status"] == "complete"
        and ref["route"] == "ref"
        and ref["grad"] <= 3e-9
        and ref["gap"] > 0
    )
    tags = h["labels"]
    n = len(tags)
    assert len(set(tags)) == n and len(data["runs"]) == h["repeats"] * n
    groups = defaultdict(list)
    for i, t in enumerate(data["runs"]):
        r, j = divmod(i, n)
        k = (r // 2 * max(1, n // 3)) % n
        order = tags[k:] + tags[:k]
        if r % 2:
            order.reverse()
        assert (t["round"], t["index"], t["route"]) == (r, j, order[j])
        assert (
            t["status"] == "complete" and t["wall"] >= t["s"] > 0 and t["process"] > 0
        )
        assert t["fine_calls"] == sum(s.get("fine_calls", 0) for s in t["trace"])
        e = abs(t["E"] - ref["E"])
        assert len(t["G"]) == len(ref["G"]) == len(h["symbols"])
        assert all(len(row) == 3 for a in (t, ref) for row in a["G"])
        diff = [
            abs(x - y)
            for a, b in zip(t["G"], ref["G"], strict=True)
            for x, y in zip(a, b, strict=True)
        ]
        g = max(diff)
        rms = math.sqrt(sum(d * d for d in diff) / len(diff))
        assert (
            e == t["delta_E"]
            and g == t["delta_G"]["max"]
            and math.isclose(rms, t["delta_G"]["rms"], abs_tol=1e-18)
        )
        passed = (
            e <= h["etol"] and g <= h["gtol"] and t["grad"] <= h["tol"] and t["gap"] > 0
        )
        if not r and t["route"].endswith("+joint"):
            a = t["postcheck"]
            ok = (
                a["delta_E"] <= 1e-8
                and a["delta_F"] <= 1e-9
                and a["grad"] <= h["tol"]
                and a["gap"] > 0
            )
            assert ok == a["pass_audit"]
            passed = passed and ok
        assert passed == t["passed"]
        groups[t["route"]].append(t)
    return h, groups


def report():
    if not __debug__:
        raise RuntimeError("Run without -O")
    base = ROOT / "observations"
    bucket = defaultdict(list)
    total = passed = fallback = 0
    print("panel   native/s   best control/s   response/s   ratio   max |dG|")
    for p in sorted(base.glob("*.json")):
        h, g = read(p)
        rows = [v for runs in g.values() for v in runs]
        total += len(rows)
        passed += sum(v["passed"] for v in rows)
        fallback += sum(v["fallback"] is not None for v in rows)
        if h["code"] in ("middle", "tail"):
            continue
        threads = h["threads"]
        assert threads == (4 if h["code"] == "four" else 1)

        def wall(tag):
            return median(t["wall"] for t in g[tag])

        ours = g[CANDIDATE]
        assert all(t["passed"] for t in ours)
        best = min(
            (k for k in g if k in CONTROLS and all(t["passed"] for t in g[k])), key=wall
        )
        s = wall(CANDIDATE)
        ratios = [wall(k) / s for k in ("native", "delta", best)]
        bucket[threads].append((ratios, ours))
        print(
            p.stem,
            f"{wall('native'):.4f}",
            best,
            f"{wall(best):.4f}  {s:.4f}  {ratios[-1]:.3f}  {max(t['delta_G']['max'] for t in ours):.4g}",
        )
    print("all panels", total, "passed", passed, "fallbacks", fallback)
    assert total == 365 and len(bucket[1]) == 8 and len(bucket[4]) == 2
    for n, sample in sorted(bucket.items()):
        a = [t for _, v in sample for t in v]
        ratios = [geometric_mean(x) for x in zip(*(r for r, _ in sample))]
        print(
            "threads",
            n,
            "trials",
            len(a),
            "geomeans vs native, delta, best",
            *[round(x, 6) for x in ratios],
        )
        print(
            "max |dE|, |dG|, orbital residual, min gap",
            max(t["delta_E"] for t in a),
            max(t["delta_G"]["max"] for t in a),
            max(t["grad"] for t in a),
            min(t["gap"] for t in a),
        )


if __name__ == "__main__":
    report()
