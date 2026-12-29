"""Validate every optimizer evaluation using the archived tight references."""

from pathlib import Path
from statistics import median
import json, struct, hashlib

ROOT = Path(__file__).parent.resolve() / "trajectories"


def peak(G):
    return max(abs(x) for row in G for x in row)


def inspect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    refs = json.loads((ROOT / "refs.json").read_bytes())
    found = set()
    nr = ne = fb = 0
    maxe = maxg = maxfinal = 0.0
    for name in (
        "move-water",
        "move-form-b3",
        "carry-water",
        "carry-form-b3",
        "carry-ammonia",
    ):
        data = json.loads((ROOT / (name + ".json")).read_bytes())
        h = data["header"]
        assert h["threads"] == 1 and h["level"] == 3 and h["stop"] == 3e-5
        assert h["repeats"] == 3 and len(data["runs"]) == 18
        times = {m: [] for m in h["methods"]}
        assert len(times) == 6
        for k, r in enumerate(data["runs"]):
            nr += 1
            rep, j = divmod(k, 6)
            i = (rep // 2) * 2
            s = h["methods"][i:] + h["methods"][:i]
            if rep % 2:
                s.reverse()
            assert (r["round"], r["order"], r["method"]) == (rep, j, s[j])
            assert r["success"] and r["status"] == "complete"
            assert (
                r["wall"] >= sum(z["elapsed"] for z in r["records"]) - 1e-6
                and r["process"] > 0
            )
            assert (
                len(r["records"]) == r["nfev"] and r["records"][0]["point"] == h["x0"]
            )
            times[s[j]].append(r["wall"])
            for z in r["records"]:
                ne += 1
                fb += z["fallback"] is not None
                sha = hashlib.sha256(
                    b"".join(struct.pack("<ddd", *pt) for pt in z["point"])
                ).hexdigest()
                assert sha == z["key"]
                found.add(sha)
                a = refs[sha]
                assert a["model"] == [h[t] for t in ["symbols", "xc", "basis", "level"]]
                assert (
                    a["grad"] <= 3e-9
                    and a["gap"] > 0
                    and a["status"] == "complete"
                    and a["route"] == "ref"
                )
                assert z["grad"] <= 1e-6 and z["gap"] > 0
                assert z["fine_calls"] == sum(
                    t.get("fine_calls", 0) for t in z["trace"]
                )
                assert len(z["point"]) == len(z["G"]) == len(h["symbols"])
                assert all(len(row) == 3 for row in z["G"])
                de = abs(a["E"] - z["E"])
                dg = max(
                    abs(x - y)
                    for A, B in zip(a["G"], z["G"], strict=True)
                    for x, y in zip(A, B, strict=True)
                )
                assert de <= 1e-8 and dg <= 1e-6
                maxe = max(maxe, de)
                maxg = max(maxg, dg)
            final = r["records"][r["index"]]
            assert peak(final["G"]) == r["stop_g"] <= h["stop"]
            check = peak(refs[final["key"]]["G"])
            assert check <= h["stop"]
            maxfinal = max(maxfinal, check)
        print(name, *(f"{m} {median(t):.4f}" for m, t in times.items()))
    assert found == set(refs) and (nr, ne, len(found)) == (90, 810, 180)
    print(
        nr,
        "trajectories",
        ne,
        "evaluations",
        len(found),
        "distinct references",
        fb,
        "fallbacks",
    )
    print("max |dE|, |dG|, final reference |G|", maxe, maxg, maxfinal)


if __name__ == "__main__":
    inspect()
