"""Recompute all frequency and isotope-ratio tests for complete pair runs using NumPy."""

from pathlib import Path
from collections import defaultdict
import argparse, json, hashlib
from statistics import median
import numpy as np
from review import read
from isotopes import ROOT, matrix, invert, variants, row, encode
from rates import ratio, partial


def screen(x, refs):
    rec = x["result"]
    case = x["config"]
    route = case["route"]
    assert rec["route"] == route and rec["T"] == case["T"]
    assert rec["wall"] > 0 and rec["cpu"] > 0
    assert rec["fine_calls"] == sum(z["calls"] for z in rec["molecules"])
    n = 0
    point_errors = []
    comparisons = []
    p_result = []
    p_ref = []
    for j, ((c, H0), data, inp) in enumerate(
        zip(refs, rec["molecules"], case["inputs"], strict=True)
    ):
        assert (
            c["model"] == inp["model"]
            and c["xyz"] == inp["xyz"]
            and c["model"]["tag"] == data["tag"]
        )
        cc = data["centre"]
        assert (
            cc["residual"] <= 3e-9
            and cc["gap"] > 0
            and np.max(np.abs(cc["gradient"])) <= 1e-5
        )
        pts = data["points"]
        n += len(pts)
        count = data["calls"]
        assert count == cc["fine_calls"] + sum(p["fine_calls"] for p in pts)
        assert all(p["grad"] <= 3e-9 and p["gap"] > 0 for p in pts)
        is_one = route.endswith("1")
        assert len(pts) == (3 + j) * (1 if is_one else 2)
        raw = np.asarray([p["G"] for p in pts])
        if is_one:
            Y = (raw - cc["gradient"]) / data["h"]
        else:
            Y = (raw[::2] - raw[1::2]) / (2 * data["h"])
        H = invert(inp, np.asarray(data["X"]), Y.reshape(3 + j, -1).T)
        assert np.linalg.norm(H - data["H"]) < 1e-8
        p_result.append(partial(c, H, rec["T"], False, j, False))
        p_ref.append(partial(c, H0, rec["T"], False, j, False))
        for isotope, m in variants(c):
            if isotope not in ("d0", "d3"):
                continue
            a = row(c, H, m)
            b = row(c, H0, m)
            overlap = float(abs((a["mode"] * np.repeat(m, 3)) @ b["mode"]))
            err = float(max(abs(a["cm1"] - b["cm1"])))
            ok = a["negative"] == b["negative"] == j and (
                not j or (a["opposite"] and b["opposite"] and overlap > 0.99)
            )
            point_errors.append(err)
            comparisons.append(bool(ok))
    assert n == rec["displaced"]
    val = ratio(*p_result)["k_H_over_k_D"]
    base = ratio(*p_ref)["k_H_over_k_D"]
    assert abs(val - rec["rate"]["k_H_over_k_D"]) < 1e-9
    error = abs(val - base)
    return dict(
        route=route,
        wall=rec["wall"],
        cpu=rec["cpu"],
        Fine=rec["fine_calls"],
        fallbacks=rec["fallbacks"],
        displaced=n,
        K=val,
        reference=base,
        ratio_error=error,
        max_cm1=max(point_errors),
        centers=sum(p["centre"]["seconds"] for p in rec["molecules"]),
        passed=all(comparisons) and max(point_errors) <= 2.0 and error <= 0.001,
    )


def report(folder, root=ROOT, check_sources=True):
    refs = []
    groups = defaultdict(list)
    files = sorted(folder.glob("*.json"))
    if not files:
        raise ValueError("No pair runs")
    for f in files:
        x = read(f)
        c = x["config"]
        if check_sources:
            base = Path(__file__).resolve().parent
            for name, h in c["meta"]["sources"].items():
                assert (
                    hashlib.sha256(
                        (base / name).read_bytes().replace(b"\r\n", b"\n")
                    ).hexdigest()
                    == h
                ), name
        z = c["methods"]
        r, i = c["round"], c["index"]
        offset = (r // 2 * max(1, len(z) // 3)) % len(z)
        u = z[offset:] + z[:offset]
        assert (
            c["route"] == (u[::-1] if r % 2 else u)[i]
            and f.name == f"{r:02d}-{i:02d}.json"
        )
        assert x["status"] == "ok", x.get("message")
        if not refs:
            refs = [
                matrix(root, t + "-vert-" + c["choice"], "cart")
                for t in ("ch3cl", "fch3cl")
            ]
        groups[c["route"]].append(screen(x, refs))
    total = 1 if folder.name == "pilot" else 3
    assert len(files) == total * 6 and len(groups) == 6
    for k, runs in groups.items():
        assert len(runs) == total
        times = [x["wall"] for x in runs]
        middle = {
            key: median(t[key] for t in runs)
            for key in ["wall", "cpu", "Fine", "K", "reference", "centers", "displaced"]
        }
        worst = {key: max(t[key] for t in runs) for key in ["ratio_error", "max_cm1"]}
        print(
            json.dumps(
                dict(
                    route=k,
                    wall_range=[min(times), max(times)],
                    fallbacks=sum(t["fallbacks"] for t in runs),
                    passed=sum(t["passed"] for t in runs),
                    count=len(runs),
                    **middle,
                    **worst,
                ),
                default=encode,
                allow_nan=False,
            )
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=ROOT)
    p.add_argument("--choice", default="svpd")
    p.add_argument("--panel", choices=["main", "pilot"], default="main")
    a = p.parse_args()
    report(a.data / "pair" / a.choice / a.panel, a.data)
