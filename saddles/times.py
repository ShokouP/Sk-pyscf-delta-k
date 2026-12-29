"""Recheck archived cold-start frequency steps against the full stencils.
This audit only needs the standard library and NumPy.
"""

from pathlib import Path
from statistics import median
from collections import defaultdict
import argparse, hashlib
import numpy as np
from review import read, basis, cart, spectrum, delta, freq, ROOT


def digest(f):
    return hashlib.sha256(f.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def verify(path, c, raw, files):
    d = read(path)
    inputs = d["inputs"]
    name = inputs["tag"]
    assert inputs["xyz"] == c["xyz"] and inputs["meta"]["threads"] == 1
    assert inputs["panel"] == path.parent.name and name == path.parent.parent.name
    for k, v in inputs["meta"]["sources"].items():
        assert files[k] == v, k
    tags = inputs["methods"]
    n = len(tags)
    r, i = d["round"], d["index"]
    assert path.name == f"{r:02d}-{i:02d}.json"
    j = (r // 2 * max(1, n // 3)) % n
    order = tags[j:] + tags[:j]
    z = order[::-1] if r % 2 else order
    route = d["route"]
    assert route == z[i] and d["status"] == "ok"
    u = d["run"]
    assert u["route"] == route and u["wall"] > 0 and u["cpu"] > 0
    assert len(u["points"]) == u["displaced"]
    analytic = route == "analytic"
    assert u["displaced"] == (0 if analytic else u["q"] * (1 if ":" in route else 2))
    assert u["fallbacks"] == sum(s["fallback"] is not None for s in u["points"])
    assert u["fine_calls"] == u["centre"]["fine_calls"] + sum(
        p["fine_calls"] for p in u["points"]
    )
    assert u["centre"]["residual"] <= 3e-9 and u["centre"]["gap"] > 0
    assert all(p["grad"] <= 3e-9 and p["gap"] > 0 for p in u["points"])
    xyz = np.array(c["xyz"])
    U, W = basis(xyz, c["model"]["mass"])
    H0 = cart(c, raw)
    ref = spectrum(H0, W)
    H = np.array(u["Hhat"])
    actual = spectrum(H, W)
    assert np.max(abs(freq(actual) - u["spec"]["freq"])) < 1e-6
    if not analytic:
        # Recompute mixed products from each logged pair of nuclear gradients.
        matched = read(path.parents[3] / "probes" / f"{name}.json")
        X = np.array(matched["X"])
        rows = u["points"]
        step = u["h"]
        a = np.array([z["G"] for z in rows])
        if ":" in route:
            Y = (a - u["centre"]["gradient"]) / step
        else:
            Y = (a[::2] - a[1::2]) / (2 * step)
        from review import maps

        gr = list(maps(c, read(path.parents[3] / "grid" / f"{name}.json")))
        A = np.hstack([U.T @ o @ X for o in gr])
        B = np.hstack([U.T @ o @ Y.reshape(len(Y), -1).T for o in gr])
        K = np.linalg.lstsq(A.T, B.T, rcond=1e-10)[0]
        assert np.linalg.norm(H - U @ ((K + K.T) / 2) @ U.T) < 2e-8
    err = delta(actual, ref)
    cos = abs(actual[1][:, 0] @ ref[1][:, 0])
    assert (
        abs(err - d["comparison"]["max_cm1"]) < 1e-6
        and abs(cos - d["comparison"]["overlap"]) < 1e-9
    )
    test = (
        sum(actual[0] < 0) == 1
        and err <= 2
        and cos > 0.99
        and np.max(abs(np.array(u["centre"]["gradient"]))) <= 1e-5
    )
    assert bool(test) == d["comparison"]["passed"]
    return (
        u["wall"],
        u["cpu"],
        err,
        u["fine_calls"],
        u["fallbacks"],
        test,
        u["centre"]["seconds"],
    )


def report(root, include_pilot):
    source = Path(__file__).resolve().parent
    files = {f.name: digest(f) for f in source.glob("*.py")}
    count = 0
    for group in sorted((root / "timing").glob("*/*")):
        if not group.is_dir():
            continue
        tag = group.parent.name
        c = read(root / "centres" / f"{tag}.json")
        raw = read(root / "cart" / f"{tag}.json")
        by = defaultdict(list)
        for f in sorted(group.glob("*.json")):
            result = verify(f, c, raw, files)
            by[read(f)["route"]].append(result)
            count += 1
        pilot = group.name == "pilot"
        assert set(by) == set(read(group / "00-00.json")["inputs"]["methods"])
        assert all(len(t) == (1 if pilot else 3) for t in by.values())
        if pilot and not include_pilot:
            continue
        print(
            tag,
            group.name,
            "wall [range], CPU, center, max cm-1, Fock calls, fallbacks, passed",
        )
        for name, cols in by.items():
            t, cpu, err, n, fb, ok, start = zip(*cols, strict=True)
            print(
                f"{name:16s} {median(t):6.3f} [{min(t):6.3f},{max(t):6.3f}] {median(cpu):6.3f} {median(start):6.3f} {max(err):.6f} {median(n)} {sum(fb)} {sum(ok)}/{len(ok)}"
            )
    if not count:
        raise ValueError("No completed timing records")
    print(count, "frequency evaluations checked, pilots included")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=ROOT)
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    report(args.data, args.pilot)
