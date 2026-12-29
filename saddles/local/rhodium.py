# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Carbon isotope responses from the four public DYKAT Hessians.
Geometry and atomic numbers come from a pinned Gaussian frequency archive.
Only the archived force constants and physical quantities are consumed.
"""

import argparse
from pathlib import Path
import hashlib
import math
import json
import urllib.request
import numpy as np
from oxygen import UPSTREAM, CM, C2, reference, direct
from paired import Family, bound, span
from panel import pack


SOURCE = (
    "https://raw.githubusercontent.com/patonlab/Kinisot/"
    + UPSTREAM
    + "/benchmarks/dykat_allyl_arylation/"
)
FILES = {
    "s3_reactant_complex": "e8640a92b6e1a8c0235dc7441160ef7a5bb5b18d66281e32a301ba23f49e5280",
    "s3_anti_oa_ts": "1d433442804ba2a08219e4b5c4b26ff47f352d14255823fef9a32f119415e475",
    "r3_reactant_complex": "9c132399f9b5cdce2a3c74c25d6adfcc2c9089db740dcbea5dfb5cfd4d57efd2",
    "r3_anti_oa_ts": "0513c262c797553fa745a21d304d8f1352e48c8d2614162eb4b91a3973c1fdb0",
}
MASS = {
    "Cl": 34.968852690,
    "Rh": 102.905494100,
    "N": 14.003074004,
    "C": 12.0,
    "H": 1.007825032,
    "O": 15.994914619,
    "P": 30.973761998,
}
SITES = {"C1": 118, "C2": 117, "C3": 122, "C4": 121, "C5": 120, "C6": 119}
TARGETS = [k for k in SITES if k != "C5"]
B = CM * C2 / 313.15
RATIO = 3.3


def verify(key, blob):
    if hashlib.sha256(blob).hexdigest() != FILES[key]:
        raise ValueError("Unexpected source for " + key)


def fetch(directory):
    directory.mkdir(parents=True, exist_ok=True)
    for key in FILES:
        f = directory / (key + ".log")
        if f.exists():
            verify(key, f.read_bytes())
            continue
        with urllib.request.urlopen(SOURCE + f.name, timeout=80) as req:
            blob = req.read(3000001)
        verify(key, blob)
        with f.open("xb") as stream:
            stream.write(blob)


def read(directory, key):
    blob = (directory / (key + ".log")).read_bytes()
    verify(key, blob)
    s = blob.decode("latin-1")
    assert s.count("1\\1\\") == 1 and s.count("Normal termination") == 1
    arch = s.split("1\\1\\")[-1].split("\\@")[0]
    blocks = "".join(v.strip() for v in arch.splitlines()).split("\\\\")
    atoms = [a.split(",") for a in blocks[3].split("\\")[1:]]
    xyz = np.array([a[-3:] for a in atoms], float)
    symbols = [a[0] for a in atoms]
    m = np.array([MASS[t] for t in symbols])
    n = len(m)
    assert n == 132 and all(symbols[i - 1] == "C" for i in SITES.values())
    # Hessian in hartree/bohr^2, geometry in angstrom. A common change in
    # position units leaves the six-dimensional rigid span invariant.
    d = 3 * n
    vals = np.asarray(blocks[5].split(","), float)
    assert len(vals) == d * (d + 1) // 2 and np.isfinite(vals).all()
    K = np.zeros((d, d))
    K[np.tril_indices(d)] = vals
    K = K + np.tril(K, -1).T
    labels = {"light": m}
    for name, site in SITES.items():
        p = m.copy()
        p[site - 1] = 13.003354835
        labels[name] = p
    printed = np.array(
        [
            float(z)
            for line in s.split("Frequencies --")[1:]
            for z in line.splitlines()[0].split()
        ]
    )
    assert printed.size == d - 6
    return K, xyz, m, labels, printed


def bell(x, b=B):
    z = b * math.sqrt(-x) / 2
    assert 0 < z < np.pi
    return math.log(z / math.sin(z))


def full(directory, key):
    A, x, m, labels, printed = read(directory, key)
    saddle = key.endswith("_ts")
    obs = {}
    for projected in [True, False]:
        logs = {}
        diag = {}
        for name, p in labels.items():
            if projected:
                e = reference(A, x, p, saddle)
            else:
                inv = 1 / np.sqrt(np.repeat(p, 3))
                w = np.linalg.eigvalsh(A * inv[:, None] * inv[None, :])
                e = np.r_[w[: int(saddle)], w[6 + int(saddle) :]]
                if name == "light":
                    t = w[int(saddle) : 6 + int(saddle)]
                    diag["removed_cm1"] = CM * np.sign(t) * np.sqrt(abs(t))
            assert sum(e < 0) == int(saddle)
            if name == "light":
                r = e
                f = CM * np.sign(r) * np.sqrt(abs(r))
                diag.update(
                    low_cm1=f[:4], max_difference_from_printed=max(abs(f - printed))
                )
            else:
                v = direct(r, e, B)
                z = v + (bell(e[0]) - bell(r[0]) if saddle else 0.0)
                logs[name] = np.array([v, z])
        obs["projected" if projected else "ordered"] = dict(logs=logs, diagnostic=diag)
    return obs


def interval_divide(x, y):
    return x / y[::-1]


def combine(data, ratio=RATIO):
    # All channels normalized from absolute light/heavy rates before C5.
    absolute = {}
    for key in ("s3", "r3"):
        a, d = data[key + "_reactant_complex"], data[key + "_anti_oa_ts"]
        absolute[key] = {
            s: np.exp(np.array(a[s]) - np.array(d[s])[::-1]) for s in SITES
        }
    pooled = {
        s: (1 + ratio) / (ratio / absolute["s3"][s] + 1 / absolute["r3"][s])
        for s in SITES
    }
    relative = {
        k: {s: interval_divide(v[s], v["C5"]) for s in TARGETS}
        for k, v in absolute.items()
    }
    obs = {s: interval_divide(pooled[s], pooled["C5"]) for s in TARGETS}
    return dict(absolute=absolute, relative=relative, combined=obs)


def pooled(obs, variant, index, ratio=RATIO):
    logs = {
        k: {s: np.array([v[index]] * 2) for s, v in row[variant]["logs"].items()}
        for k, row in obs.items()
    }
    return combine(logs, ratio)


def generate(directory, key, limit=4e-5, simple=False):
    A, x, m, labels, printed = read(directory, key)
    saddle = key.endswith("_ts")
    counts = []

    def action(w):
        counts.append(w.shape[1])
        return A @ w

    family = Family(action, x, m, labels, np.array(list(SITES.values())) - 1)
    steps = []
    block = family.seed

    def add_block():
        nonlocal block
        j = family.V.shape[1]
        if not family.add(family.Y @ (family.V.T @ block)):
            raise ArithmeticError("Invariant trial space")
        block = family.V[:, j:]

    while True:
        t = family.states(saddle, not simple)
        step = dict(queries=family.calls, eig=[a["e"][0] for a in t.values()])
        steps.append(step)
        if saddle and any(a["root"] is None for a in t.values()):
            if family.V.shape[1] <= family.seed.shape[1] * 2:
                add_block()
            else:
                candidates = max(t.values(), key=lambda a: a["e"][0])
                if not family.add(candidates["res"][:, None]):
                    raise ArithmeticError("Unseen negative root")
            continue
        if saddle:

            def error(a):
                v = a["root"]
                return 0.5 * math.log(v[1] / v[0])

            worst = max(t.values(), key=error)
            e = error(t["light"]) + max(error(t[a]) for a in SITES)
            step["root_gap"] = e
            if e > limit * 0.84 or worst["root"][1] >= (2 * np.pi / B) ** 2:
                if not family.add(worst["res"][:, None]):
                    raise ArithmeticError("Stalled negative root")
                continue
        bounds = {s: bound(t["light"], t[s], B, True) for s in SITES}
        step["width"] = max(span(v["log_rho"]) for v in bounds.values())
        if step["width"] <= limit:
            break
        add_block()
    assert sum(counts) == family.calls and family.calls == family.V.shape[1] + 6
    assert np.linalg.norm(family.V.T @ family.V - np.eye(family.calls - 6)) < 1e-8
    return dict(
        queries=sum(counts),
        dimension=x.size,
        steps=steps,
        counts=counts,
        roots={k: a["root"] for k, a in t.items()},
        logs={k: v["log_rho"] for k, v in bounds.items()},
        direct={k: bound(t["light"], t[k], B)["log_rho"] for k in SITES},
        details=bounds,
    )


def report(directory, limit=4e-5, simple=False):
    targets = {}
    for key in FILES:
        v = generate(directory, key, limit, simple)
        print(key, v["queries"], v["steps"][-1]["width"], flush=True)
        targets[key] = v
    est = combine({k: v["logs"] for k, v in targets.items()})
    plain = combine({k: v["direct"] for k, v in targets.items()})
    obs = {k: full(directory, k) for k in FILES}
    base = pooled(obs, "projected", 1)
    ref = pooled(obs, "ordered", 1)
    raw = pooled(obs, "projected", 0)
    for key in FILES:
        for iso in SITES:
            for field, j in [("logs", 1), ("direct", 0)]:
                a, b = targets[key][field][iso]
                y = obs[key]["projected"]["logs"][iso][j]
                if not a - 5e-10 <= y <= b + 5e-10:
                    raise ArithmeticError(("species", key, iso, field, a, y, b))
    for iso, (l, h) in est["combined"].items():
        v = base["combined"][iso][0]
        w = ref["combined"][iso][0]
        print(
            iso,
            "range",
            float(l),
            float(h),
            "projected",
            float(v),
            "ordered",
            float(w),
            "mid error",
            float((l + h) / 2 - v),
        )
        assert l - 5e-10 <= v <= h + 5e-10
        lo, hi = plain["combined"][iso]
        assert lo - 5e-10 <= raw["combined"][iso][0] <= hi + 5e-10
    return dict(
        sources=FILES,
        limit=limit,
        simple=simple,
        ratio=RATIO,
        matrices=targets,
        estimates=est,
        reference=base,
        ordered=ref,
        uncorrected=raw,
        uncorrected_intervals=plain,
        full=obs,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--save", type=Path)
    p.add_argument("--simple", action="store_true")
    p.add_argument("--limit", type=float, default=4e-5)
    a = p.parse_args()
    if a.fetch:
        fetch(a.data)
    res = report(a.data, a.limit, a.simple)
    if a.save:
        a.save.parent.mkdir(parents=True, exist_ok=True)
        with a.save.open("x", encoding="utf8", newline="\n") as f:
            f.write(
                json.dumps(res, default=pack, sort_keys=True, allow_nan=False) + "\n"
            )
