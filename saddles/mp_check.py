# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Read MP2 gradients, reconstruct with the orbit pseudoinverse and check isotope ratios."""

import argparse
import json
from pathlib import Path
import numpy as np
from isotopes import invert, encode
from review import read, cart
from rates import partial, ratio
from predict import modes

ROOT = Path(__file__).resolve().parent / "controls"
BRANCHES = {
    "fcl": ("ch3cl", "fch3cl", 302),
    "fbr": ("ch3br", "fch3br", 302),
    "clbr": ("ch3br", "clch3br", 300),
}


def load(root, tag, kind):
    c = read(root / "centres" / (tag + ".json"))
    a = read(root / kind / (tag + ".json"))
    d = c["model"]
    assert c["stationary"] and c["solution"]["maxG"] <= 1e-5
    assert c["solution"]["gap"] > 0 and c["solution"]["residual"] <= 3e-9
    assert d["tag"] == a["tag"] == tag and d["method"] == "MP2"
    assert c["xyz"] == a["xyz"] and a["step"] == 0.003
    assert all(p["residual"] <= 3e-9 and p["gap"] > 0 for p in a["log"])
    if kind == "cart":
        return c, cart(c, a)
    assert (
        kind == "packed" and a["q"] == 3 - d["charge"] and len(a["log"]) == 2 * a["q"]
    )
    X = np.array(a["X"])
    Y = (np.asarray(a["plus"]) - a["minus"]).reshape(a["q"], -1).T / (2 * a["step"])
    H = invert(c, X, Y)
    assert np.linalg.norm(H - a["K"]) < 1e-9
    return c, H


def measure(root, method, case, kind):
    r, s, T = BRANCHES[case]
    inputs = [load(root, t + "-mp2-" + method, kind) for t in (r, s)]
    data = [partial(c, H, T, False, j) for j, (c, H) in enumerate(inputs)]
    checks = [modes(c, H, j) for j, (c, H) in enumerate(inputs)]

    def distances(c):
        x = np.asarray(c["xyz"])
        return np.linalg.norm(x[4:] - x[0], axis=1) * 0.52917721092

    result = dict(
        model=method,
        case=case,
        kind=kind,
        T=T,
        rate=ratio(*data),
        rot_D_over_H=float(np.exp(-data[0]["log"][1])),
        axial_A=distances(inputs[1][0]),
        R_TS_A=sum(distances(inputs[1][0])),
        modes=checks,
    )
    if T != 300:
        result["at300"] = ratio(
            *[partial(c, H, 300, False, j) for j, (c, H) in enumerate(inputs)]
        )
    return result


def compare(root, method, case):
    a, b = [measure(root, method, case, key) for key in ("packed", "cart")]
    err = max(
        np.max(abs(x[k]["cm1"] - y[k]["cm1"]))
        for x, y in zip(a["modes"], b["modes"], strict=True)
        for k in x
    )
    delta = a["rate"]["k_H_over_k_D"] - b["rate"]["k_H_over_k_D"]
    return dict(
        model=method,
        case=case,
        max_cm1=err,
        delta=delta,
        passed=bool(err <= 2 and abs(delta) <= 0.001),
        strict=bool(err <= 0.05 and abs(delta) <= 0.001),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=ROOT)
    p.add_argument("--model", choices=["5d", "6d", "svpd"], default="6d")
    p.add_argument("--case", choices=BRANCHES, default="fcl")
    p.add_argument("--kind", choices=["packed", "cart", "compare"], default="packed")
    p.add_argument("--json", action="store_true")
    a = p.parse_args()
    if a.kind == "compare":
        print(
            json.dumps(
                compare(a.data, a.model, a.case), default=encode, allow_nan=False
            )
        )
    else:
        v = measure(a.data, a.model, a.case, a.kind)
        if a.json:
            print(json.dumps(v, default=encode, allow_nan=False))
        else:
            print(
                a.model,
                a.case,
                a.kind,
                "T",
                v["T"],
                "ratio",
                v["rate"]["k_H_over_k_D"],
                "ratio(300)",
                v.get("at300", v["rate"])["k_H_over_k_D"],
                "R_TS",
                v["R_TS_A"],
                "rot",
                v["rot_D_over_H"],
                "imaginary",
                v["modes"][1]["d0"]["cm1"][0],
                "factors",
                {k: float(t) for k, t in v["rate"]["factors"].items()},
            )
