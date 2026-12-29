# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Fixed CH3Br protocol. NumPy only. The prediction path never reads Cartesian stencils."""

import argparse
import copy
import hashlib
import json
from pathlib import Path
import numpy as np
from isotopes import ROOT, operators, variants, row, matrix, encode
from rates import partial, ratio

REAGENTS = {"f": 302, "cl": 300}
BR = {79: 78.9183376, 81: 80.9162897}


def tags(reagent):
    return ("ch3br-vert-svpd", reagent + "ch3br-vert-svpd")


def checksum(root, path):
    return hashlib.sha256(
        (root / path).read_bytes().replace(b"\r\n", b"\n")
    ).hexdigest()


def modes(c, K, j):
    rows = {}
    sym = sum(operators(c)) / 6
    for name, mass in variants(c):
        a = row(c, K, mass)
        if a["negative"] != j:
            raise ArithmeticError((name, "inertia"))
        obs = dict(cm1=a["cm1"], negative=a["negative"])
        if j:
            v = a["mode"]
            weight = np.repeat(mass, 3)
            alpha = np.sqrt((sym @ v * weight) @ (sym @ v) / (v * weight @ v))
            if not a["opposite"] or alpha < 0.99:
                raise ArithmeticError((name, "substitution", alpha))
            obs.update(
                symmetric_overlap=alpha,
                opposite=a["opposite"],
                bond_slopes=a["bond_slopes"],
            )
        rows[name] = obs
    return rows


def load_pair(root, reagent, source):
    obs = []
    paths = {}
    for j, t in enumerate(tags(reagent)):
        c, K = matrix(root, t, source)
        d = c["model"]
        expected = ["C", "H", "H", "H"] + ([reagent.capitalize()] if j else []) + ["Br"]
        assert (
            d["symbols"] == expected
            and d["charge"] == -j
            and d["orientation"] == "vert"
            and d["xc"] == "PBE0"
            and d["basis"] == "def2-svpd"
            and d["level"] == 3
            and c["solution"]["residual"] <= 3e-9
            and c["solution"]["gap"] > 0
        )
        for folder in ("centres", source):
            key = f"{folder}/{t}.json"
            paths[key] = checksum(root, key)
        raw = json.loads((root / key).read_bytes())
        assert raw["step"] == 0.003 and raw["xyz"] == c["xyz"]
        if source == "packed":
            assert raw["q"] == 3 + j
        else:
            assert len(raw["log"]) == 2 * len(K)
        assert all(p["gap"] > 0 and p["residual"] <= 3e-9 for p in raw["log"])
        obs.append((c, K))
    return obs, paths


def result(inputs, T, isotope):
    data = []
    for j, (original, K) in enumerate(inputs):
        c = copy.deepcopy(original)
        c["model"]["mass"][-1] = BR[isotope]
        data.append((partial(c, K, T, False, j), modes(c, K, j)))
    return dict(**ratio(*[a[0] for a in data]), modes=[a[1] for a in data])


def predict(root, reagent, source="packed"):
    inputs, sha = load_pair(root, reagent, source)
    T = REAGENTS[reagent]
    return dict(
        reagent=reagent,
        T=T,
        source=source,
        sha256=sha,
        bromine={str(m): result(inputs, T, m) for m in BR},
    )


def compare(root, reagent):
    p = predict(root, reagent)
    r = predict(root, reagent, "cart")
    out = {}
    for iso in p["bromine"]:
        a, b = [d["bromine"][iso] for d in (p, r)]
        err = a["k_H_over_k_D"] - b["k_H_over_k_D"]
        max_err = max(
            np.max(np.abs(x[key]["cm1"] - y[key]["cm1"]))
            for x, y in zip(a["modes"], b["modes"], strict=True)
            for key in x
        )
        out[iso] = dict(
            cart=b["k_H_over_k_D"],
            packed=a["k_H_over_k_D"],
            delta=err,
            max_cm1=max_err,
            passed=max_err <= 2 and abs(err) <= 0.001,
            strict=max_err <= 0.05 and abs(err) <= 0.001,
        )
    return dict(
        reagent=reagent, T=p["T"], checks=out, sha256={**p["sha256"], **r["sha256"]}
    )


def main():
    if not __debug__:
        raise RuntimeError("Use Python without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=ROOT)
    parser.add_argument("--compare", action="store_true")
    parser.add_argument("--save", type=Path)
    a = parser.parse_args()
    if a.save:
        a.save.mkdir(parents=True, exist_ok=True)
    for ion in REAGENTS:
        y = compare(a.data, ion) if a.compare else predict(a.data, ion)
        rec = json.dumps(y, default=encode, allow_nan=False, sort_keys=True)
        if a.save:
            name = ("comparison-" if a.compare else "prediction-") + ion + ".json"
            with (a.save / name).open("x", encoding="utf8", newline="\n") as fp:
                fp.write(rec + "\n")
        if a.compare:
            print(rec, flush=True)
        else:
            for iso, u in y["bromine"].items():
                print(
                    ion,
                    y["T"],
                    iso,
                    u["k_H_over_k_D"],
                    u["modes"][1]["d0"]["cm1"][0],
                    u["modes"][1]["d3"]["cm1"][0],
                    flush=True,
                )


if __name__ == "__main__":
    main()
