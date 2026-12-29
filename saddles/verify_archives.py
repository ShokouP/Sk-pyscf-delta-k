# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Read all 39-coordinate examples back and check two roundings on the near-tie.
The rational checks freeze the actual binary64 *decoded* matrices.
"""

import argparse
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path

import numpy as np
import codec
import directional
from audit import side, window
from audit.inputs import remove_translations
from certify import serialized


def freeze(c, H):
    K = remove_translations([[Q.from_float(float(y)) for y in x] for x in H])
    return dict(
        symbols=c["model"]["symbols"],
        mass=list(map(str, c["model"]["mass"])),
        xyz=[list(map(str, r)) for r in c["xyz"]],
        upper=[str(v) for i, r in enumerate(K) for v in r[i:]],
    )


def exact(rec, matrices, storage, dest, replay):
    path = (dest or replay) / (storage + ".json")
    obs = dict(
        neutral=freeze(rec["centers"][0], matrices[0]),
        ts=freeze(rec["centers"][1], matrices[1]),
        temperature=str(rec["T"]),
        method="decoded_" + storage,
        archive_sha256=hashlib.sha256(serialized(rec).encode()).hexdigest(),
    )
    if replay:
        prev = json.loads(path.read_bytes())
        snapshot = prev["model"]
        # A BLAS implementation may give different low bits on decoding.
        # Certify the archived matrix, and separately check the live reconstruction.
        for name in ("neutral", "ts"):
            x, y = obs[name]["upper"], snapshot[name]["upper"]
            assert len(x) == len(y)
            diff = max(abs(Q(a) - Q(b)) for a, b in zip(x, y, strict=True))
            assert diff < Q(1, 10**12)
            print(name, "max entry drift", float(diff))
            obs[name]["upper"] = y
        assert snapshot == obs
    out = side.analyze(obs, 48)
    band = window.window(out)
    result = dict(model=obs, result=out, window=band)
    assert band["monotone"] == -1
    if storage == "half2":
        assert out["side"] == "above_one" and band["side"] == "above_one"
    elif storage == "half":
        assert out["side"] == "below_one"
    if replay:
        for d in (result, prev):
            for name in ("neutral", "ts"):
                for iso in ("H", "D"):
                    d["result"][name][iso].pop("inertia_evaluations")
        assert serialized(prev) == serialized(result)
    else:
        path.parent.mkdir(exist_ok=True, parents=True)
        with path.open("x", encoding="utf8", newline="\n") as f:
            f.write(serialized(result))
    print(storage, "302 K", out["k_H_over_k_D"], "299-305 K", band["range"])


def verify(folder, dest, replay):
    count = 0
    for case in codec.CASES:
        inputs, T = codec.load(folder, case, "pbe0")
        for obs in codec.analyze(inputs, T):
            kind = obs["storage"]
            fn = folder / "archives" / f"{case}-pbe0-{kind}.json"
            old = json.loads(fn.read_bytes())
            new = codec.archive(inputs, T, obs)
            assert old["centers"] == new["centers"] and old["T"] == T
            assert old["code"] == new["code"] and obs["valid"]
            # Require identical FP16 payloads. Higher-precision payloads may
            # differ by roundoff between platforms, so also compare readouts.
            if kind.startswith("half"):
                assert new == old
            got = codec.parse_record(old)
            exact_value = got["k_H_over_k_D"]
            assert abs(exact_value - obs["base"] - obs["delta"]) < 1e-10
            assert len(bytes.fromhex(old["payload"])) == obs["bytes"]
            count += 1
            decoded = codec.unpack(
                old["centers"], bytes.fromhex(old["payload"]), old["code"]
            )
            if kind == "double":
                for (c, H), K in zip(inputs, decoded, strict=True):
                    m = dict(codec.variants(c))
                    for name in ("d0", "d3"):
                        W = codec.basis(np.array(c["xyz"]), m[name])[1]
                        assert np.linalg.norm(W.T @ (K - H) @ W) < 1.0e-10
            if not kind.startswith("half"):
                continue
            data = [(c, H, K) for (c, H), K in zip(inputs, decoded, strict=True)]
            estimate = directional.evaluate(data, T, 0)
            assert abs(estimate["actual"] - exact_value) < 1e-11
            print(
                case,
                kind,
                obs["max_cm1"],
                obs["delta"],
                estimate["absolute_limit"],
                estimate["same_side"],
            )
            if kind == "half2":
                assert obs["passed"] and estimate["same_side"]
                assert estimate["absolute_limit"] < 0.001
            if case == "fbr" and (dest or replay):
                exact(old, decoded, kind, dest, replay)
    assert count == 12
    print("Archives checked", count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=codec.ROOT)
    g = p.add_mutually_exclusive_group()
    g.add_argument("--save", type=Path)
    g.add_argument("--check", type=Path)
    a = p.parse_args()
    verify(a.data, a.save, a.check)
