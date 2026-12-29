# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Check the archived frozen-core controls without an electronic structure engine."""

import argparse
from pathlib import Path
import json
import hashlib
from mp_check import measure, compare, BRANCHES

SOURCE = Path(__file__).resolve().parent
FROZEN = {"H": 0, "C": 1, "F": 1, "Cl": 5, "Br": 14}


def digests(root, meta):
    for group, folder in (("sources", root), ("gradients", root.parent / "gradients")):
        if group == "gradients" and not folder.exists():
            # Local siblings can have a different installation layout.
            continue
        for k, digest in meta[group].items():
            if Path(k).name != k:
                raise ValueError("Unexpected source name")
            if (
                hashlib.sha256(
                    (folder / k).read_bytes().replace(b"\r\n", b"\n")
                ).hexdigest()
                != digest
            ):
                raise ArithmeticError("source mismatch: " + k)


def audit(root, strict):
    tags = [f"{key}-mp2-6d" for key in ("ch3cl", "fch3cl")]
    if strict:
        tags.extend([f"{key}-mp2-5d" for key in ("ch3cl", "fch3cl")])
        tags.extend(
            f"{key}-mp2-svpd"
            for key in ("ch3cl", "fch3cl", "ch3br", "fch3br", "clch3br")
        )
    points = []
    centers = []
    for tag in tags:
        kinds = ["centres", "packed"]
        if strict and tag.endswith("-6d"):
            kinds.append("cart")
        for k in kinds:
            v = json.loads((root / k / (tag + ".json")).read_bytes())
            digests(SOURCE, v["meta"])
            if k == "centres":
                c = v
                m = c["model"]
                assert c["stationary"] and m["method"] == "MP2"
                assert m["tag"] == tag and m["frozen"] == sum(
                    FROZEN[t] for t in m["symbols"]
                )
                assert bool(m["cartesian_d"]) == tag.endswith("-6d")
                assert m["basis"].lower() == (
                    "def2-svpd" if tag.endswith("-svpd") else "6-31++g**"
                )
                center = v["solution"]
                assert center["maxG"] <= 1e-5
                centers.append(center)
            else:
                assert v["xyz"] == c["xyz"] and v["symbols"] == c["model"]["symbols"]
                assert v["step"] == 0.003
                n = 3 * len(v["symbols"]) if k == "cart" else 3 - c["model"]["charge"]
                assert len(v["log"]) == 2 * n
                points.extend(v["log"])
    recs = centers + points
    assert all(r["residual"] <= 3e-9 and r["gap"] > 0 for r in recs)
    row = dict(
        centers=len(centers),
        displaced=len(points),
        maxG=max(c["maxG"] for c in centers),
        max_RHF=max(r["residual"] for r in recs),
        min_gap=min(r["gap"] for r in recs),
        restarts=sum(r["restarted"] for r in recs),
    )
    if strict:
        response = [r["response"] for r in recs]
        assert all(r["status"] == 0 and r["preconditioned"] < 1e-10 for r in response)
        row.update(
            preconditioned=max(r["preconditioned"] for r in response),
            unscaled=max(r["unscaled"] for r in response),
        )
    print("tight response" if strict else "default response", row)
    tests = [("6d", "fcl", "packed")]
    if strict:
        tests += [("6d", "fcl", "cart"), ("5d", "fcl", "packed")]
        tests.extend(("svpd", case, "packed") for case in BRANCHES)
        comp = compare(root, "6d", "fcl")
        print("Cartesian comparison", comp)
        assert comp["strict"]
    for model, case, kind in tests:
        r = measure(root, model, case, kind)
        print(
            model,
            case,
            kind,
            r["T"],
            r["rate"]["k_H_over_k_D"],
            "300 K",
            r.get("at300", r["rate"])["k_H_over_k_D"],
            "TS span",
            r["R_TS_A"],
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--controls", type=Path, default=SOURCE / "controls")
    p.add_argument("--strict", type=Path, default=SOURCE / "strict")
    a = p.parse_args()
    for tag in ("ch3cl-mp2-6d", "fch3cl-mp2-6d"):
        first, second = (
            json.loads((root / "centres" / (tag + ".json")).read_bytes())
            for root in (a.controls, a.strict)
        )
        assert first["xyz"] == second["xyz"] and not second["reoptimized"]
    audit(a.controls, False)
    audit(a.strict, True)
