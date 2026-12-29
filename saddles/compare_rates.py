# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Compare CH3Cl and FCH3Cl harmonic isotope ratios from separate reconstructions."""

from decimal import Decimal
import argparse
import json
from pathlib import Path

from audit import kie
from isotopes import ROOT, CL37, encode
from rates import run


def compare(root, heavy=False):
    raw = []
    for name in ("ch3cl", "fch3cl"):
        f = root / "cart" / (name + "-vert-svpd.json")
        d = json.loads(f.read_text(encoding="utf-8-sig"), parse_float=Decimal)
        if heavy:
            d["mass"][-1] = Decimal(str(CL37))
        raw.append(d)
    inputs = [
        kie.molecule(d, key) for key, d in zip(("neutral", "ts"), raw, strict=True)
    ]
    ratios = {}
    for T in [299, 300, 302, 305]:
        ref = kie.combine(*inputs, T)
        observed = run(root, "cart", T=T, heavy=heavy)
        cart = observed["raw"]
        full = observed["translation_free"]
        packed = run(root, "packed", T=T, heavy=heavy)["translation_free"]
        key = "k_H_over_k_D"
        gap = packed[key] - full[key]
        assert abs(ref[key] - cart[key]) < 1e-9
        assert (
            max(abs(ref["factors"][k] - x) for k, x in cart["factors"].items()) < 1e-9
        )
        assert abs(gap) <= 0.001
        for tag, obs in [("cart", full), ("packed", packed)]:
            ratios.setdefault(tag, obs["grid_factor"])
            assert abs(ratios[tag] - obs["grid_factor"]) < 1e-13
        yield dict(
            Cl=37 if heavy else 35,
            K=T,
            cart=full[key],
            raw=cart[key],
            translation_shift=observed["translation_shift"],
            packed=packed[key],
            delta=gap,
            stdlib=ref[key],
            grid=full["grid_factor"],
            rho_neutral=full["neutral"]["rho"],
            rho_saddle=full["ts"]["rho"],
            uncorrected=full["uncorrected_product_rule"],
            terms=full["factors"],
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=ROOT)
    args = p.parse_args()
    for heavy in (False, True):
        for item in compare(args.data, heavy):
            print(json.dumps(item, default=encode, allow_nan=False))
