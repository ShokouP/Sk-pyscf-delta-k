# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Sharp box test for positive wavenumbers with geometry and masses held fixed."""

import argparse
import json
import numpy as np
from pathlib import Path
from isotopes import ROOT, matrix
from rates import C2, partial, ratio
from score import OBS


def diagnostics(root, case, kind="packed"):
    if case == "fcl":
        names = ["ch3cl", "fch3cl"]
        T, target, unc = 302, 0.90, 0.02
    else:
        reagent = case[:-2]
        names = ["ch3br", reagent + "ch3br"]
        T, target, unc = OBS[reagent]
    data = [matrix(root, n + "-vert-svpd", kind) for n in names]
    r, s = [partial(c, H, T, False, j) for j, (c, H) in enumerate(data)]
    y = ratio(r, s)["k_H_over_k_D"]
    positive = np.r_[s["H"][1:], r["D"]]
    negative = np.r_[s["D"][1:], r["H"]]
    assert min(positive) > 0 and min(negative) > 0

    def q(x):
        v = C2 * x / T
        return -0.5 * v - np.log(-np.expm1(-v))

    def endpoint(delta):
        # Positive delta makes the smallest possible value in the independent box.
        right = np.sum(q(positive + delta) - q(positive))
        left = np.sum(q(negative - delta) - q(negative))
        return y * np.exp(right - left)

    def reach(t):
        if t == y:
            return 0.0
        sigma = 1 if t < y else -1
        lo = 0.0
        hi = min(negative if sigma > 0 else positive) * (1.0 - 1.0e-11)
        assert sigma * (endpoint(sigma * hi) - t) < 0
        for _ in range(75):
            mid = (lo + hi) / 2
            if sigma * (endpoint(sigma * mid) - t) > 0:
                lo = mid
            else:
                hi = mid
        return hi

    return dict(
        case=case,
        source=kind,
        ratio=y,
        low_at_two=endpoint(2),
        high_at_two=endpoint(-2),
        cm_to_one=reach(1),
        cm_to_center=reach(target),
        cm_to_range=reach(min(max(y, target - unc), target + unc)),
        cm_to_ratio_tol=min(reach(y - 0.001), reach(y + 0.001)),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=ROOT)
    p.add_argument("--kind", choices=["cart", "packed"], default="packed")
    a = p.parse_args()
    for name in ("fcl", "fbr", "clbr"):
        print(json.dumps(diagnostics(a.data, name, a.kind), allow_nan=False))
