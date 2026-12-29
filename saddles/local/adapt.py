# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Choose products from the unstable Ritz residual and first thermal shift."""

import math
import numpy as np
from paired import Family, bound, span
from extrema import (
    views,
    residual_pair,
    root_box,
    estimate,
    common_direction,
    intersect,
)


def sample(
    action,
    x,
    m,
    labels,
    sites,
    saddle,
    b,
    bell,
    limit=4e-5,
    root_mode="shared",
    block=1,
    translation=0,
    max_calls=None,
):
    if (
        not 0 < limit < 0.01
        or root_mode not in ("shared", "individual")
        or block not in (1, 2, 3)
    ):
        raise ValueError("invalid controls")
    if translation not in (0, 3):
        raise ValueError("translation count")
    F = Family(action, x, m, labels, sites)
    tags = list(F.updates)
    assert F.seed.shape[1] == 3 * len(sites)
    steps = []
    shift = (2 * math.pi / b) ** 2

    def priority(z):
        return math.log(z["root"][1] / z["root"][0])

    def add(v, kind, n=1):
        p = F.V.shape[1]
        if max_calls is not None:
            n = min(n, max_calls - F.calls + translation)
            if n <= 0:
                raise ArithmeticError("direction cap")
        if not F.add(v, limit=n):
            if not F.add(F.Y, limit=1):
                raise ArithmeticError("invariant trial space")
            kind = "fallback"
        steps[-1].update(next=kind, added=F.V.shape[1] - p)

    while True:
        states = views(F, saddle)
        a = states["light"]
        step = dict(n=F.calls - translation, theta=-float(a["e"][0]))
        steps.append(step)
        if saddle:
            if any(z["root"] is None for z in states.values()):
                if F.V.shape[1] >= F.dim:
                    raise ArithmeticError("negative root absent")
                worst = max(states.values(), key=lambda z: z["e"][0])
                add(worst["res"][:, None], "find")
                continue
            worst = max(states.values(), key=priority)
            step["independent_log"] = priority(worst)
            if any(z["root"][1] >= shift for z in states.values()) or priority(
                worst
            ) > max(0.012, 100 * limit):
                add(worst["res"][:, None], "negative")
                continue
            widths = {}
            for tag in tags:
                d = states[tag]
                _, X, Y = residual_pair(a, d)
                shared, old, _ = root_box(a, d, X, Y, b, bell)
                widths[tag] = span(shared if root_mode == "shared" else old)
            step["mode"] = max(widths.values())
            if step["mode"] > limit:
                tag = max(widths, key=widths.get)
                w = max((a, states[tag]), key=priority)
                add(w["res"][:, None], "mode")
                continue
        records = {k: estimate(a, states[k], b, bell) for k in tags}
        for k, z in records.items():
            if root_mode == "individual":
                z["log_rho"] = z["compressed"] + z["heat"] + z["separate_mode"]
        widths = {k: span(z["log_rho"]) for k, z in records.items()}
        step["total"] = max(widths.values())
        step["heat"] = max(span(z["heat"]) for z in records.values())
        if step["total"] <= limit:
            break
        if F.V.shape[1] >= F.dim:
            raise ArithmeticError("full-space failure")
        ordered = sorted(widths, key=widths.get, reverse=True)
        key = ordered[0]
        if saddle and span(records[key]["heat"]) < 0.4 * widths[key]:
            w = max((a, states[key]), key=priority)
            add(w["res"][:, None], "mode")
        else:
            W = np.column_stack(
                [common_direction(a, states[k], b) for k in ordered[:block]]
            )
            if np.linalg.norm(W - F.V @ (F.V.T @ W)) < 1e-11:
                W = F.Y
            add(W, "thermal", block)
    assert F.calls == F.V.shape[1] + 6
    assert np.linalg.norm(F.V.T @ F.V - np.eye(F.V.shape[1])) < 1e-8
    final = {}
    for k, z in records.items():
        old = bound(a, states[k], b, bell)
        current = z["log_rho"]
        tighter = intersect(current, old["log_rho"])
        final[k] = dict(
            current=current,
            intersection=tighter,
            shared_heat=z["heat"],
            shared_root=z["mode"],
            thermal_unclipped=z["heat_only"],
            individual_heat=z["separate_heat"],
            individual_root=z["separate_mode"],
            individual=z["separate"],
            previous=old["log_rho"],
            previous_heat=old["schur"],
            compression=z["compressed"],
            root_info=z["root"],
        )
    return dict(
        queries=F.calls - translation, p=F.V.shape[1], steps=steps, bands=final
    ), states
