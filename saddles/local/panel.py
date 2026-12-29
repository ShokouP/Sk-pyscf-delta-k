# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Check a common query budget for three oxygen labels per structure.
The full-matrix reference is calculated only after the stopping decisions.
"""

import argparse
import json
import math
from pathlib import Path
import numpy as np
from oxygen import read, masssets, direct, full, pairs, combine, B, SITES, HASHES
from paired import Family, summaries, span, bound


def pack(obj):
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, np.generic):
        return obj.item()
    raise TypeError(type(obj).__name__)


def narrowed(states, saddle):
    if saddle and any(v["root"] is None for v in states.values()):
        return None
    return {
        name: [direct(states["light"]["e"], val["e"])] * 2
        for name, val in states.items()
        if name != "light"
    }


def compute(directory, key, limit=4e-5, sharp=True, maximum=None):
    A, x, m, sites, _, _ = read(directory, key)
    saddle = key != "phno2"
    calls = []

    def action(w):
        calls.append(w.shape[1])
        return A @ w

    F = Family(action, x, m, dict(masssets(m, sites)), sites)
    histories = []
    block = F.seed
    size = F.dim
    initial = None
    # Expand by a full block if the positive thermal part is unresolved.
    # Otherwise add a residual from whichever negative Ritz root is least accurate.
    while True:
        p = F.V.shape[1]
        states = F.states(saddle, sharp)
        if not histories:
            initial = narrowed(states, saddle)
        summary = summaries(states, B, saddle)
        step = dict(queries=F.calls, p=p, ritz=[v["e"][0] for v in states.values()])
        histories.append(step)
        grow = False
        if summary:
            step.update(
                width=max(span(d["log_rho"]) for d in summary.values()),
                thermal=max(span(d["schur"]) for d in summary.values()),
                negative=max(span(d["root_term"]) for d in summary.values()),
            )
            if step["width"] <= limit or p == size:
                break
            grow = step["thermal"] > limit * 0.4
        if p == size:
            raise ValueError("Cannot resolve index or first shift")
        if maximum is not None and F.calls >= maximum:
            break
        nxt = None
        if grow or p < 2 * F.seed.shape[1] or not saddle:
            # Continue a Krylov space if directions remain. An independent set of
            # Ritz residuals can supplement it on the moving projection.
            c = F.V.T @ block
            nxt = F.Y @ c
        elif any(t["root"] is None for t in states.values()):
            nxt = max(states.values(), key=lambda t: t["e"][0])["res"][:, None]
        else:
            nxt = max(
                states.values(), key=lambda t: math.log(t["root"][1] / t["root"][0])
            )["res"][:, None]
        prior = p
        allowance = None if maximum is None else maximum - F.calls
        if not F.add(nxt, allowance):
            candidates = np.column_stack([t["U"] for t in states.values()])
            if not F.add(candidates, min(6, size - p, allowance or size)):
                break
        if grow or p < 2 * F.seed.shape[1] or not saddle:
            block = F.V[:, prior:]
    assert F.calls == sum(calls) and p == F.calls - 6
    assert np.linalg.norm(F.V.T @ F.V - np.eye(p)) < 1e-9
    result = dict(
        query_blocks=calls,
        queries=F.calls,
        dimension=size,
        dense_cartesian=size + 6,
        initial=initial,
        trace=histories,
        details=summary,
        success=False,
        ritz_only=narrowed(states, saddle),
    )
    if summary:
        result.update(
            log_rho={k: d["log_rho"] for k, d in summary.items()},
            bell_log_rho={
                k: bound(states["light"], states[k], B, True)["log_rho"] for k in SITES
            },
            success=step["width"] <= limit,
        )
        if saddle:
            result["roots"] = {k: d["root"] for k, d in states.items()}
    return result


def report(directory, limit=4e-5, sharp=True):
    table = {key: compute(directory, key, limit, sharp) for key in HASHES}
    ref = {key: full(directory, key) for key in HASHES}
    truth = pairs(ref)
    comparisons = {}
    for key in HASHES:
        if ref[key]["orca_max_cm1"] > 0.001:
            raise ArithmeticError("ORCA spectrum mismatch")
        if not table[key]["success"]:
            raise ArithmeticError(("Failed enclosure", key))
        for iso in SITES:
            a, b = table[key]["log_rho"][iso]
            old = ref[key]["log_rho"][iso]
            if not a - 2e-10 <= old <= b + 2e-10:
                raise ArithmeticError((key, iso, old, a, b))
    for key in ("ts2", "ts1b"):

        def take(name):
            return combine(table["phno2"][name], table[key][name])

        bounds = take("log_rho")
        stats = {}
        for iso, (a, b) in bounds.items():
            val = truth[key][iso]
            assert a - 2e-10 <= val <= b + 2e-10
            stats[iso] = dict(
                reference=val,
                interval=[a, b],
                midpoint_error=(a + b) / 2 - val,
                within_1e_minus4=bool(max(abs(a - val), abs(b - val)) <= 1e-4),
            )
        comparisons[key] = dict(
            kie=stats,
            bell=take("bell_log_rho"),
            truncated=take("ritz_only"),
            queries=table[key]["queries"] + table["phno2"]["queries"],
        )
    return dict(
        sources=HASHES,
        limit=limit,
        sharp=sharp,
        systems=table,
        reference=ref,
        comparison=comparisons,
    )


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path)
    p.add_argument("--limit", type=float, default=4e-5)
    p.add_argument("--simple", action="store_true")
    p.add_argument("--save", type=Path)
    a = p.parse_args()
    results = report(a.data, a.limit, not a.simple)
    for k, v in results["systems"].items():
        print(
            k,
            v["queries"],
            v["dense_cartesian"],
            v["trace"][-1],
            v["initial"] is not None,
        )
    for k, v in results["comparison"].items():
        print(k, "queries", v["queries"])
        for tag, obs in v["kie"].items():
            print(
                tag,
                obs["reference"],
                obs["interval"],
                obs["midpoint_error"],
                obs["within_1e_minus4"],
            )
    if a.save:
        a.save.parent.mkdir(parents=True, exist_ok=True)
        with a.save.open("x", encoding="utf8", newline="\n") as out:
            out.write(
                json.dumps(results, default=pack, sort_keys=True, allow_nan=False)
                + "\n"
            )


if __name__ == "__main__":
    main()
