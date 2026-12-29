# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Seven force matrices, queries charged per right-hand side, no free spectral endpoints."""

import json, argparse
from pathlib import Path
import numpy as np
from adapt import sample
from paired import Family, span
from panel import pack
import oxygen as ox
import rhodium as rh


def read(key, folder):
    if key in ox.HASHES:
        A, x, m, idx, _, _ = ox.read(folder, key)
        return A, x, m, dict(ox.masssets(m, idx)), idx, key != "phno2", ox.B, False
    A, x, m, labels, _ = rh.read(folder, key)
    return (
        A,
        x,
        m,
        labels,
        np.array(list(rh.SITES.values())) - 1,
        key.endswith("_ts"),
        rh.B,
        True,
    )


def point(e, saddle, b, bell):
    out = {}
    if not all(
        sum(t < 0) == int(saddle) and np.min(abs(t)) > 1e-14 for t in e.values()
    ):
        return None
    light = e["light"]
    for k, x in e.items():
        if k == "light":
            continue
        z = ox.direct(light, x, b)
        if bell and saddle:
            if max(-x[0], -light[0]) >= (2 * np.pi / b) ** 2:
                return None
            z += rh.bell(x[0], b) - rh.bell(light[0], b)
        out[k] = z
    return out


def local(A, x, m, labels, sites, saddle, b, bell, budget):
    # Clamped environment. Retain all vibrational modes of the active block.
    dist = np.min(np.linalg.norm(x[:, None, :] - x[sites][None, :, :], axis=-1), axis=1)
    order = np.argsort(dist, kind="stable")
    used = order[: budget // 3]
    idx = (3 * used[:, None] + np.arange(3)).ravel()
    assert set(used) >= set(sites) and len(idx) <= budget
    B = A[np.ix_(idx, idx)]
    e = {}
    for k, p in labels.items():
        inv = np.repeat(1 / np.sqrt(p[used]), 3)
        e[k] = np.linalg.eigvalsh(ox.sym(inv[:, None] * B * inv[None, :]))
    return dict(
        queries=len(idx),
        active_one_based=used + 1,
        index={k: int(sum(t < 0)) for k, t in e.items()},
        values=point(e, saddle, b, bell),
    )


def krylov(A, x, m, labels, sites, saddle, b, bell, budget):
    # Include the whole support of A_i - A_0. Obtain any additional columns
    # by explicit action, then charge each block and limit the final one.
    requests = []

    def action(W):
        requests.append(W.shape[1])
        return A @ W

    F = Family(action, x, m, labels, sites)
    U = np.column_stack([u for u, _ in F.updates.values()])
    from paired import orth

    U = orth(U, F.V)
    full = F.calls + U.shape[1] <= budget
    if budget > F.calls and U.shape[1]:
        F.add(U, limit=budget - F.calls)
    p = F.V.shape[1]
    start = 0
    while F.calls < budget:
        j = F.V.shape[1]
        if not F.add(F.Y[:, start:], limit=budget - F.calls):
            break
        start = j
    states = F.states(saddle)
    data = {k: t["e"] for k, t in states.items()}
    assert sum(requests) == F.calls <= budget
    return dict(
        queries=F.calls,
        update_rank_bound=p,
        full_support=full,
        index={k: int(sum(t < 0)) for k, t in data.items()},
        values=point(data, saddle, b, bell),
    )


def evaluate(key, folder, limit, block, also):
    raw = read(key, folder)
    A, x, m, labels, sites, saddle, b, bell = raw

    def direction(root):
        requested = []

        def action(W):
            requested.append(W.shape[1])
            return A @ W

        result, state = sample(
            action, *raw[1:], limit=limit, block=block, root_mode=root
        )
        assert sum(requested) == result["queries"] <= len(A)
        return result, point({k: t["e"] for k, t in state.items()}, saddle, b, bell)

    result, ritz = direction("shared")
    budget = result["queries"]
    controls = {
        "ritz": dict(queries=budget, values=ritz),
        "local": local(*raw, budget),
        "krylov": krylov(*raw, budget),
    }
    if saddle and also:
        marginal, _ = direction("individual")
        result["marginal_queries"] = marginal["queries"]
    # The first access to full spectra follows all direction decisions.
    ref = point(
        {k: ox.reference(A, x, p, saddle) for k, p in labels.items()}, saddle, b, bell
    )
    assert ref and ritz
    for tag, z in ref.items():
        rec = result["bands"][tag]
        for k in ("current", "intersection", "previous", "individual"):
            lo, hi = rec[k]
            if not lo - 5e-9 <= z <= hi + 5e-9:
                raise ArithmeticError((key, tag, k, lo, z, hi))
            if k == "current":
                assert hi - lo <= limit + 1e-12
        if saddle and also:
            lo, hi = marginal["bands"][tag]["current"]
            assert lo - 5e-9 <= z <= hi + 5e-9
    for z in controls.values():
        if z["values"] is not None:
            z["worst"] = max(abs(z["values"][k] - v) for k, v in ref.items())
    bands = result["bands"]
    result.update(
        truth=ref,
        alternatives=controls,
        dimension=len(A),
        width={
            k: max(span(z[k]) for z in bands.values())
            for k in [
                "current",
                "individual",
                "previous",
                "intersection",
                "shared_root",
                "individual_root",
                "shared_heat",
                "individual_heat",
            ]
        },
        mid_error=max(abs(np.mean(bands[k]["current"]) - v) for k, v in ref.items()),
    )
    print(
        key,
        budget,
        result.get("marginal_queries"),
        "width,mid",
        *[f"{t:.4g}" for t in (result["width"]["current"], result["mid_error"])],
        "point errors",
        *[f"{z['worst']:.3g}" if "worst" in z else "index" for z in controls.values()],
        flush=True,
    )
    return result


def totals(results, kind):
    def grab(name):
        z = results[name]
        if kind == "truth":
            return {k: [v, v] for k, v in z["truth"].items()}
        return {k: r[kind] for k, r in z["bands"].items()}

    out = {}
    if set(results) >= set(ox.HASHES):
        out["oxygen"] = {k: ox.combine(grab("phno2"), grab(k)) for k in ("ts2", "ts1b")}
    if set(results) >= set(rh.FILES):
        out["rhodium"] = rh.combine({k: grab(k) for k in rh.FILES})["combined"]
    return out


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("oxygen", type=Path)
    p.add_argument("rhodium", type=Path)
    p.add_argument(
        "--keys",
        choices=(*ox.HASHES, *rh.FILES),
        nargs="+",
        default=[*ox.HASHES, *rh.FILES],
    )
    p.add_argument("--limit", type=float, default=4e-5)
    p.add_argument("--block", type=int, choices=[1, 2, 3], default=1)
    p.add_argument("--marginal", action="store_true")
    p.add_argument("--save", type=Path)
    a = p.parse_args()
    if a.save and a.save.exists():
        raise FileExistsError("Specify a new result file")
    data = {
        k: evaluate(
            k, a.oxygen if k in ox.HASHES else a.rhodium, a.limit, a.block, a.marginal
        )
        for k in a.keys
    }
    ans = dict(
        limit=a.limit,
        block=a.block,
        experiments=data,
        combined=totals(data, "current"),
        reference=totals(data, "truth"),
    )
    if a.save:
        with a.save.open("x", encoding="utf8", newline="\n") as f:
            f.write(
                json.dumps(ans, default=pack, allow_nan=False, sort_keys=True) + "\n"
            )
