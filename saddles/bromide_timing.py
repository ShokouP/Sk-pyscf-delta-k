# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Three forward-stencil paths on two previously specified bromide pairs."""

import argparse
import gc
import json
from pathlib import Path

from common import setup
from fastpair import solve
from pair_run import provenance
from predict import REAGENTS, tags
from system_d3 import ROOT, OUT, sha, prepare, execute, available, save, read

METHODS = ["A1", "B1", "C1"]


def measure(folder, ions):
    meta = provenance()
    for n in ("bromide_timing.py", "predict.py"):
        meta["sources"][n] = sha(ROOT / n)
    tests = {}
    for ion in ions:
        test = []
        for tag in tags(ion):
            c = json.loads((folder / "centres" / (tag + ".json")).read_bytes())
            assert c["model"]["tag"] == tag
            test.append({k: c[k] for k in ("model", "xyz")})
        tests[ion] = test
    execute(*setup("n2"), "response+joint")
    # Rotate the order so each method occurs at every position for each ion.
    for rep in range(3):
        for ion in ions if rep % 2 == 0 else list(reversed(ions)):
            order = METHODS[rep:] + METHODS[:rep]
            if ion == "cl":
                order = order[::-1]
            for idx, route in enumerate(order):
                conf = dict(
                    inputs=tests[ion],
                    round=rep,
                    index=idx,
                    route=route,
                    ion=ion,
                    methods=METHODS,
                    T=REAGENTS[ion],
                    meta=meta,
                )
                name = f"cold/{ion}/{rep:02d}-{idx:02d}.json"
                if (OUT / name).exists():
                    assert read(name)["config"] == conf
                    continue
                available()
                gc.collect()
                try:
                    obs = solve(conf["inputs"], route, conf["T"])
                except (
                    ArithmeticError,
                    ValueError,
                    RuntimeError,
                    AssertionError,
                ) as exc:
                    save(
                        name,
                        dict(
                            status="failure",
                            config=conf,
                            message=(type(exc).__name__ + " " + str(exc))[:160],
                        ),
                    )
                    print("failure", ion, rep, route, str(exc)[:150], flush=True)
                else:
                    save(name, dict(status="ok", config=conf, result=obs))
                    print(
                        ion,
                        rep,
                        route,
                        round(obs["wall"], 3),
                        obs["fine_calls"],
                        obs["fallbacks"],
                        obs["rate"]["k_H_over_k_D"],
                        flush=True,
                    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs", type=Path, default=ROOT / "transfer")
    p.add_argument("--ion", choices=REAGENTS)
    a = p.parse_args()
    prepare()
    measure(a.inputs, [a.ion] if a.ion else list(REAGENTS))
