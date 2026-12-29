"""Compute an isotope ratio from two fixed geometries. No Hessian files needed."""

import sys, json, gc, argparse
from pathlib import Path
from system_d3 import prepare, available, meta, ROOT, OUT, save, sha, read, execute
from fastpair import solve
from isotopes import encode
from timing import schedule
from common import setup

METHODS = ["A", "B", "C", "A1", "B1", "C1"]


def read_coordinates(folder, choice):
    ans = []
    for name in ["ch3cl", "fch3cl"]:
        tag = f"{name}-vert-{choice}"
        a = json.loads((folder / "centres" / (tag + ".json")).read_bytes())
        assert a["model"]["tag"] == tag
        ans.append(dict(model=a["model"], xyz=a["xyz"]))
    return ans


def provenance():
    base = meta(
        "frame_ops.py",
        "cycles.py",
        "transfer_ops.py",
        "reactant.py",
        "series.py",
        "review.py",
        "rates.py",
        "isotopes.py",
        "fastpair.py",
        "pair_run.py",
        "timing.py",
    )
    libroot = Path(sys.modules["routes"].__file__).parent
    base["gradients"]["move.py"] = sha(libroot / "move.py")
    return base


def run(a):
    inputs = read_coordinates(a.inputs, a.choice)
    if a.route:
        result = solve(inputs, a.route, a.temperature)
        print(json.dumps(result, default=encode, allow_nan=False))
        return
    panel = a.panel
    ver = provenance()
    execute(*setup("n2"), "response+joint")
    for rep in range(1 if panel == "pilot" else 3):
        for i, m in enumerate(schedule(METHODS, rep)):
            dest = f"pair/{a.choice}/{panel}/{rep:02d}-{i:02d}.json"
            test = dict(
                choice=a.choice,
                methods=METHODS,
                route=m,
                T=a.temperature,
                round=rep,
                index=i,
                panel=panel,
                meta=ver,
                inputs=inputs,
            )
            if (OUT / dest).exists():
                prior = read(dest)
                assert prior["config"] == test
                continue
            available()
            gc.collect()
            try:
                s = solve(inputs, m, a.temperature)
            except (ValueError, ArithmeticError, AssertionError, RuntimeError) as e:
                save(
                    dest,
                    dict(
                        config=test,
                        status="failure",
                        message=(type(e).__name__ + " " + str(e))[:160],
                    ),
                )
                print(m, "failed", str(e)[:160], flush=True)
            else:
                save(dest, dict(config=test, status="ok", result=s))
                print(
                    panel,
                    rep,
                    m,
                    round(s["wall"], 3),
                    round(s["cpu"], 3),
                    s["fine_calls"],
                    s["fallbacks"],
                    s["rate"]["k_H_over_k_D"],
                    flush=True,
                )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    t = p.add_mutually_exclusive_group()
    t.add_argument("--route", choices=METHODS)
    t.add_argument("--panel", choices=["pilot", "main"])
    p.add_argument("--inputs", type=Path, default=ROOT / "transfer")
    p.add_argument("--choice", choices=["svpd", "svp", "b3d"], default="svpd")
    p.add_argument("--temperature", type=float, default=300.0)
    args = p.parse_args()
    if not args.route and not args.panel:
        args.route = "C"
    prepare()
    run(args)
