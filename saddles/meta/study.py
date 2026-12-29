# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Serial, restartable rounds. No saved electronic state enters a timed solver."""

from pathlib import Path
import argparse, gc, json
import psutil
from correction import run, ALL, CONTROLS
from bench import read, write, digest
from validate import prepare, system, room
from common import environment
from solve import errors, LIMITS

SOURCES = (
    "fifth.py",
    "validate.py",
    "solve.py",
    "bench.py",
    "correction.py",
    "study.py",
)
DEFAULT = (*CONTROLS, "long", "history", "split")


def order(methods, rep):
    # Cyclic rotation and reversal keep each route at several positions.
    k = (rep * ((len(methods) + 1) // 3 or 1)) % len(methods)
    seq = methods[k:] + methods[:k]
    return seq if rep % 2 == 0 else seq[::-1]


def trial(args, key, xc):
    mol = system(key, args.inputs)
    path = args.output / key / xc
    config = dict(
        key=key,
        xc=xc,
        atoms=[mol.atom_symbol(i) for i in range(mol.natm)],
        xyz_bohr=mol.atom_coords().tolist(),
        basis=mol.basis,
        level=3,
        limits=LIMITS,
        methods=args.methods,
        metadata=environment("routes.py", "linear.py"),
        sources={k: digest(k) for k in SOURCES},
        cpu=psutil.Process().cpu_affinity()
        if hasattr(psutil.Process(), "cpu_affinity")
        else None,
    )
    config = json.loads(json.dumps(config))
    ref = path / "reference.json"
    if ref.exists():
        saved = read(ref)
        if saved["config"] != config:
            raise ValueError("Trial configuration changed")
        truth = saved["truth"]
    else:
        gc.collect()
        truth = run(mol, xc, "ref")
        write(ref, dict(config=config, truth=truth))
    assert truth["residual"] <= 3e-9 and truth["gap"] > 0
    for rep in range(args.rounds):
        for idx, m in enumerate(order(args.methods, rep)):
            out = path / f"{rep:02d}-{idx:02d}-{m}.json"
            identity = dict(rep=rep, index=idx, key=key, xc=xc, method=m)
            if out.exists():
                assert read(out)["identity"] == identity
                continue
            gc.collect()
            room()
            try:
                row = run(mol, xc, m)
                checks = errors(row, truth)
                data = dict(row=row, checks=checks)
                anchors = [
                    t["grad"] for t in row["trace"] if t["stage"] in ("fused", "target")
                ]
                print(
                    key,
                    xc,
                    rep,
                    m,
                    round(row["wall_s"], 3),
                    row["fallback"],
                    f"{checks['gradient_error']:.3g}",
                    checks["passed"],
                    [f"{r:.1e}" for r in anchors],
                    flush=True,
                )
            except (ValueError, ArithmeticError, AssertionError, RuntimeError) as err:
                data = dict(failure=type(err).__name__, checks={"passed": False})
                print(key, xc, rep, m, data["failure"], flush=True)
                if args.debug:
                    raise
            write(out, dict(identity=identity, **data))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument(
        "--systems",
        nargs="+",
        choices=("formaldehyde", "uracil", "phno2"),
        default=["formaldehyde"],
    )
    p.add_argument(
        "--xc", nargs="+", choices=("M06-2X", "TPSSh"), default=["M06-2X", "TPSSh"]
    )
    p.add_argument("--rounds", type=int, default=3)
    p.add_argument("--inputs", type=Path)
    p.add_argument("--methods", choices=ALL, nargs="+", default=list(DEFAULT))
    p.add_argument("--debug", action="store_true")
    a = p.parse_args()
    if len(set(a.methods)) != len(a.methods) or a.rounds < 1:
        raise ValueError("Invalid trial design")
    prepare()
    for c in a.systems:
        for f in a.xc:
            trial(a, c, f)
