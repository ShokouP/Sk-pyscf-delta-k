# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Interleave end-to-end energy + gradient solvers. Each job starts from MINAO."""

import argparse
from pathlib import Path
import hashlib
import json
import gc
import numpy as np
import psutil
from solve import METHODS, solve, errors
from validate import system, prepare, room
from fifth import ROOT
from common import environment


def read(path):
    return json.loads(path.read_bytes())


def digest(name):
    return hashlib.sha256(
        (ROOT / name).read_bytes().replace(b"\r\n", b"\n")
    ).hexdigest()


def write(path, row):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", encoding="utf8", newline="\n") as f:
        f.write(
            json.dumps(row, allow_nan=False, sort_keys=True, default=lambda z: z.item())
            + "\n"
        )


def run(a, key, fun):
    mol = system(key, a.inputs)
    output = a.output / key / fun
    config = json.loads(
        json.dumps(
            dict(
                key=key,
                xc=fun,
                level=a.level,
                symbols=[mol.atom_symbol(i) for i in range(mol.natm)],
                xyz_bohr=mol.atom_coords().tolist(),
                basis=mol.basis,
                methods=a.methods,
                versions=environment("routes.py", "linear.py"),
                sources={
                    s: digest(s)
                    for s in ("fifth.py", "validate.py", "solve.py", "bench.py")
                },
                affinity=psutil.Process().cpu_affinity()
                if hasattr(psutil.Process(), "cpu_affinity")
                else None,
            )
        )
    )
    ref = output / "ref.json"
    if ref.exists():
        q = read(ref)
        if q["config"] != config:
            raise ValueError("Reference or code changed")
        base = q["row"]
    else:
        gc.collect()
        base = solve(mol, fun, "ref", a.level)
        write(ref, dict(config=config, row=base))
        print(key, fun, "reference", base["energy"], base["residual"], flush=True)
    for rep in range(a.rounds):
        idx = rep * ((len(a.methods) + 1) // 3 or 1) % len(a.methods)
        batch = a.methods[idx:] + a.methods[:idx]
        if rep % 2:
            batch = batch[::-1]
        for k, scheme in enumerate(batch):
            path = output / f"{rep:02d}-{k:02d}-{scheme}.json"
            if path.exists():
                old = read(path)
                assert (
                    old["config"] == config and old["rep"] == rep and old["index"] == k
                )
                continue
            gc.collect()
            room()
            try:
                row = solve(mol, fun, scheme, a.level)
                record = dict(row=row, checks=errors(row, base))
                print(
                    key,
                    fun,
                    rep,
                    scheme,
                    round(row["wall_s"], 3),
                    row["fallback"],
                    f"{record['checks']['gradient_error']:.3g}",
                    row["residual"],
                    record["checks"]["passed"],
                    flush=True,
                )
            except (
                ArithmeticError,
                ValueError,
                AssertionError,
                RuntimeError,
                np.linalg.LinAlgError,
            ) as exc:
                # Keep failed runs. Do not export tracebacks or host paths.
                record = dict(failure=type(exc).__name__, checks={"passed": False})
                print(key, fun, rep, scheme, "failed", type(exc).__name__, flush=True)
                if a.debug:
                    raise
            write(path, dict(config=config, rep=rep, index=k, method=scheme, **record))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--systems", nargs="+", default=["formaldehyde"])
    p.add_argument(
        "--xc", nargs="+", choices=("M06-2X", "TPSSh"), default=["M06-2X", "TPSSh"]
    )
    p.add_argument("--level", type=int, default=3)
    p.add_argument("--rounds", type=int, default=3)
    p.add_argument("--inputs", type=Path)
    p.add_argument("--methods", choices=METHODS, nargs="+", default=list(METHODS))
    p.add_argument("--debug", action="store_true")
    a = p.parse_args()
    if len(set(a.methods)) != len(a.methods) or a.rounds < 1:
        raise ValueError("Invalid experiment plan")
    prepare()
    for key in a.systems:
        for xc in a.xc:
            run(a, key, xc)
