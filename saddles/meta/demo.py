# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Run a single closed-shell global hybrid meta-GGA energy and gradient."""

import argparse, json, os
from pathlib import Path


from coordinates import xyz


def cli():
    p = argparse.ArgumentParser(description=__doc__)
    src = p.add_mutually_exclusive_group()
    src.add_argument("--case", choices=["water", "formaldehyde", "uracil", "phno2"])
    src.add_argument("--xyz", type=Path, help="One standard XYZ in angstrom")
    p.add_argument(
        "--inputs", type=Path, help="Directory with the pinned phno2.hess input"
    )
    p.add_argument("--charge", type=int, default=0)
    p.add_argument("--basis", help="Basis name for --xyz, default def2-svp")
    p.add_argument("--xc", choices=["M06-2X", "TPSSh"], default="M06-2X")
    p.add_argument("--level", type=int, choices=range(1, 6), default=3)
    p.add_argument(
        "--method",
        choices=[
            "history",
            "native",
            "native-fast",
            "grid",
            "restart",
            "ciah",
            "long",
            "split",
        ],
        default="history",
    )
    p.add_argument(
        "--compare",
        action="store_true",
        help="Also compute the tighter native DF result",
    )
    p.add_argument(
        "--output", type=Path, help="New JSON file instead of standard output"
    )
    a = p.parse_args()
    if (a.charge or a.basis) and not a.xyz:
        p.error("Use --charge or --basis with --xyz")
    if a.case == "phno2" and not a.inputs:
        p.error("Use --inputs with --case phno2")
    if a.output and a.output.exists():
        p.error("Refusing to overwrite the output")
    for name in (
        "OPENBLAS_NUM_THREADS",
        "OMP_NUM_THREADS",
        "BLIS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "SK_FORCE_THREADS",
    ):
        os.environ[name] = "1"
    from correction import run
    from solve import LIMITS, errors
    from validate import prepare, system
    from pyscf import gto

    prepare()
    if a.xyz:
        mol = gto.M(
            atom=xyz(a.xyz),
            unit="Angstrom",
            basis=a.basis or "def2-svp",
            charge=a.charge,
            spin=0,
            verbose=0,
            max_memory=1200,
        )
    else:
        mol = system(a.case or "formaldehyde", a.inputs)
    row = run(mol, a.xc, a.method, a.level)
    out = dict(
        units=dict(
            energy="hartree",
            gradient="hartree/bohr",
            residual="hartree",
            xyz="angstrom",
        ),
        basis=mol.basis,
        charge=mol.charge,
        symbols=[mol.atom_symbol(i) for i in range(mol.natm)],
        xyz=mol.atom_coords(unit="Angstrom").tolist(),
        row=row,
    )
    if a.compare:
        ref = run(mol, a.xc, "ref", a.level)
        out.update(reference=ref, checks=errors(row, ref), limits=LIMITS)
    data = json.dumps(out, default=lambda x: x.item(), allow_nan=False, indent=2)
    if a.output:
        with a.output.open("x", encoding="utf8", newline="\n") as h:
            h.write(data + "\n")
    else:
        print(data)
    return int(a.compare and not out["checks"]["passed"])


if __name__ == "__main__":
    raise SystemExit(cli())
