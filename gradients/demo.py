"""Hybrid DFT energy and nuclear gradient. See README.md for acceptance tests."""

from __future__ import annotations
import argparse, json, os, sys
from pathlib import Path


def cli():
    p = argparse.ArgumentParser(
        description="Evaluate one real closed-shell DF hybrid GGA energy and nuclear gradient."
    )
    source = p.add_mutually_exclusive_group()
    source.add_argument(
        "--case",
        default=None,
        help="Preset key such as n2, water, formaldehyde, salt, pushpull, pi, salicyl-in.",
    )
    source.add_argument(
        "--xyz",
        type=Path,
        help="Molecular XYZ, angstrom. Default 6-31G, PBE0, grid level 3.",
    )
    p.add_argument("--xc", choices=["PBE0", "B3LYP"])
    p.add_argument("--basis")
    p.add_argument("--level", type=int, choices=range(1, 6))
    p.add_argument("--charge", type=int, default=0)
    p.add_argument(
        "--compare",
        action="store_true",
        help="Also run the tighter native DF reference.",
    )
    p.add_argument(
        "--method", choices=["response", "native", "delta", "ciah"], default="response"
    )
    p.add_argument(
        "--output", type=Path, help="New JSON file only. Defaults to standard output."
    )
    args = p.parse_args()
    if args.output and args.output.exists():
        p.error("The output file already exists")
    if args.charge and not args.xyz:
        p.error("--charge requires --xyz")
    for k in (
        "OPENBLAS_NUM_THREADS",
        "OMP_NUM_THREADS",
        "MKL_NUM_THREADS",
        "BLIS_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "SK_FORCE_THREADS",
    ):
        os.environ[k] = "1"
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    import numpy as np
    from pyscf import gto
    from common import geometry, META, errors
    from build import binary
    from routes import execute, GTOL, ETOL, TOL

    if args.xyz:
        lines = args.xyz.read_text(encoding="utf-8-sig").splitlines()
        if len(lines) < 3 or len(lines[2:]) != int(lines[0]):
            p.error("Expected an XYZ file with a count and comment")
        geom = "\n".join(lines[2:])
        basis, xc, level = "6-31g", "PBE0", 3
    else:
        key = args.case or "n2"
        if key not in META:
            p.error("Choose a case from " + ", ".join(META))
        geom = geometry(key)
        basis, xc, level = META[key]
    xc, basis, level = args.xc or xc, args.basis or basis, args.level or level
    mol = gto.M(
        atom=geom,
        basis=basis,
        unit="Angstrom",
        charge=args.charge,
        spin=0,
        verbose=0,
        max_memory=1200,
    )
    if mol.nelectron <= 0 or mol.nelectron % 2 or mol.nelectron // 2 >= mol.nao:
        p.error(
            "Need a nonempty closed-shell occupation and at least one virtual orbital"
        )
    if mol.has_ecp() or np.any(mol.atom_charges() == 0):
        p.error("No ECP or ghost centers")
    route = dict(
        response="response+joint", native="native", delta="delta", ciah="ciah+pull"
    )[args.method]
    reason = None
    if "+" in route and not binary().is_file():
        reason = "No locally built CPU grid library. Run build.py for the experimental route."
        route = "native"
    try:
        v = execute(mol, xc, level, route)
    except (MemoryError, ArithmeticError, ValueError, OSError) as ex:
        if route == "native":
            raise
        reason = f"Experimental route failed with {type(ex).__name__}: {ex}"
        v = execute(mol, xc, level, "native")
    diag = dict(
        model="DF-JK RKS",
        xc=xc,
        basis=basis,
        level=level,
        charge=args.charge,
        geometry_A=geom,
        requested=args.method,
        actual=v["route"],
        outer_fallback=reason,
        solver_fallback=v["fallback"],
        energy_Eh=v["E"],
        gradient_Eh_per_bohr=v["G"].tolist(),
        force_Eh_per_bohr=(-v["G"]).tolist(),
        orbital_residual_Eh=v["grad"],
        block_gap_Eh=v["gap"],
        fine_calls=v["fine_calls"],
        thresholds=dict(orbital_Eh=TOL, energy_Eh=ETOL, gradient_Eh_per_bohr=GTOL),
        reference_checked=bool(args.compare),
        trajectory=v["trace"],
    )
    if args.compare:
        ref = execute(mol, xc, level, "ref")
        err = errors(v["G"], ref["G"])
        de = abs(v["E"] - ref["E"])
        passed = bool(
            err["max"] <= GTOL and de <= ETOL and v["gap"] > 0 and v["grad"] <= TOL
        )
        diag["comparison"] = dict(
            reference_energy_Eh=ref["E"],
            reference_residual_Eh=ref["grad"],
            absolute_energy_error_Eh=de,
            max_gradient_error_Eh_per_bohr=err["max"],
            rms_gradient_error_Eh_per_bohr=err["rms"],
            passed=passed,
        )
    raw = json.dumps(diag, indent=2, allow_nan=False, default=lambda x: x.item())
    if args.output:
        with args.output.open("x", encoding="utf8", newline="\n") as f:
            f.write(raw + "\n")
        print(
            f"{v['route']}, {v['E']:.12f} Eh, orbital residual {v['grad']:.3g} Eh. Wrote {args.output}"
        )
    else:
        print(raw)
    if reason:
        print(reason, file=sys.stderr)
    if args.compare and not passed:
        return 2
    if reason:
        return 3
    return 0


if __name__ == "__main__":
    sys.exit(cli())
