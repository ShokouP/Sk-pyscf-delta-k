"""Run the local M2 BFGS prototype on a small, closed-shell molecular XYZ file.
Usage: python -B gradients/optimize_xyz.py --xyz examples/water.xyz --out NEW_DIR --compare all
"""

from pathlib import Path
import os, sys, math, argparse, json, re


def xyz(path):
    lines = path.read_text(encoding="utf-8-sig").strip().splitlines()
    if len(lines) < 4 or len(lines) - 2 != int(lines[0]):
        raise ValueError("Expected one XYZ geometry with count and title")
    atoms = []
    for line in lines[2:]:
        elem, *fields = line.split()
        p = tuple(map(float, fields))
        if (
            not re.fullmatch(r"[A-Za-z]{1,2}", elem)
            or len(p) != 3
            or not all(map(math.isfinite, p))
        ):
            raise ValueError(
                "Use an element symbol and three finite coordinates in angstrom"
            )
        if any(math.dist(q, p) < 1.0e-6 for _, q in atoms):
            raise ValueError("Duplicate nuclear centers")
        atoms.append((elem.capitalize(), p))
    return atoms


def main():
    sub = argparse.ArgumentParser(description=__doc__)
    sub.add_argument("--xyz", type=Path, required=True)
    sub.add_argument("--out", type=Path, required=True, help="A new results directory")
    sub.add_argument(
        "--method",
        choices=["restart", "fixed1", "pre", "zero", "carry", "affine"],
        default="carry",
    )
    sub.add_argument("--compare", choices=["none", "end", "all"], default="end")
    sub.add_argument("--xc", choices=["PBE0", "B3LYP"], default="PBE0")
    sub.add_argument("--basis", default="def2-svp")
    sub.add_argument("--charge", type=int, default=0)
    a = sub.parse_args()
    if a.out.exists():
        sub.error("--out must not exist")
    if not __debug__:
        sub.error("Use Python without -O")
    for k in (
        "SK_FORCE_THREADS",
        "OMP_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "BLIS_NUM_THREADS",
    ):
        os.environ[k] = "1"
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    from build import binary

    if not binary().is_file():
        sub.error("Build the source CPU grid library first with build.py")
    import numpy as np
    from pyscf import gto
    from pyscf.data.nist import BOHR
    from routes import execute, ETOL, GTOL, TOL
    from carry import optimize, STOP

    try:
        atoms = xyz(a.xyz)
        mol = gto.M(
            atom=atoms,
            basis=a.basis,
            unit="Angstrom",
            spin=0,
            charge=a.charge,
            verbose=0,
            max_memory=1200,
        )
    except (ValueError, RuntimeError, KeyError) as ex:
        sub.error(str(ex))
    if mol.nelectron <= 0 or mol.nelectron % 2 or mol.nelectron // 2 >= mol.nao:
        sub.error("Use a closed-shell molecule with virtual orbitals")
    if mol.has_ecp() or np.any(mol.atom_charges() == 0):
        sub.error("No ECP or ghost centers")
    a.out.mkdir(parents=True)
    run = optimize("external", a.method, (mol, a.xc, 3, mol.atom_coords()))
    records = run["records"]

    def save(name, obj):
        def default(u):
            if isinstance(u, np.ndarray):
                return u.tolist()
            if isinstance(u, np.generic):
                return u.item()
            raise TypeError(type(u))

        with (a.out / name).open("x", encoding="utf-8", newline="\n") as out:
            json.dump(obj, out, indent=2, allow_nan=False, default=default)
            out.write("\n")

    save(
        "trajectory.json",
        dict(
            target="DF-JK RKS",
            xc=a.xc,
            basis=a.basis,
            level=3,
            charge=a.charge,
            input_A=atoms,
            point_units="bohr",
            energy_units="Eh",
            gradient_units="Eh/bohr",
            gradient_tolerance=STOP,
            run=run,
        ),
    )
    if not run["success"]:
        print(
            "Optimizer failed. Inspect trajectory.json.",
            run["message"],
            file=sys.stderr,
        )
        return 2
    end = run["index"]
    final = records[end]
    print(
        f"{a.method}: {len(records)} energy and gradient evaluations, {run['wall']:.4f} seconds without reference. Final energy {final['E']:.12f} Eh."
    )
    print("SCF fallbacks:", sum(r["fallback"] is not None for r in records))
    indices = (
        range(len(records))
        if a.compare == "all"
        else ([end] if a.compare == "end" else [])
    )
    checks = []
    for i in indices:
        t = records[i]
        try:
            m = mol.set_geom_(t["point"], unit="Bohr", inplace=False)
            ref = execute(m, a.xc, 3, "ref")
            dE = abs(t["E"] - ref["E"])
            dG = abs(t["G"] - ref["G"]).max()
            stop = abs(ref["G"]).max()
            ok = bool(
                t["grad"] <= TOL
                and t["gap"] > 0
                and dE <= ETOL
                and dG <= GTOL
                and (i != end or stop <= STOP)
            )
            checks.append(
                dict(
                    index=i,
                    passed=ok,
                    dE_Eh=dE,
                    dG_Eh_per_bohr=dG,
                    ref_peak_Eh_per_bohr=stop,
                    reference=ref,
                )
            )
        except Exception as ex:
            checks.append(dict(index=i, passed=False, error=repr(ex)))
    passed = all(c["passed"] for c in checks) if checks else None
    save("accuracy.json", dict(scope=a.compare, passed=passed, checks=checks))
    name = {
        True: "final.xyz",
        False: "candidate-failed.xyz",
        None: "candidate-unchecked.xyz",
    }[passed]
    with (a.out / name).open("x", encoding="utf-8", newline="\n") as out:
        print(len(atoms), file=out)
        print(
            f"{a.xc}/{a.basis} DF RKS, gradient stop only, compare {a.compare}, passed {passed}",
            file=out,
        )
        for (sym, _), p in zip(atoms, final["point"], strict=True):
            print(sym, *(f"{v * BOHR:.14f}" for v in p), file=out)
    print(f"{len(checks)} checked, outcome {passed}. Saved {a.out / name}.")
    return 3 if passed is False else 0


if __name__ == "__main__":
    sys.exit(main())
