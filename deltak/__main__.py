"""Single-point energy for a neutral or charged, closed-shell XYZ file (angstrom)."""

import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np
from pyscf import gto, lib
from threadpoolctl import threadpool_limits

from . import __version__, solve
from .solver import FUNCTIONALS


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--version", action="version", version=__version__)
    p.add_argument("xyz", type=Path, help="input XYZ file in angstrom")
    p.add_argument("--basis", default="def2-svp")
    p.add_argument("--auxbasis", help="PySCF JK-fitting auxiliary basis, default automatic")
    p.add_argument("--charge", type=int, default=0)
    p.add_argument("--xc", type=str.upper, default="PBE0", choices=FUNCTIONALS)
    p.add_argument(
        "--ecp",
        action="append",
        default=[],
        metavar="ELEMENT=NAME",
        help="repeat for each element that uses a scalar ECP, e.g. I=def2-svp",
    )
    p.add_argument(
        "--method",
        default="delta",
        choices=[
            "native",
            "grid",
            "delta",
            "mixed",
            "witness",
            "all_traces",
            "collective",
            "one_trace",
        ],
    )
    p.add_argument(
        "--target",
        default="df",
        choices=["df", "eri"],
        help="use density-fitted (df) or conventional four-center (eri) final J/K",
    )
    p.add_argument("--level", type=int, default=3, help="target integration grid, 1-9")
    p.add_argument("--cheap", type=int, default=0, help="coarse integration grid, below level")
    p.add_argument("--grad", type=float, default=1.0e-5, help="accepted orbital gradient norm")
    p.add_argument("--defect", type=float, default=1.0e-7, help="model energy defect in Hartree")
    p.add_argument("--tail", type=float, default=8.0e-5, help="trial residual density tolerance")
    p.add_argument("--steps", type=int, default=2, help="correction solves before native fallback")
    p.add_argument("--memory", type=int, default=850, help="PySCF memory parameter in MB")
    p.add_argument("--cap-mb", type=float, default=384.0, help="extra expanded factor cap in MB")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument(
        "--screen-error",
        type=float,
        default=0.10,
        help="relative block error in optional network screen",
    )
    p.add_argument(
        "--compare",
        action="store_true",
        help="also run native RKS and report same-target energy and density changes",
    )
    p.add_argument(
        "--estimate",
        action="store_true",
        help="print approximate DF array sizes and exit before SCF",
    )
    p.add_argument("--save", type=Path, help="write spin-summed AO density as NPY")
    p.add_argument("--out", type=Path, help="also save diagnostics as JSON")
    a = p.parse_args(argv)
    if a.threads < 1 or not a.xyz.is_file():
        p.error("use a positive thread count and an existing XYZ file")
    if a.out and a.save and a.save.resolve() == a.out.resolve():
        p.error("--save and --out must be distinct")
    for dest in (a.save, a.out):
        if dest and (dest.exists() or not dest.parent.is_dir()):
            p.error("output must be a new file in an existing folder")
    lib.num_threads(a.threads)
    if any(item.count("=") != 1 or not all(item.split("=")) for item in a.ecp):
        p.error("use --ecp ELEMENT=NAME")
    ecp = dict(item.split("=") for item in a.ecp)
    with threadpool_limits(limits=a.threads):
        t = perf_counter()
        mol = gto.M(
            atom=str(a.xyz),
            unit="Angstrom",
            basis=a.basis,
            charge=a.charge,
            spin=0,
            verbose=0,
            max_memory=a.memory,
            ecp=ecp,
        )
        for symbol in ecp:
            if not any(
                mol.atom_pure_symbol(i).lower() == symbol.lower() and mol.atom_nelec_core(i)
                for i in range(mol.natm)
            ):
                p.error("no core electrons replaced for " + symbol)
        if a.estimate:
            from .estimate import estimate

            print(json.dumps(estimate(mol, a.xc, a.auxbasis), indent=2))
            return
        stats, density = solve(
            mol,
            a.xc,
            method=a.method,
            screen_error=a.screen_error,
            target=a.target,
            level=a.level,
            cheap=a.cheap,
            grad=a.grad,
            defect=a.defect,
            steps=a.steps,
            tail=a.tail,
            memory=a.memory,
            auxbasis=a.auxbasis,
            cap_mb=a.cap_mb,
        )
        stats.update(
            wall_s=perf_counter() - t,
            threads=a.threads,
            basis=a.basis,
            charge=a.charge,
            input_file=a.xyz.name,
            ecp=ecp,
            electrons=mol.nelectron,
            precision=dict(grad=a.grad, defect=a.defect, tail=a.tail),
        )
        if a.compare:
            ref, dref = solve(
                mol,
                a.xc,
                method="native",
                target=a.target,
                level=a.level,
                cheap=a.cheap,
                grad=a.grad,
                defect=a.defect,
                steps=a.steps,
                tail=a.tail,
                memory=a.memory,
                auxbasis=a.auxbasis,
                cap_mb=a.cap_mb,
            )
            ev, u = np.linalg.eigh(mol.intor_symmetric("int1e_ovlp"))
            if ev.min() <= 0:
                raise ArithmeticError("overlap is not positive definite")
            root = (u * np.sqrt(ev)) @ u.T
            diff = density - dref
            delta = root @ diff @ root
            dipole = np.einsum("xij,ji->x", mol.intor_symmetric("int1e_r", comp=3), diff)
            charges = [-float(np.trace(delta[i:j, i:j])) for _, _, i, j in mol.aoslice_by_atom()]
            stats["comparison"] = dict(
                native_E_Eh=ref["energy"],
                native_grad=ref["grad"],
                native_s=ref["seconds"],
                delta_E_Eh=stats["energy"] - ref["energy"],
                delta_P_F=float(0.5 * np.linalg.norm(delta)),
                delta_dipole_D=float(2.541746473 * np.linalg.norm(dipole)),
                max_abs_delta_lowdin_e=max(map(abs, charges)),
                delta_lowdin_e=charges,
            )
    text = json.dumps(stats, indent=2, allow_nan=False)
    if a.save:
        with a.save.open("xb") as fp:
            np.save(fp, density, allow_pickle=False)
    if a.out:
        with a.out.open("x", encoding="utf-8") as fp:
            fp.write(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
