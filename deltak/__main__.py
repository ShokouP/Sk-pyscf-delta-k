"""Single-point energy for a neutral or charged, closed-shell XYZ file (angstrom)."""
import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np
from pyscf import gto, lib
from threadpoolctl import threadpool_limits

from . import __version__, solve


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--version", action="version", version=__version__)
    p.add_argument("xyz", type=Path, help="input XYZ file in angstrom")
    p.add_argument("--basis", default="def2-svp")
    p.add_argument("--auxbasis", help="PySCF JK-fitting auxiliary basis, default automatic")
    p.add_argument("--charge", type=int, default=0)
    p.add_argument("--xc", type=str.upper, default="PBE0", choices=["PBE0", "B3LYP"])
    p.add_argument("--method", default="delta", choices=["native", "grid", "delta", "mixed"])
    p.add_argument("--target", default="df", choices=["df", "eri"],
                   help="use density-fitted (df) or conventional four-center (eri) final J/K")
    p.add_argument("--level", type=int, default=3, help="target integration grid, 1-9")
    p.add_argument("--cheap", type=int, default=0, help="coarse integration grid, below level")
    p.add_argument("--grad", type=float, default=1.e-5, help="accepted orbital gradient norm")
    p.add_argument("--defect", type=float, default=1.e-7, help="model energy defect in Hartree")
    p.add_argument("--tail", type=float, default=8.e-5, help="trial residual density tolerance")
    p.add_argument("--steps", type=int, default=2, help="correction solves before native fallback")
    p.add_argument("--memory", type=int, default=850, help="PySCF memory parameter in MB")
    p.add_argument("--cap-mb", type=float, default=384., help="extra expanded factor cap in MB")
    p.add_argument("--threads", type=int, default=1)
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
    with threadpool_limits(limits=a.threads):
        t = perf_counter()
        mol = gto.M(atom=str(a.xyz), unit="Angstrom", basis=a.basis, charge=a.charge,
                    spin=0, verbose=0, max_memory=a.memory)
        stats, density = solve(mol, a.xc, method=a.method, target=a.target,
                               level=a.level, cheap=a.cheap, grad=a.grad, defect=a.defect,
                               steps=a.steps, tail=a.tail, memory=a.memory,
                               auxbasis=a.auxbasis, cap_mb=a.cap_mb)
        stats.update(wall_s=perf_counter()-t, threads=a.threads, basis=a.basis,
                     charge=a.charge, input_file=a.xyz.name,
                     precision=dict(grad=a.grad, defect=a.defect, tail=a.tail))
    text = json.dumps(stats, indent=2, allow_nan=False)
    if a.save:
        with a.save.open("xb") as fp:
            np.save(fp, density, allow_pickle=False)
    if a.out:
        with a.out.open("x", encoding="utf-8") as fp:
            fp.write(text+"\n")
    print(text)


if __name__ == "__main__":
    main()
