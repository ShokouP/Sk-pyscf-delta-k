"""Interleaved end-to-end timings. Run from the repository root."""

# ruff: noqa: E402
# Set library limits before importing NumPy and PySCF in this executable.
import os

for key in (
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OMP_NUM_THREADS",
    "BLIS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ[key] = "1"

import argparse
import gc
from hashlib import sha256
import json
from pathlib import Path
import platform
from statistics import median
from time import perf_counter

import h5py
import numpy as np
import pyscf
from pyscf import dft, gto, lib
import scipy
from threadpoolctl import threadpool_info, threadpool_limits

from deltak import __version__, solve

# name, basis, functional, target
SUITES = {
    "core": [
        ("toluene", "def2-svp", "PBE0", "df"),
        ("naphthalene", "6-31g*", "PBE0", "df"),
        ("aspirin", "cc-pvdz", "PBE0", "df"),
        ("caffeine", "def2-svp", "PBE0", "df"),
        ("anthracene", "def2-svp", "B3LYP", "df"),
    ],
    "basis": [("toluene", b, "PBE0", "df") for b in ("cc-pvdz", "6-31g*", "6-31+g*", "def2-tzvp")],
    "s66": [(f"s66-{i}", "def2-svp", "PBE0", "df") for i in (17, 24, 26)],
    "eri": [(a, "def2-svp", "PBE0", "eri") for a in ("toluene", "naphthalene")],
    "stack": [("s66-24", b, "PBE0", "df") for b in ("def2-svpd", "def2-tzvp")],
    "large": [(a, "6-31g*", "PBE0", "df") for a in ("estradiol", "strychnine", "tetrodotoxin")],
    "contacts": [
        (a, "def2-svp", "PBE0", "df")
        for a in ("salicylaldehyde-in", "salicylaldehyde-out", "betaine", "sodium-acetate")
    ],
    "m06grid": [("p-nitroaniline", "def2-svp", "M06-2X", "df")],
    "m06more": [("p-nitroaniline", "def2-svp", "M06-2X", "df")],
    "functionals": [
        ("iodobenzene", "def2-svp", "CAM-B3LYP", "df"),
        ("p-nitroaniline", "def2-svp", "WB97X", "df"),
        ("p-nitroaniline", "def2-svp", "M06-2X", "df"),
        ("iodobenzene", "def2-svp", "PBE0", "df"),
    ],
}


def environment():
    pools = [
        {k: p.get(k) for k in ("user_api", "internal_api", "version", "num_threads")}
        for p in threadpool_info()
    ]
    return dict(
        deltak=__version__,
        python=platform.python_version(),
        os=platform.system(),
        architecture=platform.machine(),
        numpy=np.__version__,
        scipy=scipy.__version__,
        h5py=h5py.__version__,
        pyscf=pyscf.__version__,
        libxc=dft.libxc.__version__,
        threads=lib.num_threads(),
        pools=pools,
    )


def digest(xyz):
    return sha256(xyz.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def system(name, data):
    root = (
        data
        if name.startswith("s66-") or name in {"estradiol", "strychnine", "tetrodotoxin"}
        else Path("examples")
    )
    xyz = root / f"{name}.xyz"
    if not xyz.is_file():
        raise FileNotFoundError(f"{xyz} missing. For S66, run examples/s66.py first.")
    return xyz


def problem(xyz, basis, memory=850):
    ecp = {"I": "def2-svp"} if xyz.stem == "iodobenzene" else {}
    mol = gto.M(
        atom=str(xyz),
        basis=basis,
        unit="Angstrom",
        charge=0,
        spin=0,
        verbose=0,
        max_memory=memory,
        ecp=ecp,
    )
    if ecp and sum(mol.atom_nelec_core(i) for i in range(mol.natm)) != 28:
        raise ValueError("incorrect iodine ECP")
    return mol


def summary(rows, methods):
    times = {m: [r["wall_s"] for r in rows if r["method"] == m] for m in methods}
    out = {}
    for m, ts in times.items():
        rr = [r for r in rows if r["method"] == m]
        out[m] = dict(
            median_s=median(ts),
            min_s=min(ts),
            max_s=max(ts),
            jk_median_s=median(r["jk_s"] for r in rr),
            speedup_native=median(times["native"]) / median(ts),
            vs_grid=median(times["grid"]) / median(ts) if "grid" in times else None,
            max_abs_dE_Eh=max(abs(r["dE_Eh"]) for r in rr),
            max_abs_dP_F=max(r["dP_F"] for r in rr),
            max_dipole_D=max(r["dDip_D"] for r in rr),
            max_grad=max(r["grad"] for r in rr),
            fallback=sum(r["accepted"] == "fallback" for r in rr),
            disabled=sum(r["disabled_reason"] is not None for r in rr),
            native_speeds_paired=[x / y for x, y in zip(times["native"], ts, strict=True)],
        )
    if "grid" in times:
        out["delta"]["grid_speeds_paired"] = [
            x / y for x, y in zip(times["grid"], times["delta"], strict=True)
        ]
    return out


def benchmark(spec, xyz, args, methods):
    name, basis, xc, target = spec
    rows, warm = [], []
    for run in range(-args.warmup, args.repeat):
        shift = run % len(methods)
        order = methods[shift:] + methods[:shift]
        block = {}
        for pos, mode in enumerate(order):
            gc.collect()
            tic = perf_counter()
            mol = problem(xyz, basis, args.memory)
            info, dm = solve(
                mol,
                method=mode,
                xc=xc,
                target=target,
                level=args.level,
                cheap=args.cheap,
                tail=args.tail,
                cap_mb=args.cap_mb,
                grad=args.grad,
                defect=args.defect,
                steps=args.steps,
                memory=args.memory,
            )
            info.update(wall_s=perf_counter() - tic, run=run, position=pos)
            block[mode] = info, dm
            print(
                f"{name} {basis} {target} {run} {mode} {info['wall_s']:.3f} s"
                f" {info['accepted']} {info['grad']:.3g}",
                flush=True,
            )
        base, d0 = block["native"]
        if run < 0:
            warm.append({m: block[m][0]["wall_s"] for m in methods})
            continue
        s = mol.intor_symmetric("int1e_ovlp")
        eig, u = np.linalg.eigh(s)
        root = (u * np.sqrt(eig)) @ u.T
        dip = mol.intor_symmetric("int1e_r", comp=3)
        for m in methods:
            info, d = block[m]
            if info["fine_points"] != base["fine_points"] or info["grad"] > args.grad:
                raise AssertionError("different target grid or failed acceptance test")
            dd = d - d0
            dp = root @ dd @ root
            dq = [float(-np.trace(dp[a:b, a:b])) for _, _, a, b in mol.aoslice_by_atom()]
            info.update(
                dE_Eh=info["energy"] - base["energy"],
                dP_F=float(np.linalg.norm(dp) * 0.5),
                delta_lowdin_e=dq,
                max_abs_lowdin_e=max(map(abs, dq)),
                dipole_D=(
                    2.541746473
                    * (mol.atom_charges() @ mol.atom_coords() - np.einsum("xij,ji->x", dip, d))
                ).tolist(),
                dDip_D=float(2.541746473 * np.linalg.norm(np.einsum("xij,ji->x", dip, dd))),
            )
            rows.append(info)
    result = summary(rows, methods)
    r = result["delta"]
    print(
        f"RESULT {name} {basis} {xc} {target} x{r['speedup_native']:.3f}"
        f" vs_grid {r['vs_grid']} max|dE| {r['max_abs_dE_Eh']:.3g}",
        flush=True,
    )
    return dict(
        name=name,
        xyz_sha256=digest(xyz),
        basis=basis,
        xc=xc,
        target=target,
        atoms=mol.natm,
        electrons=mol.nelectron,
        nao=mol.nao_nr(),
        ecp=mol.ecp,
        min_overlap=float(eig.min()),
        max_overlap=float(eig.max()),
        methods=methods,
        warmup_seconds=warm,
        summary=result,
        runs=rows,
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--suite", choices=SUITES, default="core")
    ap.add_argument("--index", type=int, nargs="+", help="optional one-based case indices")
    ap.add_argument("--s66-dir", "--data-dir", type=Path, default=Path("inputs"))
    ap.add_argument("--repeat", type=int, default=3)
    ap.add_argument("--warmup", type=int, default=1)
    ap.add_argument("--level", type=int, default=3)
    ap.add_argument("--cheap", type=int, default=0)
    ap.add_argument("--tail", type=float, default=8.0e-5)
    ap.add_argument("--grad", type=float, default=1.0e-5)
    ap.add_argument("--defect", type=float, default=1.0e-7)
    ap.add_argument("--steps", type=int, default=2)
    ap.add_argument("--memory", type=int, default=850)
    ap.add_argument("--cap-mb", type=float, default=384.0)
    ap.add_argument("--pair", action="store_true", help="native and delta only")
    ap.add_argument(
        "--witness", action="store_true", help="compare native, delta and the trace screen"
    )
    ap.add_argument(
        "--out", required=True, type=Path, help="folder with no conflicting output files"
    )
    args = ap.parse_args()
    cases = SUITES[args.suite]
    idx = args.index or range(1, len(cases) + 1)
    if args.repeat < 1 or args.warmup < 0 or any(not 1 <= i <= len(cases) for i in idx):
        ap.error("invalid counts or indices")
    methods = ["native", "delta"] if args.pair else ["native", "grid", "delta"]
    if args.witness:
        methods = ["native", "delta", "witness"]
    args.out.mkdir(exist_ok=True, parents=True)
    settings = {k: v for k, v in vars(args).items() if k not in {"out", "s66_dir", "index"}}
    lib.num_threads(1)
    with threadpool_limits(limits=1):
        for i in idx:
            path = args.out / f"{args.suite}-{i}.json"
            if path.exists():
                raise FileExistsError(path)
            xyz = system(cases[i - 1][0], args.s66_dir)
            report = benchmark(cases[i - 1], xyz, args, methods)
            with path.open("x", encoding="utf8") as fp:
                json.dump(
                    dict(environment=environment(), settings=settings, index=i, case=report),
                    fp,
                    indent=2,
                    allow_nan=False,
                )
                fp.write("\n")


if __name__ == "__main__":
    main()
