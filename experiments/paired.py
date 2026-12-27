"""Paired CPU controls for PBE0/def2-SVP exchange, 2026-12-27.

Run with PySCF, NumPy, SciPy, h5py and threadpoolctl on the import path.
    python -B paired.py --src SOURCE --threads 1 --repeat 4 --out toluene.json
    python -B paired.py --src SOURCE --case caffeine --threads 4 --out caffeine.json
SOURCE contains deltak/ and examples/. The workspace copy is the default.
Use --no-sgx for the four DF controls alone. Output files must be new.

The four DF solvers follow bench.py and deltak/solver.py. All have the same
full-grid DF-JK endpoint. In mixed, changed coarse densities trigger a full
FP32 K rebuild. In delta, the adaptive update and residual model are enabled.
Both can reuse an identical density and both refresh on fine calls.

SGX runs separately with PySCF sgx_fit(pjs=True), DF-J and seminumerical K.
It approximates the same hybrid functional by a different exchange operator.
Its returned density gets one DF-JK evaluation without relaxation, as do all
DF results. This diagnostic cannot establish SCF convergence for the DF target.
Only the four DF solvers enter paired speed ratios. Times include molecule
construction through density return, excluding imports, GC, diagnostics and I/O.
"""

import argparse
import gc
import hashlib
import json
import os
from pathlib import Path
import platform
from statistics import median
import sys
from time import perf_counter


HERE = Path(__file__).resolve().parent
DF_METHODS = ("native", "grid", "mixed", "delta")
# A four-period Williams design. Every complete quartet balances positions
# and immediate predecessors within the DF blocks.
ORDER = (0, 1, 3, 2)
BASIS, AUX, XC = "def2-svp", "def2-svp-jkfit", "PBE0"
PARAMS = dict(xc=XC, auxbasis=AUX, target="df", level=3, cheap=0, grad=1e-5,
              defect=1e-7, steps=2, tail=8e-5, memory=850, cap_mb=384.0)


def arguments():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--src", type=Path, default=HERE.parent)
    p.add_argument("--case", choices=("toluene", "caffeine"), default="toluene")
    p.add_argument("--threads", type=int, choices=(1, 4), default=1)
    p.add_argument("--repeat", type=int, default=3)
    p.add_argument("--warmup", type=int, default=1)
    p.add_argument("--no-sgx", action="store_true")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    if a.warmup < 0 or a.repeat < 1:
        p.error("require warmup >= 0 and repeat >= 1")
    if a.out.exists():
        p.error("output already exists")
    a.src = a.src.resolve()
    a.xyz = a.src / "examples" / (a.case + ".xyz")
    if not a.xyz.is_file() or not (a.src / "deltak" / "solver.py").is_file():
        p.error("check --src for deltak/solver.py and examples/*.xyz")
    return a


def configure(a):
    # bench.py forces one thread on import. Reproduce its setup here so a
    # four-thread run also sets the limits before loading the numeric stack.
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[key] = str(a.threads)
    os.environ["OMP_DYNAMIC"] = os.environ["MKL_DYNAMIC"] = "FALSE"
    sys.path.insert(0, str(a.src))
    global np, dft, gto, lib, deltak, threadpool_limits, threadpool_info
    import numpy as np
    from pyscf import dft, gto, lib
    import deltak
    from threadpoolctl import threadpool_limits, threadpool_info
    if Path(deltak.__file__).resolve().parent != (a.src / "deltak").resolve():
        raise ImportError("unexpected deltak package")
    lib.num_threads(a.threads)


def digest(path):
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def environment():
    import h5py
    import pyscf
    import scipy
    # Omit hostnames, usernames, environment dumps, pool paths and argv.
    pools = [{k: pool.get(k) for k in ("user_api", "internal_api", "version", "num_threads")}
             for pool in threadpool_info()]
    return dict(python=platform.python_version(), os=platform.system(),
                numpy=np.__version__, scipy=scipy.__version__, h5py=h5py.__version__,
                pyscf=pyscf.__version__, libxc=dft.libxc.__version__,
                deltak=deltak.__version__, threads=lib.num_threads(), pools=pools)


def molecule(xyz):
    return gto.M(atom=str(xyz), basis=BASIS, charge=0, spin=0, unit="Angstrom",
                 verbose=0, max_memory=PARAMS["memory"])


def run_df(xyz, method):
    t = perf_counter()
    mol = molecule(xyz)
    info, dm = deltak.solve(mol, method=method, **PARAMS)
    info["wall_s"] = perf_counter() - t
    # Never serialize arbitrary error text, including backend file names.
    if info["disabled_reason"] is not None:
        info["disabled_reason"] = "cache unavailable"
    return info, dm


def run_sgx(xyz, sgx_fit):
    """Separate DF-J/SGX-K solve with PySCF's optimized screened K path."""
    t = perf_counter()
    mol = molecule(xyz)
    mf = sgx_fit(dft.RKS(mol, xc=XC), auxbasis=AUX, pjs=True)
    mf.verbose, mf.chkfile, mf.small_rho_cutoff = 0, None, 0.0
    mf.max_memory = mf.with_df.max_memory = PARAMS["memory"]
    mf.max_cycle, mf.conv_check, mf.direct_scf = 60, False, True
    mf.conv_tol_grad = PARAMS["grad"]
    mf.conv_tol = min(1e-9, 10 * mf.conv_tol_grad**2)
    mf.grids.level = PARAMS["level"]
    sg = mf.with_df
    if not (sg.dfj and sg.optk):
        raise RuntimeError("DF-J/optimized SGX-K unavailable")
    sg.grids_level_i = sg.grids_level_f = 2
    last = {}
    mf.callback = lambda state: last.update(fock=state["fock"])
    en = float(mf.kernel())
    dm = np.asarray(mf.make_rdm1())
    grad = float(np.linalg.norm(mf.get_grad(mf.mo_coeff, mf.mo_occ, last["fock"])))
    wall = perf_counter() - t
    if not np.isfinite([en, grad]).all() or not np.isfinite(dm).all():
        raise FloatingPointError("nonfinite SGX result")
    return dict(method="sgx", target="DF-J/SGX-K", energy=en, grad=grad, wall_s=wall,
                converged=bool(mf.converged), cycles=int(mf.cycles),
                fine_points=len(mf.grids.weights), sgx_points=len(sg.grids.weights),
                sgx_level=2, pjs=True, direct_scf=bool(mf.direct_scf),
                direct_scf_tol=mf.direct_scf_tol, rebuild_nsteps=mf.rebuild_nsteps,
                fit_ovlp=bool(sg.fit_ovlp), use_opt_grids=bool(sg.use_opt_grids),
                sgx_tol_energy=sg.sgx_tol_energy, sgx_tol_potential=sg.sgx_tol_potential,
                bound_algo=sg.bound_algo, auxbasis=AUX), dm


def recheck(mol, dm, root, inv):
    """Reconstruct occupied/virtual subspaces from the untagged AO density.

    For P = S^(1/2) D S^(1/2) / 2, the spin-summed restricted gradient
    norm is 2 ||V^T F O||_F in orthonormal coordinates. O and V are the
    occupied and virtual eigenvectors of P. The gap uses the two diagonal
    blocks of this frozen F, with no orbital rotation or new SCF iteration.
    """
    t = perf_counter()
    mf = dft.RKS(mol, xc=XC).density_fit(auxbasis=AUX)
    mf.verbose, mf.chkfile, mf.small_rho_cutoff = 0, None, 0.0
    mf.direct_scf = False
    mf.max_memory = mf.with_df.max_memory = PARAMS["memory"]
    mf.grids.level = PARAMS["level"]
    d = np.asarray(dm)
    v = mf.get_veff(mol, d)
    h = mf.get_hcore()
    en = float(mf.energy_tot(dm=d, h1e=h, vhf=v))
    p, f = root @ d @ root / 2, inv @ (h + v) @ inv
    _, u = np.linalg.eigh(p)
    n = mol.nelectron // 2
    o, a = u[:, -n:], u[:, :-n]
    grad = float(2 * np.linalg.norm(a.T @ f @ o))
    gap = float(np.linalg.eigvalsh(a.T @ f @ a)[0] - np.linalg.eigvalsh(o.T @ f @ o)[-1])
    tr = float(abs(2 * np.trace(p) - mol.nelectron))
    idem = float(np.linalg.norm(p @ p - p))
    if not np.isfinite([en, grad, gap, tr, idem]).all():
        raise FloatingPointError("nonfinite DF check")
    return dict(energy_Eh=en, grad=grad, block_gap_Eh=gap, trace_error=tr,
                idempotency_F=idem, fine_points=len(mf.grids.weights),
                check_s=perf_counter() - t)


def inspect(row, dm, ref, d0, mol, root, inv, dip):
    gc.collect()
    check = recheck(mol, dm, root, inv)
    check["same_grid_size"] = check["fine_points"] == row["fine_points"] == ref["fine_points"]
    check["passes_point_tests"] = (
        check["same_grid_size"] and check["grad"] <= PARAMS["grad"]
        and check["block_gap_Eh"] > 0 and check["trace_error"] <= 1e-7
        and check["idempotency_F"] <= 1e-7
    )
    row["df_check"] = check
    check["dE_vs_native_Eh"] = check["energy_Eh"] - ref["df_check"]["energy_Eh"]
    check["solver_minus_df_at_same_D_Eh"] = row["energy"] - check["energy_Eh"]
    dd = dm - d0
    row["dP_F"] = float(np.linalg.norm(root @ dd @ root) / 2)
    row["dDip_D"] = float(2.541746473 * np.linalg.norm(np.einsum("xij,ji->x", dip, dd)))
    if row["method"] == "sgx":
        row["solve_plus_check_s"] = row["wall_s"] + check["check_s"]
        return
    row["dE_Eh"] = row["energy"] - ref["energy"]
    row["df_verified"] = (
        check["passes_point_tests"]
        and abs(check["solver_minus_df_at_same_D_Eh"]) <= 1e-8
        and abs(check["grad"] - row["grad"]) <= 1e-7
        and row["fine_backend"] == "df" and row["auxbasis"] == AUX
    )


def summary(rows):
    result = {}
    per = {m: [r for r in rows if r["method"] == m] for m in DF_METHODS}
    times = {m: [r["wall_s"] for r in rr] for m, rr in per.items()}
    for m, rr in per.items():
        ts = times[m]
        stats = dict(median_s=median(ts), min_s=min(ts), max_s=max(ts),
                     jk_median_s=median(r["jk_s"] for r in rr),
                     fallback=sum(r["accepted"] == "fallback" for r in rr),
                     disabled=sum(r["disabled_reason"] is not None for r in rr),
                     verified=sum(r["df_verified"] for r in rr),
                     max_abs_dE_Eh=max(abs(r["dE_Eh"]) for r in rr),
                     max_abs_rechecked_dE_Eh=max(abs(r["df_check"]["dE_vs_native_Eh"]) for r in rr),
                     max_dP_F=max(r["dP_F"] for r in rr), max_dipole_D=max(r["dDip_D"] for r in rr),
                     max_df_grad=max(r["df_check"]["grad"] for r in rr))
        stats["paired"] = {}
        for base in ("native", "grid", "mixed"):
            if base == m:
                continue
            # Keep all fallbacks in the timing. Suppress ratios on a failed
            # check or a disabled cache rather than selecting successful runs.
            if all(r["df_verified"] and r["disabled_reason"] is None for r in rr + per[base]):
                ratios = [a / b for a, b in zip(times[base], ts, strict=True)]
                stats["paired"][base] = dict(base_over_method=ratios, median_ratio=median(ratios),
                                              ratio_of_medians=median(times[base]) / median(ts))
        result[m] = stats
    return result


def save(fp, report):
    payload = json.dumps(report, allow_nan=False, indent=2) + "\n"
    fp.seek(0)
    fp.write(payload)
    fp.truncate()
    fp.flush()


def benchmark(a, fp):
    sgx_fit, state = None, "not_requested"
    if not a.no_sgx:
        try:
            from pyscf.sgx import sgx_fit
            state = "ready"
        except Exception as exc:
            state = "import_failed_" + type(exc).__name__
    mol = molecule(a.xyz)
    eig, u = np.linalg.eigh(mol.intor_symmetric("int1e_ovlp"))
    if eig[0] <= 1e-9:
        raise ArithmeticError("ill-conditioned overlap")
    root, inv = (u * np.sqrt(eig)) @ u.T, (u / np.sqrt(eig)) @ u.T
    dip = mol.intor_symmetric("int1e_r", comp=3)
    case = dict(name=a.case, xyz_sha256=digest(a.xyz), basis=BASIS, xc=XC, target="df",
                nao=mol.nao_nr(), electrons=mol.nelectron, atoms=mol.natm,
                methods=DF_METHODS, warmup=[], runs=[], summary={})
    sgx = dict(status=state, warmup=[], runs=[], summary={},
               scope="Separate DF-J/SGX-K SCF. Single DF-JK point at its density. No DF relaxation.")
    report = dict(complete=False, environment=environment(), case=case, sgx=sgx,
                  settings=dict(**PARAMS, requested_threads=a.threads, repeat=a.repeat,
                                warmup=a.warmup, sgx_requested=not a.no_sgx),
                  source_sha256=dict(control=digest(Path(__file__)),
                                     solver=digest(a.src / "deltak" / "solver.py"),
                                     exchange=digest(a.src / "deltak" / "exchange.py")))
    if report["environment"]["threads"] != a.threads:
        raise RuntimeError("PySCF thread setting mismatch")
    save(fp, report)
    for run in range(-a.warmup, a.repeat):
        bucket = "warmup" if run < 0 else "runs"
        block = {}
        for pos, i in enumerate(ORDER):
            mode = DF_METHODS[(i + run) % 4]
            gc.collect()
            info, dm = run_df(a.xyz, mode)
            info.update(run=run, position=pos)
            block[mode] = info, dm
            print(f"{a.case} {run} {mode} {info['wall_s']:.3f}s {info['accepted']}", flush=True)
        ref, d0 = block["native"]
        for mode in DF_METHODS:  # native recheck must precede the other checks
            info, dm = block[mode]
            inspect(info, dm, ref, d0, mol, root, inv, dip)
            case[bucket].append(info)
        if run >= 0:
            case["summary"] = summary(case["runs"])
        save(fp, report)  # preserve the DF block before entering optional SGX
        if sgx_fit is not None:
            gc.collect()
            try:
                row, ds = run_sgx(a.xyz, sgx_fit)
                row.update(run=run, position=4)
                inspect(row, ds, ref, d0, mol, root, inv, dip)
                json.dumps(row, allow_nan=False)
            except Exception as exc:
                sgx.update(status="failed_" + type(exc).__name__, failed_run=run)
                sgx_fit = None
                print("SGX", sgx["status"], flush=True)
            else:
                sgx[bucket].append(row)
                print(f"{a.case} {run} sgx {row['wall_s']:.3f}s "
                      f"converged={row['converged']} DF gradient={row['df_check']['grad']:.4g}",
                      flush=True)
            save(fp, report)
    if sgx_fit is not None:
        rr = sgx["runs"]
        sgx["status"] = "completed"
        sgx["summary"] = dict(
            converged=sum(r["converged"] for r in rr),
            df_point_passes=sum(r["df_check"]["passes_point_tests"] for r in rr),
            median_s=median(r["wall_s"] for r in rr),
            median_with_check_s=median(r["solve_plus_check_s"] for r in rr),
            max_df_grad=max(r["df_check"]["grad"] for r in rr),
            max_abs_df_dE_Eh=max(abs(r["df_check"]["dE_vs_native_Eh"]) for r in rr),
        )
    report["complete"] = True
    report["df_verified"] = all(r["df_verified"] for r in case["runs"])
    save(fp, report)
    print("DF verified", report["df_verified"], "SGX", sgx["status"], flush=True)
    if not report["df_verified"]:
        raise SystemExit("DF verification failed. See recorded diagnostics.")


def main():
    a = arguments()
    configure(a)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with threadpool_limits(limits=a.threads), a.out.open("x", encoding="utf8") as fp:
        benchmark(a, fp)


if __name__ == "__main__":
    main()
