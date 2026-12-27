"""Check the dense K cap, compute a singlet spectrum and recheck it with PySCF.

Run from the repository root. No downloads. The cap limits retained exchange
data, not Coulomb factors, grid, underlying DF integrals or temporary arrays.
"""
import argparse
from pathlib import Path
import os
import sys
import time
import json


def options():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--inputs", type=Path, required=True)
    ap.add_argument("--name", default="azobenzene")
    ap.add_argument("--basis", default="6-31+g*")
    ap.add_argument("--level", type=int, default=2)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--states", type=int, default=5)
    ap.add_argument("--memory", type=int, default=2600)
    ap.add_argument("--cap-mb", type=float, default=384.)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--vectors", type=Path, help="Save unit-normalized transition vectors")
    ap.add_argument("--save", type=Path)
    ap.add_argument("--load", type=Path)
    ap.add_argument("--method", choices=("sector", "packed", "dense", "native", "ground"), default="sector")
    return ap.parse_args()


def run(a):
    if a.threads < 1 or not 2 <= a.level <= 9 or a.cap_mb <= 0:
        raise ValueError("invalid resources")
    for target in (a.out, a.save, a.vectors):
        if target is not None:
            if target.exists():
                raise FileExistsError(target)
            target.parent.mkdir(parents=True, exist_ok=True)
    if a.load and a.save:
        raise ValueError("choose at most one orbital cache")
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "BLIS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[name] = str(a.threads)
    sys.path.insert(0, str(Path.cwd()))
    from bench import problem, lib, np, digest, environment, threadpool_limits
    from photo import planar_characters
    from audit import plain
    from deltak import tda
    from pyscf.data import nist
    lib.num_threads(a.threads)
    with threadpool_limits(limits=a.threads):
        xyz = a.inputs / (a.name + ".xyz")
        mol = problem(xyz, a.basis, a.memory)
        mf = plain(mol, "CAM-B3LYP", a.level, "df", a.memory)
        mf.conv_tol, mf.conv_tol_grad = 1e-11, 1e-7
        key = dict(sha=digest(xyz), basis=a.basis, xc=mf.xc, level=a.level)
        t = time.perf_counter()
        if a.load:
            with np.load(a.load, allow_pickle=False) as f:
                if key != json.loads(str(f['spec'])):
                    raise ValueError("orbitals do not match input")
                mf.mo_coeff, mf.mo_energy, mf.mo_occ = f["C"], f["eps"], f["occ"]
                mf.e_tot, mf.converged = float(f["E"]), True
                if not np.allclose(mf.mo_coeff.T @ mf.get_ovlp() @ mf.mo_coeff, np.eye(mol.nao), rtol=0.0, atol=1e-8):
                    raise ValueError("non-orthonormal orbitals")
                dm = mf.make_rdm1()
                v = mf.get_veff(mol, dm)
                g = np.linalg.norm(mf.get_grad(mf.mo_coeff, mf.mo_occ, mf.get_hcore()+v))
                if g > 1e-6 or abs(mf.energy_tot(dm=dm, vhf=v)-mf.e_tot)>1e-7:
                    raise ValueError("loaded ground state failed the native check")
        else:
            mf.kernel()
            if not mf.converged:
                raise ValueError("reference SCF failed")
            if a.save:
                with a.save.open("xb") as fp:
                    np.savez(fp, spec=json.dumps(key), C=mf.mo_coeff, eps=mf.mo_energy,
                             occ=mf.mo_occ, E=mf.e_tot)
        o, nv = int(sum(mf.mo_occ == 2)), int(sum(mf.mo_occ == 0))
        d = o * nv
        obs = dict(environment=environment(), geometry=a.name, **key,
                   nao=mol.nao, o=o, v=nv, dimension=d, dense_K_MB=d*d*4/1e6,
                   cap_mb=a.cap_mb, soft_memory=a.memory, ground_E_Eh=float(mf.e_tot),
                   reference_s=time.perf_counter()-t, reloaded=bool(a.load), method=a.method)
        print('reference', o, nv, obs["ground_E_Eh"], obs["reference_s"], flush=True)
        if obs["dense_K_MB"] > a.cap_mb:
            try:
                tda.PairResponse(mf, mode="fp32", cap_mb=a.cap_mb)
            except MemoryError as exc:
                if "projected K needs" not in str(exc):
                    raise
                obs["dense_refused"] = str(exc)
            else:
                raise AssertionError("dense table cap not enforced")
            print(obs["dense_refused"], flush=True)
        if a.method != "ground":
            mode = {"ground":"native","native":"native","sector":"always"}.get(a.method,"witness")
            layout = a.method if a.method in ("packed","sector") else "dense"
            row,u = tda.roots(mf,mode=mode,layout=layout,nstates=a.states,tol=5e-7,
                              cap_mb=a.cap_mb,validate=True,residual_limit=4e-6,table_rtol=1.e-6)
            if a.name=="azobenzene":
                row["parity"] = planar_characters(mf,u)
            row["residual_eV"] = (np.asarray(row["residual_Eh"])*nist.HARTREE2EV).tolist()
            row["orthogonality_F"] = float(np.linalg.norm(u.reshape(a.states,-1) @ u.reshape(a.states,-1).T - np.eye(a.states)))
            if row["orthogonality_F"] > 1e-6 or not np.all(np.isfinite(row["oscillator"])):
                raise ValueError("bad states")
            if a.vectors:
                with a.vectors.open("xb") as fp:
                    np.save(fp,u)
            obs["excited"] = row
            print(row["eV"],row["oscillator"],row["residual_Eh"],row["total_s"],flush=True)
        a.out.parent.mkdir(parents=True,exist_ok=True)
        with a.out.open("x",encoding="utf8") as fp:
            json.dump(obs,fp,indent=2,allow_nan=False)
            fp.write("\n")


if __name__ == "__main__":
    run(options())
