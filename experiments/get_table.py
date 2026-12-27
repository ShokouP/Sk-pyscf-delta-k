"""Save local intermediates for testing candidate representations, no downloads."""
import argparse
import time
from pathlib import Path
import sys
import json
import numpy as np

p = argparse.ArgumentParser()
p.add_argument("names", nargs="+")
p.add_argument("--inputs", type=Path, default=Path("inputs"))
p.add_argument("--out", type=Path, required=True)
args = p.parse_args()
args.out.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(Path.cwd()))
from bench import digest, problem, environment, lib, threadpool_limits
from audit import plain
from deltak.tda import _tensor

lib.num_threads(1)
with threadpool_limits(limits=1):
    for name in args.names:
        target = args.out / (name + ".npz")
        if target.exists():
            raise FileExistsError(target)
        ref = Path("results") / ("photo-" + name + ".json")
        s = json.loads(ref.read_text()) if ref.is_file() else {}
        basis = s.get("basis", "6-31g*")
        geom = (Path('examples') if name in ('formaldehyde', 'water', 'caffeine', 'toluene') else args.inputs) / (name + ".xyz")
        if s and digest(geom) != s["xyz_sha256"]:
            raise ValueError("different geometry")
        t = time.perf_counter()
        mol = problem(geom, basis, 1850)
        mf = plain(mol, "CAM-B3LYP", 2, "df", 1850)
        mf.conv_tol, mf.conv_tol_grad = 1.0e-11, 1.0e-7
        e = mf.kernel()
        if not mf.converged or (s and abs(e-s['scf_E_Eh'])>1e-7):
            raise ValueError("inconsistent ground state")
        co = np.ascontiguousarray(mf.mo_coeff[:, mf.mo_occ == 2])
        cv = np.ascontiguousarray(mf.mo_coeff[:, mf.mo_occ == 0])
        omega, long, short = mf._numint.rsh_and_hybrid_coeff(mf.xc, spin=0)
        h, _ = _tensor(mf.with_df, co, cv, short, False)
        if omega:
            with mf.with_df.range_coulomb(omega) as df:
                lr, _ = _tensor(df, co, cv, long-short, False)
                h += lr
                del lr
        o, v = co.shape[1], cv.shape[1]
        with target.open('xb') as f:
            np.savez(f, h=h, o=o, v=v, e=e, mo=mf.mo_coeff, occ=mf.mo_occ, eps=mf.mo_energy,
                     sha=digest(geom), basis=basis, name=name, environment=json.dumps(environment()))
        print(name, o, v, round(time.perf_counter()-t, 2), round(h.nbytes/1e6,2), flush=True)
        del h, mf, mol
