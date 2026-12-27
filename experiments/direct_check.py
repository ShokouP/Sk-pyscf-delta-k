"""Test saved Kronecker factors directly against four-center Coulomb actions.

The held-out probes are generated only after a fixed product file is loaded.
All vectors are in symmetric orbital-pair coordinates with sqrt(2) scaling.
In exact arithmetic the lower-tail calculation is valid for independent
standard normals. Numerical estimates are not interval-certified.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import time


def lower_fraction(q,delta):
    lo,hi=0.,1.
    for _ in range(90):
        a=.5*(lo+hi)
        if q*(1.-a+math.log(a))/2.<=math.log(delta):
            lo=a
        else:
            hi=a
    return lo


def cli():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,required=True)
    p.add_argument("--pairs",type=Path,required=True)
    p.add_argument("--xyz",type=Path,default=Path("examples/caffeine.xyz"))
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--q",type=int,default=24)
    p.add_argument("--threads",type=int,default=4)
    p.add_argument("--delta",type=float,default=1e-6)
    p.add_argument("--seed",type=int,default=271227)
    a=p.parse_args()
    if a.out.exists() or not (0<a.delta<1 and 2<=a.q<=128 and 1<=a.threads<=8):
        p.error("bad parameters or output exists")
    return a


def checks(a,mol,c,r,item,base,seeds,delta):
    from pyscf.scf.jk import get_jk
    n=mol.nao
    z=mol.atom_coords(unit="Angstrom")+item["R_A"]*np.asarray(base["direction"])
    back=mol.set_geom_(z,unit="Angstrom",inplace=False)
    with np.load(r,allow_pickle=False) as file:
        l=file['left']
        v=file['right']
        if int(file['n'])!=n or str(file['format'])!='symmetric_sqrt2_weighted_tril':
            raise ValueError("wrong factors")
    nn=n*(n+1)//2
    if l.shape!=v.shape or l.shape[1]!=nn or not np.isfinite(l+v).all():
        raise ValueError("bad factor arrays")
    seed=np.random.default_rng(seeds)
    vec=np.vstack([pack(np.eye(n)),seed.standard_normal((a.q,nn))])
    matrices=c @ unpack(vec,n) @ c.T
    tick=time.perf_counter()
    j=np.asarray(get_jk((mol,mol,back,back),list(matrices),["ijkl,lk->ij"]*len(matrices),
                        aosym="s4",hermi=1))
    elapsed=time.perf_counter()-tick
    out=pack(c.T @ j @ c)
    model=(vec @ v.T) @ l
    dif=out-model
    dd=np.einsum("ki,ki->k",dif[1:],dif[1:])
    target_id=float(out[0]@vec[0])/n
    model_id=float(model[0]@vec[0])/n
    norm2=float(np.sum((l@l.T)*(v@v.T)))
    frac=lower_fraction(a.q,delta)
    err=math.sqrt(float(dd.mean())/frac)
    # Orthogonal projection away from the normalized identity pair.
    iddiff=target_id-model_id
    if err<abs(iddiff):
        raise ArithmeticError("observed identity error exceeds estimated norm bound")
    model_perp=math.sqrt(max(0.,norm2-model_id*model_id))
    perpendicular=model_perp+math.sqrt(max(0.,err*err-iddiff*iddiff))
    cosine=abs(target_id)/math.hypot(target_id,perpendicular)
    q=min(1.,item["screen"]["B"]/(n*n)**math.sqrt(.5))
    # Optimization over all admissible H's, retaining its exact trace.
    floor=max(0.,abs(target_id)*math.sqrt(1-q)-perpendicular*math.sqrt(q))
    product=nist.HARTREE2EV*floor/n*math.sqrt(2./(n+2))
    lo=math.hypot(target_id,max(0.,model_perp-math.sqrt(max(0.,err**2-iddiff**2))))
    hi=math.hypot(target_id,perpendicular)
    return dict(R_A=item["R_A"],factors_sha256=hashlib.sha256(r.read_bytes()).hexdigest(),
            model_rank=len(l),num_random=a.q,alpha=frac,delta=delta,action_s=elapsed,
            tr_over_n_Eh=target_id,model_tr_over_n_Eh=model_id,norm_model_Eh=math.sqrt(norm2),
            squared_residuals_Eh2=dd.tolist(), measured_rms_Eh=math.sqrt(float(dd.mean())),
            err_upper_Eh=err,norm_lower_Eh=lo,norm_upper_Eh=hi,upper_relative=err/lo,
            gamma_lower=cosine, network_q=q,
            crossed_min_abs_F_Eh=floor,crossed_min_rel_F=floor/hi,
            crossed_product_min_eV=product,crossed_response_min_eV=nist.HARTREE2EV*floor/n,
            general_pass_vs_pure_crossed=err/lo+1e-10<floor/hi)


def run(a):
    raw=a.xyz.read_bytes().replace(b"\r\n",b"\n")
    base=json.loads(a.input.read_text(encoding="utf8"))
    if hashlib.sha256(raw).hexdigest()!=base["sha256"] or not base['complete']:
        raise ValueError("geometry mismatch or incomplete input")
    mol=gto.M(atom="\n".join(raw.decode().splitlines()[2:]),basis=base["basis"],verbose=0)
    e,u=sla.eigh(mol.intor("int1e_ovlp"))
    c=(u/np.sqrt(e))@u.T
    if mol.nao!=base["n"] or e.min()<1e-9:
        raise ArithmeticError("basis mismatch or ill-conditioned")
    nrows=len(base["rows"])
    samples=np.random.SeedSequence(a.seed).spawn(nrows)
    output=dict(n=mol.nao,source_sha256=hashlib.sha256(a.input.read_bytes()).hexdigest(),
        xyz_sha256=base["sha256"],basis=base["basis"],model=base["model"],
        seed=a.seed,threads=lib.num_threads(),numpy=np.__version__,pyscf=pyscf.__version__,
        family_delta=a.delta, complete=False,rows=[])
    a.out.parent.mkdir(parents=True,exist_ok=True)
    with a.out.open("x",encoding="utf8") as fp:
        for i,t in enumerate(base["rows"]):
            result=checks(a,mol,c,a.pairs / f"pair-{i}.npz",t,base,samples[i],a.delta/nrows)
            output["rows"].append(result)
            output["complete"]=len(output["rows"])==nrows
            fp.seek(0)
            fp.write(json.dumps(output,indent=2,allow_nan=False)+"\n")
            fp.truncate()
            fp.flush()
            print(t["R_A"],"product max rel F",result["upper_relative"],
                  "crossed min rel F",result["crossed_min_rel_F"],
                  "min product eV",result["crossed_product_min_eV"],flush=True)


if __name__=="__main__":
    a=cli()
    for name in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[name]=str(a.threads)
    import numpy as np
    import scipy.linalg as sla
    import pyscf
    from pyscf import gto,lib
    from pyscf.data import nist
    from fragment import pack,unpack
    from threadpoolctl import threadpool_limits
    lib.num_threads(a.threads)
    with threadpool_limits(limits=a.threads):
        run(a)
