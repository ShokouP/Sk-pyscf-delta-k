"""Coulomb block between two translated monomers without a full pair table.

Each orbital product density is fitted in its own Coulomb metric.
No variational or chemical accuracy of this double fit is presumed.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import time

import numpy as np
import scipy
import scipy.linalg as sla
import pyscf
from pyscf import gto,df,lib
from pyscf.data import nist
from threadpoolctl import threadpool_limits


def options():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xyz", type=Path, default=Path("examples/caffeine.xyz"))
    p.add_argument("--distances", type=float, nargs="+", default=[4.,6.,9.,12.])
    p.add_argument("--basis", default="def2-svp")
    p.add_argument("--auxbasis", default="def2-svp-jkfit")
    p.add_argument("--tol", type=float, default=0.001)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--model", type=int, nargs=3, default=[12,21,25])
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--direct", action="store_true")
    p.add_argument("--orbitals", type=Path)
    p.add_argument("--save", type=Path, help="Optional fresh directory for fitted products")
    p.add_argument("--dense-check", action="store_true", help="only for n<=48")
    a = p.parse_args()
    if a.out.exists() or (a.save and a.save.exists()):
        p.error("output exists")
    if (min(a.distances)<=0 or not 0<a.tol<1 or min(a.model)<1 or
            not 1<=a.threads<=8 or not all(map(math.isfinite,a.distances))):
        p.error("invalid distance, dimensions, tolerance or threads")
    return a


def pack(m):
    i,j = np.tril_indices(m.shape[-1])
    return m[...,i,j] * np.where(i==j,1.,math.sqrt(2.))


def unpack(v,n):
    i,j = np.tril_indices(n)
    a = np.empty((*v.shape[:-1],n,n))
    a[...,i,j] = a[...,j,i] = v * np.where(i==j,1.,1./math.sqrt(2.))
    return a


def eliminate(m,n,s,x,y):
    # Complex determinantal rank drops on both summands.
    caps = []
    p = min(s,x)
    for r in range(2*p+1):
        a,b = r//2,r-r//2
        caps.append((s-a)*(x-a)+(s-b)*(x-b))
    rank = 2*p
    rows = []
    for d in range(m):
        while rank and caps[rank-1] <= d:
            rank -= 1
        rows.append(min(n,rank*y))
    return min(rows),sum(rows)


def budget(n,triple,gamma,tol,norm):
    """Pure sum of opposite terms. Passing is never a feasibility certificate."""
    s,x,y = triple
    h=math.sqrt(.5)
    d=n*n
    cost=2*s*(x*y)**h
    g=max(0.,gamma*math.sqrt(1.-tol*tol)-tol*math.sqrt(max(0.,1.-gamma*gamma)))
    bound=d**h*g*g
    q=min(1.,cost/d**h)
    floor=max(0.,gamma*math.sqrt(1.-q)-math.sqrt(q*max(0.,1.-gamma*gamma)))
    cut=min(d,n*s*y,n*s*x)
    crossed=min(d,min(cut,x*y)+min(cut,min(s,n)**2*x*y))
    row=eliminate(n,n,s,x,y)
    col=eliminate(n,n,s,y,x)
    return dict(B=cost, required=bound, atg_reject=cost*(1.+1e-10)<bound,
                min_rel_F=floor, lower_response_eV=nist.HARTREE2EV*norm*floor/n,
                lower_product_eV=nist.HARTREE2EV*norm*floor/n*math.sqrt(2./(n+2)),
                full_cut=crossed, first_determinantal=row, second_determinantal=col,
                all_six_saturated=(s*x>=n and s*y>=n and crossed==d and min(row[0],col[0])==n),
                D=d*g*g, theorem="conditional square correlation bound, no extra terms")


def prepare(mol,aux,c):
    metric = aux.intor("int2c2e",hermi=1)
    chol = sla.cholesky(metric,lower=True)
    f = df.incore.aux_e2(mol,aux,aosym="s2ij")
    b = sla.solve_triangular(chol,f.T,lower=True)
    del f
    n=c.shape[1]
    for i in range(0,len(b),12):
        cols=b[i:i+12]
        t=lib.unpack_tril(np.ascontiguousarray(cols))
        cols[:] = pack(c.T @ (t @ c))
    g = b @ b.T
    ev,u = sla.eigh(g)
    if ev[0] < -1e-11*ev[-1]:
        raise ArithmeticError("bad Gram matrix")
    mask = ev > 1e-13*ev[-1]
    f = u[:,mask]*np.sqrt(ev[mask])
    inv = u[:,mask]/np.sqrt(ev[mask])
    tr = b @ pack(np.eye(n))
    return b,chol,g,f,inv,tr,dict(gram_dimension=len(g), retained=len(f.T),
              min_eig=float(ev[0]),max_eig=float(ev[-1]),gram_error_F=float(np.linalg.norm(g-f@f.T)))


def normalize(chol,z):
    return sla.solve_triangular(chol,sla.solve_triangular(chol,z,lower=True).T,lower=True).T


def error_norm(g,t):
    normsq=float(np.einsum("ij,ij->",g@t,t@g))
    if normsq < -1e-12:
        raise ArithmeticError("negative squared norm")
    return math.sqrt(max(0.,normsq))


def probes(mol,c,orbitals,key):
    n=mol.nao
    names=["first","middle","last"]
    w=np.eye(n)[:,[0,n//2,n-1]]
    if orbitals:
        with np.load(orbitals,allow_pickle=False) as o:
            if str(o["sha"])!=key:
                raise ValueError("different xyz")
            q=o["mo"]
            h=int(o["o"])
            w=np.column_stack((w,c.T @ mol.intor("int1e_ovlp") @ q[:,[h-1,h]]))
            names+=["HOMO","LUMO"]
    if np.max(abs(np.linalg.norm(w,axis=0)-1.))>1e-7:
        raise ValueError("non-unit probes")
    rho=pack(np.einsum("ik,jk->kij",w,w))
    dm=np.einsum("ik,jk->kij",c@w,c@w)
    return names,rho,dm


def direct(a,b,dm):
    from pyscf.scf.jk import get_jk
    vj=get_jk((a,a,b,b),list(dm),["ijkl,lk->ij"]*len(dm),aosym="s4",hermi=1)
    return np.einsum("kij,lij->kl",dm,vj)


def save_pair(file,left,right,n):
    with file.open("xb") as fp:
        np.savez(fp,left=left,right=right,n=n,format="symmetric_sqrt2_weighted_tril")


def products(z,g,b,f,inv,tol,norm):
    u,s,vt=sla.svd(f.T @ z @ f,full_matrices=False)
    tail=np.r_[np.cumsum(s[::-1]**2)[::-1],0.]
    k=max(1,int(np.flatnonzero(tail<=(norm*tol)**2)[0]))
    while True:
        l=(inv @ u[:,:k])*np.sqrt(s[:k])
        r=(inv @ vt[:k].T)*np.sqrt(s[:k])
        rel=error_norm(g,z-l@r.T)/norm
        if rel<=tol:
            break
        if k==len(s):
            raise ArithmeticError("Gram cutoff prevents tolerance")
        k=min(len(s),k+max(1,k//16))
    return l.T@b,r.T@b,dict(rank=k, rel_F=rel, restricted_tail=math.sqrt(tail[k])/norm,
               restricted_previous=math.sqrt(tail[k-1])/norm,
               captured_column_norm=float(np.linalg.norm(s)), leading_s=s[:12].tolist())


def run(a):
    start=time.perf_counter()
    raw=a.xyz.read_bytes().replace(b"\r\n",b"\n")
    key=hashlib.sha256(raw).hexdigest()
    mol=gto.M(atom="\n".join(raw.decode().splitlines()[2:]),basis=a.basis,verbose=0)
    aux=df.addons.make_auxmol(mol,a.auxbasis)
    n=mol.nao
    if a.dense_check and n>48:
        raise MemoryError("dense checks limited to n<=48")
    xyz=mol.atom_coords(unit="Angstrom")
    heavy=xyz[mol.atom_charges()>1]
    centered=heavy-heavy.mean(axis=0) if len(heavy)>=3 else xyz-xyz.mean(axis=0)
    direction=np.linalg.svd(centered,full_matrices=True)[2][-1]
    if direction[np.argmax(abs(direction))]<0:
        direction=-direction
    s=mol.intor("int1e_ovlp")
    e,u=sla.eigh(s)
    if e[0] < 1e-9:
        raise ValueError("ill-conditioned basis")
    c=(u/np.sqrt(e))@u.T
    names,rho,dm=probes(mol,c,a.orbitals,key)
    b,chol,g,f,inv,tr,gram=prepare(mol,aux,c)
    report=dict(geometry=a.xyz.stem,sha256=key,basis=a.basis,auxbasis=a.auxbasis,
           electrons=mol.nelectron, n=n,naux=aux.nao, direction=direction.tolist(),
           threads=lib.num_threads(),numpy=np.__version__,pyscf=pyscf.__version__,
           scipy=scipy.__version__, min_overlap=float(e[0]),gram=gram,
           prep_s=time.perf_counter()-start, probe_labels=names, model=a.model,
           dense_F64_MB=8*n**4/1e6, dense_F32_MB=4*n**4/1e6,
           symmetric_F32_MB=4*(n*(n+1)//2)**2/1e6, b_MB=b.nbytes/1e6,
           tol=a.tol, complete=False, rows=[])
    print("prepared",n,aux.nao,report["prep_s"],flush=True)
    a.out.parent.mkdir(parents=True,exist_ok=True)
    if a.save:
        a.save.mkdir(parents=True,exist_ok=False)
    with a.out.open("x",encoding="utf8") as fp:
        for i,dist in enumerate(a.distances):
            t=time.perf_counter()
            x2=xyz+dist*direction
            back=mol.set_geom_(x2,unit="Angstrom",inplace=False)
            aux2=df.addons.make_auxmol(back,a.auxbasis)
            z=normalize(chol,gto.intor_cross("int2c2e",aux,aux2))
            norm=error_norm(g,z)
            trace=float(tr@z@tr)
            gamma=abs(trace)/(n*norm)
            if not (0<=gamma<=1.):
                raise ArithmeticError("invalid cosine")
            screen=budget(n,a.model,gamma,a.tol,norm)
            u0=time.perf_counter()
            left,right,stat=products(z,g,b,f,inv,a.tol,norm)
            size=(left.nbytes+right.nbytes)/1.e6
            u1=time.perf_counter()
            charges=b@rho.T
            ref=charges.T@z@charges
            calc=(rho@left.T)@(right@rho.T)
            item=dict(R_A=dist,min_nuclear_A=float(np.min(np.linalg.norm(xyz[:,None]-x2,axis=2))),
                norm_F_Eh=norm,trace_Eh=trace,gamma=gamma,screen=screen,pre_screen_s=u0-t,
                compress_s=u1-u0,packed_coefficient_MB=size,compression=stat,
                fit_Eh=ref.tolist(),compressed_Eh=calc.tolist(),
                max_probe_compression_eV=float(np.max(abs(ref-calc))*nist.HARTREE2EV))
            if a.dense_check:
                full=b.T@z@b
                rel=np.linalg.norm(full-left.T@right)/np.linalg.norm(full)
                if abs(rel-stat["rel_F"])>1e-9 or abs(np.linalg.norm(full)-norm)>1e-8*norm:
                    raise ArithmeticError("dense discrepancy")
                item["dense_checked_rel_F"]=float(rel)
            if a.direct:
                tick=time.perf_counter()
                true=direct(mol,back,dm)
                item.update(direct_Eh=true.tolist(),direct_s=time.perf_counter()-tick,
                    max_probe_DF_eV=float(np.max(abs(ref-true))*nist.HARTREE2EV),
                    max_probe_total_eV=float(np.max(abs(calc-true))*nist.HARTREE2EV))
            if a.save:
                save_pair(a.save / f"pair-{i}.npz",left,right,n)
            report["rows"].append(item)
            report["complete"]=len(report["rows"])==len(a.distances)
            fp.seek(0)
            fp.write(json.dumps(report,indent=2,allow_nan=False)+"\n")
            fp.truncate()
            fp.flush()
            print("R,gamma,reject,rank,MB,rel,max error eV",dist,gamma,screen["atg_reject"],
                  stat["rank"],size,stat["rel_F"],item.get("max_probe_total_eV"),flush=True)


if __name__=="__main__":
    args=options()
    for var in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[var]=str(args.threads)
    lib.num_threads(args.threads)
    with threadpool_limits(limits=args.threads):
        run(args)
