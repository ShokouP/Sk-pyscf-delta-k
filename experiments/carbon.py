"""Direct four-center validation and a targeted neutral correction for beta-carotene.

Build after fifth.py and centered_storage.py. This is a fixed case study.
Atom numbering, orbital choice, orientation and basis matter. No SCF.
"""
import argparse
import json
import math
from pathlib import Path
import hashlib

import numpy as np
import pyscf
from pyscf import gto, lib
from pyscf.data import nist
import scipy.linalg as la
from threadpoolctl import threadpool_limits

from centered_storage import sha
from deltak.local import center, lift, restrict, svec


def chain(mol):
    pos = [i for i in range(mol.natm) if mol.atom_symbol(i) == "C"]
    bonds = {i: [] for i in pos}
    x = mol.atom_coords(unit="Angstrom")
    for i in pos:
        for j in pos:
            if 0. < np.linalg.norm(x[i]-x[j]) < 1.50:
                bonds[i].append(j)
    ends = [i for i in pos if len(bonds[i]) == 1]
    if len(ends) != 2 or any(len(bonds[i]) > 2 for i in pos):
        raise ValueError("geometry has no unique chain with the specified cutoff")
    order = [min(ends)]
    while True:
        nxt = [i for i in bonds[order[-1]] if i not in order]
        if not nxt:
            break
        order.extend(nxt)
    if len(order) != 22 or len([i for i in pos if bonds[i]]) != len(order):
        raise ValueError("unexpected chain length")
    return order


def select(mol, order, radial):
    # Original cc-pVQZ basis. Each carbon p shell has one contraction.
    ps = [s for s in mol._basis["C"] if s[0] == 1]
    if len(ps) != 4 or any(len(row) != 2 for s in ps for row in s[1:]):
        raise ValueError("unexpected carbon p basis")
    labels = mol.ao_labels(fmt=False)
    ids = []
    for atom in order:
        cols = [i for i,(a, _, label, component) in enumerate(labels)
                if a == atom and label.endswith("p") and component == "z"]
        if len(cols) != 4:
            raise ValueError("expected four p_z functions")
        ids.extend(cols[i] for i in radial)
    sub = gto.M(
        atom=[("C", mol.atom_coord(i)) for i in order], unit="Bohr",
        basis={"C": [ps[i] for i in radial]}, verbose=0,
    )
    if sub.nao != 3*len(ids) or sub.nbas != len(ids):
        raise ValueError("unexpected order of subbasis")
    s = mol.intor_symmetric("int1e_ovlp")
    sm = sub.intor_symmetric("int1e_ovlp")[2::3, 2::3]
    np.testing.assert_allclose(sm, s[np.ix_(ids,ids)], rtol=0., atol=2.e-12)
    v, u = la.eigh(sm)
    if v[0] <= 1.e-9:
        raise ValueError("ill-conditioned active orbitals")
    orth = (u/np.sqrt(v))@u.T
    eig, vec = la.eigh(s)
    if eig[0] <= 1.e-10:
        raise ValueError("ill-conditioned full basis")
    w = (vec @ (np.sqrt(eig)[:,None]*vec[ids,:].T)) @ orth
    np.testing.assert_allclose(w.T@w, np.eye(len(ids)), rtol=0., atol=1.e-8)
    return ids, sub, orth, w, sm


def integrals(sub, shift, tile):
    """Select z components after evaluating full angular shells."""
    other = sub.set_geom_(sub.atom_coords()+shift, unit="Bohr", inplace=False)
    both = sub+other
    m = sub.nbas
    i,j = np.tril_indices(m)
    z = np.arange(m)*3+2
    col = z[i]*(z[i]+1)//2+z[j]
    out = np.empty((len(i), len(i)))
    for lo in range(0, m, tile):
        hi = min(m, lo+tile)
        raw = both.intor("int2e", aosym="s2kl",
                         shls_slice=(lo, hi, 0, hi, m, 2*m, m, 2*m))
        raw = raw.reshape(3*(hi-lo), 3*hi, -1)
        for p in range(lo, hi):
            a = p*(p+1)//2
            out[a:a+p+1] = raw[3*(p-lo)+2, 2:3*(p+1):3][:, col]
        del raw
        if lo == 0 or hi == m or hi % (tile*4) == 0:
            print("active shells", hi, "/", m, flush=True)
    # Independent shell-quartet access on a small deterministic subset.
    rng = np.random.default_rng(3811)
    largest = 0.
    for p, q in rng.integers(0, len(i), size=(32,2)):
        ref = both.intor_by_shell("int2e", (int(i[p]), int(j[p]), m+int(i[q]), m+int(j[q])))
        largest = max(largest, abs(float(ref[2,2,2,2])-float(out[p,q])))
    if largest > 1.e-12 or not np.isfinite(out).all():
        raise ArithmeticError("selected shell check failed")
    return out, np.where(i == j, 1., math.sqrt(2.)), largest


def probes(sm, radial, ref, pred, after):
    # A uniform open chain on a single radial channel, orthonormalized
    # within that channel. Transitions are normalized orbital products.
    k = len(radial)
    j = radial.index(2) if 2 in radial else 0
    ids = np.arange(j, len(sm), k)
    e, u = la.eigh(sm)
    root = (u*np.sqrt(e))@u.T
    e, u = la.eigh(sm[np.ix_(ids, ids)])
    w = root[:,ids] @ ((u/np.sqrt(e))@u.T)
    n = len(ids)
    a = np.arange(1, n+1)
    chain_mo = np.sqrt(2/(n+1))*np.sin(np.pi*np.outer(a,a)/(n+1))
    orbitals = w @ chain_mo
    np.testing.assert_allclose(orbitals.T @ orbitals, np.eye(n), rtol=0., atol=2.e-10)
    tr, names = [], []
    for i in range(n//2-3, n//2):
        for j in range(n//2, n//2+3):
            x = np.outer(orbitals[:,i], orbitals[:,j])
            tr.append(svec((x+x.T)*.5))
            names.append([i+1, j+1])
    b = np.asarray(tr)
    conv = nist.HARTREE2WAVENUMBER
    values = [(b @ h @ b.T)*conv for h in (ref, pred, after)]
    x, y, z = values
    mask = abs(x)>1.e-6
    return dict(orbitals_one_based=names, threshold_cm_inverse=1.e-6,
                direct_cm_inverse=x.tolist(), rank_one_cm_inverse=y.tolist(),
                protected_cm_inverse=z.tolist(),
                max_abs_initial_cm_inverse=float(abs(x-y).max()),
                max_abs_protected_cm_inverse=float(abs(x-z).max()),
                compared=int(mask.sum()), sign_misses=int((mask & (x*y<0)).sum()))

def run(a):
    if a.save.exists() or a.out.exists():
        raise FileExistsError("use fresh output files")
    if a.radial != sorted(set(a.radial)):
        raise ValueError("use distinct radial indices in increasing order")
    raw = a.xyz.read_bytes().replace(b"\r\n", b"\n")
    data = json.loads(a.report.read_text(encoding="utf-8"))
    moments = json.loads(a.input.read_text(encoding="utf-8"))
    info = data["materialized"]
    if (hashlib.sha256(raw).hexdigest() != data["xyz_sha256"]
            or data["input_sha256"] != sha(a.input)
            or info["file_sha256"] != sha(a.pair) or data["basis"] != "cc-pvqz"):
        raise ValueError("inconsistent input data")
    p = np.load(a.pair, mmap_mode="r", allow_pickle=False)
    n = data["n"]
    d = info["distance_A"]
    r = d/nist.BOHR
    axis = np.asarray(moments["axes"])[:,0]
    row = next(x for x in data["rows"] if x["distance_A"] == d)
    mol = gto.M(atom="\n".join(raw.decode("utf-8-sig").splitlines()[2:]),
                basis=data["basis"], verbose=0)
    if n != 3880 or mol.nao != n or tuple(p.shape) != (2,n,n):
        raise ValueError("unexpected molecular dimensions")
    order = chain(mol)
    ids, sub, ortho, frame, sm = select(mol, order, a.radial)
    m = len(ids)
    eri, weights, check = integrals(sub, r*axis, a.tile)
    t = lift(ortho)
    eri *= weights[:, None]
    eri *= weights[None, :]
    target = t.T @ (eri @ t)
    del t, eri
    # Inputs A,B of the product are already quantized. The correction is
    # computed against those actual stored factors.
    ref = center(target, m)
    del target
    left, right = restrict(p, frame)
    pred = center(np.outer(left, right), m)
    delta = ref-pred
    a.save.parent.mkdir(exist_ok=True, parents=True)
    with a.save.open("xb") as fp:
        np.savez(fp, frame=frame, delta=delta.astype(np.float32))
    with np.load(a.save, allow_pickle=False) as ws:
        w, q = ws["frame"], ws["delta"]
    if not np.array_equal(frame, w):
        raise ArithmeticError("stored frame mismatch")
    err = float(la.norm(delta-q))
    original = float(la.norm(delta))
    minimum = (row["rank_one"]["norm"]-row["rank_one"]["radius"])/r**3
    scale = float(la.norm(ref))
    # The true ratio after a correction is bounded by Pythagoras.
    gain = original**2-err**2
    maximum = (row["rank_one"]["norm"]+row["rank_one"]["radius"])/r**3
    bound2 = info["relative_upper_after_rounding"]**2-gain/(maximum if gain >= 0 else minimum)**2
    if bound2 < 0.:
        raise ArithmeticError("inconsistent estimate")
    total = p.nbytes+w.nbytes+q.nbytes
    report = dict(
        geometry=data["geometry"], distance_A=d, xyz_sha256=data["xyz_sha256"],
        input_sha256=sha(a.input), report_sha256=sha(a.report),
        pair_sha256=sha(a.pair), correction_sha256=sha(a.save),
        numpy=np.__version__, pyscf=pyscf.__version__, threads=a.threads, tile=a.tile,
        atoms_one_based=[x+1 for x in order], radial_zero_based=a.radial,
        carbon_pz_zero_based_ids=ids, active_m=m, pairs=len(weights),
        active_min_overlap=float(la.eigvalsh(sm)[0]),
        frame_error_F=float(la.norm(w.T@w-np.eye(m))),
        direct_spotchecks=32, spotcheck_max_abs_Eh=check,
        active_centered_F_Eh=scale, initial_loss_F_Eh=original, final_loss_F_Eh=err,
        active_original_relative_F=original/scale, active_corrected_relative_F=err/scale,
        global_relative_upper=math.sqrt(bound2),
        retained_bytes=total, file_bytes=info["file_bytes"]+a.save.stat().st_size,
        frame_bytes=w.nbytes, delta_bytes=q.nbytes, product_bytes=p.nbytes,
        illustrative_probes=probes(sm, a.radial, ref, pred, pred+q),
        scope="Direct local check in the carbon p_z basis. Neutral correction fitted "
              "on this same block. Open-chain model probes, no state assignment. "
              "Global relative error is an estimate of a real-arithmetic upper bound.",
    )
    print({k:v for k,v in report.items() if isinstance(v, (int, float))}, flush=True)
    a.out.parent.mkdir(exist_ok=True, parents=True)
    with a.out.open("x", encoding="utf-8") as fp:
        json.dump(report, fp, indent=2, allow_nan=False)
        fp.write("\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for key in ("xyz", "input", "report", "pair", "save", "out"):
        ap.add_argument("--"+key, type=Path, required=True)
    ap.add_argument("--radial", type=int, nargs="+", choices=range(4), default=list(range(4)))
    ap.add_argument("--tile", type=int, choices=range(1,7), default=3)
    ap.add_argument("--threads", type=int, choices=range(1,9), default=4)
    args = ap.parse_args()
    lib.num_threads(args.threads)
    with threadpool_limits(limits=args.threads):
        run(args)
