"""Neutral transition space of a translated copy from moments, without dimer integrals.

The orbitals are spectral combinations of the whole orthonormalized monomer
space. They are not restricted to a physical occupied or virtual subspace.
Run from a checkout. See BLOCK.md for the projection and the cubic error.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
import scipy
import pyscf
from pyscf import gto, lib
from pyscf.data import nist
from scipy.linalg import eigh
from threadpoolctl import threadpool_limits

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from deltak.atg import crossed, network_cost
from deltak.farfield import Moments
from deltak.neutral import _radial_blocks, _tail


def gram(factors):
    def dot(a, b):
        return np.einsum("ij,ij->", a, b)
    g = np.zeros((6, 6))
    for i, a in enumerate(factors):
        for j in range(i + 1):
            g[i, j] = g[j, i] = dot(a, factors[j])
    return g


def whiten(c, a):
    w = c.T @ a @ c
    w -= (np.trace(w)/len(w))*np.eye(len(w))
    return (w+w.T)*0.5


def product_features(mol, data):
    # Rotate coordinates so axis zero is the largest-variance eigenvector.
    axes = np.linalg.eigh(data.cov)[1][:, ::-1].copy()
    for v in axes.T:
        if v[abs(v).argmax()] < 0:
            v *= -1
    print("moments", data.n, data.lam, axes[:, 0].tolist(), flush=True)
    c = data.c
    fields = [whiten(c, np.einsum("x,xij->ij", v, data.r)) for v in axes.T]
    with mol.with_common_orig(data.center):
        rr = mol.intor("int1e_rr", comp=9)
    e, f, g = axes.T
    contractions = (1.5*np.outer(e, e)-0.5*np.eye(3), -np.outer(e, f), -np.outer(e, g))
    for mat in contractions:
        fields.append(whiten(c, np.einsum("x,xij->ij", mat.ravel(), rr)))
    del rr
    return axes, fields


def eigenspaces(fields):
    values, frames = eigh(fields[0])
    return values[::-1].copy(), frames[:, ::-1].copy()


def cross_gram(fields, frames, values, k):
    r = k*k
    if len(values) < 2*r or k < 2:
        raise ValueError("need a pair of k^2 dimensional orthogonal subspaces")
    u = (frames[:, :r] + frames[:, -r:])/math.sqrt(2)
    v = (frames[:, :r] - frames[:, -r:])/math.sqrt(2)
    err = max(np.linalg.norm(u.T@v), np.linalg.norm(u.T@u-np.eye(r)),
              np.linalg.norm(v.T@v-np.eye(r)))
    if err > 1.e-6:
        raise ArithmeticError("inaccurate spectral frames")
    blocks = [u.T @ h @ v for h in fields]
    expected = (values[:r]-values[-r:])/2
    check = float(np.linalg.norm(blocks[0]-np.diag(expected)))
    if check > 1.e-6 * np.linalg.norm(expected):
        raise ArithmeticError("inconsistent axial gap block")
    traces = np.array([np.trace(h) for h in blocks])
    return dict(k=k, rank=r, gram=gram(blocks).tolist(), traces=traces.tolist(),
                min_half_gap=float(np.min(expected)), max_half_gap=float(np.max(expected)),
                frame_defect_F=float(err), position_defect_F=check)

def envelope(mol, data):
    radial = _radial_blocks(mol, data.center, (data.c @ data.c.T)/data.n)
    # A finite radius grid suffices for every upper bound in BLOCK.md.
    knots = np.linspace(0., data.basis_radius + 52., 360)
    tails = _tail(radial, knots, 8)
    m2 = data.second
    m4 = data.fourth
    m6 = float(np.min(knots**2*m4 + tails[3]))
    m8 = float(np.min(knots**4*m4 + tails[4]))
    d4 = 2*m4 + 2*m2**2 + 4*np.sum(data.cov**2)
    cap = (2*m8 + (8*m2+48*np.linalg.norm(data.cov, 2))*m6
           + 70*m4**2 + 112*m4*math.sqrt(m6*m2))
    d8 = min(float(cap), float(np.min((2*knots)**4*d4 + 512*tails[4])))
    return knots, tails[4], dict(m6_upper=m6, m8_upper=m8, M8_upper=d8,
                                 M4=float(d4), M2=2*m2)


def remainder(data, r, knots, tail8, stats):
    # Bound in the scale R^3 H, including all four index positions.
    ok = 2*knots < r
    a = knots[ok]
    inner = stats["M8_upper"]/(r-2*a)**2
    outer = 4096*data.kinetic*tail8[ok]
    both = inner+outer
    j = int(np.argmin(both))
    return data.n/r*math.sqrt(both[j]), float(a[j])


def coefficient(r):
    a = np.zeros((6, 6))
    a[:3, :3] = np.diag([-2., 1., 1.])
    a[:3, 3:] = 3/r*np.eye(3)
    a[3:, :3] = -3/r*np.eye(3)
    return a


def norms(c, gram):
    return math.sqrt(float(np.sum((c @ gram @ c.T)*gram)))


def decision(full, projected, r, error):
    k = projected["k"]
    size = k*k
    cost = network_cost(crossed(2*k, k, k))
    q = min(1., cost/size**math.sqrt(2.))
    b = np.array(projected["gram"])
    tr = np.array(projected["traces"])
    c = coefficient(r)
    h = abs(float(tr @ c @ tr))/size
    length, target = norms(c, b), norms(c, full)
    loss = max(0., h*math.sqrt(1-q)-math.sqrt(max(0., length**2-h*h)*q))
    lower = max(0., 2*loss-error)
    return dict(
        k=k, rank=size, q=q, price=cost,
        projected_parallel=h, projected_norm=length, centered_norm=target,
        projected_cosine=h/length if length else None,
        projected_only_floor=loss/length if length else None,
        lower_F_Eh=lower/r**3,
        block_relative_lower=lower/(2*length+error) if length+error else None,
        centered_relative_lower=lower/(target+error) if target+error else None,
        cubic_centered_relative_upper=error/(target-error) if target>error else None,
        cubic_block_relative_upper=error/(2*length-error) if 2*length>error else None,
    )

def direct_check(mol, data, axis, r, fields):
    n = mol.nao
    if n > 36:
        raise ValueError("dense validation limited to small tests")
    c = data.c
    back = mol.set_geom_(mol.atom_coords()+r*axis, unit="Bohr", inplace=False)
    b = mol.nbas
    raw = (mol+back).intor("int2e", aosym="s1", shls_slice=(0, b, 0, b, b, 2*b, b, 2*b))
    h = np.einsum("uvst,ui,vj,sa,tb->ijab", raw, c, c, c, c, optimize=True)
    ix = np.arange(n)
    h[ix, ix, :, :] -= np.einsum("iiab->ab", h)/n
    h[:, :, ix, ix] -= (np.einsum("ijaa->ij", h)/n)[:, :, None]
    matrix = np.asarray(fields).reshape(6, -1)
    k = matrix.T @ coefficient(r) @ matrix
    actual = r**3 * h.reshape(n*n, n*n)
    return dict(residual_scaled_F=float(np.linalg.norm(actual-k)),
                residual_relative_F=float(np.linalg.norm(actual-k)/np.linalg.norm(actual)))


def main(a):
    if a.out.exists() or a.threads <= 0 or any(t in a.basis for t in ("\\", "/", ":")):
        raise ValueError("supply a fresh path, positive threads and a built-in basis")
    raw = a.xyz.read_bytes().replace(b"\r\n", b"\n")
    lines = raw.decode("utf-8-sig").splitlines()
    mol = gto.M(atom="\n".join(lines[2:]), basis=a.basis, verbose=0)
    if int(lines[0]) != mol.natm:
        raise ValueError("bad atom count")
    data = Moments(mol)
    axes, fields = product_features(mol, data)
    full = gram(fields)
    values, frames = eigenspaces(fields)
    options = a.k or [math.isqrt(mol.nao//2)]
    candidates = [cross_gram(fields, frames, values, k) for k in options]
    print("blocks", options, flush=True)
    del frames
    knots, tail8, stats = envelope(mol, data)
    out = dict(
        geometry=a.xyz.stem, xyz_sha256=hashlib.sha256(raw).hexdigest(), basis=a.basis,
        numpy=np.__version__, pyscf=pyscf.__version__, scipy=scipy.__version__,
        threads=lib.num_threads(), monomer=data.metadata(), axes=axes.tolist(),
        full_gram=full.tolist(), candidates=candidates, moments=stats, rows=[],
        scope="R^3 scaled norms except lower_F_Eh. Conditional ATG lower bounds. Floating-point estimates.",
    )
    for dist in a.distances:
        if not math.isfinite(dist) or dist <= 0:
            raise ValueError("need positive distances")
        r = dist/nist.BOHR
        err, cut = remainder(data, r, knots, tail8, stats)
        row = dict(distance_A=dist, cubic_error_scaled_F=err, cutoff_bohr=cut,
                   decisions=[decision(full, p, r, err) for p in candidates])
        if a.dense_check:
            row["direct"] = direct_check(mol, data, axes[:, 0], r, fields)
            if row["direct"]["residual_scaled_F"] > err+1.e-9:
                raise ArithmeticError("large cubic residual")
        out["rows"].append(row)
        print(dist, [(w["rank"], round(w["projected_cosine"], 4),
                      round(w["centered_relative_lower"], 4)) for w in row["decisions"]], flush=True)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with a.out.open("x", encoding="utf8") as fp:
        fp.write(json.dumps(out, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("xyz", type=Path)
    parser.add_argument("--basis", default="cc-pvqz")
    parser.add_argument("--k", type=int, nargs="+")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--distances", type=float, nargs="+",
                        default=[30., 40., 50., 60., 80., 100., 120., 150., 200., 300., 600.])
    parser.add_argument("--dense-check", action="store_true")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    lib.num_threads(args.threads)
    with threadpool_limits(limits=args.threads):
        main(args)
