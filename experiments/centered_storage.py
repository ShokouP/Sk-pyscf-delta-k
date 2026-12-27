"""Decide a storage budget, optionally write and reload one centered product.

Run after fifth.py. With no --xyz this uses only small saved Gram matrices.
With --xyz it reconstructs the fields and materializes the specified distance.
No new interfragment four-center integrals are evaluated unless --direct is set.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from pyscf import gto, lib
from pyscf.data import nist
from threadpoolctl import threadpool_limits

import fifth
from deltak.centered import coupling, projected_storage, rank_one


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as fp:
        for chunk in iter(lambda: fp.read(1024**2), b""):
            digest.update(chunk)
    return digest.hexdigest()


def table(record, args):
    n = record["monomer"]["n"]
    g = np.asarray(record["full_gram"])
    result = []
    for row in record["rows"]:
        dist = row["distance_A"]
        radius = dist/nist.BOHR
        small = fifth.coefficients(record["mixed_coefficients"], radius)
        error = row["fifth_error_scaled_F"]
        if error >= row["decisions"][0]["centered_norm"]:
            result.append(dict(distance_A=dist, unresolved="ball includes zero"))
            continue
        fit = rank_one(g, small, error)
        data = dict(distance_A=dist, rank_one=fit, product_f32_MB=8*n*n/1.e6,
                    budgets=[])
        for b in row["decisions"]:
            k, r = b["k"], b["rank"]
            if not math.isclose(fit["norm"], b["centered_norm"], rel_tol=1.e-9):
                raise ArithmeticError("inconsistent norm")
            budget = projected_storage(
                n, r, fit["norm"], error, b["projected_norm"], b["projected_parallel"],
                diagonal_cap=r, rtol=args.rtol, cap_mb=args.cap_mb,
                word_bytes=args.word_bytes,
            )
            budget.update(k=k, two_cycles_MB=16*n*k*k*args.word_bytes/1.e6)
            data["budgets"].append(budget)
        result.append(data)
    return result


def direct(mol, data, axis, radius, p):
    n = data.n
    if n > 36:
        raise ValueError("direct mode requires n <= 36")
    other = mol.set_geom_(mol.atom_coords()+radius*axis, unit="Bohr", inplace=False)
    b = mol.nbas
    eri = (mol+other).intor("int2e", aosym="s1", shls_slice=(0, b, 0, b, b, 2*b, b, 2*b))
    a = data.c
    h = np.einsum("uvst,ui,vj,sa,tb->ijab", eri, a, a, a, a, optimize=True)
    h = h.reshape(n*n, n*n)
    identity = np.eye(n).ravel()/math.sqrt(n)
    h -= np.outer(identity, identity @ h)
    h -= np.outer(h @ identity, identity)
    pred = np.outer(p[0].ravel().astype(float), p[1].ravel().astype(float))
    return float(np.linalg.norm(h-pred)/np.linalg.norm(h))


def materialize(record, row, args):
    raw = args.xyz.read_bytes().replace(b"\r\n", b"\n")
    if hashlib.sha256(raw).hexdigest() != record["xyz_sha256"]:
        raise ValueError("geometry digest differs from the moment calculation")
    lines = raw.decode("utf-8-sig").splitlines()
    mol = gto.M(atom="\n".join(lines[2:]), basis=record["basis"], verbose=0)
    n = mol.nao
    if n != record["monomer"]["n"] or n > 4000 or (args.direct and n > 36):
        raise ValueError("invalid dimensions")
    data = fifth.Moments(mol)
    axes = np.asarray(record["axes"])
    np.testing.assert_allclose(axes.T@axes, np.eye(3), atol=1.e-10, rtol=0.)
    transforms, coeff, _, _ = fifth.plan(axes)
    np.testing.assert_allclose(coeff, record["mixed_coefficients"], rtol=0., atol=0.)
    fields = fifth.stream_fields(mol, data, transforms, record["tile_rows"])
    del data.r
    tri = np.tril_indices(n)
    g = fifth.orthonormalize(fields, data.c, tri)
    scales = np.sqrt(g.diagonal())
    diff = float(np.max(np.abs(g-np.array(record["full_gram"]))/np.outer(scales, scales)))
    if not diff < 1.e-9:
        raise ArithmeticError("new Gram differs from saved inputs")
    r = row["distance_A"]/nist.BOHR
    c = fifth.coefficients(coeff, r)
    fit = rank_one(g, c, row["rank_one"]["radius"])
    amp = fit["amplitude"]
    if amp <= 0:
        raise ValueError("no nonzero robust product at this separation")
    weights = np.asarray([fit["left"], fit["right"]])
    unscaled = weights @ fields
    del fields
    pair = np.stack([fifth.unpack(x, tri, n) for x in unscaled])
    del unscaled, tri
    norms = [float(np.linalg.norm(x)) for x in pair]
    np.testing.assert_allclose(norms, [1., 1.], atol=1.e-9, rtol=0.)
    # The exact product of these two fields would approximate H_c, in hartree.
    pair *= math.sqrt(amp/r**3)
    args.save.parent.mkdir(exist_ok=True, parents=True)
    with args.save.open("xb") as fp:
        np.save(fp, pair.astype(np.float32), allow_pickle=False)
    loaded = np.load(args.save, mmap_mode="r", allow_pickle=False)
    if loaded.shape != (2,n,n) or loaded.dtype != np.float32:
        raise ValueError("corrupt product")
    errors, norm, saved = [], [], []
    for x, y in zip(pair, loaded):
        errors.append(float(np.linalg.norm(x-y)))
        norm.append(float(np.linalg.norm(x)))
        saved.append(float(np.linalg.norm(y.astype(float))))
    rounding = (errors[0]*norm[1]+saved[0]*errors[1])*r**3/(fit["norm"]-fit["radius"])
    # Compare a nonzero contraction to the exact (unrounded) factors on
    # the same test densities, which are proportional to the factors.
    probe = coupling(loaded, pair[0], pair[1])
    expected = (norm[0]*norm[1])**2
    bound = fit["robust_relative_upper"]+rounding
    out = dict(
        distance_A=row["distance_A"], shape=list(loaded.shape), dtype=str(loaded.dtype),
        retained_bytes=loaded.nbytes, file_bytes=args.save.stat().st_size,
        file_sha256=sha(args.save), gram_max_scaled_diff=diff,
        unscaled_norms=norms, factor_differences_F=errors,
        rounding_relative_allowance=rounding,
        relative_upper_before_rounding=fit["robust_relative_upper"],
        relative_upper_after_rounding=bound, probe_relative_delta=abs(probe/expected-1.),
        feasible=bound <= args.rtol and loaded.nbytes <= args.cap_mb*1.e6,
    )
    if args.direct:
        out["direct_relative_F"] = direct(mol, data, axes[:, 0], r, loaded)
        if out["direct_relative_F"] > bound+1.e-7:
            raise ArithmeticError("direct residual above predicted limit")
    return out


def main(a):
    if a.out.exists() or (a.save and a.save.exists()):
        raise FileExistsError("use fresh output files")
    record = json.loads(a.input.read_text(encoding="utf8"))
    rows = table(record, a)
    report = dict(
        geometry=record["geometry"], basis=record["basis"], n=record["monomer"]["n"],
        input_sha256=sha(a.input), xyz_sha256=record["xyz_sha256"], rows=rows,
        scope="Conditional four-core exclusion with free one-body terms. "
              "Independent robust one-product construction. Ordinary floating point.",
    )
    if a.save:
        matches = [x for x in rows if x["distance_A"] == a.distance and "rank_one" in x]
        if len(matches) != 1:
            raise ValueError("choose a distance where the ball excludes zero")
        report["materialized"] = materialize(record, matches[0], a)
        print(report["materialized"])
    a.out.parent.mkdir(exist_ok=True, parents=True)
    with a.out.open("x", encoding="utf8") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--cap-mb", type=float, default=200.)
    p.add_argument("--word-bytes", type=int, default=2)
    p.add_argument("--rtol", type=float, default=.1)
    p.add_argument("--threads", type=int, default=4, choices=range(1,9))
    p.add_argument("--xyz", type=Path)
    p.add_argument("--save", type=Path, help="two monomer matrices in one NPY file")
    p.add_argument("--distance", type=float, default=80.)
    p.add_argument("--direct", action="store_true")
    opt = p.parse_args()
    if bool(opt.xyz) != bool(opt.save) or opt.direct and not opt.save:
        p.error("pass --xyz and --save together to build or check the product")
    lib.num_threads(opt.threads)
    with threadpool_limits(limits=opt.threads):
        main(opt)
