"""Neutral Coulomb blocks through degree five. See fifth.md.

Run from a checkout with this file under experiments/. Only --dense-check
evaluates two-electron integrals, and only for small bases.
"""

import argparse
from fractions import Fraction
import hashlib
from itertools import product
import json
import math
from pathlib import Path
import sys

import numpy as np
import pyscf
from pyscf import gto, lib
from pyscf.data import nist
import scipy
from scipy.linalg import eigh
from threadpoolctl import threadpool_limits

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from deltak.atg import crossed, network_cost
from deltak.farfield import Moments
from deltak.neutral import _radial_blocks, _tail


def powers(d):
    return [(i, j, d-i-j) for i in range(d, -1, -1)
            for j in range(d-i, -1, -1)]


def harmonics():
    """Integer coefficients of 8 h_j(x-y), omitting one-sided monomials."""
    terms = [p for d in range(1, 5) for p in powers(d)]
    pos = {p: i for i, p in enumerate(terms)}
    mats = np.zeros((4, len(terms), len(terms)), dtype=np.int64)
    # Coefficients of x**(j-2b) (y**2 + z**2)**b, in axial coordinates.
    for j, row in enumerate(((8, -4), (8, -12), (8, -24, 3), (8, -40, 15)), 2):
        for b, scale in enumerate(row):
            for t in range(b+1):
                p = (j-2*b, 2*t, 2*(b-t))
                for u in product(*(range(k+1) for k in p)):
                    v = tuple(x-y for x, y in zip(p, u))
                    if not sum(u) or not sum(v):
                        continue
                    factor = math.prod(math.comb(x, y) for x, y in zip(p, u))
                    mats[j-2, pos[u], pos[v]] += (
                        (-1)**sum(v) * scale * math.comb(b, t) * factor
                    )
    return mats


def row_basis(rows):
    """Small exact row reduction. Each pivot column is a coordinate vector."""
    a = [[Fraction(int(x)) for x in row] for row in rows if np.any(row)]
    piv = []
    for j in range(rows.shape[1]):
        k = len(piv)
        hit = next((i for i in range(k, len(a)) if a[i][j]), None)
        if hit is None:
            continue
        a[k], a[hit] = a[hit], a[k]
        a[k] = [x/a[k][j] for x in a[k]]
        for i in range(len(a)):
            if i != k and a[i][j]:
                a[i] = [x-a[i][j]*y for x, y in zip(a[i], a[k])]
        piv.append(j)
    return np.asarray(a[:len(piv)], dtype=float), piv


def rotation(d, axes):
    """Map the 3**d ordered Cartesian components to unique axial monomials."""
    a = axes.T
    transform = a
    for _ in range(d-1):
        transform = np.kron(transform, a)
    representatives = [
        sum(j * 3**(d-1-i) for i, j in enumerate(
            [h for h, count in enumerate(p) for _ in range(count)]
        )) for p in powers(d)
    ]
    return transform[representatives]


def plan(axes):
    mats = harmonics()
    basis, pivots, transforms = [], [], []
    start = 0
    for d, rank in enumerate((3, 5, 5, 3), 1):
        width = len(powers(d))
        sub = mats[:, :, start:start+width].reshape(-1, width)
        b, piv = row_basis(sub)
        if len(piv) != rank:
            raise ArithmeticError("unexpected harmonic dimension")
        basis.append(b)
        pivots.extend(start+i for i in piv)
        transforms.append(b @ rotation(d, axes))
        start += width
    basis = scipy.linalg.block_diag(*basis)
    reduced = mats[:, pivots, :][:, :, pivots].astype(float) / 8
    if not np.allclose(basis.T @ reduced @ basis, mats/8, atol=1.e-12, rtol=0):
        raise ArithmeticError("mixed polynomial reconstruction failed")
    return transforms, reduced, basis, pivots


def coefficients(reduced, radius):
    return np.einsum("d,dij->ij", radius**(-np.arange(4, dtype=float)), reduced)


def stream_fields(mol, data, transforms, rows):
    """Store each transformed field once, as an unweighted lower triangle."""
    n = data.n
    fields = np.empty((sum(len(b) for b in transforms), n*(n+1)//2))
    loc = mol.ao_loc_nr()
    offset = 0
    with mol.with_common_orig(data.center):
        for d, transform in enumerate(transforms, 1):
            dest = fields[offset:offset+len(transform)]
            offset += len(transform)
            start = 0
            for stop in range(1, mol.nbas+1):
                lo, hi = int(loc[start]), int(loc[stop])
                if hi-lo < rows and stop < mol.nbas:
                    continue
                if d == 1:
                    raw = data.r[:, lo:hi, :hi]
                else:
                    raw = mol.intor("int1e_"+"r"*d, comp=3**d,
                                    shls_slice=(start, stop, 0, stop))
                tile = np.einsum("ab,bij->aij", transform, raw)
                for i in range(lo, hi):
                    j = i*(i+1)//2
                    dest[:, j:j+i+1] = tile[:, i-lo, :i+1]
                del raw, tile
                start = stop
            print("AO degree", d, "fields", len(transform), flush=True)
    return fields


def unpack(row, tri, n):
    a = np.empty((n, n))
    a[tri] = row
    a[tri[1], tri[0]] = row
    return a


def remove_trace(a):
    a = (a+a.T)*0.5
    a.flat[::len(a)+1] -= np.trace(a)/len(a)
    return a


def orthonormalize(fields, c, tri):
    n = len(c)
    for row in fields:
        a = unpack(row, tri, n)
        b = remove_trace(c.T @ a @ c)
        row[:] = b[tri]
        del a, b
    i = np.arange(n)
    diagonal = fields[:, i*(i+3)//2]
    g = 2*(fields @ fields.T) - diagonal @ diagonal.T
    if not np.isfinite(g).all():
        raise ArithmeticError("non-finite field Gram")
    return g


def pair_frames(frames, k):
    r = k*k
    u = (frames[:, :r]+frames[:, -r:])/math.sqrt(2)
    v = (frames[:, :r]-frames[:, -r:])/math.sqrt(2)
    return u, v


def projected(fields, values, frames, k, tri):
    r, n = k*k, len(values)
    u, v = pair_frames(frames, k)
    defect = max(np.linalg.norm(u.T@v), np.linalg.norm(u.T@u-np.eye(r)),
                 np.linalg.norm(v.T@v-np.eye(r)))
    if not math.isfinite(defect) or defect > 1.e-6:
        raise ArithmeticError("bad spectral frames")
    blocks = np.empty((len(fields), r*r))
    for j, row in enumerate(fields):
        b = u.T @ unpack(row, tri, n) @ v
        blocks[j] = b.ravel()
    gap = (values[:r]-values[-r:])*0.5
    check = float(np.linalg.norm(blocks[0].reshape(r, r)-np.diag(gap)))
    if not math.isfinite(check) or check > 1.e-6 * np.linalg.norm(gap):
        raise ArithmeticError("inconsistent projected position")
    return dict(k=k, rank=r, gram=(blocks @ blocks.T).tolist(),
                traces=blocks[:, ::r+1].sum(axis=1).tolist(),
                min_half_gap=float(min(gap)), max_half_gap=float(max(gap)),
                frame_defect_F=float(defect), position_defect_F=check)


def moment_caps(data, knots, tails):
    """Bound radial moments via a quadratic majorant on each truncated ball."""
    m2, m4 = data.second, data.fourth
    var = m4-m2*m2
    if var <= 0:
        raise ArithmeticError("degenerate radial variance")
    m = {0: 1., 2: m2, 4: m4}
    use = knots**2 > m4/m2
    b = knots[use]**2
    c = (b*m2-m4)/(b-m2)
    w = (m2-c)/(b-c)
    for j in (6, 8, 10, 12):
        cap = float(np.min(knots**(j-4)*m4+tails[j//2]))
        if len(b):
            quadratic = (1-w)*c**(j//2)+w*b**(j//2)
            cap = min(cap, float(np.min(quadratic+tails[j//2, use])))
        m[j] = cap
    # For odd j these bound |E[X |X|^(j-1)]|, not E|X|^j.
    m[1] = 0.
    for j in (3, 5, 7, 9, 11):
        m[j] = math.sqrt(m[j-1]*m[j+1])
    m[3] = min(m[3], math.sqrt(m2*var))
    m[5] = min(m[5], math.sqrt(m2*max(0., m[8]-m4**2)))

    def chord(d):
        return math.fsum(math.comb(d, j)*m[j]*m[d-j] for j in range(d+1))

    m_pair4 = 2*m4 + 2*m2*m2 + 4*float(np.sum(data.cov**2))
    m_pair8 = min(chord(8), float(np.min((2*knots)**4*m_pair4+512*tails[4])))
    split = float(np.min((2*knots)**4*m_pair8+8192*tails[6]))
    cap = min(chord(12), split)
    if not math.isfinite(cap) or cap <= 0:
        raise ArithmeticError("invalid pair moment")
    return dict(monomer_even_upper={str(j): m[j] for j in range(0, 13, 2)},
                M4=m_pair4, M8_upper=m_pair8, M12_chord=chord(12),
                M12_split=split, M12_upper=cap)


def envelope(mol, data):
    radial = _radial_blocks(mol, data.center, (data.c @ data.c.T)/data.n)
    knots = np.linspace(0., data.basis_radius + 52., 360)
    tails = _tail(radial, knots, 12)
    return knots, tails[6], moment_caps(data, knots, tails)


def remainder(data, radius, knots, tail12, stats):
    """Squared error uses the mean of the two opposite denominators."""
    ok = 2*knots < radius
    a = knots[ok]
    r2, d2 = radius**2, (2*a)**2
    inner = stats["M12_upper"] * (r2+d2)/(r2-d2)**2
    outer = 65536*data.kinetic*tail12[ok]
    j = int(np.argmin(inner+outer))
    scale = data.n/radius**3
    error = scale*math.sqrt(inner[j]+outer[j])
    if not math.isfinite(error):
        raise ArithmeticError("invalid remainder")
    return dict(fifth_error_scaled_F=error, cutoff_bohr=float(a[j]),
                interior_scaled_F=scale*math.sqrt(inner[j]),
                exterior_scaled_F=scale*math.sqrt(outer[j]))


def norm(c, g):
    squared = float(np.sum((c @ g @ c.T)*g))
    if not math.isfinite(squared) or squared < 0:
        raise ArithmeticError("invalid model norm")
    return math.sqrt(squared)


def decision(full, block, radius, error, c):
    k, r = block["k"], block["rank"]
    price = network_cost(crossed(2*k, k, k))
    q = min(1., price/r**math.sqrt(2.))
    g, tr = np.asarray(block["gram"]), np.asarray(block["traces"])
    h = abs(float(tr @ c @ tr))/r
    length, target = norm(c, g), norm(c, full)
    if h > length*(1+1.e-9) or 2*length > target*(1+1.e-9):
        raise ArithmeticError("inconsistent projected norm")
    loss = max(0., h*math.sqrt(1-q)-math.sqrt(max(0., length**2-h*h)*q))
    lower = max(0., 2*loss-error)
    floor = lower/(target+error) if target+error else None
    upper = error/(target-error) if target > error else None
    return dict(k=k, rank=r, q=q, price=price,
                projected_parallel=h, projected_norm=length, centered_norm=target,
                projected_cosine=h/length if length else None,
                projected_only_floor=loss/length if length else None,
                lower_F_Eh=lower/radius**3,
                block_relative_lower=lower/(2*length+error) if length+error else None,
                centered_relative_lower=floor, fifth_centered_relative_upper=upper,
                fifth_block_relative_upper=error/(2*length-error) if 2*length > error else None,
                separated=bool(upper is not None and floor is not None and upper < floor))


def check_fields(mol, data, axes, basis, fields, tri):
    """Read all Cartesian components independently on small cases."""
    rows = []
    with mol.with_common_orig(data.center):
        for d in range(1, 5):
            raw = mol.intor("int1e_"+"r"*d, comp=3**d)
            for mat in np.einsum("pk,kij->pij", rotation(d, axes), raw):
                rows.append(remove_trace(data.c.T @ mat @ data.c))
    raw = np.asarray(rows).reshape(len(rows), -1)
    packed = np.asarray([unpack(row, tri, data.n).ravel() for row in fields])
    np.testing.assert_allclose(packed, basis @ raw, atol=2.e-8, rtol=2.e-8)
    # Check the polynomial convention independently of the mixed expansion.
    for x, y in (([1., 2., -3.], [2., -1., 1.]), ([-2., 1., 4.], [1., 0., 2.])):
        def values(z):
            return [math.prod(t**a for t, a in zip(z, p))
                    for d in range(1, 5) for p in powers(d)]

        def h(z):
            dist = np.linalg.norm(z)
            return [dist**j * scipy.special.eval_legendre(j, z[0]/dist)
                    for j in range(2, 6)]

        expected = np.asarray(h(np.subtract(x, y))) - h(x) - h(np.negative(y))
        actual = np.einsum("i,dij,j->d", values(x), harmonics()/8, values(y))
        np.testing.assert_allclose(actual, expected, atol=2.e-10, rtol=2.e-12)
    return raw, packed


def direct_check(mol, data, axis, radius, ref, frames, c, row):
    n = data.n
    if n > 36:
        raise ValueError("dense check limited to 36 spatial orbitals")
    raw, packed = ref
    model = packed.T @ c @ packed
    entire = coefficients(harmonics()/8, radius)
    np.testing.assert_allclose(model, raw.T @ entire @ raw, atol=2.e-8, rtol=2.e-8)
    other = mol.set_geom_(mol.atom_coords()+radius*axis, unit="Bohr", inplace=False)
    b = mol.nbas
    eri = (mol+other).intor("int2e", aosym="s1", shls_slice=(0, b, 0, b, b, 2*b, b, 2*b))
    a = data.c
    h = np.einsum("uvst,ui,vj,sa,tb->ijab", eri, a, a, a, a, optimize=True)
    h = radius**3*h.reshape(n*n, n*n)
    unit = np.eye(n).ravel()/math.sqrt(n)
    h -= np.outer(unit, unit @ h)
    h -= np.outer(h @ unit, unit)
    delta = h-model
    err = float(np.linalg.norm(delta))
    tolerance = 2.e-8 * max(1., np.linalg.norm(h))
    if not math.isfinite(err) or err > row["fifth_error_scaled_F"]+tolerance:
        raise ArithmeticError("direct centered residual exceeds bound")
    checks = []
    for stats in row["decisions"]:
        u, v = pair_frames(frames, stats["k"])

        def project(mat):
            return np.einsum("ijab,ip,jq,as,bt->pqst", mat.reshape((n,)*4),
                             u, v, u, v, optimize=True)

        projected_model = project(model)
        np.testing.assert_allclose(np.linalg.norm(model), stats["centered_norm"],
                                   atol=1.e-8, rtol=2.e-9)
        np.testing.assert_allclose(np.linalg.norm(projected_model), stats["projected_norm"],
                                   atol=1.e-8, rtol=2.e-9)
        parallel = abs(np.einsum("ppss->", projected_model))/stats["rank"]
        np.testing.assert_allclose(parallel, stats["projected_parallel"],
                                   atol=1.e-8, rtol=2.e-9)
        part = float(np.linalg.norm(project(delta)))
        if 2*part > err+tolerance:
            raise ArithmeticError("four-block residual check failed")
        checks.append(dict(k=stats["k"], block_residual_scaled_F=part))
    return dict(residual_scaled_F=err, centered_scaled_F=float(np.linalg.norm(h)),
                residual_relative_F=err/np.linalg.norm(h) if np.linalg.norm(h) else None,
                blocks=checks)


def main(a):
    if (a.out.exists() or not 1 <= a.threads <= 8 or not 1 <= a.tile_rows <= 128
            or any(t in a.basis for t in ("\\", "/", ":"))
            or any(not math.isfinite(d) or d <= 0 for d in a.distances)):
        raise ValueError("need a fresh output path, valid settings and built-in basis")
    raw = a.xyz.read_bytes().replace(b"\r\n", b"\n")
    lines = raw.decode("utf-8-sig").splitlines()
    mol = gto.M(atom="\n".join(lines[2:]), basis=a.basis, verbose=0)
    n = mol.nao
    if int(lines[0]) != mol.natm or n > 4000 or (a.dense_check and n > 36):
        raise ValueError("invalid atom count or basis too large for this mode")
    options = a.k or [math.isqrt(n//2)]
    if any(k < 2 or 2*k*k > n for k in options):
        raise ValueError("need k>=2 and n>=2*k*k")
    data = Moments(mol)
    axes = np.linalg.eigh(data.cov)[1][:, ::-1].copy()
    for axis in axes.T:
        if axis[np.argmax(abs(axis))] < 0:
            axis *= -1
    transforms, reduced, basis, pivots = plan(axes)
    print("monomer", n, "axis", axes[:, 0].tolist(), flush=True)
    fields = stream_fields(mol, data, transforms, a.tile_rows)
    del data.r
    tri = np.tril_indices(n)
    full = orthonormalize(fields, data.c, tri)
    print("orthonormal fields", len(fields), flush=True)
    values, frames = eigh(unpack(fields[0], tri, n))
    values, frames = values[::-1].copy(), frames[:, ::-1].copy()
    candidates = []
    for k in options:
        candidates.append(projected(fields, values, frames, k, tri))
        print("block", k*k, flush=True)
    if a.dense_check:
        ref = check_fields(mol, data, axes, basis, fields, tri)
    else:
        del frames
    del fields, tri
    knots, tail12, caps = envelope(mol, data)
    out = dict(
        geometry=a.xyz.stem, xyz_sha256=hashlib.sha256(raw).hexdigest(), basis=a.basis,
        numpy=np.__version__, pyscf=pyscf.__version__, scipy=scipy.__version__,
        threads=lib.num_threads(), tile_rows=a.tile_rows, monomer=data.metadata(),
        axes=axes.tolist(), pivots=pivots, mixed_coefficients=reduced.tolist(),
        full_gram=full.tolist(), candidates=candidates, moments=caps, rows=[],
        scope="R^3 scaled norms except lower_F_Eh. Conditional ATG lower bounds. "
              "Floating-point estimates without directed rounding.",
    )
    for dist in a.distances:
        radius = dist/nist.BOHR
        row = dict(distance_A=dist, **remainder(data, radius, knots, tail12, caps))
        c = coefficients(reduced, radius)
        row["decisions"] = [
            decision(full, p, radius, row["fifth_error_scaled_F"], c) for p in candidates
        ]
        if a.dense_check:
            row["direct"] = direct_check(mol, data, axes[:, 0], radius, ref, frames, c, row)
        out["rows"].append(row)
        print(dist, [(w["rank"], w["centered_relative_lower"],
                      w["fifth_centered_relative_upper"]) for w in row["decisions"]],
              flush=True)
    body = json.dumps(out, indent=2, allow_nan=False)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with a.out.open("x", encoding="utf-8") as fp:
        fp.write(body + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("xyz", type=Path)
    parser.add_argument("--basis", default="cc-pvqz")
    parser.add_argument("--k", type=int, nargs="+")
    parser.add_argument("--threads", type=int, choices=range(1, 9), default=4)
    parser.add_argument("--tile-rows", type=int, default=56)
    parser.add_argument("--distances", type=float, nargs="+",
                        default=[50., 60., 65., 70., 75., 80., 85., 90., 95., 100., 150.])
    parser.add_argument("--dense-check", action="store_true")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    lib.num_threads(args.threads)
    with threadpool_limits(limits=args.threads):
        main(args)
