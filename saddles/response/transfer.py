# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Restricted interfragment orbital response for the S66 uracil dimers.

All columns outside a chosen occupied-to-virtual sector are frozen.
The inverse below is for that restriction. No optical transitions are computed.
"""

from pathlib import Path
import argparse, hashlib
import numpy as np
import scipy.linalg as la
import pyscf
from pyscf import gto, lib, scf
from pyscf.dft import gen_grid
from full import prepare, room, write, norm
from probe import molecular, check, exact
from dense import transitions
from grid2 import kernel, parameters
from coordinates import xyz


def dimer(path, case, delta, basis="6-31g"):
    src = path / f"s66-{case}.xyz"
    geo = xyz(src)
    symbols, pts = zip(*geo, strict=True)
    assert len(pts) == 24 and all(
        sorted(q) == sorted("CCCCHHHHNNOO") for q in (symbols[:12], symbols[12:])
    )
    r = np.array(pts, dtype=float)
    s = r[12:].mean(axis=0) - r[:12].mean(axis=0)
    r[12:] += delta * s / la.norm(s)
    mol = gto.M(
        atom=list(zip(symbols, r, strict=True)),
        unit="Angstrom",
        basis=basis,
        verbose=0,
        max_memory=1050,
    )
    return mol, dict(
        case=case,
        extension_angstrom=delta,
        distance_angstrom=la.norm(s) + delta,
        basis=basis,
        input_sha256=hashlib.sha256(
            src.read_bytes().replace(b"\r\n", b"\n")
        ).hexdigest(),
    )


def centre(mol, xc, level):
    if xc != "RHF":
        return molecular(mol, xc, level, tol=2e-8)
    mf = scf.RHF(mol).density_fit()
    mf.max_memory = mf.with_df.max_memory = 1050
    mf.conv_tol_grad = 2e-8
    mf.conv_tol = 2e-12
    mf.chkfile = None
    mf.max_cycle = 80
    mf.conv_check = False
    mf.kernel(dm0=scf.hf.init_guess_by_minao(mol))
    n = mol.nelectron // 2
    C, V = mf.mo_coeff[:, :n], mf.mo_coeff[:, n:]
    E, F = exact(mf, C, mf.get_hcore())
    r, g = check(F, C, V)
    if not mf.converged or not r < 2.2e-8 or g <= 0:
        raise ArithmeticError(("SCF", r, g, mf.converged))
    return mf, dict(residual=r, gap=g, E=float(E))


def local_orbitals(mf, nocc=18, nvir=36):
    m = mf.mol
    ao = m.aoslice_by_atom()[12, 2]
    n = m.nelectron // 2
    sf, U = la.eigh(mf.get_ovlp())
    if sf.min() < 1e-7:
        raise ArithmeticError("AO metric")
    L = (U * np.sqrt(sf)) @ U.T
    C, V = mf.mo_coeff[:, :n], mf.mo_coeff[:, n:]
    assert n == 58 and m.nao == 2 * ao

    def part(W, idx, basis_energies, budget, take):
        B = (L @ W)[idx]
        p, P = la.eigh(B.T @ B)
        H = P[:, -budget:]
        e, Z = la.eigh(H.T @ (basis_energies[:, None] * H))
        out = W @ H @ Z[:, take]
        return (
            out,
            e[take],
            dict(
                selected_min=p[-budget],
                excluded_max=p[-budget - 1],
                diagonal_weights=np.sum(((L @ out)[idx]) ** 2, axis=0),
            ),
        )

    O, i, io = part(C, slice(None, ao), mf.mo_energy[:n], n // 2, slice(-nocc, None))
    A, a, iv = part(
        V, slice(ao, None), mf.mo_energy[n:], ao - n // 2, slice(None, nvir)
    )
    assert O.shape[1] == nocc and A.shape[1] == nvir
    gap = a[:, None] - i
    if gap.min() <= 0:
        raise ArithmeticError("Projected gap")
    return (
        O,
        A,
        gap,
        dict(
            occupied=i,
            virtual=a,
            occupied_weight=io,
            virtual_weight=iv,
            min_ao_metric=sf[0],
            gap_min=gap.min(),
            gap_max=gap.max(),
        ),
    )


def interaction(mf, O, A, rhf=False):
    o, v = O.shape[1], A.shape[1]
    k = o * v
    K = np.zeros((k, k))
    typ, hyb = ("HF", 1.0) if rhf else parameters(mf)
    for row in mf.with_df.loop(blksize=48):
        room()
        M = lib.unpack_tril(row)
        U = M @ O
        tran = (A.T @ U).reshape(len(M), k)
        J = tran.T @ tran
        K += 4 * J - hyb * J.reshape(v, o, v, o).transpose(0, 3, 2, 1).reshape(k, k)
        X = (A.T @ (M @ A)).reshape(len(M), v * v)
        Y = (O.T @ U).reshape(len(M), o * o)
        K -= hyb * (X.T @ Y).reshape(v, v, o, o).transpose(0, 2, 1, 3).reshape(k, k)
    info = dict(
        hybrid=hyb, df_only_norm=la.norm(K), aux_functions=mf.with_df.get_naoaux()
    )
    if not rhf:
        gr = mf.grids
        occupied = mf.mo_coeff[:, mf.mo_occ > 0]
        nt = 4 if typ == "GGA" else 5
        for j in range(0, len(gr.weights), 448):
            room()
            w = gr.weights[j : j + 448]
            keep = w != 0
            if not keep.any():
                continue
            w = w[keep]
            pts = np.ascontiguousarray(gr.coords[j : j + 448][keep])
            mask = gen_grid.make_mask(mf.mol, pts)
            ao = mf._numint.eval_ao(
                mf.mol, pts, deriv=1, non0tab=mask, cutoff=gr.cutoff
            )
            f = kernel(mf, typ, ao @ occupied, 2)[2][:nt, :nt]
            t = transitions(ao @ A, ao @ O, nt)
            z = np.einsum("acg,cgk->agk", 4 * w * f, t)
            K += t.reshape(-1, k).T @ z.reshape(-1, k)
        info["points"] = len(gr.weights)
    info.update(asym=norm(K - K.T), norm=la.norm(K))
    return (K + K.T) * 0.5, info


def normalized(mf, O, A, gap, rhf):
    K, info = interaction(mf, O, A, rhf)
    w = np.sqrt(gap.ravel())
    D = np.eye(len(w)) + K / w[:, None] / w[None, :]
    trial = np.random.default_rng(4711).normal(size=(5, len(w)))
    trial /= la.norm(trial, axis=1, keepdims=True)
    T = A @ (trial / w).reshape(len(trial), *gap.shape) @ O.T
    density = 2 * (T + T.transpose(0, 2, 1))
    # The native restricted action sees the full dimer ground-state density.
    vind = mf.gen_response(hermi=1)(density)
    z = (A.T @ vind @ O).reshape(len(trial), -1) / w
    dif = norm(trial @ D.T - trial - z)
    if dif >= 1e-8:
        raise ArithmeticError(("action", dif))
    ev = la.eigvalsh(D)
    if ev.min() <= 0:
        raise ArithmeticError(("unstable", ev.min()))
    W = la.solve(D, np.eye(len(w)), assume_a="pos")
    info.update(
        action_error=dif,
        trial_count=len(trial),
        seed=4711,
        lambda_min=ev.min(),
        lambda_max=ev.max(),
        inverse_check=norm(D @ W - np.eye(len(w))),
    )
    return D, (W + W.T) / 2, info


def paired(T, o, v):
    """Rows are occupied pairs, columns virtual pairs."""
    return T.reshape(v, o, v, o).transpose(1, 3, 0, 2).reshape(o * o, v * v)


def unpair(T, o, v):
    return T.reshape(o, o, v, v).transpose(2, 0, 3, 1).reshape(o * v, o * v)


def right_scaling(z, o, v):
    u, b, vh = la.svd(paired(z, o, v), full_matrices=False)

    def scale(M):
        s = la.svdvals(M)
        if s[-1] < 1e-6 * s[0] or s[0] == 0:
            return None
        return la.inv(M) * s[-1]

    r = scale(u[:, 0].reshape(o, o))
    t = scale(vh[0].reshape(v, v))
    if r is None or t is None:
        return None
    return np.kron(t, r)


def screen(z, denom, o, v, s=6, x=3, y=3):
    from atg_orbital import caps, orientation, POWER

    d = o * v
    ranks = caps(o, v, s, x, y)
    limits = [d, d, min(o * o, v * v), o, v, o, v, v, o, *([min(o, v)] * 4)]
    assert all(
        r >= n for j, (r, n) in enumerate(zip(ranks, limits, strict=True)) if j != 2
    )
    h = la.svdvals(paired(z, o, v))
    f = la.norm(z)
    c = min(
        1.0, orientation(z.reshape(v, o, v, o).transpose(1, 0, 3, 2)) / (np.sqrt(d) * f)
    )
    q = 2 * s * (x * y / d) ** POWER
    assert q < 1
    atg = max(0.0, c * np.sqrt(1 - q) - np.sqrt(q * (1 - c**2))) * f / denom
    rank = la.norm(h[ranks[2] :]) / denom
    return dict(
        atg=atg,
        elementary=rank,
        delta=atg - rank,
        separated=bool(atg - rank > 1e-7),
        caps=ranks,
        q=q,
        target=f,
        denominator=denom,
        cosine=c,
        first_singular=h[0],
        tail1=la.norm(h[1:]),
        targets={
            str(a): dict(atg=bool(atg > a + 1e-10), rank=bool(rank > a + 1e-10))
            for a in [1e-4, 1e-3, 1e-2]
        },
    )


def compare(W, o, v):
    assert (o, v) == (18, 36)
    h = v // 2
    eye = np.eye(v)
    first, last = eye[:, :h], eye[:, h:]
    tr = np.einsum("aibi->ab", W.reshape(v, o, v, o))
    _, Q = la.eigh(tr)
    hi = Q[:, ::-1][:, :h]
    lo = Q[:, :h]
    rows = {}
    for name, u, b in [
        ("fixed", first, first),
        ("pair", (first + last) / np.sqrt(2), (first - last) / np.sqrt(2)),
        ("eigen", (hi + lo) / np.sqrt(2), (hi - lo) / np.sqrt(2)),
    ]:
        L = np.kron(u, np.eye(o))
        R = np.kron(b, np.eye(o))
        if name != "fixed":
            assert norm(L.T @ R) < 1e-11
        Z = L.T @ W @ R
        if name == "fixed":
            Z -= np.eye(h * o)
        den = la.norm(L.T @ W)
        plain = screen(Z, den, o, h)
        rows[name] = plain
        S = right_scaling(Z, o, h)
        if S is not None:
            factor = la.svdvals(S)[0]
            assert abs(factor - 1.0) < 1e-9
            rows[name + "_scaled"] = screen(Z @ S, den * factor, o, h)
    return rows


def products(D, W, o, v):
    I = np.eye(len(D))
    denom = la.norm(W)
    results = {}
    for name, free in [
        ("fixed", I),
        (
            "damping",
            np.kron(np.eye(v), np.einsum("aiaj->ij", W.reshape(v, o, v, o)) / v),
        ),
    ]:
        target = W - free
        U, b, Vt = la.svd(paired(target, o, v), full_matrices=False)
        data = dict(
            tail72=la.norm(b[72:]), target_norm=la.norm(target), W_norm=denom, terms=[]
        )
        for k in [0, 1, 2, 3, 4, 8]:
            T = unpair((U[:, :k] * b[:k]) @ Vt[:k], o, v)
            H = free + T
            err = la.svdvals(I - D @ H)[0]
            assert abs(la.norm(W - H) - la.norm(b[k:])) < 1e-9
            data["terms"].append(
                dict(
                    k=k,
                    residual=err,
                    frobenius=la.norm(W - H),
                    coefficients=k * (o**2 + v**2),
                )
            )
        results[name] = data
    return results


def solve(directory, case, delta, xc, level=0, cache=None):
    room()
    m, c = dimer(directory, case, delta)
    mf, sc = centre(m, xc, level)
    c.update(
        xc=xc,
        level=level if xc != "RHF" else None,
        pyscf=pyscf.__version__,
        nao=m.nao,
        electrons=m.nelectron,
        auxbasis=mf.with_df.auxbasis,
    )
    O, A, gap, orb = local_orbitals(mf)
    D, W, op = normalized(mf, O, A, gap, xc == "RHF")
    if cache:
        cache.parent.mkdir(exist_ok=True, parents=True)
        with cache.open("xb") as f:
            np.savez(f, D=D, W=W, occupied=orb["occupied"], virtual=orb["virtual"])
    screens = compare(W, O.shape[1], A.shape[1])
    tests = products(D, W, O.shape[1], A.shape[1])
    return dict(
        config=c, orbitals=orb, scf=sc, operator=op, screens=screens, products=tests
    )


def run(inputs, output, cases, extensions, methods, level=0, cache=None):
    prepare()
    for method in methods:
        for case in cases:
            for delta in extensions:
                name = f"s66-{case}-plus{delta:g}-{method}-L{level}"
                dest = output / (name + ".json")
                if dest.exists():
                    raise FileExistsError(
                        "Use a new output directory or select only missing cases"
                    )
                result = solve(
                    inputs,
                    case,
                    delta,
                    method,
                    level,
                    cache / (name + ".npz") if cache else None,
                )
                write(dest, result)
                print(
                    name,
                    [
                        (k, float(f"{a['delta']:.5g}"))
                        for k, a in result["screens"].items()
                    ],
                    flush=True,
                )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--case", type=int, nargs="+", choices=[26, 17], default=[26, 17])
    p.add_argument("--extension", type=float, nargs="+", default=[0.0, 6.0])
    p.add_argument("--xc", nargs="+", choices=["RHF", "PBE0"], default=["RHF", "PBE0"])
    p.add_argument("--level", type=int, choices=range(6), default=0)
    p.add_argument(
        "--cache",
        type=Path,
        help="Optional local matrices for exploratory calculations",
    )
    a = p.parse_args()
    run(a.inputs, a.output, a.case, a.extension, a.xc, a.level, a.cache)
