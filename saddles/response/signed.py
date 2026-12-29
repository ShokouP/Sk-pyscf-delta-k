# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Bound the signed XC orbital curvature by two moment records.

These are floating point experiments on conditional, exact arithmetic
inequalities. The budget counts projected sign-separated XC products.
Full ambient matrices are built separately as an audit. They are not used
when selecting measurements or endpoints.
"""

from pathlib import Path
import argparse
import numpy as np
import scipy.linalg as la
from pyscf import lib
from pyscf.dft import gen_grid
from full import molecule, molecular, prepare, write, configuration
from grid2 import parameters, kernel
from dense import packed_jk, transitions, native_action
from validate import room


def sym(X):
    return (X + X.T) * 0.5


def radius(X):
    return np.linalg.eigvalsh(sym(X))


def split_block(F, x):
    """Equilibrate the five physical features before the pointwise eigenproblem.
    x[a,g,t] is already normalized by the square root of the orbital gaps.
    """
    scale = np.sqrt(np.einsum("agt,agt->ag", x, x))
    scale[scale == 0] = 1
    U = F * scale[:, None, :] * scale[None, :, :]
    U = np.moveaxis(U, 2, 0)
    e, Q = np.linalg.eigh((U + U.transpose(0, 2, 1)) * 0.5)
    y = Q.transpose(0, 2, 1) @ (x / scale[:, :, None]).transpose(1, 0, 2)
    rows = y.reshape(-1, y.shape[-1])
    s = e.ravel()
    assert np.isfinite(y).all() and np.isfinite(e).all()
    for flag in (s > 0, s < 0):
        yield rows[flag] * np.sqrt(abs(s[flag]))[:, None]


def pieces(mf, C, no, gap):
    grid = mf.grids
    m = mf.mol
    typ, _ = parameters(mf)
    nt = 4 if typ == "GGA" else 5
    block = max(56, min(504, (700000 // (gap.size * nt * 56)) * 56))
    for j in range(0, len(grid.weights), block):
        room()
        w = grid.weights[j : j + block]
        mask = w != 0
        if not np.any(mask):
            continue
        coords = np.ascontiguousarray(grid.coords[j : j + block][mask])
        ao = mf._numint.eval_ao(
            m,
            coords,
            deriv=1,
            non0tab=gen_grid.make_mask(m, coords),
            cutoff=grid.cutoff,
        )
        U = ao @ C
        O = U[:, :, :no]
        B = transitions(U[:, :, no:], O, nt)
        B /= np.sqrt(gap.ravel())
        f = kernel(mf, typ, O, 2)[2][:nt, :nt]
        yield 4 * w[mask] * f, B


def moment(mf, C, no, gap, Y):
    """One grid sweep for signed trace and action. Never assemble the fine Gram."""
    k = gap.size
    tr = np.zeros(2)
    out = np.zeros((2, k, Y.shape[1]))
    kept = np.zeros(2, dtype=int)
    for D, B in pieces(mf, C, no, gap):
        for sign, L in enumerate(split_block(D, B)):
            kept[sign] += len(L)
            tr[sign] += np.sum(L**2)
            out[sign] += L.T @ (L @ Y)
    return out, tr, kept


def independent(mf, C, no, gap):
    """Audit only. Independent direct weighted bilinear form without splitting."""
    n = gap.size
    T = np.zeros((n, n))
    for D, B in pieces(mf, C, no, gap):
        T += B.reshape(-1, n).T @ np.einsum("ghp,hpt->gpt", D, B).reshape(-1, n)
    return sym(T)


def fit(Y, product, tr):
    k = Y.shape[0]
    if not Y.shape[1]:
        return np.zeros((k, k)), float(tr), 0
    V = sym(Y.T @ product)
    # Avoid retaining eigenvectors below the numerical cutoff. The trace
    # bound is then for the smaller observed subspace.
    val, U = np.linalg.eigh(V)
    mask = val > max(val[-1] * 1e-11, 1e-16)
    Z = product @ (U[:, mask] / np.sqrt(val[mask]))
    r = float(tr - np.sum(Z**2))
    if r < -1e-8:
        raise ArithmeticError("PSD residual lost")
    return Z @ Z.T, max(0.0, r), int(np.sum(mask))


def bound(D, S, Y, product, tr):
    # D is gap-normalized electronic curvature without XC.
    P, rp, kp = fit(Y, product[0], tr[0])
    N, rn, kn = fit(Y, product[1], tr[1])
    core = D + P - N
    # I is safe even if an ill-conditioned product has dropped a direction.
    J = np.eye(len(D))
    positive = J - Y @ Y.T if kp == Y.shape[1] else J
    negative = J - Y @ Y.T if kn == Y.shape[1] else J
    low = core - rn * negative
    high = core + rp * positive
    a = radius(low)[0]
    z = radius(high)[-1]
    margin = radius(S - low)[0]
    gap = radius(high - S)[0]
    if min(margin, gap) < -1e-7:
        raise ArithmeticError(("missed target", margin, gap))
    return dict(
        width_upper=float(z - a),
        lower=a,
        upper=z,
        positive=bool(a > 0),
        leftover=[rp, rn],
        ranks=[kp, kn],
        min_slack=[margin, gap],
        queries=Y.shape[1],
    )


def basis(method, D, G, rng, maxrank):
    if method == "random":
        Q = la.qr(rng.normal(size=(len(D), maxrank)), mode="economic")[0]
    elif method == "soft":
        Q = np.linalg.eigh(D)[1][:, :maxrank]
    elif method == "coulomb":
        Q = np.linalg.eigh(G)[1][:, ::-1][:, :maxrank]
    else:
        raise ValueError("basis")
    return np.ascontiguousarray(Q)


def coulomb(mf, C, no, g):
    # A density-fitting prior. The XC grid has not yet been accessed.
    G = np.zeros((len(g), len(g)))
    for row in mf.with_df.loop(blksize=96):
        room()
        B = (C[:, no:].T @ (lib.unpack_tril(row) @ C[:, :no])).reshape(len(row), -1) / g
        G += 4 * (B.T @ B)
    return sym(G)


def run(key, xc, lev, seed, methods):
    m = molecule(key)
    mf, info = molecular(m, xc, lev)
    C, e, occ = mf.mo_coeff, mf.mo_energy, mf.mo_occ
    no = int(sum(occ > 0))
    gap = e[no:, None] - e[:no]
    n = gap.size
    if n > 700:
        raise ValueError("audit limited to a small operator")
    sg = np.sqrt(gap.ravel())
    _, hyb = parameters(mf)
    V = packed_jk(mf, C, no, hyb, np.float64)[no**2 :, no**2 :]
    D = np.eye(n) + sym(V) / (sg[:, None] * sg[None, :])
    G = coulomb(mf, C, no, sg)
    # All choices and queries precede the full audit.
    ranks = sorted(
        set(
            [
                k
                for k in [0, 1, 2, 4, 8, 12, 16, 24, 32, 48, 64, 96, 128, 160, 192, 256]
                if k < n
            ]
            + [n // 2]
        )
    )
    ranks = [k for k in ranks if k <= max(1, n // 2)]
    rng = np.random.default_rng(seed)
    saved = {}
    for how in methods:
        Y = basis(how, D, G, rng, max(ranks))
        out, tr, count = moment(mf, C, no, gap, Y)
        saved[how] = (Y, out, tr, count)
    S = D + independent(mf, C, no, gap)
    y = radius(S)
    # Check the underlying physical operator on independent products.
    U = np.zeros((4, len(e), no))
    trial = rng.standard_normal((len(U), n))
    trial /= np.linalg.norm(trial, axis=1)[:, None]
    U[:, no:] = (trial / sg).reshape(len(U), *gap.shape)
    nat = native_action(mf, C, occ)(U)[:, no:].reshape(len(U), -1) / sg
    error = float(np.max(abs(S @ trial.T - (trial + nat).T)))
    assert error <= 1e-8
    scans = {}
    for how, (Y, out, tr, count) in saved.items():
        seq = [bound(D, S, Y[:, :k], out[:, :, :k], tr) for k in ranks]
        scans[how] = dict(
            first_positive=next((r["queries"] for r in seq if r["positive"]), None),
            tested=seq,
            traces=tr,
            terms=count,
        )
        print(
            key,
            xc,
            lev,
            how,
            "L,U",
            *(round(v, 5) for v in [y[0], y[-1]]),
            "first",
            scans[how]["first_positive"],
            "bounds",
            [(r["queries"], round(r["lower"], 4)) for r in seq],
            flush=True,
        )
    return dict(
        config=configuration(m, key, xc, lev, None, 3e-10),
        info=info,
        dimension=n,
        base=radius(D)[[0, -1]],
        target=y[[0, -1]],
        native_error=error,
        scans=scans,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--case", nargs="+", default=["formaldehyde"])
    p.add_argument("--xc", nargs="+", default=["PBE0", "M06-2X", "TPSSh"])
    p.add_argument("--level", type=int, default=0)
    p.add_argument(
        "--methods",
        nargs="+",
        choices=["coulomb", "soft", "random"],
        default=["coulomb", "soft", "random"],
    )
    p.add_argument("--seed", type=int, default=31870)
    p.add_argument("--save", type=Path)
    a = p.parse_args()
    prepare()
    rows = [run(k, x, a.level, a.seed, a.methods) for k in a.case for x in a.xc]
    if a.save:
        write(a.save, dict(cases=rows, seed=a.seed))
