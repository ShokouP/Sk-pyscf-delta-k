# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Moving-grid fixed-coefficient XC second derivatives and V^(1) Cocc.
Cartesian components are atom-major, in bohr. AO derivatives are spatial.
The grid of each owner translates with that nucleus, without rotation.
"""

import itertools
import sys
import numpy as np
from pyscf.dft import gen_grid, radi
from partition import partition, ROOT

sys.path.insert(0, str(ROOT.parent / "meta"))
from fifth import features, pull
from terminal import grid_info
from validate import room

TRIPLES = [
    t for k in range(4) for t in itertools.combinations_with_replacement(range(3), k)
]
J1 = np.array(
    [[TRIPLES.index(tuple(sorted((*c, u)))) for c in TRIPLES[:4]] for u in range(3)]
)
J2 = np.array(
    [
        [
            [TRIPLES.index(tuple(sorted((*c, u, v)))) for c in TRIPLES[:4]]
            for v in range(3)
        ]
        for u in range(3)
    ]
)


def parameters(mf):
    ni, g, m = mf._numint, mf.grids, mf.mol
    code = mf.xc
    typ = ni._xc_type(code)
    omega, _, k = ni.rsh_and_hybrid_coeff(code, spin=m.spin)
    if (
        typ not in ("GGA", "MGGA")
        or m.spin
        or m.cart
        or m.symmetry
        or m.has_ecp()
        or getattr(m, "_pseudo", None)
        or m.omega
        or mf.do_nlc()
        or omega != 0
        or ni.libxc.needs_laplacian(code)
        or mf.small_rho_cutoff != 0
        or g.becke_scheme is not gen_grid.original_becke
        or g.radii_adjust is not radi.treutler_atomic_radii_adjust
        or getattr(mf, "with_df", None) is None
        or getattr(mf, "only_dfj", False)
    ):
        raise ValueError(
            "Requires unpruned-density global (meta-)GGA DF-RKS, original Becke and Treutler correction"
        )
    return typ, float(k)


def kernel(mf, kind, phi, order):
    r = features(phi)
    a = 4 if kind == "GGA" else 5
    e, v, f = mf._numint.eval_xc_eff(mf.xc, r[:a], deriv=order, xctype=kind)[:3]
    if a == 4:
        v = np.vstack([v, np.zeros(len(e))])
        if order == 2:
            f = np.pad(f, ((0, 1), (0, 1), (0, 0)))
    if not (
        np.all(np.isfinite(e))
        and np.all(np.isfinite(v))
        and (order < 2 or np.all(np.isfinite(f)))
    ):
        raise ArithmeticError("nonfinite XC derivative")
    return e * r[0], v, f


def vary(phi, D):
    dq = np.empty((len(D), 5, phi.shape[1]))
    dq[:, :4] = np.einsum("ahgi,gi->ahg", D, phi[0])
    dq[:, 1:4] += np.einsum("hgi,agi->ahg", phi[1:], D[:, 0])
    dq[:, 4] = 0.5 * np.einsum("ahgi,hgi->ag", D[:, 1:], phi[1:])
    return 4 * dq


def vary_pull(w, D):
    y = np.empty_like(D)
    y[:, 0] = np.einsum("hg,ahgi->agi", w[:4], D)
    y[:, 1:] = w[None, 1:4, :, None] * D[:, :1]
    y[:, 1:] += 0.5 * w[None, 4:5, :, None] * D[:, 1:]
    return y


def pull_variation(dw, phi):
    y = np.empty((len(dw), 4, *phi.shape[1:]))
    y[:, 0] = np.einsum("ahg,hgi->agi", dw[:, :4], phi)
    y[:, 1:] = dw[:, 1:4, :, None] * phi[None, :1]
    y[:, 1:] += 0.5 * dw[:, 4:5, :, None] * phi[None, 1:]
    return y


def assemble(ao, C, phi, owner, sl, w, dw, H, eps, v, f, second):
    n = 3 * len(sl)
    occ = C.shape[1]
    P = ao[:4]
    z = pull(w * v, phi)
    vc = sum(P[h].T @ z[h] for h in range(4))
    index = slice(3 * owner, 3 * owner + 3)
    D = np.zeros((n, 4, len(w), occ))
    W = np.zeros((n, *C.shape)) if second else None
    ga = 4 * (z @ C.T) if second else None
    # Form the derivative of the occupied values by atom. For each grid point
    # the AO and point derivatives cancel on basis functions of the owner.
    for ia, (p, q) in enumerate(sl):
        if ia == owner:
            continue
        atom = slice(3 * ia, 3 * ia + 3)
        R = ao[:, :, p:q]
        for u in range(3):
            data = R[J1[u]]
            val = data @ C[p:q]
            D[3 * ia + u] -= val
            D[3 * owner + u] += val
            if second:
                fixed = sum(data[k].T @ z[k] for k in range(4))
                W[3 * ia + u, p:q] -= fixed
                W[3 * owner + u, p:q] += fixed
        if second:
            part = np.zeros((3, 3))
            for u in range(3):
                for r in range(u + 1):
                    part[u, r] = part[r, u] = sum(
                        np.einsum("gi,gi->", R[h], ga[k, :, p:q])
                        for k, h in enumerate(J2[u, r])
                    )
            H[atom, atom] += part
            H[index, index] += part
            H[atom, index] -= part
            H[index, atom] -= part
    dq = vary(phi, D)
    de = np.einsum("ahg,hg->ag", dq, v)
    G = dw @ eps + de @ w
    if second:
        # Explicit Hessian, at fixed coefficients, with both weight cross terms.
        Fdq = np.einsum("hkg,akg->ahg", f * w, dq)
        h1 = dw @ de.T
        H += h1 + h1.T
        H += dq.reshape(n, -1) @ Fdq.reshape(n, -1).T
        y = vary_pull(w * v, D)
        H += 4 * (D.reshape(n, -1) @ y.reshape(n, -1).T)
        # The right-hand sides of CPKS and the relaxation energy only require
        # the occupied action of the derivative of the AO potential.
        y += pull_variation(Fdq + dw[:, None] * v, phi)
        for h in range(4):
            W += P[h].T @ y[:, h]
    return vc, G, W


def xc2(mf, C, block=384, second=True, capture=None):
    kind, _ = parameters(mf)
    g = mf.grids
    m = mf.mol
    atoms, inv, adj, base = grid_info(g)
    p = 3 * m.natm
    if not 1 <= block <= 4096 or not (
        C.shape == (m.nao, m.nelectron // 2) and C.dtype == np.float64
    ):
        raise ValueError("coefficient dimensions or grid block size")
    sl = m.aoslice_by_atom()[:, 2:4]
    E = 0.0
    G = np.zeros(p)
    V = np.zeros_like(C)
    H = np.zeros((p, p)) if second else None
    W = np.zeros((p, *C.shape)) if second else None
    count = 0
    for owner in range(m.natm):
        room()
        table, vol = base[m.atom_symbol(owner)]
        for a in range(0, len(vol), block):
            R = np.ascontiguousarray(atoms[owner] + table[a : a + block])
            mask = gen_grid.make_mask(m, R)
            ao = mf._numint.eval_ao(
                m, R, deriv=3 if second else 2, non0tab=mask, cutoff=g.cutoff
            )
            phi = ao[:4] @ C
            eps, v, f = kernel(mf, kind, phi, 2 if second else 1)
            w, dw, H0 = partition(owner, atoms, R, vol[a : a + block], inv, adj, eps)
            if second and capture is not None:
                capture(mf, ao[:4], phi, w, f)
            vc, grad, W0 = assemble(ao, C, phi, owner, sl, w, dw, H0, eps, v, f, second)
            E += w @ eps
            V += vc
            G += grad
            count += len(R)
            if second:
                H += H0
                W += W0
    if second:
        err = np.max(abs(H - H.T))
        oo = C.T @ W
        skew = np.max(abs(oo - oo.transpose(0, 2, 1)))
        if max(err, skew) > 1e-8:
            raise ArithmeticError(("XC symmetry", err, skew))
        H = (H + H.T) / 2
    return dict(energy=E, gradient=G, vc=V, hessian=H, dvc=W, points=count)
