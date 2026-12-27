"""Packed symmetry sectors for an xy-planar centrosymmetric singlet DF reference.

This experimental backend is a drop-in response for the TDA comparison script.
No point-group structural assumption is made about the quadrature response.
"""

import numpy as np
from pyscf import lib

from .tda import _pair_index


def parity(mf):
    mol = mf.mol
    xyz = mol.atom_coords()
    if mol.cart or np.max(np.abs(xyz[:, 2])) > 1e-8 or mol.spin or not mf.converged:
        raise ValueError("need converged planar closed-shell singlet and spherical AOs")
    dis = np.linalg.norm(xyz[:, None, :] + xyz[None, :, :], axis=2)
    idx = np.argmin(dis, axis=1)
    if (
        np.max(dis[np.arange(len(xyz)), idx]) > 1e-8
        or not np.array_equal(idx[idx], np.arange(len(xyz)))
        or not np.array_equal(mol.atom_charges()[idx], mol.atom_charges())
    ):
        raise ValueError("need inversion at origin")
    n = mol.nao
    perm = np.zeros(n, dtype=int)
    inv = np.empty(n)
    mirror = np.empty(n)
    slices = mol.aoslice_by_atom()[:, 2:]
    for a, (lo, hi) in enumerate(slices):
        b, c = slices[idx[a]]
        perm[lo:hi] = np.arange(b, c)
    loc = mol.ao_loc_nr()
    signs = ([1], [1, 1, -1], [1, -1, 1, -1, 1])
    for i in range(mol.nbas):
        l = mol.bas_angular(i)
        if l > 2:
            raise ValueError("s,p,d only")
        inv[loc[i] : loc[i + 1]] = (-1) ** l
        mirror[loc[i] : loc[i + 1]] = np.tile(signs[l], mol.bas_nctr(i))
    s = mf.get_ovlp()
    c = mf.mo_coeff
    code = np.zeros(c.shape[1], np.int32)
    errors = []
    for bit, (p, t) in enumerate(((perm, inv), (np.arange(n), mirror))):
        if not np.allclose(
            t[:, None] * s[np.ix_(p, p)] * t[None, :], s, rtol=1e-9, atol=1e-10
        ):
            raise ValueError("AO overlap is not invariant")
        u = c.T @ s @ (t[:, None] * c[p])
        sig = np.where(np.diag(u) < 0, -1.0, 1.0)
        delta = float(np.max(np.abs(u - np.diag(sig))))
        errors.append(delta)
        if delta > 1e-4:
            raise ValueError(f"orbitals mix parity sectors {delta:.3g}")
        code += (sig < 0).astype(np.int32) << bit
    return code[mf.mo_occ == 2], code[mf.mo_occ == 0], errors


def transformed(df, occ, vir, want_j):
    if df._cderi is None:
        df.build()
    p = df.get_naoaux()
    m, n = occ.shape[1], vir.shape[1]
    oo = np.empty((p, m * (m + 1) // 2))
    vv = np.empty((p, n * (n + 1) // 2))
    ov = np.empty((p, m * n)) if want_j else None
    i = 0
    for packed in df.loop(blksize=16):
        b = lib.unpack_tril(np.ascontiguousarray(packed))
        j = i + len(b)
        t = b @ occ
        oo[i:j] = lib.pack_tril(occ.T @ t)
        vv[i:j] = lib.pack_tril(vir.T @ (b @ vir))
        if want_j:
            ov[i:j] = (t.transpose(0, 2, 1) @ vir).reshape(j - i, m * n)
        i = j
    if i != p:
        raise ArithmeticError("bad auxiliary count")
    return oo, vv, ov


def build(mf, co, cv, so, sv):
    m, n = len(so), len(sv)
    io, iv = _pair_index(m), _pair_index(n)
    oi, oj = np.tril_indices(m)
    va, vb = np.tril_indices(n)
    a, b = so[oi] ^ so[oj], sv[va] ^ sv[vb]
    wi, wa = np.where(oi == oj, 1.0, 2.0), np.where(va == vb, 1.0, 2.0)
    k0, k1 = io.diagonal(), iv.diagonal()
    oi_idx = [np.flatnonzero(a == k) for k in range(4)]
    vi_idx = [np.flatnonzero(b == k) for k in range(4)]
    lut_o, lut_v = np.zeros(len(a), int), np.zeros(len(b), int)
    for t in range(4):
        lut_o[oi_idx[t]] = np.arange(len(oi_idx[t]))
        lut_v[vi_idx[t]] = np.arange(len(vi_idx[t]))
    omega, al, ash = mf._numint.rsh_and_hybrid_coeff(mf.xc, spin=0)
    if ash <= 0 or (omega and (omega <= 0 or al <= 0)):
        raise ValueError("unsupported exchange weights")
    u, v, ov = transformed(mf.with_df, co, cv, True)
    if omega:
        with mf.with_df.range_coulomb(omega) as df:
            ur, vr, _ = transformed(df, co, cv, False)
    blocks = []
    kept = lost = 0.0
    for t, (ix, jx) in enumerate(zip(oi_idx, vi_idx)):
        out = np.empty((len(ix), len(jx)))
        for lo in range(0, len(ix), 48):
            rows = ix[lo : lo + 48]
            h = (ash * u[:, rows].T) @ v
            if omega:
                h += ((al - ash) * ur[:, rows].T) @ vr
            out[lo : lo + len(rows)] = h[:, jx]
            powers = np.einsum("ij,ij,i->j", h, h, wi[rows])
            kept += float(powers[jx] @ wa[jx])
            lost += float(powers[b != t] @ wa[b != t])
        blocks.append(out)
    norm = np.sqrt(kept + lost)
    diag_o, diag_v = lut_o[k0], lut_v[k1]
    trace = float(blocks[0][np.ix_(diag_o, diag_v)].sum())
    left = blocks[0][:, diag_v].mean(axis=1)
    right = blocks[0][diag_o, :].mean(axis=0)
    right[diag_v] -= trace / (m * n)
    blocks[0][:, diag_v] -= left[:, None]
    blocks[0][diag_o, :] -= right[None, :]
    lo_mat, hi_mat = np.zeros_like(io, dtype=float), np.zeros_like(iv, dtype=float)
    ii = so[:, None] == so[None, :]
    aa = sv[:, None] == sv[None, :]
    lo_mat[ii] = left[lut_o[io[ii]]]
    hi_mat[aa] = right[lut_v[iv[aa]]]
    return (
        ov,
        lo_mat,
        hi_mat,
        blocks,
        lut_o[io],
        lut_v[iv],
        float(norm),
        trace,
        float(np.sqrt(lost)),
    )


class SectorResponse:
    """All sectors retained. Drop numerically forbidden K couplings only."""

    def __init__(self, mf, *, mode, cap_mb, table_rtol):
        if (
            mode != "always"
            or not np.isrealobj(mf.mo_coeff)
            or not np.isin(mf.mo_occ, [0, 2]).all()
        ):
            raise ValueError("need real occupied/virtual orbitals and mode=always")
        if (
            not getattr(mf, "with_df", None)
            or getattr(mf, "only_dfj", False)
            or mf.mol.symmetry
            or not np.isfinite(cap_mb)
            or cap_mb <= 0
            or not 0 < table_rtol < 1
        ):
            raise ValueError(
                "require DF-JK, symmetry=False, positive cap and table tolerance in (0,1)"
            )
        so, sv, err = parity(mf)
        self.o, self.v = m, n = len(so), len(sv)
        tags = (so[:, None] ^ sv).ravel()
        idx = [np.flatnonzero(tags == g) for g in range(4)]
        sizes = [len(p) for p in idx]
        table_bytes = 4 * sum(l * l for l in sizes)
        total_bytes = table_bytes + 8 * (m * m + n * n) + sum(p.nbytes for p in idx)
        if total_bytes > cap_mb * 1e6:
            raise MemoryError("retained sector K exceeds the requested cap")
        co = np.ascontiguousarray(mf.mo_coeff[:, mf.mo_occ == 2])
        cv = np.ascontiguousarray(mf.mo_coeff[:, mf.mo_occ == 0])
        ov, l, r, h, io, iv, norm, tr, loss = build(mf, co, cv, so, sv)
        self.ov, self.left, self.right = ov, l, r
        self.tables = []
        q2 = 0.0
        for z in idx:
            i, a = np.divmod(z, n)
            k = np.empty((len(z), len(z)), np.float32)
            for x in np.unique(so[i]):
                t = np.flatnonzero(so[i] == x)
                for y in np.unique(so[i]):
                    u = np.flatnonzero(so[i] == y)
                    sub = h[x ^ y][
                        io[i[t, None], i[None, u]], iv[a[t, None], a[None, u]]
                    ]
                    val = sub.astype(np.float32)
                    q2 += float(np.sum((sub - val) ** 2))
                    k[np.ix_(t, u)] = val
            self.tables.append((z, k))
        if (
            not np.isfinite(q2 + loss * loss)
            or np.sqrt(loss * loss + q2) > table_rtol * norm
        ):
            raise ArithmeticError(
                f"excessive projection or storage error {loss}, {q2}, {norm}"
            )
        self.stats = dict(
            dimension=m * n,
            occ=m,
            virtual=n,
            sector_dimensions=sizes,
            parity_max_errors=err,
            dense_equivalent_MB=4 * (m * n) ** 2 / 1e6,
            retained_K_MB=total_bytes / 1e6,
            sector_table_MB=table_bytes / 1e6,
            ov_MB=ov.nbytes / 1e6,
            K_F=norm,
            gamma=abs(tr) / (np.sqrt(m * n) * norm),
            forbidden_K_F=loss,
            storage_error_F=np.sqrt(q2),
            relative_representation_F=np.sqrt(loss * loss + q2) / norm,
            partial_traces="unconditional",
            dtype="float32",
            max_automatic_relative_error=table_rtol,
            layout="sector",
        )

    def __call__(self, z):
        if not np.isrealobj(z):
            raise ValueError("expected real vectors")
        x = np.asarray(z, dtype=np.float64).reshape(-1, self.o * self.v)
        j = (x @ self.ov.T) @ self.ov
        k = np.zeros_like(x)
        for t, h in self.tables:
            k[:, t] = np.ascontiguousarray(x[:, t], dtype=np.float32) @ h.T
        b = x.reshape(-1, self.o, self.v)
        k += (self.left @ b + b @ self.right).reshape(x.shape)
        return 2.0 * j - k
