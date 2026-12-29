"""Derivative and fine-grid checks at fixed RKS occupied orbitals.

A local CPU research path for nonrelativistic real molecular GGA hybrids.
No PySCF or frozen delta-k sources are changed. All response terms here are
those of the standard stationary Lagrangian evaluated at supplied orbitals.
"""

from __future__ import annotations
from time import perf_counter as now
import ctypes
from functools import lru_cache
import numpy as np
import scipy.linalg as la
from pyscf import lib
from pyscf.dft import numint, radi, gen_grid
from pyscf.grad import rhf as grad_hf
from pyscf.df.grad.rhf import _int3c_wrapper
from pyscf.ao2mo.outcore import balance_partition
from build import binary


@lru_cache(maxsize=1)
def kernels():
    c = ctypes.CDLL(str(binary()))
    real = np.ctypeslib.ndpointer(dtype=np.float64, flags=("C_CONTIGUOUS", "ALIGNED"))
    for op, ints, arrs in [(c.sk_cell, 3, 9), (c.sk_back, 3, 10), (c.sk_pull, 2, 5)]:
        op.argtypes = [ctypes.c_int] * ints + [real] * arrs
        op.restype = None
    return c


def parameters(mf):
    mol, grids = mf.mol, mf.grids
    if (
        mol.cart
        or mol.spin
        or getattr(mol, "_pseudo", None)
        or mol.has_ecp()
        or mol.symmetry
        or mol.omega
        or mf.do_nlc()
        or mf._numint._xc_type(mf.xc) != "GGA"
        or mf.small_rho_cutoff != 0
        or getattr(mf, "only_dfj", False)
    ):
        raise ValueError(
            "Need molecular real closed-shell GGA, no pruning by density or ECP"
        )
    w, lr, hyb = mf._numint.rsh_and_hybrid_coeff(mf.xc, spin=0)
    if w or not 0 < hyb <= 1:
        raise ValueError("Need a global hybrid")
    if (
        grids.becke_scheme is not gen_grid.original_becke
        or grids.radii_adjust is not radi.treutler_atomic_radii_adjust
    ):
        raise ValueError(
            "Only the original Becke rule with Treutler adjustment is implemented"
        )
    return hyb


def grid_info(grids):
    mol = grids.mol
    atoms = np.ascontiguousarray(mol.atom_coords(), dtype=float)
    disp = atoms[:, None, :] - atoms[None, :, :]
    dist = la.norm(disp, axis=2)
    np.fill_diagonal(dist, 1.0)
    if np.min(dist) < 1e-10:
        raise ValueError("Overlapping grid centers")
    rad = np.sqrt(grids.atomic_radii[radi._atomic_radii_charges(mol)]) + 1.0e-200
    rr = rad[:, None] * (1.0 / rad)
    adj = np.clip(0.25 * (rr.T - rr), -0.5, 0.5)
    atom_tab = grids.gen_atomic_grids(
        mol, grids.atom_grid, grids.radi_method, grids.level, grids.prune
    )
    return atoms, np.ascontiguousarray(1.0 / dist), np.ascontiguousarray(adj), atom_tab


def parts(grids, block=2688):
    mol = grids.mol
    c = kernels()
    atoms, inv, adj, tab = grid_info(grids)
    n = mol.natm
    if not 1 <= n < 10000 or not 1 <= block <= 100000:
        raise ValueError("Invalid size")
    for atom in range(n):
        points, vol = tab[mol.atom_symbol(atom)]
        for a in range(0, len(vol), block):
            xyz = np.ascontiguousarray(points[a : a + block] + atoms[atom])
            w = np.ascontiguousarray(vol[a : a + block])
            ng = len(xyz)
            dist = np.empty((n, ng))
            part = np.empty_like(dist)
            z = np.empty(ng)
            weight = np.empty(ng)
            c.sk_cell(n, ng, atom, atoms, xyz, w, inv, adj, dist, part, z, weight)

            def back(ew, grad):
                c.sk_back(
                    n,
                    ng,
                    atom,
                    atoms,
                    xyz,
                    ew,
                    inv,
                    adj,
                    dist,
                    part,
                    z,
                    np.empty_like(dist),
                    grad,
                )

            yield atom, xyz, weight, back


def density(ao, dm):
    # AO derivative slices are (grid, AO) column-major. Minimize data movement.
    z = np.ascontiguousarray(dm @ ao[0].T)
    rho = np.empty((4, len(ao[0])))
    for k in range(4):
        rho[k] = np.einsum("ig,gi->g", z, ao[k])
    rho[1:] *= 2.0
    return rho, z


def gather(mol, rows):
    return np.add.reduceat(rows, mol.aoslice_by_atom()[:, 2], axis=0)


def fused_xc(mf, dm, block=2688, need_fock=True):
    """Return weighted XC energy, AO potential, nuclear gradient, count."""
    mol = mf.mol
    n = mol.nao
    c = kernels()
    ni = mf._numint
    part_grad = np.zeros((mol.natm, 3))
    point_grad = np.zeros_like(part_grad)
    ao_grad = np.zeros((n, 3))
    force = np.empty_like(ao_grad)
    phi_mat = np.zeros_like(dm) if need_fock else None
    etot = 0.0
    visits = 0
    for ia, xyz, w, back in parts(mf.grids, block):
        ng = len(w)
        mask = gen_grid.make_mask(mol, xyz)
        ao = ni.eval_ao(mol, xyz, deriv=2, non0tab=mask, cutoff=mf.grids.cutoff)
        A = ao.transpose(0, 2, 1)
        if not A.flags.c_contiguous or A.shape != (10, n, ng):
            raise ValueError("Unexpected AO ordering")
        rho, left = density(ao, dm)
        exc, vxc = ni.eval_xc_eff(mf.xc, rho, 1, xctype="GGA")[:2]
        ew = np.ascontiguousarray(w * exc * rho[0])
        etot += ew.sum()
        back(ew, part_grad)
        wv = np.ascontiguousarray(w * vxc)
        assert wv.shape == (4, ng)
        # Full weighted AO derivative for the partial nuclear derivative.
        right = np.ascontiguousarray(dm @ numint._scale_ao(ao[:4], wv).T)
        c.sk_pull(n, ng, A, left, right, wv, force)
        ao_grad -= force
        point_grad[ia] += force.sum(axis=0)
        # Symmetric Fock contraction needs half of the scalar-density weight.
        if need_fock:
            wv[0] *= 0.5
            phi_mat += A[0] @ numint._scale_ao(ao[:4], wv)
        visits += ng
    return (
        etot,
        phi_mat + phi_mat.T if need_fock else None,
        part_grad + point_grad + gather(mol, ao_grad),
        visits,
    )


def df_jk(mf, C, hyb, need_fock):
    """One-sided, one-stream derivative of fitted 2J-alpha K.

    C has orthonormal occupied columns, with no occupation factor.  BPK is
    L^{-1} times the raw three-centre integrals for metric LL^T. The result
    includes the translation-induced auxiliary term and the metric derivative.
    """
    mol = mf.mol
    n, r = C.shape
    fit = mf.with_df
    if fit._cderi is None:
        fit.build()
    b, aux = fit._cderi, fit.auxmol
    if not isinstance(b, np.ndarray) or b.shape != (aux.nao, n * (n + 1) // 2):
        raise ValueError("Need full-rank in-core metric Cholesky DF")
    if aux.natm != mol.natm or not np.array_equal(aux.atom_coords(), mol.atom_coords()):
        raise ValueError("Auxiliary centers must move with corresponding atoms")
    naux = aux.nao
    L = la.cholesky(aux.intor("int2c2e", hermi=1), lower=True, check_finite=False)
    if np.min(np.diag(L)) <= 1.0e-10:
        raise ValueError("DF metric ill-conditioned")
    T = np.empty((naux, r, r))
    fock = np.zeros((n, n)) if need_fock else None
    blk = max(8, min(128, 6_000_000 // (n * n)))
    for a in range(0, naux, blk):
        sl = slice(a, a + blk)
        full = lib.unpack_tril(b[sl])
        Y = (full.reshape(-1, n) @ C).reshape(-1, n, r)
        T[sl] = C.T @ Y
        if need_fock:
            Z = Y.transpose(1, 0, 2).reshape(n, -1)
            fock -= hyb * (Z @ Z.T)
        del full, Y
    trace = np.trace(T, axis1=1, axis2=2)
    energy = 2.0 * (trace @ trace) - hyb * np.einsum("pij,pij", T, T)
    if need_fock:
        fock += lib.unpack_tril((2.0 * trace) @ b)
    R = la.solve_triangular(
        L, T.reshape(naux, -1), lower=True, trans="T", check_finite=False
    ).reshape(T.shape)
    R = (R + R.transpose(0, 2, 1)) * 0.5
    omega = -hyb * R
    v = np.arange(r)
    omega[:, v, v] += 2.0 * np.trace(R, axis1=1, axis2=2)[:, None]
    del T
    metric = omega.reshape(naux, -1) @ R.reshape(naux, -1).T
    del R
    gradP = 2.0 * np.einsum("xpq,pq->px", aux.intor("int2c2e_ip1", comp=3), metric)
    del metric
    gradAO = np.zeros((n, 3))
    ip1 = _int3c_wrapper(mol, aux, "int3c2e_ip1", "s1")
    loc = aux.ao_loc
    for sh0, sh1, width in balance_partition(loc, blk):
        lo, hi = loc[sh0], loc[sh1]
        assert hi - lo == width
        # libcint uses an electronic derivative on the first AO.
        grad = ip1((0, mol.nbas, 0, mol.nbas, sh0, sh1)).transpose(0, 3, 2, 1)
        assert grad.shape == (3, width, n, n)
        W = C @ omega[lo:hi] @ C.T
        pair = 4.0 * np.einsum("xpji,pij->pix", grad, W)
        gradAO -= pair.sum(axis=0)
        gradP[lo:hi] += pair.sum(axis=1)
        del W, grad, pair
    return energy, fock, gather(mol, gradAO) + gather(aux, gradP)


def one_electron(mf, C, F):
    mol = mf.mol
    obj = mf.nuc_grad_method()
    hgen = obj.hcore_generator(mol)
    g = grad_hf.grad_nuc(mol)
    d = 2.0 * C @ C.T
    for j in range(mol.natm):
        g[j] += np.einsum("hij,ij->h", hgen(j), d)
    S1 = obj.get_ovlp(mol)
    Foo = C.T @ F @ C
    W = C @ (Foo + Foo.T) @ C.T
    return g - gather(mol, 2.0 * np.einsum("hij,ij->ih", S1, W))


def projected(mf, C, h, Fknown=None):
    """No repeated use of an old Fock at a new density. If given Fknown,
    it must be the original target F evaluated on exactly the input C."""
    hyb = parameters(mf)
    dm = 2.0 * C @ C.T
    t = now()
    ex, V, gxc, points = fused_xc(mf, dm, need_fock=Fknown is None)
    u = now()
    ej, J, g2 = df_jk(mf, C, hyb, Fknown is None)
    v = now()
    F = h + V + J if Fknown is None else Fknown
    grad = one_electron(mf, C, F) + gxc + g2
    energy = mf.energy_nuc() + np.einsum("ij,ij", h, dm) + ex + ej
    return (
        energy,
        F,
        grad,
        dict(xc_s=u - t, jk_s=v - u, other_s=now() - v, points=points),
    )


def stationary(mf, C, V, F):
    """Run the unmodified target gradient at exactly the given subspaces."""
    eo, R = la.eigh(C.T @ F @ C)
    ev, W = la.eigh(V.T @ F @ V)
    mf.mo_coeff = np.hstack((C @ R, V @ W))
    mf.mo_energy = np.r_[eo, ev]
    mf.mo_occ = np.r_[np.full(len(eo), 2.0), np.zeros(len(ev))]
    obj = mf.nuc_grad_method()
    obj.grid_response = True
    if getattr(mf, "with_df", None) is not None:
        obj.auxbasis_response = True
    return obj.kernel()
