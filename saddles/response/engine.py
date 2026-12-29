# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""CPU moving-grid DF-RKS Hessians from response actions in the occupied columns.
Designed for the conventional 2.15.1 PySCF DF and CPHF interfaces.
"""

from time import perf_counter as now
import numpy as np
from pyscf import scf
from pyscf.hessian import rhf as h_rhf
from pyscf.df.hessian import rhf as df_hf
from grid2 import parameters, xc2
from validate import room


def contract(X, Y):
    return X.reshape(len(X), -1) @ Y.reshape(len(Y), -1).T


def orbital_inputs(mf, hess, C, e, occ, dvc, hyb):
    mol = mf.mol
    n = len(e)
    no = int(sum(occ > 0))
    o = C[:, :no]
    s = -mol.intor("int1e_ipovlp", comp=3)
    ov = np.zeros((3 * mol.natm, n, no))
    rhs = dvc.copy()
    for j, core, J, K in df_hf._gen_jk(
        hess, C, occ, atmlst=range(mol.natm), with_k=bool(hyb)
    ):
        b = core + J
        if hyb:
            b -= 0.5 * hyb * K
        rhs[3 * j : 3 * j + 3] += b @ o
    for j, (_, _, p, q) in enumerate(mol.aoslice_by_atom()):
        o1 = ov[3 * j : 3 * j + 3]
        o1[:, p:q] += s[:, p:q] @ o
        o1 += s[:, p:q].transpose(0, 2, 1) @ o[p:q]
    return C.T @ rhs, C.T @ ov


def native_response(mf, C, e, occ, F1, S1, tol):
    """Retain the inputs and outputs of the last unpreconditioned response.
    PySCF returns a corrected virtual block. Its last energy perturbation
    refers to the block *before* that final update.
    """
    n = len(e)
    no = int(sum(occ > 0))
    v = h_rhf.gen_vind(mf, C, occ)
    last = {}
    count = 0

    def record(x):
        nonlocal count
        count += 1
        y = v(x)
        if x.size == F1.size:
            last["x"] = np.array(x).reshape(F1.shape)
            last["y"] = np.array(y).reshape(F1.shape)
        return y

    out, e1 = scf.cphf.solve(record, e, occ, F1, S1, max_cycle=70, tol=tol, verbose=0)
    X, Y = last["x"], last["y"]
    gap = e[no:, None] - e[:no]
    pre = X[:, no:]
    post = out[:, no:]
    assert n == C.shape[1] and np.max(abs(X[:, :no] + 0.5 * S1[:, :no])) < 1e-10
    assert np.max(abs(gap * post + F1[:, no:] - S1[:, no:] * e[:no] + Y[:, no:])) < 1e-9
    return X, Y, dict(calls=count, pre_post_max=float(np.max(abs(post - pre))))


def variational(e, occ, F1, S1, X, Y):
    no = int(sum(occ > 0))
    assert np.all(occ[:no] == 2) and np.all(occ[no:] == 0)
    z = F1 - S1 * e[:no]
    L = X * (e[:, None] - e[:no]) + Y
    R = -(z + L)[:, no:]
    W = contract(z, X)
    block = 4 * (W + W.T + contract(X, L))
    naive = block + 4 * contract(X[:, no:], R)
    info = dict(
        residual=float(np.linalg.norm(R)),
        max_residual=float(np.max(abs(R))),
        response_skew=float(np.max(abs(block - block.T))),
        raw_skew=float(np.max(abs(naive - naive.T))),
        correction_max=float(np.max(abs(block - naive))),
    )
    return (block + block.T) * 0.5, info, (naive + naive.T) * 0.5


def reference_partial(mf, block=384, capture=None):
    """Explicit integral, overlap and grid terms. The XC potential is applied to Cocc."""
    if not mf.converged:
        raise ValueError("Converge the electronic state first")
    mol = mf.mol
    C, e, occ = mf.mo_coeff, mf.mo_energy, mf.mo_occ
    n = mol.nao
    no = int(sum(occ > 0))
    if (
        C.shape != (n, n)
        or C.dtype != np.float64
        or not 0 < no < n
        or not np.all(occ[:no] == 2)
        or np.any(occ[no:] != 0)
        or min(e[no:]) <= max(e[:no])
    ):
        raise ValueError("Expected a full real MO frame with a positive gap")
    if getattr(mf, "second_grids", None) is not None:
        raise ValueError("Use the energy grid for the response")
    _, hyb = parameters(mf)
    hess = mf.Hessian()
    hess.auxbasis_response = 2
    t = now()
    room()
    partial, J, K = df_hf._partial_hess_ejk(
        hess,
        e,
        C,
        occ,
        atmlst=range(mol.natm),
        max_memory=mf.max_memory,
        with_k=bool(hyb),
    )
    partial += J
    if hyb:
        partial -= hyb * K
    partial += hess.hess_nuc()
    p = 3 * mol.natm
    H = partial.transpose(0, 2, 1, 3).reshape(p, p)
    t1 = now()
    grid = xc2(mf, C[:, :no], block=block, capture=capture)
    H += grid["hessian"]
    t2 = now()
    F1, S1 = orbital_inputs(mf, hess, C, e, occ, grid["dvc"], hyb)
    return (
        H,
        F1,
        S1,
        dict(
            explicit_s=t1 - t, grid_s=t2 - t1, rhs_s=now() - t2, points=grid["points"]
        ),
    )


def matrix(mf, block=384, tol=1e-10, response=native_response, keep=False):
    room()
    start = now()
    H, F1, S1, stats = reference_partial(mf, block, getattr(response, "capture", None))
    frame = (mf.mo_coeff, mf.mo_energy, mf.mo_occ)
    t = now()
    X, Y, info = response(mf, *frame, F1, S1, tol)
    correction, check, naive = variational(frame[1], frame[2], F1, S1, X, Y)
    ans = H + correction
    if not np.isfinite(ans).all() or np.max(abs(ans - ans.T)) > 5e-8:
        raise ArithmeticError("nonfinite result or failed symmetry")
    stats.update(
        info,
        **check,
        response_s=now() - t,
        wall=now() - start,
        translation=float(np.max(abs(ans.reshape(-1, mf.mol.natm, 3).sum(axis=1)))),
    )
    if keep:
        return ans, stats, (H, F1, S1, X, Y, H + naive)
    return ans, stats
