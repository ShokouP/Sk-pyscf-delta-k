"""Allocation estimates for dense DF factors. No electronic integrals are evaluated."""

from pyscf import df, dft


def estimate(mol, xc="PBE0", auxbasis=None):
    mf = dft.RKS(mol, xc=xc).density_fit(auxbasis=auxbasis)
    aux = df.addons.make_auxmol(mol, mf.with_df.auxbasis)
    n, p, r = mol.nao_nr(), aux.nao_nr(), mol.nelectron // 2
    omega = mf._numint.rsh_and_hybrid_coeff(xc, mol.spin)[0]
    count = 2 if omega else 1
    return dict(
        nao=n,
        nominal_naux=p,
        electrons=mol.nelectron,
        occupied=r,
        virtual=n - r,
        channels=count,
        fitted_FP64_MB=count * 4.0e-6 * p * n * (n + 1),
        cache_FP32_MB=count * 4.0e-6 * p * n * n,
        one_occupied_intermediate_FP32_MB=4.0e-6 * p * n * r,
        optional_TDA_dense_K_FP32_MB=4.0e-6 * (r * (n - r)) ** 2,
        note="Decimal MB for individual arrays before possible rank reduction. "
        "Excludes grids, libraries, work buffers, and allocator overhead.",
    )
