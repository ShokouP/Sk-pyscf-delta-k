"""Bare direct Coulomb coupling of a singlet TDA transition to its translated copy.

No dimer SCF, density fitting, exchange coupling or dielectric screening.
Run with --out neutral.json. Requires PySCF, NumPy, SciPy and threadpoolctl.
"""

import argparse
import json
import math
import os
from pathlib import Path
import platform
import sys


GEOMETRY_A = [
    ("C", (0.000, 0.000, 0.000)),
    ("O", (0.000, 0.000, 1.208)),
    ("H", (0.940, 0.000, -0.588)),
    ("H", (-0.940, 0.000, -0.588)),
]
DISTANCES_A = (8.0, 12.0, 18.0, 24.0, 40.0, 60.0)
MIN_F = 0.02


def select_transition(mf):
    """Take the brightest root of the first set with max length-gauge f >= MIN_F."""
    attempts = []
    for count in (3, 8, 12):
        td = tdscf.TDA(mf)
        td.singlet = True
        td.conv_tol = 1.0e-7
        td.max_cycle = 100
        td.kernel(nstates=count)
        if len(td.xy) != count or not np.all(td.converged):
            raise ArithmeticError("incomplete singlet TDA solve")
        f = td.oscillator_strength(gauge="length")
        if not np.isfinite(f).all() or not np.all(td.e > 0):
            raise ArithmeticError("invalid TDA spectrum")
        attempts.append(dict(nstates=count, energy_Eh=td.e.tolist(), f=f.tolist()))
        k = int(np.argmax(f))
        if f[k] >= MIN_F:
            break
    else:
        raise ArithmeticError("no bright singlet among the first twelve roots")

    x, y = td.xy[k]
    c, occ = mf.mo_coeff, mf.mo_occ
    n = mf.mol.nao
    if (c.shape != (n, n) or not np.isin(occ, [0, 2]).all()
            or np.iscomplexobj(c) or np.iscomplexobj(x) or np.any(y)):
        raise ValueError("need a complete, real, restricted TDA basis with Y = 0")
    norm2 = float(np.sum(x*x))
    np.testing.assert_allclose(2*norm2, 1.0, atol=1e-10, rtol=0)
    # Symmetric part of 2 C_occ X C_vir^T. The two halves together include spin.
    u = c[:, occ == 2] @ x @ c[:, occ == 0].T
    density = u + u.T
    d = np.zeros((n, n))
    d[np.ix_(occ == 2, occ == 0)] = x
    d = d + d.T
    np.testing.assert_allclose(c @ d @ c.T, density, atol=1e-11, rtol=0)

    overlap = mf.get_ovlp()
    orth_err = float(np.max(abs(c.T @ overlap @ c - np.eye(n))))
    charge = float(np.sum(overlap*density))
    if orth_err > 1e-9 or abs(charge) > 1e-10:
        raise ArithmeticError("orthonormality or transition neutrality failed")
    # Same trace center as farfield.Moments. Complete MO and Lowdin bases
    # are related by an orthogonal transformation on each fragment.
    with mf.mol.with_common_orig((0., 0., 0.)):
        r = mf.mol.intor("int1e_r", comp=3)
    center = np.trace(c.T @ r @ c, axis1=1, axis2=2) / n
    r -= center[:, None, None] * overlap
    mu = np.einsum("xpq,pq->x", r, density)
    native = td.transition_dipole()[k]
    strength = float((2/3)*td.e[k]*(mu @ mu))
    np.testing.assert_allclose(mu, native, atol=1e-9, rtol=0)
    np.testing.assert_allclose(strength, f[k], atol=1e-9, rtol=0)
    meta = dict(
        scf_energy_Eh=float(mf.e_tot), scf_tol=mf.conv_tol, grid_level=mf.grids.level,
        tda_tol=td.conv_tol, attempts=attempts, min_f=MIN_F, root_one_based=k+1,
        energy_eV=float(td.e[k]*nist.HARTREE2EV), X_norm_squared=norm2,
        S_orthogonality_max=orth_err, transition_charge=charge,
        center_bohr=center.tolist(), mu_au=mu.tolist(), pyscf_mu_au=native.tolist(),
        f_from_mu=strength, pyscf_f=float(f[k]), D_mo_norm_F=float(np.linalg.norm(d)),
    )
    return meta, density, d.ravel(), (c.T @ r @ c).reshape(3, -1), mu


def four_center(mol, c, density, axis, radius):
    """Return an AO contraction and the full ordered MO pair table M[ij,kl]."""
    other = mol.set_geom_(mol.atom_coords() + radius*axis, unit="Bohr", inplace=False)
    pair = mol + other
    b = mol.nbas
    shells = (0, b, 0, b, b, 2*b, b, 2*b)
    eri = pair.intor("int2e", aosym="s1", shls_slice=shells)
    if eri.shape != (mol.nao,)*4:
        raise ValueError("unexpected four-center block")
    j = float(np.einsum("pq,pqrs,rs->", density, eri, density, optimize=True))
    mo = np.einsum("pqrs,pi,qj,rk,sl->ijkl", eri, c, c, c, c, optimize=True)
    return j, mo.reshape(mol.nao**2, mol.nao**2)


def measure(mf, density, d, position, mu, axis, distance):
    r = distance / nist.BOHR
    j, m = four_center(mf.mol, mf.mo_coeff, density, axis, r)
    # In the occupied-virtual block, each side contributes 2X.
    ov = np.outer(mf.mo_occ == 2, mf.mo_occ == 0).ravel()
    j_ov = float(4*d[ov] @ m[np.ix_(ov, ov)] @ d[ov])
    np.testing.assert_allclose([d @ m @ d, j_ov], j, atol=5e-13, rtol=1e-9)
    ident = np.eye(mf.mol.nao).ravel()
    p = axis @ position
    parallel = float(axis @ mu)
    norm = float(np.linalg.norm(m))
    result = dict(
        R_A=distance, R_bohr=r, four_center_Eh=j, four_center_ov_Eh=j_ov,
        four_center_cm_inverse=j*nist.HARTREE2WAVENUMBER, R3_J_au=r**3*j,
        full_norm_F_Eh=norm, identity_cosine=float(abs(ident @ m @ ident)/(mf.mol.nao*norm)),
    )

    def record(name, table, prediction):
        computed = float(d @ table @ d)
        np.testing.assert_allclose(computed, prediction, atol=1e-13, rtol=1e-10)
        err = abs(prediction-j)
        result[name] = dict(
            coupling_Eh=prediction, coupling_cm_inverse=prediction*nist.HARTREE2WAVENUMBER,
            abs_error_Eh=err, relative_error=err/abs(j) if abs(j) > 1e-12 else None,
            full_relative_F=float(np.linalg.norm(m-table)/norm),
        )

    record("monopole", np.outer(ident, ident)/r, 0.0)
    product = np.outer(ident+p/r, ident-p/r)/r
    record("dipole_product", product, -(parallel**2)/r**3)
    # Replace -ee^T by I-3ee^T in the mixed dipole term, keeping the same
    # monopole and linear terms. On neutral pairs this gives the point dipoles.
    product += (position.T @ (np.eye(3)-2*np.outer(axis, axis)) @ position)/r**3
    record("corrected_product", product, float(mu @ mu - 3*parallel**2)/r**3)
    return result


def run(bounds=False, degree=None):
    axis = np.array([1., 3., 1.])/math.sqrt(11.)
    mol = gto.M(atom=GEOMETRY_A, unit="Angstrom", basis="def2-svp",
                spin=0, charge=0, symmetry=False, verbose=0)
    mf = dft.RKS(mol)
    mf.xc = "CAM-B3LYP"
    mf.grids.level = 3
    mf.chkfile = None
    mf.conv_tol = 1.e-11
    mf.kernel()
    if not mf.converged:
        raise ArithmeticError("monomer SCF failed")
    state, density, d, position, mu = select_transition(mf)
    result = dict(
        scope="Direct bare Coulomb coupling of identical uncoupled monomer transitions",
        python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
        pyscf=pyscf.__version__, libxc=dft.libxc.libxc_version(), threads=lib.num_threads(),
        bohr_A=nist.BOHR, Eh_to_eV=nist.HARTREE2EV, Eh_to_cm_inverse=nist.HARTREE2WAVENUMBER,
        monomer_A=GEOMETRY_A, xc=mf.xc, basis=mol.basis, nao=mol.nao,
        axis=axis.tolist(), cos2_mu_axis=float((axis @ mu)**2/(mu @ mu)), state=state,
        rows=[],
    )
    directions = [("default", axis)]
    if bounds:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
        from deltak.neutral import NeutralCoupling
        model = NeutralCoupling(mol, mf.mo_coeff, d.reshape(mol.nao, mol.nao), degree=degree)
        if degree:
            result["high_checks"] = model.high.checks
        parallel = mu / np.linalg.norm(mu)
        side = np.array([0., 1., 0.])
        side -= (side @ parallel) * parallel
        magic = (parallel + np.sqrt(2.) * side / np.linalg.norm(side)) / np.sqrt(3.)
        directions.append(("magic", magic))
    for label, direction in directions:
        for distance in DISTANCES_A:
            if bounds:
                plan = model.plan(distance, direction)
            row = measure(mf, density, d, position, mu, direction, distance)
            if bounds:
                row["direction"] = label
                row["prediction"] = plan
                j = row["four_center_Eh"]
                if not plan["lo_Eh"]-5e-14 <= j <= plan["hi_Eh"]+5e-14:
                    raise ArithmeticError("coupling outside predicted interval")
                if degree:
                    new = plan["refined"]
                    if not new["lo_Eh"]-5e-14 <= j <= new["hi_Eh"]+5e-14:
                        raise ArithmeticError("coupling outside refined interval")
                np.testing.assert_allclose(
                    row["corrected_product"]["coupling_Eh"],
                    plan["dipole_Eh"], rtol=1e-9, atol=1e-13
                )
            result["rows"].append(row)
            print(label, distance, "A, four-center coupling (cm^-1)", row["four_center_cm_inverse"], flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--threads", type=int, default=1, choices=range(1, 9))
    parser.add_argument("--bounds", action="store_true", help="Test two orders and the magic angle")
    parser.add_argument("--degree", type=int, choices=range(6, 17, 2), help="Refine with high moments")
    args = parser.parse_args()
    if args.out.exists():
        parser.error("supply a fresh output file")
    for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "BLIS_NUM_THREADS"):
        os.environ[name] = str(args.threads)
    import numpy as np
    import pyscf
    import scipy
    from pyscf import dft, gto, lib, tdscf
    from pyscf.data import nist
    from threadpoolctl import threadpool_limits

    lib.num_threads(args.threads)
    with threadpool_limits(limits=args.threads):
        output = json.dumps(run(args.bounds or args.degree is not None, args.degree), indent=2, allow_nan=False)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("x", encoding="utf-8") as file:
        file.write(output + "\n")
