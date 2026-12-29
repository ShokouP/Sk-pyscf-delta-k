# Molecular Hessians on a moving integration grid

[**RHF results and attribution**](RHF.md) · [Stacked uracil protocol](PANEL-PLAN.md) · [Two RHF reference spectra](transfer/) · [Counting the directions that need a correction](ROW-PLUS.md) · [Original comparison](CHOOSE-PLAN.md)

Also in this directory · [A separate far-field Coulomb storage calculation at 75 Å](MOMENT.md)

29 December 2026 · [Numerical targets](PLAN.md) · [Uracil network protocol](TRANSFER-PLAN.md) · [Implementation](engine.py) · [Quadrature](grid2.py) · [Input and output convention](PARTITION.md) · [Related methods](PRIOR.md) · [License](../LICENSE.md)

[**Response precision tests**](RESULTS.md) · A CG tolerance of 1e-4 per nuclear direction passed the component test with a matched stationary evaluation in all three formaldehyde cases. At 1e-3 all three missed. [Inspect the raw checks](results/) · [Recompute with the standard library](diagnostics.py)

[**Which rank checks are being compared?**](SIDE.md) · [Two cuts without wire assumptions](BICUT.md) · [Relation to product vector theorems](BICUT-PRIOR.md) · [A test on the whole virtual sector](ROWS.md)

[**Stronger rank tests**](PROFILE.md) · [Joint rank proof](SUPPORT.md) · [Localized electric fields](FIELDS.md) · [Fragment response precedents](TRANSFER-PRIOR.md)

**Two theory questions.** [Can a finite Coulomb system realize the separation?](REALIZATION.md) · [Which residual correction is already in the literature?](VARIATIONAL-PRIOR.md)

This research implementation computes a full Cartesian second derivative on the CPU for a selected family of density-fitted closed-shell hybrid functionals. The integration points follow their parent nuclei. Their partition weights change as the molecule moves. Both changes matter for the force constants used in molecular vibrations and transition state calculations.

In [CPU PySCF 2.15.1](https://github.com/pyscf/pyscf/blob/v2.15.1/pyscf/df/hessian/rks.py#L34-L38) the DF-RKS Hessian rejects a request for grid response. The [gradient](https://github.com/pyscf/pyscf/blob/v2.15.1/pyscf/grad/rks.py#L358-L379) has that option and supplies our finite difference comparison. Other implementations already treat these terms, including [GPU4PySCF](https://github.com/pyscf/gpu4pyscf/blob/v1.7.6/gpu4pyscf/hessian/rks.py#L3522-L3599). The task here is to assemble the terms with CPU PySCF, keep the analytic target fixed, and test their numerical cost and accuracy.

The [response test protocol](SOLVE-PLAN.md) covers [full Cartesian comparisons](full.py) and an [experimental explicit response](dense.py) for small systems. The scripts [check_dense.py](check_dense.py) and [many.py](many.py) are included for reproducibility. Initial tests below concern the native-response path.

## First checks

Formaldehyde, def2-SVP, PySCF grid level 0, one unit Cartesian vector from seed 3107. The same normalized random vector was used for all three functionals. Both displaced SCFs start from the same central density. Each cell gives a maximum absolute component difference against a two-sided stencil with step 0.0003 bohr. The first two checks keep the AO coefficients fixed. The last column uses fully relaxed native analytic gradients with moving grids and auxiliary-basis response.

| Functional | XC gradient derivative, hartree/bohr² | Derivative of XC potential times occupied columns, hartree/bohr | Complete Hessian action, hartree/bohr² |
|---|---:|---:|---:|
| PBE0 | 3.53e-9 | 1.76e-9 | 1.55e-7 |
| M06-2X | 2.79e-9 | 1.80e-9 | 2.11e-7 |
| TPSSh | 5.10e-9 | 2.13e-9 | 4.02e-8 |

[Raw vectors and solver diagnostics](results/probe0.json) · [Directional test](probe.py). This test covers one combination of columns at a nonstationary geometry. It cannot verify every entry, establish spectroscopic accuracy, or measure a speed advantage.

Separately, the [partition test](check_weight.py) makes 45 directional checks on synthetic grids with 1–14 atoms. The largest absolute differences were 3.34e-16 or less in weights, 2.53e-12 or less in first derivatives and 3.46e-11 or less in the action of the weighted second derivative. Weight values use an independent direct product. The second derivative comparison differences the analytic weight gradient. [Output with seed and translation checks](results/weights.json).

## Algorithm

1. Compute the explicit one-electron, nuclear, Coulomb and exchange contributions and the first derivatives of the overlap and Fock matrix with the PySCF DF-HF integral routines. Include second-order auxiliary terms. Multiply exchange by the global hybrid coefficient.
2. On each owner grid build occupied functions and their three spatial derivatives. With a basis function on atom $a$ and a point attached to $o$, a derivative with respect to nucleus $i$ carries the factor $\delta_{io}-\delta_{ia}$. Differentiating the spatial gradients twice requires third spatial derivatives. Include the two weight cross terms and the energy-weighted partition Hessian from [partition.c](partition.c).
3. Work with density, three density gradients and kinetic density. For a GGA the kinetic-density rows vanish. Contract the derivative of the XC potential with the occupied columns directly. Form the first-order orbital equations in the complete reference MO frame.
4. In the final response action keep the coefficients which produced that action. Use the matched pair to assemble the symmetric second derivative before any post-update of the virtual rows. [The derivation](VARIATIONAL.md) explains the quadratic residual dependence under a self-adjoint response and a stationary reference. [Prior work](STATIONARY-PRIOR.md) includes the same general adjoint correction and variational force constants. [Selecting response directions](DIRECTIONS.md) is a conditional proposal that needs information on the electronic stiffness. It is not used to obtain the numbers above.

## Reproduce from the repository root

Use the [CPU gradient setup](../../gradients/RUN.md) with a supported PySCF installation. The scripts are part of this source checkout. The original solver wheel by itself does not include them. The checks used PySCF 2.15.1, libxc 7.1.2, Python 3.12.10, NumPy 2.5.4 and SciPy 1.18.1. Keep assertions enabled and use a trusted build directory.

~~~sh
python -m pip install -e .
python -m pip install psutil threadpoolctl
python -B gradients/build.py cc
python -B saddles/response/partition.py cc
python -B saddles/response/check_weight.py
python -B saddles/response/probe.py --save probe-new.json
~~~

On Windows with the corresponding Python packages, use the same interpreter throughout. Zig 0.14.1 can replace the two compiler calls.

~~~powershell
python -m pip install "ziglang==0.14.1"
python -B gradients/build.py python -m ziglang cc
python -B saddles/response/partition.py python -m ziglang cc
~~~

Set SK_PARTITION_BUILD to an empty, trusted writable directory to change compiler or machine. The local library name contains a hash of its C source. A test output file must be new. Run one process at a time. The scripts check for at least 4000 MiB of free host memory at designated boundaries.

A call from a Python script at the repository root can use the example below. The returned matrix has shape $(3N,3N)$, in atom-major order, in hartree/bohr². The molecular geometry here is the geometry of the example input.

~~~python
import sys
sys.path.insert(0, "saddles/response")
from probe import geometry, molecular
from engine import matrix
from validate import prepare

prepare()
mol = geometry("formaldehyde")
mf, electronic = molecular(mol, "TPSSh", 0)
H, stats = matrix(mf)
print(H.shape, electronic["residual"], stats["residual"])
~~~

## Bounds under study

* [Electronic stiffness from a coarse matrix](STIFFNESS.md) gives a one-sided remainder using a fine-grid sweep. A counterexample shows why an orbital gap and a coarse spectrum cannot suffice for the stated class.
* [Signed XC moments](SIGNED.md) give exact directional endpoints in a relaxed information model. The [test program](signed.py) includes a separate full audit. [Selecting directions](directions.py) simulates the inverse update with a prescribed stiffness range.
* [ATG and a uniform one-step solver](NETWORK.md) compares a conditional tensor exclusion with specified elementary rank tests in [a small-matrix scan](atg_orbital.py). The [dimension cutoff and molecular counts](CUTOFF.md) explain why this test gave no additional exclusions on formaldehyde. Its uniform target is stronger than reproducing the few perturbations used in a molecular Hessian.

## Restrictions

Use a converged real restricted state with a full, square canonical orbital basis and positive occupied–virtual gap. Keep the same DF model for both J and K. The implementation assumes the default spherical Gaussian AO basis convention, original Becke partition, Treutler radius adjustment and a fixed nonrotating rule per atom. Turn off density-based point removal. Open shells, range separation, effective core potentials, Laplacian functionals, nonlocal correlation, externally modified grids and moving basis rank are outside this test. The code calls private PySCF interfaces and does not validate every unsupported customization.

A positive gap alone cannot certify positivity of the electronic response. The finite grid may break exact rotational symmetry even when translations cancel. See [angular response](../math/grid_rotation.md). Finite differences test consistency of derivatives of the same electronic model. They do not quantify the error from the grid, basis, functional, harmonic approximation or experimental uncertainty. These calculations use ordinary floating point.
