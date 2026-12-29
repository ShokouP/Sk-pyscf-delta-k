# What survives a loose solution of the electronic response?

29 December 2026 · [Targets](SOLVE-PLAN.md) · [Formula](VARIATIONAL.md) · [Earlier formulas](VARIATIONAL-PRIOR.md) · [Read the data](diagnostics.py) · [License](../LICENSE.md)

An approximate response can give an accurate Hessian if the **same trial** and its **target-grid action** are put back into the stationary expression. On formaldehyde this worked at one loose tolerance and failed at the next. These tests isolate the response contribution before measuring the cost of the full molecular calculation. They use level 0 quadrature and the def2-SVP basis on one fixed geometry. No molecule was optimized for the comparison.

## What was computed

We held the closed-shell density-fitted reference, first derivatives, explicit second derivatives and orbital gaps fixed within each comparison. With occupied–virtual Hessian $H$, right hand sides $B$ and response columns $X$, define $R=B-HX$ after eliminating the prescribed occupied rows. The stationary contraction differs from the one-sided one by $-4X^\mathsf{T}R$. Its error relative to the exact stationary value is $4R^\mathsf{T}H^{-1}R$. This is an identity for the fixed discrete problem. In particular, an error in evaluating $HX$ itself need not be quadratic. The code retains the last matched trial before PySCF overwrites the response with a diagonal update. The uncorrected comparison uses the ordered one-sided block on this same trial.

[The stationary formula has earlier precedents](VARIATIONAL-PRIOR.md). The experiment here compares two contractions of the very same inexact orbital response and tests the effect of the precision of its last action.

## Three global hybrids

The numbers are maximum absolute Cartesian entries in hartree/bohr² relative to a double-precision matrix solve. The loose conjugate gradient (CG) rows use a single-precision trial operator, single-precision iterates and double-precision dot products. The stopping parameter is applied to the recursive residual of **each** Cartesian column. It is distinct from the combined residual used to accept an end-to-end solve.

| Functional | CG 1e-4, one-sided | Same trial, stationary | CG 1e-3, stationary | FP32 trial matrix, stationary | FP32 for final action too |
|---|---:|---:|---:|---:|---:|
| PBE0 | 9.57e-6 | 1.63e-8 | 1.87e-6 | 1.59e-14 | 4.37e-8 |
| M06-2X | 5.09e-6 | 8.86e-9 | 1.71e-6 | 7.99e-15 | 6.04e-8 |
| TPSSh | 7.64e-6 | 1.43e-8 | 1.67e-6 | 6.55e-15 | 7.94e-8 |

All three corrected CG 1e-4 trials met the component target of 1e-6. The uncorrected versions all missed. **At CG 1e-3 all three missed even after correction.** The tighter row had combined target residuals between 1.49e-4 and 2.10e-4, so it would still require refinement under the separate 1e-4 combined stopping rule. Native CPHF at 1e-3 also missed the component target in all three cases. These residual estimates are in hartree.

The two rightmost columns use direct double-precision factorization after assembling the trial matrix with FP32 products. The penultimate column reevaluates the induced potential with the original operator. The last uses the approximate matrix again. Both meet the component target here. Their considerable difference explains why a formula proved for one operator cannot justify reusing a different one for the final contraction. Differences near 1e-14 are at the level of numerical roundoff for this test.

We separately substituted the same FP64 matrix into both sides of the algebraic identity. Its largest discrepancy in the 21 comparisons was 8.43e-16 or less. [Dense data](results/dense0.json) include 1e-2 trials, native comparisons and CG breakdown examples.

## Operator and storage checks

* [Explicit matrix](check_dense.py). Five trials include occupied-only, virtual-only and skew occupied perturbations. Against the native induced potential the maximum absolute component differences were 5.40e-15 or less with FP64 products and 3.72e-7 or less with FP32 products.
* [Matrix-free action](mfree.py). The implementation transforms DF blocks and up to five grid features without keeping an orbital-pair square matrix. We used eight trials, both precisions and three cache settings per functional, including zero retained transformed arrays. All [18 configurations](results/mfree0.json) passed. The largest differences from native were 6.17e-15 or less in FP64 and 4.65e-7 or less in FP32. Applying the same operator to a smaller batch changed entries by at most 5.97e-8 in FP32. The cache cap excludes PySCF objects, inputs, outputs and temporary arrays.
* [Reusing grid data](carry.py). A callback stores grid features and the weighted XC kernel already evaluated in the explicit Hessian pass. Projected DF pair contributions can also be reused. [These first checks](results/cache0.json) use the same grid for the trial and target. We reevaluated the result independently with a fresh native operator. The largest component difference in the induced potential was below 8.3e-15. This tests reuse on one grid. It gives no evidence by itself for a faster reduced-grid solve.

## Two distinct questions about the required information

[Signed grid moments](SIGNED.md) give a lower bound on the smallest eigenvalue of the electronic Hessian in gap-scaled coordinates under a stated information model. For each direction we observed contractions of **both** the positive and negative parts in addition to their traces. The table gives the first tested batch size yielding a positive lower bound among 240 directions. It does not give the minimum possible count. The soft ordering uses the lowest eigenvectors of the operator before adding the XC grid kernel. The Coulomb ordering uses leading eigenvectors of the gap-scaled DF Coulomb Gram.

| Functional | Coulomb | Random | Soft | Lower bound at first Coulomb success | Actual minimum |
|---|---:|---:|---:|---:|---:|
| PBE0 | 48 | 64 | >120 | 0.218 | 0.642 |
| M06-2X | 64 | 96 | 120 | 0.198 | 0.489 |
| TPSSh | 64 | 96 | >120 | 0.453 | 0.815 |

Here >120 means no positive bound was observed by the end of that scan. The [numerical calculation](results/signed0.json) assembles dense objects for comparisons, with ordinary floating point and one random seed. A lower printed to three decimals can round up. These are diagnostic values without outward rounding. Building the ordering and getting the signed actions both cost time. The counts have no direct conversion to speed.

[The nuclear-direction test](DIRECTIONS.md) asks a different question. Given the broad prior range 0.1 to 6 on electronic stiffness and PBE0 on this grid, could we stop before solving all projected nuclear directions? With each of the three selection rules, on both exact and CG replays, we needed all six internal directions of formaldehyde, all three of water and all six of planar ammonia to certify the sign count. The same was true for a maximum interval width of 0.1 cm⁻¹. This is a [negative result](results/directions0.json) for these small examples and the specified bounds.

## Reproduce

To read existing results from the checkout with the Python standard library, run

~~~sh
python -B saddles/response/diagnostics.py
~~~

For new numerical results follow [the installation instructions](README.md). Run on one numerical thread with the compiled kernels available. Use an empty output directory.

~~~sh
python -B saddles/response/check_dense.py --save checks/dense0.json
python -B saddles/response/check_mfree.py --save checks/mfree0.json
python -B saddles/response/check_carry.py --level 0 --save checks/cache0.json
python -B saddles/response/signed.py --save checks/signed0.json
python -B saddles/response/directions.py --save checks/directions0.json
python -B saddles/response/diagnostics.py checks
~~~

The seeds and numerical tolerances are in the linked scripts. The measurements are comparisons of implementations of the same discrete model. They do not quantify experimental frequency errors, basis errors, anharmonicity or the reliability of a functional for a chemical system.
