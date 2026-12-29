# From a dense comparison to a response map built one panel at a time

29 December 2026 · [Original protocol](TRANSFER-PLAN.md) · [Payload question](CHOOSE-PLAN.md) · [New rank argument](ROW-PLUS.md) · [License](../LICENSE.md)

## What motivated this follow-up

The two **RHF** calculations for the stacked uracil dimer have already been inspected. The results below use the [original geometry](transfer/s66-26-plus0-RHF-L0.json) and [a 6 Å extension](transfer/s66-26-plus6-RHF-L0.json). The 24-atom, 116-electron dimer has 160 AOs in 6-31G and 1,304 auxiliary functions in cc-pVDZ-JKFIT. These observations are for a restricted static response, with all directions outside the selected 18 occupied and 36 virtual orbitals frozen.

Let $A$ be the positive symmetric gap-normalized restricted Hessian, $D=I-A$, and $T$ a single correction used for all inputs. The maximum relative linear residual is $\|D-AT\|_2$. The cache names the matrix $A$ by the key D. At both geometries every eigenvalue of $A$ is below one. For every rank-deficient $T$, take a unit vector in its kernel. The residual is then at least $1-\lambda_{\max}(A)$.

| Extension | Centre separation, Å | Largest eigenvalue of $A$ | Lower for any deficient correction | Four full real paired terms | Native action check, max absolute |
|---|---:|---:|---:|---:|---:|
| 0 Å | 3.2772 | 0.9559113 | 0.0440887 | 0.0272939 | $1.05\,10^{-16}$ |
| 6 Å | 9.2772 | 0.9782405 | 0.0217595 | 0.0011996 | $1.18\,10^{-16}$ |

The fourth column is obtained from the measured spectra. The fifth uses full-precision unrestricted singular products fitted **after** forming the inverse. The final column compares five unit actions to the native induced potential in the same model. This is a numerical model check, with no experimental measurements or interval arithmetic. These runs do not yet show that four symmetric, rounded products meet the same targets.

At residual tolerances 0.03 and 0.005 respectively the necessary correction rank is therefore 648. [Section 1 of the new rank test](ROW-PLUS.md#1-a-storage-threshold-from-the-whole-hessian) bounds the rank by 333 for the proposed two cycles and by 504 for every pair with equal wires costing at most 6,696 bytes. The stronger conclusion over this set comes from ordinary matrix rank. The earlier conditional tensor-angle comparison can still be evaluated on the declared projections. Free occupied-side damping would change $D$ and requires a separate test.

## New development target

Can the fixed-gap targets be attained without forming the inverse at all? The following choices follow inspection of the two RHF cases above. They are exploratory. Keep the original and the extended hydrogen-bonded dimer and PBE0 as distinct checks. Preserve the original negative comparisons.

1. Supply $D$ by panels of two virtual orbitals each. Use [direct DF panels](ctstream.py) for RHF where possible. A dense replay with the same rows is an algebra check only.
2. With two passes compute the eight leading paired products of $D$ from the occupied-pair Gram matrices. Keep even and odd transpose parity separate. Use $X_0=0$ and five steps of $X_{i+1}=D_8+\operatorname{sym}(D_8 X_i)$, where $\operatorname{sym}(Y)=(Y+Y^\mathsf T)/2$. Truncate to eight products at intermediate steps. At the last step retain four products with both matrices symmetric.
3. Balance and round the packed triangles to IEEE binary16, counting 6,696 bytes before metadata. Reload and apply with double-precision arithmetic. Test the maximum residual on the **entire** sector. A residual result alone implies no speedup. Repeat the comparison with the full-inverse construction, and report failure at either tolerance.
4. Independently bound the residual by passes over row panels, with a target of 24 starting vectors and two Krylov steps. Check the bounds against an explicit double-precision singular value for the small reference. Track setup passes, retained entries and auxiliary caches separately.

The truncated polynomial and SVD are proposals. Neither truncation nor the Neumann series is assumed accurate enough in advance. Acceptance uses the residual of the actual retained coefficients. A new molecular timing comparison would need a specified number of applications, a matched accuracy and competing solves from the same starting information.

## Repeat the first two calculations

Use the [research environment](README.md) with one BLAS and OpenMP thread and PySCF 2.15.1. Supply a clean directory for outputs. The optional cache stays local. The input helper checks its pinned source.

~~~sh
python -B examples/s66.py inputs
python -B saddles/response/transfer.py inputs replay --case 26 --extension 0 6 --xc RHF --cache local-matrices
~~~
