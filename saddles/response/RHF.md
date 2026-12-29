# RHF results for the stacked uracil response

29 December 2026 · [Protocol](TRANSFER-PLAN.md) · [Packing comparison](CHOOSE-PLAN.md) · [Panel proposal](PANEL-PLAN.md) · [CC BY 4.0](../LICENSE.md)

**Two stored response maps met the selected residual targets in a dense-matrix replay.** Each uses 6,696 bytes of binary16 coefficients. There is no end-to-end timing for this calculation. This page records the results available when computation stopped. No new molecular calculations or benchmarks were run for this report.

## Separate single-point benchmark

The [seven RHF + DF-MP2 timing comparisons](https://github.com/ShokouP/Sk-pyscf-rhf/blob/c05f3826d4cbbe6f2ff9002fd7b0df8b43ec152b/RESULTS.md) are a different study. They used conventional four-center RHF, with density fitting in MP2. The seven median durations sum to 10.3857 s for native PySCF and 2.9845 s for the complete workflow on one fixed CPU thread. The speed ratios are 3.48× overall, 3.13× with the direct MP2 algorithm held fixed, and 3.62× for the RHF stages alone. The first ten-input aggregate of 4.70× was withdrawn due to [overlapping work](https://github.com/ShokouP/Sk-pyscf-rhf/blob/c05f3826d4cbbe6f2ff9002fd7b0df8b43ec152b/TIMING-HISTORY.md).

The [seven-row CSV](results/rhf-seven.csv) is an independent tabulation of ShokouP's [archived single-point results at 836917e](https://github.com/ShokouP/Sk-pyscf-rhf/blob/836917eae2ce96ed7c204acdc73a4a7bb1b90ca3/results/main.json), under [CC BY 4.0](https://github.com/ShokouP/Sk-pyscf-rhf/blob/836917eae2ce96ed7c204acdc73a4a7bb1b90ca3/NOTICE.md). The changes are selection of eligible completed rounds, conversion to milliseconds, slot and case medians, and counts of paired wins and symmetry choices. Within each arm take the median of fresh calls per round, then the median of eight rounds per case. Sum those case medians for the aggregate. In each case choosing the faster of the native and previous adaptive post-HF workflows gives 10.0611 s combined and a 3.37× ratio to the full workflow. The same seven cases include three benzene geometries.

The signed group chosen in all 88 full-workflow calls had the largest order in the recorded candidate list. In 40 of those calls an additional rotation group was accepted after its tensor score decreased. A timing comparison that holds the admissible groups and the rest of the implementation fixed while changing the scoring rule is missing. No portion of the 3.48× is independently attributable to ATG.

## What the uracil numbers measure

Here the input is the neutral S66 stacked uracil dimer (case 26, 24 atoms) and an artificial control with one monomer translated by 6 Å along the line between the two unweighted centers. The calculation uses **density-fitted RHF** in 6-31G with cc-pVDZ-JKFIT, 160 AOs and 1,304 auxiliary functions. The electronic matrix $A$ is the gap-normalized singlet orbital Hessian restricted to 18 occupied and 36 virtual orbitals on opposite monomers. All other rotations are frozen. This is a 648-dimensional static response test. It gives no total energy error, optical excitation, charge transfer rate or full molecular Hessian.

Use a single fixed map $I+T$ for every right-hand side in this sector. The reported quantity is the largest relative linear residual $\rho=\|I-A(I+T)\|_2$. It is computed from a dense singular value decomposition of the actual reconstructed map. Rounding concerns coefficient storage. Arithmetic on reloaded coefficients is FP64. The two geometries had already been inspected when the follow-up tolerances were set. These are development data.

| Center separation | Target | Fit to inverse, four real products | Same fit stored in binary16 | Panel fit stored in binary16 | Panel upper estimate |
|---|---:|---:|---:|---:|---:|
| 3.2772 Å | 3.00% | 2.72939% | 2.72805% | **2.79997%** | 2.79998% |
| 9.2772 Å | 0.50% | 0.11996% | 0.11751% | **0.11777%** | 0.11778% |

The independent [reference records](transfer/) compare five unit actions with PySCF's induced potential, maximum absolute differences below $1.2\times10^{-16}$ in the selected normalization. For the [inverse fit](choose.py) the program writes and reads the binary16 payload. The [panel fit](panel_fit.py) packs and decodes in memory and records the digest. The slight decrease of the residual after rounding in the first construction is specific to these examples. Both panel fits miss a uniform 0.1% target.

### What the panel method changes

The replay supplies rows of $D=I-A$ from a **stored** dense matrix. Two passes extract eight paired products, first accumulating Gram matrices of occupied pairs and then recovering the virtual factors. The five-step symmetrized polynomial iteration recompresses after each multiplication. Only four symmetric products are retained at the end. This fit does not use $A^{-1}$. In the preceding reference calculation both $A$ and its inverse were available. Three additional passes bound the norm of the final residual, using [a Krylov frame and a compressed orthogonal remainder](PANEL-TEST.md). Both dense reference singular values lie between the reported lower and upper estimates. The files mark interval verification as false.

| Input | Reference construction | Inverse-fit payload and lower estimates | Single-row estimates | Panel fit and norm check |
|---|---|---|---|---|
| Original | [Reference](transfer/s66-26-plus0-RHF-L0.json) | [Choice](choice/s66-26-plus0-RHF-L0.json) | [Rows](rowbound/s66-26-plus0-RHF-L0.json) | [Replay](panels/s66-26-plus0-RHF-L0.json) |
| Extended | [Reference](transfer/s66-26-plus6-RHF-L0.json) | [Choice](choice/s66-26-plus6-RHF-L0.json) | [Rows](rowbound/s66-26-plus6-RHF-L0.json) | [Replay](panels/s66-26-plus6-RHF-L0.json) |

### Why the comparison survives without ATG

Every symmetric product stores two lower triangles, of sizes 171 and 666. Four such pairs cost $4\cdot2(171+666)=6696$ bytes. The specified opposite networks with wires $(6,3,3)$ would cost 7,776 bytes even if allowed unlimited real-valued fitting at two bytes per independent entry. We count coefficients only. The 13.89% difference compares two layouts. Neither quantity is a measured process memory peak.

1. In the original fixed projection with right scaling, the conditional ATG lower estimates were 0.26637% and 0.36715%. The prescribed 13 rank tests gave only 0.00290% and about $6.18\times10^{-7}$ percent in those frames. After the additional left scalings the best recorded ATG estimates reached 0.59090% and 0.76300%.
2. Using all 36 virtual directions, the [ordinary rank test in one occupied row](ROWS.md) already gives lower estimates of 11.2305% and 4.8196% for the specified fixed-gap network. No ATG assumption is necessary for this decision.
3. At the two target tolerances, [the whole-sector rank rule](ROW-PLUS.md) requires rank 648 from the measured spectra. Even the streamed lower counts of 609 and 645 exceed 504, the ceiling for any equal-wire two-orientation design within 6,696 bytes under the stated dense storage convention. This is an exclusion for the stipulated class. Shared parameters, other network topologies and different free terms require their own analysis.

### Limits and replay instructions

The [direct DF panel driver](check_stream.py) is an unverified alternative to the dense replay. This archive contains no direct DF-to-map validation, time-to-solution comparison or measured peak memory for that route. The [unequal-wire tests](TWO-TERM.md) have no molecular verdict. No PBE0 result or hydrogen-bonded case 17 is included. The two geometries cannot establish generality across molecules.

Use an empty output directory, the [research environment](README.md) with one BLAS and OpenMP thread, and a checkout of this repository. The following commands regenerate the inputs and the two offline comparisons if requested in a future run. Only summaries, source and digests are distributed. Local dense matrices and coefficient binaries stay outside this archive.

~~~sh
python -B examples/s66.py inputs
python -B saddles/response/transfer.py inputs transfer-out --case 26 --extension 0 6 --xc RHF --cache matrices
python -B saddles/response/choose.py matrices choice-out --save-payload
python -B saddles/response/rows.py matrices row-out
python -B saddles/response/panel_fit.py matrices panels-out --certificate
~~~
