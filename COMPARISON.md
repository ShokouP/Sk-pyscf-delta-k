# What arithmetic tensor geometry contributes

[中文对照](COMPARISON.zh-CN.md) · [Main results](README.md) · [Run the comparisons](experiments/README.md) · [Model and proof](NETWORK.md) · [Storage with free one-body terms](CENTERED.md) · [Direct active-space checks](LOCAL.md)

The current role of arithmetic tensor geometry (ATG) is to **decide when a proposed representation cannot achieve a requested error**. This matters when trying many decompositions of a molecular integral table. It does not establish faster SCF iterations.

## Which choices change without ATG?

| Decision | Input from ATG | Evidence |
|---|---|---|
| Ground-state exchange | None on the default path | Signed updates, grid corrections, FP32 products, FP64 bookkeeping, native acceptance and fallback produce the measured changes. [Control](experiments/observations/no-floor.json) |
| Original singlet score | A conditional selection rule | On eight tables all scores exceeded 16. Always protecting the partial traces produced identical bits on the tested coefficients and actions. [Ablation](experiments/observations/no-floor.json) |
| Projected exchange storage | None required | Checked parity sectors, balanced groups and pair symmetry fit additional fixed-orbital examples into a 384 MB exchange budget. [Protocol](experiments/README.md) |
| Fragment layouts | Conditional exclusion of mixtures of different cuts, allowing arbitrary cancellation | The lower bound considers all admissible factors, including ones no optimizer has tried. [Seven simpler tests and their limits](NETWORK.md) |
| Search termination | Conditional lower bound on geometric cost | At 24 angstrom the constructed one-product cost is within factors 1.031, 1.043 and 1.047 of the infimum for [caffeine](experiments/observations/axial-caffeine.json), [estradiol](experiments/observations/axial-estradiol.json) and [strychnine](experiments/observations/axial-strychnine.json). These are upper limits rounded up. This cost has no time units. |
| Local transition couplings | None required for the construction | A 39-term correction gives a local error estimate below 7e-10 for a chosen 88-orbital space. The [sign test](experiments/observations/sign88-probes.json) uses couplings inside this space. |

The spectral step assumes the real or complex results of [Arithmetic tensor geometry, revision 2c4c41bc, Theorems 5.8 and 8.3](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex). The general finite-sum estimate already appears in [Zhu, Ren and Liu, Lemma 7.1, Eq. (7.3)](https://arxiv.org/pdf/2612.31998v1#page=29). The use here is to combine that estimate with bounds from one-electron integrals, remove free one-body terms and price a specified molecular storage layout. If a cancellation budget is known, a simpler trace argument can suffice, as in [Pei, §1](https://peabrane.github.io/files/crossing-cancellation.html). We make no claim that ATG is mathematically indispensable.

## A matched comparison on the same tensor

Use both copies of β-carotene at 80 angstrom, cc-pVQZ, 3,880 spatial basis functions per copy. Remove arbitrary one-body terms on both sides. The common target is the remaining ordered direct electron repulsion block. Every entry contributes to the relative Frobenius error. At a 10% tolerance the following comparisons use the same [fifth-degree center and remainder](experiments/observations/fifth-beta.json). Only the network rows use the ATG hypothesis.

| Representation | Relative error estimate, in percent | What follows |
|---|---:|---|
| Degree 2, dipole interaction | 16.52 to 25.83 | Fails |
| Through degree 3 | 4.12 to 13.60 | Open |
| Through degree 4 | 0 to 7.41 | Passes |
| Through degree 5 | 0 to 5.45 | Passes |
| Leading singular term of the degree-five center | At most 7.3765 | Passes |
| Same singular directions, robust amplitude | At most 7.3433 | Passes |
| Two opposite networks with sides 80, diagonals 40 | At least 11.57 | Conditionally excluded |
| All charged dense four-core sums within 200 MB under the specified restriction | At least 11.44 | Conditionally excluded |

Values are rounded. The first six entries describe distances to a real-arithmetic uncertainty ball. A physical molecule need not realize an extremum. The robust amplitude saves only about **0.033 percentage points** on the upper limit over an ordinary truncated SVD at this separation. The decision at 10% is unchanged. This control also shows why the entire improvement over dipoles cannot be attributed to the spectral bound. See [script](experiments/compare_ball.py) and [numbers](experiments/observations/ball.json).

For completeness let $X$ range over $\|X-K\|_F\le E<N=\|K\|_F$ and let $A\ne0$ be a fixed candidate. Put $Z=N^2-E^2$, $a=\|A\|_F$, $p=\langle K,A\rangle$. Inversion $X\mapsto X/\|X\|_F^2$ sends this ball onto the ball of center $K/Z$ and radius $E/Z$, as one sees by completing the square. The relative error equals $a$ times the distance of this image point from $A/a^2$. Its range is therefore

$$
 [\max(0,b-aE/Z), b+aE/Z],\qquad
 b=\sqrt{(Z-p)^2+N^2 a^2-p^2}/Z .
$$

For $A=0$ it is exactly one. All inner products are available from the small Gram matrix. This argument is independent of ATG.

At 200 decimal MB the two specified networks would physically fit at two bytes per coefficient. They require 198.656 MB. The [conditional storage test](CENTERED.md) imposes a product of diagonal dimensions of at most 1,600 per term and counts four dense, separately stored maps per term in the original dimension. Under these hypotheses any feasible sum requires about **202.42 MB or more**. This figure describes a representation class. No FP16 fit was performed. Reusing factors, storing a sparse map, changing the diagonal constraint or recomputing factors can invalidate the accounting.

A different representation uses two FP32 matrices, one shared orthonormal frame and 39 pairs of FP64 vectors. Their stored data total **125.61 MB**. The complete table was never assembled. The direct comparison on an explicitly computed 88-orbital subspace gives a local relative limit of about 6.96e-10 after including compression and final storage. On the 81 model probes the largest observed error is 1.29e-9 inverse centimetres. The [local derivation](LOCAL.md) distinguishes this measured result from a bound for all normalized orbital products in that subspace. No timing or experimental spectrum follows from the memory comparison.

## Comparisons with recent work

These are comparisons of methods and of what the authors measured. No outside implementation was timed against this code at matched hardware, accuracy, basis and molecule. All speed ratios below refer to the individual paper's baseline. Journal articles and preprints are identified separately.

| Prior work | Reported result and task | Difference in this repository |
|---|---|---|
| [Hillers-Bendtsen and Martínez, JCTC (2025)](https://doi.org/10.1021/acs.jctc.5c01421), [Algorithms 2–3 and Fig. 2](https://arxiv.org/pdf/2508.19212#page=13) | A reference density and THC difference builds. About 2–4× for J/K builds in the GPU water-cluster tests. The iteration comparison excludes forming the reference density. | The CPU implementation carries forward the density actually represented after truncation and applies new signed updates. The measured wall times include final verification and any fallback. This comparison cannot establish a win against THC. |
| [Huang, Shao and Hammond, JPCA (2026)](https://doi.org/10.1021/acs.jpca.6c00225), [Tables 1 and 4, Fig. 3](https://arxiv.org/pdf/2601.08077v3#page=9) | Adaptive precision with INT8 products on GPUs. Maximum full-computation ratios against GPU FP64 were 3.04 on an RTX 4090 and 4.64 on an RTX 6000 Ada. | FP32 products, FP64 accumulated state and original-target checks run on a CPU. A [fixed-density replay](results/k-global-core-4.json) separates the exchange work from grid changes. Hardware and reference calculations differ. |
| [Hohenstein et al., preprint (2026)](https://arxiv.org/pdf/2611.16420v1#page=15), Eqs. 8–9 and Table I | Compensated grid exchange with analytic differentiability. On 2,720 relative-energy comparisons the SG-1 mean absolute error was 0.0007 kcal/mol against analytic exchange. | The optional four-center target rechecks the final density. Our single-point numerical differences cannot establish reaction-energy accuracy. We have no analytic gradients. |
| [Zhou et al., JCTC (2026)](https://doi.org/10.1021/acs.jctc.6c00629), [§3.2 and Table 1](https://arxiv.org/pdf/2603.29257v1#page=8) | GPU TDA with a minimal auxiliary basis and exchange-space truncation. For a 40 eV window, S1 mean absolute errors were 0.029 and 0.035 eV on EXTEST42 for PBE0 and ωB97XD. Larger demonstrations reached about 3,000 atoms using a different window. | Our packed response retains the original occupied and virtual spaces. The maximum discrepancy against native CAM-B3LYP on the same orbitals was 8.88e-8 eV for three estradiol roots. Our layouts still have fourth-order worst-case storage. The comparison targets and molecular scales differ. |
| [Cortes et al., PRX Quantum (2024)](https://doi.org/10.1103/PRXQuantum.5.010336), [Eqs. 13 and 27–28](https://arxiv.org/pdf/2305.07009v2#page=5) | Factorization by grouping the two orbital indices of each monomer already appears for electrostatic operators in SAPT resource estimates. | Our target is the electronic Coulomb block. We exploit a small field Gram matrix, an error radius, and a classical storage test. The pair grouping and SVD have clear precedent. |
| [Chuang, Saalmann and Eisfeld, JCP (2025)](https://doi.org/10.1063/5.0297044), [Eqs. 9 and 12–13, Figs. 3–4](https://www.pks.mpg.de/fileadmin/user_upload/userpages/us/article/chsa-25.pdf) | PTCDA couplings from transition charges and currents, varying molecular configuration and discretization. | The local bound covers every neutral product in a chosen finite orbital space. The examples are model orbitals. A comparison of physical accuracy would require the same transition, geometry, phase convention and interaction kernel. |

## What a stronger test would require

At the same geometry, basis and exchange target one can compare end-to-end time, setup, reuse count, residuals, peak memory and retained bytes separately. A practical screening test should compare the same fit search with and without the gate, charging the moment calculation to the gate. A low-rank method with shared factors or a fast multipole operator is outside the charged four-core model. We have no matched result showing that this package is faster than those alternatives. No benchmark here establishes first priority or improved agreement with experiment.
