# From supplied coordinates to internal frequencies

[94 runs](data/timing/) · [Reanalysis](times.py) · [Electronic and nuclear steps](cycles.py) · [Interleaved driver](timing.py) · [Orbital prediction precedents](literature/orbitals.md)

On a single CPU the same two-sided algorithm took **2.045 → 1.121 s** for NH₃ and **10.399 → 6.218 s** for symmetric F–CH₃–F⁻ when changing from conventional axes to the grid-compatible orientation. The ratios are **1.82× and 1.67×**. Each orientation has its own numerical surface and stationary geometry. A separate same-orientation comparison isolates changes in the electronic algorithm.

## Median wall time and largest error

Three repetitions per entry, one logical CPU on an Intel Core Ultra 9 275HX. Each time includes a cold MINAO start, tight central SCF, central nuclear gradient, any orbital predictions, displaced electronic solves, gradients, retries and the eigensolve. Starting coordinates are given. Finding those coordinates, compilation, imports, N₂ warm-up, external full-stencil comparisons and writing records are outside the timer. Inputs have [independently solved centers](data/centres/).

| Scheme | NH₃ normal axes | NH₃ aligned | F–CH₃–F⁻ normal axes | F–CH₃–F⁻ aligned |
|---|---:|---:|---:|---:|
| Fresh response, both signs | 2.299 | 1.170 | 12.097 | 6.656 |
| Shared response, both signs | — | 1.162 | — | 6.366 |
| Shared response + reflection, both signs | 2.045 | 1.121 | 10.399 | 6.218 |
| Fresh response + reflection, both signs | — | 1.125 | — | 5.816 |
| Fresh, positive side, 0.0003 bohr | — | 0.826 | — | 4.181 |
| Shared, positive side, 0.0003 bohr | 1.323 | 0.854 | 6.393 | 3.846 |
| Fresh, positive side, 0.00003 bohr | — | 0.828 | — | 3.907 |
| Shared, positive side, 0.00003 bohr | — | 0.865 | — | 3.906 |
| CPU PySCF analytical Hessian, grid response off | 6.671 | 5.891 | 24.334 | 24.408 |

Times are seconds. A dash denotes a comparison that was not run. The two-sided step was 0.003 bohr. The smallest positive step was a separate panel. Duration ranges, CPU seconds and the cost of the center are available in the reanalysis. The machine was shared. Timings can overlap, especially between the different electronic predictors.

| Aligned route | NH₃ maximum error (cm⁻¹) | F–CH₃–F⁻ maximum error (cm⁻¹) | Displaced gradients |
|---|---:|---:|---:|
| Shared + reflection | 0.01047 | 0.01167 | 2 / 4 |
| Fresh + reflection | 0.01048 | 0.01166 | 2 / 4 |
| Shared, positive side, 0.0003 | 0.6673 | 0.8510 | 1 / 2 |
| Fresh, positive side, 0.00003 | 0.1006 | 0.08986 | 1 / 2 |
| PySCF analytical, grid response off | 0.1401 | **3.4341** | 0 / 0 |

The reference is a [full Cartesian central difference](data/cart/) at the same coordinates and orientation using 0.003 bohr, positive electronic gap and orbital residual at most 3 × 10⁻⁹ hartree. Compare sorted signed frequencies. The primary screen was a maximum difference of 2 cm⁻¹, one negative internal mode, absolute mass overlap with the reference lowest mode above 0.99, and a maximum central gradient component of 10⁻⁵ hartree/bohr. After initial observations we also examined a tighter 0.05 cm⁻¹ tolerance. Under that tighter tolerance only the two-sided methods in the aligned comparison pass. See [reference step sensitivity](README.md).

The CPU PySCF 2.15.1 analytical Hessian uses auxiliary response level 2 and omits moving-grid response. The [CPU DF-RKS implementation](https://pyscf.org/_modules/pyscf/df/hessian/rks.html) raises an exception if that response is enabled. This is a useful cost comparison with a different derivative convention. The conventional-axis analytical control for the fluorinated case differed by 1.5035 cm⁻¹, inside the primary screen. Its aligned counterpart missed the screen in all three runs. No inference about GPU Hessian implementations follows.

## Which operations helped?

Every displaced electronic solve starts from an occupied subspace in orthonormalized AO coordinates. A fresh response builds an inexpensive occupied–virtual linearized operator at the current geometry and orbital frame. A shared response freezes that operator at the central geometry, while updating the target Fock residual at the displaced geometry. The trial interaction factors use FP32. Rotations, acceptance, the final potential and nuclear gradient use FP64. Large steps, adverse curvature or an inadequate residual can trigger a native SCF restart. Inspect the recorded fallback field.

For a pair of displacements the negative side can start at the geodesic reflection of the positive-side occupied subspace across the center. In the Löwdin coordinates the reflection on occupied columns is $(2C_0 C_0^T-I)C_+$. This is a [two-step specialization of QTR G-Ext](literature/orbitals.md). In the aligned panel, sharing plus reflection reduced fine potential calls from 18 to 17 for NH₃ and 30 to 29 for the substitution geometry relative to fresh two-sided response. At fixed aligned orientation the corresponding time ratios were only 1.04× and 1.07×. The two-sided route with fresh response and reflection had the lower fluorinated median. Sharing does not win consistently.

The 1.82× and 1.67× figures compare identical electronic algorithms and identical numbers of signs per direction across the two orientations. The measured counts of independent directions change from 3 to 1 and 5 to 2. A forward-difference competitor with the same shared response gives 1.55× and 1.66× for this orientation change. Comparing a two-sided calculation against a one-sided one also changes the truncation and noise tradeoff.

## Replay

Run from the repository root. The saved records need NumPy and Python. The second command also prints the 16 single-run pilots. A pilot includes the control that hands the transported center subspace to ordinary SCF at each displacement. Pilots are excluded from the medians.

~~~sh
python -B saddles/times.py
python -B saddles/times.py --pilot
~~~

For fresh calculations first follow [the new-output procedure](RUN.md) with the CPU library built. Keep exactly the same coordinate, grid and model settings as for the reference stencils. Then run

~~~powershell
python -B saddles/timing.py nh3-diag-3/pilot/1 fch3f-diag-3/pilot/1
python -B saddles/timing.py nh3-diag-3/main/3
python -B saddles/timing.py fch3f-diag-3/main/3
python -B saddles/timing.py nh3-ax-3/axis/3
python -B saddles/timing.py fch3f-ax-3/axis/3
python -B saddles/timing.py nh3-diag-3/tiny/3 fch3f-diag-3/tiny/3
python -B saddles/times.py --data runs/saddle-replay
~~~

The script reconstructs the mixed Hessians from logged gradients using [an independent implementation](review.py), verifies the timing driver source hashes, recalculates the spectral tests and includes all completed runs in each panel. Analytical cases provide the Cartesian matrix directly.

## 中文摘要

运行时间包含中心电子计算、位移、核梯度和内部振动求解，不含寻找中心坐标。保持同一种双侧算法时，两项朝向收益约为 1.82 和 1.67 倍。固定朝向后，复用中心响应和正负侧轨道只额外带来约 1.04 和 1.07 倍。0.0003 bohr 的正侧单点更快，适合这两个算例原先 2 cm⁻¹ 的数值目标。更严的 0.05 cm⁻¹ 对照要用双侧。在阴离子上的数值精度与高层级理论的物理精度仍须分开。
