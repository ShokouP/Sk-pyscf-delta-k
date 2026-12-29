# Oxygen isotope effects from a subset of vibrational directions

29 December 2026 · [Derivation](BOUND.md) · [Raw query counts and readouts](results/paired.json) · [Full-spectrum reader](oxygen.py) · [Code and data license](../LICENSE.md)

**Can one distinguish the two oxygen positions at an organic transition state without using every force-constant column?** In a replay of two 43-atom structures we needed **49 and 47 Cartesian Hessian–vector products** to cover both single substitutions and the double substitution. This count includes the rigid directions and the search for a negative direction. A full cartesian basis has 129 columns. The algorithm does not need a molecular point group. It does assume the number of unstable modes is known.

The source is [Kinisot's public nitroarene benchmark, fixed revision b1969d5](https://github.com/patonlab/Kinisot/tree/b1969d5164b1ef69a5a51d46c60bea8b952925a2/benchmarks/nitroarene_phosphetane). It supplies **already computed ORCA matrices**. We feed them to a product interface, then compare to an independent full diagonalization. This measures how much information the algorithm used. No ORCA time was saved in obtaining those matrices. If all matrix entries are already available, dense diagonalization is a natural and inexpensive alternative at these sizes.

## The chemistry

Kang and Radosevich studied oxygen transfer in the reductive N-arylation of nitroarenes. In the proposed concerted [3+1] transition structure TS2, the two oxygen environments are similar. At the alternative TS1B, one oxygen can be much more involved than the other. A kinetic isotope effect (KIE) compares the rates with lighter and heavier oxygen. The measured singly labeled material does not specify which oxygen faces the catalyst.

The table reports light over heavy rate ratios. The common reference contains ¹⁵N with two ¹⁶O atoms. All three test labels keep the same ¹⁵N. We use the published benchmark convention at 393 K with frequencies scaled by 0.9614, and no tunnelling correction in the primary calculation.

| Case | O at position A | O at position B | Single ¹⁸O, combined | Two ¹⁸O |
|---|---:|---:|---:|---:|
| TS2, full spectrum here | 1.031988 | 1.032459 | 1.032223 | 1.066073 |
| TS1B, full spectrum here | 1.047382 | 1.013966 | 1.030403 | 1.062135 |
| [Experiment, Tables 1–3](https://pmc.ncbi.nlm.nih.gov/articles/PMC12904491/#S5) | Unresolved | Unresolved | 1.033 ± 0.003 | 1.066 ± 0.003 |

**Why position averaging matters.** We average the two reduced partition factors separately for the reactant and the transition structure, then divide, following the [equal-position convention](https://github.com/patonlab/Kinisot/blob/b1969d5164b1ef69a5a51d46c60bea8b952925a2/kinisot/ensemble.py#L317-L332) and [benchmark driver](https://github.com/patonlab/Kinisot/blob/b1969d5164b1ef69a5a51d46c60bea8b952925a2/benchmarks/run.py#L119-L135). For equivalent reactant positions with equal light-channel weights this becomes $2/(1/K_A+1/K_B)$. The double label is calculated separately. For TS1B the site values differ by 0.0334. Comparing only site A to the unresolved experiment would give a different impression.

[The authors' original calculations, SI p. S14](https://ars.els-cdn.com/content/image/1-s2.0-S004040202500448X-mmc1.pdf#page=14) give uncorrected single/double values of 1.0321/1.0657 for TS2 and 1.0468/1.0612 for TS1B. The TS1B single value is close to position A. The SI does not establish which position or averaging rule produced it. The [public benchmark](https://github.com/patonlab/Kinisot/blob/b1969d5164b1ef69a5a51d46c60bea8b952925a2/benchmarks/nitroarene_phosphetane/README.md) also reports the sensitivity to a one-dimensional inverted-parabola correction. With that correction the rounded combined values are 1.0346/1.0709 for TS2 and 1.0319/1.0653 for TS1B.

The two measurements share a reference and the meaning of the printed ± is unspecified in the cited table. They alone do not reliably rule out TS1B under these choices. **The independent activation barriers still favor TS2**, 33.4 versus 50.4 kcal/mol in [the paper, §2.4](https://pmc.ncbi.nlm.nih.gov/articles/PMC12904491/#S6). We make no revision to the experimental mechanism assignment. These measured values and earlier numerical results were available before our work.

## What the smaller calculation retained

| Structure | Atoms | Internal directions | Cartesian columns | Columns requested | First sampled space contains a negative direction at every saddle mass |
|---|---:|---:|---:|---:|---|
| Nitrobenzene | 14 | 36 | 42 | 24 | Minimum |
| TS2 | 43 | 123 | 129 | 49 | Yes |
| TS1B | 43 | 123 | 129 | 47 | No |

Each calculation uses six rigid products, the six oxygen-coordinate seeds projected into the original internal space, and selected responses to previously observed directions. The mass projection is recomputed after substitution. The reaction-pair totals are **73 and 71 instead of 171** Cartesian columns, or **120 instead of 300** if both calculations share the same reactant. A complete internal reference alone would have 159 columns per pair. Projecting rotations out independently at changed masses may require extra information beyond one internal reference.

| Structure | Substitution | Numerically evaluated outer interval | Full-spectrum value |
|---|---|---|---:|
| TS2 | A | [1.03197428, 1.03200377] | 1.03198783 |
| TS2 | B | [1.03244485, 1.03247581] | 1.03245907 |
| TS2 | Single, combined | [1.03220951, 1.03223973] | 1.03222340 |
| TS2 | Both | [1.06605810, 1.06609392] | 1.06607305 |
| TS1B | A | [1.04736240, 1.04740370] | 1.04738158 |
| TS1B | B | [1.01394680, 1.01398555] | 1.01396611 |
| TS1B | Single, combined | [1.03038375, 1.03042374] | 1.03040301 |
| TS1B | Both | [1.06211328, 1.06216065] | 1.06213534 |

We stopped when each of the three species-level log-ratio intervals had width at most $4\times10^{-5}$. All eight final intervals cover the full readout and stay within the preset 0.0001 absolute tolerance. The largest absolute error of an interval midpoint is $2.97\times10^{-6}$ or less. The eight entries include two derived averages and reuse the same input. They are not independent validation cases.

The table uses the [common-block Schur bound](BOUND.md). Both mass variants have exactly the same unobserved part in our transported basis. The known columns constrain how much that part can change a **difference** of log determinants, even when its own matrix elements are unknown. We include both off-diagonal response blocks and bound the remainder of the thermal sum. At a saddle the negative eigenvalue is bounded separately from its observed columns. It is excluded from the stable oscillator product.

A local-only rule fails to find a negative mode for all mass choices at TS1B. An adaptive calculation expands until the curvature and thermal contributions are resolved. A simpler rule that just diagonalizes the final trial matrices is already accurate here. The numerical benefit of the extra analysis is a stopping decision made before seeing the full reference. The proof assumes exact arithmetic. The code evaluates the bounds in binary64 and allows $2\times10^{-10}$ for readout comparisons. No guarantee for rounded electronic gradients follows from these intervals.

## Reproduce

Use Python 3.12 and NumPy, with assertions enabled, in this directory. Only the first command needs network access. It downloads three data files from the pinned revision above and verifies each SHA-256 digest. Existing files are checked and never overwritten.

~~~sh
python -B oxygen.py ./inputs --fetch
python -B panel.py ./inputs
python -B check.py ./inputs
~~~

Alternatively use an existing checkout of the pinned Kinisot revision and supply its benchmarks/nitroarene_phosphetane directory as the argument. No Kinisot installation is needed. To save a new run, append the option `--save result.json` to the panel command. Use `--simple` to replace the sharp negative-root endpoint by the Ritz residual bound alone.

* [oxygen.py](oxygen.py) reads ORCA force constants from the public inputs. The benchmark used ORCA 6.1.0 at the SI M06-2X/6-31G(d,p) geometries. The original paper used ORCA 6.0.1. [SI p. S6](https://ars.els-cdn.com/content/image/1-s2.0-S004040202500448X-mmc1.pdf#page=6) distinguishes frequency and single-point levels. The average-mass frequencies here agree with the ORCA records within 0.00019 cm⁻¹. For isotope effects we switch to individual isotopic masses as in the [versioned mass table](https://github.com/patonlab/Kinisot/blob/b1969d5164b1ef69a5a51d46c60bea8b952925a2/kinisot/isotope_data.py).
* [paired.py](paired.py) consumes force-matrix products. [panel.py](panel.py) expands a common subspace, records all products by block and computes the full reference only after the three stops. [check.py](check.py) uses an independent SVD basis and a factorized oscillator expression. It also includes synthetic common-block cases and a hidden negative-mode test.
* This directory contains the original analysis and derived numerical outputs. The source matrices remain at [patonlab/Kinisot](https://github.com/patonlab/Kinisot/tree/b1969d5164b1ef69a5a51d46c60bea8b952925a2/benchmarks/nitroarene_phosphetane) under their own terms. Cite [Kang & Radosevich, Tetrahedron 186, 134892 (2025)](https://doi.org/10.1016/j.tet.2025.134892) for the experiments.

## Related approaches

Small-region isotope calculations have direct precedents, including [Roca & Williams, JACS 2020, Fig. 2](https://doi.org/10.1021/jacs.0c07344) and [Świderek et al., J. Mol. Model. 2011, Tables 2–3](https://doi.org/10.1007/s00894-010-0868-4). [Lee & Rodin, 2021, Eqs. (13)–(23)](https://arxiv.org/pdf/2012.11082#page=3) use local Green matrix blocks for mass and force-constant changes. [White et al., 2023](https://doi.org/10.1038/s43588-023-00432-3) evaluate vibrational thermodynamics by stochastic traces and gradient-difference products. Here the changed sites determine the initial probes, and the shared complementary block bounds a deterministic isotope difference with one excluded unstable mode.

Further exact-arithmetic notes treat [moving mass projections](../audit/local_projection.md), [coupling two negative-root bounds](../audit/negative_ratio.md), and [a pole-free alternative](../math/local_saddle.md) with a [zero-endpoint variant](../math/zero_endpoint.md). They describe different assumptions and are not all needed by the implementation. No priority claim or attribution of this calculation to arithmetic tensor geometry is made.

## 中文要点

两个 43 原子过渡态采用同一套算法，分别使用 49 和 47 个力常数矩阵方向，同时计算两个单氧位置和双氧替换。反应物用 24 个方向。八个读数对本次完整谱的最大中点偏差小于 0.000003。原始矩阵来自公开的 Kinisot 计算，本次量到的是信息用量，实际 DFT 计时需要另做。TS1B 的两个氧单独标记所得 1.04738 与 1.01397 相差很大，合并后为 1.03040。只能依据合并后的量与未分辨位点的实验比较。
