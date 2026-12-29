# A rate ratio from 14 displaced gradients

29 December 2026 · [Data](transfer/) · [Probe construction](PACKING.md) · [Experimental sources](literature/kie.md) · [License](https://creativecommons.org/licenses/by/4.0/)

**The numerical shortcut preserves the harmonic result. The chemical model underestimates the isotope effect.** For bare F⁻ reacting with CH₃Cl and CD₃Cl, the measured gas-phase ratio $k_H/k_D$ is 0.90 ± 0.02 at 302 ± 3 K. The packed calculation gives 0.97120. The complete Cartesian calculation gives 0.97123. Both predict the deuterated substrate to react faster. The displacement approximation accounts for about 0.00003 of a discrepancy of 0.071.

## Which number is being tested?

| Source | T (K) | $k_H/k_D$ | Interpretation |
|---|---:|---:|---|
| [O’Hair et al. (1994), Table 1](https://doi.org/10.1021/ja00087a061) | 302 ± 3 | 0.90 ± 0.02 | Experiment, total reactive rate |
| [Davico and Bierbaum (2000), Table 3](https://doi.org/10.1021/ja993093x) | 300 | 0.91 | Published harmonic TST, MP2/6-31++G** |
| PBE0/def2-SVPD, Cartesian | 300 | 0.971167 | This work, same temperature as MP2 |
| PBE0/def2-SVPD, packed | 300 | 0.971137 | This work, same model |
| PBE0/def2-SVPD, Cartesian | 302 | 0.971231 | This work, experimental central temperature |
| PBE0/def2-SVPD, packed | 302 | 0.971201 | This work, same model |

The MP2 prediction is closer to experiment on this example. Its experimental column repeats the 1994 observation. The printed experimental uncertainty comes from rate errors and has no stated confidence level. We knew this comparison before calculating the ratio. The two [methyl bromide tests](BROMIDE-PLAN.md) use a separately fixed protocol.

We used an isolated gas-phase molecule and a backside saddle, restricted density-fitted PBE0 with a moving level 3 grid, ¹²C, ¹H or ²H, ¹⁹F and ³⁵Cl. We used one electronic potential, identical geometries under mass substitution, rigid rotations, classical translation and unscaled harmonic modes. The monatomic incident ion cancels. We drop the one imaginary mode at the saddle. We count vibrational zero point contributions once. At 302 K the four isotope factors in the Cartesian calculation are

$$
\frac{k_H}{k_D}=1.0239925\ (\mathrm{translation})
\times 1.2132176\ (\mathrm{rotation})
\times 0.8771194\ (\mathrm{zero\ point})
\times 0.8913090\ (\mathrm{thermal}) .
$$

For ³⁵Cl, changing 299 K to 305 K changes the full result from 0.9711315 to 0.9713137. Using pure ³⁷Cl at 302 K gives 0.9713390. The actual experimental isotope mixture is unspecified. No abundance weighting is assumed. Capture, recrossing, energy redistribution, tunnelling and anharmonicity are outside this calculation. The [published potential](https://doi.org/10.1038/ncomms6972) places the central backside saddle below the separated reactants. Local curvature alone cannot establish the rate-limiting process. This study provides neither an absolute rate nor a complete reaction path.

## Reusing force constants at different masses

Central differences use a step of 0.003 bohr. We use three displacement pairs for the neutral and four for the saddle. Ordinary Cartesian central differences use 15 and 18 pairs. The two centers, their searches and grid checks are separate from these counts. The common Cartesian force constants are reconstructed before changing masses or removing rotations. This gives 14 displaced gradients against 66. Timing needs a separate comparison.

| Object | Number of mass sets | Cartesian / packed displaced gradients | Largest absolute frequency error (cm⁻¹) |
|---|---:|---:|---:|
| [CH₃Cl, C₃ᵥ, SVPD](transfer/packed/ch3cl-vert-svpd.json) | 8 | 30 / 6 | 0.01164 |
| [F–CH₃–Cl⁻, C₃ᵥ, SVPD](transfer/packed/fch3cl-vert-svpd.json) | 8 | 36 / 8 | 0.01083 |
| [F–CH₃–F⁻, D₃, SVPD](transfer/packed/fch3f-diag-svpd.json) | 4 | 36 / 6 | 0.01114 |
| [F–CH₃–F⁻, C₃ᵥ, SVP](transfer/packed/fch3f-vert-svp.json) | 4 | 36 / 8 | 0.01231 |

Each four-case set has zero, one, two or three D substitutions. Chlorine-containing structures are evaluated for both ³⁵Cl and ³⁷Cl. These are **24 mass evaluations of four electronic structures**. All 24 pass the 2 cm⁻¹ test and the tighter 0.05 cm⁻¹ check against their own signed Cartesian frequencies. Each anion has one negative mode with mass-coordinate overlap above 0.99 versus its Cartesian counterpart and opposing C–halogen bond slopes. These checks apply to numerical reconstruction at fixed coordinates. For example, the vertical SVP reference gives 545.7657i cm⁻¹ and the alternative D₃ SVP reference gives 544.8943i cm⁻¹ on their respective discrete surfaces.

### Two effects of the finite grid

* **Rotations.** With the same full force constants, projecting out Euclidean rotations before changing to a mass-weighted basis alters some F–CH₃–F⁻ SVP frequencies by up to 0.12027 cm⁻¹. The [extra pair](data/augment/) added to the original D₃ internal displacements reduces the maximum error of the rotation-discarding reconstruction from 0.04059 to 0.01162 cm⁻¹ across the four mass sets. For NH₃ it changes 0.01114 to 0.01065 cm⁻¹. These are small effects at the selected grids. The additional gradients need not be worth their cost at a loose tolerance.
* **Product rule.** At 302 K the reduced frequency-product formula alone gives 0.97146605. The [rotation diagnostic](math/kie.md) gives $\rho_R=0.99988923$ and $\rho_\ddagger=0.99940533$. Multiplication by $\sqrt{\rho_\ddagger/\rho_R}=0.99975799$ recovers the direct ratio at each of the four temperatures. This diagnoses the discrete model. It cannot remove its error against experiment.

For the determinant check we apply the orthogonal translation projector on both sides of the symmetrized Cartesian matrix. It changes the 302 K ratio by −7.27 × 10⁻⁹. The independent Cartesian checker instead uses the raw symmetrized matrix. Its ratio agrees with the corresponding raw NumPy calculation within 10⁻⁹. The standard-library packed checker ignores the stored Hessian and recovers 0.97120149075 directly from the measured pairs.

## Reproduce the comparison

Run from the directory containing this page, with Python assertions enabled. The first two commands require only the standard library. The last two need NumPy.

~~~sh
python -B audit/kie.py transfer/cart/ch3cl-vert-svpd.json transfer/cart/fch3cl-vert-svpd.json --temperature 302
python -B audit/halide.py transfer/packed/ch3cl-vert-svpd.json transfer/packed/fch3cl-vert-svpd.json --temperature 302
python -B compare_rates.py
python -B isotopes.py ch3cl-vert-svpd fch3cl-vert-svpd fch3f-diag-svpd fch3f-vert-svp
~~~

For fresh gradients start from the repository root and use the [single-thread source setup](RUN.md) and a new output directory. The following commands use PowerShell.

~~~powershell
$env:SK_SADDLE_OUT='runs/halide-replay'
python -B saddles/reactant.py svpd
python -B saddles/series.py fch3cl-vert-svpd fch3f-diag-svpd fch3f-vert-svp
python -B saddles/transfer_ops.py ch3cl-vert-svpd fch3cl-vert-svpd fch3f-diag-svpd fch3f-vert-svp
python -B saddles/cart.py ch3cl-vert-svpd fch3cl-vert-svpd fch3f-diag-svpd fch3f-vert-svp
python -B saddles/compare_rates.py --data $env:SK_SADDLE_OUT
python -B saddles/isotopes.py --data $env:SK_SADDLE_OUT
~~~

To reproduce the separate rotation control use an output directory already populated with the original D₃ centers, Cartesian stencils and probes from [RUN.md](RUN.md), then run
~~~sh
python -B saddles/augment.py nh3-diag-3 fch3f-diag-3
~~~

## 中文要点

氟离子与氯甲烷反应，302 K 时完整计算给出 0.97123，压缩计算给出 0.97120，实测为 0.90 ± 0.02。两种计算均判断氘代更快，却明显低估了变化幅度。14 次与 66 次是位移梯度次数。四个电子结构可以换质量重复使用，得到的 24 组频率都通过了同模型检查。这些计算共用原始数据，不能算成 24 次独立实验。
