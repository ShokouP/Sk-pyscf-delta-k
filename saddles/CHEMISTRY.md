# Testing the stationary structures with diffuse functions

The distance and the unstable mode answer different chemical questions. Adding diffuse functions to the basis changed the symmetric C–F length from **1.7786 to 1.8194 Å**. The latter is close to the published 1.820 Å benchmark. At the same time the magnitude of the imaginary frequency went from **544.9 to 527.4 cm⁻¹**, farther from the published 576 cm⁻¹. Close agreement for a bond length cannot validate a curvature.

## Two basis sets and a change of leaving group

| Gas-phase structure | C–F (Å) | C–Cl (Å) | Unstable mode (cm⁻¹) | Lowest real frequency (cm⁻¹) |
|---|---:|---:|---:|---:|
| [F–CH₃–F⁻, def2-SVP](data/cart/fch3f-diag-3.json) | 1.7786 | — | 544.89i | 355.60 |
| [F–CH₃–F⁻, def2-SVPD](transfer/cart/fch3f-diag-svpd.json) | 1.8194 | — | 527.44i | 345.55 |
| [F–CH₃–Cl⁻, def2-SVPD](transfer/cart/fch3cl-vert-svpd.json) | 2.0924 | 2.0756 | 380.55i | 232.40 |

All three rows are local calculations at PBE0, DF-JK, PySCF level 3, with separate stationary searches and uncompressed Cartesian gradient stencils at 0.003 bohr. The first two use D₃ alignment and the last uses C₃ᵥ. The second F atom has been replaced by Cl, allowing the H plane to move away from C. The last center has an absolute H-plane offset of 0.1606 Å and a full maximum gradient component of 6.51 × 10⁻¹¹ hartree/bohr or less. See [geometry parameters](transfer/centres/).

The [independent mixed-halide checker](audit/unequal.md) finds 1 negative, 0 zero and 11 positive projected modes. The mass-normalized lowest mode has 0.9982 absolute overlap with the difference of the two bond lengths. With the sign chosen towards fluoride substitution, it shortens C–F and lengthens C–Cl. This is local evidence for the candidate substitution saddle. It establishes neither the full reaction path nor the product branching ratio.

[Szabó, Telekes and Czakó, Tables V and VII, TS2](https://www2.sci.u-szeged.hu/czako/papers/JCP_142_244301_2015.pdf) report the symmetric C–F length at AE-CCSD(T)-F12b/cc-pCVTZ-F12 and harmonic modes at FC-CCSD(T)-F12b/cc-pVTZ-F12. Their lowest real pair is 344 cm⁻¹. [Parthiban, de Oliveira and Martin, supplementary Table VI](https://arxiv.org/pdf/physics/0011029#page=49) provide mixed-halide structure comparisons. See [the calculation notes](literature/nearby.md) for model and geometry differences. These are theoretical comparisons. A same-model numerical reference tests a different source of error.

## Inspect and reproduce

The first two commands use the standard library from the repository root.

~~~sh
python -B saddles/audit/unequal.py saddles/transfer/cart/fch3cl-vert-svpd.json
python -B saddles/audit/check.py saddles/transfer/cart/fch3f-diag-svpd.json
~~~

To rerun the electronic calculations first follow [the source setup](RUN.md). Start a separate output directory. The following commands use PowerShell with the one-thread environment from that page.

~~~powershell
$env:SK_SADDLE_OUT='runs/anion-replay'
python -B saddles/series.py fch3f-diag-svpd fch3cl-vert-svpd
python -B saddles/cart.py fch3cl-vert-svpd fch3f-diag-svpd
python -B saddles/audit/unequal.py runs/anion-replay/cart/fch3cl-vert-svpd.json
~~~

## Reusing the electronic result at a different mass

The Cartesian force constants in the fixed Born–Oppenheimer approximation are shared across isotopologues. The mass-dependent definition of an internal vibration changes. [The projection analysis](math/isotopes.md) gives query counts when translation is exact but the grid breaks continuous rotation. The [harmonic rate-ratio derivation](math/kie.md) gives a low-dimensional diagnostic for the resulting product-rule error. See the [independent rate checker](audit/kie.md) and [isotope references](literature/isotopes.md). A saddle imaginary frequency alone does not predict a kinetic isotope effect.

## 中文要点

含弥散函数的基组让氟取代鞍点的键长更接近文献高等级结果，虚频却偏离得更远。换成不同端基后，F⁻ 与氯甲烷的候选鞍点仍只有一个虚频，沿该模 C–F 缩短、C–Cl 伸长。这里只检验了局部曲率和运动方向。
