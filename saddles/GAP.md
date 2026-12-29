# Can the Hessian shortcut account for the experimental discrepancy?

29 December 2026 · [Predictions frozen before scoring](https://github.com/ShokouP/Sk-pyscf-delta-k/blob/549b4f1b83cfcbdab332bc17c897a45fcab4dbe7/saddles/BROMIDE.md) · [Measured values and interpretation](SCORE.md) · [Calculation](gap.py) · [Reuse](https://creativecommons.org/licenses/by/4.0/)

**For chloride reacting with methyl bromide, returning to full Cartesian differences moves the calculated ratio from 0.986807 to 0.986855.** The [thermal experiment](https://doi.org/10.1016/S1387-3806%2801%2900398-0) gives 0.77 ± 0.03. The numerical shortcut in this calculation is much too small to explain that discrepancy.

## Direct check after archiving

One new set of 102 Cartesian displacements covers CH₃Br and both anions. All use their own stationary geometries, fresh tight density-fitted PBE0/def2-SVPD solves and a 0.003 bohr central step. The archived probes had required 22 displaced gradients in total by reusing the neutral. These are counts, excluding the centers. See the [separate fixed-geometry timings](PAIR.md) for a timed comparison.

| Incident ion | Leaving isotope | T (K) | Frozen prediction | Cartesian check | Prediction − check | Max frequency error (cm⁻¹) |
|---|---|---:|---:|---:|---:|---:|
| [F⁻](transfer/comparisons/comparison-f.json) | ⁷⁹Br | 302 | 1.00052193 | 1.00054283 | −0.00002089 | 0.01143 |
| F⁻ | ⁸¹Br | 302 | 1.00055673 | 1.00057762 | −0.00002089 | 0.01143 |
| [³⁵Cl⁻](transfer/comparisons/comparison-cl.json) | ⁷⁹Br | 300 | 0.98680677 | 0.98685462 | −0.00004785 | 0.01486 |
| ³⁵Cl⁻ | ⁸¹Br | 300 | 0.98684898 | 0.98689682 | −0.00004784 | 0.01486 |

The three [full stencils](transfer/cart/) pass the stationarity, mode-count and local substitution tests. All four comparisons pass both 2 and 0.05 cm⁻¹ as well as the absolute ratio threshold of 0.001. The maxima include zero through three D substitutions at the chosen bromine mass. Fluoride with methyl bromide lies on the same side of one in both calculations. The two methods share the electronic model and finite grid. Agreement between them cannot establish the measured sign.

## A more demanding inverse question

How small could a **different** perturbation be and still move the packed ratio to the printed experimental range? We allow a separate symmetric change in the neutral and saddle force matrices. Each change is shared between H and D. Hold masses, temperatures, geometries, inertia tensors and the harmonic partition model fixed. Remove translations, without imposing three continuously free rotations on this discrete grid. The cost is the larger of the two Cartesian spectral norms, in hartree/bohr². Include only final matrices with the required projected mode counts.

The lower endpoint below excludes every smaller perturbation in this model, including one selected specifically to change the isotope ratio. The upper endpoint comes from an explicit trial direction that brackets a crossing by continuity. The estimates use double-precision numerical evaluation of the [finite bounds](math/accuracy.md). Endpoints are rounded conservatively for presentation. They are not formal interval certificates.

| Reaction | Observed matrix error | Target at near edge | Lower estimate | Upper witness | Lower / observed |
|---|---:|---:|---:|---:|---:|
| F⁻ + CH₃Cl | 4.390 × 10⁻⁶ | 0.92 | 4.872 × 10⁻⁴ | 6.970 × 10⁻⁴ | 111.0 |
| F⁻ + CH₃Br | 4.343 × 10⁻⁶ | 1.00 | 6.123 × 10⁻⁶ | 6.353 × 10⁻⁶ | 1.41 |
| Cl⁻ + CH₃Br | 4.343 × 10⁻⁶ | 0.80 | 1.094 × 10⁻³ | 2.668 × 10⁻³ | 252.0 |

| Reaction | Target at center | Lower estimate | Upper witness | Lower / observed |
|---|---:|---:|---:|---:|
| F⁻ + CH₃Cl | 0.90 | 6.215 × 10⁻⁴ | 9.800 × 10⁻⁴ | 141.6 |
| F⁻ + CH₃Br | 0.98 | 1.317 × 10⁻⁴ | 2.525 × 10⁻⁴ | 30.3 |
| Cl⁻ + CH₃Br | 0.77 | 1.194 × 10⁻³ | 3.154 × 10⁻³ | 274.9 |

The observed column uses the larger of the two norms of the differences between the packed and translation-projected Cartesian matrices. The last column uses the unrounded estimates. The printed experimental uncertainties come from [different protocols](literature/bromide.md). Their endpoints are numerical targets only. No confidence level is inferred.

### How the estimates work

Let $Q_s$ span the translation-free slice at species $s$ and write the change as $Q_s E_s Q_s^\top$, with $\|E_s\|_2\le e$. Let $G_s$ be the shared H-minus-D log vibration sensitivity in that slice. Let $[l_s(e),u_s(e)]$ be the intersection of the two remainder intervals in Eqs. (8) and (13) of [the derivation](math/accuracy.md), using the worst-case Frobenius bound there. For $e$ below both zero-mode radii, any new ratio $y'$ satisfies

$$
\log(y'/y)\ \ge\
-e(\|G_S\|_*+\|G_R\|_*) + l_S(e)-u_R(e).
$$

This follows by subtracting the two species intervals and using duality of the spectral and nuclear norms. If the right side exceeds $\log(y_{\rm target}/y)$, every admissible perturbation at that budget misses the target. Bisection finds such a tested budget. The implementation evaluates the ball terms via a test perturbation of norm $e$. It uses the norm alone in these terms, never the test perturbation's observed effect.

For the witness increase the reactant along the matrix sign of its sensitivity and decrease the saddle along its own matrix sign. Preserve the group by averaging, remove numerical translation components, and normalize the directions to unit spectral norm. Evaluate the complete partition functions along this trial ray, staying below the singularity radius. The first successful interval from the search gives a feasible upper estimate. The ray need not be globally optimal. These perturbations describe changes to a mathematical force matrix. No assertion is made that a particular electronic structure method generates them.

## Reproduce

Run from this directory with NumPy. The first two commands read the gradient records. The last one repeats the inverse calculation including the comparison with observed matrix errors.

~~~sh
python -B predict.py --compare
python -B isotopes.py ch3br-vert-svpd fch3br-vert-svpd clch3br-vert-svpd
python -B gap.py --cart
~~~

To regenerate the complete bromide stencils, use the same output directory as a fresh [bromide calculation](BROMIDE.md#replay), from the repository root. The following commands use PowerShell.

~~~powershell
python -B saddles/cart.py ch3br-vert-svpd fch3br-vert-svpd clch3br-vert-svpd
python -B saddles/predict.py --data $env:SK_SADDLE_OUT --compare
~~~

## 中文要点

把三套溴甲烷相关结构的 102 次完整位移都算过后，氟离子和氯离子两组比值分别只变了约 0.000021 和 0.000048。再允许矩阵朝最不利方向变化，固定几何与谐振子模型时，要让氯离子这组到达 0.80，误差预算的数值下界约为实测重建误差的 252 倍。该结论限定在给定的力常数模型内，不能判定缺失的物理机制。
