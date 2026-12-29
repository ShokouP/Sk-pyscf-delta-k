# Cold electronic starts for a kinetic isotope ratio

29 December 2026 · [Model and experimental accuracy](RATES.md) · [Reconstruction](PACKING.md) · [Raw runs](transfer/pair/svpd/) · [Independent readout](pair_check.py)

**From two fixed geometries to one isotope ratio, the median wall time fell from 17.202 to 12.037 s, a 1.43× speedup.** Both runs already use the same seven displaced gradients. Both start from the default atomic guess without a saved electronic solution. They differ in how the two central electronic solutions and their reusable response operators are obtained.

The example is gas-phase F⁻ reacting with CH₃Cl or CD₃Cl, at 300 K, with ³⁵Cl, restricted PBE0/def2-SVPD, DF-JK and a moving level 3 grid. The primary numerical reference is 0.97116656 from full Cartesian differences. The [disagreement with experiment](SCORE.md) on methyl bromide and the [known chloromethane discrepancy](RATES.md) limit the chemical conclusions. No runtime benefit is attributed to arithmetic tensor geometry.

## The measured differences

| Route | Displaced gradients | Target calls | Time at both centers, s | Wall, s | Wall range, s | CPU, s | Max frequency error (cm⁻¹) | Absolute ratio error |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| A | 14 | 86 | 9.758 | 28.842 | 27.957–30.665 | 27.031 | 0.01160 | 2.963 × 10⁻⁵ |
| B | 14 | 86 | 9.162 | 28.559 | 26.644–29.963 | 26.859 | 0.01164 | 2.961 × 10⁻⁵ |
| C | 14 | 57 | 3.572 | 22.951 | 21.868–23.818 | 21.531 | 0.01164 | 2.961 × 10⁻⁵ |
| A1 | 7 | 58 | 8.957 | 18.291 | 17.387–18.551 | 16.969 | 0.02739 | 2.118 × 10⁻⁵ |
| B1 | 7 | 58 | 8.792 | 17.202 | 16.226–18.002 | 16.391 | 0.02748 | 2.116 × 10⁻⁵ |
| C1 | 7 | 29 | 3.525 | **12.037** | 11.791–13.351 | 11.469 | 0.03964 | 9.734 × 10⁻⁶ |

Times are medians of three interleaved rounds per route. Each range shows the smallest and largest wall time. The separate [pilot](transfer/pair/svpd/pilot/) is excluded. The errors are maxima across the three runs, both masses and all modes where applicable. The term “target calls” uses the [implementation's instrumented target evaluations](../gradients/routes.py). They have different costs. The table counts complete timings rather than estimating them from this counter.

1. **A and A1** use a tight native PySCF solution at each center. The displaced solver builds its orbital response afresh when required.
2. **B and B1** keep the same native centers and reuse the central response at the displacements. The small timing differences between A and B are not resolved by these three repeats.
3. **C and C1** first converge on a coarse grid. They solve projected orbital corrections and re-evaluate on the target grid. When the final trial step is small enough they keep its linearized response for subsequent displacements. This happened in all 12 C and C1 center solves. A failed solve would fall back to tight native SCF. In all six methods, a positive occupied–virtual gap and an orbital residual no larger than $3\times10^{-9}$ hartree are required for acceptance.

The unsuffixed routes use central displacements of 0.003 bohr. They reuse a reflected positive-side electronic state for the negative point. Routes ending in 1 use forward differences of 0.00003 bohr with the central gradient. Each route uses three probes for the neutral and four for the saddle. All share the same molecular coordinates, grid alignment and isotopic mass projections. The difference scheme and step both change between the two sets. The relative advantage from C over B is 1.24× for central differences and 1.43× for forward differences.

The strongest native-center control is B1. Its 58 target calls include 37 at the centers. C1 uses 29 calls, eight of them at the centers. Both use **21 calls at displaced structures**. The change in center time accounts for almost all the observed wall-time saving. The experiment combines coarse initialization, the correction solver and response reuse. It does not measure a separate speedup from any one of those changes. Error cancellation in the C1 ratio is specific to these inputs. Its maximum frequency error is larger than B1's.

## Scope and checks

The timer includes the construction of the molecules, the two MINAO guesses, electronic solves, nuclear gradients, probe design, matrix recovery, both mass-dependent spectra and the partition functions. It excludes the original stationary searches, stored-input reads, one-time grid covariance checks, library imports, a nitrogen warm-up and the independent comparison against Cartesian differences. The baseline is the fastest measured route using native central SCF among these four controls. A comparison with complete Cartesian displacement counts, or with other electronic structure packages, would answer a different question.

CPU runs used one low-priority worker pinned to a single logical core on an Intel Core Ultra 9 275HX, one numerical thread, Python 3.12.10, PySCF 2.15.1, NumPy 2.5.4 and no GPU. All 18 main runs passed the following checks without fallback.

* Central Cartesian gradient components at most $10^{-5}$ hartree/bohr, all electronic gaps positive and residuals within tolerance.
* Nine stable projected modes for the neutral. One negative and eleven positive modes at the saddle, mass-weighted overlap above 0.99 for the negative mode, and opposing C–halogen bond slopes.
* Signed frequency discrepancies at most 2 cm⁻¹, and a rate-ratio change at most 0.001. All also pass a separate 0.05 cm⁻¹ check.

The calculation covers one small substrate and one temperature in this timing panel. Neither scaling with size nor multithreaded performance follows from these measurements.

## Reproduce

From the repository root, NumPy alone suffices to verify the source checksums stored under the saddle scripts, schedule, individual electronic tolerances, gradient differences, eigenmode checks, ratio and medians.

~~~sh
python -B saddles/pair_check.py --panel pilot
python -B saddles/pair_check.py --panel main
~~~

After the [source setup](RUN.md), a single fresh calculation or a separate whole panel can be run as follows in PowerShell. A fresh check directory needs the raw Cartesian references and their centers. Use the supplied inputs for these fixed-geometry timings.

~~~powershell
$env:SK_SADDLE_OUT='runs/ratio-replay'
New-Item -ItemType Directory -Path $env:SK_SADDLE_OUT
Copy-Item -Recurse -LiteralPath saddles/transfer/cart,saddles/transfer/centres -Destination $env:SK_SADDLE_OUT
python -B saddles/pair_run.py --route C1
python -B saddles/pair_run.py --panel main
python -B saddles/pair_check.py --panel main --data $env:SK_SADDLE_OUT
~~~

[The runner](pair_run.py) takes only the geometry and model from each center file. [The solver](fastpair.py) never receives a reference gradient or a comparison value. The [archived timings](transfer/pair/svpd/main/) include raw steps, point gradients and hashes. Study text and original results are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

## 中文要点

两种最快的路线都从给定几何出发，都算七次位移梯度。改动集中在两个中心的自洽求解，中心的目标计算调用从 37 次降到 8 次，位移点保持 21 次。三轮交错计时，中位数由 17.20 秒降到 12.04 秒，省时约 30%。没有计入搜索过渡态的时间，暂不能推广到大分子。
