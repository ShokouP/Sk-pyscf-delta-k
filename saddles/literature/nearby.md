# O1NumHess and two gas-phase substitution benchmarks

29 December 2026 · Published results and comparison criteria only

## What the gradient count measures

Wang, Luo, Wang and Liu released [arXiv v1 on 11 August 2025](https://arxiv.org/abs/2508.07544). The [bibliographic record](https://www.lifescience.net/publications/1513363/o1numhess-a-fast-and-accurate-seminumerical-hessia/) dates online publication to 21 October. The [JCTC issue of 11 November 2025](https://doi.org/10.1021/acs.jctc.5c01354) gives 21, 10893–10909. Section and figure numbers below follow the [public preprint](https://arxiv.org/html/2508.07544v1).

**Model, §§III–IV and Appendices A–B.** O1NumHess fits a symmetric, distance-penalized local Hessian, then alternates low-rank corrections and symmetrization. It uses a modified model Hessian to design directions. Bounded neighborhood size and low numerical rank of distant couplings support the constant-gradient argument. Negative modes can trigger extra probes, whose number may need capping. The cost of a gradient still depends on molecular size.

**Counting, §§V.1–V.2.** For a nonlinear isolated molecule, let $q$ count sampled nonrigid directions including refinements. The reported scheme uses $q+2$ gradients, one at the center, two for breathing and one for each remaining direction. It infers six rigid responses by symmetry. Thus the stated ceiling is $3N-4$ gradients for $N$ atoms, against $6N$ for Cartesian central differences. Continuous rotation covariance requires a separate check on a lab-fixed grid. Displaced solves reuse the center wavefunction.

**Evidence.** Section V used BDF, B3LYP-D3/def2-SV(P), 64 OpenMP threads and versions [775fb47](https://github.com/ilcpm/O1NumHess) and [6ee65eb](https://github.com/ilcpm/O1NumHess_QC) identified by the authors. Table 1 simulates gradient differences with exact Hessian products. In actual WCCR10 calculations the count levels off near 120 and 26 of 30 systems have a sorted-frequency mean absolute deviation below $5\ \mathrm{cm}^{-1}$ (Figs. 4–5). This statistic leaves the largest error and saddle index open. A direct comparison needs identical gradients, grids, geometry, tolerances and hardware, with setup, restarts, refinements and failures counted for both methods. The paper supplies no matched small-saddle speed ratio.

## Reference structures and curvatures

- **F⁻ + CH₃F.** [Szabó, Telekes and Czakó (2015)](https://doi.org/10.1063/1.4922616), [§II, Tables V and VII, TS2, Accurate columns](https://www2.sci.u-szeged.hu/czako/papers/JCP_142_244301_2015.pdf). Both C–F distances are 1.820 Å, C–H is 1.069 Å and H–C–F is 90° at AE-CCSD(T)-F12b/cc-pCVTZ-F12. FC-CCSD(T)-F12b/cc-pVTZ-F12 gives one imaginary frequency of $576i\ \mathrm{cm}^{-1}$ and a lowest real pair at $344\ \mathrm{cm}^{-1}$. The fitted potential gives $566i\ \mathrm{cm}^{-1}$.
- **F⁻ + CH₃Cl.** [Parthiban, de Oliveira and Martin](https://doi.org/10.1021/jp0031000), [computational methods and supplementary Table VI, F/Cl](https://arxiv.org/pdf/physics/0011029). Their B3LYP/cc-pVTZ(+X) row gives C–F 2.143 Å, C–Cl 2.091 Å, C–H 1.070 Å and H–C–Cl 99.0°. Here (+X) adds diffuse functions on halogens. The CCSD(T)/spdfg row credited to Schmatz et al. in footnote b gives 2.030, 2.121, 1.072 Å and 96.3°, respectively. Unequal axial atoms preclude exchanging the two ends by symmetry.

These are cross-method chemical checks. Numerical recovery error requires a reference at the same electronic model and orientation. No calculations were run for this note. Original commentary is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
