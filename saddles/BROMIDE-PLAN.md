# Two gas-phase substitution tests before comparing with published kinetic isotope effects

29 December 2026 · Protocol fixed after seeing the F⁻ + CH₃Cl result · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

**Question.** Does the same molecular model predict the size and direction of the secondary H/D kinetic isotope effect for two substitution reactions on a different methyl halide? A separate question is whether the compressed electronic calculation reproduces the full numerical model.

The observable is the ratio of thermal bimolecular rate coefficients $k(X^-+\mathrm{CH}_3\mathrm{Br})/k(X^-+\mathrm{CD}_3\mathrm{Br})$ for bare ions. The following choices precede the new electronic calculations. A literature reader has confirmed the existence of both pairs and the experimental conditions. The comparison values and their direction are being withheld from the calculation step. The experiments are published and the first paper was already consulted for a different reaction. This is a prospectively fixed computational exercise, with no claim of a blinded experiment or of an independent experimental replication.

| Incident ion | Temperature | Prespecified reference |
|---|---|---|
| F⁻ | 302 K | [O’Hair et al. (1994), pp. 3609–3610, Table 1](https://doi.org/10.1021/ja00087a061), bare reagent |
| ³⁵Cl⁻ | 300 K | [Kato et al. (2001), pp. 224–226, Table 1](https://doi.org/10.1016/S1387-3806%2801%2900398-0), thermal measurements of that work |

## Model fixed in advance

1. Optimize separated CH₃Br and the two axial backside stationary points on the same density-fitted, restricted PBE0/def2-SVPD model with a moving level 3 grid. Use the same all-electron implementation and convergence targets as for the fluoride plus chloromethane pair. Use carbon as origin, the threefold axis along (1,1,1), one projected C–H direction along (2,−1,−1) and two equivalent hydrogens. Allow the hydrogen plane to move relative to carbon. Seek a local solution only. Report failures or restarts.
2. Require the maximum absolute Cartesian gradient component to be at most $10^{-5}$ hartree/bohr, zero internal negative modes for the separated neutral, one for each saddle and opposite C–X and C–Br changes along the negative mode. Record its overlap with the totally symmetric internal subspace. Do not infer global connectivity from local curvature.
3. Use three unit probes for the neutral and four for each saddle, central displacements of 0.003 bohr, with the full translation-free reconstruction in [PACKING.md](PACKING.md). Reproject separately for H and D on the same potential. Primary masses are ¹²C, ¹H or ²H, ¹⁹F, ³⁵Cl and ⁷⁹Br. Repeat the mass step with ⁸¹Br as a sensitivity check. The [NIST bromine masses](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=Br) are 78.9183376 and 80.9162897 u. No claim is made about enrichment of the measured methyl bromide.
4. Use rigid rotations, classical translation and unscaled quantum harmonic vibrations including zero point contributions once. Omit the unstable mode. Use no fit, frequency scale, tunnelling correction or correction from the known chloromethane error. The separated monatomic ion cancels from the ratio.
5. Archive both predictions before bringing the experimental numbers into the comparison. Independently compute the 30 + 36 + 36 displaced Cartesian gradients at these same geometries if the numerical gates allow. Report the maximum signed-frequency discrepancy for either mass, with targets of 2 cm⁻¹ and, separately, 0.05 cm⁻¹. Require $|\Delta(k_H/k_D)|\le 0.001$ for numerical agreement. Retain and explain failed cases. Disclose any implementation correction after archiving.

## Reading the test

For each reaction report the signed and absolute deviations from experiment, the direction relative to unity, and whether the estimate falls within the published uncertainty as printed. Also compare absolute deviation with the parameter-free prediction 1. Do not treat uncertainty as a confidence interval without the source's definition. A central-saddle model neglects capture, transmission, recrossing and competing microscopic routes. Two ratios on the same substrate do not establish general predictive accuracy.
