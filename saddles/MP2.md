# Does switching the electronic model fix the measured H/D ratios?

29 December 2026 · [Raw default-response records](controls/) · [Tighter response and Cartesian records](strict/) · [Audit](mp_audit.py) · [License](LICENSE.md)

**The result depends on the reaction.** For fluoride plus methyl chloride, a frozen-core MP2 calculation reduces the absolute discrepancy from 0.071 to 0.015. For fluoride plus methyl bromide it increases the discrepancy from 0.021 to 0.071. For chloride plus methyl bromide the discrepancy is still 0.181. These are retrospective comparisons. All three experimental values and the published chloromethane calculation were known before these runs.

| Gas-phase reaction | T (K) | Experiment | PBE0 | MP2 | MP2 minus experiment |
|---|---:|---:|---:|---:|---:|
| F⁻ + CH₃Cl | 302 | [0.90 ± 0.02](https://doi.org/10.1021/ja00087a061) | 0.97120149 | 0.91495780 | +0.014958 |
| F⁻ + CH₃Br | 302 | [0.98 ± 0.02](https://doi.org/10.1021/ja00087a061) | 1.00052193 | 0.90878897 | −0.071211 |
| Cl⁻ + CH₃Br | 300 | [0.77 ± 0.03](https://doi.org/10.1016/S1387-3806%2801%2900398-0) | 0.98680677 | 0.95066594 | +0.180666 |

The observable is $k_H/k_D$ for methyl versus fully deuterated substrate, using ³⁵Cl and ⁷⁹Br where applicable in the calculation. Both columns use def2-SVPD and the same unscaled harmonic transition-state expression with one unstable mode removed and no tunnelling correction. Each model has its **own stationary geometries**. The difference therefore includes geometry relaxation. The PBE0 column uses fitted Coulomb and exchange and the MP2 column uses conventional four-center integrals. Both use the same symmetry reduction and central displacements of 0.003 bohr. The experimental rates are overall reaction rates. [Measurement notes for the chloride substrate](literature/kie.md) and [both bromide reactions](literature/bromide.md) explain the different uncertainty conventions.

In particular, [Kato et al., Table 1](https://doi.org/10.1016/S1387-3806%2801%2900398-0) give several earlier results in addition to their own. Substituting the older 0.88 for their 0.77 would change the apparent agreement. We retain the value fixed in the [earlier comparison](SCORE.md). The published [PBE0 predictions](https://github.com/ShokouP/Sk-pyscf-delta-k/blob/549b4f1b83cfcbdab332bc17c897a45fcab4dbe7/saddles/BROMIDE.md) are unchanged.

## A check against the older calculation

[Davico and Bierbaum (2000), computational details pp. 1741–1742 and Tables 3–4 on p. 1745](https://doi.org/10.1021/ja993093x) give **0.91** for F⁻ + CH₃Cl at 300 K, using a frozen-core MP2/6-31++G** harmonic treatment. We tested the Cartesian and spherical d-shell conventions separately. The transition-structure span is the sum of the two axial carbon–halogen distances.

| MP2 calculation | $k_H/k_D$ at 300 K | At 302 K | Span (Å) |
|---|---:|---:|---:|
| Six d functions, default response, 14 displaced gradients | 0.91541742 | 0.91595124 | 4.14444 |
| Six d functions, checked response, 14 | 0.91541761 | 0.91595143 | 4.14444 |
| Six d functions, checked response, 66 | 0.91545445 | 0.91598802 | 4.14444 |
| Five d functions, checked response, 14 | 0.91790640 | 0.91842342 | 4.14657 |
| def2-SVPD, checked response, 14 | 0.91438887 | 0.91495780 | 4.17094 |

The six-d span rounds to the reported 4.14 Å. Our reactant rotational partition ratio $q_D/q_H=1.73677$ is close to the reported 1.73. The six-d and five-d isotope effects both round to **0.92** at 300 K. The last digit of the published 0.91 was not reproduced. Changing to def2-SVPD also changes the physical calculation, so its rounding cannot validate the earlier basis result.

On the same six-d geometries the tighter orbital response changes the reduced 302 K ratio by $1.86\times10^{-7}$. With the tight response the 14-gradient versus 66-gradient difference is $-3.659\times10^{-5}$ and the largest frequency difference is **0.01259 cm⁻¹**. The 66-gradient comparison is specific to this reaction and basis. The def2-SVPD column above uses only reduced displacements. No MP2 timing advantage is inferred.

## What is checked

* [mp_control.py](mp_control.py) uses restricted HF, conventional all-electron frozen-core MP2 and analytic MP2 gradients. The lowest occupied spatial orbitals are frozen in counts of 1 per C or F, 5 per Cl, 14 per Br, none per H. There is no effective core potential. The starting coordinates come from the PBE0 records. The stationary points are solved in the axial symmetry subspace and checked in all Cartesian components.
* [mp_response.py](mp_response.py) replaces the response linear solve inside the same gradient driver for one serial process. For gap matrix $D$ and response action $V$ it solves $X+D^{-1}V(X)=-D^{-1}B$ by GMRES with absolute tolerance $3\times10^{-12}$ and zero relative tolerance. It explicitly re-evaluates both residual norms. The six-d geometry is held fixed at the first MP2 solution to isolate response error. Five-d and def2-SVPD geometries are optimized with the checked response.
* Across the **nine retained centers plus 130 displacements** of the checked-response panel, the largest occupied–virtual RHF block norm is $7.11\times 10^{-11}$ hartree or less and the smallest gap exceeds 0.398 hartree. One RHF solution used a restart. The largest preconditioned and unscaled response residuals are below $3.00\times10^{-12}$ and $2.39\times10^{-11}$ respectively. The largest stationary Cartesian gradient component is below $1.49\times10^{-9}$ hartree/bohr. Geometry-search iterates do not enter these counts.
* [mp_check.py](mp_check.py) reconstructs each matrix from the stored gradients. It checks the projected inertia, the negative mode's symmetry and the opposite signs of the changing bond distances. The 14 displacements cover three reactant and four saddle directions, each sampled on both sides. The 66-gradient comparison samples all 15 + 18 Cartesian coordinates on both sides.

## Does the same 78-byte encoding transfer?

We applied the [39-coefficient encoder](STORAGE.md) unchanged to the three reduced MP2/def2-SVPD matrix pairs. This comparison isolates coefficient rounding relative to each unrounded reduced matrix. The criterion used to choose adjacent binary16 numbers differentiates the computed ratio. No experimental rate is used. These are the same reactions with a different electronic model.

| Reaction | Nearest binary16 Δ ratio | Coordinated binary16 Δ ratio | Largest frequency error, nearest → coordinated (cm⁻¹) |
|---|---:|---:|---:|
| F⁻ + CH₃Cl | −0.0013065 | −0.00000234 | 0.395 → 0.513 |
| F⁻ + CH₃Br | −0.0003697 | +0.00000681 | 0.481 → 0.420 |
| Cl⁻ + CH₃Br | −0.0003919 | +0.00001938 | 0.600 → 0.650 |

The maximum absolute ratio error drops by a factor of about **67** at the same **78 coefficient bytes**. File headers, coordinates and mass data are additional. The largest frequency error worsens in two of three cases. None of the binary16 rows would pass a 0.05 cm⁻¹ test. This is a useful representation for this particular observable and tolerance. Use higher precision if the individual modes are the main target.

As a separate control, rounding symmetry-related **Cartesian entries** with up to two coordinated switches per molecule gives absolute ratio errors near 0.000153, 0.000075 and 0.000032. Those counts do not use the 39-coordinate format. The floating-point rounding diagnostics here are distinct from the exact [discrete certificate](CERTIFICATE.md) for PBE0.

## Reproduce

From this directory, with Python and NumPy, reconstruct the archived calculations, check source digests and compare the two encodings. No integral calculation or download is required.

~~~
python -B mp_audit.py
python -B mp_check.py --data strict --model 6d --kind compare
python -B codec.py --data strict --method svpd fcl fbr clbr
python -B rounding.py --data strict --method svpd fcl fbr clbr
~~~

To regenerate all gradients use the [one-thread environment](../gradients/RUN.md), PySCF 2.15.1, NumPy 2.5.4 and SciPy 1.18.1. Run the following PowerShell commands from the repository root in a fresh output location. Only read the reference directories supplied with the project. The response substitution is scoped to the serial driver and restored on exit.

~~~
$env:SK_SADDLE_OUT='runs/mp-default'
python -B saddles/mp_control.py 6d ch3cl fch3cl
$env:SK_SADDLE_OUT='runs/mp-checked'
python -B saddles/mp_response.py 6d ch3cl fch3cl --fixed runs/mp-default
python -B saddles/mp_response.py 6d ch3cl fch3cl --fixed runs/mp-default --stencil cart
python -B saddles/mp_response.py 5d ch3cl fch3cl
python -B saddles/mp_response.py svpd ch3cl fch3cl ch3br fch3br clch3br
python -B saddles/mp_audit.py --controls runs/mp-default --strict runs/mp-checked
~~~

These tests ask how much changing the electronic model shifts a harmonic isotope effect. They cannot separate capture, complex formation, anharmonic motion or recrossing in the actual reaction. They also do not rank MP2 as a faster or more generally accurate electronic solver.
