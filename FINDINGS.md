# What the numerical comparisons establish

**Additional controls in 0.2.0.** The four-thread grid-only calculation was faster than the incremental variant on toluene and caffeine. Removing the original singlet gate changed none of the tested actions on eight fixed tables. [Later cases](experiments/README.md) include independently checked TDA residuals, a conditional exclusion of fragment layouts, and a local direct-integral calculation. [The comparison with prior work](COMPARISON.md) separates these claims.

[Measurements and raw files](RESULTS.md) · [Run the comparisons](BENCHMARKS.md) · [Mathematics](THEORY.md) · [Sources](REFERENCES.md)

All times below are local CPU measurements in seconds. The common comparison is to PySCF at the same numerical target. The three larger molecules have two runs per method, the five core molecules have three, and the contact and functional variants have one. One run cannot establish a reliable speed advantage. The calculations concern fixed geometries and specified neutral electronic states.

## How much comes from K?

[Caffeine](results/core-4.json) took 41.54 s natively, 29.49 s with the two-grid correction and native J/K, and 20.72 s with the incremental solver. Relative to the grid control the latter improves elapsed time by a factor of 1.42. The two full calculations may take different trajectories. The [K replay](results/k-global-core-4.json) separates that effect by holding all the densities fixed. Preparing the cache and refreshing K at fine checkpoints are included.

| K replay | Runs | Native | Exact reuse | FP32 rebuild | Delta | Atom trace |
|---|---:|---:|---:|---:|---:|---:|
| [Toluene](results/k-core-1.json) | 7 | 0.976 | 0.795 | 0.543 | 0.401 | 0.458 |
| [Caffeine](results/k-global-core-4.json) | 2 | 11.626 | 10.021 | 5.905 | 3.950 | 4.353 |

An untagged native contraction of the dense signed difference took 3.73 s on toluene. Comparing only with that implementation would overstate the gain. The default comparison keeps the native route that accepts occupied orbitals. Relative to that reference, the two delta K speedups were 2.44× and 2.94×. Restricting the measurement to changing densities outside the initial guess and fine checks gives larger ratios but excludes setup.

The maximum intermediate relative Frobenius errors of delta K were 5.61e-6 and 4.16e-6. Fine refreshes agreed within 4e-14 in absolute Frobenius norm. A trial exchange-energy error of order 1e-5 Hartree and a final SCF energy difference of order 1e-11 Hartree can coexist because the accepted energy is freshly evaluated on the target model.

## Do the larger systems keep the same electronic distribution?

| Input | Paired speedups | Max ΔP (F) | Max Δμ (D) | Max absolute Δq (e) | Expanded K cache (MB) |
|---|---|---:|---:|---:|---:|
| [Estradiol](results/large-1.json) | 1.54, 1.51 | 2.30e-6 | 1.27e-5 | 1.35e-6 | 840 |
| [Strychnine](results/large-2.json) | 1.72, 1.70 | 1.55e-6 | 1.27e-5 | 8.79e-7 | 1401 |
| [Tetrodotoxin](results/large-3.json) | 1.65, 1.76 | 2.77e-6 | 3.07e-5 | 1.98e-6 | 903 |

Each entry uses one fixed PubChem conformer, no solvent and no formal charges in the input record. Different protonation states can have different properties. Atomic charges here use the Löwdin population convention and are not observables. The cache column excludes the original DF factors, other arrays and runtime overhead.

## What changes when the basis or integral target changes?

We fixed the toluene geometry, PBE0 and level-3 grid. The following timings use two runs in reversed order without warm-up. Each density-fitted (DF) comparison uses PySCF's corresponding auxiliary basis. The comparisons in the last two rows instead use conventional four-center integrals for the fine evaluations in **both** solvers. The accelerated path still uses DF for trial iterations.

| Molecule and basis | Fine J/K | AOs | Native (s) | Delta (s) | Speedup | Max absolute ΔE (Hartree) |
|---|---|---:|---:|---:|---:|---:|
| [Toluene, cc-pVDZ](results/basis-1.json) | DF | 138 | 9.66 | 5.44 | 1.78× | 1.25e-12 |
| [Toluene, 6-31G(d)](results/basis-2.json) | DF | 114 | 7.58 | 4.15 | 1.82× | 4.55e-13 |
| [Toluene, 6-31+G(d)](results/basis-3.json) | DF | 142 | 9.93 | 5.46 | 1.82× | 2.05e-12 |
| [Toluene, def2-TZVP](results/basis-4.json) | DF | 265 | 18.87 | 11.07 | 1.70× | 1.02e-12 |
| [Toluene, def2-SVP](results/eri-1.json) | Four-center in-core | 138 | 10.59 | 5.98 | 1.77× | 1.59e-12 |
| [Naphthalene, def2-SVP](results/eri-2.json) | Four-center direct | 180 | 41.13 | 19.73 | 2.09× | 2.61e-12 |

The two direct naphthalene ratios were 2.10 and 2.07. No case here required fallback. A basis change changes the physical model. These errors compare the algorithms within a row. They do not measure proximity to the complete-basis limit or the energy change from replacing DF by four-center integrals.

## Rechecking the density outside the timed code

We passed each returned AO density to a fresh PySCF object without the orbital tags used to accelerate exchange. On [toluene](results/check-delta-core-1.json) and [iodobenzene with CAM-B3LYP and a scalar ECP](results/check-delta-functionals-1.json) the resulting total energies matched the returned values to the stored precision. Relative to a separate PySCF SCF at tighter tolerances, the respective differences were 1.14e-12 and 6.82e-13 Hartree. The relative Frobenius differences of the functional-weighted exchange matrix at the two final densities were 4.49e-8 and 3.12e-8. These comparisons include differences in the converged density. They do not measure the rounding error of one K update.

The observed projector displacements after a single fresh diagonalization were 1.36e-6 and 1.02e-6, below the corresponding frozen-Fock bounds of 4.04e-6 and 2.47e-6. These bounds only concern a fixed Fock matrix. The [audit](audit.py) uses the same electronic-structure package throughout.

A separate [caffeine audit](results/check-delta-core-4.json) gave a 2.96e-12 Hartree difference from the tighter SCF. [Naphthalene with four-center integrals](results/check-delta-eri-2.json) gave 4.77e-12 Hartree. The latter's freshly measured native orbital gradient was 1.21e-7 after PySCF's extra cycle. The tighter input gradient parameter was 1e-7, while the audit requires a measured native value below 1e-6.

## Hydrogen bonding, charge separation and stacking

Rotating the hydroxyl in salicylaldehyde from [inward](results/contacts-1.json) to [outward](results/contacts-2.json) with the same backbone changed the energy by approximately +13.95262 kcal/mol at PBE0/def2-SVP. Taking the difference again between solvers gave about −2.8e-9 kcal/mol. The rotation also changes steric and electrostatic contributions. This is a conformational difference and cannot be interpreted as a pure hydrogen-bond energy. The native dipole magnitude increased by 0.986909 D on the same rotation. The incremental answer for the change differed by 4.20e-5 D.

[Zwitterionic betaine](results/contacts-3.json) and a [sodium acetate contact pair](results/contacts-4.json) gave speed ratios of 1.71 and 1.43. Across those and the two salicylaldehydes the largest atomic charge change was 4.23e-6 e, and the largest dipole change was 4.81e-5 D. Neither a dissolved electrolyte nor an ionic crystal is represented by these isolated molecules.

The following values are in kcal/mol at frozen dimer geometries. Each monomer uses its own basis in the first two energy columns. The last column gives the original **theoretical** S66 values from the [pinned data](https://github.com/psi4/psi4/blob/aa0f3f839a19a84f8ddb1a5ad4937191984faa28/psi4/share/psi4/databases/S66.py#L102-L111). The [source notes](REFERENCES.md) distinguish that version from subsequent revisions.

| Geometry | PBE0/def2-SVP | With D3(BJ) | Delta minus native | Original S66 |
|---|---:|---:|---:|---:|
| [17, hydrogen-bonded uracil pair](results/interaction-s66-1.json) | −19.843 | −21.954 | +2.21e-9 | −17.182 |
| [24, benzene stack](results/interaction-s66-2.json) | +0.181 | −3.842 | +2.28e-8 | −2.822 |
| [26, uracil stack](results/interaction-s66-3.json) | −5.949 | −12.020 | +2.44e-8 | −9.829 |

For the [benzene stack in the full dimer basis](results/cp-s66-2.json), the Boys–Bernardi shift was +1.1403 kcal/mol. The counterpoise-corrected PBE0 value was +1.3218, and adding the same two-body D3(BJ) contribution gave −2.7018. The two solvers differed by 2.74e-8. This example shows both a sign change on adding dispersion and a large basis-set effect. A closer result for this one case does not validate the method for other stacks.

The more recent [Shi et al. benchmark](https://doi.org/10.1063/5.0254021) gives two distinct high-level comparisons on these systems. The [supplementary table](https://arxiv.org/pdf/2412.16405#page=53) reports energies in kcal/mol, with the CCSD(T) uncertainties summarizing variation across three literature estimates. These values use the same interaction-energy sign convention.

| S66 system | Compiled CCSD(T) | Fixed-node diffusion Monte Carlo |
|---|---:|---:|
| 17 | −17.42 ± 0.02 | −17.79 ± 0.10 |
| 24 | −2.70 ± 0.02 | −2.33 ± 0.07 |
| 26 | −9.71 ± 0.03 | −9.33 ± 0.08 |

The apparent agreement of the small-basis CP plus D3(BJ) answer for benzene with the rounded CCSD(T) estimate is much closer than the spread between reference methods. Error cancellation is a plausible explanation. The numerical tests of the exchange solver cannot resolve that disagreement.

## Functional dependence

The [CAM-B3LYP](results/functionals-1.json) and [PBE0](results/functionals-4.json) iodobenzene tests used the def2-SVP basis and its scalar iodine ECP. The ratios were 1.51 and 1.58. Both omit spin–orbit coupling. For p-nitroaniline [ωB97X](results/functionals-2.json) gave 1.69, whereas [M06-2X](results/functionals-3.json) used the native fallback and gave just 1.04. For the latter, the post-correction gradient was still 8.59e-4, above the 1e-5 acceptance threshold.

Two follow-ups illustrate the trade-off. [Raising the trial grid level](results/m06grid-1.json) removed the fallback but took 29.32 s versus 25.51 s natively. [Allowing up to five correction steps](results/m06more-1.json) on the original coarse grid took 24.43 s versus 27.32 s natively. The latter speed ratio of 1.12 is exploratory. Grid costs and the number of iterations can dominate a faster exchange contraction.

## What the arithmetic tensor geometry screen added

The screen uses a conditional obstruction to representing an entire integral block with a small network budget. A trigger selects a structured component to keep. The default ground-state algorithm is independent of the screen. The numerical effect of the chosen component is a separate question from the network bound.

On toluene and caffeine the atom-wise screen selected all atoms. It cost more than delta in both K replays. A global trace test with the original hypothetical relative block error of 0.10 selected no channels. At [0.01 on toluene](results/k-global-eps0.01-core-1.json) it selected one. The trial density tolerance also changed, so a [fixed-truncation replay](results/k-global-fixed-eps0.01-core-1.json) compared identical ranks and residual norms. The atom-trace variant reduced the largest relative K error from 5.61e-6 to 4.09e-6, taking 0.501 s versus 0.415 s. The collective variant reached 5.51e-6 in 0.446 s. Neither improved both accuracy and time.

For singlet TDA, the implementation stores a projected exchange table in FP32 and can preserve two partial traces in FP64. Every row below compares the first three roots against unmodified PySCF on the same orbitals with CAM-B3LYP. The control with one scalar removes only the mean diagonal. All errors are maximum absolute energy differences in eV.

| Input | Plain FP32 | Scalar | Two partial traces |
|---|---:|---:|---:|
| [Formaldehyde, def2-SVP](results/photo-control-formaldehyde.json) | 1.63e-7 | 1.00e-7 | 3.14e-8 |
| [Acrolein, 6-31G(d)](results/photo-control-acrolein.json) | 2.88e-7 | 6.93e-9 | 1.25e-8 |

The partial-trace split lowered the energy discrepancy by factors of 5.2 and 22.9 relative to plain FP32. The scalar control did better on acrolein for this particular metric. Its two-trace control also increased the maximum oscillator-strength discrepancy from 9.29e-10 to 7.75e-9 relative to plain FP32. Time differences among those FP32 variants were small and changed sign between runs. The experiment supports a representation choice, with no demonstrated speed benefit specific to running the screen. The algebra of trace projection itself uses ordinary linear algebra.

The [formaldehyde double-precision control](results/photo-formaldehyde.json) reproduced the native excitation energies to 7.82e-14 eV. Its adaptive variant accepted FP32 storage of the residual at a relative table budget of 3e-8. The dense residual took 0.2304 MB versus 0.4608 MB in FP64, plus small separate FP64 matrices. This memory comparison covers the exchange table only. The residual check uses the original AO response. No excited-state gradients or photochemical dynamics were tested.

[p-Nitroaniline](results/photo-nitroaniline.json) is an additional fixed-geometry test on a donor–acceptor molecule. For the three computed singlet TDA roots at CAM-B3LYP/6-31G(d), the largest numerical energy discrepancy fell from 8.97e-8 to 1.35e-8 eV with the two-trace split. The largest oscillator-strength discrepancy fell from 1.67e-8 to 5.12e-9. The protected solver including its original AO check took 86.72 s against 142.59 s for native TDA alone. This is one pass. The lowest root at 4.776 eV has a length-gauge oscillator strength of 0.486. Directly matching it by index to the lowest listed [QUESTDB](https://github.com/pfloos/QUESTDB/blob/221f3648576670b80a547c2aafa98cfdec62d35d/data/json/MAIN/nitroaniline.json) singlet would require further electronic-state assignment.

## A five-state photoswitch example

For [trans-azobenzene](results/photo-azobenzene.json) with 216 spherical AOs, CAM-B3LYP/6-31G(d) and grid level 2, a common native reference took 36.41 s. That shared step is excluded below. The dense exchange table had dimension 8064 and occupied 260.11 MB in FP32. The two-pair floor was 380.88 against a budget of 16. All three paths agreed on the C2h sequence Bg, Bu, Bu, Ag, Ag. The largest residual on the unmodified PySCF response was 4.73e-7 Hartree.

| Method | Solve (s) | Including native residual check (s) | Max energy difference (eV) | Max oscillator-strength difference |
|---|---:|---:|---:|---:|
| Native | 825.45 | 842.43 | Reference | Reference |
| Projected FP32 | 400.37 | 418.53 | 6.70e-8 | 2.21e-8 |
| Projected with partial traces | 390.88 | 405.41 | 3.55e-8 | 4.71e-9 |

The guarded response including validation was 2.04× faster than the native solver alone. Including the additional check in both paths gives 2.08×. Most time savings are already present with plain projection. The additional 13 s difference between the projected variants on this single run is insufficient to claim a speed advantage for the trace split. The observed precision gain is clearer. The five roots were matched by overlap, with the same order in every method.

## Gas-phase optical measurements and theory

The lowest singlet of [acrolein](results/photo-acrolein.json) was a weak transition at 3.81916 eV with oscillator strength 4.48e-5. [Aidas et al., §III A](https://research.vu.nl/ws/portalfiles/portal/2615603/234274.pdf#page=5) measured the n→π* absorption maximum at 3.69 eV in the vapor and 3.94 eV in water. Our gas-phase result is 0.129 eV above the vapor peak. The first listed neutral singlet in [QUESTDB](https://github.com/pfloos/QUESTDB/blob/221f3648576670b80a547c2aafa98cfdec62d35d/data/json/MAIN/acrolein.json) has a theoretical best estimate of 3.723 eV. The comparison uses a plausible lowest weak-band assignment. The fixed-nuclei calculation omits vibrational line shapes and solvent effects. Neither reference should be used as a numerical convergence target for CAM-B3LYP/6-31G(d) TDA.

For the centered trans-azobenzene example, the lowest Bg state was dark at 2.853 eV. The first bright Bu state was at 4.375 eV with length-gauge oscillator strength 1.044. [Gas-phase EELS, Table 1](https://homeweb.unifr.ch/allanm/pub/ma/pictures_etc/papers/azobenzene_PCCP_2011.pdf#page=5) places the corresponding assigned bands at 2.78 and 4.10 eV, offsets of approximately +0.073 and +0.275 eV in this calculation. The paper discusses overlap and ambiguity in assigning the 3.91 and 4.10 eV features. The first listed Bg and Bu theoretical best estimates in [QUESTDB](https://github.com/pfloos/QUESTDB/blob/221f3648576670b80a547c2aafa98cfdec62d35d/data/json/CHROM/azobenzene.json) are 2.871 and 4.231 eV. A common symmetry and a strong transition aid interpretation. Neither uniquely identifies an experimental peak.
