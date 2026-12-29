# Molecular saddle frequencies on a finite angular grid

* **Separate far-field Coulomb study** · [Revised conditional storage test at 75 Å](response/MOMENT.md) · [Filed inputs and scope](../CENTERED.md)
* **When can ATG add information?** · [How three lists of controls give 15, 23 and 33](response/PROFILE.md) · [Adding side-bond tests gives 143](response/SIDE.md) · [Original rank controls](response/CUTOFF.md) · [8,640 formaldehyde comparisons](response/results/atg0.json)
* **CPU analytic Hessian with grid response** · [Algorithm and checks](response/) · [Numerical precision](response/RESULTS.md) · [Variational correction](response/VARIATIONAL.md) · [Which directions to solve](response/DIRECTIONS.md)
* **Hybrid meta-GGA gradients** · [Six comparisons, 144 solves and XYZ instructions](meta/README.md) · [Test protocol](meta/PLAN.md) · [Energy and derivative code](meta/fifth.py) · [Three-step pilot](meta/pilot/) · [Correction algorithm](meta/correction.py)
* **Adaptive isotope shifts** · [Seven Hessian replays](local/EXTREMA.md) · [Code](local/extrema.py) · [Full comparison](local/results/challenge.json)
* **How much of the Hessian is necessary?** · [Sharp bounds at minima](math/completion.md) · [A comparison of two unstable modes](math/shared_roots.md) · [Inexact products](math/noisy_local.md) · [Comparison protocol](local/EXTENSION-PLAN.md)
* **Rhodium catalysis** · [Four 132-atom structures and measured carbon isotope effects](local/RHODIUM.md) · [Finite conversion](math/conversion.md) · [Paired carbon sites](math/contrast.md)
* **Organic catalysis** · [Two 43-atom transition structures](local/README.md) · [Complementary-block error bound](local/BOUND.md) · [Mass projection](audit/local_projection.md) · [Negative-mode ratio](audit/negative_ratio.md) · [Thermal product bounds](math/local_saddle.md)
* **Precision and storage** · [39 coefficients and a 78-byte test](STORAGE.md) · [Certified reversal](CERTIFICATE.md) · [39 force-constant coordinates](JOINT.md) · [When FP16 reverses a ratio](PRECISION.md)
* **Kinetic isotope effects** · [Chloromethane timing](PAIR.md) · [Methyl bromide timings](REUSE.md) · [14-gradient H/D rate ratio](RATES.md) · [Full bromide stencils and error budgets](GAP.md) · [Experimental scores](SCORE.md) · [MP2 comparison](MP2.md) · [Two methyl bromide predictions](BROMIDE.md) · [Bromide test protocol](BROMIDE-PLAN.md) · [Isotope probes](PACKING.md)
* **Vibrational calculations** · [Diffuse anions and F⁻ + CH₃Cl](CHEMISTRY.md) · [End-to-end timings](TIMING.md) · [Reproduce](RUN.md) · [Independent stencil check](audit/README.md) · [All orientations](audit/geometry.md) · [Error bounds](math/README.md) · [One-sided limits](math/onesided.md)
* **Sources** · [Prior work](literature/README.md) · [Related calculations](literature/nearby.md) · [CC BY 4.0](LICENSE.md)

A molecule with a threefold axis can lose that symmetry on a numerical integration grid. We orient the axis along a **body diagonal of the cube** and a specific equatorial bond along a **face diagonal**. This places the required rotations among the signed coordinate permutations of the grid. In two small closed-shell test cases this reduced the number of displaced gradients needed to recover the entire internal vibrational spectrum.

| Geometry at PBE0/def2-SVP | Internal modes | All Cartesian gradients | Usual axes, packed | Aligned, packed | Largest aligned frequency error | Imaginary mode, reference → aligned |
|---|---:|---:|---:|---:|---:|---:|
| [Planar NH₃ inversion](data/probes/nh3-diag-3.json) | 6 | 24 | 6 | **2** | 0.0105 cm⁻¹ | 831.0208i → 831.0110i cm⁻¹ |
| [Symmetric F–CH₃–F⁻ substitution](data/probes/fch3f-diag-3.json) | 12 | 36 | 10 | **4** | 0.0117 cm⁻¹ | 544.8943i → 544.8923i cm⁻¹ |

These counts exclude the common center and refer to central differences. Each error uses a complete Cartesian reference at the **same orientation and coordinates**. Each spectrum has one imaginary mode. The overlapping lowest modes agree to better than 0.999999 in mass coordinates. This is an observed result on two inputs. A displacement count alone does not measure an end-to-end speedup.

## Why a second axis matters

For planar ammonia, put N at the origin. For the substitution geometry put C at the origin and place two F atoms on opposite sides of the H plane. Use three equal H radii at 120° intervals. Rotating the molecular frame changes the intersection of the molecular point group with the signed coordinate permutations.

| Threefold axis | One X–H direction, X = N or C | Surviving group | NH₃ pairs | Substitution pairs |
|---|---|---|---:|---:|
| (0,0,1) | (1,0,0) | C₂ᵥ | 3 | 5 |
| (1,1,1) | (2,−1,−1) | C₃ᵥ | 2 | 4 |
| (1,1,1) | (1,−1,0) | D₃ | **1** | **2** |

The first and last rows have electronic calculations on both molecules. The [vertical C₃ᵥ control](RATES.md) also has an electronic calculation on F–CH₃–F⁻. Body-diagonal alignment alone is insufficient. Rotating about a bond can exchange the two axial atoms. A vertical reflection fixes them. Their actions on the vibrations differ even though the two order-six groups are isomorphic. The [classification and exact rank check](audit/geometry.md) cover all orientations.

The underlying technique of packing many symmetry components into one displacement is known as **bundled irreducible derivatives**. See [Fu et al. (2019)](https://doi.org/10.1103/PhysRevB.100.014303) and [Bandi and Marianetti (2023), Section II](https://www.chrismarianetti.org/static/publications/prb_107_174302_2023_bandi.pdf#page=3). The present tests combine a grid-compatible choice of axes, a well-conditioned set of internal directions and a same-grid numerical check. No priority claim is made. The count and reconstruction rely on point-group representations and linear algebra. The arithmetic tensor geometry storage result for electron integrals does not enter this calculation.

## What was measured

* All results use real restricted Kohn–Sham PBE0 with density-fitted J and K, spherical def2-SVP, PySCF 2.15.1 level 3, no density-dependent grid pruning, and full movable-grid and auxiliary-basis gradient response. The symmetric substitution complex has charge −1. Def2-SVP lacks diffuse augmentation, an important limitation for anions. None of these numbers is an experimental measurement or a high-level barrier.
* The [centers](data/centres/) were solved independently within the specified shape using one or two radii. The largest full gradient components in hartree/bohr were 1.36 × 10⁻¹⁴ and 8.37 × 10⁻¹³ for the aligned geometries, and 1.70 × 10⁻⁶ and 9.62 × 10⁻⁶ for the conventional geometries, rounded upwards. The screen was 10⁻⁵. The axial control for substitution is near this cutoff.
* At the aligned centers the threefold rotation and a bond half-turn map all [43,326](data/grid/nh3-diag-3.json) and [72,066](data/grid/fch3f-diag-3.json) unpadded points bijectively within 10⁻¹⁰ bohr, with both raw and partition weights agreeing within 10⁻¹⁰ in atomic units. Reflection through the molecular plane fails. At [the ordinary](data/grid/nh3-ax-3.json) [orientations](data/grid/fch3f-ax-3.json), about 1% of grid points have a threefold partner at that tolerance. These tests check actual grids. They cannot certify electronic branch continuity.
* Each [reference stencil](data/cart/) starts each displaced SCF from MINAO with orbital residual at most 3 × 10⁻⁹ hartree and positive occupied–virtual block gap. Use the signed square root of the mass-weighted eigenvalues and a 0.003 bohr central step. The independent rational checker finds exactly one negative and no zero internal eigenvalues in all six stored stencils, including two at half step. The physical reaction-coordinate overlaps are 1.0000 and about 0.9836. The substitution mode lengthens one C–F bond and shortens the other.
* On halving the Cartesian reference step, the largest changes were 0.02021 and 0.00782 cm⁻¹. Comparing the original mixed directions to these tighter-step stencils gives errors of 0.01390 and 0.01396 cm⁻¹. This sets a scale for finite-step uncertainty. Conventional axes using their actual subgroup gave errors of 0.02815 and 0.00925 cm⁻¹ at the nominal step.
* A **one-sided control** reuses the center gradient. At 0.003 bohr the positive side gives errors of 6.59 and 8.48 cm⁻¹. At 0.0003 bohr these fall to 0.665 and 0.840 cm⁻¹, both inside the original 2 cm⁻¹ test. This costs just one or two displaced gradients. Smaller steps amplify noise. The [one-sided analysis](math/onesided.md) explains why energies cannot uniformly cancel every cubic bias at that count.

The [one-axis decision study](audit/continuous.md) asks how many additional measurements can be saved if only the number of negative modes is needed and one already has a reliable bound on all other curvatures. Its [prior-work note](audit/prior.md) separates the existing scalar approximation results from the full-matrix query model. Those assumptions have not been certified for these molecules.

## What the algebra recovers

Remove translations and rotations at the fixed center. In the code, U has Euclidean-orthonormal columns spanning the Cartesian slice orthogonal to rigid motions in the mass metric. P is the Euclidean projector onto this slice. For the matrix X of unit Cartesian directions and gradients G, the measured column is

$$
Y_j=\frac{G(R+hX_j)-G(R-hX_j)}{2h}.
$$

Let $T_g$ rotate displacement components and permute the equivalent nuclei. Stack $M=[T_g X]_g$ and $Z=[T_g Y]_g$. The estimate is

$$
\widehat H=\operatorname{sym}(P Z M^\dagger P).
$$

The aligned orbit columns are orthonormal on this Cartesian slice. The code then uses a mass-orthonormal basis of the same slice to get frequencies. The proofs also describe unit probes directly in mass coordinates. Changing the normalization preserves the group counts. Noise constants and finite step sizes must be interpreted in the norm actually used.

The projection concerns **internal vibrations at a fixed frame**. A finite angular grid need not be invariant under infinitesimal rotations. No claim about the inertia of the unprojected 3N Cartesian matrix, the exact continuum surface, an intrinsic reaction coordinate or a tunneling rate follows from these stencils. Even the aligned and ordinary reference imaginary frequencies for substitution differ by 0.93 cm⁻¹. Orientation changes the numerical model.

## 中文摘要

对平面氨反转和氟离子对氟甲烷的对称取代反应，选好三重轴和一根 N–H 或 C–H 键的方向后，中心差分分别只需 2 和 4 次位移梯度。常规取向采用同类对称打包需要 6 和 10 次。两种体系的全部内部频率相对同向全坐标差分最多相差约 0.012 cm⁻¹。这个比较检验了数值近似。不同取向本身可改变离散能量和频率。运行办法请见[复算入口](RUN.md)。
