# Reproduce the exchange, storage and coupling tests

[Installation](../README.md) · [Ground-state protocol](../BENCHMARKS.md) · [Network model](../NETWORK.md) · [Free one-body terms](../CENTERED.md) · [Carbon orbitals](../LOCAL.md) · [Comparisons](../COMPARISON.md)

## Start with the saved data

**Article snapshot.** Use [coulomb-v1](https://github.com/ShokouP/Sk-pyscf-delta-k/tree/coulomb-v1), which includes the 0.2.0 solver and a portable record checker. The original v0.2.0 release stored five input hashes calculated on Windows files with CRLF line endings. Git distributes their JSON with LF, so that version of the checker can report `moment input hash` even when every value agrees. The current checker restores the recorded CRLF convention for those five hashes only, rejects mixed endings and still checks every other byte. The calculation inputs, results and wheel are unchanged.

From the repository root run

~~~sh
python experiments/check_observations.py
python experiments/compare_ball.py --out runs/ball.json
~~~

Both scripts read the [archived JSON records](observations) using Python's standard library. They recompute selected medians, sorted excitation differences, strict interval misses, representation bounds, sign counts, hashes and the matched degree and singular-value controls. They do not repeat electronic structure calculations or verify the external spectral theorems.

New calculations require the package and scripts from the same checkout. See [the tested versions](../requirements-tested.txt). Use fresh output paths throughout a dependent sequence. Run one large calculation at a time and provide several GB of working memory beyond the retained-array budget. Small water and formaldehyde cases use the included geometries. For all larger examples use

~~~sh
python -m pip install -e .
python -m unittest discover -s tests -v
python examples/public_inputs.py inputs acrolein acetone uracil nitroaniline azobenzene estradiol strychnine beta-carotene
~~~

For PubChem identity checks, install `python -m pip install -e ".[geometries]"` and add `--validate` to the first download command. [Dataset terms](../REFERENCES.md) apply. Record coordinates and line endings when comparing digests. The reference system used Windows, CPython 3.12.10 and PySCF 2.15.1.

Some observations used the 0.1.0 interfaces plus experimental adapters before integration. The original version strings, timing order and available source digests are preserved. The commands here use the integrated 0.2.0 API. Timing differences are expected. A timing of an adapter is not a new measurement of the release wheel.

## 1. Does the original score change the answer?

~~~sh
python experiments/get_table.py formaldehyde acrolein acetone toluene uracil nitroaniline azobenzene caffeine --inputs inputs --out runs/factors
python experiments/no_floor.py --factors runs/factors --native-tda --out runs/no-floor.json
python -m pip install psutil
python experiments/compare.py --factors runs/factors --rss --out runs/fixed.json
~~~

[The ablation](observations/no-floor.json) uses the same preweighted occupied-pair by virtual-pair table both ways. The eight scores ranged from 41.51 to 432.64, all above 16. A directly implemented unconditional projection gave identical coefficient bits and identical actions on the tested vectors. A toluene ground-state run exercised increments without invoking the score. The formaldehyde TDA test includes Coulomb factors and fresh native residuals. For new runs `mode="always"` bypasses scoring. The [dense and packed replay](observations/fixed.json) compares representation overhead without grid or SCF work. Packing can be slower when dense data fit. Omit `--rss` to skip separate process measurements and the psutil dependency.

## 2. Ground-state thread and baseline controls

~~~sh
python experiments/paired.py --case toluene --repeat 4 --threads 1 --out runs/toluene-1.json
python experiments/paired.py --case toluene --repeat 4 --threads 4 --out runs/toluene-4.json
python experiments/paired.py --case caffeine --repeat 4 --threads 4 --no-sgx --out runs/caffeine-4.json
~~~

Full SCF medians in seconds use PBE0/def2-SVP with density fitting, one warm-up and four measured repetitions per method in balanced order. Every FP32 rebuild required fallback. All native checks and fallback work are included.

| System | Threads | Native | Grid only | Rebuild | Incremental |
|---|---:|---:|---:|---:|---:|
| [Toluene](observations/toluene-1.json) | 1 | 8.28 | 5.22 | 12.70 | 4.77 |
| [Toluene](observations/toluene-4.json) | 4 | 3.11 | 2.09 | 5.79 | 2.13 |
| [Caffeine](observations/caffeine-4.json) | 4 | 13.00 | 9.14 | 30.45 | 11.24 |

Grid-only was fastest on both four-thread cases. On toluene a separate PySCF SGX calculation converged for its own operator. Rechecking its densities against the DF target gave gradients near 1.08e-4 hartree, above the 1e-5 threshold. We keep its times separate. The larger SCF examples use a 1,500 MB exchange cap. See [the main protocol](../BENCHMARKS.md).

## 3. Fixed-orbital CAM-B3LYP response

~~~sh
python experiments/response.py --inputs inputs --method ground --save runs/azo.npz --out runs/azo-g.json
python experiments/response.py --inputs inputs --method native --load runs/azo.npz --out runs/azo-n.json
python experiments/response.py --inputs inputs --method packed --load runs/azo.npz --out runs/azo-p.json
python experiments/response.py --inputs inputs --method sector --load runs/azo.npz --out runs/azo-s.json
python experiments/response.py --inputs inputs --name estradiol --basis "6-31g*" --memory 3200 --states 3 --method ground --save runs/estr.npz --out runs/estr-g.json
python experiments/response.py --inputs inputs --name estradiol --basis "6-31g*" --memory 3200 --states 3 --method native --load runs/estr.npz --out runs/estr-n.json
python experiments/response.py --inputs inputs --name estradiol --basis "6-31g*" --memory 3200 --states 3 --method packed --load runs/estr.npz --out runs/estr-p.json
~~~

The first four lines use trans-azobenzene, 6-31+G(d), five roots, four threads and 2,600 MB PySCF soft memory. Both systems use grid 2, a 384 MB retained exchange cap, a solver tolerance of 5e-7 and a maximum native residual of 4e-6 hartree. The driver rechecks energy and gradient on reload. Optional `--vectors runs/x.npy` saves unit excitation vectors to a fresh path. Here differences use sorted roots. Near degeneracy requires a subspace or overlap comparison.

| System and method | Roots | K MB | Seconds | Largest absolute energy change in eV |
|---|---:|---:|---:|---:|
| [Azobenzene native](observations/native-diffuse.json) | 5 | — | 337.02 | — |
| [Balanced groups](observations/azo-grouped.json) | 5 | 347.24 | 146.26 | 2.49e-8 |
| [Parity sectors](observations/sector-diffuse.json) | 5 | 127.21 | 144.66 | 2.01e-8 |
| [Estradiol native](observations/native-estr.json) | 3 | — | 1031.26 | — |
| [Both pairs packed](observations/estr-packed.json) | 3 | 360.03 | 461.08 | 8.88e-8 |

One run per method. Times include precomputation and a fresh native check. They exclude the common [azobenzene orbitals](observations/ground-diffuse.json) or [estradiol orbitals](observations/ground-estr.json) and cache reload. Dense FP32 K arrays require 462.42 and 1,413.16 MB respectively. Additional Coulomb factors take 123.35 and 293.52 MB.

Use `deltak.tda.roots(mf, layout="packed", mode="always", table_rtol=1e-6)` on a compatible, converged real closed-shell DF reference. This chooses grouped contractions when possible and otherwise stores both unordered pairs. Sectors require a centered, inversion-symmetric molecule in the xy plane with supported s, p, d spherical orbitals and checked parities. Use `layout="sector", mode="always"` there. Compact layouts require native validation and can reject unsupported inputs. Worst-case storage remains fourth order in orbital dimension.

## 4. Fragment networks and independent one-body bounds

Run from a checkout. These commands compare identical copies in a spherical basis, translated by distances in angstrom. The default axis is the eigenvector of smallest variance of the normalized basis density. The optional directional estimate uses axial moments and a tilted Gaussian tail. In the source records this extension is the difference between the axial and moments files.

~~~sh
python -m deltak.farfield examples/water.xyz --basis def2-svp --threads 2 --directional --distances 10 12 15 18 21 24 30 40 60 --out runs/axial-water.json
python -m deltak.farfield examples/caffeine.xyz --basis cc-pv5z --threads 4 --directional --distances 10 12 15 18 21 24 30 40 60 --out runs/axial-caffeine.json
python -m deltak.farfield inputs/estradiol.xyz --basis cc-pvqz --threads 4 --directional --distances 10 12 15 18 21 24 30 40 60 --out runs/axial-estradiol.json
python -m deltak.farfield inputs/strychnine.xyz --basis cc-pvqz --threads 4 --directional --distances 10 12 15 18 21 24 30 40 60 --out runs/axial-strychnine.json
python experiments/storage.py --input runs --out runs/storage.json
~~~

To regenerate the radial controls, omit `--directional`, drop `--distances` and its arguments and use new names beginning with `moments-`. Add `--export runs/product.npz` to a single far-field command to save the product at its last separation if feasible. The program rejects an unresolved export.

| Molecule | Radial | Directional | Product upper at 18 Å | Conditional two-cycle lower at 18 Å |
|---|---|---|---:|---:|
| Caffeine | [data](observations/moments-caffeine.json) | [data](observations/axial-caffeine.json) | 4.69% | 27.32% |
| Estradiol | [data](observations/moments-estradiol.json) | [data](observations/axial-estradiol.json) | 7.69% | 22.03% |
| Strychnine | [data](observations/moments-strychnine.json) | [data](observations/axial-strychnine.json) | 7.95% | 19.79% |

[Storage calculation](observations/storage.json) · [Water axial control](observations/axial-water.json) · [Water radial control](observations/moments-water.json) · [Proof, input hypotheses and seven simpler tests](../NETWORK.md). The cap in the storage illustration is chosen after seeing the bounds. Counting two-byte coefficients says nothing about the convergence of a half-precision fit.

## 5. Neutral transitions and centered blocks

~~~sh
python experiments/neutral.py --out runs/neutral.json
python experiments/neutral.py --bounds --out runs/neutral-bounds.json
python experiments/neutral.py --degree 16 --out runs/neutral-high.json
python experiments/neutral_block.py examples/water.xyz --threads 1 --basis def2-svp --k 3 --dense-check --distances 8 12 18 24 40 80 --out runs/block-water.json
python experiments/neutral_block.py inputs/beta-carotene.xyz --basis cc-pvqz --threads 4 --k 44 42 40 --out runs/block-beta.json
~~~

[Formaldehyde](observations/neutral.json) compares a product, point dipoles and direct four-center contractions. The [basic](observations/neutral-bounds.json) and [higher-order](observations/neutral-high.json) calculations include a magic angle. In the latter, 10 of 12 direct values were strictly in the computed truncation interval. Both 60 Å values missed it by less than 1.5e-18 hartree. All passed the separate 5e-14 hartree diagnostic. See [absolute remainders](../NEUTRAL.md) and [higher-order checks](../MOMENTS.md).

The [water](observations/block-water.json) and [β-carotene](observations/block-beta.json) records use a cubic approximation after removing arbitrary one-body terms. Translation here follows the largest principal variance. For the degree-five calculation use

~~~sh
python experiments/fifth.py examples/water.xyz --basis def2-svp --threads 1 --tile-rows 4 --k 3 --distances 8 20 40 --dense-check --out runs/fifth-water.json
python experiments/centered_storage.py --input runs/fifth-water.json --xyz examples/water.xyz --threads 1 --distance 40 --save runs/water40.npy --direct --out runs/centered-water.json
python experiments/fifth.py inputs/beta-carotene.xyz --basis cc-pvqz --threads 4 --k 40 --distances 50 60 65 70 75 80 85 90 95 100 105 110 115 120 125 130 135 140 150 200 --out runs/fifth-beta.json
python experiments/centered_storage.py --input runs/fifth-beta.json --xyz inputs/beta-carotene.xyz --threads 4 --distance 80 --save runs/beta80.npy --out runs/centered-beta.json
python experiments/compare_ball.py --input runs/fifth-beta.json --fits runs/centered-beta.json --out runs/ball-new.json
~~~

[Small direct checks](observations/fifth-water.json) · [Small negative control](observations/centered-water.json) · [Degree-five data](observations/fifth-beta.json) · [Storage and matrix checks](observations/centered-beta.json) · [Matched approximation ranges](observations/ball.json). For a lightweight test use just `python experiments/centered_storage.py --input experiments/observations/fifth-beta.json --out runs/gram-only.json`. It reconstructs the storage decisions from the small field Gram matrices, without the full orbital calculation. The water run directly verifies a case in which a single product fails.

The cost of generating and storing an assumed family of dense four-core networks is different from the cost of this constructive product. The conditions are detailed in [CENTERED.md](../CENTERED.md), [BLOCK.md](../BLOCK.md) and [the fifth-degree proof](fifth.md).

## 6. Direct local carbon integrals and stored corrections

Use the matching moment report, product report and NPY array from section 5. The two subspaces are nested. The carbon calculation processes shell strips, without constructing the full 3,880-orbital table. The correction procedure evaluates the whole smaller table before compressing it. All comparisons use the same geometry, phase convention and translation.

~~~sh
python experiments/carbon.py --xyz inputs/beta-carotene.xyz --input runs/fifth-beta.json --report runs/centered-beta.json --pair runs/beta80.npy --threads 4 --radial 2 --save runs/active22.npz --out runs/active22.json
python experiments/carbon.py --xyz inputs/beta-carotene.xyz --input runs/fifth-beta.json --report runs/centered-beta.json --pair runs/beta80.npy --threads 4 --save runs/active88.npz --out runs/active88.json
python experiments/compress_local.py --large runs/active88.npz --small runs/active22.npz --large-report runs/active88.json --small-report runs/active22.json --save runs/slim88.npz --out runs/slim88.json
python experiments/compress_local.py --large runs/active88.npz --small runs/active22.npz --large-report runs/active88.json --small-report runs/active22.json --save runs/sign88.npz --out runs/sign88.json --rtol 7e-10 --max-rank 64
python experiments/check_probes.py --xyz inputs/beta-carotene.xyz --pair runs/beta80.npy --local runs/sign88.npz --report runs/sign88.json --direct runs/active88.json --out runs/sign88-probes.json
python experiments/check_probes.py --xyz inputs/beta-carotene.xyz --pair runs/beta80.npy --local runs/slim88.npz --report runs/slim88.json --direct runs/active88.json --out runs/slim88-probes.json
~~~

[22 orbitals](observations/active22.json) · [88 orbitals](observations/active88.json) · [13 crosses](observations/slim88.json) · [39 crosses](observations/sign88.json) · [13-cross probes](observations/slim88-probes.json) · [39-cross probes](observations/sign88-probes.json). Follow [the local correction guide](../LOCAL.md) to reuse the arrays. These probes are inside the fitted local subspace. The error refers to specified molecules at a large separation. No excitation spectrum or transfer rate follows.

## 7. Smaller separations with a fitted reference

The water command checks the small dense reference. For caffeine first generate the local factors in section 1. The first caffeine command uses those orbitals to define probes. The other uses different probes in a different basis. Inspect the probe labels before comparing.

~~~sh
python experiments/fragment.py --xyz examples/water.xyz --distances 4 9 --dense-check --direct --out runs/fragment-water.json
python experiments/fragment.py --basis "6-31g*" --model 15 17 18 --orbitals runs/factors/caffeine.npz --direct --save runs/pairs-216 --out runs/fragment-caffeine216.json
python experiments/direct_check.py --input runs/fragment-caffeine216.json --pairs runs/pairs-216 --seed 271227 --out runs/direct216.json
python experiments/fragment.py --basis def2-svp --direct --save runs/pairs-246 --out runs/fragment-caffeine.json
python experiments/direct_check.py --input runs/fragment-caffeine.json --pairs runs/pairs-246 --seed 271228 --out runs/direct246.json
~~~

See [water](observations/fragment-water.json), [216-orbital fit](observations/fragment-caffeine216.json), [216-orbital test](observations/direct216.json), [246-orbital fit](observations/fragment-caffeine.json) and [246-orbital test](observations/direct246.json). Each side has its own auxiliary fit. This two-sided approximation need not cancel first-order fitting errors. The small Gram SVD truncation error is relative to the fitted tensor. At 6 angstrom, ranks 12 and 14 gave relative losses 0.000994 and 0.000978. The estimated relative upper limits against the direct action were much larger, 0.00922 and 0.01283, including fitting. These tests are separate from the large one-body bounds. For some small targets a simpler rank obstruction also works.

For the randomized estimate take a fixed residual operator $D$ in orthonormal symmetric-pair coordinates and $q=24$ independent standard Gaussian input columns $G$. Let $\lambda_i$ be its squared singular values divided by $\|D\|_F^2$ for nonzero $D$. For $t>0$,

$$
 \mathbb E\exp(-t\|DG\|_F^2/\|D\|_F^2)
 =\prod_i(1+2t\lambda_i)^{-q/2}
 \le(1+2t)^{-q/2}.
$$

The inequality follows by expanding the product and keeping the constant and linear terms. Markov's inequality at $t=(1/\alpha-1)/2$ bounds the probability of observing less than $\alpha q\|D\|_F^2$ by $(\alpha\exp(1-\alpha))^{q/2}$. The code chooses the threshold using a family allowance of $10^{-6}$ split over four separations per run and divides the residual upper estimate by a lower estimate on the exact norm. Zero residual needs no tail estimate. The probability statement assumes independent ideal draws, a model fixed before drawing and exact actions. A recorded pseudorandom seed and floating-point results do not certify these assumptions.
