# Orbital history corrections for hybrid meta-GGA forces

29 December 2026 · [Protocol frozen before nitrobenzene](PLAN.md) · [Full solver](correction.py) · [Recompute the tables](read.py) · [Raw trials](main/) · [License](../LICENSE.md)

We measured the time to compute **a fresh electronic energy and an analytic nuclear gradient**. We used M06-2X and TPSSh, two global hybrids whose semilocal part depends on the kinetic energy density. PySCF density fitting was applied to both Coulomb and exchange. The target included level 3 quadrature, motion of the quadrature and the density-fitting auxiliary response. All timings below use one numerical thread on one logical CPU. They exclude imports and loading the geometry. No saved density, grid table or DF factors were carried between solves.

## Results

Each entry is a median of three interleaved cold solves, in wall seconds. The multiplier is the time of the fastest eligible method among the five controls divided by the time of the predefined history algorithm. The last two columns remove one part of that algorithm at a time. Smaller times are better.

| Molecule | Functional | Fastest control | History | Speed ratio | No history | Separate final gradient |
|---|---|---:|---:|---:|---:|---:|
| Formaldehyde | M06-2X | grid 1.257 | 0.906 | 1.39× | 0.937 | 0.998 |
| Formaldehyde | TPSSh | CIAH 1.106 | 0.594 | 1.86× | 0.591 | 0.691 |
| Uracil | M06-2X | restart 12.369 | 8.233 | 1.50× | 10.167 | 8.663 |
| Uracil | TPSSh | CIAH 9.072 | 5.383 | 1.69× | 5.297 | 5.937 |
| Nitrobenzene | M06-2X | CIAH 25.238 | 16.418 | 1.54× | 19.665 | 17.285 |
| Nitrobenzene | TPSSh | CIAH 21.587 | 13.607 | 1.59× | 13.635 | 14.586 |

Across these six cases the geometric mean speed ratio to the fastest of five controls was **1.59×** (range 1.39–1.86×). Including the two ablations among the alternatives changes the range to 0.98–1.05×. History had the shorter wall median in 4 of six comparisons with that expanded set. On M06-2X, removing history had its largest costs on uracil and nitrobenzene. For TPSSh the correction often reached the target in only a few steps, leaving less opportunity to benefit from a fitted history. We make no claim of a general improvement from history alone.

### All comparisons

Wall seconds

| Molecule | Functional | native | native-fast | grid | restart | ciah | long | history | split |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Formaldehyde | M06-2X | 1.730 | 1.533 | 1.257 | 1.284 | 1.639 | 0.937 | 0.906 | 0.998 |
| Formaldehyde | TPSSh | 1.803 | 1.431 | 1.245 | 1.286 | 1.106 | 0.591 | 0.594 | 0.691 |
| Uracil | M06-2X | 16.112 | 13.736 | 12.557 | 12.369 | 12.698 | 10.167 | 8.233 | 8.663 |
| Uracil | TPSSh | 17.029 | 14.554 | 11.677 | 11.421 | 9.072 | 5.297 | 5.383 | 5.937 |
| Nitrobenzene | M06-2X | 34.248 | 27.873 | 27.194 | 26.026 | 25.238 | 19.665 | 16.418 | 17.285 |
| Nitrobenzene | TPSSh | 36.902 | 30.428 | 24.719 | 24.450 | 21.587 | 13.635 | 13.607 | 14.586 |

CPU seconds

| Molecule | Functional | native | native-fast | grid | restart | ciah | long | history | split |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Formaldehyde | M06-2X | 1.594 | 1.375 | 1.203 | 1.141 | 1.609 | 0.891 | 0.875 | 0.938 |
| Formaldehyde | TPSSh | 1.766 | 1.406 | 1.188 | 1.234 | 1.016 | 0.578 | 0.594 | 0.672 |
| Uracil | M06-2X | 15.047 | 12.875 | 11.547 | 11.563 | 11.594 | 9.578 | 7.641 | 7.953 |
| Uracil | TPSSh | 16.031 | 13.641 | 10.609 | 10.781 | 8.563 | 5.031 | 5.156 | 5.484 |
| Nitrobenzene | M06-2X | 33.297 | 27.438 | 26.406 | 25.438 | 24.797 | 19.297 | 16.203 | 16.844 |
| Nitrobenzene | TPSSh | 35.594 | 29.297 | 24.016 | 23.203 | 20.922 | 13.219 | 13.234 | 13.859 |

The [summary](results/study.json) includes the individual wall and CPU times, best control by each clock, separate best alternative **including both ablations**, energy and gradient discrepancies, residuals, minimum orbital gaps, failures and fallbacks. CPU seconds are quantized on this platform. Three rounds on one shared machine do not support a confidence interval or a claim about other CPUs. Differences of a few percent may reflect scheduling or temperature.

All 144 of 144 measured solves passed the [numerical targets](PLAN.md) with 0 native fallbacks. Relative to separately converged native DF references, the largest absolute differences across the 18 history solves were **2.05e-12 hartree** in energy and **3.40e-8 hartree/bohr** in a gradient component. The largest history residual was 7.70e-7 hartree. Across all eight methods the respective maxima were 4.43e-12, 1.29e-7 and 9.81e-7. These are implementation differences at fixed geometries. They do not estimate the error of a functional against chemistry.

### Where the electronic work changed

| Molecule | Functional | Corrections without history | Corrections with history | Fastest single control / slowest history |
|---|---|---:|---:|---:|
| Formaldehyde | M06-2X | 5 | 5 | 1.26× |
| Formaldehyde | TPSSh | 2 | 2 | 1.70× |
| Uracil | M06-2X | 7 | 5 | 1.45× |
| Uracil | TPSSh | 2 | 2 | 1.27× |
| Nitrobenzene | M06-2X | 6 | 5 | 1.35× |
| Nitrobenzene | TPSSh | 3 | 3 | 1.45× |

The last column deliberately favors the controls. Take the shortest of all fifteen control measurements and divide by the longest of the three history measurements. Values above one imply nonoverlapping observed times. This is a descriptive sensitivity check on the same data, with no independent statistical guarantee. A single correction count denotes agreement across the three runs. Removing the history can also change the forecast for the last fused evaluation.

### What changed in the calculation?

During a self-consistent field calculation we repeatedly adjust the occupied electron orbitals. A more accurate integration grid improves the target but makes each new attempt expensive. We start on a coarse grid, measure exactly where that result fails on the fine grid, and use the last few actual changes on the fine grid to predict the next correction. Only the remaining component is sent to the approximate orbital solver. A separate, inexpensive forecast determines whether it is worth preparing the nuclear gradient during the next target evaluation. The actual fine-grid residual determines acceptance.

For real occupied and virtual orbital matrices $C,V$, write $r=V^T F C$, in a frame transported by successive rotations. Each stored pair consists of a previous step $s_j$ and its observed change $y_j=r_{j+1}-r_j$ in the fine residual. Use at most five pairs. In [project](correction.py) solve a column-scaled least squares problem, with cutoff $10^{-7}$, for a vector $a$ minimizing $\|r-Ya\|_F$. Use the step

$$
   s=-Sa+\widetilde s,\qquad
   \widetilde H\,\widetilde s\ \simeq\ -(r-Ya).
$$

Here $S,Y$ stack the vectorized pairs. The orbital frames remain consistent along the sequence, and the approximate solve alone uses semicanonical axes. $\widetilde H$ is a coarse-grid linear response rebuilt on the current orbitals. Its trial products use single precision with double-precision inputs to the grid kernel. We keep the original projected residual test in double precision. The code drops ill-scaled proposals, clears history after a weak step, and returns to a native solve on a failed correction sequence. The fallback time is included.

For $\phi_i$ the real occupied orbitals, the grid features are

$$
 \rho=2\sum_i\phi_i^2,\qquad
 \nabla\rho=4\sum_i\phi_i\nabla\phi_i,\qquad
 \tau=\sum_i|\nabla\phi_i|^2 .
$$

[fifth.py](fifth.py) implements the feature derivative and its adjoint, the local kernel action and the occupied-space contractions for energy, potential and gradient. The last gradient uses explicit grid-weight derivatives and density-fitted integral derivatives. When a final Fock matrix is already known the gradient-only path reuses it. When the predicted residual is below 0.65 of the tolerance, the history method can compute the gradient with the next fine-grid Fock build. A premature gradient is discarded.

### Baselines

* **native** uses a native SCF and a native analytic gradient. **native-fast** changes the gradient routine only.
* **grid** starts on the coarse grid with conventional DF J and K, then uses target-grid DIIS and the fast gradient. **restart** changes the coarse solve to incremental exchange.
* **ciah** uses that incremental start with PySCF's second-order solver, a second grid for its Hessian products and a fast final gradient. This is an important control for inexact second-order SCF.
* **long** uses the same eight-correction budget as the proposed method while removing the residual history. **split** keeps the history and forces a separate final gradient. The [three-step pilot](pilot/) is separate. Neither its successes nor its fallbacks enter this table.

The comparison tests a complete workflow. It does not isolate a hardware advantage for FP32 alone. The ablations can be competitive and can win. A single gradient does not establish accuracy over a geometry optimization, along a reaction path, in a spectrum or relative to experiment.

### Prior methods

Coarse response and reduced precision have precedent in [Sun's co-iterative augmented Hessian method](https://arxiv.org/pdf/1610.08423#page=2). Related residual fits appear in [Fang and Saad's multisecant analysis](https://doi.org/10.1002/nla.617), [Marks and Luke's electronic-structure mixing](https://arxiv.org/abs/0801.3098) and [Anderson mixing on manifolds](https://arxiv.org/abs/2309.04091). Derivatives of semilocal functionals with kinetic-density dependence are treated in [Lehtola, §III](https://arxiv.org/pdf/2608.26440#page=6). [PySCF](https://github.com/pyscf/pyscf/blob/v2.15.1/pyscf/grad/rks.py#L358-L379) provides the reference analytic gradient. The measured contribution here is this combination of correction, inexact response and gradient scheduling in a closed-shell CPU implementation. No arithmetic tensor geometry bound is used in these timings.


## Use the method on one molecule

Start in the repository root with a compatible PySCF environment. Follow the [gradient installation notes](../../gradients/RUN.md). The research scripts run from this checkout. A wheel containing just the original solver is insufficient.

~~~sh
python -m pip install -e .
python -m pip install psutil threadpoolctl
python -B gradients/build.py cc
python -B saddles/meta/demo.py --case formaldehyde --xc M06-2X --compare --output formal-check.json
python -B saddles/meta/demo.py --xyz examples/formaldehyde.xyz --basis def2-svp --xc TPSSh --compare --output from-xyz.json
~~~

On Windows, after installing ziglang 0.14.1, replace the compiler command with the following.

~~~powershell
python -B gradients/build.py python -m ziglang cc
~~~

Use a single standard XYZ file containing an atom count, a comment line, then one element symbol and three coordinates in angstrom per line. Pass the integer molecular charge with --charge. Use closed shells only. Choose --method history (the default), native, native-fast, grid, restart, ciah, long or split. Keep the grid level at 3 for comparison with the table. Output files must be new.

The result includes the energy in hartree, nuclear **gradient** in hartree/bohr, orbital residual and gap, the method trace and any native fallback. The force is the negative of the gradient. Check row.fallback before attributing performance to a solver. With --compare, checks.passed also tests against a separately converged native reference. A failed comparison retains the data and returns nonzero status. The extra reference costs another calculation. Use this comparison on new molecules before relying on an approximate solve.

The solver requires a real, all-electron, closed-shell system with a full-rank Gaussian basis, default spherical functions, fixed nonrotating atom-centered grids and in-core DF. The trial solver uses capped orbital/grid caches and may refuse a large basis. Range-separated, open-shell, nonlocal, Laplacian-dependent and periodic calculations are outside this implementation. The library uses private interfaces from PySCF 2.15.1. One-thread results used Python 3.12.10, NumPy 2.5.4, SciPy 1.18.1 and libxc 7.1.2. The script checks for available host memory before starting. The coarse-grid AO table limit is 360 decimal MB and the incremental exchange cache limit is 384 decimal MB. Neither is a bound on the process working set.

## Reconstruct the test

To read the archived results and recompute the acceptance tests and timing medians use only the standard library.

~~~sh
python -B saddles/meta/read.py --output my-summary.json
~~~

To repeat the electronic calculations, download the geometry inputs separately. The [S66 loader](../../examples/s66.py) provides uracil. [The oxygen benchmark loader](../local/oxygen.py) checks the pinned upstream files. Only the atom identities and coordinates from its nitrobenzene input are used to start the electronic solve. The public nitrobenzene reference file records a coordinate digest in place of the source array. It hashes consecutive atom-major xyz triplets in bohr as little-endian binary64. No upstream Hessian files are included.

~~~sh
python -B examples/s66.py gradients/inputs
python -B saddles/local/oxygen.py inputs/oxygen --fetch
python -B saddles/meta/study.py runs/mgga --systems formaldehyde uracil phno2 --inputs inputs/oxygen
python -B saddles/meta/read.py runs/mgga
~~~

Use an empty writable directory for a new benchmark. The default solver order is rotated and reversed across the three rounds. The driver will resume completed measurements if their configuration matches. The reader checks the six method sources and the four computational gradient kernels by their LF-normalized SHA-256 hashes. The two helper files that resolve local input and build directories are recorded in the reference metadata but excluded from this check, as the public checkout locates these resources differently.

Two incomplete second rounds at nitrobenzene were set aside when another workload began on the shared machine. The [seven completed extra measurements](interrupted/) are preserved for transparency. Each entire interrupted round was repeated. Completed first rounds were kept. On resume the ordering of otherwise identical thread-pool metadata entries was reconciled after checking the multiset. Solvers, numerical settings, reference and ordering within a round were unchanged. The measurements include ordinary background system activity. No GPU was used by these runs.
