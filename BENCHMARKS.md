# Reproducing the numerical experiments

The [results](RESULTS.md) link to machine-readable runs. Each comparison uses the same molecule, orbital basis, auxiliary-basis policy, exchange–correlation functional, target integral model, starting-guess policy, target grid and stopping thresholds. The geometric inputs are fixed. The tests are single-point electronic-structure calculations. No biological, toxicological or clinical properties are evaluated.

For the v0.2.0 calculations see the [additional reproduction guide](experiments/README.md). It covers thread counts, grid-only and SGX controls, symmetry and packed storage, the 88-orbital test and the conditional storage floor. The original single-thread measurements remain in their original setting. The three large organic cases require `--cap-mb 1500` for the reported incremental runs. Check the JSON for `disabled_reason`.

## Setup

The original machine was a shared Windows 11 laptop with an Intel Core Ultra 9 275HX and 32 GB host memory. The scripts request one thread through the environment, PySCF and threadpoolctl. The saved environment records report the information each library exposed. A pool with an unknown thread count is not an independently verified single thread. No GPU code is used. Background work, CPU placement, thermals, BLAS implementation and memory pressure can change absolute and relative performance.

Use a clean checkout and the installation steps in the [README](README.md). Run all commands below in the repository root. The examples write into a separate runs directory. The programs refuse to replace an existing result. For partial reruns, choose another directory or select case indices with --index. Only the explicit download steps access external data.

~~~bash
python -m pip install ".[geometries,dispersion]"
python -m unittest discover -s tests -v
python examples/public_inputs.py inputs estradiol strychnine tetrodotoxin --validate
python examples/s66.py inputs
python examples/public_inputs.py inputs acetone acrolein uracil nitroaniline azobenzene
~~~

For offline use, the public-input downloader accepts --local-source followed by a directory of PubChem SDF files named by CID or matching QUEST XYZ and JSON files. The S66 parser instead takes --local-source followed by the single pinned S66.py file. The script checks its SHA-256 and reads only the selected neutral-singlet records. None of the third-party source code is executed. The generated XYZ hashes are in the raw outputs. Reference generation used RDKit 2026.09.3 and the optional dispersion library dftd3 1.7.0.

## What is timed

Ground-state wall time begins just before building a fresh GTO molecule and ends when the solver returns the accepted density and diagnostics. It includes integral construction, extra cache preparation, both grids, all iterations, corrections and any fallback. It excludes Python imports, JSON output and the independent comparisons of densities, dipoles and charges. Fresh objects prevent reuse between algorithms. The first five core cases have one untimed warm-up per method followed by three cyclically interleaved orders. The larger two-run cases use AB then BA without a warm-up. Results marked one run are exploratory and have no repeatability estimate. Ratios use medians within one case. The JSON retains every order and time.

The native baseline uses the normal PySCF J/K implementation with full target-grid iterations. All methods use the same unshifted final gradient check and positive occupied–virtual block-gap check. PySCF's optional extra post-convergence cycle is disabled in the timed ground-state comparison. Density-dependent removal of grid points is disabled. This is a controlled comparison, not a claim about every PySCF default setting. The grid control isolates coarse/fine matching from changes to K. For the four-center target its trial operator also uses RI followed by high-low energy and potential matching.

### Main and larger molecules

~~~bash
python bench.py --suite core --warmup 1 --repeat 3 --out runs
python bench.py --suite large --data-dir inputs --level 2 --memory 3200 --cap-mb 1500 --pair --warmup 0 --repeat 2 --out runs
~~~

The core suite uses grid level 3. The larger suite uses level 2 and 6-31G(d), as implemented by PySCF with spherical d functions. The three large-molecule cases are single PubChem conformers. Their total energies have different compositions and cannot be compared as relative stabilities. The first five data files predate the addition of per-atom charge differences to the driver. Their missing fields are shown as dashes.

### Basis sets and conventional four-center comparisons

~~~bash
python bench.py --suite basis --level 3 --out runs --warmup 0 --repeat 2 --pair
python bench.py --suite eri --out runs --pair --level 3 --warmup 0 --repeat 2
~~~

The first suite changes toluene's orbital basis. The second gives both methods the same four-center final target. See `fine_backend` in each run. PySCF can choose in-core or direct contraction depending on available memory. The reported error always refers to the native value within that case.

### Other functionals

~~~bash
python bench.py --suite functionals --out runs --level 2 --pair --warmup 0 --repeat 1 --memory 1450 --cap-mb 520
python bench.py --suite m06grid --out runs --level 2 --cheap 1 --pair --warmup 0 --repeat 1 --memory 1450 --cap-mb 520
python bench.py --suite m06more --out runs --level 2 --steps 5 --pair --warmup 0 --repeat 1 --memory 1450 --cap-mb 520
~~~

The iodine examples replace 28 core electrons using the matching def2-SVP ECP. This is a scalar treatment. The p-nitroaniline test includes a range-separated hybrid and a global meta-hybrid. Both M06-2X follow-ups use the same geometry and target as the original comparison. They change one trial parameter at a time. The extra rows were selected after observing a fallback on that test.

### Secondary interactions

~~~bash
python bench.py --suite contacts --witness --out runs --repeat 1 --warmup 0 --level 2
python bench.py --suite s66 --data-dir inputs --pair --out runs --repeat 1 --warmup 0 --level 2 --memory 1450 --cap-mb 520
python interactions.py runs/s66-1.json runs/s66-2.json runs/s66-3.json --data-dir inputs --out runs
~~~

The two-conformer table in summarize.py uses the recorded values to compute energies in kcal/mol with the PySCF constant of 627.5094730451958 kcal/mol per Hartree. It subtracts the two dipole **magnitudes** so the comparison is invariant to a change of laboratory orientation. In the single-geometry checks the reported solver difference is instead the norm of the difference of the dipole **vectors** in the same frame.

The first two contacts are a salicylaldehyde pair at fixed backbone, with its OH donor facing toward and away from the carbonyl. Compare the **out minus in** energy for each method. The other two are a neutral betaine zwitterion and a neutral sodium acetate contact pair. The gas-phase model omits solvent and the crystal environment. An initial charge annotation does not constrain the final electronic populations.

For S66 the interaction energy is the dimer energy minus the two isolated monomer energies at their frozen dimer coordinates. Each fragment uses its own basis. This protocol omits counterpoise and relaxation. The optional D3(BJ) correction is geometric, two-body only, evaluated for the three geometries separately. It changes the absolute interaction energy by the same amount for both solvers. It cannot make the numerical comparison between solvers look better. Literature benchmark values have different electronic-structure approximations.

The optional full counterpoise (CP) step repeats each fragment calculation with basis functions on the absent partner, with zero charge on those centers. It verifies the electron count, the AO overlap and the nominal auxiliary dimension. The raw interaction uses separate monomer bases. The CP interaction uses the dimer basis for all three energies. D3(BJ) is still evaluated only on real atoms. CP changes the basis error and can change error cancellation. Comparison with a high-level theoretical benchmark depends also on the density functional and its dispersion model.

~~~bash
python counterpoise.py runs/s66-2.json --data-dir inputs --out runs
~~~

### K-only replay

~~~bash
python replay.py --suite core --index 1 --witness --difference --repeat 7 --out runs
python replay.py --suite core --index 1 --witness --collective --repeat 6 --out runs
python replay.py --suite core --index 4 --witness --collective --warmup 0 --repeat 2 --out runs
python replay.py --suite core --index 1 --collective --screen-error 0.01 --repeat 6 --out runs
python replay.py --suite core --index 1 --witness --collective --fixed-tail --screen-error 0.01 --repeat 3 --out runs
~~~

The replay first traces an actual delta SCF, retaining each spin-summed density and its orbital tags. All methods then receive exactly this same sequence and the same prebuilt packed FP64 integrals. Each timed sequence starts with a fresh exchange cache. Reported total time includes preparing its expanded factors and refreshing all required fine checks. J and grid integration are excluded. The optional difference baseline uses an untagged signed density difference between native refreshes. It is not the main reference. The cached baseline reuses even a preceding full result at the same density. The changing-only column removes the initial guess, repeated densities and fine checks. It also excludes cache setup.

The comparison uses the full native FP64 K at the same D as the reference. The trace contraction in dEx_Eh represents the exchange-energy error of that individual matrix at the requested density. This is separate from both the trial trapezoidal energy and the accepted total energy. The first replay also checks that the standalone delta kernel follows the actual SCF decisions and reproduces its K matrices. The all-traces control omits the network-screen computation.

The global trace screen at relative block error 0.10 did not select a channel on either of the first two test cases. The 0.01 follow-up is an exploratory sensitivity check on toluene. A rank of zero means the global alternative uses the default trial response. Distinct setup costs and timing noise remain in the measurements. Rank one signals an actual change of response. The method may also increase the trial tolerance unless --fixed-tail is set.

### Precision

In an orthonormal basis the single-spin projector is $P=S^{1/2}DS^{1/2}/2$. The reported density difference is the Frobenius norm of the difference of these matrices. The dipole difference is the Euclidean norm of the difference in debye at the same nuclear coordinates. Atomic differences use the diagonal AO blocks of $S^{1/2}DS^{1/2}$ assigned by atom. These depend on the chosen population analysis.

The frozen-Fock columns are computed from the recorded final gradient g and positive occupied–virtual block gap δ for each accepted density. The projector bound is g/(√2 δ) and the fixed linear energy-drop bound is g²/(2δ). The latter uses the spin-summed density. [The proof](THEORY.md) only concerns one diagonalization with F fixed. The tabulator evaluates the formula directly for older results that predate the extra JSON fields.

The separate [audit script](audit.py) solves the problem again and independently evaluates the returned, untagged AO density in a fresh unmodified PySCF object. It checks the total energy, quadrature count, electron number, idempotency and $2\|(I-P)F_{\mathrm{orth}}P\|_F$. Unless --no-tight is supplied, it also runs an independent native SCF from the default guess at energy and gradient thresholds $10^{-12}$ and $10^{-7}$, with PySCF's post-check enabled. The tight check uses the same software and functional. It is not an experimental validation.

~~~bash
python audit.py runs/core-1.json runs/functionals-1.json --out runs
python audit.py runs/core-4.json runs/eri-2.json --out runs
~~~

### Excited states

~~~bash
python photo.py formaldehyde --data-dir examples --basis def2-svp --level 2 --xc CAM-B3LYP --states 3 --fp64 --adaptive --out runs --repeat 3
python photo.py acrolein --data-dir inputs --xc CAM-B3LYP --level 2 --states 3 --basis "6-31g*" --out runs --memory 1850 --cap-mb 420
python photo.py formaldehyde --data-dir examples --basis def2-svp --level 2 --states 3 --scalar --repeat 3 --out runs
python photo.py acrolein --data-dir inputs --xc CAM-B3LYP --basis "6-31g*" --level 2 --states 3 --scalar --memory 1850 --cap-mb 420 --out runs
~~~

Each comparison starts from one fixed native DF-RKS reference with the same orbitals in every method. The raw record includes the reference SCF timing. The TDA timings exclude this common step. The solver column includes construction of any projected tables, the iterative solution and oscillator strengths. The checked column also includes a native AO action on the converged vectors. The speed ratio divides the native solver time without this extra validation by the checked trial time. This deliberately charges the validation cost to the trial. The native row can therefore show a ratio below one.

The --scalar comparison is an additional run that stores only a single mean diagonal in double precision outside the dense FP32 table. Compare rows within a file. In particular, the photo-control files and the original photo files are separate timings on the same geometries.

The saved file contains the energies, transition strengths, maximum-overlap assignment, minimum subspace cosine, unmodified AO residual norm and table size. A very small solver difference does not imply the same accuracy against a correlated reference. Distinct methods and basis sets may even order roots differently. The measurements concern vertical excitations at fixed nuclei.

### Optical band assignment

~~~bash
python photo.py nitroaniline --data-dir inputs --xc CAM-B3LYP --level 2 --states 3 --basis "6-31g*" --out runs --memory 1850 --cap-mb 420
python photo.py azobenzene --data-dir inputs --xc CAM-B3LYP --level 2 --states 5 --basis "6-31g*" --out runs --memory 1850 --cap-mb 420 --planar-parity
~~~

On the centered, xy-planar, trans-azobenzene geometry, --planar-parity additionally tests inversion and reflection in the molecular plane. The program constructs the AO matrices of the two operations and checks invariance of the AO overlap. It transports each excitation amplitude through the occupied and virtual representations of each operation. An expectation near +1 or −1 identifies the corresponding parity. Both magnitudes must exceed or equal 0.99 for a label. Their product gives the sign under the twofold rotation in C2h. This check uses the saved vectors outside the solver timing. The diagnostic only supports real spherical s,p,d functions. Arbitrary orientations and degenerate mixtures need a separate symmetry treatment.

### Render tables

~~~bash
python summarize.py runs
~~~

The script verifies the run counts, medians and ground-state acceptance criteria, then prints Markdown. Numerical disagreement with a different functional or basis, or an experimental property, is a different question from agreement with a fixed numerical target.
