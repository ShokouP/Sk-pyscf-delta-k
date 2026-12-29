# Cold starts on the two methyl bromide reactions

29 December 2026 · [Algorithm and first comparison](PAIR.md) · [Raw trials](transfer/cold/) · [Runner](bromide_timing.py) · [Checks](bromide_check.py) · [License](LICENSE.md)

We timed the same seven-displacement calculation on two substitutions for which we already knew the reference geometries and isotope effects. The question was whether accelerating **the two central electronic solutions** made a difference after charging all displaced gradients and the final isotope calculation. The wall-time ratios against the faster of the two native-center controls were **1.62× for fluoride and 1.41× for chloride**. The absolute error in each fast H/D rate ratio was below 0.000009 relative to full Cartesian central differences.

## Exactly what changed

All three methods start from the same coordinates with a fresh atomic-density guess at each center. They compute the reactant and the first-order saddle for each reaction separately. No wavefunction is transferred between jobs. The common target is closed-shell PBE0/def2-SVPD with density fitting for Coulomb and exchange, a moving level 3 quadrature grid and auxiliary-basis response. The H/D ratio uses the [harmonic model](RATES.md) with ⁷⁹Br and, for chloride, ³⁵Cl. The reference uses both sides of every Cartesian coordinate at 0.003 bohr.

* **A1** converges both centers with native PySCF and builds the displaced orbital response afresh when needed.
* **B1** converges the same centers and reuses the central response at displaced points.
* **C1** uses the coarse grid, projected corrections on the target grid and response reuse described in [fastpair.py](fastpair.py). A failed correction would be charged a native fallback. Every accepted center and displacement must have a positive occupied–virtual gap and orbital residual at most $3\times10^{-9}$ hartree.

All use the same symmetry-adapted forward stencil at 0.00003 bohr, three directions at the reactant and four at the saddle. The three methods share the seven displaced gradients as a **count**, each computing its own values. The center and displacement evaluations, matrix reconstruction, mass changes and rate ratio all count towards the wall time. Input reading, one process warm-up, geometry search and independent reference checks are outside the timer.

## Observations

Each row covers three runs with interleaved order. The table lists median times, full wall range, and the largest absolute errors over repeats. Frequencies include both isotope choices at both structures. A target call is a fine-grid evaluation logged by the implementation. Some also compute the gradient.

| Reagent and T | Method | Center + displaced calls | Centers (s) | Wall (s) | Wall range (s) | CPU (s) | Max cm⁻¹ error | Ratio error |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| F⁻, 302 K | A1 | 52 + 21 | 14.611 | 26.267 | 26.207–26.360 | 25.609 | 0.04754 | 0.00002883 |
| | B1 | 52 + 21 | 14.515 | 25.485 | 25.023–26.192 | 24.719 | 0.04755 | 0.00002854 |
| | C1 | 8 + 21 | 4.532 | **15.734** | 15.660–16.047 | 15.297 | 0.03626 | 0.00000892 |
| Cl⁻, 300 K | A1 | 41 + 21 | 12.070 | 24.876 | 24.298–25.164 | 23.969 | 0.05224 | 0.00000334 |
| | B1 | 41 + 21 | 11.735 | 24.368 | 24.140–24.391 | 23.750 | 0.05232 | 0.00000354 |
| | C1 | 8 + 21 | 4.818 | **17.233** | 17.194–17.347 | 16.844 | 0.03770 | 0.00000862 |

The displaced work took 21 target calls in all 18 jobs. The two faster runs saved time mostly at the centers. For chloride the faster method had a larger ratio error than either control. The errors still met the same tolerance.

| Reagent | Full central difference $k_H/k_D$ | Fast forward C1 | Direction relative to 1 |
|---|---:|---:|---|
| F⁻ | 1.00054290 | 1.00055182 | Both above |
| Cl⁻ | 0.98685437 | 0.98686299 | Both below |

All 18 runs passed without fallback. Acceptance required a frequency error no larger than 2 cm⁻¹, the expected count of imaginary modes, transition-mode overlap above 0.99 with the two changing bond lengths moving in opposite directions, and absolute H/D error at most 0.001. We also checked the side of unity directly since the fluoride reference lies within 0.001 of one. With a separate 0.05 cm⁻¹ screen both chloride controls would fail. This was not used to eliminate them from the speed comparison.

The [comparisons to experiment](SCORE.md) show that the PBE0 model itself misses measured ratios. Numerical agreement here is with the same electronic and vibrational model. The geometries contain five and six atoms. Nothing in these times establishes scaling to larger molecules or a runtime gain from arithmetic tensor geometry.

## Replay

One low-priority CPU worker on a single logical processor of an Intel Core Ultra 9 275HX, no GPU, Python 3.12.10, PySCF 2.15.1, NumPy 2.5.4. Individual gradients, source digests, CPU and wall times are in [fluoride](transfer/cold/f/) and [chloride](transfer/cold/cl/). From the repository root the following command reads the original trials and reconstructs the observables with NumPy.

~~~
python -B saddles/bromide_check.py
~~~

For a new run use the [gradient build and environment](../gradients/RUN.md) and the same [path settings as the first comparison](PAIR.md) with the sibling gradients directory on the Python path. In PowerShell use a fresh output directory. A repeat with the same settings resumes a partial directory without retiming existing records.

~~~
$env:PYTHONPATH=(Resolve-Path gradients).Path + ';' + (Get-Location).Path + ';' + $env:PYTHONPATH
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
$env:MKL_NUM_THREADS='1'
$env:SK_FORCE_THREADS='1'
$env:SK_SADDLE_OUT='runs/bromide-cold'
New-Item -ItemType Directory -Path $env:SK_SADDLE_OUT
Copy-Item -Recurse -LiteralPath saddles/transfer/cart,saddles/transfer/centres -Destination $env:SK_SADDLE_OUT
python -B saddles/bromide_timing.py --inputs $env:SK_SADDLE_OUT
python -B saddles/bromide_check.py --data $env:SK_SADDLE_OUT
~~~

The runner reads the geometry and model from the two input records. Only the checker needs the Cartesian reference. The same methyl bromide reactant is charged twice if both reactions are requested.
