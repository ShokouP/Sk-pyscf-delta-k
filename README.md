# Sk-pyscf-delta-k

**Arithmetic Tensor Geometry for quantum chemistry** · 张量算术几何优化的杂化 DFT 与激发态计算

[How the algorithm works](ALGORITHM.md) · [中文算法简介](ALGORITHM.zh-CN.md) · [Download the wheel](https://github.com/ShokouP/Sk-pyscf-delta-k/releases) · [What the controls show](FINDINGS.md)

[中文使用说明](README.zh-CN.md) · [Numerical results](RESULTS.md) · [Reproduction protocol](BENCHMARKS.md) · [Derivation](THEORY.md) · [Prior work and sources](REFERENCES.md) · [MIT](LICENSE)

A CPU research implementation of mixed-precision exchange updates for molecular hybrid DFT. It runs on top of PySCF. Given a closed-shell XYZ structure, the program returns a single-point total energy, the spin-summed AO density on request, and JSON diagnostics.

The default method uses a coarse grid for trial iterations, updates a density-fitted exchange matrix using signed low-rank increments when useful, and tests the result on the requested fine grid with native J/K. It returns to native fine-grid iterations when the trial fails. The optional four-center target checks the full conventional J/K at the fine-grid density. Both paths include nuclear repulsion.

## Two ways to spend less on exchange

**Ground-state speed.** Reuse the represented density, apply the important changes in FP32, accumulate in FP64 and verify the result with native PySCF. [Caffeine](results/core-4.json) took **20.72 s instead of 41.54 s** for a full PBE0 calculation. The default path uses incremental exchange and grid corrections.

**ATG-guided precision.** An optional [Arithmetic Tensor Geometry](THEORY.md) screen identifies repeated index structure to protect in double precision. In singlet TDA the partial-trace split reduced maximum numerical excitation-energy differences by **5.2× on [formaldehyde](results/photo-control-formaldehyde.json)** and **22.9× on [acrolein](results/photo-control-acrolein.json)** against a plain FP32 table. On [trans-azobenzene](results/photo-azobenzene.json), five states took **405 s** with the projected response and native validation versus **825 s** for the native solver. Plain projection also saved time. [Controls](FINDINGS.md) show where the screen helps and where a simpler correction is enough.

## What changed on this CPU

The first five small and medium cases used one warm-up per method followed by three interleaved trials. The three larger cases below used reversed execution order in two trials per method. All timings request one CPU thread. These are full **SCF wall times** in seconds for a fixed numerical target, including checks and any fallback. The maximum energy difference compares against native PySCF at the same geometry, basis, density fit and grid.

| Geometry | Basis | AOs | Native | Delta | Speedup | Max abs ΔE (Hartree) |
|---|---|---:|---:|---:|---:|---:|
| [Caffeine](results/core-4.json) | def2-SVP | 246 | 41.54 | 20.72 | 2.00× | 2.14e-11 |
| [Estradiol](results/large-1.json) | 6-31G(d) | 328 | 85.39 | 55.98 | 1.53× | 4.55e-12 |
| [Strychnine](results/large-2.json) | 6-31G(d) | 394 | 158.16 | 92.39 | 1.71× | 1.82e-12 |
| [Tetrodotoxin](results/large-3.json) | 6-31G(d) | 342 | 102.35 | 60.05 | 1.70× | 1.09e-11 |

All four use PBE0. Caffeine used grid level 3, the other three used 2. The three larger geometries are individual neutral conformers. Grid correction alone took 29.49 s on caffeine. On its [same-density K replay](results/k-global-core-4.json), native, mixed rebuild and delta took 11.63, 5.91 and 3.95 s, respectively. The latter times exclude J and grid work. A [denser trial grid with M06-2X](results/m06grid-1.json) was slower than the baseline. See [limitations and controls](FINDINGS.md) and [all measurements](RESULTS.md).

The default speedups come from grid correction, mixed precision and incremental exchange. Optional arithmetic tensor geometry screens select which trace components to protect. Those experimental paths have separate [equations and assumptions](THEORY.md) and can cost more.

## Install from GitHub

Install the current preview wheel without cloning the repository. The wheel contains the solver. Sample geometries and benchmark commands below require a checkout.

~~~bash
python -m pip install https://github.com/ShokouP/Sk-pyscf-delta-k/releases/download/v0.1.0-preview.1/sk_pyscf_delta_k-0.1.0-py3-none-any.whl
python -m deltak --version
python -m deltak --help
~~~

### Install from source and run the examples

Use a fresh environment with CPython 3.12 on a machine for which PySCF supplies compatible wheels. The reference measurements used 64-bit Windows, Python 3.12.10 and PySCF 2.15.1. Other versions may need changes to the PySCF integration.

~~~bash
git clone https://github.com/ShokouP/Sk-pyscf-delta-k.git
cd Sk-pyscf-delta-k
python -m venv .venv
~~~

Activate it on Linux or macOS with `source .venv/bin/activate`. In Windows PowerShell use `.\.venv\Scripts\Activate.ps1`, or replace `python` in the commands below with `.\.venv\Scripts\python.exe`.

~~~bash
python -m pip install --upgrade pip
python -m pip install .
python -m deltak examples/water.xyz --compare
python -m unittest discover -s tests -v
~~~

The console command `delta-k` runs the same entry point as `python -m deltak`. To reproduce the reference environment, first install [the tested dependency versions](requirements-tested.txt) with `python -m pip install -r requirements-tested.txt`. For local development install with `python -m pip install -e .`. Example XYZ files and benchmark scripts are in the checkout. PySCF and third-party datasets are separate dependencies.

## Run your own molecule

The first XYZ line gives the atom count. The next is a comment. Each remaining line has a symbol and three Cartesian coordinates in angstrom. Provide an explicit charge for an ion. Only real, closed-shell singlets with at least one empty orbital are supported.

~~~bash
python -m deltak examples/caffeine.xyz --estimate
python -m deltak examples/caffeine.xyz --xc PBE0 --basis def2-svp --method delta --compare --out caffeine.json --save caffeine.npy
python -m deltak examples/naphthalene.xyz --target eri --basis def2-svp --compare
python -m deltak examples/iodobenzene.xyz --xc CAM-B3LYP --basis def2-svp --ecp I=def2-svp --compare
python -m deltak examples/betaine.xyz --method witness --compare
python -m deltak examples/toluene.xyz --method collective --screen-error 0.01 --compare
python -m deltak --help
~~~

Both output paths must be new files in existing directories. A normal solve makes no network requests. Use `--compare` to run a second native calculation at the same target and inspect the energy, projector, dipole and Löwdin population differences. For performance comparisons use the interleaved [benchmark driver](bench.py).

| Option | Meaning |
|---|---|
| `--target df` | Default. Native PySCF density-fitted J/K on the final grid. The K term is the hybrid functional's HF exchange with the chosen DF approximation. |
| `--target eri` | Conventional four-center final target. DF is used only as a trial model. The native baseline uses PySCF's ordinary in-core or direct algorithm. |
| `--method native` | Native J/K on the fine grid throughout with the shared acceptance criteria. |
| `--method grid` | Two-grid matching with FP64 PySCF J/K. This isolates the effect of the grid strategy. |
| `--method mixed` | Two-grid matching and FP32 occupied-factor rebuilds. Identical represented densities reuse cached K. |
| `--method delta` | Default. Adaptive signed increments, deferred density tails and full rebuilds for large or expensive changes. |
| `--method witness` | Experimental. Use a two-pair network obstruction to select atom-trace channels for the trial tail. `all_traces` skips selection and retains all groups. |
| `--method one_trace` | Use a single weighted trace of the full molecule if the corresponding bound activates. |
| `--method collective` | Add a constrained fit to that one trace, preserving both weighted partial traces. |
| `--screen-error 0.10` | Relative block approximation in the optional ground-state screen. Try 0.01 for a stricter screen. This is separate from the energy, density and residual thresholds. |
| `--xc` | PBE0, B3LYP, M06-2X, CAM-B3LYP or WB97X. Pure PBE has no HF exchange to accelerate. |
| `--basis`, `--auxbasis` | Orbital basis and optional JK-fitting basis. Defaults to def2-SVP and PySCF's automatic auxiliary basis. Quote basis names containing * or parentheses in a shell. |
| `--charge`, `--ecp` | Integer net charge and optional element-specific scalar ECP. Repeat the ECP option for multiple elements. Check the valence electron count. |
| `--level 3 --cheap 0` | Fine and trial grid levels. Require 0 ≤ cheap < level ≤ 9. |
| `--grad 1e-5 --defect 1e-7` | Maximum fine orbital gradient norm and model energy defect in atomic units. Neither is a certified total energy error. |
| `--tail 8e-5` | Nominal residual density Frobenius tolerance in orthonormal coordinates. The initial loose stage uses five times this value. The witness mode can further scale it by up to four. |
| `--steps 2` | Up to two corrective solves before fallback, configurable from one to six. |
| `--memory 850 --cap-mb 384` | PySCF soft memory parameter and a separate total cap for extra expanded FP32 DF factors in decimal MB. Neither caps the entire process. |
| `--threads 1` | Requested BLAS/OpenMP thread count in the CLI. The benchmark driver uses one. |

## Interpret the output

* `energy` is in Hartree. `grad` is the **orbital** gradient norm, unrelated to a nuclear force. `gap` is a check of occupied versus virtual Fock blocks at the accepted density.
* `frozen_fock` reports the bounds for one further diagonalization with the same Fock matrix. `projector_F` bounds the single-spin projector displacement, `sin_theta_max` the largest principal-angle sine, and `linear_drop_Eh` the drop in twice the occupied trace of that matrix. These are exact-arithmetic formulae evaluated on floating-point diagnostics. They do not bound the total SCF energy error.
* `accepted` is `matched`, `native` or `fallback`. Fallback means the final result came from native fine-grid iterations. Failed native convergence raises an error.
* `disabled_reason` and the optional `lr_disabled_reason` indicate a memory or representation limit. The affected kernel then uses native calls. Large systems may need more memory or a smaller basis.
* `update_counts` includes occupied or signed rebuilds, low-rank updates, tail-only responses, reuses and refreshed anchors. Inspect `steps` for the chosen rank and residual norm. For range-separated hybrids the long-range channel has its own diagnostics.
* `comparison.delta_E_Eh` is the trial minus native energy. `delta_P_F` is the Frobenius norm of the difference of single-spin projectors in orthonormal coordinates. `delta_dipole_D` is a vector-difference norm in debye. Population changes are in units of elementary charge and depend on the chosen population analysis.
* `wall_s` includes reading the molecule and the first solve. It excludes the optional comparison, file writes and interpreter startup. Do not infer speed from just one comparison.

## Python API

~~~python
from pyscf import gto
from deltak import solve

mol = gto.M(atom="examples/toluene.xyz", basis="def2-svp", spin=0, verbose=0)
info, dm = solve(mol, xc="PBE0", method="delta", target="df", level=3)
print(info["accepted"], info["energy"], info["grad"], dm.shape)
~~~

`solve` creates a fresh solver per call. It does not patch PySCF classes. The separate low-level `DeltaK` object is mutable and valid only for a fixed set of real DF integrals and overlap matrix. Never reuse the cache across geometries, kernels, basis sets or processes. See [the exchange implementation](deltak/exchange.py) and [tests](tests/test_math.py) for its input contract.

## Vertical excitations

The optional singlet Tamm–Dancoff (TDA) path compares a projected two-electron action to the unmodified PySCF action on the **same converged orbitals**. A separate native residual check is included. This example uses a small fixed geometry.

~~~bash
python photo.py formaldehyde --data-dir examples --basis def2-svp --xc CAM-B3LYP --states 3 --fp64 --adaptive --out runs
~~~

For larger, externally sourced examples see [the reproduction guide](BENCHMARKS.md). The analytic storage envelope in `adaptive` controls the rounding of the exchange table only. The dense table takes approximately 4 × (occupied × virtual)² bytes in FP32. A large run can exhaust memory. The projected action is independent of the ground-state acceleration.

## Scope

These are finite numerical comparisons on fixed geometries. Check the requested spin, protonation, basis, grid, competing SCF solutions and reference model for each application. A small numerical difference from PySCF says little about the experimental error of the functional. A scalar iodine ECP omits explicit spin–orbit coupling. TDA energies and oscillator strengths do not establish a reaction mechanism, excited-state lifetime or photochemical yield. The project does not implement analytic nuclear gradients, geometry optimization, periodic solids or open-shell references.

See [the MIT license](LICENSE) and [source and dataset terms](REFERENCES.md).
