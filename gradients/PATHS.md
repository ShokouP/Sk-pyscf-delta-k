# Moving the atoms

A fast gradient at a single geometry can still lose time on an optimization path. The following results measure complete Cartesian BFGS trajectories, including line searches, orbital predictions, SCF, gradients and retries. The verification solves come afterwards. All use def2-SVP, DF-JK, level 3 and one logical CPU. Times are medians in seconds over three interleaved repetitions per method and input.

## Can an extrapolation replace the coarse SCF?

| Input | Native after first point | Delta | CIAH | Coarse SCF + response | Last orbitals, direct correction | Extrapolated orbitals, direct correction |
|---|---:|---:|---:|---:|---:|---:|
| [Water, PBE0](trajectories/move-water.json) | 1.9858 | 1.5969 | 1.8404 | **1.1830** | 1.6258 | 1.3922 |
| [Formaldehyde, B3LYP](trajectories/move-form-b3.json) | 6.5237 | 5.2601 | 6.0995 | **3.9227** | 4.8925 | 4.1131 |

The first point is common. All methods have the fast gradient. The later iterations can use a prediction from up to seven occupied subspaces in orthonormalized AO coordinates, based on changes to the core Hamiltonian. The direct variants skip coarse SCF. They require expensive fallback solves after larger initial changes. The simpler coarse SCF followed by response was faster on both inputs.

## Can we carry the previous grid correction?

The second panel keeps a fresh coarse SCF. The carry method stores the difference between the target and coarse exchange-correlation potentials at the previous accepted density. It adds this shift to the next auxiliary problem, then checks the requested fine grid at the new geometry. The affine variant fits a local linear change subject to guards. The pre control uses an intermediate grid on the new geometry.

| Input | No shift | Intermediate grid | Previous shift | Affine | Time saved by previous shift vs intermediate |
|---|---:|---:|---:|---:|---:|
| [Water, PBE0](trajectories/carry-water.json) | 1.1619 | 1.0385 | 1.0040 | 0.9962 | 3.33% |
| [Formaldehyde, B3LYP](trajectories/carry-form-b3.json) | 4.0208 | 3.5599 | 3.3365 | 3.1853 | 6.28% |
| [Pyramidal ammonia, PBE0](trajectories/carry-ammonia.json) | 2.2016 | 1.9854 | 1.9930 | 1.9861 | −0.38% |

Measured time ranges for formaldehyde overlapped. Ammonia showed no credible time advantage. Only the first panel includes the native and Delta controls. The panels were timed separately on a shared Intel Core Ultra 9 275HX. These small trajectories cannot establish savings on larger molecules.

## Check the 90 trajectories

~~~sh
python -B -I gradients/check_paths.py
~~~

The standard-library checker matches each of 810 electronic evaluations to one of [180 unique references](trajectories/refs.json) by the SHA-256 of the ordered little-endian float64 coordinates in bohr and a separate model check. Records include 18 fallbacks. The largest absolute energy difference was below 1.11 × 10⁻¹² hartree. The largest absolute gradient-component difference was below 1.13 × 10⁻⁷ hartree/bohr. All final reference gradient components were at most 1.33 × 10⁻⁵ hartree/bohr, below the 3 × 10⁻⁵ stopping threshold. A gradient check alone does not distinguish minima from saddles.

To generate new observations, follow [the build and one-thread setup](RUN.md) in a fresh output directory. Use the following order to enable reference reuse between panels.

~~~sh
python -B gradients/move_trial.py run water form-b3
python -B gradients/move_trial.py refs water form-b3
python -B gradients/carry_trial.py run water form-b3 ammonia
python -B gradients/carry_trial.py refs water form-b3 ammonia
~~~

The initial coordinates in bohr are the x0 arrays in each panel. The driver records the actual coordinates of every evaluation. Water and formaldehyde use deliberate distortions of the example XYZs. Ammonia starts pyramidal. The [geometry optimizer](optimize_xyz.py) also accepts user XYZ files. Its default carry method was chosen to test transfer of a previous shift. For a competitive control use --method pre.

## 中文要点

这批数据可以检查整个优化过程，包括线搜索点和回退。直接跳过粗网格自洽反而拖慢水和甲醛的优化。保留粗自洽并传递上一个构型的网格差值有时有用，在非平面氨上与中格对照基本持平。这里的氨从锥形构型出发，与[平面反转鞍点](../saddles/README.md)是两个不同问题。
