# Running the CPU gradient code

Run commands from the repository root of a checkout that contains this directory. Use a separate environment with a PySCF build for your platform. The command-line tools in this directory run from source. The main 0.2.0 wheel supplies the original deltak package. It does not contain these research scripts.

## Install and build

For a Python 3.12 environment with a working C11 compiler, run

~~~sh
python -m pip install -e .
python -m pip install psutil threadpoolctl
python -B gradients/build.py cc
python -B gradients/demo.py --case water --compare
~~~

With a supported PySCF installation on Windows, the last two commands may instead use Zig. The benchmark used the Zig 0.14.1 C compiler.

~~~powershell
python -m pip install "ziglang==0.14.1"
python -B gradients/build.py python -m ziglang cc
python -B gradients/demo.py --case water --compare --output water-check.json
~~~

Use the executable from the same environment for both occurrences of python. The public measurements used Python 3.12.10, PySCF 2.15.1, libxc 7.1.2, NumPy 2.5.4 and SciPy 1.18.1. Changes to PySCF private interfaces or numerical libraries can affect these scripts.

The C library is built locally with native CPU flags under gradients/build/. Set SK_GRAD_BUILD to a fresh writable directory to change compilers or CPUs. Only use a trusted build directory. The default build filename hashes the C source and leaves compiler choice to the caller.

## Choose a molecule

~~~sh
python -B gradients/demo.py --case salicyl-in --compare
python -B gradients/demo.py --xyz examples/formaldehyde.xyz --basis def2-svp --xc B3LYP --level 3 --charge 0 --compare
python -B gradients/demo.py --case water --method native --compare
~~~

XYZ coordinates are in ångström. Use one molecule, one title line, a closed-shell electron count and a basis with virtual orbitals. The demo accepts PBE0 and B3LYP. The gradient is dE/dR in hartree/bohr. The force is its negative. Use a new path with --output to keep the full JSON. Without --compare the online checks alone cannot certify the gradient error.

Inspect **actual**, **outer_fallback**, **solver_fallback**, **orbital_residual_Eh**, **block_gap_Eh** and **comparison.passed**. A missing library can select native SCF. Inner failures can also restart SCF. A passing reference check in either case validates the returned result for that input. It cannot establish that the accelerated branch ran.

This prototype assumes nonrelativistic real closed-shell DF-JK, a global hybrid GGA, spherical AOs and a supported moving Becke grid. It requires a full-rank in-memory Cholesky metric factor. Separate guards limit expanded exchange factors to 384 MB and the coarse-grid AO cache to 360 MB. Those are separate cache sizes. The process also needs PySCF memory, arrays and solver workspaces. No benchmark here covers open shells, periodicity, excited-state forces, ECPs, nonlocal correlation, range separation or dispersion corrections.

## Try a local geometry optimization

~~~sh
python -B gradients/optimize_xyz.py --xyz examples/water.xyz --out runs/water-check --compare all
~~~

Choose a new output directory. This uses a small-molecule Cartesian BFGS driver. The default carry option transfers a grid correction across geometries. Use --method pre for the intermediate-grid control, or --method zero to omit the shift. See [complete optimizer comparisons](PATHS.md). Use --compare all for a tight native check at each electronic evaluation, end for just the last point, or none for a candidate without that check. Read trajectory.json and accuracy.json. The stopping condition on the largest gradient component is 3 × 10⁻⁵ hartree/bohr. A gradient threshold alone cannot classify a stationary point.

## Repeat the interleaved benchmarks

The common cases use the XYZ files under [examples](../examples/). To reproduce the S66 cases, first run the extraction script below once in a new input directory. It downloads the pinned Psi4 database file, checks its checksum and reads coordinates. The script also accepts --local-source for an already obtained copy. See [provenance](../REFERENCES.md).

~~~sh
python -B examples/s66.py gradients/inputs
~~~

Use a new output directory for each build or setting. Set the listed variables in the shell that invokes Python. In PowerShell, for example,

~~~powershell
$env:OMP_NUM_THREADS='1'
$env:MKL_NUM_THREADS='1'
$env:OPENBLAS_NUM_THREADS='1'
$env:BLIS_NUM_THREADS='1'
$env:SK_FORCE_THREADS='1'
$env:SK_CORE='-1'
$env:SK_FORCE_OUT='runs/gradient-replay'
python -B gradients/bench.py n2/full/4 formaldehyde/full/4 uracil/full/4
python -B gradients/bench.py salt/core/4 pushpull/core/4
python -B gradients/wide.py salicyl-in salicyl-out pi
python -B gradients/gtrial.py response,fixed1,pre formaldehyde water uracil
python -B gradients/ktrial.py formaldehyde water uracil
~~~

The default SK_CORE of −1 leaves affinity unchanged. Use one allowed logical CPU to pin the process where supported. The four-thread comparison additionally requires four distinct available cores and process-affinity support. On an otherwise available system set all five thread counts above to 4, set SK_CORES to a comma-separated list of four permitted CPU indices and run

~~~sh
python -B gradients/threaded.py uracil pushpull
~~~

Each driver records the reference and each timed call separately under SK_FORCE_OUT/timed. Source hashes in the [published observations](observations/) are from the original measurement environment. Paths, default CPU affinity, process guards, comments and packaging in this public checkout were adapted for portability. The code for the numerical kernels is unchanged. The compact published JSON keeps the actual run order, all reference and test gradients, energies, timings, decisions, checks and iteration traces. Use [check.py](check.py) for a read-only reanalysis of those records.

## 中文使用要点

在仓库根目录安装主包和依赖，按操作系统编译一次，再用水分子命令试跑。需要验证精度时加 --compare。输出中的 actual 说明最终调用了哪条路径，两个 fallback 字段说明是否发生回退。需要自定义分子时使用 --xyz 并注明基组、泛函和电荷。优化器的 --out 必须指向一个新目录。不要把几何优化达到梯度阈值直接解释为已证实极小点或过渡态。
