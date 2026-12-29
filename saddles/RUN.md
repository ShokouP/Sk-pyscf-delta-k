# Reproducing the vibrational study

## Read the saved gradients

From the repository root, using Python 3.12 with assertions enabled, the first three commands use only the standard library. The last command needs NumPy. The format of one full Cartesian stencil is specified in the [independent checker](audit/README.md).

~~~sh
python -B saddles/audit/test_check.py
python -B saddles/audit/geometry.py
python -B saddles/audit/check.py saddles/data/cart/fch3f-diag-3.json
python -B saddles/review.py
~~~

Run the third command on any of the six files in [data/cart](data/cart/). The exact elimination concerns the signs of the finite stencil reconstructed from the decimal data. The frequency values and mode directions use floating point. The separate review uses SVD to build the slice, reconstructs the group generators from coordinates and fits the mixed products with least squares. It prints one JSON line per record, including positive- and negative-side errors, central error, imaginary frequencies and, where available, reference drift and a two-step Richardson diagnostic. The latter assumes a smooth expansion. It is not a rigorous uncertainty bound.

## Rebuild with PySCF

Use the [gradient installation instructions](../gradients/RUN.md) first. The unreduced and packed reference stencils here use native tight SCF and moving-grid gradients. The later timing drivers also need a locally built CPU library. New data go into a separate, initially empty directory. Output files are created exclusively to protect the archived records.

~~~powershell
$env:SK_SADDLE_OUT='runs/saddle-replay'
$env:SK_FORCE_THREADS='1'
$env:OMP_NUM_THREADS='1'
$env:OPENBLAS_NUM_THREADS='1'
$env:BLIS_NUM_THREADS='1'
$env:MKL_NUM_THREADS='1'
$env:SK_CORE='-1'
$tags=@('nh3-diag-3','fch3f-diag-3','nh3-ax-3','fch3f-ax-3')
python -B saddles/system_d3.py $tags
python -B saddles/cart.py $tags
$half='0.0015'
python -B saddles/cart.py "nh3-diag-3@$half" "fch3f-diag-3@$half"
python -B saddles/grid_test.py $tags
python -B saddles/probe.py $tags
foreach ($h in '0.0015','0.0003','0.00003') {
  python -B saddles/probe.py "nh3-diag-3@$h" "fch3f-diag-3@$h"
}
python -B saddles/review.py --data runs/saddle-replay
python -B saddles/audit/check.py runs/saddle-replay/cart/fch3f-diag-3.json
~~~

The same Python invocations work on POSIX with the environment variables exported and the four tags supplied as separate arguments. CPU pinning is optional. SK_CORE should be a permitted processor id or −1 for no explicit pin. Use one worker. The scripts check available memory. A partially completed Cartesian stencil can resume from runs/saddle-replay/columns on the same setup. For a different build or CPU setting start a separate output directory.

## Record conventions

* **centres** stores model and isotopic masses in u, fitted radii in bohr, XYZ coordinates in bohr, trace of the radius solve, total energy in hartree and energy gradients in hartree/bohr. Diag means the cube body diagonal and the selected equatorial face diagonal. Ax means the z and x axes. The suffix 3 is the grid level.
* **cart** holds the center gradient and all positive and negative Cartesian gradients, displaced energies and convergence diagnostics. The two extra files have h = 0.0015 bohr. For each point the electronic residual is twice the Frobenius norm of the occupied–virtual block of the target Fock matrix.
* **grid** matches the point cloud of each atom to the transformed atom, testing raw and Becke-partitioned weights. The fields r, s, h, v specify a threefold rotation, a half-turn about an equatorial bond, the horizontal mirror and their vertical mirror (s times h). The translation and rotation fields are norms of the mass-scaled full finite-difference matrix on orthonormalized rigid directions.
* **probes** stores the mixed unit directions X, signed gradients, energies, times and projected-mode analysis. The nominal step is 0.003 bohr. Smaller-step mixed errors in the stored analysis always use the nominal Cartesian reference. Review also recomputes errors against other available steps. The central field uses only grid-compatible operations. The full field deliberately imposes all geometric operations. The retained field preserves the measured columns before symmetrizing. The historical field rigid_leak is the unweighted norm of removing the complement of P. Use the separate grid translation and rotation fields for mass-weighted rigid-motion diagnostics.

## 中文复算

前四条命令直接读已发布的原始梯度。最后一条只需要 NumPy。重新跑分子计算时请设置全新的 SK_SADDLE_OUT，先算中心，再算完整差分、格点映射和混合位移。输出中的 central、plus、minus 均为相对本取向同一模型的最大有符号频率差，单位为 cm⁻¹。
