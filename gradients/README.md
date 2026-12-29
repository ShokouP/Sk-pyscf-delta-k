# Hybrid DFT energy and nuclear gradients

[Install, run an XYZ or optimize](RUN.md) · [Check the measurements](check.py) · [Numerical records](observations/) · [90 geometry optimizations](PATHS.md) · [Project](../README.md) · [Reuse](LICENSE.md)

Computing the energy is only part of an optimization step. One also needs its derivative with respect to every nuclear position. Here the inexpensive grid supplies approximate changes to the occupied orbitals. A correction uses the residual on the requested grid. The last evaluation can build the potential and the nuclear gradient together. The gradient includes motion of quadrature points, Becke partition weights and the density fitting auxiliary basis. The exchange cache stores expanded factors in single precision. Final tests use double precision.

**Evidence.** On eight closed-shell input geometries the geometric mean speed ratio was **1.372×** against the fastest qualifying non-response control measured for each input. That amounts to about 27% less time. Relative to the standard PySCF path it was **2.707×**. The two benchmarks answer different questions. The largest component difference among the 29 single-thread candidate runs was **1.084 × 10⁻⁸ hartree/bohr** relative to tighter SCF on the same discrete model. This tests numerical agreement. There is no experimental accuracy claim or measured contribution from arithmetic tensor geometry to these timings.

## Inspect all 365 runs without installing PySCF

From the repository root, run the following with Python 3.12 and assertions enabled.

~~~sh
python -B -I gradients/check.py
~~~

The script verifies the interleaved order, recomputes energy and gradient discrepancies against 16 references, checks the saved residual and gap tests, and rebuilds the table. There are **254 single-thread main runs**, **30 four-thread runs** and **81 exploratory runs** on intermediate grids and stopping rules. All 365 completed within the tests after allowing fallbacks. The records include 21 nonempty fallback fields. Exploratory panels are kept separate. The script does not recompute orbitals or wall times.

| Input, basis, functional | PySCF (s) | Fastest control with fast gradient (s) | Response + joint (s) | Ratio |
|---|---:|---:|---:|---:|
| [N₂, 6-31G, PBE0](observations/full-n2.json) | 0.1300 | CIAH 0.0938 | 0.0789 | 1.19× |
| [Formaldehyde, def2-SVP, PBE0](observations/full-formaldehyde.json) | 1.1023 | Delta 0.5877 | 0.3755 | 1.57× |
| [Uracil, 6-31G, PBE0](observations/full-uracil.json) | 10.8968 | CIAH 5.0344 | 3.3188 | 1.52× |
| [Sodium acetate, def2-SVP, PBE0](observations/core-salt.json) | 5.4372 | Delta 2.7431 | 2.1956 | 1.25× |
| [p-Nitroaniline, 6-31G*, B3LYP](observations/core-pushpull.json) | 25.4109 | Delta 11.1478 | 8.5892 | 1.30× |
| [Salicylaldehyde, OH in, 6-31G*, PBE0](observations/wide-salicyl-in.json) | 20.9671 | Grid 12.5690 | 7.1826 | 1.75× |
| [Salicylaldehyde, OH out, 6-31G*, PBE0](observations/wide-salicyl-out.json) | 19.6657 | Delta 8.9364 | 6.8130 | 1.31× |
| [Stacked benzene dimer, 6-31G, PBE0](observations/wide-pi.json) | 33.0287 | Delta 13.4000 | 11.2190 | 1.19× |

Medians of 3 or 4 repetitions on one logical CPU of an Intel Core Ultra 9 275HX. The machine was shared. Two geometries belong to the same molecule. In separate four-thread panels the corresponding fastest-control ratios were [1.43× on uracil](observations/four-uracil.json) and [1.53× on p-nitroaniline](observations/four-pushpull.json). These are two additional cases, insufficient to infer a general scaling law.

## How to read a panel

* **header** gives the method, input key, atom order, SHA-256 of the actual input string, versions, original source hashes, grid, thresholds, route list and repeat count. The records omit local machine metadata and duplicate input coordinates. N₂ uses 1.10 Å on the x axis. Other structures come from [examples](../examples/). Uracil is fragment A of S66-17 and the dimer is S66-24. The [extraction script](../examples/s66.py) uses a pinned Psi4 snapshot. See [Řezáč, Riley and Hobza](https://doi.org/10.1021/ct2002946) and the [provenance notes](../REFERENCES.md).
* **reference** holds a separate native DF-JK calculation with orbital residual at most 3 × 10⁻⁹ hartree. PySCF 2.15.1 and libxc 7.1.2 were used. All routes use grid level 3 except N₂ at level 1. Use the model and thread count of the same panel.
* **runs** contain per-run wall and CPU seconds, energies E in hartree, gradients G in hartree/bohr, orbital residual grad, block gap, call traces and fallbacks. The force is −G. The wall timer starts before the MINAO guess and ends after the full gradient, including caches and any retries. Compilation, imports, structure parsing, warm-up, separate references and first-round independent Fock checks are outside the timer.
* **Controls** include native SCF, coarse-to-fine restart, the [0.2.0 exchange solver](https://github.com/ShokouP/Sk-pyscf-delta-k/tree/567b1f1bac8d0f3e1b581ffdcecb5838a6fa66a8) and a co-iterative augmented Hessian route. The suffix +pull gives those controls the accelerated gradient too. The best eligible control is chosen by median time after measurement among the non-response controls available in that panel. The sets differ between panels. Comparisons to other packages or integral models require separate tests.
* **Acceptance** requires orbital residual at most 10⁻⁶ hartree and positive virtual-to-occupied block gap. Offline tests additionally require energy error at most 10⁻⁸ hartree and maximum gradient-component error at most 10⁻⁶ hartree/bohr. An accurate total energy alone gives no such gradient guarantee. On the first joint run per route a separate native rebuild at the same density also checks energy, Fock matrix, gap and residual.

## 中文速读

这是研究用的闭壳层分子能量与核梯度对照。八个构型的单线程几何平均加速为 1.37 倍，对照已经可以调用同一套快速梯度。换用原生 PySCF 作对照为 2.71 倍。先在仓库根目录执行上面的命令即可用标准库复核全部记录。误差以同网格、同密度拟合模型的紧收敛结果为准。原版 0.2.0 安装包保持不变。
