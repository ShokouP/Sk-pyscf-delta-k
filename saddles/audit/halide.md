# Reconstructing a C₃ᵥ halide Hessian from packed gradient pairs

29 December 2026 · [halide.py](halide.py) independently reconstructs the full Cartesian Hessian with three translations removed. It reads the measured gradients and probe matrix, ignores any stored reconstruction, and reuses [check.py](check.py) and [kie.py](kie.py) for the spectra and isotope ratio. Only Python's standard library is required.

~~~sh
python -B audit/halide.py transfer/packed/ch3cl-vert-svpd.json transfer/packed/fch3cl-vert-svpd.json --temperature 300 --hessians
python -B audit/halide.py --self-test
~~~

The first packed file describes CH₃X. The second describes a CH₃XY saddle. X and Y can be F, Cl, Br or I. The charge is immaterial to the reconstruction. Each file needs **name** equal to C3v, **xyz** in bohr, **gradient** in $E_h/a_0$, positive **step** $h$ in bohr, a $3N\times q$ probe matrix **X**, **q**, **rho**, and **plus** and **minus** each containing $q$ gradients of shape $N\times3$. Columns and gradients follow atom-major Cartesian order. The default source of **model.symbols** and **model.mass** in u is the same filename in the sibling **centres** folder. Use **--neutral-atoms** and **--ts-atoms** to override these paths. The atom order must agree within each pair of files.

## Reconstruction

Let $P$ subtract the unweighted Cartesian mean across atoms. For each of the six coordinate permutations, match like elements by position relative to C, giving a permutation $g$ of the $3N$ entries. The group must close. The axis must follow the body diagonal in this frame. For projected probes $x_j$ and responses $y_j=P(\nabla E_j^+-\nabla E_j^-)/(2h)$, compute

$$
S=\frac16\sum_{g,j}(g x_j)(g x_j)^T,\qquad
A=\frac16\sum_{g,j}(g y_j)(g x_j)^T.
$$

Unit translation-free probes give $\operatorname{tr}S=q$. Tight coverage therefore requires $S=\rho P$ with $\rho=q/(3N-3)$. If the target $H=PHP$ is symmetric, commutes with the six actions and gives exact responses $y_j=Hx_j$, then $A=HS=\rho H$. The reported estimate is $(A+A^T)/(2\rho)$. **--hessians** includes both reconstructed matrices. The [RRHO calculation](kie.md) removes rotations separately for each isotope, requires nine positive reactant modes and eleven positive saddle modes plus one imaginary mode, and returns **k_H_over_k_D**.

## Checks and limits

The default tolerance is $10^{-8}$ for Cartesian matches in bohr, unit squared norms, translation leakage, relative error in $\rho$, and the largest absolute entry $e$ of $S/\rho-P$. Since the operator norm of this difference is at most $3Ne$, the normalized frame has lower eigenvalue bound $1-3Ne$ on the translation-free space. A nonpositive bound fails. Reconstruction checks exact permutation symmetry and translation cancellation in rational arithmetic. The report also gives response fit error, discarded translations, skew and central gradient symmetry error. These diagnostics cannot certify electronic convergence, finite-step accuracy, stationarity or the physical rate.

Python 3.12.10 recovered both synthetic Hessians to maximum entry error below $10^{-14}$ and rejected duplicate directions, invalid normalization, missing gradients, zero step and inconsistent geometry. A separate geometry and probe check of the two example inputs above gave $e<3.7\times10^{-16}$ and $e<2.3\times10^{-16}$ respectively. To repeat this last check without using the molecular responses, run the following from the directory containing the audit folder.

~~~python
from audit import halide
for kind, tag in [("neutral", "ch3cl"), ("ts", "fch3cl")]:
    pair = halide.read_pair(f"transfer/packed/{tag}-vert-svpd.json", None)
    print(kind, halide.frame(*pair, kind)[-1])
~~~

Text licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is available under either the project MIT license or CC BY 4.0.
