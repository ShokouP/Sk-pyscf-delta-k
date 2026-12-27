# Protecting a local neutral space inside a large Coulomb block

For a fixed geometry and separation there is a difference between a small relative error on a tensor and a small absolute error on a coupling. This calculation connects a whole-table storage decision to a direct four-center check on a subset of the same physical integrals.

The starting point is the [β-carotene pair](CENTERED.md) at 80 angstrom. Each monomer has $n=3880$ real spherical cc-pVQZ orbitals after symmetric orthogonalization. As before the nuclei, interfragment exchange, dispersion and polarization are excluded. Orthogonalization is separate on the two copies. We use the direct electron repulsion block after all one-body terms have been removed. Those terms cancel on neutral probes. This case concerns two distant, identically oriented copies. Its absolute couplings are small.

## 1. A correction that cannot increase the whole error in exact arithmetic

Let $H_c$ be the centered block and $Y=A\otimes B$ the stored approximation from [the one-product calculation](CENTERED.md). Take any orthonormal frame $W\in\mathbb R^{n\times m}$. Let $s$ list a real symmetric matrix by lower triangle, weighting off-diagonal entries by $\sqrt2$. Thus $s$ preserves Frobenius inner products. Write $Q=I-uu^\top$ for $u=s(I_m)/\sqrt m$. Define $L$ from pair coordinates to full ordered vectors by $L s(D)=\mathrm{vec}(WDW^\top)$, so $L^\top L=I$. Define $P=LQL^\top$. It is the orthogonal projection onto symmetric traceless matrices supported in the frame.

Obtain the local Coulomb operator $T=L^\top H L$ with the chosen orbitals alone. Keep the correction

$$
 D_*=Q(T-L^\top Y L)Q,\qquad
 Y_{\rm new}=Y+L\widehat D L^\top .
$$

Since $Q L^\top\mathrm{vec}(I_n)=0$, free terms cancel. The matrix $L D_* L^\top=P(H_c-Y)P$ is the orthogonal projection of the error onto the prescribed two-sided space. For any stored $\widehat D$ confined to the same space, Pythagoras gives

$$
 \|H_c-Y_{\rm new}\|_F^2
 =\|H_c-Y\|_F^2-\|D_*\|_F^2+\|D_*-\widehat D\|_F^2.
$$

There is a small numerical detail. Independently rounding entries can reintroduce components along $u$. For a guarantee use $Q\widehat DQ$ in the correction. This is contractive, preserves all neutral probes, and needs no extra stored matrix. The implementation projects the input vectors when applying the correction. The local error measured before this final projection is an upper bound. The exact-arithmetic global error cannot increase when this bound is no larger than the original local error.

For real orthonormal vectors $x,y$ in the local frame the neutral product $M=(xy^\top+yx^\top)/2$ has norm $1/\sqrt2$. For **any two** such products the absolute error is bounded by $\|D_*-\widehat D\|_F/2$ in hartree. There is no lower bound on the size of a coupling. A sign comparison needs a fixed phase convention and a magnitude greater than the error limit.

## 2. What was computed

Use [PubChem CID 5280489](https://pubchem.ncbi.nlm.nih.gov/compound/5280489) and the recorded axes and source hash. In this conformer the graph of carbon pairs less than 1.50 angstrom apart has one 22-atom path and isolated vertices. Traverse from its lower-numbered endpoint. This geometric rule is specific to this input. At each path atom take the global Cartesian $p_z$ component of the selected contracted radial shells. The small frame uses the third of the four carbon p contractions. The larger frame uses all four. These orbitals are a controlled test space. They do not follow local normals on the nonplanar end rings.

For the AO column selector $J$ and overlap $S$, the frame is $W=S^{1/2}J(J^\top S J)^{-1/2}$. The code builds a molecule containing just the relevant p shells, checks the resulting overlap against the submatrix and computes four-center repulsion integrals between the two copies in shell strips. It extracts the z components and checks 32 selected entries through individual shell-quartet calls. The symmetric-pair transformation uses $s(ODO^\top)$ with $O=(J^\top S J)^{-1/2}$. The output space has $m(m+1)/2$ pair coordinates before removing its trace.

For the compressed version, the program starts with the **available dense** local FP32 correction. It repeatedly subtracts the cross of a largest-magnitude residual entry, following classical complete-pivot cross approximation. If $i,j$ is a pivot in residual $Z$, the update is $Z_{:j}Z_{i:}/Z_{ij}$. Every reported compressed error uses an explicit Frobenius residual after writing and reading the factors and includes the measured dense conversion loss by the triangle inequality. This construction saves repeated-use storage. It requires the local table to be computed first. Neither the correction nor the cross algorithm uses ATG.

## 3. Observed errors and storage

All rows concern the **same** 88-orbital test space at 80 angstrom. Its 3,916 symmetric pairs include one trace direction. Entries in the error column are relative to the Frobenius norm of the traceless active table, 0.01168974 hartree. The storage column includes the 120.4352 MB global FP32 pair. Values are rounded for display.

| Stored representation | Decimal MB | Local relative error or upper estimate |
|---|---:|---:|
| [Single product](experiments/observations/active88.json) | 120.44 | 0.0113024 |
| [Correction on 22 orbitals only](experiments/observations/slim88.json) | 121.37 | 0.0109887 |
| [88 orbitals, dense FP32 correction](experiments/observations/active88.json) | 184.51 | 2.81e-10 |
| [88 orbitals, 13 crosses](experiments/observations/slim88.json) | 123.98 | 5.97e-8 |
| [88 orbitals, 39 crosses](experiments/observations/sign88.json) | 125.61 | 6.96e-10 |

The [22-orbital calculation](experiments/observations/active22.json) reduced the error on its **own** table from 1.06% to $2.89\times10^{-10}$ or less. When restricted back to this smaller frame and recentered, the two stored corrections agree within $9.31\times10^{-13}$ hartree in Frobenius norm. Yet a correction on that frame alone changes the error on the larger table only slightly. The 88-orbital comparison evaluates all its local coefficients, without extrapolating from sample vectors.

With the 39-cross version the full representation occupies 125,610,304 bytes, including the frame and both sets of FP64 cross factors. This leaves the whole-table upper estimate at most about 7.34%. For the **different** dense four-core class in [the conditional calculation](CENTERED.md), a 10% global error requires at least about 202.42 MB even when the one-body terms are free and only two bytes per coefficient are counted. Here the direct matrices and the reused orbital frame fall outside the hypotheses. The two figures refer to retained arrays only.

## 4. A signed coupling check

For a reproducible diagnostic use the 22 functions of radial index 2 (zero-based), orthogonalized as a group. The uniform open-chain orbitals have coefficients $\sqrt{2/23}\sin(\pi j k/23)$ for $j,k=1,\ldots,22$. They follow by substituting the sine into the nearest-neighbor difference equation with zero endpoints. Use all nine products from $k=9,10,11$ to $k=12,13,14$ and their 81 pairings across fragments. Keep phases and site order fixed. These are illustrative one-electron couplings in a prescribed subspace. They have no spin factor and make no assignment of a physical excited state.

In the [39-cross run](experiments/observations/sign88-probes.json) the absolute error estimate for **any** such normalized product pairing inside the larger space was $8.93\times10^{-7}$ inverse centimetres. The largest observed difference across all 81 was about $1.29\times10^{-9}$ inverse centimetres. For the 80 direct magnitudes above $10^{-6}$ inverse centimetres, the original product gave three sign errors. The corrected result gave zero. Pairing the $9\to14$ product with itself gave +0.004353955 directly, −0.000181418 with the uncorrected product and +0.004353955 through the stored full-basis API. The [13-cross comparison](experiments/observations/slim88-probes.json) also got those 80 signs right, but its uniform error bound is too large to guarantee this threshold.

This check reuses the block on which the correction was built. It tests representation accuracy on that block, without independent predictions of states or rates. The absolute scale is very small. A relative statement for one coupling does not follow from a relative table bound. No directed-rounding certificate is claimed.

## 5. Use the saved representation

Run the [reproduction commands](experiments/README.md) first. For symmetric real matrices in the full orthonormal monomer basis, evaluate

~~~python
import numpy as np
from deltak.local import corrected_coupling

pair = np.load("runs/beta80.npy", mmap_mode="r", allow_pickle=False)
with np.load("runs/sign88.npz", allow_pickle=False) as f:
    frame, factors = f["frame"], f["delta"]

def centered_interaction(density_a, density_b):
    return corrected_coupling(pair, frame, factors, density_a, density_b)
~~~

For neutral matrices this returns a bare intermolecular Coulomb coupling in hartree. Non-neutral inputs require the omitted one-body terms to recover the uncentered interaction. Keep the basis, phase, geometry, translation and fragment order fixed. Do not use this file for a rotated molecule or a different separation.

[Correction code](deltak/local.py) · [Small independent dense tests](tests/test_local.py) · [Reproduction](experiments/README.md) · [Conditional scope](NETWORK.md)
