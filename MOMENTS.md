# High Cartesian moments for neutral transition couplings

27 December 2026 · Electronic structure and tensor representations · [Implementation](deltak/high_moments.py) · [Absolute remainder and Gaussian tails](NEUTRAL.md)

**Scope and status.** For a fixed finite Gaussian monomer, compute the angular Coulomb coefficients of a signed transition density and radial pair moments of a positive majorant. Two copies have identical orientation, transition and phase. There is no dimer calculation or four-center integral. The formulas below are exact in real arithmetic. The analytic tests below and the formaldehyde monomer comparison in H6 have run. Only the validation step needs a dimer integral.

## H1. Interface

The module ships with `deltak.neutral`. Construct one object per transition after determining the common local origin. The matrices `pos` and `signed` are in the original real spherical AO order and already include the chosen spin factors. For $\phi=C^\top\chi$ with $C^\top S C=I$ and symmetric transition $D$ in orthonormal coordinates, use `pos` equal to $C|D|C^\top$ and `signed` equal to $CDC^\top$. Here $|D|$ replaces each eigenvalue by its absolute value. These inputs give the densities $\theta=\chi^\top C|D|C^\top\chi\ge|\rho|$ and $\rho=\chi^\top CDC^\top\chi$. Use the centroid of $\theta$ from [B1](NEUTRAL.md) in bohr. For a zero transition one can return zero without forming a centroid.

~~~python
from deltak.high_moments import HighMoments
from math import fsum

high = HighMoments(mol, pos, signed, center, degree=12)
coeff = high.coefficients(axis)
m = 10
value_Eh = fsum(coeff[n] / R_bohr**(n + 1) for n in range(0, m, 2))
W_m = high.W[m]
A_m = high.A[m]
diagnostics = high.checks
~~~

Use `from high_moments import HighMoments` for a standalone module on the Python import path. The inputs require NumPy and PySCF, with a nonperiodic all-electron `gto.M` in spherical mode. The maximum degree $d$ is even from 4 through 16, default 12. This cap limits work for the small-molecule implementation. The direction is a finite nonzero real three-vector normalized internally. Reuse `high` over directions and distances.

| Output | Meaning |
|---|---|
| `high.pos_raw`, `high.signed_raw` | Keys $(i,j,k)$ for all $i+j+k\le d$. Values are local moments of $\theta$ and $\rho$, respectively. |
| `high.pos_pair`, `high.signed_pair` | Same keys for moments of $x-y$ under the two product measures. |
| `high.A[n]`, `high.W[n]` | Even orders $0,2,\ldots,d$ for single and paired radial moments of the positive measure. |
| `high.coefficients(axis)[n]` | Even orders $0,2,\ldots,d$ for the coefficient $C_n(e)$ multiplying $R^{-n-1}$ with $R$ in bohr. |
| `high.checks` | Maximum absolute and scaled discrepancies in the mandatory constructor checks. Direction checks run on each coefficient call and raise on failure. |

The integer $m$ in the example denotes the **first omitted even degree**. With $m=10$ the finite expansion includes $C_8$ and the radial bound can use $W_{10}$. To retain $C_{12}$ and also compute $W_{14}$ choose $d\ge14$. The exact neutral model has $C_0=0$. The module preserves the supplied signed charge, so the returned $C_0$ is its computed square. No normalization or neutrality projection is applied. Symmetric input matrices are averaged with their transpose after checking numerical symmetry.

## H2. Gaussian one-body reduction

Let $\alpha,\beta>0$ be primitive exponents at local centers $A,B$ measured from the supplied origin. Completing the square gives

$$
g=\alpha+\beta,\qquad P=\frac{\alpha A+\beta B}{g},\qquad
e^{-\alpha|x-A|^2-\beta|x-B|^2}
=e^{-\alpha\beta|A-B|^2/g}e^{-g|x-P|^2}.
$$

Integration of a polynomial against this product is its expectation under a normal distribution with independent components, mean $P$ and coordinate variance $v=1/(2g)$, multiplied by $(\pi/g)^{3/2}e^{-\alpha\beta|A-B|^2/g}$. In a single coordinate define

$$
T_{ijk}=\mathbb{E}[(X-A)^i(X-B)^j X^k].
$$

The Gaussian integration-by-parts identity $\mathbb E[(X-P)F(X)]=v\mathbb E[F'(X)]$ follows by differentiating its density, with vanishing boundary terms. Thus $T_{000}=1$, $T_{001}=P$ and $T_{00,k+1}=P T_{00k}+kv T_{00,k-1}$ for $k\ge1$. For the polynomial factors,

$$
T_{i+1,j,k}=(P-A)T_{ijk}
+v(iT_{i-1,j,k}+jT_{i,j-1,k}+kT_{i,j,k-1}).
$$

Raising $j$ instead replaces $P-A$ by $P-B$. Terms with zero multiplier are omitted. In `_normal_table` the three coordinates and all primitive pairs in a shell pair share these recurrences. Multiply the factors for the three coordinates once each. Apply the three-dimensional overlap scale once per primitive pair.

For shell $\ell$, `mol.bas_ctr_coeff` gives coefficients on normalized radial primitives. Multiplication by `gto.gto_norm` restores coefficients on $u^\ell e^{-\alpha u^2}$. The remaining angular transformation is `gto.cart2sph(ell, normalized=None)` because the underlying Cartesian monomials have no angular normalization. In particular the $s,p$ factors here are $1/\sqrt{4\pi}$ and $\sqrt{3/(4\pi)}$. The convention `normalized="sp"` would miss them in this calculation. Cartesian powers run in descending $x$ degree and then descending $y$ degree. The Kronecker product of the radial and angular maps takes shell AO coefficients to the primitive-by-Cartesian layout. Sandwich each density block between the two maps. Symmetry permits evaluating one triangle of shell pairs and doubling only off-diagonal shell pairs. Both densities use the same primitive integrals.

Source conventions were checked in PySCF 2.15.1, `gto/mole.py` functions `gto_norm`, `cart2sph`, `cart_labels` and `Mole.bas_ctr_coeff`, and `gto/moleintor.py` for the moment operator dimensions. No custom modification of PySCF is required.

## H3. Pair polynomials

For $\sigma=\theta$ or $\rho$ define $M_a=\int x^a\sigma(x)\,dx$ for a three-index $a$. Cartesian binomial expansion and separation of the two integrals give

$$
D_a=\iint (x-y)^a\sigma(x)\sigma(y)\,dx\,dy
=\sum_{b\le a}(-1)^{|b|}\binom{a}{b}M_bM_{a-b}.
$$

Here inequalities and binomial coefficients are componentwise, with products over coordinates. Odd total degrees cancel exactly by exchange. At even degree the terms indexed by $b$ and $a-b$ coincide. `_pair` counts each distinct pair twice and each central term once. For the positive density,

$$
A_{2j}=\sum_{|a|=j}\binom{j}{a}M_{2a},\qquad
W_{2j}=\sum_{|a|=j}\binom{j}{a}D_{2a}
=\iint |x-y|^{2j}\theta(x)\theta(y)\,dx\,dy.
$$

In these two sums $\binom{j}{a}=j!/(a_1!a_2!a_3!)$. For the signed density, let $h_n(z)=|z|^nP_n(e^\top z/|z|)$ be the homogeneous Legendre polynomial. Starting with $h_0=1$ and $h_1=e^\top z$, the Legendre recurrence gives

$$
n h_n=(2n-1)(e^\top z)h_{n-1}-(n-1)|z|^2 h_{n-2},\qquad
C_n(e)=\sum_{|a|=n}[z^a]h_n(z)\,D_a .
$$

The formula is polynomial at $z=0$ by continuation. `_harmonics` carries two consecutive homogeneous coefficient tables and contracts each even degree. In particular $C_n=\iint h_n(x-y)\rho(x)\rho(y)\,dx\,dy$. Pair results are independent of the common origin in exact arithmetic. Direction changes do not require rebuilding any Gaussian integral.

For $d=12$ there are $\binom{d+3}{3}=455$ one-body monomials. The number of ordered binomial summands through degree $d$ before using symmetry is $\binom{d+6}{6}$ by counting nonnegative six-indices. The implementation processes shell pairs sequentially and chunks the monomial contractions. The native fourth-order checks allocate 81 AO matrices, an important size limitation for large molecules.

## H4. Absolute-error interface

The finite coefficients do not imply convergence of an infinite multipole series on Gaussian support. For a first omitted even degree $m$ and a split radius $0<s<R$, the even Legendre remainder in $|x-y|\le s$ is bounded in absolute integral by

$$
\frac{W_m}{R^{m+1}(1-s^2/R^2)}.
$$

Indeed, symmetrize under exchange to remove odd terms, use $|P_j|\le1$, and bound the resulting geometric series under $\theta(x)\theta(y)$. An outer-region estimate is still essential. For instance [B4, Eq. (7)](NEUTRAL.md) supplies $2^{m+1}V B_m(s/2)/R^m$ or the same expression with a valid upper bound on $B_m$. This module supplies neither the exterior tail nor a stopping rule. Large moments can make a higher order worse at a fixed distance.

## H5. Verification plan and limitations

Construction compares every Cartesian component of both one-body moment sets through order four with `int1e_ovlp`, `int1e_r`, `int1e_rr`, `int1e_rrr` and `int1e_rrrr`, and both radial fourth moments with `int1e_r4`. It checks $W_2,W_4$ against direct contractions, retaining the first-moment terms for an arbitrary origin. Each call to `coefficients` checks $C_2,C_4$ against the low-order PySCF tensors using [B2](NEUTRAL.md) with the extra one-sided terms for a possibly nonzero charge. A discrepancy above $2\times10^{-9}$ times one plus the sum of the absolute reference contributions raises an error. The stored diagnostics are intended for numerical interpretation, without directed rounding.

The test named `test_high_gaussian_moments` in [test_layouts.py](tests/test_layouts.py) checks both identities through degree 16.

1. Take $\theta$ to be the square of one normalized primitive $s$ orbital of exponent $\alpha$, centered at the supplied origin. Each coordinate has variance $1/(4\alpha)$ and the difference has twice this variance. Radial Gaussian integration gives $A_{2j}=(2j+1)!!/(4\alpha)^j$ and $W_{2j}=(2j+1)!!/(2\alpha)^j$.
2. Take two normalized primitive $s$ orbitals of equal exponent at $A,B$ and set the signed AO diagonal to $(1,-1)$ and the positive diagonal to $(1,1)$. For $j\ge1$ one has $C_{2j}=-2h_{2j}(A-B)$. Indeed the mean of a harmonic polynomial under an isotropic Gaussian equals its value at the Gaussian center by spherical averaging. The Legendre equation gives $\Delta h_n=0$. The two same-center terms therefore vanish for positive degrees and the two opposite cross terms have identical negative signs. This example tests the angular recurrence even if the two AOs overlap.

The constructor expects a valid positive majorant from the caller. It checks symmetry and rejects negative computed radial moments, which alone cannot establish the majorization property. Finite precision may lose small angular coefficients through cancellation, especially for diffuse functions, displaced origins, or directions close to a zero. Low-order agreement cannot certify orders above four. High-order results and signs near zero require additional numerical error control.

## H6. High-order intervals and observed limits

Run from a checkout with the package installed. The program refuses to overwrite its output.

~~~sh
python experiments/neutral.py --degree 16 --threads 1 --out runs/neutral-high.json
~~~

For each first omitted even degree $m=6,8,\ldots,d$ and each trial split $0<s<R$, the integrated [neutral coupling code](deltak/neutral.py) uses

$$
 E_m(s)=\sum_{j=m,m+2,\ldots,d-2} W_j/R^{j+1}
 +\frac{W_d}{R^{d+1}(1-s^2/R^2)}
 +2^{m+1}V B_m(s/2)/R^m.
$$

This follows by expanding the even series on the inner region through $d-2$, bounding its geometric tail and using [B4](NEUTRAL.md) outside. Minimize on the finite grid, then intersect with the lower-order intervals. A nonempty intersection and a predicted sign in real arithmetic do not certify floating-point arithmetic. The neutral calculation projects away numerical charge before forming the moments.

For the [saved CAM-B3LYP/def2-SVP formaldehyde run](experiments/observations/neutral-high.json) both directions produced positive refined intervals at sampled separations from 12 to 60 angstrom. Neither direction resolved the sign at 8 angstrom. At the magic angle and 24 angstrom the dipole contribution vanishes. The direct result is about 0.015377085 inverse centimetres and the refined interval is approximately [0.015377076, 0.015377094] in the same units.

**Strict containment held in 10 of 12 comparisons.** At 60 angstrom the direct values missed the truncation intervals by about $6.86\times10^{-19}$ and $1.42\times10^{-18}$ hartree. All 12 passed the program's separate diagnostic tolerance of $5\times10^{-14}$ hartree. That allowance is not a derived roundoff bound. No unrounded reference for these two misses is asserted. These estimates use multipole theory, independently of the conditional tensor-network exclusion.
