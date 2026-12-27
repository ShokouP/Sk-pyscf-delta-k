# What a small integral-table error can miss in neutral excitation transfer

27 December 2026 · Electronic structure and tensor representations · [Reproduction script](experiments/neutral.py)

**Status.** The asymptotic statements below are proved for the specified finite Gaussian model. The [formaldehyde comparison](experiments/observations/neutral.json) is a finite numerical test against direct four-center integrals. [Error estimates for neutral probes](NEUTRAL.md) address this observable explicitly. The direct transition-density integral and the point-dipole formula are established models. The question here concerns the error of a particular one-product approximation when applied to this observable.

## N1. The observable and its normalization

Fix two uncoupled, identically oriented copies of a real closed-shell monomer. Translate the second by $R e$, with $\|e\|=1$ and $R$ in bohr. Each copy has the same complete, internally orthonormal spatial basis of size $n$. There is no interfragment orthogonalization. For a real transition number density $\rho$, the quantity of interest in Hartree is

$$
J(R)=\iint\frac{\rho(x)\rho(y)}{|Re+y-x|}\,dx\,dy=d^\top M(R)d,\qquad
M_{ij,kl}=(i_A j_A\mid k_B l_B).
$$

Here $x,y$ are local coordinates, and $d$ is the ordered vector of the symmetric transition-density coefficients in this basis. The second copy uses the same phase as the first. Changing only one phase flips every signed coupling. The electronic charge sign occurs twice. There is no energy factor $1/2$ for the single interaction between distinct fragments. The unit conversion to $\mathrm{cm}^{-1}$ divides the corresponding energy by $hc$. No excitation splitting, transfer rate, dimer spectrum, environment response, exchange coupling or experimental accuracy is inferred. See [Ringström et al., *Chem. Soc. Rev.* (2026), Eqs. (4)–(7)](https://doi.org/10.1039/D6CS00157B) and [*Chem. Rev.* 119 (2019), Eq. (48) and the following point-dipole approximation](https://doi.org/10.1021/acs.chemrev.9b00135).

For a restricted singlet TDA root, PySCF returns $Y=0$ and $2\|X\|_F^2=1$. Write $C_o,C_v$ for the occupied and virtual coefficient matrices. In the atomic orbital (AO) basis use

$$
U=C_o X C_v^\top,\qquad D=U+U^\top,\qquad
\rho(x)=\sum_{pq}D_{pq}\chi_p(x)\chi_q(x).
$$

This is the symmetric part of the spin sum $2U$. It gives the same contraction with any symmetric AO matrix. The overlap $S$ satisfies $\langle D,S\rangle_F=0$ since $C_o^\top S C_v=0$. In the monomer molecular orbital (MO) basis, $d$ has blocks $X,X^\top$ off the occupied/virtual diagonal and zeros elsewhere, hence $\|d\|=1$. Symmetry in both pairs gives

$$
J=4\sum_{ia,jb} X_{ia} X_{jb}(i_A a_A\mid j_B b_B),\qquad
\mu=\int x\,\rho(x)\,dx,\qquad f=\tfrac23\omega\|\mu\|^2.
$$

Here $\omega$ is the monomer excitation energy in Hartree and $\mu$ is in atomic units. Neutrality makes $\mu$ origin independent. The script compares the AO contraction with the full MO contraction and the occupied-virtual formula. It also compares $\mu,f$ with PySCF's length-gauge routines. These are consistency checks using the same amplitudes and integrals. The [PySCF restricted source](https://pyscf.org/_modules/pyscf/tdscf/rhf.html) gives the conventions in `TDA.kernel`, `_contract_multipole`, `transition_dipole` and `oscillator_strength`. In PySCF 2.15.1 see `tdscf/rhf.py` lines 512–517, 633–668 and 1062–1063, and the RKS subclass in `tdscf/rks.py` line 34.

## N2. An observable missed by a one-product approximation

Let $u=\operatorname{vec}(I_n)$ and let the three rows of $P$ be the ordered vectors of the position matrices, with each origin at the trace of its position matrices divided by $n$. Put $p=P^\top e$. The complete MO basis and the symmetrically orthonormalized AO basis differ by an orthogonal matrix. Thus they give the same trace center and the same full Frobenius errors. In pair-table coordinates the constant model and the product implemented by `farfield.Moments.factors` are

$$
M_0=\frac{uu^\top}{R},\qquad
M_1=\frac{(u+p/R)(u-p/R)^\top}{R}.
$$

An outer product here corresponds to a Kronecker product after grouping the indices as $(ik),(jl)$. Since $u^\top d=0$ and $Pd=\mu$, these models give $J_0=0$ and $J_1=-(e^\top\mu)^2/R^3$. The product matches the full table through the linear Taylor term. It retains just one mixed term at the next order, with the wrong angular tensor for general transition pairs.

**Claim for fixed Gaussian orbitals.** For any fixed finite basis of contracted polynomial Gaussians, as $R\to\infty$,

$$
\frac{\|M-M_0\|_F}{\|M\|_F}=O(R^{-1}),\qquad
\frac{\|M-M_1\|_F}{\|M\|_F}=O(R^{-2}),\qquad
J=\frac{\|\mu\|^2-3(e^\top\mu)^2}{R^3}+O(R^{-5}).
$$

**Proof.** For two fixed orbital products $g,h$, write $z=y-x$ and $w(z)=\int g(x)h(x+z)\,dx$. Completing the square on each primitive pair bounds $|w(z)|$ by $C\exp(-c|z|^2)$ for some $C,c>0$, absorbing the polynomial and fixed shifts by reducing $c$. This also holds for finite signed sums. On $|z|\le R/2$, Taylor expansion of $1/|Re+z|$ through degree three has remainder bounded by $C'|z|^4/R^5$, since the distance along the expansion segment is at least $R/2$. Its first three terms are

$$
R^{-1}-(e^\top z)R^{-2}+
\bigl(3(e^\top z)^2-|z|^2\bigr)/(2R^3).
$$

On $|z|>R/2$ the integrals of all these polynomial terms, including degree three, are exponentially small. The same is true of the Coulomb kernel there. Keep half the Gaussian decay to extract $\exp(-c R^2/8)$. Integrate $1/|Re+z|$ over its unit singularity ball, where its integral is $2\pi$, and bound it by one on the complement with the remaining Gaussian. This justifies integration term by term to the indicated order without compact support.

The first two integrated terms for the full table are $M_0+(pu^\top-up^\top)/R^2$, so $\|M\|_F=n/R+O(R^{-2})$. This proves both relative estimates. With $g=h=\rho$, $w$ is even by interchange of the identical copies. Both odd degrees vanish. Neutrality removes the constant and both one-sided quadratics. The surviving mixed quadratic gives the displayed coefficient. For distinct transition densities the cubic term may survive, yielding a generic $O(R^{-4})$ remainder. These estimates provide no numerical cutoff distance.

For $\mu\ne0$, put $a=(e^\top\mu)^2/\|\mu\|^2$. If $a\ne1/3$, the relative error of $J_0$ equals one for sufficiently large $R$. The limiting relative error of $J_1$ is $|1-2a|/|1-3a|$. For instance, with $e=(1,3,1)/\sqrt{11}$ and a transition dipole along $x$ or $z$, the exact leading coefficient is $8\|\mu\|^2/11$ and the one-product coefficient is $-\|\mu\|^2/11$. Their signs differ and the limiting relative error is $9/8$. This is an analytic orientation example. The selected formaldehyde root's direction must be read from the run. At $a=1/2$ the two leading coefficients agree. At $a=1/3$ or $\mu=0$, the leading physical term vanishes and relative accuracy needs a separate analysis.

## N3. A correction for neutral probes

The full mixed term has angular tensor $I_3-3ee^\top$. The product already contributes $-ee^\top$. Retain its lower-order terms and replace the mixed coefficient by using

$$
M_c=M_1+R^{-3}P^\top(I_3-2ee^\top)P .
$$

The added matrix has rank at most three, so at most three extra Kronecker terms suffice. On any pair of neutral probes the result is exactly the classical point-dipole approximation. For the identical copies above and nonzero leading coefficient its relative coupling error is $O(R^{-2})$. The correction omits the one-sided quadratic terms of the full table, which would matter for charged probes. The full relative table error remains $O(R^{-2})$. For a single pair of known transitions one can contract the two dipoles directly. Near angular cancellation, for dark states or at short distances, check the four-center contraction or estimate higher multipoles before accepting a relative tolerance.

The ATG correlation test on the full table uses the identity direction $uu^\top/n$. Its overlap with $dd^\top$ is exactly zero. A conditional cost lower bound for certain networks says nothing by itself about this particular transition. Even a separately established upper bound on full Frobenius error gives only $|J-\widehat J|\le\|M-\widehat M\|_F$ for unit $d$. The product example shows why a small *relative table* error does not supply a small *relative coupling* error. This conclusion uses ordinary multipole expansion and linear algebra, independently of the network conjecture.

## N4. Fixed molecular protocol and readout

Use the following illustrative coordinates in Å from the existing formaldehyde example. They carry no structural optimization or experimental assignment.

~~~text
C   0.000  0.000   0.000
O   0.000  0.000   1.208
H   0.940  0.000  -0.588
H  -0.940  0.000  -0.588
~~~

The second molecule has the same orientation and the same monomer amplitudes. Its carbon is displaced by $R(1,3,1)/\sqrt{11}$, a parallel stack with lateral offset. Carbon separations are 8, 12, 18, 24, 40 and 60 Å. The script uses an isolated CAM-B3LYP/def2-SVP RKS reference, grid level 3, SCF tolerance $10^{-11}$ and singlet TDA tolerance $10^{-7}$. It chooses the largest $f$ among the first three roots, breaking ties by first occurrence. If $f<0.02$ it tries eight and then twelve roots by the same rule, stopping on failure. No dimer solution is used. The four-center reference is the unscreened kernel `int2e` integrated on the $(AA|BB)$ shell slice, with numerical quadrature and iterative tolerances affecting the monomer state. Exactness refers to the chosen finite-basis integral expression, subject to floating-point evaluation.

The script is self-contained with Python 3.10+, NumPy, SciPy, PySCF and threadpoolctl. It uses `pyscf.data.nist.BOHR`, `HARTREE2EV` and `HARTREE2WAVENUMBER`, recording all three values and the package versions. With the script at the root of an independent checkout, use a fresh output path.

~~~sh
python -B experiments/neutral.py --threads 1 --out neutral.json
~~~

The JSON records the chosen state, all attempted roots, the transition norm, charge and moments, and the angle parameter `cos2_mu_axis`. For each distance compare `four_center_cm_inverse` with `coupling_cm_inverse` for `monopole`, `dipole_product` and `corrected_product`. The last model has the point-dipole coupling on the neutral probe. Each entry reports its own full-table error `full_relative_F` in the complete orthonormal basis. Compare `R3_J_au` to $\|\mu\|^2(1-3a)$. A reference coupling of magnitude at most $10^{-12}$ Hartree produces a null relative error field. This reporting threshold is a numerical convention.
