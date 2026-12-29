# A rotation diagnostic for a harmonic kinetic isotope effect

29 December 2026 · Projected molecular Hessians and conventional transition-state theory

Consider the ratio $k_{\rm H}/k_{\rm D}$ for attack of $\mathrm{F^-}$ on $\mathrm{CH_3Cl}$ versus $\mathrm{CD_3Cl}$. Two common calculations use the translation, rotation and vibration factors explicitly, or eliminate the masses and inertias with the Teller–Redlich product rule. A finite angular grid can break continuous rotational invariance. For frequencies projected at each isotope mass, the two calculations can then disagree even with a perfectly shared Cartesian Hessian.

For species $s$ let $\rho_s$ be the small determinant in (6) below. Denote the separate methyl chloride reactant by $R$ and the six-atom transition structure by $\ddagger$. The diagnostic is

$$
\boxed{\displaystyle
\log K_{\rm direct}(T)-\log K_{\rm reduced}(T)
=\tfrac12\left(\log|\rho_\ddagger|-\log|\rho_R|\right).}
\tag{1}
$$

The right side is independent of temperature for fixed geometries and Hessians. It requires at most a six-dimensional determinant after solving against the reference internal block. For these two geometries at exact $C_{3v}$ symmetry, one scalar per species suffices. Equation (1) compares two calculations on the same finite-grid data. It supplies no experimental rate or guarantee that the grid represents the continuum potential accurately.

## 1. Model and the two rate ratios

Use separated ideal-gas reactants, a conventional transition state, classical translation and rigid rotation, and quantum harmonic oscillators for stable modes. Assume a common transmission factor, standard state, electronic degeneracy and path multiplicity for the two isotopologues. The rotational symmetry numbers agree within each H/D pair when all three hydrogens are replaced together. The unchanged fluoride ion cancels. There is no tunneling correction, entrance-complex pre-equilibrium, recrossing model or frequency rescaling here.

Each species has its own fixed geometry and mass-independent Born–Oppenheimer energy and Cartesian Hessian. Within a species the H and D calculations differ only in masses and the resulting projections. Electronic barrier factors then cancel between isotopologues. A stationary reactant and a first-order saddle are physical prerequisites for the rate model. The algebra also compares formally projected spectra at other geometries if the required signs hold.

For a nonlinear species with isotope label $a\in\{\mathrm H,\mathrm D\}$, write $\mathcal M_a$ for its total mass and $\mathcal I_a$ for the $3\times3$ inertia tensor about its own mass center. Let $\lambda_{ai}$ be the eigenvalues of the internal mass-weighted Hessian, $\omega_{ai}=\sqrt{|\lambda_{ai}|}$ and $x_{ai}=\hbar\omega_{ai}/(k_{\rm B} T)$. A wavenumber $\bar\nu$ instead gives $x=hc\bar\nu/(k_{\rm B}T)$ in consistent units. Frequencies and eigenvalues are counted with multiplicity. Require for **both** masses

| Species | Atoms | Positive internal eigenvalues | Negative internal eigenvalues | Zero internal eigenvalues |
|---|---:|---:|---:|---:|
| Methyl chloride | 5 | 9 | 0 | 0 |
| Transition structure | 6 | 11 | 1 | 0 |

Set

$$
\begin{aligned}
\tau_s&=\left(\frac{\mathcal M_{\rm H}}{\mathcal M_{\rm D}}\right)^{3/2}
\sqrt{\frac{\det\mathcal I_{\rm H}}{\det\mathcal I_{\rm D}}},\qquad
\mu_s=\prod_{j\in s}\left(\frac{m_{{\rm D}j}}{m_{{\rm H}j}}\right)^{3/2},\\
q(x)&=\frac{1}{2\sinh(x/2)},\qquad f(x)=xq(x),\\
V_s&=\frac{\prod_{i\mid\lambda_{{\rm H}i}>0}q(x_{{\rm H}i})}
{\prod_{i\mid\lambda_{{\rm D}i}>0}q(x_{{\rm D}i})},\qquad
P_s=\frac{\prod_{i\mid\lambda_{{\rm H}i}>0}f(x_{{\rm H}i})}
{\prod_{i\mid\lambda_{{\rm D}i}>0}f(x_{{\rm D}i})}.
\end{aligned}
$$

Here $s$ is understood on the right. No assignment of H modes to D modes is needed. The oscillator $q$ includes the zero-point factor, which must enter only once. Write $b_\ddagger=\omega_{{\rm H},-}/\omega_{{\rm D},-}$ for the ratio of magnitudes of the two imaginary frequencies and $b_R=1$. The two expressions of interest are

$$
K_{\rm direct}=\frac{\tau_\ddagger V_\ddagger}{\tau_R V_R},\qquad
K_{\rm reduced}=b_\ddagger\frac{P_\ddagger}{P_R}.
\tag{2}
$$

The unstable mode is excluded from both oscillator products. Its magnitude occurs explicitly once in the reduced expression. The rigid-rotor factors follow from the classical partition function proportional to $\mathcal M^{3/2}\sqrt{\det\mathcal I}/\sigma$ at fixed temperature and volume. For historical derivations see [Bigeleisen and Mayer, J. Chem. Phys. **15**, 261 (1947), partition functions and product-rule footnote](https://web.gps.caltech.edu/classes/ge140a/Stable_Isotope_W19/Readings_files/Bigeleissen%26Mayer1947.pdf#page=3), [Bigeleisen, J. Chem. Phys. **17**, 675 (1949), Eqs. (4)–(7)](https://web.gps.caltech.edu/classes/ge140a/Stable_Isotope_W19/Problem_Sets_files/Biegeleison1949KIE.pdf#page=3), and [*Validity of some approximation procedures used in the theoretical calculation of isotope effects*, Pure Appl. Chem. **8**, 225 (1964), Eqs. (1)–(2)](https://doi.org/10.1351/pac196408030225). The algebra below isolates the extra term when the rigid rotation columns have not vanished.

## 2. The mass determinant and the moving slice

Work on either species separately. Use $K$ for its real symmetric Cartesian force-constant matrix and $M_a$ for the diagonal matrix of atomic masses, each repeated three times. Assume exact translational zero modes. Let $B_a$ have orthonormal columns spanning the internal space perpendicular to $M_a^{1/2}$ times all Cartesian infinitesimal translations and rotations. Define

$$
F_a=B_a^\top M_a^{-1/2} K M_a^{-1/2}B_a,\qquad
F=F_{\rm H},\qquad H=M_{\rm H}^{-1/2}K M_{\rm H}^{-1/2}.
$$

Take $R_0$ with three orthonormal H-mass rotation columns about the H mass center, perpendicular to the H translations. In the translation-free basis $[B_{\rm H},R_0]$ write $H$ as $\left[\begin{smallmatrix}F&C\\ C^\top&D\end{smallmatrix}\right]$. The letter $D$ without a mass subscript denotes the rotation block. Form

$$
S=M_{\rm H}^{1/2}M_{\rm D}^{-1/2},\qquad
U=B_{\rm H}^\top S B_{\rm D},\quad W=R_0^\top S B_{\rm D},\quad
Z=WU^{-1}.
\tag{3}
$$

**Mass determinant.** Let $X$ contain the six Cartesian rigid vector fields with the same origin for both mass choices. Put $G_a=X^\top M_a X$ and $Q_a=M_a^{1/2}X G_a^{-1/2}$. Then $[B_a,Q_a]$ is orthogonal. The matrix $[B_{\rm H},Q_{\rm H}]^\top S[B_{\rm D},Q_{\rm D}]$ is block lower triangular with diagonal blocks $U$ and $G_{\rm H}^{1/2}G_{\rm D}^{-1/2}$. The upper right block vanishes because $S M_{\rm D}^{1/2}X=M_{\rm H}^{1/2}X$. Thus $U$ is invertible. Changing the rotation origin adds translation columns to rotation columns, a determinant-one basis change. Taking the origin at each mass center to evaluate $G_a$ gives $\det G_a=\mathcal M_a^3\det\mathcal I_a$. Consequently

$$
|\det U|=|\det S|\sqrt{\frac{\det G_{\rm D}}{\det G_{\rm H}}}
=\frac{1}{\mu_s\tau_s}.
\tag{4}
$$

**Slice determinant.** The H translation components of $SB_{\rm D}$ are killed by $H$. Its remaining components are $U,W$. Substitution gives

$$
F_{\rm D}=U^\top(F+\Delta)U,\qquad
\Delta=CZ+Z^\top C^\top+Z^\top D Z .
\tag{5}
$$

The correction is confined to the span of $C$ and $Z^\top$, of dimension at most six. Set

$$
L=[C,\ Z^\top],\qquad
J=\begin{bmatrix}0&I_3\\ I_3&D\end{bmatrix},\qquad
\boxed{\displaystyle
\rho_s=\frac{\det(F+\Delta)}{\det F}
=\det\!\left(I_6+J L^\top F^{-1}L\right).}
\tag{6}
$$

Indeed $\Delta=LJL^\top$ and $\det(I+AB)=\det(I+BA)$ by taking the two Schur complements of $\left[\begin{smallmatrix}I&A\\-B&I\end{smallmatrix}\right]$. An invertible $F$ suffices even at a saddle. The variable $Z$ can be formed by solving $U^\top Z^\top=W^\top$. Solve $F Y=L$ for the last factor rather than forming a numerical inverse.

If translations also fail numerically, replace $R_0$ by all six H rigid columns $Q_{\rm H}$ and redefine $C,D,W,Z$ accordingly. Equations (4)–(6) then hold with six rigid rows and a determinant of order twelve. This checks a more general algebraic identity. It does not restore a physical translation symmetry.

## 3. Corrected frequency product and rate identity

For either species include **all** internal eigenvalues, using the magnitude of the imaginary frequency as well. Equations (4)–(6) imply

$$
\Pi_s=\frac{\prod_i\omega_{{\rm H}i}}{\prod_i\omega_{{\rm D}i}}
=\sqrt{\frac{|\det F_{\rm H}|}{|\det F_{\rm D}|}}
=\frac{\mu_s\tau_s}{\sqrt{|\rho_s|}} .
\tag{7}
$$

At a stationary point of a continuously translation- and rotation-invariant potential, $C=D=0$ and (7) gives the ordinary Teller–Redlich product rule. See [O. Redlich, Z. Phys. Chem. B **28**, 371–382 (1935)](https://doi.org/10.1515/zpch-1935-2834). The determinant proof here also applies when the point group is discrete, the isotopic slice moves and the rotation columns are nonzero. In a nonstationary calculation, even an exactly rotation-invariant energy can have nonzero rotation columns. [The companion isotope note, Section 4](isotopes.md#4-what-a-zero-rotation-approximation-costs) gives the gradient and torque identity.

By definition $P_s=(\Pi_s/b_s)V_s$. Substitution yields

$$
\tau_s V_s=b_s P_s\frac{\sqrt{|\rho_s|}}{\mu_s}.
$$

The three changed atoms are identical on the two sides of the activated-complex ratio, so $\mu_\ddagger=\mu_R$. Taking the ratio proves (1). For the stated inertia counts $\rho_s>0$, since $\det F_{\rm D}$ and $\det F_{\rm H}$ have the same sign. A negative value signals a failure of the sign or input assumptions. A positive value alone cannot rule out two spurious negative modes.

The two rates can agree when $\rho_\ddagger=\rho_R\ne1$. Even $\rho_s=1$ may result from cancellation or a vanishing $W$. Neither test proves that rotations are null modes. Conversely a nonzero residual can reflect geometry or projection errors as well as angular quadrature. It cannot by itself identify the source of broken rotational invariance.

## 4. A scalar test for the two $C_{3v}$ structures

Suppose the computations actually preserve $C_{3v}$, with three equivalent off-axis hydrogens and two or three on-axis atoms. Both mass assignments preserve this same group. The Cartesian displacement character on $(1,2C_3,3\sigma_v)$ is $(3N,0,N-2)$, since the mirror fixes every axial atom and one hydrogen. Subtracting the rigid character $(6,0,0)$ leaves $(N-2)(A_1+E)$. Thus the reactant has $3A_1+3E$ and the transition structure $4A_1+4E$. The unique negative mode must belong to $A_1$ since an $E$ eigenvalue has multiplicity two.

Rotation about the symmetry axis belongs to $A_2$. It has no coupling to either slice. The only contributing rotations form an $E$ pair. In aligned representation rows on the H internal space, write the corresponding parts of the matrices in (3)–(5) as

$$
F_E=A\otimes I_2,\qquad C_E=c\otimes I_2,\qquad
Z_E=z^\top\otimes I_2,\qquad D_E=d I_2 .
$$

The real symmetric matrix $A$ is of order three for the reactant and four at the saddle. Both $E$ multiplicity matrices must be positive definite for the stated sign counts. Define

$$
u=z^\top A^{-1}c,\qquad v=z^\top A^{-1}z,\qquad
w=c^\top A^{-1}c.
$$

One copy of the two-dimensional determinant in (6) gives

$$
\chi_s=
\det\begin{bmatrix}1+u&v\\ w+du&1+u+dv\end{bmatrix}
=(1+u)^2+v(d-w),\qquad \rho_s=\chi_s^2 .
\tag{8}
$$

This follows by applying (6) to $A+c z^\top+z c^\top+d z z^\top$ and using the identical second representation row. Positivity of both $E$ blocks gives $\chi_s>0$ by congruence. Thus

$$
\frac{K_{\rm direct}}{K_{\rm reduced}}=\frac{\chi_\ddagger}{\chi_R}.
$$

The term $d-w$ is the scalar Schur complement of the internal $E$ matrix in the enlarged rotation block. The term $u$ retains information about the correlation between the rotation response and the changing slice. Bounding the pure rotation curvature $d$ alone can miss a term linear in $c$.

Equation (8) avoids a solve against the unstable mode. For less symmetric data the unrestricted identity (6) is preferable. Even if the grid breaks the point group, an exactly axial geometry with equal equatorial ratios has $w_z=0$ by the mass geometry. In this case the $z$ row of $Z$ vanishes, so the other two rigid rows alone give a determinant of order four. Indeed the H rotation force field about $z$ is a scalar multiple of the D rotation force field, since axial atoms do not move and both mass centers are on the axis.

**A bound with a resolved gap.** Let $\delta=\|F^{-1}\Delta\|_2<1$ and $r=\operatorname{rank}\Delta\le6$. Then

$$
|\log|\rho_s||\le -r\log(1-\delta).
\tag{9}
$$

There are at most $r$ nonzero eigenvalues of $F^{-1}\Delta$ counted with algebraic multiplicity, and each factor $|1+\lambda|$ lies in $[1-\delta,1+\delta]$. This proves (9). Moreover $F+t\Delta$ stays invertible for $0\le t\le1$, so its inertia cannot change. A sufficient bound for $\delta$ is $(2\|C\|_2\|Z\|_2+\|D\|_2\|Z\|_2^2)/\min_i|\lambda_i(F)|$. If (8) applies, the corresponding calculation may be restricted to the positive $E$ block. Failure of the smallness test does not invalidate the determinant identity.

## 5. Soft modes and uncertainty in the rate ratio

**Check signs before evaluating a rate.** For each of the four projected matrices let $\widehat\lambda_i$ be its computed ordered eigenvalues. Suppose a verified operator error bound gives $|\lambda_i-\widehat\lambda_i|\le\epsilon_i$ by min–max. A common bound per matrix is valid. For example, with exact fixed projectors, an error $E_K$ in the Cartesian matrix contributes at most $\|B_a^\top M_a^{-1/2}E_K M_a^{-1/2}B_a\|_2$. Uncertain geometry or masses require additional terms. For an identified positive mode require $l_i=\widehat\lambda_i-\epsilon_i>0$. For an unstable mode require $\widehat\lambda_i+\epsilon_i<0$. The count in Section 1 must then hold for both isotopes. An interval intersecting zero leaves the sign unresolved by this bound. A positive determinant ratio alone is insufficient.

In particular an almost flat *positive* mode at the transition structure belongs in the oscillator product. Dropping that mode, taking absolute values of all eigenvalues before classifying them, or flooring a soft frequency changes (2) or its derivation. If the mode can approach zero from above, no finite upper bound on its individual harmonic partition factor follows. Physical hindered-rotor treatments require a separately specified model.

**Finite error in the direct expression.** Put $a=\hbar/(k_{\rm B}T)$ and write

$$
h_T(\lambda)=\log[2\sinh(a\sqrt{\lambda}/2)],\qquad
h_T'(\lambda)=\frac{a}{4\sqrt{\lambda}}\coth(a\sqrt{\lambda}/2).
$$

This positive derivative decreases with $\lambda$. For exact mass and inertia factors, a conservative bound on the absolute error in $\log K_{\rm direct}$ is

$$
B_{\rm direct}=\sum_{\text{all positive modes of all four matrices}}
\epsilon_i\,h_T'(l_i).
\tag{10}
$$

It follows by the mean value theorem on each certified interval. A tighter finite interval results from evaluating the monotone $h_T$ at the two endpoints and using the appropriate sign in (2). For wavenumber data alone replace $a$ by $hc/(k_{\rm B}T)$ and use the variable $\lambda=\bar\nu^2$, with its interval obtained by squaring positive endpoints. Equivalently the derivative with respect to positive wavenumber is $(hc/2k_{\rm B}T)\coth(hc\bar\nu/2k_{\rm B}T)$. No independence of the H and D errors is needed.

**Finite error in the reduced expression.** For positive modes put $y=a\sqrt{\lambda}/2$. The cancellation in $f$ gives

$$
\left|\frac{d}{d\lambda}\log f(a\sqrt\lambda)\right|
=\frac{y\coth y-1}{2\lambda}\le\frac{a^2}{24}.
$$

For the lower inequality $y\cosh y-\sinh y\ge0$ by differentiation. For the upper one, $(1+y^2/3)\sinh y-y\cosh y$ starts at zero and has nonnegative derivative $y(y\cosh y-\sinh y)/3$. Thus an absolute error bound in $\log K_{\rm reduced}$ is

$$
B_{\rm reduced}=\frac{a^2}{24}\sum_{\text{positive}}\epsilon_i+
\frac12\sum_{\text{two unstable modes}}
\frac{\epsilon_i}{|\widehat\lambda_i|-\epsilon_i}.
\tag{11}
$$

The imaginary-frequency term is the logarithmic derivative of the magnitude ratio. For the direct formula it is absent once the unstable directions have been correctly classified. Conversely $h_T'(\lambda)\sim1/(2\lambda)$ as a positive curvature approaches zero, while the reduced positive-mode derivative remains bounded. A stable reduced value can therefore coexist with a poorly resolved direct rate and a large determinant correction.

For either estimator, a log error bound $B$ puts the true ratio between the computed ratio times $e^{-B}$ and times $e^B$. If applying (1) to a reduced estimate, include the uncertainty of the correction too. One option without differentiating the small determinant is to use (7). With exact mass factors, each species' $\tfrac12\log|\rho_s|$ has absolute error at most

$$
\frac12\sum_{a\in\{\mathrm H,\mathrm D\},\,i}
\frac{\epsilon_{ai}}{|\widehat\lambda_{ai}|-\epsilon_{ai}}
$$

over **all** its modes, assuming the same sign separation. Directly using (10) avoids double counting correlated frequency errors. None of these partition-factor bounds accounts for changing the transition structure, tunneling, anharmonicity or a different kinetic mechanism.

## 6. A reproducible comparison on one Hessian per species

1. At each geometry retain the Cartesian Hessian used for **both** isotope masses. Record translation leakage and whether any rotation projection or sum-rule correction has already been applied. Enforcing zero rotation columns at the H mass before reweighting can set the diagnostic to zero by construction.
2. Build the two mass-specific internal bases, total masses and inertia tensors. Verify the signs and record the smallest positive curvature for each matrix. Use one unit convention for all frequencies. Evaluate the ratios in logarithms, with $\log q(x)=-x/2-\log(1-e^{-x})$ and a cancellation-safe evaluation of $1-e^{-x}$.
3. For each species calculate the frequency residual $r_s=\log\Pi_s-\log\mu_s-\log\tau_s$ from the projected eigenvalues. Independently evaluate (6) using the full rotation columns and a signed log determinant. A nonsingular consistent calculation gives $r_s+\tfrac12\log|\rho_s|=0$. Comparing (6) with (8) also tests the use of exact $C_{3v}$ block structure.
4. At each chosen temperature calculate $\log K_{\rm direct}-\log K_{\rm reduced}$ from (2). Its expected value is $r_R-r_\ddagger$ and is also the right side of (1). A temperature trend with the same spectra indicates a mismatch in the formulas, input conventions or numerical evaluation. The check with $r_R-r_\ddagger$ alone is algebraically dependent on the frequency products. The small determinant uses additional matrix information.
5. Report the two species residuals separately, together with the rate difference and any error budgets. A small difference of large residuals can mask substantial rotation effects. If only the two projected matrices have been saved, (7) still gives the scalar residual. It cannot reconstruct the missing rotation columns or independently validate their origin.

Equations (1), (5)–(11) are finite-dimensional calculations within the specified model. The conventional product rule and isotope rate formulas have the sources indicated above. The diagnostic tests the consistency of a projection and a partition-function calculation. It does not establish experimental agreement or distinguish all possible sources of a numerical discrepancy.
