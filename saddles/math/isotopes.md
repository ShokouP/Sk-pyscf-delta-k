# One extra Hessian product for a family of isotope masses

29 December 2026 · Molecular vibrations, finite grids and isotope substitution

The nuclear masses affect both the normalization of a mode and the choice of internal displacement space. If a numerical energy respects translations and a finite point group, its Hessian can still act on infinitesimal rotations. Discarding those responses at one mass assignment can lose information needed for a second assignment.

Consider a fixed noncollinear geometry, a mass-independent Cartesian Hessian, exact translational zero modes and exact $D_3$ symmetry. A query gives the entire Cartesian Hessian product in one chosen direction. The target is every ordered eigenvalue of the projected, mass-weighted Hessian for each member of a prescribed mass family. Include the symmetric reference in the family.

| Geometry | Reference spectrum alone | Family including a single H changed to D | Additional products after the reference directions |
|---|---:|---:|---:|
| Planar $\mathrm{NH_3}$ | 1 | 2 | 1 |
| Symmetric $\mathrm{F{-}CH_3{-}F}$ | 2 | 3 | 1 |

These worst-case counts are exact even if the final output contains eigenvalues alone. For either row, let $r_z$ be the reference mass-weighted unit rotation about the molecular normal and $r_x$ the corresponding rotation about the first equatorial bond. **One product along $(r_z+r_x)/\sqrt2$ completes the missing information.** In Cartesian coordinates the input is multiplied by $M_0^{-1/2}$, with the same factor applied to the output. More precise weights for a noisy product appear in Section 5.

Replacing all three H together in planar ammonia needs no new product. Making the same replacement with unchanged axial atoms in the second row needs one. Changing only the central mass needs none in either row. The axial masses below are free positive parameters. No availability of particular isotopes is assumed.

## 1. What changes with mass?

The Cartesian force-constant matrix $K=\nabla_R^2 E$ is real symmetric and fixed throughout. This is the fixed-geometry, mass-independent potential model. Changes of electronic composition, geometry, electronic branch, grid orientation or mass-dependent corrections to the potential require a separate justification. Suppose $K$ kills all three uniform translations. Continuous rotational invariance is not assumed.

Write $p_i$ for the reference positions, $M_0$ for the positive reference diagonal mass matrix and $M$ for any target mass matrix. Each atomic mass occurs three times. Reference masses agree on point-group orbits. Work in the reference mass-weighted coordinates,

$$
H_0=M_0^{-1/2} K M_0^{-1/2}.
$$

Let $P$ be the orthogonal projector off the three reference mass-weighted translations. On $\mathcal C=\operatorname{ran}P$, choose column-orthonormal bases $B$ of reference internal directions and $R=[r_z,r_x,r_y]$ of reference rotations. Thus $P=BB^\top+RR^\top$. With reference center of mass $c_0$, principal axes $e_j$, and moments $I_j$,

$$
(r_j)_i=\frac{\sqrt{m_{0i}}}{\sqrt{I_j}}\,e_j\times(p_i-c_0),\qquad
I_j=\sum_i m_{0i}\|e_j\times(p_i-c_0)\|^2 .
$$

For each target mass choose any column-orthonormal basis $B_M$ perpendicular to $M^{1/2}$ times all Cartesian translations and infinitesimal rotations. Set

$$
A_M=P M_0^{1/2}M^{-1/2}B_M,\qquad
U_M=B^\top A_M,\quad W_M=R^\top A_M
=\begin{bmatrix}w_z\\ W_{xy}\end{bmatrix}.
\tag{1}
$$

The row and two-row matrices on the right depend on $M$. Since $H_0=PH_0P$,

$$
H_M=B_M^\top M^{-1/2}K M^{-1/2}B_M
= A_M^\top H_0 A_M .
\tag{2}
$$

This equality holds even if the new mass assignment breaks all the reference point-group symmetries. Group operations are used on $H_0$ before changing mass. The eigenvalues of (2) are slice curvatures in units of energy per squared mass-weighted displacement. The harmonic frequency interpretation requires the appropriate stationary potential and rigid-mode treatment. A finite-grid slice can differ from the physical vibrational quotient.

The columns of $A_M$ are independent. A combination killed by $P$ would give a Cartesian translation, already excluded by $B_M$. In fact $U_M$ is invertible. If $U_M y=0$, the Cartesian vector $M^{-1/2}B_M y$ is a combination of reference translations and rotations. The Cartesian rigid span is independent of the origin and of the mass choice, so $B_M y$ belongs to both its mass-weighted rigid span and its perpendicular space. Thus $y=0$.

## 2. Which rotations can affect another mass assignment?

For each $M$ let $\mathcal L_M=\operatorname{ran} A_M$. The orthogonal complement of this space **inside $\mathcal C$** is

$$
\mathcal L_M^\perp\cap\mathcal C
=\left\{M_0^{-1/2}\bigl(m_i\,\omega\times(p_i-c_M)\bigr)_i:
\omega\in\mathbb R^3\right\},
\qquad
c_M=\frac{\sum_i m_i p_i}{\sum_i m_i}.
\tag{3}
$$

Indeed a vector $v\in\mathcal C$ is orthogonal to $A_M$ precisely when $M^{-1/2}M_0^{1/2}v$ lies in the target mass-weighted rigid span. Hence $(M_0^{1/2}v)_i=m_i(t+\omega\times p_i)$ for some translation $t$. The zero total of these vectors imposed by $v\in\mathcal C$ forces $t=-\omega\times c_M$. This also proves the converse.

**Mass classification.** Place the central atom at zero, the equatorial atoms at equal radius $120^\circ$ apart in the $xy$ plane and any two identical axial atoms at $\pm d e_z$, $d>0$. Then $c_0=0$. Let $\rho_i=m_i/m_{0i}$.

* $w_z=0$ holds exactly when the three equatorial mass ratios are equal.
* $W_{xy}=0$ holds exactly when all noncentral mass ratios are equal.

These tests concern the entire row or pair of rows. A single in-plane rotation can remain excluded even when the pair does not. The central mass is unrestricted.

**Proof.** To test a reference rotation with angular vector $\omega$ against (3), compare the two force fields after absorbing normalization into $\omega'$. The central atom forces $\omega'\times c_M=0$, leaving

$$
\omega'\times p_i=\rho_i^{-1}\,\omega\times p_i
\quad\text{at every noncentral atom}.
\tag{4}
$$

Conversely a solution of (4) has $\omega'\times c_M=0$ on summing after multiplication by $m_i$, because $c_0=0$.

For $\omega=e_z$, the three nonparallel equatorial radii force the horizontal part of $\omega'$ to vanish and its vertical component to equal every equatorial inverse ratio. The axial sites impose no further constraint. For all in-plane $\omega$, the equatorial equations force $\omega'$ to lie in the plane. If axial atoms are present, each requires $\omega'=\rho_i^{-1}\omega$. All equatorial ratios must then agree with both axial ratios. For planar ammonia without axial atoms, suppose the equations hold for all in-plane $\omega$. The solution $\omega'$ is unique by noncollinearity and depends linearly on $\omega$. The three distinct planar covector lines $\omega\mapsto e_z\cdot(\omega\times p_i)$ are left eigenlines of this linear map with eigenvalues $\rho_i^{-1}$. A nonscalar real two-dimensional map has at most two eigenlines. Thus all three ratios agree. Conversely equal noncentral ratios satisfy (4) by scaling $\omega$. This proves both tests.

## 3. Exact product counts and what to retain

The vibration representations and the elementary inversion for repeated real irreducible representations are given in [the companion note, Sections 2–3](README.md#2-why-orientation-changes-the-count). The general principle of combining representation rows in one response is from [Bandi and Marianetti, Phys. Rev. B **107**, 174302 (2023), p. 174302-3, Eqs. (1)–(3)](https://www.chrismarianetti.org/static/publications/prb_107_174302_2023_bandi.pdf#page=3). Here the relevant representation depends on the family of target slices.

Let $k=1$ for ammonia and $k=2$ for the axial pair. In the order $(A_1,A_2,E)$ the reference internal multiplicities are $(k,k,2k)$. The rotation about $z$ supplies one $A_2$ and the two rotations about $x,y$ supply one $E$. The translation-free multiplicities are therefore $(k,k+1,2k+1)$. The full $H_0$ on $\mathcal C$ has the block form

$$
\begin{bmatrix}F&C\\ C^\top&D\end{bmatrix}
\quad\text{in }[B,R],\qquad
D=\operatorname{diag}(d_z,d_E,d_E).
\tag{5}
$$

Here $F=B^\top H_0B$ is the old internal matrix, and $C=B^\top H_0R$ has $k$ independent entries coupling the $A_2$ copies and $2k$ coupling the $E$ copies. In the latter case each coupling occurs twice in aligned representation rows.

**Counting lemma for spectra.** For a mass family $\mathcal M$ let $\mathcal S$ be the span of all $g\mathcal L_M$ over group elements $g$ and $M\in\mathcal M$. If its irreducible multiplicities are $(s_1,s_2,s_E)$, the exact number of full products needed for all the target spectra is

$$
q_{\mathcal M}=\max\{s_1,s_2,\lceil s_E/2\rceil\}.
\tag{6}
$$

For sufficiency, project the products back into $\mathcal S$ and recover the symmetric compression there by the row construction. The compression commutes with the group since $\mathcal S$ is invariant. For necessity follow any deterministic algorithm on a zero response history. If there are too few probes, the group orbit of their projections to $\mathcal S$ fails to span it. A probe supplies at most one sign copy per sign type and two $E$ copies. The orthogonal projector $J$ onto the unused invariant complement in $\mathcal S$, extended by zero outside, is a nonzero symmetric invariant matrix with the same zero responses. It cannot kill every $\mathcal L_M$ because it would then kill their group span. For some $M$,

$$
\operatorname{tr}(A_M^\top J A_M)=\|J A_M\|_F^2>0.
$$

The spectra thus differ from those of the zero matrix. This argument includes adaptive queries and also works around any fixed baseline by adding $J$ after following its responses. These matrices correspond to Cartesian Hessians $M_0^{1/2}H_0M_0^{1/2}$ satisfying the stipulated translation and group constraints.

Since the reference is included, $\mathcal S$ contains $\operatorname{ran}B$. Its additional directions are the group span of the rotational projections $R W_M$. The rotation space contains one copy each of two inequivalent irreducibles. Thus it adds the $A_2$ copy exactly if some $w_z\ne0$ and the $E$ copy exactly if some $W_{xy}\ne0$. Equations (4)–(6) prove the opening table and the following sharper classification.

| Mass family including the reference | Added representation | Minimum products |
|---|---|---:|
| All noncentral mass ratios equal within each member | None | $k$ |
| Equatorial ratios always equal, some member has a different axial ratio | $E$ | $k+1$ |
| Some member has unequal equatorial ratios | $A_2+E$ | $k+1$ |

**Reusing the old directions.** Suppose the original $k$ purely internal probes have orbits spanning the reference internal space. If the complete products were retained, their group images give $H_0B$. Symmetry under transpose then determines $F$ and $C$. Only the two scalars in $D$ remain unseen. If only the internal projections were retained, $F$ is known while $3k$ cross parameters and both scalars remain unknown. Merely knowing the reference eigenvalues need not determine $F$, and the reuse statement does not cover that situation.

One new direction suffices in either storage case. For $0<t<1$ take $v=\sqrt t\,r_z+\sqrt{1-t}\,r_x$. Obtain $y=M_0^{-1/2}K(M_0^{-1/2}v)$. With $g$ the representation of the $120^\circ$ rotation, use

$$
J_0=(I+g+g^2)/3,\qquad
H_0r_z=J_0y/\sqrt t,\qquad
H_0r_x=(I-J_0)y/\sqrt{1-t}.
\tag{7}
$$

For axes chosen so that $g r_x=-r_x/2+\sqrt3\,r_y/2$, recover $H_0r_y=(2g+I)H_0r_x/\sqrt3$. Thus (5) is complete. If only $E$ is needed, choose $v=r_x$ and omit the $z$ column. No extra direction is needed when all the target rows in (1) vanish. Conversely a nonzero missing row allows a change in its scalar in $D$ to alter a target trace without affecting any prior internal product. The minimum extra count is therefore exact.

## 4. What a zero-rotation approximation costs

Suppress $M$ on $U_M,W_M$. Define

$$
L_z=w_z^\top w_z,\qquad L_E=W_{xy}^\top W_{xy},\qquad
J_M=U^\top F U+U^\top C W+W^\top C^\top U.
$$

The exact target is

$$
H_M=J_M+d_z L_z+d_E L_E .
\tag{8}
$$

Both sensitivity matrices are positive semidefinite and are known from masses and geometry. They have ranks at most one and two. If either is nonzero and its scalar is unrestricted, the target trace can be changed without bound while keeping every old internal product fixed. Starting from a positive definite target, a sufficiently negative change creates a negative eigenvalue. Even exact reference stationarity and zero reference residuals do not exclude such a change for the finite-group model. A translation-free invariant quadratic centered at the given geometry realizes it with zero gradient there.

**Ordered intervals with known cross terms.** Suppose $F,C$ are exact and the two unknown scalars range over independent intervals $[d_j^-,d_j^+]$. For each $M$ form $H_M^-$ and $H_M^+$ by substituting both lower or both upper endpoints in (8). For eigenvalues in increasing order,

$$
\lambda_i(H_M^-)\le\lambda_i(H_M)\le\lambda_i(H_M^+).
\tag{9}
$$

Positive semidefiniteness and the Rayleigh min–max principle prove the bounds. Each endpoint is attained simultaneously for all modes and all masses. Thus a robust nonsingular index of one for every member is equivalent to $\lambda_1(H_M^+)<0$ and $\lambda_2(H_M^-)>0$ for each member. With correlated intervals, (9) remains a bound but endpoint attainability can be lost.

**What continuous rotational invariance supplies.** In Cartesian coordinates let $p$ collect the positions, let $f=\nabla E(p)$ be the energy gradient, and let $\Omega_j$ apply $e_j\times$ on each atom. Fix the origin at $c_0$ and write $\xi_j(p)=\Omega_j(p-c_0)$ with the common origin repeated for all atoms. Define $\tau_j(p)=\langle \xi_j(p),\nabla E(p)\rangle$. Differentiating with the origin held fixed gives

$$
K\xi_j=\Omega_j f+\nabla\tau_j,\qquad
H_0r_j=\frac{M_0^{-1/2}(\Omega_j f+\nabla\tau_j)}{\sqrt{I_j}} .
\tag{10}
$$

The sign follows from $\Omega_j^\top=-\Omega_j$. For a continuously rotation-invariant energy in a neighborhood, $\tau_j$ vanishes identically and the known gradient gives every rotation column even away from stationarity. This continuous-symmetry shortcut and the role of isotope-independent reference choices are discussed in [B. Wang, S. Luo, Z. Wang and W. Liu, *O1NumHess*, arXiv:2508.07544v1, Appendix A](https://arxiv.org/html/2508.07544v1#A1) and the [journal article](https://doi.org/10.1021/acs.jctc.5c01354). If the same continuously invariant potential is also stationary there, all three rotation columns vanish. Under these stronger hypotheses the extra product is unnecessary. A finite rotation group or the equality $\tau_j(p)=0$ at one geometry alone does not imply $\nabla\tau_j=0$.

**Intervals from approximate rotational invariance.** Suppose the complete old products determine $C$. Let $c_j$ denote column $j$ of $C$, let $a_j=M_0^{-1/2}\Omega_j f/\sqrt{I_j}$, and suppose an independent bound on the last term of (10) gives $\|H_0r_j-a_j\|\le\delta_j$. Include any error in $a_j$ in the budget. With $\pi(z)=z$ and $\pi(x)=\pi(y)=E$, orthogonal decomposition gives

$$
\left|d_{\pi(j)}-r_j^\top a_j\right|^2
\le \delta_j^2-
\left\|B c_j-(I-r_jr_j^\top)a_j\right\|^2 .
\tag{11}
$$

A negative right side rejects the assumptions. Intersect the two resulting intervals for $d_E$ and reject an empty intersection. These intervals are exact for the separate column balls with (5) and fixed $F,C$. Taking $a_j=0$ also covers a prior cap on the complete rotation column. Small measured cross terms alone do not justify that cap.

**Loss from discarding the rotation outputs.** If only $F$ is available and one uses $U^\top F U$, the operator error is bounded by

$$
2\|U\|_2\|C\|_2\|W\|_2+\|D\|_2\|W\|_2^2 .
\tag{12}
$$

Keeping the measured cross terms removes the first summand. To evaluate the second without forming $B_M$, put $l=\min_i\rho_i$, $u=\max_i\rho_i$. Then

$$
\|U\|_2\le l^{-1/2},\qquad
\|W\|_2\le l^{-1/2}-u^{-1/2}.
\tag{13}
$$

Indeed $\Lambda=M M_0^{-1}$ is diagonal with entries $\rho_i$. Orthogonality of $B_M$ to all mass-weighted rotations, including rotations about $c_0$, gives $R^\top\Lambda^{1/2}B_M=0$. Hence

$$
W=R^\top(\Lambda^{-1/2}-\theta\Lambda^{1/2})B_M .
$$

Taking $\theta=1/\sqrt{lu}$ equalizes the magnitudes at the two endpoints of the decreasing scalar function $s^{-1/2}-\theta s^{1/2}$. This proves (13). For small mass contrasts near a common positive ratio, the unresolved term after keeping the cross responses is at most quadratic in the contrast for bounded $D$. The unmeasured cross term in (12) has only a linear bound. The actual $W$ in (1) can be much smaller, including zero for central mass changes.

For an error $\Delta$ in operator norm, each ordered eigenvalue has error at most $\Delta$ by min–max. Near zero the transformation to a frequency magnitude can magnify errors. If an estimated eigenvalue $\widehat\lambda$ satisfies $|\widehat\lambda|>\Delta$, its sign is fixed and the error in $\sqrt{|\lambda|}$ is at most $\Delta/(\sqrt{|\widehat\lambda|}+\sqrt{|\widehat\lambda|-\Delta})$.

## 5. How to weight one noisy additional product

Assume exact old full products, so $F,C$ are known, and a finite family $\mathcal M$. The only fresh observation is one unit probe in the reference mass-weighted coordinates. Its complete response has additive Euclidean error at most $\eta$. Use absolute error in ordered eigenvalues, maximized over all indices and masses. Allow both remaining scalar parameters to range over the whole real line.

For a fixed $t$ in (7), estimate $d_z$ and $d_E$ by projecting the response onto $r_z,r_x$ and dividing by $\sqrt t,\sqrt{1-t}$ respectively. Substitute the estimates in (8). Define

$$
\Phi(t)=\max_{M\in\mathcal M,\,\|v\|=1}
\sqrt{\frac{(v^\top L_z v)^2}{t}+
      \frac{(v^\top L_E v)^2}{1-t}} .
\tag{14}
$$

Omit an identically zero term at its zero weight. A nonzero sensitivity with zero weight gives infinite loss. If both vanish there is no need for the observation.

**Theorem.** For $0<t<1$ the exact worst-case minimax error for that allocation is $\eta\Phi(t)$. Among all single unit probes the optimum is $\eta\min_{0\le t\le1}\Phi(t)$ with zero weights permitted only for unneeded channels. The square of (14) is convex in $t$.

**Proof.** The two estimated scalar errors belong to the ellipse

$$
t e_z^2+(1-t)e_E^2\le\eta^2.
$$

By weighted Cauchy–Schwarz the maximum magnitude of the induced quadratic form on a unit vector is precisely (14) times $\eta$ after maximizing over the family. Min–max gives the upper bound. For the lower bound choose an attaining mass $M$ and vector in (14), and an error pair $e_z,e_E\ge0$ attaining the corresponding support value. Put $S=e_z L_z+e_E L_E$ for that member, so $\lambda_{\max}(S)=\eta\Phi(t)$. The two scalar pairs $(a-1)e$ and $(a+1)e$ have a common noisy response at $ae$ for any $a>1$. Their target matrices are $J_M+(a\pm1)S$. The difference between their largest eigenvalues approaches $2\lambda_{\max}(S)$ as $a$ tends to infinity. To see this, a top unit eigenvector of $J_M+(a-1)S$ has Rayleigh quotient on $S$ at least $\lambda_{\max}(S)-2\|J_M\|_2/(a-1)$ by comparison with a top eigenvector of $S$. Use that vector in the upper matrix for one direction and the operator bound for the reverse direction. Half the limiting difference is a lower bound on worst loss. For $J_M=0$ the bound is already attained at finite $a$.

For any proposed probe, its known internal part adds no information about $d_z,d_E$. Its squared rotational lengths give two weights with sum at most one. Normalizing the rotational part can only increase distinguishability. The two components produce orthogonal response vectors and all directions inside the $E$ rotation plane have the same coefficient $d_E$. Thus (7) exhausts the relevant allocations. Convexity of $\Phi^2$ follows by taking maxima of convex functions of $t$. This also identifies the restriction in the lower bound. Finite prior intervals on $D$ can improve the risk.

**A closed form for common mass families.** Suppose each member preserves mass under reflection in the equatorial plane, or has $L_z=0$. Then $L_z L_E=0$. Indeed, when the reflection preserves the masses it preserves the target internal projector and the reference translation projector. The $r_z$ rotation is even and the two horizontal rotations are odd. Their images in target internal coordinates are therefore orthogonal. This reasoning only needs symmetry of the geometric projectors under reflection. The Hessian itself can have just $D_3$ symmetry.

Let $Z_*=\max_M\|L_z\|_2$ and $E_*=\max_M\|L_E\|_2$. On orthogonal supports, the maximum absolute eigenvalue of a combination is the larger of the two block norms. Thus

$$
\Phi(t)=\max\{Z_*/\sqrt t,E_*/\sqrt{1-t}\},\qquad
t_*=\frac{Z_*^2}{Z_*^2+E_*^2},\qquad
\text{optimal error}=\eta\sqrt{Z_*^2+E_*^2}.
\tag{15}
$$

This covers every planar ammonia mass pattern, arbitrary equatorial substitutions with equal axial masses, and unequal axial masses with equal equatorial ratios. If one member breaks both symmetries, (14) remains available. For example, by support of a Euclidean ball it equals the maximum over the masses and $0\le\phi\le\pi/2$ of

$$
\lambda_{\max}\left(\frac{\cos\phi}{\sqrt t} L_z+
\frac{\sin\phi}{\sqrt{1-t}} L_E\right).
$$

The weights use geometry and masses alone. They address a common aggregate error bound in the weighted output. Direction-dependent finite-difference errors, imperfect old products and grid symmetry defects require additional budgets.

## 6. Unequal electronic end groups with $C_{3v}$ symmetry

Unequal isotope masses at the two ends leave $K$ unchanged in this model. A chemically different end group can change $K$ and its symmetry. For the latter case take six atoms with three sites along the symmetry axis and three equivalent off-axis atoms, with one off-axis atom in each vertical mirror plane. Assume the **computed** Cartesian Hessian commutes with $C_{3v}$, including the mirrors. The following count pertains to this separate Hessian.

The characters of all Cartesian displacements on the classes $(1,2C_3,3\sigma_v)$ are $(18,0,4)$ by the number of fixed atoms times the spatial trace. Translations are $A_1+E$ and rotations are $A_2+E$. Their combined characters are $(6,0,0)$. The vibrational character $(12,0,4)$ thus gives multiplicities $(4,0,4)$ in the order $(A_1,A_2,E)$, since the characters of these three irreducibles are $(1,1,1)$, $(1,1,-1)$ and $(2,-1,0)$ respectively. The translation-free multiplicities are $(4,1,5)$.

Consequently **four** products suffice for all mass choices from the outset. Four are necessary if the reference spectrum is included because its $A_1$ multiplicity is four. For a concrete construction let $a_i$ be the four internal $A_1$ vectors and $e_{ij}$ row $j$ in internal $E$ copy $i$. Normalize each of the four following vectors,

$$
a_1+e_{11}+e_{22},\qquad
a_2+e_{31}+e_{42},\qquad
a_3+r_z+r_x,\qquad a_4 .
$$

Use an aligned basis for the rotation $E$ copy. The rotational $A_2$ is isolated by the sign under a vertical mirror after averaging over the threefold rotations. Both $E$ rows of the remaining rotation copy follow from $r_x$ and its group images. This fills slots left by the four $A_1$ columns.

If four spanning **purely internal** queries were already made for this same $C_{3v}$ Hessian, one further mixed rotation suffices and is necessary whenever (1) gives a nonzero $W$ for any desired mass assignment. The unseen rotation matrix again has two scalars. With projected internal outputs alone, the missing cross block has four independent $E$ couplings and no $A_2$ coupling. Here (1) and (3) remain valid with the actual center of mass. The planar equal-end classification (4) need not apply.

More generally suppose earlier directions lie in $\mathcal S$ and their complete responses are available. Let $p_1,p_2,p_E$ be the multiplicities already spanned by their group images, obtained from the ranks of the corresponding copy-by-row probe matrices. The exact number of additional products is

$$
\max\{s_1-p_1,\ s_2-p_2,\ \lceil(s_E-p_E)/2\rceil\}.
$$

For the upper bound, fill the missing copy-space basis vectors in the available representation rows of each new probe. For the lower bound, apply the invisible-projector argument of Section 3 to the combined old and adaptive new directions. Data from a different chemical composition are not responses of this Hessian.

## 7. Implementation and scope

1. Form the reference translation projector and unit rotations from the geometry. Build $B_M$ separately for every mass, for instance by a complete orthogonal decomposition of the six mass-weighted rigid vectors.
2. Compute (1) and test which rotational rows occur. Where exact geometry is available the equality tests in Section 2 avoid a floating-point rank threshold. Otherwise a near-zero row requires a bound such as (12) if it is to be omitted.
3. Keep the complete reference outputs whenever possible. Use (7) for a missing rotation product or (10) when continuous invariance is justified. For exact old outputs and a noisy new product choose the weights from (14) or (15).
4. Construct (2) or (8) and diagonalize separately for each mass. A spectral interval such as (9) can replace a claim that a small numerically observed mode is sign-definite.

All counts use ideal vector products, known masses and exact group actions. They do not count individual energy-gradient calls in a numerical difference formula. A grid calculation must separately justify the differentiability, translation rule, group covariance and numerical error of those products. The continuous-rotation formula has the precedent cited in Section 4. The isotope classification, information bounds and single-product error calculation here follow from the displayed finite-dimensional arguments. They make no claim of experimental frequencies, measured speedup or priority over all prior work.
