# How many Hessian products resolve a symmetric molecular saddle?

29 December 2026 · Molecular vibrations and numerical linear algebra

A planar ammonia structure admits a six-dimensional vibration space. A linear axial pair of identical atoms around a planar methyl group gives twelve dimensions. With a suitable orientation, one Hessian product for the first system and two for the second suffice to recover the entire vibrational Hessian. The orientation matters when the angular integration grid has only cubic symmetry.

| Geometry | Vibrational dimension | Full molecular group $D_{3h}$ | Cubic grid, conventional axes $C_{2v}$ | Cubic grid, body diagonal $D_3$ |
|---|---:|---:|---:|---:|
| Planar $\mathrm{NH_3}$ | 6 | 1 | 3 | 1 |
| Symmetric axial $\mathrm{X{-}CH_3{-}X}$ | 12 | 2 | 5 | 2 |

Entries count full vector responses to unit vibration-space directions in exact arithmetic. [Bandi and Marianetti, Physical Review B **107**, 174302 (2023), p. 174302-3, Eqs. (1)–(3)](https://www.chrismarianetti.org/static/publications/prb_107_174302_2023_bandi.pdf#page=3) give the measurement count and the method of combining rows of repeated representations. Here we work out the orientation dependence, prove lower bounds allowing adaptive measurements and give a sharp recovery error for a Hessian with a bounded symmetry defect.

For the body-diagonal constructions below, let $\eta$ bound the Frobenius norm of all response errors together and let $\epsilon$ bound the Frobenius distance from the target Hessian to its group average. With no bound on the size of its exactly symmetric part, the smallest possible worst-case Frobenius error is

$$
\boxed{\displaystyle
\sqrt{6\left(\eta^2+\epsilon^2+2\sqrt{5/6}\,\eta\epsilon\right)}.}
$$

This is a deterministic matrix result. Its use as a molecular certificate requires independent bounds on the errors, a stationarity check and a spectral gap. Sections 4–6 give the proof, the checks and indistinguishable examples.

## 1. What a product measures

Fix a noncollinear reference geometry with $N$ nuclei of positive masses. Let $M$ be the diagonal mass matrix with each mass repeated three times. Center at the center of mass. In mass-weighted coordinates, remove the span of $M^{1/2}$ times the three translations and the three infinitesimal rotations of the reference. These six directions are independent. Take a matrix $B$ with orthonormal columns spanning their orthogonal complement. Write $n=3N-6$ and

$$
f(x)=E(R_0+M^{-1/2}B x),\qquad
H=\nabla^2 f(0)=B^\top M^{-1/2}\nabla_R^2 E(R_0) M^{-1/2}B .
$$

The model uses a twice continuously differentiable energy on a fixed electronic branch. A product returns the whole vector $Hx$ for a chosen unit vector $x\in\mathbb R^n$. A force derivative has the opposite sign. With coordinates in bohr, energies in hartree and masses in electron masses, curvature has units of energy per squared mass-weighted displacement. At a stationary point of a rotation- and translation-invariant energy, these eigenvalues are squared harmonic angular frequencies in atomic units. Negative eigenvalues correspond to imaginary frequencies. A repeated eigenvalue determines an eigenspace. Individual orthonormal vectors inside it depend on convention.

For an orientation-dependent discretization, $H$ is the Hessian on this fixed local slice. Infinitesimal rotations need not be zero modes of the unprojected grid energy. The slice interpretation also applies away from stationarity, where projecting out rigid motions alone cannot establish a saddle.

The two geometries have one central atom and three equatorial hydrogens at equal radius and angles $0,120,240$ degrees. The second adds identical axial atoms at equal nonzero distances above and below the plane. Atoms permuted by a group operation must have identical masses and electronic descriptions. The planar inversion geometry of ammonia is discussed in [*Umbrella inversion of ammonia redux*, abstract](https://doi.org/10.1039/D1CP01991K). The second geometry models identity substitution, as in [the chloride attack on chloromethane, section on bimolecular nucleophilic substitution](https://www.nature.com/articles/s41598-022-11537-6). No charge, electronic solution, bond length or saddle index follows from this geometry alone.

Let $G$ be a group of exact symmetries of both the reference and the local energy model, implemented by orthogonal spatial transformations together with permutations of equal nuclei. The rigid-motion span is invariant, so each transformation restricts to an orthogonal matrix $U_g$ on the slice. Differentiating $f(U_gx)=f(x)$ twice gives $H U_g=U_g H$. Equality of energies at the reference alone is insufficient. The quadrature, screening, basis, branch selection and differentiated quantities must respect the symmetry in a neighborhood. A correctly transformed quadrature on each atom is one requirement among these.

## 2. Why orientation changes the count

### 2.1 Counting vibrations

Write $r$ for the rotation through $120^\circ$ about the molecular normal, $s$ for the half-turn about the first equatorial bond, and $h$ for reflection in the molecular plane. They generate $D_{3h}$. The polar-vector representation is $E'+A_2''$ and the axial-vector representation is $E''+A_2'$. These account for translations and rotations respectively. To see the character calculation directly, a fixed atom contributes the trace of the spatial matrix, while a permuted atom contributes zero. Rotations as infinitesimal displacements transform by the spatial matrix multiplied by its determinant.

| Class | $1$ | $2C_3$ | $3C_2'$ | $\sigma_h$ | $2S_3$ | $3\sigma_v$ |
|---|---:|---:|---:|---:|---:|---:|
| Polar trace | 3 | 0 | −1 | 1 | −2 | 1 |
| Rigid trace, translations plus rotations | 6 | 0 | −2 | 0 | 0 | 0 |
| Fixed atoms in planar ammonia | 4 | 1 | 2 | 4 | 1 | 2 |
| Fixed atoms with the axial pair | 6 | 3 | 2 | 4 | 1 | 4 |
| Ammonia vibration trace | 6 | 0 | 0 | 4 | −2 | 2 |
| Axial-pair vibration trace | 12 | 0 | 0 | 4 | −2 | 4 |

For $D_3=\langle r,s\rangle$, $A_1,A_2$ send $r$ to $1$ and $s$ to $+1,-1$ respectively. $E$ uses a planar rotation by $120^\circ$ and the reflection $\mathrm{diag}(1,-1)$. A prime gives $h$ sign $+1$, a double prime sign $-1$. Substituting these traces gives

$$
\begin{aligned}
\Gamma_{\rm ammonia}&=A_1'+A_2''+2E',\\
\Gamma_{\rm axial}&=2A_1'+2A_2''+3E'+E''.
\end{aligned}
$$

Under $D_3$ the multiplicities of $(A_1,A_2,E)$ are $(1,1,2)$ and $(2,2,4)$. Under $\langle s,h\rangle=C_{2v}$ use the ordered signs $(++,-+,+-,--)$ of $(s,h)$. The restrictions of $A_1',A_2'',E',E''$ are respectively $++$, $--$, the pair $(++,-+)$ and the pair $(+-,--)$. The resulting multiplicities are $(3,2,0,1)$ and $(5,3,1,3)$.

The $E'$ and $E''$ copies can couple under $D_3$. In the axial case treating them as separate $D_{3h}$ blocks would discard three independent off-diagonal entries of the $4\times4$ multiplicity matrix. Under $C_{2v}$ every type is one-dimensional, so a double degeneracy cannot be inferred from that subgroup alone.

### 2.2 Intersecting with a cubic angular grid

Assume the guaranteed symmetry of the weighted angular grid is the group $O_h$ of signed Cartesian permutations. Octahedrally invariant spherical quadratures have a long history, including [Lebedev, 1975, pp. 44–51](https://www.mathnet.ru/php/archive.phtml?jrnid=zvmmf&option_lang=eng&paperid=6319&wshow=paper). The following argument uses the group assumption and makes no assertion about a particular implementation's floating-point tolerances.

* With the molecular normal along $e_3$ and first bond along $e_1$, both $s$ and $h$ are signed permutations. Every other element of $D_{3h}$ has a planar entry of magnitude $1/2$ or $\sqrt3/2$. Thus the intersection is exactly $C_{2v}$.
* With the normal along $(1,1,1)/\sqrt3$ and first bond along $a=(1,-1,0)/\sqrt2$, the cyclic permutation $(x,y,z)\mapsto(z,x,y)$ implements $r$ for a consistent choice of handedness. The half-turn $2aa^\top-I$ sends $(x,y,z)$ to $(-y,-x,-z)$. Both are signed permutations. The horizontal reflection $I-2\mathbf1\mathbf1^\top/3$ is not. Since $D_3$ has index two in $D_{3h}$, the intersection is exactly $D_3$.

**Optimality over all orientations.** At every orientation the guaranteed intersection is a subgroup of a rotated $D_{3h}$. All symmetric Hessians commuting with the full group also commute with that intersection. Consequently a method guaranteed on the subgroup class needs at least the full-group count. The body-diagonal orientation attains this lower bound in both rows of the opening table. This proves optimality among rotations for the stated information model. A known special potential, additional structural constraints or extra information from a response routine can change the comparison. No uniqueness of the optimal orientation is claimed.

## 3. Exact recovery and the two probe designs

### 3.1 Query complexity

For each group above let $m_\lambda$ denote the multiplicity of a real irreducible representation of dimension $d_\lambda$. Use an orthonormal basis ordered by copy and row. The commutant of each irreducible representation is scalar. For $E$, commuting with the reflection forces a diagonal matrix, and commuting with the rotation forces the two diagonal entries to coincide. The sign representations are immediate. In these coordinates

$$
H=\bigoplus_\lambda A_\lambda\otimes I_{d_\lambda},
\qquad A_\lambda=A_\lambda^\top\in\mathbb R^{m_\lambda\times m_\lambda}.
$$

For a constructive choice of phases, first separate horizontal parity when $h$ is available. The projector $(I+U_r+U_r^2)/3$ gives the $A$ spaces, then the sign of $U_s$ distinguishes their types. In the remaining $E$ space choose any orthonormal basis $p_i$ of the $U_s=+1$ sector. Pair it with $q_i=(2U_r+I)p_i/\sqrt3$. Here $U_r^2+U_r+I=0$ and $U_sU_rU_s=U_r^{-1}$. They imply that $(2U_r+I)/\sqrt3$ is orthogonal on this space, squares to $-I$ and exchanges the two signs of $U_s$. This gives aligned copy bases. Choosing the two row bases independently can hide the repeated-block structure. For $C_{2v}$ take the four joint sign projections directly.

Let $X=[x_1,\ldots,x_q]$ collect the probes. Reshape type $\lambda$ of each probe as an $m_\lambda\times d_\lambda$ matrix and concatenate the pieces horizontally into $X_\lambda$. The responses reshape identically, giving $Y_\lambda=A_\lambda X_\lambda$. Full row rank of every $X_\lambda$ allows recovery by a right inverse. Thus the known bundled count is

$$
q_*=\max_{\lambda:m_\lambda>0}\left\lceil\frac{m_\lambda}{d_\lambda}\right\rceil .
$$

See [Bandi and Marianetti, Eq. (3) and the example immediately following it](https://doi.org/10.1103/PhysRevB.107.174302). The count is attained by placing each copy once in a different probe-row slot for its type, then normalizing nonzero probes.

**Adaptive lower bound.** Run any deterministic strategy on the identity matrix. If $qd_\lambda<m_\lambda$, a unit vector $u$ exists with $u^\top X_\lambda=0$. Replacing just that block by $I-2uu^\top$ changes $d_\lambda$ eigenvalues from $+1$ to $-1$ without changing any answer. Induction on the transcript handles adaptive choices. This proves the same lower bound for the spectrum alone. The indistinguishable alternatives are symmetric. Self-adjointness therefore cannot reduce this count. Conversely the linear inversion does not itself require self-adjointness. Symmetry under the group makes the block inversion possible, while self-adjointness supplies real normal modes, inertia and the perturbation tests below.

In both table rows the count is also necessary to decide whether there is exactly one negative eigenvalue and no zero mode. In each listed group there is a one-dimensional type of multiplicity $q_*$ distinct from a type containing a single prescribed negative direction. Put the negative direction in $A_2''$, its $D_3$ restriction, or the $--$ sector. Make the $A_1'$, $A_1$ or $++$ block positive identity. With fewer probes that positive block admits the hidden rank-one sign flip above. The alternatives have index one and two. These lower bounds concern arbitrary matrices obeying the stated symmetry. In a fixed slice all such matrices are Hessians of invariant quadratic functions. No realization as a particular electronic-structure model is required.

### 3.2 Explicit unit probes

Write $a_i$ for copy $i$ of $A_1$, $b_i$ for copy $i$ of $A_2$, and $e_{ij}$ for row $j$ of copy $i$ of $E$. All are unit basis vectors. For $D_{3h}$ restore the labels $A_1',A_2''$, and use $E'$ for copies 1–3, $E''$ for copy 4 in the axial case. The following probes work under either $D_3$ or $D_{3h}$.

* Ammonia uses $x_1=\alpha(a_1+b_1)+\beta(e_{11}+e_{22})$.
* The axial pair uses the same $x_1$ and $x_2=\alpha(a_2+b_2)+\beta(e_{31}+e_{42})$. The second response supplies columns 3 and 4 of the same $E$ block under $D_3$.

| Objective | $\alpha$ | $\beta$ | Guarantee for the stated geometry |
|---|---:|---:|---|
| Operator error, exact symmetry | $1/2$ | $1/2$ | Sharp worst error $2\eta$ |
| Frobenius error, exact or approximate symmetry | $1/\sqrt6$ | $1/\sqrt3$ | Sharp joint bound in Section 4 |

The probes are orthonormal in the mass-weighted slice. Their Cartesian displacements are $M^{-1/2}Bx_j$. Do not separately normalize each atom after this conversion.

## 4. Sharp deterministic error bounds

Take exactly $q$ probes of unit Euclidean norm. The observation matrix is $Y=HX+N$ with $\|N\|_F\le\eta$. All queries share this energy budget for the output error. A separate bound $\eta_j$ per column implies $\eta=(\sum_j\eta_j^2)^{1/2}$. The sharp lower bounds here use the joint ball, so need not be sharp under separate caps. A deterministic algorithm may choose each unit vector from earlier answers. Its worst-case loss is the supremum over admissible matrices and error records. No prior upper bound on the size of a group-invariant matrix is imposed.

### 4.1 Exact symmetry, operator norm

Set $s_\lambda=\sigma_{\min}(X_\lambda)$ using the smallest eigenvalue of $X_\lambda X_\lambda^\top$ under the square root. Write $s=\min_\lambda s_\lambda$. For fixed probes with $s>0$, the exact minimax operator error is $\eta/s$. Use

$$
\widehat A_\lambda=\operatorname{sym}\!\left[
Y_\lambda X_\lambda^\top(X_\lambda X_\lambda^\top)^{-1}
\right],\qquad \operatorname{sym}(D)=(D+D^\top)/2 .
$$

Each block error in spectral norm is bounded by $\|N_\lambda\|_F/s_\lambda$, since symmetrization is contractive. The operator norm of the entire error is the largest block norm. Conversely, on an all-zero transcript choose a type attaining $s$ and a unit left singular vector $u$ for $s$. The two Hessians with only that block nonzero, equal to $\pm(\eta/s)uu^\top$, can both generate zero answers. Their half-distance proves the lower bound. If $s=0$, arbitrary hidden multiples are possible even at zero noise.

For adaptive probes, take their values on that same zero transcript. Write $p=\sum_\lambda m_\lambda$. Since

$$
q=\sum_\lambda\|X_\lambda\|_F^2\ge p s^2,
$$

every strategy has worst loss at least $\eta\sqrt{p/q}$. The first design in Section 3.2 attains it because every $X_\lambda X_\lambda^\top=(q/p)I$. Here $p=4,8$ respectively, both giving $2\eta$. A condition number of one for a normalized inversion does not specify the absolute error for a fixed total displacement length.

The same optimum $\eta\sqrt{p/q}$ is attainable for every $q\ge q_*$ in these real types. Place each copy in its own probe-row slot for that type at amplitude $\sqrt{q/p}$. The raw column Gram matrix has trace $q$. An orthogonal mixing of the probes can make all column norms one. Indeed the largest and smallest eigenvalues of the Gram matrix bracket one, so some unit vector has Rayleigh quotient one. Restricting to its orthogonal complement leaves the average eigenvalue one. Repeating produces the mixing basis. This mixing preserves every $X_\lambda X_\lambda^\top$. The probes need not be mutually orthogonal. For the conventional axes the optimal operator errors at minimum count are $\sqrt2\,\eta$ and $\sqrt{12/5}\,\eta$ respectively.

### 4.2 Approximate symmetry, Frobenius norm

Define the group average on all real matrices by

$$
\mathcal T(D)=|G|^{-1}\sum_{g\in G}U_g D U_g^\top .
$$

This is the Frobenius-orthogonal projection onto matrices commuting with the group. Indeed averaging twice gives the same average, and pairing each element with its inverse gives self-adjointness. Let the target be any real symmetric $H$ satisfying

$$
\|H-\mathcal T(H)\|_F\le\epsilon .
$$

The defect bound concerns the complete operator on the slice. It must come from a separate argument or be treated as a hypothesis. General deterministic recovery from a subspace approximation and noisy data is studied by [Foucart and Liao, Theorem 14, p. 23](https://arxiv.org/pdf/2111.02601#page=23) for coisometric observations. On all matrices the map $H\mapsto HX$ is coisometric when $X^\top X=I$. On the self-adjoint subspace the same assertion need not hold. The result below also optimizes the probes, gives a matching symmetric adversary, and allows sequential choice.

**Theorem 1.** Let $0<q<n$ and $\rho=q/n$. For every deterministic strategy the worst Frobenius error is at least

$$
\mathcal R(\eta,\epsilon)=
\sqrt{\frac{\eta^2+\epsilon^2+2\sqrt{1-\rho}\,\eta\epsilon}{\rho}} .
\tag{1}
$$

Suppose $X^\top X=I_q$ and

$$
P=XX^\top,\qquad \mathcal T(P)=\rho I_n .
\tag{2}
$$

Then (1) is attained by the following explicit reconstruction,

$$
Z=YX^\top,\qquad S=\mathcal T(Z)/\rho,\qquad
\widehat H=\operatorname{sym}\!\left[Z+S(I-P)\right].
\tag{3}
$$

In each real type the diagonal block of $\mathcal T(P)$ is $(X_\lambda X_\lambda^\top/d_\lambda)\otimes I_{d_\lambda}$, by taking the trace over representation rows. Thus (2) is equivalent to $X_\lambda X_\lambda^\top=\rho d_\lambda I$ for all types. The second design in Section 3.2 satisfies (2) with $\rho=1/6$ in both molecular examples for either $D_3$ or $D_{3h}$. The formula applies to recovery of the actual matrix, including any allowed symmetry defect. Replacing (3) by its group average changes that target.

**Upper bound.** Let $Q=I-P$. For every invariant matrix $A$, averaging inside the trace yields

$$
\|AP\|_F^2=\rho\|A\|_F^2,\qquad
\|AQ\|_F^2=(1-\rho)\|A\|_F^2,\qquad \mathcal T(AP)=\rho A .
$$

By duality, $\|\mathcal T(DP)\|_F\le\sqrt{\rho}\|DP\|_F$, and similarly with $Q$ and $1-\rho$. Set $S_0=\mathcal T(HP)/\rho$ and $F=H-S_0$. Then $\mathcal T(FP)=0$, so

$$
\begin{aligned}
\epsilon^2 &\ge \|F-\mathcal T(F)\|_F^2\\
&=\|FP\|_F^2+\|FQ\|_F^2-\|\mathcal T(FQ)\|_F^2\\
&\ge\|FP\|_F^2+\rho\|FQ\|_F^2 .
\end{aligned}
$$

The lifted noise $W=NX^\top$ satisfies $WP=W$ and $\|W\|_F\le\eta$. Before symmetrization the error on the $P$ columns is $W$, and on the $Q$ columns it is $-FQ+\mathcal T(W)Q/\rho$. The two parts are orthogonal. The second has norm at most
$(\epsilon+\sqrt{1-\rho}\,\eta)/\sqrt\rho$.
Squaring and adding gives (1). Orthogonal projection onto symmetric matrices cannot increase the error.

**Lower bound including adaptive strategies.** Follow the algorithm on all-zero replies. Let $P_0$ project onto the span of its unit queries and let $r_0=\mathrm{rank}(P_0)\le q$. Then

$$
\|P_0-\mathcal T(P_0)\|_F^2
=r_0-\|\mathcal T(P_0)\|_F^2
\le \frac{r_0(n-r_0)}{n}
$$

by trace preservation and Cauchy–Schwarz. Take

$$
a=\eta/\sqrt q,\qquad
b=a+\epsilon\sqrt{\frac{n}{r_0(n-r_0)}},\qquad
H_\pm=\pm[aP_0+b(I-P_0)] .
$$

Both matrices obey the symmetry-defect bound. On the chosen directions their true responses are $\pm a x_j$, so cancelling them costs exactly $\eta$ in total. All replies are therefore zero for both matrices, and the adaptive choices coincide. The squared half-distance is

$$
n a^2+2a\epsilon\sqrt{\frac{n(n-r_0)}{r_0}}+
\epsilon^2\frac{n}{r_0}.
$$

It is minimized at $r_0=q$, giving (1). This proves the theorem. If $q=n$, a full orthonormal basis attains $\eta$ regardless of $\epsilon$. If $q<q_*$, hidden invariant matrices make the worst loss infinite.

**A test using the actual data.** For $D=DP$ define $\mathcal L(D)=\mathcal T(D)P/\rho$. It is the orthogonal projection onto $\{AP\mid\mathcal T(A)=A\}$ by the trace identities above. Compute

$$
\delta=\|Z-\mathcal L(Z)\|_F.
$$

Then $\delta\le\epsilon+\eta$ is necessary. A violation rejects the proposed budgets or the model. For a sharper upper bound, set $u=\|FP\|_F$. The measured mismatch is $FP+(I-\mathcal L)W$, so $\|(I-\mathcal L)W\|_F\ge|\delta-u|$. Also $\|\mathcal T(W)Q/\rho\|_F=\sqrt{(1-\rho)/\rho}\,\|\mathcal L(W)\|_F$. In the preceding proof one may therefore replace (1) by

$$
\left[\eta^2+\frac1\rho
\left(\max_{\substack{0\le u\le\epsilon\\|\delta-u|\le\eta}}
\left\{\sqrt{\epsilon^2-u^2}
+\sqrt{1-\rho}\sqrt{\eta^2-(\delta-u)^2}\right\}\right)^2
\right]^{1/2}.
\tag{4}
$$

The inner objective is concave on the indicated interval. Using an unverified numerical maximizer can underestimate it. The simpler global bound (1) avoids that auxiliary optimization. A small $\delta$ alone supplies no upper bound on $\epsilon$.

### 4.3 An exact penalty for the conventional axes

**Proposition.** In the axial-pair case under $C_{2v}$, five probes and noiseless products give exact minimax Frobenius error $\sqrt3\,\epsilon$ under the same defect bound. This is strictly larger than the lower bound $\sqrt{12/5}\,\epsilon$ in (1) for $\epsilon>0$. In particular condition (2) is impossible here.

**Lower bound.** Take the five unit probes $X$ on the zero transcript. Reorder the four sign types as $A,B,C,D$ of dimensions $5,3,3,1$. If a block $X_i$ lacks full row rank, an arbitrarily large invariant rank-one matrix is already invisible. Otherwise the two three-dimensional row spaces in $\mathbb R^5$ share a unit vector $v$. The five-dimensional row space contains it too. In each of the first three types, normalize a preimage of $v$ under $X_i^\top$ to obtain a unit vector $u_i$ with $X_i^\top u_i=a_i v$ and $a_i>0$. Regard the three vectors as orthogonal vectors in the full space and write $U=[u_A,u_B,u_C]$, $w=a/\|a\|$. The rank-two orthogonal projector

$$
K=U(I_3-ww^\top)U^\top
$$

satisfies $KX=0$. Group averaging retains only diagonal sign blocks. Therefore

$$
\|\mathcal T(K)\|_F^2=\sum_{i=1}^3(1-w_i^2)^2\ge 4/3,\qquad
\|K-\mathcal T(K)\|_F^2\le 2/3 .
$$

The two matrices $\pm\sqrt{3/2}\,\epsilon K$ give the same zero answers, even adaptively. Their half-distance is $\sqrt3\,\epsilon$.

**Matching design.** Denote orthonormal coordinates within each type by subscripts. Take the normalized sum of the coordinates in each of the following five sets as one probe,

$$
\{A_1,B_1,C_1\},\quad\{A_2,B_2,D_1\},\quad
\{A_3,B_3\},\quad\{A_4,C_2\},\quad\{A_5,C_3\}.
$$

The probes are orthonormal. For $P=XX^\top$ and $Q=I-P$, every invariant matrix $A$ satisfies $\|AP\|_F^2\ge\|A\|_F^2/3$, since every block row Gram matrix $X_iX_i^\top$ is diagonal with entries $1/3$ or $1/2$. Hence $\|AQ\|_F^2\le 2\|A\|_F^2/3$ and, by duality, $\|\mathcal T(FQ)\|_F^2\le 2\|FQ\|_F^2/3$ for every $F$.

For noiseless data choose $S_0$ minimizing $\|YX^\top-AP\|_F$ over invariant matrices without imposing self-adjointness. The previous bound gives uniqueness. Let $F=H-S_0$. Orthogonality of the residual $FP$ to all $AP$ gives $\mathcal T(FP)=0$. As in Section 4.2,

$$
\epsilon^2\ge\|FP\|_F^2+\|FQ\|_F^2/3.
$$

Thus $\operatorname{sym}(YX^\top+S_0Q)$ has error at most $\sqrt3\,\epsilon$, attaining the lower bound. With noisy data the fitted invariant matrix changes by some $A$ with $\|AP\|_F\le\eta$ by orthogonal projection, so $\|AQ\|_F\le\sqrt2\,\eta$. The same reconstruction then has error at most $\sqrt{\eta^2+(\sqrt3\,\epsilon+\sqrt2\,\eta)^2}$. Sharpness of this last bound for joint errors is left open.

For conventional ammonia the types have sizes $3,2,1$ after removal of the absent type. Three normalized pairs $\{A_1,B_1\},\{A_2,B_2\},\{A_3,C_1\}$ do meet (2), so (1) gives the joint optimum there.

## 5. When can the measured curvatures establish index one?

### 5.1 An exact decision threshold under exact symmetry

Suppose $H$ commutes with $G$ and $X_\lambda X_\lambda^\top=c_\lambda I$ with $c_\lambda>0$ for each type. Both designs in Section 3.2 have this property. Set

$$
\widehat A_\lambda=\frac{\operatorname{sym}(Y_\lambda X_\lambda^\top)}{c_\lambda},
\qquad
d^2=\sum_\lambda\|Y_\lambda-\widehat A_\lambda X_\lambda\|_F^2 .
$$

Unlike the diagnostic in (4), this residual includes the constraint of self-adjointness. For any symmetric perturbation $D_\lambda$, the Frobenius inner product of $D_\lambda X_\lambda$ with $Y_\lambda-\widehat A_\lambda X_\lambda$ vanishes, since the latter times $X_\lambda^\top$ is skew-symmetric. Thus

$$
\sum_\lambda\|Y_\lambda-A_\lambda X_\lambda\|_F^2
=d^2+\sum_\lambda c_\lambda\|A_\lambda-\widehat A_\lambda\|_F^2 .
\tag{5}
$$

Consequently $d>\eta$ rejects the proposed model. For $d\le\eta$, set $r=\sqrt{\eta^2-d^2}$ and $g_\lambda=\min_i|\lambda_i(\widehat A_\lambda)|$.

**Theorem 2.** Every compatible Hessian is nonsingular and has exactly one negative eigenvalue if and only if

$$
\sum_\lambda d_\lambda\,n_-(\widehat A_\lambda)=1
\quad\text{and}\quad
\min_\lambda\sqrt{c_\lambda}\,g_\lambda>r .
\tag{6}
$$

Here $n_-$ counts strictly negative eigenvalues with multiplicity. For sufficiency, (5) bounds each block's operator perturbation by $r/\sqrt{c_\lambda}$. The Rayleigh quotient of every unit vector changes by at most this much, and taking the ordered min–max values proves the same bound for every eigenvalue. Necessity follows because the fitted blocks are compatible. If the strict inequality fails, subtract $\lambda_i uu^\top$ in a minimizing block for a unit eigenvector $u$ of its smallest absolute eigenvalue. By (5) this singular alternative remains compatible. Zero curvature fails the nondegenerate test, including at equality.

The guaranteed gap from zero is at least

$$
\gamma=\min_\lambda\left(g_\lambda-\frac r{\sqrt{c_\lambda}}\right).
$$

For the equal-weight design $c_\lambda=1/4$, the noise threshold is $\eta<\sqrt{d^2+(\min_\lambda g_\lambda)^2/4}$ together with $d\le\eta$ and the fitted index. At fixed probes, the constant is exact. For $D_3$ or $D_{3h}$ the negative eigenvalue must belong to a one-dimensional type. A negative eigenvalue of an $E$ multiplicity matrix contributes two negative vibrational eigenvalues. A pair of accidentally equal frequencies from inequivalent types also counts twice.

### 5.2 Why a pure axial measurement does not suffice

In the two decompositions here an $A_2$ mode under $D_3$ lies in the geometrical $A_2''$ space under $D_{3h}$, because there is no vibrational $A_2'$ copy. This is a consequence of these particular multiplicities. Under $C_{2v}$ the $--$ space of the axial pair includes an $E''$ row as well. Its label alone cannot identify the original axial sector.

For ammonia a pure unit $A_2''$ displacement measures the entire one-dimensional block under exact $D_{3h}$ symmetry. For the axial pair it sees just one column of a two-copy block. In a basis beginning with that direction, write

$$
A_2=\begin{pmatrix}-a&b\\b&c\end{pmatrix},\qquad a>0 .
$$

One product supplies $-a$ and $b$. Completing the square gives one negative and one positive direction precisely when $c+b^2/a>0$. With no independent bound on $c$ either sign is possible, even if $b=0$. In both systems the other sectors also need lower bounds. A negative Rayleigh quotient establishes a downhill direction. Other independent downhill directions can still be present.

**A useful certificate without any symmetry assumption.** Fix a unit axial trial direction $w$ and let $P_w=I-ww^\top$. Suppose reliable inequalities give

$$
w^\top H w\le-a<0,\qquad
P_w H P_w|_{w^\perp}\succeq bI,\quad b>0.
\tag{7}
$$

The first eigenvalue is at most $-a$. The min–max characterization on the codimension-one space $w^\perp$ gives $\lambda_2(H)\ge b$, so (7) proves index one with gap at least $\min(a,b)$ without bounding cross terms. A certified prior lower bound $b_0$ on the complementary block of a surrogate and a certified restriction error $\delta<b_0$ suffice with $b=b_0-\delta$. A measured product $y$ with $\|y-Hw\|\le\xi$ supplies $a=-w^\top y-\xi$ when positive.

If $v$ is the negative unit eigenvector, then

$$
\tan\angle(v,w)\le\frac{\|P_w H w\|}{a+b}
\le\frac{\|P_w y\|+\xi}{a+b}.
$$

Indeed write $v=t w+z$ with $z\perp w$. Its eigen-equation on $w^\perp$ has coefficient $P_wHP_w-\lambda_1 I\succeq(a+b)I$ and right side $-tP_wHw$. The complementary positivity rules out $t=0$. The angle is taken between lines, so its value is independent of the eigenvector sign.

### 5.3 What the observed residual cannot certify

For an approximate symmetry bound in Frobenius norm, (1) or (4) bounds the operator error as well. If $\widehat H$ from (3) has one negative eigenvalue and minimum absolute eigenvalue larger than that bound, the true slice has the same index. This sufficient check need not be necessary.

If only an operator bound $\|H-\mathcal T(H)\|_2\le\xi$ is available, treat $(H-\mathcal T(H))X$ as an additional response error of Frobenius norm at most $\xi\sqrt q$. The Section 4.1 estimator then obeys

$$
\|H-\widehat H_{\rm blocks}\|_2
\le \xi+\frac{\eta+\xi\sqrt q}{s}.
$$

One may use the index test with this larger bound. No test based solely on agreement of the measured columns with a symmetric fit can generally supply the missing $\xi$.

**Hidden splitting of a doublet.** Let $H_0$ be exactly invariant with one negative eigenvalue in the axial sector and all remaining eigenvalues positive. Take its entire $E$ block equal to $tI$ with $t>0$. On its transcript take any $q<m_E$ probes, where $m_E$ is the multiplicity of this two-dimensional type. The minimum counts for the two $D_3$ examples satisfy this strict inequality. It also holds for their $E'$ blocks under $D_{3h}$. Fix a representation row and choose a unit copy vector $u$ orthogonal to all $q$ measured components in that row. Let $w$ be $u$ in the chosen row and zero elsewhere. Then $X^\top w=0$ and

$$
H_1=H_0-2\xi ww^\top,\qquad
\mathcal T(ww^\top)=uu^\top\otimes I_2/2
$$

on the selected type. Both operators produce exactly the same answers, including for adaptive queries. Yet

$$
\|H_1-\mathcal T(H_1)\|_2=\xi,\qquad
\|H_1-\mathcal T(H_1)\|_F=\sqrt2\,\xi .
$$

If $0<t<2\xi$, $H_1$ has index two, while $H_0$ has index one. At $t=2\xi$ the hidden direction is flat. Under a Frobenius defect allowance $\epsilon$, taking $\xi=\epsilon/\sqrt2$ produces the same ambiguity for $t\le\sqrt2\,\epsilon$. Both matrices are real symmetric. This example separates symmetry of the matrix under transpose from symmetry under the point group. It also explains why an observed residual of zero need not justify extrapolating a pure axial measurement to an entire saddle certificate.

### 5.4 Errors in frequencies and degenerate modes

Let $\widehat H$ be any symmetric estimate with $\|H-\widehat H\|_2\le\Delta$. Match eigenvalues in increasing order, so $|\lambda_i-\widehat\lambda_i|\le\Delta$ by min–max. For $|\widehat\lambda_i|>\Delta$ the sign is fixed. The absolute error in the magnitude of the real or imaginary angular frequency at a stationary point is at most

$$
\frac{\Delta}{\sqrt{|\widehat\lambda_i|}+\sqrt{|\widehat\lambda_i|-\Delta}},
$$

by rationalizing the square-root difference. For an estimated cluster in $[a,b]$, let $\Pi$ be its orthogonal projector. Suppose the estimated eigenvalues outside this interval have distance at least $D>2\Delta$ from it. Exactly the same number of true eigenvalues lie in $[a-\Delta,b+\Delta]$. Every unit eigenvector $v$ for one of them obeys

$$
\|(I-\Pi)v\|\le\Delta/(D-\Delta).
$$

Indeed, project $(\widehat H-\lambda_i I)v=(\widehat H-H)v$ onto the complementary eigenspace. There the coefficient has smallest singular value at least $D-\Delta$. This bounds leakage out of a doublet while allowing arbitrary rotations inside an exactly degenerate pair.

## 6. From numerical responses to a stationary point

**Building the response budget.** For a unit slice probe $x_j$ and step $h_j>0$, use the difference of two projected energy gradients at $\pm h_jx_j$ divided by $2h_j$. If the two gradients have errors bounded by $e_j^\pm$, the fourth differential of $f$ has operator norm at most $K_j$ along that segment, and the quotient arithmetic contributes at most $u_j$, then

$$
\eta_j\le K_j h_j^2/6+(e_j^++e_j^-)/(2h_j)+u_j .
$$

Here $\eta_j$ denotes the actual column error. Taylor expansion of the gradient through second order cancels the even terms and gives two third-order remainders of norm at most $K_j h_j^3/6$. Combining the column bounds in quadrature gives a valid joint $\eta$. If only a Hessian Lipschitz constant $L_j$ is available, integration of the Hessian along the segment gives $L_jh_j/2$ in place of the truncation term. A comparison at two step sizes can diagnose a discrepancy without proving either derivative bound.

Thus $q$ exact product queries correspond to $2q$ displaced gradient evaluations in this central formula, plus a separate stationarity check. The electronic gradient must correspond to the same target at every displacement, including moving-basis terms and any required quadrature response. A small self-consistency energy change alone supplies no gradient-error budget. Probe construction, geometry perturbation, group alignment and projected arithmetic also need bounds if they are imperfect.

**Local stationary-point test.** Suppose the slice at the reference has verified negative index one and spectral gap at least $\gamma>0$. Let $\|\nabla f(0)\|\le g$ and assume a Hessian Lipschitz constant $L$ on a closed slice ball of radius $R$ in the smooth electronic branch. If

$$
2 Lg<\gamma^2,\qquad
r_*=\frac{2g}{\gamma+\sqrt{\gamma^2-2Lg}}\le R,
$$

there is a unique slice stationary point within radius $r_*$. Its gap is at least $\gamma-Lr_*>0$ and its index remains one. In fact $x\mapsto x-H^{-1}\nabla f(x)$ maps the ball to itself by the bound $(g+Lr_*^2/2)/\gamma=r_*$. Its derivative norm is bounded by $Lr_*/\gamma<1$. Contraction gives the root, and the Rayleigh quotient perturbation bound preserves the signs. No positive definiteness is required. This also covers $L=0$ and $g=0$ by the displayed formula.

Suppose in addition that the energy on the full nuclear coordinate space is invariant in a neighborhood under $D_3$ or $D_{3h}$. Uniqueness makes the root group-fixed. The original rigid-motion space has no invariant vector for these groups. At a group-fixed geometry the full mass-weighted gradient is invariant, while a zero projected gradient places it in that original rigid-motion space. Hence it vanishes. Under $C_{2v}$ there is a fixed translation along the first bond. Continuous translation invariance, or an independent zero net gradient check, removes that ambiguity. For a continuously rotation- and translation-invariant potential at a nearby stationary point, the fixed slice must still be transverse to the current rigid-motion space. Then its quadratic form and the true vibrational restriction are congruent after quotienting the rigid kernel, so their indices coincide. If the discretization has only a finite rotation group, the finite-grid index above concerns the stated slice. A physical continuum index requires controlling the discretization error as well.

**Scope.** The exact packing uses point-group representation theory. The risk calculation uses orthogonal projections and symmetric matrices. Neither step requires arithmetic tensor geometry, and these conclusions give no evidence of an additional speedup from it. They do not determine the electronic branch, prove a particular molecule has a stationary point from its shape, or establish a runtime comparison. The sharp operator-error radius with simultaneous symmetry and response errors, and the exact joint radius for the unbalanced five-probe conventional axial geometry, remain open here. All numerical constants in this note follow from the finite-dimensional calculations shown. No molecular experiment is claimed.
