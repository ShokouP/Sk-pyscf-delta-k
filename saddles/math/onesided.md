# How much curvature can one-sided energies and gradients recover?

29 December 2026 · Molecular vibrations and numerical differentiation

A full displacement gradient contains more information than a single directional curvature. It also contains a contribution from the third derivative. Can an energy at the same displacement remove that contribution from every entry of a symmetry-adapted Hessian?

At the minimum direct-product count in the two $D_3$ vibration spaces below, each probe in a spanning design isolates exactly **one scalar** of the Hessian. To remove the cubic term from the full Hessian, one needs twice as many displaced evaluations as for direct Hessian products.

| Geometry | Slice dimension | Independent Hessian entries | Minimum direct products | Identifiable entries at that many one-sided points with spanning orbits | Minimum displaced points to cancel all cubics |
|---|---:|---:|---:|---:|---:|
| Planar ammonia | 6 | 5 | 1 | 1 | 2 |
| Symmetric axial pair around a methyl group | 12 | 16 | 2 | 2 | 4 |

The last column counts displaced evaluations, with a center energy and gradient already available. Repeating a direction at half the radius attains it. The results are deterministic statements about smooth invariant functions on a fixed mass-weighted slice. No molecular calculation enters the proofs.

## 1. Information supplied at one point

Let $\mathcal G=D_3$ have order six. It acts orthogonally on a real vibration space

$$
V=k A_1\oplus k A_2\oplus 2k E,\qquad k\in\{1,2\}.
$$

Here $A_1$ is trivial, $A_2$ changes sign under a molecular half-turn, and $E$ is the two-dimensional real representation. The normalizations, geometry and character calculation are in [the companion note, Sections 1–2](README.md#1-what-a-product-measures). Each copy of $A_1+A_2+2E$ is a real regular representation. The invariant symmetric Hessians have the form

$$
H=A\oplus B\oplus(C\otimes I_2),\qquad
A,B\in\operatorname{Sym}_k,\quad C\in\operatorname{Sym}_{2k}.
$$

Their space has dimension $d_H=k(k+1)+k(2k+1)=3k^2+2k$. The direct product count $k$ follows from [Bandi and Marianetti, Phys. Rev. B **107**, 174302 (2023), p. 174302-3, Eqs. (1)–(3)](https://www.chrismarianetti.org/static/publications/prb_107_174302_2023_bandi.pdf#page=3) and [the companion note, Section 3](README.md#3-exact-recovery-and-the-two-probe-designs). A finite displacement supplies a different observation.

Take the coordinate origin at the reference, use energy gradients with positive sign, and subtract the known affine part,

$$
F(z)=f(z)-f(0)-\langle\nabla f(0),z\rangle,\qquad
G(z)=\nabla f(z)-\nabla f(0).
$$

The cubic model permits **every** group-invariant symmetric bilinear form $H$ and symmetric trilinear form $T$,

$$
F(z)=\tfrac12 H[z,z]+\tfrac16 T[z,z,z],\qquad
G(z)=Hz+\tfrac12 T[z,z,\cdot].
$$

Vectors and covectors are identified with the slice inner product. A call at $z=h v$ with $h>0$ and nonzero $v$ yields both $F(z)$ and $G(z)$. The direction is $v/\|v\|$ and the radius is $h\|v\|$. All group images are free because $F(gz)=F(z)$ and $G(gz)=gG(z)$. The lower bounds allow arbitrary relative radii and do not require that different queries lie in a common positive half-space. The matching constructions use only positive multiples of the original directions.

The following identity eliminates the cubic term for every probe,

$$
\boxed{\displaystyle H[v,v]=\frac{6 F(hv)}{h^2}
-\frac{2\langle v,G(hv)\rangle}{h}.}
\tag{1}
$$

Indeed the quadratic contribution has coefficient $3-2=1$ and the cubic contribution has coefficient $1-1=0$. For a unit direction $v$ and a fourth differential bounded in operator norm by $K$ on the segment, the right side estimates $H[v,v]$ with error at most $Kh^2/12$. To see the constant, let $\phi(t)=F(tv)$. Taylor integration gives the error as

$$
-\int_0^h\frac{t(h-t)^2}{h^2}\,\phi^{(4)}(t)\,dt .
$$

This constant is attained by a constant fourth derivative on the line. With absolute errors $e_h,e_0$ on the two energies and Euclidean errors $b_h,b_0$ on the two gradients, add

$$
6(e_h+e_0)/h^2+(2b_h+4b_0)/h .
$$

The coefficient of the center gradient includes its contribution to the affine subtraction. The $h^{-2}$ term matters if electronic energies are only loosely converged.

## 2. Exactly which entries survive at the product count?

**Theorem 1.** Fix $k$ probes $v_i$ whose group images span $V$. A linear functional of $H$ is determined by their energies and gradients for every invariant cubic model if and only if it belongs to the span of the $k$ functionals $H\mapsto H[v_i,v_i]$. These functionals are independent. Each other fixed linear functional has worst absolute error at least a positive constant times $h$ on a class with uniformly bounded Taylor coefficients, for $0<h\le1$.

**Proof.** There are exactly $6k=\dim V$ labeled images. As they span, the vectors $g v_i$ form a basis. Let $L$ be the matrix with these columns. In coordinates $u=L^{-1}z$, each group element permutes the columns by left multiplication on the group index within each orbit. Congruence $D=L^\top H L$ identifies the invariant symmetric forms with symmetric matrices invariant under these permutations. No orthogonality of $L$ is needed for this step. Gradient equality in the new coordinates is equivalent to physical gradient equality by the chain rule.

The diagonal of $D$ is constant on each orbit. The $k$ constants are independent because every orbit-constant diagonal matrix is invariant. Equation (1) determines all of them. Conversely let $D$ be any invariant symmetric matrix with zero diagonal and define a polynomial by

$$
P_h(Lu)=\sum_{r<s}D_{rs}\,u_r u_s(h-u_r-u_s).
\tag{2}
$$

Permutation invariance of the sum gives group invariance. At the origin and each $h e_j$ in $u$ coordinates the value and all first derivatives vanish. For each summand either two of its coordinate factors vanish or one coordinate factor and the final factor vanish. Its Hessian at the origin, summed over the pairs, is $hD$ in these coordinates and $h L^{-\top}D L^{-1}$ in physical coordinates.

Thus every zero-diagonal invariant change is possible up to a scalar, and the annihilator of these changes is exactly the span in the theorem. For fixed $L$ and $D$, the two polynomials $\pm P_h$ have bounded coefficients independent of $0<h\le1$. They give identical observations and separate any functional nonzero on the chosen change by twice a constant times $h$. Scaling both by a fixed positive factor gives any prescribed positive coefficient cap. This proves the claim.

If the images fail to span, let $W$ be their span. The invariant quadratic form $\|\Pi_{W^\perp}z\|^2/2$ is invisible even with zero cubic term. The precise count of identifiable linear functionals in Theorem 1 assumes spanning orbits. A nonspanning design can deliberately target a smaller physical block, as in Section 5.

**Reproducing the ambiguity directly.** Form the matrix $L$ in any order of the six group elements for each probe. Select an off-diagonal unordered pair of coordinate labels, give every pair in its simultaneous group orbit coefficient one, and all other pairs coefficient zero. Equation (2) gives a nonzero invisible Hessian. The construction uses the full symmetric third differential of a scalar polynomial, so no independent choice of unrelated force components is involved.

## 3. The least number of displaced calls for the whole matrix

**Theorem 2.** For $k=1,2$, exactly $2k$ displaced calls are needed to determine $H$ on all invariant cubic polynomials. This remains true for deterministic adaptive calls, arbitrary positive radii and exact arithmetic. Fixed relative locations attaining the count yield $O(h^2)$ error on functions with bounded fourth differential. For any fixed choice of fewer relative locations the worst error on uniformly bounded cubic coefficients is at least of order $h$.

**Lower bound.** Follow a deterministic procedure on zero values and gradients. Write its $p<2k$ locations as $h v_i$, absorbing any radius into $v_i$. The center data are zero. If the projections of the $v_i$ onto the trivial sector fail to span its $k$ dimensions, a nonzero invariant linear form vanishes on all the probes. Its square is an invisible quadratic.

Otherwise select $k$ probes with independent trivial projections. There is an invariant linear form $\ell$ with $\ell(v_i)=1$ on the selected probes. Let $W$ be the span of the group images of the other at most $k-1$ probes. One orbit uses at most one copy of each sign type and at most two copies of $E$. For $E$ this follows by reshaping a vector into a $2k\times2$ matrix, whose two columns contain all copy-space directions used by its images. Consequently $W^\perp$ contains at least one $A_1$, one $A_2$ and two $E$ copies.

Invariant quadratic forms supported on $W^\perp$ therefore have dimension at least $1+1+3=5$. Imposing $Q(v_i)=0$ on the $k$ selected probes leaves at least $5-k$ independent forms $Q$. For each of them take

$$
P_h(z)=Q(z)\bigl(h-\ell(z)\bigr).
\tag{3}
$$

On each selected probe both factors vanish. On each other probe $Q$ and its gradient vanish by support. The center also has zero value and gradient. Yet $\nabla^2P_h(0)=h\nabla^2Q$. The two signs of this polynomial force the same adaptive choices by induction. For fixed relative locations, $\ell$ and the normalized quadratic forms can be held fixed as $h$ decreases, which yields the claimed order of error. For adaptive locations depending on $h$ the exact cubic nonuniqueness still follows at each $h$. A separate uniform statement for $k$ unit probes is given below.

**Upper bound.** Choose the $k$ unit directions in [Section 3.2 of the companion note](README.md#32-explicit-unit-probes). Along each direction $v$ use $h$ and $\theta h$ with $0<\theta<1$. Writing $D(t)=G(tv)/t$, compute

$$
\widehat y=\frac{D(\theta h)-\theta D(h)}{1-\theta}.
\tag{4}
$$

In the cubic model $D(t)=Hv+t T[v,v,\cdot]/2$, so (4) gives $Hv$ exactly. The group images of these products determine the whole Hessian. In particular $\theta=1/2$ gives the usual three-point forward derivative of the gradient with spacing $h/2$. This direction count is also minimal. Fewer than $k$ distinct directions cannot span all trivial copies, regardless of the number of radii.

With $\|\nabla^4 f\|\le K$ along the segment, the truncation error of (4) is at most $\theta Kh^2/6$. To verify it, project the vector gradient on an arbitrary unit output direction and apply scalar quadratic interpolation at $0,\theta h,h$. Subtract a multiple of $t(t-\theta h)(t-h)$ from the interpolation error to give a double zero at $0$. Three applications of Rolle's theorem bound the multiple by $K/6$, and the derivative of that cubic at the origin is $\theta h^2$. Take the supremum over the output directions. If gradient errors at the three points have respective bounds $b_0,b_{\theta h},b_h$, add

$$
\frac{(1+\theta)b_0}{\theta h}
+\frac{b_{\theta h}}{\theta(1-\theta)h}
+\frac{\theta b_h}{(1-\theta)h}.
\tag{5}
$$

For a common cap $b$, this is $2b/[\theta(1-\theta)h]$, minimized at $\theta=1/2$ with value $8b/h$. This minimizes the noise term alone at fixed outer radius. A two-sided central difference with endpoints at $\pm h$ has a smaller noise factor $b/h$ at that radius. Combine the column bounds in quadrature before applying the matrix error estimates in [Section 4 of the companion note](README.md#4-sharp-deterministic-error-bounds). Reusing the center gradient needs no independence assumption.

## 4. Can shrinking angles evade the single-radius obstruction?

The basis inverse in (2) can grow when the directions depend on $h$. A uniform claim requires a different argument. Use fixed units for the slice and energy, take $0<h\le1$, and consider functions on the unit ball with the norms of the derivatives through order four bounded by a common constant independent of $h$.

**Proposition.** Every deterministic scheme with $k$ unit probes at radius $h$ has worst operator-norm error at least a positive constant times $h^{4/3}$ on this class. The result permits adaptive choices depending on $h$. It rules out a uniform $O(h^2)$ guarantee. The exponent here is a lower bound with no claim of sharpness.

**Proof.** Follow the zero transcript. A deficient trivial projection gives a fixed-size ambiguity using the square of a unit invariant linear form. Otherwise solve for a linear form taking value one on all $k$ probes using the trivial sector, and normalize it to a unit form $\ell$. Then $\ell(v_i)=c$ for all $i$ with $0<c\le1$. Choose any invariant homogeneous quadratic $Q$ with $Q(v_i)=0$ for all $i$ and $\|\nabla^2Q\|_2=1$. Such a form exists since $d_H>k$. Two different constructions give zero energies and gradients at the center and probes,

$$
\begin{aligned}
P_1(z)&=Q(z)\bigl(hc-\ell(z)\bigr),\\
P_2(z)&=\tfrac12 a\left(\ell(z)-\frac c h\|z\|^2\right)^2,\qquad
a=\min(1,h^2/c^2).
\end{aligned}
$$

For the second polynomial the squared factor vanishes at each $h v_i$ by unit length. The first polynomial has uniformly bounded coefficients by its normalization. The second also does since $a$, $ac/h$ and $ac^2/h^2$ are all at most one. Thus both have uniformly bounded derivatives through order four on the unit ball, with a common fixed scaling available to meet any positive cap. Before scaling, their origin Hessians have operator norms $hc$ and $a$ respectively. If $c\ge h^{1/3}$ the first is at least $h^{4/3}$. Otherwise the second is at least $h^{4/3}$. Taking opposite signs of the larger example completes the adaptive lower bound.

The quartic example is used only for this uniform smooth-function statement. Equations (2) and (3) already give exact nonidentifiability on cubics.

## 5. Two partial alternatives

### 5.1 Three displaced evaluations for the axial pair

For $k=2$, use orthonormal copy and representation-row coordinates. Write $a_i,b_i$ for the $A_1,A_2$ basis vectors and $e_{ij}$ for row $j$ of copy $i$ of $E$. Consider

$$
v_1=(a_1+b_1+e_{11}+e_{22})/2,\qquad
v_2=(a_2+b_2+e_{31}+e_{42})/2 .
$$

Let $V_1,V_2$ be their respective orbit spans. These form two orthogonal six-dimensional regular subspaces. For example the $E$ part in each probe has a full-rank $2\times2$ copy-by-row matrix, and the two sign components are both present. The group actions therefore generate all those copies, as can also be seen from the rank test in the companion note.

Use $h v_1,(h/2)v_1,h v_2$. Formula (4) recovers $H$ acting on $v_1$ and hence on $V_1$. The resulting columns also fix the opposite cross block by self-adjointness. The only unmeasured matrix block is the restriction to $V_2$ with five independent parameters. Formula (1) gives one of these five scalar combinations. In total **twelve of sixteen** independent linear combinations are identified exactly on cubics and to order $h^2$ for smooth exact data.

This count is exact for the stated design. Extend (2) from $V_2$ by composing it with orthogonal projection onto $V_2$. Its gradient is zero at both points in $V_1$, and it hides all four remaining independent entries on $V_2$. [Section 6](#6-optimality-of-the-three-point-design) proves that twelve is the maximum over all three-point designs whose orbits span the vibration space.

### 5.2 A symmetry-generated central difference for the axial sector

Let $s$ be a molecular half-turn. For any unit vector $v$ in the whole $A_2$ isotypic space, $sv=-v$. Exact group invariance gives

$$
\frac{G(hv)-sG(hv)}{2h}
=\frac{G(hv)-G(-hv)}{2h}.
$$

This uses only one displaced gradient and has truncation error at most $Kh^2/6$ under the same fourth-derivative bound. The raw gradients work as well since $s\nabla f(0)=\nabla f(0)$. With raw displaced gradient error bounded by $b$, add at most $b/h$ because $(I-s)/2$ is an orthogonal projector. Taking $k$ orthonormal $A_2$ directions recovers the entire $k\times k$ axial block to second order. No displaced energy is needed. In these two geometries $A_2$ descends entirely from the geometrical $A_2''$ sector, as discussed in [Section 5.2 of the companion note](README.md#52-why-a-pure-axial-measurement-does-not-suffice).

This can establish the axial block's index with a sufficient gap. It does not bound the other sectors. For the axial pair a single negative axial Rayleigh quotient does not even determine whether the second axial eigenvalue is positive. If the energy model only approximately respects $s$, an independent bound $\|\nabla f(-hv)-s\nabla f(hv)\|\le d$ adds $d/(2h)$ to the raw-gradient error. The actual Hessian may then also mix the intended sectors.

## 6. Optimality of the three-point design

**Theorem 3.** For $k=2$, consider any three displaced points whose group images span the whole vibration space. Among the sixteen independent linear parameters of the Hessian, at most twelve can be identified simultaneously in the invariant cubic model. The two-radius, one-radius design in Section 5.1 attains twelve.

**Proof.** Rescale the points to $x_1,x_2,x_3$ at relative radii, so it suffices to produce polynomials vanishing to first order at the origin and the three $x_i$. If $P=Q+C$ with homogeneous degrees two and three works at these locations, then $hQ+C$ works at $h x_i$. We will exhibit a space of invisible quadratic parts of dimension at least four. The feasible data depend linearly on the quadratic and cubic coefficients. A recoverable linear functional of the quadratic part must annihilate this space.

Write $a(x),b(x)\in\mathbb R^2$ for the $A_1,A_2$ coordinates and $Z(x)\in\mathbb R^{4\times2}$ for the four $E$ copies. Let $V_i$ now denote the orbit span of $x_i$ for this arbitrary design. Its copy spaces are the lines generated by $a(x_i)$ and $b(x_i)$ when nonzero, together with the column space of $Z(x_i)$. For the latter assertion, the real span of the $E$ action contains the identity, a quarter-turn matrix from the antisymmetric part of the threefold rotation, and their products with a reflection. These four matrices span all real $2\times2$ matrices. Averaging over threefold rotations separates the sign types from $E$.

Call $i$ an admissible omission when the other two $a$ vectors are independent. For each such $i$, (3) hides all invariant quadratic forms supported on $V_i^\perp$ that vanish at the two other points. Write $\mathcal L_i$ for this subspace of quadratic parts. Its dimension is at least three. If $V_i$ is missing a sign copy or has fewer than two $E$ copies, the unrestricted dimension on $V_i^\perp$ increases from five to at least seven, so $\dim\mathcal L_i\ge5$. We may therefore assume every admissibly omitted orbit has the full six dimensions.

**Reduction to one configuration.** If all three omissions are admissible and the ambiguity has dimension at most three, all three spaces $\mathcal L_i$ must coincide and have dimension three. Each common form then annihilates all three orbit spans, impossible by the spanning hypothesis. Otherwise, after relabeling, $a(x_2)$ and $a(x_3)$ are collinear and $a(x_1)$ is independent of this line. A zero $a$ vector would have given an admissible omission of deficient dimension, so both vectors on the line are nonzero. Omissions 2 and 3 are admissible.

If the $E$ copy spaces of $V_2$ and $V_3$ differ, their sum uses at least three $E$ copies. The complement of $V_2+V_3$ then has at most one copy of each of $A_1,A_2,E$, with at most three independent invariant quadratic forms. The additional requirement to vanish at $x_1$ is nontrivial because its $A_1$ projection has a component in this complement. Hence $\dim(\mathcal L_2\cap\mathcal L_3)\le2$ and the sum of the two ambiguity spaces has dimension at least four.

If the $E$ spaces agree and $b(x_2),b(x_3)$ are collinear, then $V_2=V_3$. Invariant forms on their common complement have dimension five. Requiring just the value at $x_1$ to vanish leaves at least four forms. Multiplication by $1-\ell$ with an invariant $\ell(x_1)=1$ hides them as in (3).

**Remaining case.** The two $E$ spaces agree and $b(x_2),b(x_3)$ are independent. Split the $E$ copy coordinates into the common space and its orthogonal complement. Write their respective $2\times2$ coordinate matrices as $W(x),Y(x)$. Then $Y(x_2)=Y(x_3)=0$, both $W(x_2)$ and $W(x_3)$ are invertible, and $Y(x_1)$ is invertible by spanning. Choose an invariant linear form $u$ with $u(x_1)=1$ and $u(x_2)=u(x_3)=0$.

For any $2\times2$ real matrix $S$ put

$$
q_S(x)=\langle Y(x), S W(x)\rangle_F,\qquad
Q_S(x)=q_S(x)-q_S(x_1)u(x)^2 .
$$

The quadratic form $Q_S$ vanishes at all three points. At $x_i$ for $i=2,3$ only its $Y$ derivative survives and equals $S W(x_i)$. Let $\beta_2,\beta_3$ be the linear forms dual to $b(x_2),b(x_3)$. Write $J$ for a quarter-turn matrix and choose $L_i$ by $L_i W(x_i)J=-S W(x_i)$. The cubic

$$
C_S(x)=\sum_{i=2,3}\beta_i(b(x))\,\langle Y(x),L_i W(x)J\rangle_F
$$

is invariant. Indeed the two-dimensional representation acts on both matrices on the right by an orthogonal matrix $R$, and $RJR^\top=(\det R)J$. The determinant is the character of $A_2$, so the two signs cancel. At $x_2,x_3$ this cubic has zero value and cancels precisely the $Y$ derivative of $Q_S$. All its coefficients depend linearly on $S$.

It remains to correct the first point by adding $uD$ for some invariant homogeneous quadratic $D$ vanishing at $x_2,x_3$. This addition preserves both previous zero gradients. Set $p=(Q_S+C_S)(x_1)$ and $r=\nabla(Q_S+C_S)(x_1)$. The condition

$$
\nabla D(x_1)=-r+p\nabla u
\tag{6}
$$

suffices. Indeed $x_1^\top r=3p$ since $Q_S(x_1)=0$, so Euler's identity gives $D(x_1)=-p$. The value and gradient at $x_1$ then vanish as required.

The space of attainable left sides in (6) has codimension at most three in dimension twelve. Before imposing the two value constraints on $D$, the $A_1$ block supplies two gradient dimensions because $a(x_1)\ne0$. The $E$ block supplies seven. In fact a symmetric $4\times4$ matrix acting on the two independent columns of $Z(x_1)$ has a kernel of dimension three in the space of ten symmetric matrices, given by forms supported on the two-dimensional complement. The $A_2$ block supplies two more dimensions if $b(x_1)\ne0$.

* If $b(x_1)\ne0$, the initial rank is eleven. A square of a linear form on $A_1$ annihilating $a(x_1)$ can change at least one of the two constrained values without changing the gradient at $x_1$. Imposing the two values thus reduces the rank by at most one.
* If $b(x_1)=0$, the initial rank is nine. The two squares $\beta_i(b(x))^2$ adjust both values independently with zero gradient at $x_1$, so the rank remains nine.

As the right side of (6) depends linearly on four entries of $S$, some nonzero $S$ satisfies the resulting at most three linear constraints. The polynomial $Q_S+C_S+uD$ then has invisible quadratic part $Q_S$. Its nonzero cross block between $W$ and $Y$ prevents support on $V_2^\perp$. It therefore adds one independent ambiguity to the at least three in $\mathcal L_2$. This proves the theorem.

The spanning condition matters to this proof. It also states the natural requirement that the same points, if used as exact product directions, would suffice for the whole Hessian. No optimum is asserted here for an intentionally nonspanning three-point design.

## 7. Scope

The count concerns an oracle for an invariant scalar function with arbitrary invariant jets. The lower bounds are polynomial counterexamples in that class. A more restrictive electronic model, a certified positive lower bound on other sectors, direct analytic derivatives or extra response data may change the question. A label attached to an equilibrium geometry alone does not guarantee energy and gradient covariance at displaced geometries. For a finite grid the symmetry, branch choice and all derivative terms need to be consistent over the displacements. A first-order saddle also requires stationarity and the correct treatment of rigid motions.

The packing of direct products has a literature precedent cited in Section 1. The one-sided conclusions here are derived explicitly from polynomial interpolation, the regular representation and self-adjointness. They make no assertion of literature priority or measured computational speedup.
