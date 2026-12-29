# Exact storage of internal force constants across isotopes

29 December 2026 · A fixed-geometry result for the class of force matrices reconstructed in [the halide audit](halide.md). The target is the **entire internal bilinear form for each specified mass assignment**. This suffices to recompute normal modes or harmonic partition functions in a supplied mass metric. A scalar rate ratio alone poses a different compression problem.

## 1. Model and result

Take $n=5$ or $6$. Carbon and one or two terminal atoms occupy distinct points $z_j e$ on the threefold axis, with unit vector $e$. Three H sites are at $z_*e+r u_i$, where $r>0$ and $u_i$ are transverse unit vectors spaced by $120^\circ$. The geometry, labels, axes, positive masses and requested assignments are known to both encoder and decoder at no storage cost. The H and D masses are $h\ne d$. The two standard assignments put $h$ or $d$ on **all three** H sites and keep all axial masses fixed.

One real symmetric Cartesian force matrix annihilates uniform translations and is invariant under the six operations of $C_{3v}$. These are the only imposed linear constraints. In particular its rotation columns can be nonzero. The same matrix is used for all isotope assignments. For each assignment take the mass-orthogonal complement of the six rigid motions at this geometry. Only within-assignment bilinear values are requested. No mixed H-to-D pairing is requested.

**Theorem.** The minimum number of exact real coordinates is the same for linear encoders and continuous encoders, even allowing an arbitrary decoder.

| Information required | Five atoms | Six atoms |
|---|---:|---:|
| Full translation-free invariant matrix | 17 | 26 |
| One of the two uniform methyl masses | 12 | 20 |
| Both uniform methyl masses | **15** | **24** |
| Both plus a third distinct transverse constraint from a terminal isotope | 16 | 25 |
| Both plus one singly deuterated assignment | **17** | **26** |

A terminal change that repeats either transverse constraint leaves the count at 15 or 24. Section 4 gives an exact test. For two independently variable matrices, one of each size, the two standard assignments together require **39** reals instead of the 43 for full recovery. The theorem counts real coordinates. It gives no bit bound, numerical conditioning guarantee or gradient-query lower bound.

## 2. Translation quotient and angular constraints

Work on $V=\mathbb R^{3n}/T$, where $T$ denotes uniform translations. For masses $m_i$ let $c_m=\sum_i m_i p_i/\sum_i m_i$ be the center of mass at positions $p_i$. Define

$$
L_m(v)=\sum_i m_i(p_i-c_m)\times v_i,\quad
Z_m=e\cdot L_m,\qquad B_m=(I-ee^T)L_m .
$$

The sum defining $L_m$ is unchanged by adding a translation to $v$. Each quotient vector has a unique representative of zero mass mean. Its mass inner product with the infinitesimal rotation $\omega\times(p_i-c_m)$ equals $\omega\cdot L_m(v)$. Hence the desired internal space in $V$ is exactly $W_m=\ker L_m$. This is the linear rigid-motion separation associated with [Eckart, Phys. Rev. 47, 552 (1935)](https://doi.org/10.1103/PhysRev.47.552). Here the orthogonality is a projection convention even if a discrete force matrix fails continuous rotational invariance.

Let $A_1$ be the trivial representation, $A_2$ the reflection sign, and $E$ the ordinary transverse plane. The three H labels transform as $A_1+E$ and a Cartesian displacement as $A_1+E$. Their tensor product gives $2A_1+A_2+3E$, since $E\otimes E$ splits into trace, antisymmetric and symmetric traceless matrices. The last plane has doubled angle, equivalent to $E$ on the threefold group. Each axial atom adds $A_1+E$ and translations remove one such copy. Consequently

$$
 V=aA_1+A_2+bE,\qquad a=n-2,\quad b=n-1.
$$

Reflection and threefold rotation together force every commuting endomorphism of $E$ to be scalar. Neither one-dimensional representation occurs in $E$. Thus an invariant symmetric form consists of symmetric blocks of sizes $a,1,b$, with the last tensored by the two-dimensional identity. The full count is $a(a+1)/2+1+b(b+1)/2$.

For a uniform methyl mass $s$ the center lies at $z_m e$. The axial coordinate $Z_m$ spans the single $A_2$ covector and $Z_m/s$ is independent of the axial masses. The transverse axial-vector representation is equivalent to $E$ via a fixed quarter turn. In common coordinates $B_m/s$ therefore acts by a single row $\ell_m$ in the multiplicity space $\mathbb R^b$ on each component of $E$. More explicitly, writing $v_{i,\perp}$ and $v_{i,z}$ for transverse and axial parts,

$$
\frac{B_m(v)}{s}=e\times
\left[
 (z_*-z_m)\sum_{i\in H}v_{i,\perp}
 - r\sum_{i\in H}u_i v_{i,z}
 +\sum_{j\ {\rm axial}}\frac{m_j}{s}(z_j-z_m)v_{j,\perp}
\right].
$$

The nonzero coefficient of an H axial displacement fixes the normalization. Two such rows are proportional precisely when their center heights agree and all their axial coefficients $(m_j/s)(z_j-z_m)$ agree. These comparisons can be made before quotienting because the maps already kill translations. In particular $\ell_H$ and $\ell_D$ are independent. Even if their center heights coincide, at least one fixed axial atom is away from the common center and its coefficient changes.

## 3. The exact kernel and the storage bound

A uniform assignment retains the full $A_1$ block, drops $A_2$ and restricts the symmetric $b$-block to $\ker\ell_m$. Hence one assignment costs $a(a+1)/2+(b-1)b/2$ reals. For the pair choose coordinates on $\mathbb R^b$ beginning with $x_1=\ell_H$ and $x_2=\ell_D$. Restriction to $x_1=0$ and $x_2=0$ reveals every quadratic coefficient except that of $x_1x_2$. Polarization gives exactly the same criterion for bilinear forms. Thus the common kernel is precisely the span of the polarizations of

$$
 Q_z(v)=Z_H(v)^2,\qquad Q_t(v)=B_H(v)\cdot B_D(v).
$$

Both vanish on each requested space. The two independent missing coordinates are in different blocks. An explicit linear encoder keeps the $A_1$ triangle and every entry of the transformed $b$-triangle except $(1,2)$. A decoder can set omitted entries to zero and restrict the resulting representative to the requested spaces. Cross-assignment bilinear values can depend on the omitted transverse coefficient.

In general the required rank $k$ is the full dimension minus the common kernel dimension. Restrict any successful encoder to a $k$-dimensional linear complement of this kernel. Distinct inputs there have distinct targets. With fewer than $k$ output reals, a continuous encoder on its unit sphere could be padded by zeros to a map $S^{k-1}\to\mathbb R^{k-1}$. The [Borsuk–Ulam antipodal theorem, Borsuk (1933), pp. 177–190](https://doi.org/10.4064/fm-20-1-177-190) forces equal outputs at an antipodal pair, a contradiction. The same argument works on a sufficiently small sphere about any interior point of a promised open class. It does not bound unrestricted discontinuous encodings.

## 4. Terminal isotope changes

The axial blind coordinate persists for every assignment keeping the three methyl masses equal. The transverse product $x_1x_2$ vanishes on a third hyperplane only when that hyperplane is one of the first two. Indeed a real vector space cannot be the union of two proper linear subspaces. The coefficient test in Section 2 therefore decides every case.

For example, retain the H assignment and change terminal mass $t$ to $t'\ne t$. The new row agrees with the old H row exactly when this terminal was at the H center of mass. Agreement with the old D row requires every unchanged axial atom to lie at the common center, since $h\ne d$. For six atoms that is impossible. For five it holds exactly when the D center lies at C and $t'/t=h/d$. In that case the new mass moments about C are scaled by $h/d$ relative to the D assignment, giving the same center and row. Interchange H and D for a change made on the D assignment.

Thus a strictly outermost terminal, beyond the axial projections of all other sites, gives a third row unless the exceptional cross-assignment coincidence applies. If both H and D assignments are added for such a changed terminal, at least one gives a third row since $h/d$ and $d/h$ differ. No collection of uniform methyl assignments can reveal $Q_z$.

## 5. One singly deuterated assignment suffices

Put D at site 1 and H at sites 2 and 3. Write $S$ for these masses. We exhibit two displacements in $W_S$. In each construction choose velocities on two distinct axial sites to enforce both zero $S$ mass mean and zero transverse $S$ torque about the origin. This is always possible. Their transverse mass-weighted velocities have prescribed sum and prescribed height-weighted sum, a two-by-two system with determinant equal to the height difference. Their axial velocities can realize any remaining axial sum. They contribute zero axial torque. Other axial sites can be left fixed.

First take $v_1=v_2=e$, $v_3=0$. All methyl axial torques vanish. The adjusted displacement belongs to $W_S$. Switching from $S$ to H or D changes the total mass-weighted velocity only along $e$. The centers for H and D are on the axis, so no center correction to angular momentum arises. Relative to zero $S$ torque about the origin we get

$$
 B_H=(h-d)r\,u_1\times e,\qquad
 B_D=(d-h)r\,u_2\times e .
$$

Thus $Q_z=0$ and $Q_t=(d-h)^2r^2/2>0$ because $u_1\cdot u_2=-1/2$. Any still invisible linear combination must have zero transverse coefficient.

Next take $v_1=e\times u_1$, $v_2=-(d/h)e\times u_2$, $v_3=0$. The axial $S$ torques cancel. After the same axial-site adjustment this vector is internal for $S$, while $Z_H=(h-d)r\ne0$. The remaining coefficient must vanish too. The force matrix retains the original discrete symmetry even though the mass metric for $S$ breaks it.

## 6. Scope

The counts assume a noncollapsed H triangle, distinct axial sites, unequal methyl isotope masses and a common matrix. Equal methyl masses give only one constraint. Distorted geometries, isotope-dependent electronic force matrices or additional symmetry require a different domain count. If an exact continuous rotation kernel is imposed, the matrix descends further to the quotient by rotations. Every $W_m$ is a complement of those rotations since the rigid inertia tensor is positive definite. One full single-mass restriction then determines all others and the invariant count becomes 12 or 20. No such identity was used in the theorem.

This is an analytic derivation. The projection and antipodal theorem are inherited tools. The joint restriction calculation and the explicit isotope witnesses above are given directly. No molecular data or numerical checks enter the argument.

Text licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
