# Sparse isotope changes when rigid rotations have residual curvature

29 December 2026 · An exact update on a fixed reference coordinate space. The same Cartesian force matrix is used before and after an isotope change. Neither stationarity nor a continuous rotational nullspace is assumed. The result applies to an arbitrary noncollinear geometry, including the minimum and first-order saddle in a [gas-phase harmonic rate ratio](kie.md).

**Main result.** For $k$ changed atoms on a translation-invariant grid, the projected force matrix changes by rank at most six, and every shifted generalized eigenvalue pencil changes by rank at most $3k+3$. For one changed atom the two bounds improve to four and five. The exact number of extra full Hessian-vector responses needed for the new internal form, given the old one, is the dimension of the induced rotational corrections. This number is at most two for one atom and at most three across any family of isotope assignments at the same geometry. These query counts concern arbitrary symmetric matrices with known translation zeros. Additional information about the force matrix can reduce them.

## 1. The physical projection on fixed coordinates

Take $n$ atoms at fixed noncollinear positions $p_i$, with $d=3n-6$. Write $R$ for the $3n\times6$ rigid displacement matrix with blocks $v_i=t+\omega\times p_i$ about a fixed origin. Let $M$ be the positive diagonal Cartesian mass matrix. Choose a fixed full-rank $B$ with $d$ columns satisfying $R^TMB=0$. The desired internal space is the mass-orthogonal complement of the rigid displacements, as in the small-displacement convention associated with [Eckart (1935), Phys. Rev. 47, 552](https://doi.org/10.1103/PhysRev.47.552).

Let $K=K^T$ be the Cartesian force matrix, $F=B^TKB$, $G=B^TMB$ and $C=R^TMR$. A prime denotes the new isotope assignment. Let $E$ select the $3k$ changed Cartesian coordinates, with one column per coordinate, and let $\Delta$ be the diagonal matrix of **nonzero** mass changes, each repeated three times. Changes of both signs are allowed, with all final masses positive. Set

$$
 M'=M+E\Delta E^T,\quad L=E^TB,\quad U=R^TE,\quad
 C'=C+U\Delta U^T,\quad X=-C'^{-1}U\Delta L .
$$

**Projection identity.** The exact new internal basis in the same $d$ coordinates is

$$
 B'=B+RX .
$$

Indeed $R^TM'B'=U\Delta L+C'X=0$. The columns remain independent since $[B',R]$ differs from $[B,R]$ by a unit triangular change of basis. Equivalently, each displacement retains its class modulo rigid motions and gets the unique correction placing it in the new internal space. A further basis normalization is unnecessary.

**Mass update.** Substitution gives the Schur complement

$$
 G'=B'^TM'B'=G+L^T D L,\qquad
 D=\Delta-\Delta U^TC'^{-1}U\Delta
   =(\Delta^{-1}+U^TC^{-1}U)^{-1}.
$$

The inverse exists by the determinant identity for $C'$ relative to $C$. The equality follows by multiplication. The update has rank at most $q=\operatorname{rank} L$. For all mass changes of one sign the rank equals $q$. For positive changes $D$ is positive definite. For negative changes the first expression for $D$ is a negative definite matrix minus a positive semidefinite matrix. The mixed-sign case needs only the upper bound.

Two useful checks require no eigensolve.

1. $q=3k-6+\operatorname{rank} R_{\rm unchanged}$, where the subscript selects atom rows. In fact $L^Ta=0$ exactly when $Ea$ lies in $\operatorname{range}(MR)$, and the rigid coefficient vector must vanish in displacement on the unchanged atoms. This gives nullity $6-\operatorname{rank}R_{\rm unchanged}$. Hence $q=3k$ when the unchanged atoms are noncollinear.
2. Comparing the determinants of the two block diagonal mass Grams in the bases $[B,R]$ and $[B',R]$ gives
$$
 \frac{\det G'}{\det G}=\frac{\det M'}{\det M}\frac{\det C}{\det C'},\qquad
 \det C=\left(\sum_i m_i\right)^3\det I_c .
$$
Here $I_c$ is the inertia tensor about the mass center. Shifting the rotation origin to that center is a determinant-one shear and makes the rigid Gram block diagonal.

## 2. Force update and the exact cost in Hessian directions

The complete expansion is
$$
 F'=F+B^TKRX+X^TR^TKB+X^TR^TKRX .
$$

By default suppose the three uniform translations are known zero columns of $K$. Delete only the translation part of $RX$ in this force expansion and call the resulting rotation displacement matrix $Y$. Retain **all** of $RX$ in the mass calculation. If the grid also violates translational invariance, use $Y=RX$ throughout the force expansion. If all rigid columns vanish, use $Y=0$.

The rotation coefficients in $X$ have a useful form. For $v=Bz$, the angular correction $\omega$ solves

$$
 I_{c'}'\,\omega=-\sum_{i\ {\rm changed}}\Delta m_i(p_i-c')\times v_i ,
$$

where $c'$ and $I_{c'}'$ use the new masses. This follows by taking torques about $c'$. Reference displacements have zero old mass mean and torque, so the old-mass term also vanishes about $c'$. The added translation contributes no new-mass torque about $c'$. Thus $\ell=\operatorname{rank}Y$ is at most three with translation zeros. A single changed site contributes at most two, or zero if at the mass center. If $q=3$ for that site and it is off center, the rank is exactly two. Without translation zeros $\ell\le\min(6,q)$.

Choose $Z$ with $q$ independent rows spanning the row space of $L$, and factor $L=JZ$. Since $Y$ factors through $L$, write $Y=WAZ$, where $W$ has $\ell$ independent columns spanning the correction directions and $A$ has $\ell$ independent rows. Request $Kw$ for the columns of $W$. These are infinitesimal rigid motions, which can be taken as pure rotations when translation columns vanish. Define

$$
 D_q=J^TDJ,\quad V=B^TKW,\quad H=W^TKW,\quad
 P(z)=F-zG,\quad P'(z)=F'-zG'.
$$

Then the following pencil update holds for every real or complex $z$.

$$
 P'(z)=P(z)+T_0\,J_z\,T_0^T,\qquad T_0=[Z^T,\ V],\qquad
 J_z=\begin{pmatrix}
 A^THA-zD_q&A^T\\ A&0
 \end{pmatrix}.
$$

In particular,

$$
 \operatorname{rank}(F'-F)\le\min(d,2\ell),\qquad
 \operatorname{rank}(P'(z)-P(z))\le\min(d,q+\ell).
$$

The first bound follows by using $[Z^TA^T,V]$ at zero shift, with middle matrix $\left(\begin{smallmatrix}H&I\\I&0\end{smallmatrix}\right)$. The bounds $2\ell$ and $q+\ell$ can both be attained when $d\ge q+\ell$ and mass changes have one sign. Choose the free cross block $V$ independent of the columns of $Z^T$ in a basis extending $[B,W]$ and the known zero directions. The zero-shift middle matrix is invertible. For $z\ne0$, a null vector $(x,y)$ of $J_z$ would satisfy $Ax=0$ and $-z x^*D_qx=0$, so definiteness gives $x=0$ and then $y=0$.

**Query lower bound and counterexample.** Assume a deterministic procedure knows the old form $F$, even all of $KB$, and may ask for arbitrary full products $Ku$. Only the specified zero columns and symmetry of $K$ are promised. Run it on a matrix $K_0$ with $F=I$ and all rigid columns zero. With fewer than $\ell$ queries there is a vector $w$ orthogonal to $B$, all promised zero directions and all queried vectors, with $b=Y^Tw\ne0$. Indeed the columns of $W$ have dimension $\ell$ even modulo $B$ and the promised zero directions. Fewer vectors cannot span them there. The entire adaptive transcript agrees for

$$
 K_\alpha=K_0+\alpha ww^T .
$$

Yet $F'_\alpha=I+\alpha bb^T$. For $\alpha<-1/\|b\|^2$ the new form has one negative mode while the reference remains positive definite. For small positive $\alpha$ both stay positive definite and the new determinant changes. This proves necessity and sufficiency for exact recovery of the new form. The same argument applied to the span of corrections over a family gives the joint query count. If a Cartesian Hessian is already stored, these products require no new electronic calculations.

This lower bound does not impose molecular point-group relations, known residual bounds or exact rotational covariance of the underlying potential. For an exactly rotation-invariant differentiable energy, differentiating gradient covariance gives $K(\Omega p)=\Omega\nabla E$ for each skew rotation generator acting on every atom. That extra identity can supply the products even at a nonstationary point. It requires justification for a finite grid.

## 3. Determinants and inertia, including old eigenvalues

For $P(z)$ invertible put $r=q+\ell$ and $J=J_z$. The determinant identity is

$$
 \frac{\det P'(z)}{\det P(z)}
 =\det(I_r+J T_0^TP(z)^{-1}T_0).
$$

This follows by eliminating either block from the matrix with block rows $[P,T_0]$ and $[-JT_0^T,I_r]$. The bordered determinant still gives $\det P'$ at a pole of the ratio. If the old generalized modes $u_i$ are $G$-orthonormal, the compressed resolvent is the sum of $(T_0^Tu_i)(T_0^Tu_i)^T/(\lambda_i-z)$ over old modes. The basis and projections can thus be reused at many shifts.

For real $z$, let $\mathcal I$ count negative, zero and positive eigenvalues in that order. No invertibility of $J$ is required. Define

$$
 \mathcal B=\begin{pmatrix}
 P&T_0&0\\
 T_0^T&0&I_r\\
 0&I_r&J
 \end{pmatrix}.
$$

The lower two-by-two block has inertia $(r,0,r)$ by a shear, and inverse $\left(\begin{smallmatrix}-J&I\\ I&0\end{smallmatrix}\right)$. Its Schur complement is $P'$. Therefore

$$
 \mathcal I(P')=\mathcal I(\mathcal B)-(r,0,r).
$$

When $P$ is invertible, eliminating it first replaces $\mathcal I(\mathcal B)$ by

$$
 \mathcal I(P)+\mathcal I
 \begin{pmatrix}
 -T_0^TP^{-1}T_0&I_r\\ I_r&J
 \end{pmatrix}.
$$

These are direct congruences, the inertia additivity of [Haynsworth (1968), pp. 73–81](https://doi.org/10.1016/0024-3795(68)90050-5). At a singular reference shift one can eliminate only the nonsingular part and retain its null block in the border. Positive definiteness of $G'$ makes the negative and zero counts precisely the number of new roots below and at $z$. At zero require $(0,0,d)$ for a minimum or $(1,0,d-1)$ for an isolated first-order saddle. Never infer this from the old count alone.

**Sharper counting bound.** The two pencils agree as restricted bilinear forms on $\ker Z$, of codimension $q$. For any real threshold $x$, a maximal positive subspace for $P(x)$ loses at most $q$ dimensions upon intersection with this kernel. Those dimensions that remain are positive for $P'(x)$. Reversing roles gives
$$
 \left|\#\{\lambda_i'>x\}-\#\{\lambda_i>x\}\right|\le q .
$$
The argument also applies to negative counts. It is independent of the possibly larger rank of the full pencil update.

## 4. Positive harmonic determinants and a truncation bound

Assume the two assignments have matching admissible inertia and no internal zeros. Write $\tau>0$ for the common conversion from $\sqrt{\lambda}$ to $h\nu/(k_BT)$, and let $p$ be the common positive count. Define
$$
 D_+(t)=\prod_{\lambda_i>0}(t+\lambda_i).
$$
For a minimum this is $\det P(-t)/\det G$. For a first-order saddle with negative root $-a$ divide that expression by $t-a$. At $t=a$ use polynomial cancellation, equivalently the derivative of $\det P(-t)/\det G$ with respect to $t$. The apparent singularity at the omitted mode must be removed before taking logs. Apply the same rule separately to the new assignment.

The oscillator partition function is $Q_v=\prod_{\lambda_i>0}[2\sinh(\tau\sqrt{\lambda_i}/2)]^{-1}$. By the [hyperbolic sine product, DLMF 4.36.1](https://dlmf.nist.gov/4.36.E1), with $t_j=(2\pi j/\tau)^2$,

$$
 \log\frac{Q'_v}{Q_v}
 =-\frac12\log\frac{D'_+(0)}{D_+(0)}
  -\sum_{j\ge1}\log\frac{D'_+(t_j)}{D_+(t_j)} .
$$

Here the prime means the new assignment. The equal positive counts cancel the factors $\tau^p$ and $t_j^p$. The positive roots can alternatively be obtained directly from inertia searches.

Let $\Lambda$ bound all positive eigenvalues in both assignments, and $s=\min(q,p)$. If $N(x)$ counts roots above $x$, then for $t>0$ the log determinant ratio is $\int_0^\Lambda (N'(x)-N(x))/(t+x)\,dx$. Thus the tail after $J\ge1$ terms is at most $s\Lambda\tau^2/(4\pi^2J)$ in absolute value. A sharper approximation adds the following correction to the truncated **log partition ratio**.

$$
 -\Delta_1\left(\frac{\tau^2}{24}-\sum_{j=1}^{J}\frac1{t_j}\right),
 \qquad \Delta_1=\sum_{\lambda_i'>0}\lambda_i'-\sum_{\lambda_i>0}\lambda_i .
$$

Its remaining error is at most
$$
 \frac{s\Lambda^2\tau^4}{96\pi^4 J^3}.
$$

Indeed $\Delta_1$ is the integral of the count difference. Replacing $1/(t+x)$ by $1/t$ costs at most $s\Lambda^2/(2t^2)$ per term. The sum of $j^{-4}$ beyond $J$ is at most $1/(3J^3)$ and $\sum_j1/t_j=\tau^2/24$ follows from the quadratic coefficient of the same sine product. The trace of $G^{-1}F$ gives the positive sum after adding $a$ at a saddle. The trace difference can use the low-rank identity

$$
 G'^{-1}F'-G^{-1}F=G'^{-1}\big[(F'-F)-(G'-G)G^{-1}F\big].
$$

These tail estimates concern exact determinants. Arithmetic errors and errors in the supplied frequencies or force matrix need separate bounds.

## 5. Rigid limit and a finite-grid diagnostic

Let $Q$ include classical translation and rotation as well as positive harmonic modes. Up to isotope-independent factors the classical prefactor is $\sqrt{\det C}$. Put $a=1$ at a minimum and $a=|\lambda_-|$ at a saddle. In the high-temperature limit $\tau\to0$, the product correction tends to one and $D_+(0)=|\det F|/(a\det G)$. The Gram identity in Section 1 gives

$$
 \lim_{T\to\infty}\left(\frac{Q'}Q\right)^2
 =\frac{\det M'}{\det M}
 \left|\frac{\det F}{\det F'}\right|\frac{a'}a .
$$

For a reaction with matching isotope substitutions in the reactants and saddle, the atomic mass factors cancel. With one changed reactant $R$ and a saddle $S$, the high-temperature rate ratio divided by the imaginary-frequency magnitude ratio is therefore

$$
 \lim_{T\to\infty}\frac{k'/k}{\sqrt{a'_S/a_S}}
 =\sqrt{\left|\frac{\det F_S\det F'_R}{\det F'_S\det F_R}\right|}.
$$

This identifies the projection contribution to the [high-temperature diagnostic](kie.md#high-temperature-diagnostic) in a common Cartesian model. To read it as H over D, take D as reference. The determinant ratio uses the **same** coordinates transported by $B'=B+RX$ within each species. Independent orthonormalizations introduce extra basis determinants unless handled consistently.

If $KR=0$ then $F'=F$, the inertia is unchanged, all additional force queries disappear and the correction is exactly one. A measured correction of one alone cannot prove rotational invariance, since determinant effects may cancel. A nonzero correction by itself does not identify the source of a residual. The analysis is algebraic and includes no molecular data, timing or numerical experiment.

Text licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
