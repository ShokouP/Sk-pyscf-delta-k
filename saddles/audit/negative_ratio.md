# Bounding the ratio of two unstable curvatures from shared Ritz data

29 December 2026 · The target is $r=s_D/s_H$, where $-s_i$ is the only negative generalized eigenvalue of a force and mass pair $(F_i,G_i)$. The ratio of imaginary **frequency magnitudes** D over H is $\sqrt r$. There are two results. Section 2 gives a closed interval from the shared Ritz vectors. Section 5 characterizes the exact worst case over all compatible completions. Neither needs a lower bound on the first positive frequency.

## 1. What the record contains

Work in fixed real coordinates of dimension $n$. Each $G_i$ is known and positive definite. Each symmetric $F_i$ has one negative and $n-1$ positive eigenvalues. We know $F_H V$ for a common full-rank trial basis $V$, and the complete update $E=F_D-F_H$. The calculations below are exact-arithmetic statements. Ritz vectors $u_i$ from the **same trial space** are normalized by $u_i^TG_i u_i=1$. Assume both smallest Ritz values $-\theta_i$ are strictly negative. Then

$$
 V^T(F_i+\theta_iG_i)u_i=0,\qquad
 e_i=(F_i+\theta_iG_i)u_i,\qquad
 \theta_i\le s_i\le U_i=\theta_i+\frac{e_i^TG_i^{-1}e_i}{\theta_i}.
$$

To see the upper bound, whiten by $G_i$ and write $A=G_i^{-1/2}F_iG_i^{-1/2}$. The matrix $A(A+s_iI)$ is positive semidefinite by the one-negative assumption. Its Rayleigh quotient on the whitened Ritz vector is $\theta_i^2+e_i^TG_i^{-1}e_i-s_i\theta_i$. This also works if some other eigenvalues are zero. Any tighter verified $U_i$ can be used below.

For a pure mass change, $E=0$. The physical projection with residual rotational curvature is covered when the [transported force update](local_projection.md#2-force-update-and-the-exact-cost-in-hessian-directions) is available. If its required rotation products have never been observed, the old internal record alone generally leaves the new force update undetermined. This distinction also matters for a mass-weighted input matrix. Transform both trial spaces and their products into common coordinates before using the shared-space identities.

## 2. A closed interval exploiting cancellation

Define
$$
 \rho=\frac{\theta_D}{\theta_H},\qquad
 \delta_i=\sqrt{1-\theta_i/U_i},\qquad
 C=G_H-\rho G_D-E/\theta_H .
$$

For any cross matrix $Y$ put
$$
 \|Y\|_{HD}=\|G_H^{-1/2}Y G_D^{-1/2}\|_2,
$$
$$
 b(Y)=\delta_H\|G_H^{-1/2}Yu_D\|_2
       +\delta_D\|G_D^{-1/2}Y^Tu_H\|_2
       +\delta_H\delta_D\|Y\|_{HD}.
$$

**Theorem 1, pure mass update.** If $E=0$, use $\varepsilon=b(C)$. Then

$$
 |r-\rho|\le\varepsilon\sqrt r,\qquad
 \frac{2\rho}{\sqrt{\varepsilon^2+4\rho}+\varepsilon}
 \le \sqrt r \le
 \frac{\sqrt{\varepsilon^2+4\rho}+\varepsilon}{2}.
$$

Intersect the squared interval with $[\theta_D/U_H,U_D/\theta_H]$. If $aG_H\preceq G_D\preceq bG_H$ for $0<a\le b$, also intersect with $[1/b,1/a]$ by the negative Rayleigh quotient. In that case $\|C\|_{HD}\le\max_{\lambda\in\{a,b\}} |1-\rho\lambda|/\sqrt{\lambda}$, by simultaneous diagonalization of the two mass forms by congruence. For physically transported mass forms the atomic mass-ratio bounds apply too. Each transported mass norm squared is the minimum over additions of rigid motions, so the Cartesian bounds survive minimization. When $Cu_H=Cu_D=0$, only the **product** of the two angle errors remains.

**Proof.** Choose true negative eigenvectors $x_i$ of unit $G_i$ norm. Decompose $x_i=c_i u_i+v_i$ with $u_i^TG_i v_i=0$ and choose a sign so $c_i\ge0$. Expanding $u_i$ in a true $G_i$-orthonormal eigenbasis gives $\theta_i\le s_i c_i^2$. Therefore $c_i\ge\sqrt{\theta_i/U_i}$ and $\|v_i\|_{G_i}\le\delta_i$. Expansion and Cauchy–Schwarz give
$$
 |x_H^TYx_D-c_Hc_Du_H^TYu_D|\le b(Y).
$$

The shared Ritz equations give $u_H^TCu_D=0$, even for a known $E\ne0$. The two exact eigenvalue equations give
$$
 (r-\rho)x_H^TG_Dx_D
 =x_H^TCx_D+(1/\theta_H-1/s_H)x_H^T E x_D .
$$

For $E=0$, the common force form $F$ is negative on each $x_i$. It has negative index one, hence
$$
 |x_H^TF x_D|^2\ge s_Hs_D .
$$
Indeed the component of $x_H$ that is $F$-orthogonal to $x_D$ has nonnegative quadratic value, since otherwise their span would be negative definite. Using $Fx_D=-s_D G_Dx_D$ now yields $|x_H^TG_Dx_D|\ge 1/\sqrt r$. Substitution gives the claimed scalar inequality. Solving the two quadratic inequalities in $\sqrt r$ finishes the proof.

## 3. A known force correction

For arbitrary known $E$, define

$$
 B=b(C)+(1/\theta_H-1/U_H)\|E\|_{HD},\qquad
 \beta=1-\frac{\max(0,\lambda_{\max}(G_H^{-1/2}EG_H^{-1/2}))}{\theta_H}.
$$

If $\beta>0$, Theorem 1 holds with $\varepsilon=B/\sqrt{\beta}$. Indeed $x_H^TF_Dx_H\le-\beta s_H$, so the same reverse inequality in the form $F_D$ gives $|x_H^TG_Dx_D|\ge\sqrt{\beta/r}$. The numerator in the exact identity in Section 2 is bounded by $B$.

A separate denominator test uses
$$
 \gamma=\sqrt{\frac{\theta_H\theta_D}{U_HU_D}}\,
          |u_H^TG_Du_D|-b(G_D).
$$
If $\gamma>0$ then $|r-\rho|\le B/\gamma$ by the expansion in Section 2. One may also exchange the labels and invert the resulting positive interval. Failure of these denominator tests only prevents their use. The marginal bounds and Section 5 remain available.

## 4. Sharp example and a limit on uniform improvement

Take $V=e_1$,
$$
 F_H=F_D=\begin{pmatrix}-1&1\\1&p\end{pmatrix},\quad
 G_H=I,\quad G_D=\operatorname{diag}(2,1).
$$
The single observed column leaves $p>-1$ arbitrary by inertia. Independent root intervals give $1\le s_H\le2$ and $1/2\le s_D\le3/2$. Each interval is sharp in closure. Adding mass monotonicity gives $1/2\le r\le1$.

Here $\rho=1/2$, $C=\operatorname{diag}(0,1/2)$ and both linear angle terms vanish. With $\delta_H^2=1/2$ and $\delta_D^2=2/3$, one gets $\varepsilon=1/\sqrt{12}$. The upper endpoint for $r$ is exactly $3/4$. Taking $p\downarrow-1$ gives $(s_H,s_D)\to(2,3/2)$ and taking $p\to\infty$ gives $(1,1/2)$. These limits follow directly from the two-by-two characteristic equations. Thus the exact ratio range in closure is **$[1/2,3/4]$**. Unchanged positive spectator directions can be appended.

Strict improvement is impossible for all records. Keep $V=e_1$ and $G_H=I$. Change both off-diagonal entries of $F$ to $1/3$, take $p>-1/9$ and put $G_D=I+ww^T/2$ with $w=(1,-1)^T$. This rank-one mass increase doubles one mass eigenvalue. Since $G_De_1=(3/2,-1/2)^T$, the observed force column equals $-2G_De_1/3$, so $s_D=2/3$ exactly for every completion. The sharp H interval has endpoints $1$ and $10/9$, obtained as $p\to\infty$ and $p\downarrow-1/9$. Independent bounds already give the sharp ratio range $[3/5,2/3]$ in closure.

## 5. Exact extrema over all completions

Assume an orthonormal basis adapted to the trial space and its Euclidean complement. In these coordinates write
$$
 F_i=\begin{pmatrix}T_i&C_i^T\\ C_i&P+D_i\end{pmatrix},\qquad
 G_i=\begin{pmatrix}M_i&N_i^T\\N_i&R_i\end{pmatrix}.
$$
Only the common symmetric block $P$ is unknown. Set $D_H=0$ and take $D_D$ from $E$. The negative Ritz values ensure that each $T_i$ is invertible with one negative eigenvalue. For the full form, the orthogonal complement in the force metric of a negative vector is positive definite. The same therefore holds on its trial-space intersection.

By Schur complementation the admissible completions are precisely
$$
 P\succ B_i=C_iT_i^{-1}C_i^T-D_i,\quad i=H,D.
$$

**Sharper single-root option.** The smallest permissible force form for assignment $i$ in the closure of its own constraint is
$$
 F_{i,*}=F_iV(V^TF_iV)^{-1}V^TF_i .
$$
Its negative root magnitude in metric $G_i$ is an upper bound on $s_i$ computable from the record. It is no larger than the residual bound in Section 1, since this rank-limited form has the same trial products, one negative eigenvalue and all others nonnegative. For a common force matrix both lower constraints coincide, so each marginal upper endpoint is approached by $P=B_H+\eta I$ as $\eta\downarrow0$. The lower Ritz endpoints follow by taking $P$ to positive infinity.

**Theorem 2, ratio feasibility.** A full trial space already determines $r$. Otherwise, for a proposed upper bound $a\ge\rho$, define for $t>\theta_i$
$$
 L_i(t)=(C_i+tN_i)(T_i+tM_i)^{-1}(C_i+tN_i)^T-D_i-tR_i .
$$
There exists an admissible completion with $r>a$ **if and only if** some $\theta_H<t<U_D/a$ and some unit vector $x$ in the unobserved block satisfy
$$
 x^TL_D(at)x>
 \max\{x^TL_H(t)x,\ x^TB_Hx,\ x^TB_Dx\}.
$$
Any verified $U_D$ may be used. Bounds below $\rho$ fail by taking $P$ to positive infinity. Exchange labels to obtain the infimum.

**Proof.** A strict violation means some $t$ lies strictly between $s_H$ and $s_D/a$. Since $at>\theta_D$, both shifted trial blocks are positive definite. Their Schur complements require $P\succ L_H(t)$ and a negative direction of $P-L_D(at)$, in addition to the two admissibility constraints. This gives the inequality. Conversely, choose a scalar $p$ strictly between the displayed maximum and the left side. Set $P=p\,xx^T+\mu(I-xx^T)$. For sufficiently large finite $\mu$ all three required strict lower bounds hold, by a Schur complement on the positive $x$ entry of each difference. The D shift is still negative along $x$ in its Schur complement. This proves sufficiency. Only **one unobserved direction** and one finite scalar are needed to witness a violation, while the remaining stiffness can be arbitrarily large.

### Two scalar searches for a common force

When $B_H=B_D=B$, the fixed-$t$ test is exactly

$$
 \min_{0\le\alpha\le1}\lambda_{\max}
 \big(L_D(at)-\alpha L_H(t)-(1-\alpha)B\big)>0 .
$$

This is the two-homogeneous-form alternative related to [Dines, *On the mapping of quadratic forms* (1941), pp. 494–498](https://doi.org/10.1090/S0002-9904-1941-07494-X). A direct proof follows. A common strict witness gives strict positivity for every convex combination. Conversely the top eigenvalue is the maximum of affine functions of $\alpha$ over unit vectors. At a minimum in the interior, the slopes of maximizing vectors straddle zero. At the left endpoint one such slope is nonnegative, and at the right endpoint one is nonpositive. These facts follow by taking maximizers at nearby parameters and passing to subsequences on the compact sphere. In the interior a zero slope is attained by a vector in the top eigenspace, since a quadratic form takes every value between its extreme Rayleigh quotients there. In each case that vector makes both endpoint forms positive.

For a rigorous upper certificate on a subinterval $[l,u]$ of trial thresholds, it suffices to find $\alpha\in[0,1]$ such that
$$
 L_D(al)\preceq\alpha L_H(u)+(1-\alpha)B .
$$
Each $L_i$ decreases in the positive-definite trial range because the negative of its quadratic form is the minimum of the shifted quadratic over trial coordinates with the complement fixed and $P=0$. Use this subinterval test only where the displayed inverses exist. In particular $l=\theta_H$ is allowed when $a>\rho$ and $u>\theta_H$. With two distinct admissibility matrices, convex combinations of all three lower bounds remain sufficient to exclude a violation. The exact criterion in that case is the original vector inequality.

For a pure sparse mass change, first whiten $G_H$ and take $G_D=I+UJU^T$ in those coordinates. In the trial complement, all non-scalar terms in the fixed-$t$ matrix are supported on the span of the columns of $C_H=C_D$ and the complement rows of $U$. On the orthogonal remainder the matrix is simply $t(\alpha-a)I$. This reduces the eigenvalue tests to the recorded and changed directions plus a scalar. No additional force products are needed.

## Scope

The closed interval is cheap and can be exact. The completion theorem describes the sharp worst case under the stated data and inertia promises. Added constraints such as exact spatial symmetry, a norm bound on the hidden block or additional force products may reduce the admissible set. The formulas address unstable curvatures alone. Signs of a complete kinetic isotope effect also depend on the stable modes and other partition factors. All examples above are analytic. No molecular calculation or timing enters this note.

Text licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
