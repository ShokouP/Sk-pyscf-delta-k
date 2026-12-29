# Isotope bounds from inexact local Hessian products

29 December 2026 · Numerical molecular vibrations · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

The [exact paired estimate](../local/BOUND.md) compares two projected Hessians with a common unobserved block. Here the products can be gradient differences with certified errors. The main requirement on temperature remains that the first nonzero thermal shift exceed an upper bound on the true negative eigenvalue magnitudes. No positive lower spectral endpoint is needed. This note targets the heavy/light **reduced frequency-product factor** of that estimate. A direct external translation and rotation calculation on a moving slice can require a separate [determinant correction](kie.md#3-corrected-frequency-product-and-rate-identity).

## 1. Observations, inertia and orthogonal projection

For each mass $i=0,1$ assume the true $d\times d$ real symmetric matrix has the form

$$
[V,Q]^\top A_i[V,Q]=
\begin{bmatrix}T_i&Z_i^\top\\ Z_i&C\end{bmatrix},
\quad V^\top V=I_p,\quad [V,Q]\text{ orthogonal}.
$$

The block $C$ is shared and unknown. Both full matrices are positive definite at a minimum, or both have exactly one negative eigenvalue and all other eigenvalues strictly positive at a saddle. This inertia is an independent hypothesis. Assume deterministic records

$$
Y_i^{\rm obs}=A_iV+N_i,\qquad \|N_i\|_F\le e_i.
$$

The bounds hold conditional on the realized $V$, including adaptively selected probes, provided the budgets hold for those probes. Use

$$
\bar T_i=\operatorname{sym}(V^\top Y_i^{\rm obs}),\quad
\widehat Z_i=Q^\top Y_i^{\rm obs},\quad
\bar Y_i=V\bar T_i+Q\widehat Z_i,\qquad
\eta_i^2=e_i^2-\|\operatorname{skew}(V^\top Y_i^{\rm obs})\|_F^2 .
\tag{1}
$$

Here $\operatorname{sym}D=(D+D^\top)/2$ and $\operatorname{skew}D=(D-D^\top)/2$. Orthogonality of symmetric and skew matrices gives

$$
\|T_i-\bar T_i\|_F^2+\|Z_i-\widehat Z_i\|_F^2\le\eta_i^2 .
$$

A negative squared budget rejects the proposed errors. The matrix $Q$ need never be formed. Products $Q\widehat Z_i=(I-VV^\top)Y_i^{\rm obs}$ suffice. The completion with blocks $\bar T_i,\widehat Z_i,C$ is exactly symmetric and preserves the same unobserved $C$. Its inertia need not agree with that of $A_i$. The thermal proof below uses the inertia of the true matrices only.

## 2. Robust bounds on each negative root

Write $-s$ for the true negative eigenvalue, suppressing $i$. For any unit $w\in\mathbb R^p$ define

$$
\theta=-w^\top\bar T w,\qquad
r^2=\|\bar Y w\|^2-\theta^2 .
$$

If $\theta>\eta$, then

$$
\boxed{\displaystyle
\theta-\eta\le s\le
\theta+\eta+\frac{r^2}{\theta-\eta}.}
\tag{2}
$$

Use a lowest eigenvector of $\bar T$ for the largest lower bound. Any valid upper bounds can be intersected. A tighter error budget for the specific column combination $Nw$ may replace $\eta$ if it applies to the symmetrized record in (1).

**Proof.** Put $v=Vw$, $y=Av$. Rayleigh–Ritz gives the lower bound and $v^\top y<0$. Since $A^2+sA\succeq0$ by the single negative eigenvalue, $s\le\|y\|^2/(-v^\top y)$. For a candidate upper bound $u>0$, this quotient is at most $u$ exactly when $\|y+(u/2)v\|\le u/2$. Inclusion of the entire observation ball in that ball requires

$$
\sqrt{(\theta-u/2)^2+r^2}+\eta\le u/2 .
$$

Solving gives the upper endpoint in (2). This endpoint is exact for the single-vector ball relaxation. No claim of joint optimality for two full noisy records is needed.

**One small generalized eigenproblem.** If $N=\bar Y^\top\bar Y-\eta^2 I$ is positive definite and $\lambda_{\min}(\bar T)<-\eta$, the best upper bound from all directions in (2) is

$$
u_*=-1/\lambda_{\min}\!\left(N^{-1/2}(\bar T+\eta I)N^{-1/2}\right).
\tag{3}
$$

Indeed the upper endpoint is $w^\top Nw/[-w^\top(\bar T+\eta I)w]$ for $w^\top(\bar T+\eta I)w<0$. Minimizing this quotient gives (3). At zero noise this agrees with the sharp single-record bound in the [exact note](../local/BOUND.md#a-sharp-upper-bound-on-each-negative-root) by the nonzero spectrum identity for reversed products. If $N$ is singular or indefinite, use (2) directly. If no direction passes the strict test, these data alone provide no strictly positive lower bound by this method. An independently certified root interval may still be used.

## 3. Set up the thermal calculation

At a minimum put $a=0$. At a saddle take intervals $0<l_i\le s_i\le u_i$ from Section 2 or independent information, and put $a=\max_i u_i$. With the same inverse-temperature scale $b>0$ as in the exact estimate, set

$$
t_j=(2\pi j/b)^2,\quad t_1>a,\qquad
\psi(x)=\sum_{j\ge1}\log(1+x/t_j),\qquad
S_k=\sum_{j\ge1}(t_j-a)^{-k}.
$$

All sums used here have $k\ge1$. For any $J\ge1$ an upper value is

$$
S_k\le \sum_{j=1}^{J}(t_j-a)^{-k}
+\frac{1}{(1-a/t_{J+1})^k t_1^k(2k-1)J^{2k-1}} .
\tag{4}
$$

This is the integral comparison for the remaining powers of $j^{-2k}$. No estimate involves an inverse of the smallest positive eigenvalue.

For the thermal center, clip eigenvalues of $\bar T_i$ below $-a$ up to $-a$ and call the result $\widehat T_i$. Put $D_i=\widehat T_i-\bar T_i$. Since $T_i\succeq-aI$, projection onto this closed convex cone translated by $-aI$ yields

$$
\|\Delta T_i\|_F^2+\|\Delta Z_i\|_F^2
\le \eta_i^2-\|D_i\|_F^2,\qquad
\Delta T_i=T_i-\widehat T_i,\quad \Delta Z_i=Z_i-\widehat Z_i .
\tag{5}
$$

Indeed $\langle T_i-\widehat T_i,D_i\rangle_F\ge0$ on the clipped eigenspace. Reject a negative right side. Use any certified bounds $\|\Delta T_i\|_F\le\tau_i$, $\|\Delta Z_i\|_F\le\zeta_i$. Both may equal the square root in (5). Clipping is used only for a safe expansion center. It does not change the true physical spectrum or supply an inertia test.

Write

$$
H=\operatorname{tr}\psi(A_0)-\operatorname{tr}\psi(A_1),\qquad
\widehat H_V=\operatorname{tr}\psi(\widehat T_0)-\operatorname{tr}\psi(\widehat T_1).
$$

The enclosure below has the form

$$
\boxed{\displaystyle H\in\widehat H_V+I_V+I_C+[-B_C,B_C].}
\tag{6}
$$

All additions are interval additions. Here $I_V$ controls the observed diagonal blocks, $I_C$ is the exact note's estimate applied to the measured couplings with the **true** floor $-a$, and $B_C$ pays for coupling uncertainty. The last two terms assess the effect of eliminating the unobserved block. No numerical value for $C$ is required.

## 4. The projected trace interval $I_V$

Put $G_i=\psi'(\widehat T_i)=\sum_j(t_j I+\widehat T_i)^{-1}$. If $I_{\rm lin}$ encloses

$$
\langle G_0,\Delta T_0\rangle_F-\langle G_1,\Delta T_1\rangle_F,
$$

take

$$
I_V=I_{\rm lin}+\left[-S_2\tau_0^2/2,\ S_2\tau_1^2/2\right].
\tag{7}
$$

The independent linear radius is $\tau_0\|G_0\|_F+\tau_1\|G_1\|_F$. Section 6 supplies a shared-data alternative. For an exact evaluation of the scalar derivative use $(z\coth z-1)/(2x)$ at $x>0$ and $(z\cot z-1)/(2x)$ at $-t_1<x<0$, with $z=b\sqrt{|x|}/2$. At zero use $b^2/24$.

To prove (7), on the segment $T_i(v)=\widehat T_i+v\Delta T_i$ the second derivative of $\log\det(tI+T_i(v))$ is $-\|R_i^{1/2}\Delta T_i R_i^{1/2}\|_F^2$ with $R_i=(tI+T_i(v))^{-1}$. It lies between $-\tau_i^2/(t-a)^2$ and zero. Integrating the Taylor remainder and summing gives (7).

**An interval that vanishes for identical paired data and errors.** Let $\tau_\Delta$ bound $\|\Delta T_1-\Delta T_0\|_F$ and put $d_T=\|\widehat T_1-\widehat T_0\|_F$. Intersect (7) with the symmetric interval of radius

$$
B_V^{\rm pair}=\sqrt p\,S_1\tau_\Delta+
S_2\min(\tau_0,\tau_1)(d_T+\tau_\Delta/2).
\tag{8}
$$

In fact the derivative of the paired trace along the two segments is a sum of the difference of errors times one resolvent and the other error times a resolvent difference. The latter has Frobenius norm at most $(d_T+v\tau_\Delta)/(t-a)^2$ by the inverse difference identity. Integrate and choose the cheaper of the two ways of subtracting.

## 5. The common block and its error

For $t=t_j$ write

$$
\begin{aligned}
L_i&=Z_i(tI+T_i)^{-1}Z_i^\top,\qquad
\widehat L_i=\widehat Z_i(tI+\widehat T_i)^{-1}\widehat Z_i^\top,\\
F&=L_1-L_0,\qquad \widehat F=\widehat L_1-\widehat L_0.
\end{aligned}
$$

The true Schur complements $tI+C-L_i$ dominate $(t-a)I$ by minimization of the full shifted quadratic forms. Their log determinant difference at this shift is $\operatorname{tr}(P_t F)$ for an unknown $0\preceq P_t\preceq I/(t-a)$, obtained by integrating the inverse along the segment from the second complement to the first. Hence for the first $J$ shifts sum the intervals

$$
\left[
\frac{\operatorname{tr}\widehat F-\|\widehat F\|_*}{2(t-a)},
\frac{\operatorname{tr}\widehat F+\|\widehat F\|_*}{2(t-a)}
\right].
\tag{9}
$$

These enclose $\operatorname{tr}(P_t\widehat F)$. They use no inverse involving a measured full completion. A thin orthogonal basis for $[\widehat Z_0,\widehat Z_1]$ suffices to compute the nonzero eigenvalues of $\widehat F$. The nuclear norm is their absolute sum.

**The nominal infinite tail.** Extend the sum (9) by a symmetric tail interval. A simple valid radius, with $z_i=\|\widehat Z_i\|_F$ and $\gamma=1-a/t_{J+1}$, is

$$
B_{\rm tail,0}=\frac{z_0^2+z_1^2}{3\gamma^2 t_1^2 J^3}.
$$

This follows from $\|\widehat F\|_*\le(z_0^2+z_1^2)/(t-a)$. For a tail that preserves cancellation, put $d_Z=\|\widehat Z_1-\widehat Z_0\|_F$ and use

$$
B_{\rm tail,pair}=
\frac{(z_0+z_1)d_Z}{3\gamma^2 t_1^2 J^3}
+\frac{\min(z_0^2,z_1^2)d_T}{5\gamma^3 t_1^3 J^5}.
\tag{10}
$$

Indeed change $Z$ first at fixed $T$ and then change the resolvent, or reverse this order. The trace-norm cost is at most $(z_0+z_1)d_Z/(t-a)+\min(z_0^2,z_1^2)d_T/(t-a)^2$. Pair with $P_t$ and sum by integral comparison. One can also use the [higher moment remainder](../local/BOUND.md#thermal-determinant-difference) with $\widehat T_i,\widehat Z_i$ in **all** its coefficients. It requires only $\widehat T_i\succeq-aI$ and the bound on $P_t$. Take the smallest valid tail radius. The resulting interval including (9) is $I_C$.

**Uncertainty over all shifts, including the tail.** The remaining term satisfies

$$
|\operatorname{tr}(P_t(F-\widehat F))|\le
\frac{\|F-\widehat F\|_*}{t-a}.
$$

Use the bound

$$
B_C^{\rm sep}=
S_2\sum_{i=0}^1(2z_i\zeta_i+\zeta_i^2)+
S_3\sum_{i=0}^1 z_i^2\tau_i .
\tag{11}
$$

For each mass change the resolvent while holding $\widehat Z_i$ fixed. The inverse identity gives a nuclear-norm cost at most $z_i^2\tau_i/(t-a)^2$. Changing the two outside factors to $Z_i$ at the true resolvent costs at most $(2z_i\zeta_i+\zeta_i^2)/(t-a)$. This proves (11).

**Shared coupling errors.** Let $\zeta_\Delta$ bound $\|\Delta Z_1-\Delta Z_0\|_F$. Define

$$
u_i=z_i+\zeta_i,\quad u_*=\min(u_0,u_1),\quad
D_Z=d_Z+\zeta_\Delta,\quad D_T=d_T+\tau_\Delta,\qquad
E_k=D_Z S_k+u_*D_T S_{k+1}.
$$

For either ordering $(i,j)=(0,1),(1,0)$ another valid radius is

$$
B_C^{i,j}=2\zeta_\Delta u_i S_2+
2\zeta_j E_2+\tau_\Delta u_i^2 S_3+
\tau_j(u_i+u_j)E_3 .
\tag{12}
$$

Use $B_C=\min(B_C^{\rm sep},B_C^{0,1},B_C^{1,0})$. To verify (12), let $Z_i(v)=\widehat Z_i+v\Delta Z_i$ and $P_i=Z_i(v)R_i$ on the same segment as in Section 4. At any $v\in[0,1]$,

$$
\begin{aligned}
\|P_i\|_F&\le u_i/(t-a),\\
\|P_j-P_i\|_F&\le D_Z/(t-a)+u_*D_T/(t-a)^2,\\
\frac{d}{dv}[Z_i(v)R_i Z_i(v)^\top]
&=\Delta Z_i P_i^\top+P_i\Delta Z_i^\top-P_i\Delta T_iP_i^\top .
\end{aligned}
$$

Subtract the derivatives, isolating the differences of errors beside $P_i$. The nuclear norm is bounded by

$$
2\zeta_\Delta\|P_i\|_F+2\zeta_j\|P_j-P_i\|_F+
\tau_\Delta\|P_i\|_F^2+
\tau_j(\|P_i\|_F+\|P_j\|_F)\|P_j-P_i\|_F .
$$

Integration, division by $t-a$ and summation give (12). This finishes the proof of (6). In particular the error of the coupling estimate is paid once across the whole series. Increasing $J$ reduces the nominal tail and cannot remove measurement uncertainty.

## 6. How a shared gradient-difference calculation supplies the budgets

Suppose $A_i=B_i^\top K B_i$ in **aligned** internal coordinates and $B_0Q=B_1Q=BQ$. The [mass projection construction](../local/BOUND.md#what-is-known) provides this property when $V$ contains the changed-site subspace. Write $B_iV=XW_i$ for a common set of Cartesian directions $X$. The raw measured columns are $KX+N$, $\|N\|_F\le e$. If the program reuses exactly these columns,

$$
Y_i^{\rm obs}=B_i^\top(KX+N)W_i,\qquad
N_i=B_i^\top N W_i .
\tag{13}
$$

For example take $X=[BV,R]$ with the reference internal basis $B$ and the six Cartesian rigid fields $R$ in that construction. The small coefficient matrices $W_i$ account for the mass-specific normalization and rigid correction. Possible linear dependence in $X$ causes no problem for a specified representation. Do not assume that a new finite difference along $XW_i$ equals the same linear combination of differences along $X$.

Valid input and pair-error budgets are

$$
\begin{aligned}
e_i&=e\|B_i\|_2\|W_i\|_2,\\
\zeta_\Delta&=e\|BQ\|_2\|W_1-W_0\|_2,\\
\tau_\Delta&=
e\big[\|(B_1-B_0)V\|_2\|W_1\|_2+
\|B_0V\|_2\|W_1-W_0\|_2\big]+\|D_1-D_0\|_F .
\end{aligned}
\tag{14}
$$

Here each right side may be taken as the stated budget. Use the smaller of the two label orders and the triangle bounds $\tau_0+\tau_1,\zeta_0+\zeta_1$. Indeed the true-minus-center coupling error is $-(BQ)^\top NW_i$, so the common left factor disappears from the difference except for its norm. The diagonal error is $-\operatorname{sym}[(B_iV)^\top NW_i]-D_i$. Subtracting these errors gives (14). Known norms of larger bases can safely upper bound the norms involving $Q$.

For (7), let

$$
J_{\rm raw}=(B_0V)G_0 W_0^\top-(B_1V)G_1W_1^\top,\qquad
c=-\langle G_0,D_0\rangle_F+\langle G_1,D_1\rangle_F .
$$

The projected linear term is exactly $c-\langle J_{\rm raw},N\rangle_F$. Thus $I_{\rm lin}=[c-e\|J_{\rm raw}\|_F,c+e\|J_{\rm raw}\|_F]$ is valid and sharp for this linear functional over the raw Frobenius ball before any further constraints. If separate raw column caps $e_j$ are known, the radius $\sum_j e_j\|(J_{\rm raw})_{:j}\|$ is also valid. Intersect with the independent interval. Additional errors from separate projection or arithmetic steps require their own bounds.

**From gradient tolerances to a column cap.** A central difference of Cartesian energy gradients at $x_0\pm h_j X_{:j}$ divided by $2h_j$ admits

$$
e_j=\frac{K_{4,j}h_j^2}{6}\|X_{:j}\|^3+
\frac{g_j^++g_j^-}{2h_j}+u_j,\qquad
e=\left(\sum_j e_j^2\right)^{1/2}.
$$

Here $K_{4,j}$ bounds the fourth differential of the same energy on the segment in multilinear operator norm, $g_j^\pm$ bound the two gradient errors and $u_j$ bounds quotient and other accounted arithmetic errors. Taylor expansion cancels the second-order gradient term and gives the first summand. With only a Hessian Lipschitz constant $L_j$ use $L_j h_j\|X_{:j}\|^2/2$ instead by integrating the Hessian. The electronic solution branch, basis and quadrature response must define a common twice differentiable target with the required additional regularity. A step-size comparison or an energy convergence tolerance alone does not certify these inputs.

## 7. Final interval for the reduced factor

At a minimum use $\log\rho=H$ from (6). At a saddle the [specified frequency convention](../local/BOUND.md#isotope-readout) gives

$$
\log\rho=H+g(s_1)-g(s_0),\qquad
g(s)=\log\!\left[(2/b)\sin(b\sqrt s/2)\right].
$$

Compute $I_i^g$ from the two root endpoints and include the maximum at $s=t_1/4$ if it lies inside. Indeed $g(s)=\psi(-s)+\tfrac12\log s$ and

$$
g'(s)=\frac{1}{2s}-\sum_{j\ge1}\frac{1}{t_j-s}
$$

is strictly decreasing on $(0,t_1)$. An additional paired check follows from the common complement. Define

$$
\begin{aligned}
D_A&=\begin{bmatrix}
\widehat T_1-\widehat T_0&(\widehat Z_1-\widehat Z_0)^\top\\
\widehat Z_1-\widehat Z_0&0
\end{bmatrix},\\
\delta_s&=\|D_A\|_2+
\tfrac12\left(\tau_\Delta+\sqrt{\tau_\Delta^2+4\zeta_\Delta^2}\right).
\end{aligned}
$$

Then $|s_1-s_0|\le\delta_s$. For the unknown block difference the absolute quadratic form on $(x,y)$ is at most $\tau_\Delta\|x\|^2+2\zeta_\Delta\|x\|\|y\|$. The larger eigenvalue of the corresponding two-by-two matrix gives the second term in $\delta_s$. Apply the Rayleigh minimum principle. The norm of $D_A$ is computable on the measured span and the range of the coupling difference.

Set $l=\min_i l_i$ and $M_g=\max(|g'(l)|,|g'(a)|)$. With $I_H$ the interval in (6), the final result is

$$
\boxed{\displaystyle
\log\rho\in I_H+
\left[(I_1^g-I_0^g)\ \cap\ [-M_g\delta_s,M_g\delta_s]\right].}
\tag{15}
$$

For the separately specified one-dimensional correction with matching frequency scale, substitute $g(s)=\tfrac12\log s$ and $M_g=1/(2l)$. For a reactant-to-saddle quotient subtract the saddle interval from the reactant interval. For a weighted average of positive substitution factors exponentiate each interval first, then average with the same nonnegative weights. An interval containing zero in log space does not decide which side of one the ratio occupies.

## 8. Failure tests and scope

* If the aligned centers coincide and the two **error differences** are known to vanish, (8), (10), (12) and the paired root test give the exact $\log\rho=0$. Separate error budgets alone do not imply this cancellation. For $p=1$ take identical observations of a positive first diagonal entry $x$ and zero coupling. The true entries $x-e$ and $x+e$ with $0<e<x$ and a common positive complement produce the same observations within the caps. Their trace difference is nonzero since $\psi$ is strictly increasing.
* A shared unobserved block is a structural hypothesis. Without it, two identical measured columns of positive diagonal matrices can leave one unobserved entry arbitrarily large in just one matrix. Its contribution to $\operatorname{tr}\psi$ is unbounded. If instead the lower blocks differ by a known nuclear-norm cap $c_C$, increase the thermal radius by $S_1 c_C$ and the paired root radius $\delta_s$ by $c_C$ using the same integral and quadratic-form arguments.
* If $t_1\le a$, a required lower root is not positive, or the index hypothesis lacks support, (15) is not a certificate under the stated inputs. Absence of an explicit minimum positive frequency in the bounds does not remove the assumption that zero modes have been handled correctly.

The finite formulas follow from projection, the one-negative-eigenvalue inequality, Schur complementation and the thermal expansion in the linked exact estimate. They are deterministic exact-arithmetic statements. A rigorous numerical implementation also needs outward evaluation of spectral quantities, norm bounds, matrix products, scalar functions and interval endpoints. No chemical calculation, experimental accuracy or numerical certification is asserted here.
