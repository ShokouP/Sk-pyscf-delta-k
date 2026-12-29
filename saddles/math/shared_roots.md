# Comparing two unstable roots by an affine matrix bound

29 December 2026 · Numerical molecular vibrations · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

Two Hessian products on the same trial space can have wide individual root intervals even when their ratio is known exactly. The following sufficient bound uses one generalized eigenvalue calculation per ordering, a rank-two comparison and an optional scalar quadratic. It does not search over completions. It complements the [general feasibility characterization](../audit/negative_ratio.md#5-exact-extrema-over-all-completions).

## 1. A positive matrix for each recorded root

Use the [aligned coordinates](../local/BOUND.md#what-is-known) of the paired estimate. Both assignments use the **same** orthonormal trial basis $V$ of dimension $p$ and the same complementary coordinates. Write

$$
A_i=\begin{bmatrix}T_i&Z_i^\top\\ Z_i&C\end{bmatrix},\qquad
G_i=Z_i T_i^{-1}Z_i^\top,\qquad C\succ G_i,\qquad i=0,1 .
$$

Each measured $T_i$ has one negative eigenvalue $-\theta_i$ with unit eigenvector $u_i$ and all remaining eigenvalues positive. Thus $A_i$ has one negative eigenvalue $-s_i$. Neither $G_i$ nor $C$ need be positive semidefinite. Use any certified marginal upper bound $U_i\ge s_i$, for instance the [sharp single-record limit](../local/BOUND.md#a-sharp-upper-bound-on-each-negative-root). Then $h_i=\theta_i/s_i\in[\theta_i/U_i,1]$ by Rayleigh–Ritz.

Set

$$
P_i=I-u_i u_i^\top,\qquad T_i^+=P_iT_iP_i,\qquad
w_i=Z_i u_i/\sqrt{\theta_i},\qquad B_i=Z_iP_i .
$$

Here $T_i^+$ denotes the positive part. Keep all $p$ coordinates, including its zero row direction. In particular $B_0,B_1,T_0^+,T_1^+$ are compared in the original shared trial coordinates. Independent rotations into two unrelated eigenbases would alter the comparison. The signs of the $u_i$ do not matter.

For a symmetric complement block $D$ define the lifted matrices on **complement plus trial space**

$$
N_i(D)=\begin{bmatrix}D+w_iw_i^\top&B_i\\B_i^\top&T_i^+\end{bmatrix},
\qquad
H_i(h,D)=\theta_i I+hN_i(D),\qquad e_i=\binom{w_i}{0}.
\tag{1}
$$

Since $G_i=B_i(T_i^+)^\dagger B_i^\top-w_iw_i^\top$ and $B_i u_i=0$, completing the square on $u_i^\perp$ gives $N_i(G_i)\succeq0$. Thus $H_i(h,C)\succeq\theta_i I$ for all $h\ge0$.

**Root identity.** Write $r_i(h)=e_i^\top H_i(h,C)^{-1}e_i$. Then

$$
h_i[1+r_i(h_i)]=1 .
\tag{2}
$$

To see this, separate $u_i$ in $A_i+s_i I$. The block on the remaining coordinates is positive definite. Indeed a negative trial direction cannot be orthogonal to the unique true negative eigenvector. Write $M$ for that remaining block in complement-first order, padding the missing $u_i$ coordinate by the decoupled entry $s_i$. The scalar Schur identity is $s_i-\theta_i=\theta_i e_i^\top M^{-1}e_i$. By (1), $H_i(h_i,C)=h_i(M+e_i e_i^\top)$. The rank-one inverse identity now gives (2). This includes $w_i=0$, when $h_i=1$. The function $h[1+r_i(h)]$ is strictly increasing since its derivative is $1+\theta_i\|H_i(h,C)^{-1}e_i\|^2$.

## 2. A computable comparison in either ordering

For the ordered pair $(i,j)$ bound

$$
\frac{s_i/\theta_i}{s_j/\theta_j}=\frac{h_j}{h_i}.
$$

Let $h_*=\theta_i/U_i$. Denote the largest generalized eigenvalue of $(X,Y)$ with $Y>0$ by $\lambda_{\max}(X,Y)$. Compute

$$
\kappa=\max\{1,\ \theta_j/\theta_i,\
\lambda_{\max}(H_j(1,G_i),H_i(1,G_i))\}.
\tag{3}
$$

The numerator $H_j(1,G_i)$ may be indefinite. Only the denominator must be positive definite. By affinity (3) bounds $H_j(h,G_i)\preceq\kappa H_i(h,G_i)$ at both endpoints $0,1$ and throughout their interval. Adding the same $h(C-G_i)\succeq0$ to both top blocks preserves the inequality since $\kappa\ge1$. Optionally replace $\theta_j/\theta_i$ by the generalized eigenvalue at $h_*$ to use the smaller interval $[h_*,1]$.

Let $P_*$ be the Schur complement of the trial block in $H_j(h_*,G_j)$,

$$
P_*=\theta_j I+h_*(G_j+w_jw_j^\top)
-h_*^2 B_j(\theta_j I+h_*T_j^+)^{-1} B_j^\top .
\tag{4}
$$

It is positive definite. Put

$$
a=w_i^\top P_*^{-1}w_i,\quad b=w_j^\top P_*^{-1}w_j,\quad
\Delta=ab-(w_i^\top P_*^{-1}w_j)^2,\qquad
\Phi(k)=\frac{ka-b+\sqrt{(ka-b)^2+4k\Delta}}{2}.
\tag{5}
$$

**Bound.** A valid upper factor is $B_{ij}=1+\Phi(\kappa)$. With either this factor or its refinement below, the final ratio satisfies

$$
\boxed{\displaystyle
\frac{\theta_1}{\theta_0 B_{01}}\le \frac{s_1}{s_0}
\le\frac{\theta_1 B_{10}}{\theta_0}.}
\tag{6}
$$

Intersect with the marginal bounds. Take square roots for an imaginary frequency magnitude ratio.

**Proof.** For $h=h_i$, (3) gives $H_i(h,C)^{-1}\preceq\kappa H_j(h,C)^{-1}$. Also $H_j(h,C)\succeq H_j(h_*,G_j)$ by positivity of $N_j(G_j)$ and $C-G_j$. The upper-left inverse block $R$ of $H_j(h,C)$ therefore satisfies $0\preceq R\preceq P_*^{-1}$. It follows that

$$
r_i(h)-r_j(h)\le\operatorname{tr} R(\kappa w_iw_i^\top-w_jw_j^\top)
\le\Phi(\kappa).
$$

The last expression is the positive eigenvalue sum after conjugating the rank-two difference by $P_*^{-1/2}$. It has at most one positive eigenvalue, giving (5). If $h_j>h_i$, the function $h r_j(h)$ is increasing. Equation (2) then implies $h_j-h_i\le h_i[r_i(h_i)-r_j(h_i)]$. Otherwise the bound is immediate.

**Work.** Compress the complement to an orthonormal basis of $\operatorname{ran}[Z_0,Z_1]$, of dimension at most $2p$. On its orthogonal remainder the two lifted matrices at $G_i$ act as $\theta_j I$ and $\theta_i I$ respectively. Include the scalar ratio in (3) if that remainder exists. The pencil order is at most $3p$ and (4) needs at most two right-hand sides. A full trial space gives the Ritz ratio exactly. Identical records give $\kappa=1$, $w_1w_1^\top=w_0w_0^\top$ and both factors equal to one, even for arbitrarily wide marginal intervals.

## 3. An optional scalar refinement

Keep (3)–(5). Put $\alpha=\theta_j/[\theta_i+\operatorname{tr} N_i(G_i)]$. Let $d_*$ be the larger of $\Phi(1)$ and the larger real root of

$$
(1+\alpha a)d^2+(b-\kappa a+\alpha\Delta)d-\kappa\Delta=0 .
\tag{7}
$$

If $d_*<1$, replace $B_{ij}$ by $\min\{B_{ij},1/(1-d_*)\}$. This costs no additional matrix factorization.

**Proof.** For $0\le d<1$ let $c=1/(1-d)$ and $k_d=\max(1,\kappa-\alpha d)$. Since $H_i(h,G_i)\preceq(\theta_i+\operatorname{tr}N_i(G_i))I$ for $h\le1$, the proof of (3) gives

$$
H_j(h,C)-d\theta_j I\preceq k_d H_i(h,C)
\quad(h_*\le h\le1).
$$

The left matrix is $H_j(ch,C)/c$ and is at least $H_j(h_*,G_j)/c$. Repeating the trace comparison at $h=h_i$ gives $r_i(h)-c r_j(ch)\le c\Phi(k_d)$. If $d\ge\Phi(k_d)$, then $ch[1+r_j(ch)]\ge h[1+r_i(h)]=1$, proving $h_j\le ch$. Since $\Phi$ is nondecreasing on $k\ge0$, this test requires $d\ge\Phi(1)$ and, when $\kappa-\alpha d\ge1$, $d^2+(b-ka)d-k\Delta\ge0$ at $k=\kappa-\alpha d$. The latter polynomial is (7). When $k<1$ it is already nonnegative for $d\ge\Phi(1)$. This proves the refinement.

**Check.** For the [one-coordinate example](../audit/negative_ratio.md#4-sharp-example-and-a-limit-on-uniform-improvement), take $T_0=-1$, $T_1=-1/2$, $Z_0=1$, $Z_1=1/\sqrt2$ and $C>-1$. For $(i,j)=(1,0)$, $\kappa=\alpha=2$, $a=b=1$, $\Delta=0$. Equation (7) gives $d_*=1/3$. In the reverse order (5) already gives zero. Thus (6) recovers the sharp closure $[1/2,3/4]$. The general bound is sufficient and need not be sharp. It uses exact shared records and assumes the stated inertia. No temperature condition or lower bound on the positive spectrum enters this root calculation.
