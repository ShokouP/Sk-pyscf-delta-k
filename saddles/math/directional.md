# Can a fixed force-constant compression reverse a harmonic H/D isotope effect?

29 December 2026 · Numerical molecular vibrations · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

Suppose an original Cartesian Hessian has been rounded to FP16 and the actual signed matrix difference is available. A norm ball allows many changes that did not occur. For the observed change, the following interval uses the original modes, a positive definite factorization, two finite sums over the original positive modes and, at a saddle, a scalar root bracket. It needs no eigenvalues or eigenvectors of the compressed matrix. Its basic version treats the zero-frequency determinant exactly and keeps the first two orders of the remaining determinant sum. One can narrow the interval by evaluating a few additional shifted systems.

The target is the conventional rigid-rotor, quantum harmonic oscillator transition-state ratio $\mathcal K=k_{\rm H}/k_{\rm D}$ for $\mathrm{F^-+CH_3Cl}$ versus $\mathrm{F^-+CD_3Cl}$. The separated reactant is methyl chloride, denoted $R$, and the transition structure is $S$. Fluoride is unchanged. Within each species the isotope masses share the same Cartesian matrix and compression. The geometry, energies, mass projections, translational and rotational factors, and transmission factors are fixed in the comparison. This is an error test for that model. It does not predict a measured rate.

## 1. Work in the original mode basis

Run the construction separately at each species and mass. Let $V=M^{-1/2}B$, where $B$ has orthonormal columns perpendicular to the mass-weighted translations and infinitesimal rotations. Let $O$ be the original orthogonal eigenvector matrix of $V^\top K V$. The only new matrix required is

$$
B_{\rm err}=O^\top V^\top(\widetilde K-K)V O .
$$

Use the actual Cartesian matrix that the calculation consumes after decoding and any symmetry restoration. The analysis assumes a real symmetric perturbation. If rounding acts on factors, form the error from their reconstructed product. Perform the subtraction and the following operations in adequate working precision. A bound on storage error does not include unmodeled arithmetic in subsequent operations.

Write $D=\operatorname{diag}(d_1,\ldots,d_n)$ for the original **positive squared angular frequencies**. At $R$ require nine positive modes. Set $C=B_{\rm err}$ and $M_+=D+C$. At $S$ put the one negative mode first and require eleven positive modes. In the same basis write

$$
A_0=\begin{bmatrix}-a&0\\0&D\end{bmatrix},\qquad
A_1=A_0+B_{\rm err}=\begin{bmatrix}p&r^\top\\r&M_+\end{bmatrix},
\qquad a>0,\quad M_+=D+C .
$$

**Sign test.** Require $M_+>0$ by a positive definite factorization. At $S$ also require

$$
p-r^\top M_+^{-1}r<0 .
\tag{1}
$$

Block elimination gives exactly one negative eigenvalue of $A_1$ under (1). Equality gives a zero mode. A positive Schur complement gives a minimum in this slice. Failure of $M_+>0$ at a saddle can also mean the old positive subspace has rotated too far for this particular splitting. It does not by itself determine the new index.

## 2. Remove the unstable mode without subtracting nearly equal roots

At $S$ denote the new negative eigenvalue by $-s$. The function

$$
g(x)=p+x-r^\top(M_++xI)^{-1}r
$$

has $g(0)<0$, tends to infinity and has derivative $1+\|(M_++xI)^{-1}r\|^2\ge1$ for $x\ge0$. Its unique positive zero is $s$. Set $f(x)=-p+r^\top(M_++xI)^{-1}r$. An initial bracket and one tightening step are

$$
l=\max(0,-p),\qquad u=f(l),\qquad l\ \leftarrow\ \max(l,f(u)).
\tag{2}
$$

Indeed $s=f(s)$ and $f$ is decreasing. Bisection on $g$ can tighten the bracket. A trial $x\ge0$ also satisfies $|x-s|\le|g(x)|$. For $r=0$ take $s=-p$ exactly.

**Positive product identity.** For $t\ge0$ define

$$
\beta_t(x)=r^\top(M_++tI)^{-1}(M_++xI)^{-1}r .
$$

It is nonnegative and decreases in both arguments by simultaneous diagonalization of the two functions of $M_+$. With $\lambda_i'$ the positive eigenvalues of $A_1$,

$$
\boxed{\displaystyle
\prod_{i=1}^n(\lambda_i'+t)
=\det(M_++tI)\,[1+\beta_t(s)].}
\tag{3}
$$

Taking the scalar Schur complement of $A_1+tI$ gives $\det(M_++tI)g(t)$. The inverse difference identity gives $g(t)-g(s)=(t-s)[1+\beta_t(s)]$. Cancel the factor $t-s$ symbolically. Continuity proves (3) also at $t=s$. Thus the calculation never divides by the distance between an unstable root and a sampled shift. At $R$ use $\beta_t=0$ throughout, with no scalar root.

## 3. An exact zero term and a rapidly bounded positive tail

Let $b=\hbar/(k_{\rm B}T)$, $T>0$, and $q(x)=1/[2\sinh(x/2)]$. For squared wavenumbers in place of squared angular frequencies use $b=hc/(k_{\rm B}T)$ in consistent units. The positive oscillator product includes zero-point energies once. For each mass and species define the loss in its log oscillator product by

$$
P=\sum_i\log q(b\sqrt{d_i})-\sum_i\log q(b\sqrt{\lambda_i'}).
$$

Use $t_j=(2\pi j/b)^2$ for $j\ge0$ and

$$
D_t=D+tI,\qquad C_t=D_t^{-1/2} C D_t^{-1/2},
\qquad A(t)=\log\det(I+C_t).
$$

The [hyperbolic sine product, NIST DLMF Eq. 4.36.1](https://dlmf.nist.gov/4.36.E1), together with (3), yields

$$
P=\tfrac12[A(0)+\log(1+\beta_0(s))]
+\sum_{j\ge1}[A(t_j)+\log(1+\beta_{t_j}(s))].
\tag{4}
$$

Indeed $-\log q(b\sqrt d)=\log b+\tfrac12\log d+\sum_{j\ge1}\log(1+d/t_j)$. Constants cancel because the positive counts agree. Equation (4) handles the unstable mode only through its coupling to the positive space. If $r=0$, a change of $p$ within the negative half-line has no effect on the direct oscillator product.

Choose an integer $J\ge0$. Evaluate the terms from $j=0$ through $J$ directly by Cholesky log determinants, linear solves and $\log(1+x)$ evaluated with a cancellation-safe routine. Keep the half weight at zero. **Start with $J=0$** if the condition in Section 4 holds. The zero term then requires the same positive block already used for the sign test, with a known diagonal rescaling. Factoring $I+C_0$ avoids subtracting two large log determinants.

For all remaining shifts form the following vector and symmetric matrix on the original positive eigenvalues,

$$
\begin{aligned}
F(x)&=\sum_{j>J}\frac{1}{x+t_j}
=\frac{b}{4\sqrt x}\coth(b\sqrt x/2)-\frac{1}{2x}
-\sum_{j=1}^J\frac{1}{x+t_j},\\
F_i&=F(d_i),\\
G_{ik}&=\sum_{j>J}\frac{1}{(d_i+t_j)(d_k+t_j)}
=\begin{cases}
(F_i-F_k)/(d_k-d_i),&d_i\ne d_k,\\
-F'(d_i),&d_i=d_k .
\end{cases}
\end{aligned}
\tag{5}
$$

The first equality in closed form follows by differentiating the same convergent product. The second uses partial fractions. For the repeated argument with $y=b\sqrt x/2$,

$$
-F'(x)=\frac{b}{8x^{3/2}}\coth y+
\frac{b^2}{16x}\operatorname{csch}^2y-\frac{1}{2x^2}
-\sum_{j=1}^J\frac{1}{(x+t_j)^2}.
$$

For nearly equal arguments the two diagonal values bracket the off-diagonal $G_{ik}$ by monotonicity. For very small $x$ use the analytic series of the untrimmed $F$ beginning with $b^2/24-b^4 x/1440$, or use higher precision. Section 7 gives a finite enclosure that avoids subtractive cancellation altogether.

## 4. The signed determinant correction beyond first order

Let $t_*=t_{J+1}$. Compute

$$
T_1=\sum_i C_{ii}F_i,\qquad
T_2=\sum_{ik}C_{ik}^2 G_{ik},\qquad
\theta=\min\left(\|C_{t_*}\|_F,\ \max_i\sum_k |(C_{t_*})_{ik}|\right).
$$

Increase $J$ if $\theta\ge1$. For $\theta<1$ the entire determinant tail is enclosed by

$$
\boxed{\displaystyle
T_1-\tfrac12T_2-\frac{\theta T_2}{3(1-\theta)}
\ \le\ \sum_{j>J} A(t_j)\ \le\
T_1-\tfrac12T_2+\frac{\theta T_2}{3}.}
\tag{6}
$$

The entries of $C_t$ decrease in absolute value with $t$, so $\theta$ bounds every tail operator norm. For $|v|\le\theta$, the scalar remainder $\log(1+v)-v+v^2/2=\int_0^v x^2/(1+x)\,dx$ lies between $-\theta v^2/[3(1-\theta)]$ and $\theta v^2/3$. Apply this to the eigenvalues of $C_t$ in the proof. The first trace sums to $T_1$ and the squared trace moment $\sum_{j>J}\operatorname{tr}(C_{t_j}^2)$ equals $T_2$. The implementation uses the entries of $C$ alone. This retains the actual off-diagonal couplings and an oriented linear term even when different modes nearly cancel.

For fixed $J$ the width is cubic in the size of $C$ as $C\to0$. For fixed data and increasing $J$, $\theta=O(J^{-2})$ and $T_2=O(J^{-3})$, so the width decreases as $O(J^{-5})$. These orders concern the determinant part of (4).

## 5. The saddle coupling tail

Skip this section at $R$ or when $r=0$. For fixed $x$ equal to either endpoint in (2), solve $z=(M_++xI)^{-1}r$. Then $\beta_t(x)=r^\top(M_++tI)^{-1}z$. Let $m\ge0$ be any certified lower bound on $\lambda_{\min}(M_+)$. The choice $m=0$ always works after the sign test. Define

$$
\begin{aligned}
N(v)&=\sum_{ik}(C^\top C)_{ik}v_i v_k G_{ik},\\
T_\beta&=\sum_i r_i z_i F_i-\sum_{ik}r_i C_{ik}z_k G_{ik},\\
e_\beta&=\frac{\sqrt{N(r)N(z)}}{m+t_*},\qquad
B_-=\max(0,T_\beta-e_\beta),\qquad B_+=T_\beta+e_\beta,\\
u_\beta&=\frac{r^\top z}{m+t_*}.
\end{aligned}
$$

For this fixed $x$ a first interval for the complete coupling tail is

$$
\frac{\log(1+u_\beta)}{u_\beta}B_-
\ \le\ \sum_{j>J}\log(1+\beta_{t_j}(x))\ \le\ B_+ ,
\tag{7}
$$

with ratio one at zero. The exact $\beta_{t_*}(x)$ from one additional solve can replace $u_\beta$.

**Proof.** The two-step inverse identity is

$$
(M_++tI)^{-1}=D_t^{-1}-D_t^{-1}C D_t^{-1}
+D_t^{-1}C(M_++tI)^{-1}C D_t^{-1}.
$$

Sandwiching the first two terms between $r$ and $z$ and summing gives $T_\beta$. Since $N(v)=\sum_{j>J}\|C D_{t_j}^{-1}v\|^2$, Cauchy–Schwarz bounds the sum of absolute remainders by $e_\beta$. This proves $B_-\le\sum\beta_{t_j}(x)\le B_+$. The common eigenbasis of the shifted positive block gives $0\le\beta_t(x)\le u_\beta$ for all tail shifts. Use the chord and the tangent of $\log(1+y)$ on this interval to obtain (7).

**If (7) is too wide.** An optional second moment needs no additional shifted solve. Write $q_t=r^\top D_t^{-1}z$ and set

$$
\begin{aligned}
Q_2&=(r\odot z)^\top G(r\odot z),\\
e_1&=\sqrt{N(r)\sum_i z_i^2 G_{ii}}+e_\beta,\\
e_2&=\left(u_\beta+\frac{\|r\|\,\|z\|}{\min_i d_i+t_*}\right)e_1,\qquad
V_-=\max(0,Q_2-e_2),\qquad V_+=Q_2+e_2 .
\end{aligned}
$$

Here $\odot$ is componentwise multiplication. The same inverse identity gives $\sum|\beta_t-q_t|\le e_1$ over the tail. The bound on $|\beta_t+q_t|$ in parentheses gives $|\sum\beta_t^2-Q_2|\le e_2$. Since $0\le\log(1+y)-y+y^2/2\le y^3/3$ for $y\ge0$, intersect (7) with

$$
\left[B_- -\tfrac12 V_+,\quad
B_+ -\tfrac12 V_-+\tfrac13 u_\beta V_+\right].
\tag{8}
$$

For fixed $x$ its width is $O(J^{-5})$. In fact $N(v)$ and $Q_2$ are $O(J^{-3})$, $u_\beta=O(J^{-2})$, and $e_\beta,e_2=O(J^{-5})$. At fixed $J$, if $C$ and $r$ are both $O(\varepsilon)$ near an initially gapped saddle, $e_\beta=O(\varepsilon^4)$. This is a directional correction to the leading quadratic mixing of the old unstable mode with positive modes.

**Using the root bracket.** At each endpoint add the exact coupling prefix from (4) to the tail interval. For the actual $s$ use the lower bound at $x=u$ and the upper bound at $x=l$. This is valid because the entire coupling sum decreases with $x$. The determinant terms are independent of $x$. If necessary narrow (2) separately. Increasing $J$ alone cannot remove an error caused by a wide root bracket.

## 6. From four signed intervals to a decision

Obtain $[P^-_{sa},P^+_{sa}]$ from (4), (6) and the coupling bounds. Let $k_0=\log\mathcal K$ for the original calculation, including all original mass, inertia and vibrational factors. For a known original interval use interval addition instead. With the loss convention of (4), the exact new log ratio is

$$
\boxed{\displaystyle
\log\widetilde{\mathcal K}
=k_0-P_{S{\rm H}}+P_{S{\rm D}}+P_{R{\rm H}}-P_{R{\rm D}}.}
\tag{9}
$$

For the lower endpoint subtract upper losses and add lower losses. Reverse those choices for the upper endpoint. A strictly positive lower endpoint proves a ratio above one. A strictly negative upper endpoint proves a ratio below one. Agreement with the original strict sign proves preservation. A bracket containing zero is inconclusive. No conclusion follows solely from the name of the storage format.

If both the original and compressed Cartesian matrices annihilate all six rigid displacements, there is an optional exact cancellation in the $j=0$ term. For a Cartesian orthonormal complement $Q$ of the rigid fields, $Q^\top V$ is square and invertible. The determinant ratio of the complete signed internal matrices before and after compression is then the determinant ratio on $Q$, independent of isotope. At $R$ the zero terms cancel between H and D. At $S$ the positive determinant removes the magnitude of the unstable eigenvalue. The net saddle contribution of the zero terms to (9) becomes

$$
\tfrac12\left[\log(s_{\rm H}/a_{\rm H})-\log(s_{\rm D}/a_{\rm D})\right].
$$

Use this only if the two rigid kernels are justified. With a finite angular grid, (4) directly includes the change in the moving-slice determinant without that assumption.

## 7. Implementation details and checks

The following NumPy expressions specify the tail arithmetic in exact-real notation. The vector `d` holds the original positive eigenvalues, and `F, G` are from (5). The inputs `tstar, m, x` denote $t_*,m,x$. The last part is needed only at the saddle.

```python
scale = 1 / np.sqrt(d + tstar)
Ct = scale[:, None] * C * scale[None, :]
theta = min(np.linalg.norm(Ct, 'fro'), np.abs(Ct).sum(axis=1).max())
if theta >= 1:
    raise ValueError("Increase J and recompute F, G, tstar")
T1 = np.diag(C) @ F
T2 = np.sum((C * C) * G)
det_tail = (T1 - T2 / 2 - theta * T2 / (3 * (1 - theta)),
            T1 - T2 / 2 + theta * T2 / 3)

Mplus = np.diag(d) + C
z = np.linalg.solve(Mplus + x * np.eye(d.size), r)
Gram = (C.T @ C) * G
Nr, Nz = r @ Gram @ r, z @ Gram @ z
Tbeta = (r * z) @ F - r @ (C * G) @ z
ebeta = np.sqrt(Nr * Nz) / (m + tstar)
Bmin, Bmax = max(0, Tbeta - ebeta), Tbeta + ebeta
ubeta = (r @ z) / (m + tstar)
chord = np.log1p(ubeta) / ubeta if ubeta > 0 else 1.0
coupling_tail = (chord * Bmin, Bmax)
```

For the prefix reuse positive definite factors when possible. If $Y Y^\top=I+C_t$, use $2\sum_i\log Y_{ii}$ for $A(t)$. A prefix coupling is $r^\top(M_++tI)^{-1}z$. If its computed sign is negative beyond roundoff, or $N(v)$ is negative, investigate precision or the sign test. In exact arithmetic both quantities are nonnegative.

**Finite enclosure of (5).** For difficult arguments one can sum the positive series from $J+1$ to any $P_0\ge\max(1,J)$ and bound the unsummed part without differencing. Put $c=(2\pi/b)^2$. For one or two nonnegative arguments $x_1,\ldots,x_k$ use

$$
\frac{c^{-k}(P_0+1)^{1-2k}}
{(2k-1)\prod_{i=1}^k(1+x_i/t_{P_0+1})}
\le
\sum_{j>P_0}\prod_{i=1}^k\frac{1}{x_i+t_j}
\le \frac{c^{-k}P_0^{1-2k}}{2k-1}.
$$

Factor out $(c j^2)^{-k}$ and apply the integral comparison for $j^{-2k}$. This gives intervals for both $F$ and $G$, including repeated or almost equal frequencies. Signed products with the entries of $C$ require interval arithmetic or an equivalent rounding budget. Plain floating-point NumPy values are diagnostics. A rigorous computed sign also requires error bounds for the original modes, projections, factorizations, scalar solves and all accumulated arithmetic.

**Two algebraic checks.** If $C=r=0$ and $p<0$ at the saddle, every loss term vanishes even when $p$ differs from $-a$. For a two-mode example take $p=-1$, $D=[1]$, $C=0$ and scalar coupling $r$. Then $s=\sqrt{1+r^2}$ and $\beta_t(s)=(s-1)/(1+t)$. The product in (3) is $s+t$, including at $s=t$. Conversely $\operatorname{diag}(2,-1)$ has index one but fails the positive-block test if the old negative coordinate was the first. A failed splitting test need not mean a changed index.

The ingredients are Schur complementation, the hyperbolic product and elementary resolvent expansions. The estimates specialize these tools to a fixed perturbation of the [direct harmonic isotope ratio](kie.md#1-model-and-the-two-rate-ratios). The [shared-error bounds](accuracy.md#3-the-linear-error-and-a-finite-remainder) address a different input regime in which the signed changes may be unknown. No timing advantage over a direct small eigensolve is asserted. The point of the interval is to identify which signed changes and neglected terms can affect a decision near one.
