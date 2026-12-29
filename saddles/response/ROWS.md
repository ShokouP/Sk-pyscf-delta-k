# A stronger comparison using the full virtual space

29 December 2026 · [Costed comparison](CHOOSE-PLAN.md) · [Implementation](rows.py) · [One-step target](NETWORK.md) · [License](../LICENSE.md)

**Exploratory control.** An $18\times18$ product projection loses half of the available virtual directions in the uracil sector. The one-step target is in operator norm. Keeping all 36 virtual directions and fitting the residual norm directly gives a small unconditional test. The following test supplements the declared comparisons, including their stronger rank controls. It is a bound on the required one-step residual of a *fixed linear solver* under arbitrary inputs.

## One row of occupied labels

Let $A$ be the real symmetric positive gap-normalized electronic Hessian of the restriction, $W=A^{-1}$, and $J=I_v\otimes u$ for any unit occupied direction $u$. Write

$$
C=J^\mathsf{T}WJ,\qquad B=J^\mathsf{T}W^2J,\qquad
F=J^\mathsf{T}AJ.
$$

Allow a free $P_0=I_v\otimes D_o$ with $d=u^\mathsf{T}D_o u$. The fixed inverse gap corresponds to $d=1$. Write the charged correction as $T=M+N^\Gamma$ with $\Gamma$ transposing just the virtual indices. Assume $\operatorname{rank}M+\operatorname{rank}N\le r<v$. No bound on norms, cancellation, signs or the remaining internal wires is needed. For the two orientations $r=2xy=18$ and $v=36$. Since $J^\mathsf{T}N^\Gamma J=(J^\mathsf{T}NJ)^\mathsf{T}$, the compressed $T_u=J^\mathsf{T}TJ$ has rank at most $r$.

Suppose $\|I-A(P_0+T)\|_2\le\rho$. The matrix $B^{-1/2}J^\mathsf{T}W$ has orthonormal rows. Multiply the residual by it on the left and $J$ on the right. This gives

$$
\rho\ \ge\ \|B^{-1/2}(C-dI-T_u)\|_2\
\ge\ \sigma_{r+1}^{\downarrow}\big(B^{-1/2}(C-dI)\big) .
\tag{1}
$$

The second inequality is the singular-value tail bound in spectral norm. It follows by testing the null space of the subtracted rank-$r$ matrix on the span of the first $r+1$ right singular vectors. This bound is exact for the relaxed problem in which $T_u$ may be an arbitrary rank-$r$ matrix. A lower Cholesky factor $B=LL^\mathsf T$ permits the equivalent left factor $L^{-1}$. Neither operation needs a Kronecker structure on this left factor, because only the **single matrix rank** of $T_u$ enters.

For freely chosen damping let $\lambda_1\le\ldots\le\lambda_v$ be the eigenvalues of $C$. An unconditional estimate valid for every $D_o$ is

$$
\rho\ \ge\
\frac{\min_{1\le k\le r+1}(\lambda_{k+v-r-1}-\lambda_k)}
{2\sqrt{\lambda_{\max}(B)}} .
\tag{2}
$$

Indeed the $(r+1)$-st largest distance to $d$ is the smallest radius of a closed interval centered at $d$ containing at least $v-r$ eigenvalues with multiplicities. Optimizing the center allows half the shortest span. Using $\sigma_{\min}(B^{-1/2})$ before this optimization gives (2). It can vanish for repeated eigenvalues. The maximum over any tested unit directions gives a common lower bound even when the best scalars for different directions are incompatible.

## No inverse required for a fixed gap

Suppose $0<lI\preceq A\preceq hI$. Then (1) for $d=1$ implies

$$
\rho\ \ge\
\frac{2\sqrt{lh}}{l+h}\left[1-\lambda_{r+1}^{\uparrow}(F)\right]_+ .
\tag{3}
$$

Intersect the null space of $T_u$ with the first $r+1$ eigenvectors of $F$ in ascending order. On a unit vector $z$ in this intersection put $b=Jz$. By Cauchy–Schwarz, $b^\mathsf{T}Wb\ge1/(b^\mathsf{T}Ab)$. Testing the residual in (1) along $z$ gives at least

$$
\frac{|b^\mathsf{T}(W-I)b|}{\|Wb\|}
\ \ge\ \frac{b^\mathsf{T}Wb}{\|Wb\|}\,[1-b^\mathsf{T}Ab]_+ .
$$

For eigenvalues of $W$ in $[a,c]=[1/h,1/l]$, put $\mu=b^\mathsf{T}Wb$. Then $\|Wb\|^2\le(a+c)\mu-ac$ by the spectral theorem. The inequality $( (a+c)\mu-2ac)^2\ge0$ gives $\mu/\|Wb\|\ge 2\sqrt{ac}/(a+c)$. This yields (3), including the stated singular-value relaxation by taking its best unconstrained rank-$r$ correction.

Only a $(r+1)$-dimensional trial subspace in the virtual sector is needed for (3). For any such subspace the largest Rayleigh quotient there upper-bounds the required eigenvalue of $F$. A certified global interval $[l,h]$ is still needed. The dense reference script uses the actual spectrum for comparison. That particular computation does not save the construction of $A$. The argument is independent of the arithmetic tensor geometry assumptions.

All results above are in exact arithmetic. The numerical implementations use floating point without directed rounding. A generic molecular displacement need not encounter the least favorable direction. Applying a preconditioner repeatedly changes the question.
