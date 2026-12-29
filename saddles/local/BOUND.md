# Comparing two vibrational sums when the unobserved block is common

29 December 2026 · [Implementation](paired.py) · [Independent mass projection derivation](../audit/local_projection.md) · [CC BY 4.0](../LICENSE.md)

## What is known

Let two real symmetric matrices $A_0,A_1$ in a common $d$-dimensional Euclidean space both be positive definite (a minimum), or both have precisely one strictly negative and all remaining eigenvalues strictly positive (a first-order saddle). Assume this inertia independently. Let $V$ have $p$ orthonormal columns and satisfy

$$
(I-VV^T)(A_1-A_0)(I-VV^T)=0.
$$

All we require as measured data are $Y_i=A_iV$, in addition to that structural condition. For $Q$ an orthonormal basis of the complement, in $[V,Q]$ coordinates write

$$
 A_i=\begin{pmatrix}T_i&Z_i^T\\Z_i&C\end{pmatrix},
\qquad T_i=V^TY_i,\quad Z_i=Q^T Y_i .
$$

The lower blocks $C$ are **identical and unobserved**. The two off-diagonal blocks may differ. We never set either one to zero in the error estimate. Code uses $(I-VV^T)Y_i$ directly. This adds zero singular values and leaves the required norms and traces unchanged.

**How the common complement arises.** Use a geometry with six independent rigid directions and a Cartesian Hessian $K$. Orthogonalize the rigid basis $R$ and its internal complement $B$ in the original mass metric. For the new mass $M_i$, let $S$ span the internal-coordinate images of the Cartesian axes on the changed atoms, i.e. the corresponding columns of $B^T$. Choose $S$ orthonormal, using the union of all changed sites. The mass-corrected internal basis is

$$
X_i=-(R^TM_iR)^{-1}R^TM_iBS,\quad D_i=BS+RX_i,\qquad
B_i=B+J_i S^T,\qquad J_i=D_i(D_i^TM_iD_i)^{-1/2}-BS.
$$

On $\ker S^T$ the old internal displacements vanish at the substituted sites. Their mass inner products with each other and with every vector are unchanged. They therefore remain orthogonal to both the rigid directions and $D_i$. This proves $B_i^TM_i B_i=I$ and $R^TM_i B_i=0$. For $A_i=B_i^TK B_i$ the change from $B^TK B$ is

$$
(B^TKJ_i)S^T+S(B^TKJ_i)^T+S(J_i^TKJ_i)S^T.
$$

Any $V$ containing $S$ gives the common complement. All mass choices together require at most $p+6$ products with $K$, counting $KR$ and $KBV$ once. No spatial symmetry, continuous rotational kernel, differentiability with respect to mass or small mass difference is used. The [projection note](../audit/local_projection.md) explains how to reduce the six extra columns when more is known about translations.

## A sharp upper bound on each negative root

For a saddle require $T_i$ to have exactly one negative eigenvalue $-\theta_i$ and no zero. For readability omit $i$ and write $-s$ for the negative eigenvalue of $A$. Then

$$
\theta\le s\le -\lambda_{\min}(Y T^{-1}Y^T).
$$

The first inequality is Rayleigh–Ritz. By inertia and the Schur complement $C-ZT^{-1}Z^T$ is positive definite. Replacing $C$ by $ZT^{-1}Z^T$ decreases the whole matrix in positive-semidefinite order and gives exactly $Y T^{-1}Y^T$. This proves the second inequality. At fixed $T,Z$ one can approach the second endpoint by adding $\varepsilon I$ to the replacement, and the first by sending $C$ to positive infinity times the identity. The latter follows by taking the Schur complement at a negative spectral parameter. These are sharp **individual** limits for one record with only inertia constrained. They need not be jointly sharp for the pair. In a thin QR factorization $Y=UR$, the nonzero spectrum needed is that of the small $R T^{-1}R^T$.

For a numerical cross-check the code intersects with $\theta+\|r\|^2/\theta$ from the [Ritz residual inequality](../audit/negative_ratio.md#1-what-the-record-contains). If a negative direction has not been seen, the saddle calculation requests more products. Finding one negative direction cannot exclude a second hidden one without additional information.

## Thermal determinant difference

Use a positive inverse-temperature conversion $b$ and put $t_j=(2\pi j/b)^2$. At a minimum take $a=0$. At a saddle take $a$ at least as large as both $s_i$, using the preceding upper bounds. This calculation requires $t_1>a$. Define

$$
\psi_b(x)=\sum_{j=1}^\infty\log(1+x/t_j)
=\begin{cases}
\log(\sinh z/z)&x>0,\\
0&x=0,\\
\log(\sin z/z)&-t_1<x<0,
\end{cases}
\qquad z=b\sqrt{|x|}/2 .
$$

The identities follow from the [sinh product](https://dlmf.nist.gov/4.36.E1) and [sine product](https://dlmf.nist.gov/4.22.E1). The finite-dimensional series converge absolutely. Consider

$$
H=\mathrm{tr}\,\psi_b(A_0)-\mathrm{tr}\,\psi_b(A_1),\quad
H_V=\mathrm{tr}\,\psi_b(T_0)-\mathrm{tr}\,\psi_b(T_1).
$$

For every $t=t_j$ put $L_i(t)=Z_i(tI+T_i)^{-1}Z_i^T$ and $D(t)=L_1(t)-L_0(t)$. The term of $H-H_V$ at $t$ is

$$
\log\det(tI+C-L_0)-\log\det(tI+C-L_1).
$$

Both Schur complements dominate $(t-a)I$. Indeed their quadratic forms are minima of the full shifted forms over the first $p$ coordinates. Along the straight line from the second to the first complement the inverse lies between zero and $I/(t-a)$. Integrate the derivative of log determinant, that is, the trace of this inverse times $D$. Separating positive and negative eigenvalues of $D$ yields the enclosure

$$
\frac{\mathrm{tr}\,D-\|D\|_*}{2(t-a)}
\ \le\ \text{term}\ \le\
\frac{\mathrm{tr}\,D+\|D\|_*}{2(t-a)} .
$$

The nuclear norm may be replaced by $\sqrt{\min(d-p,2p)}\,\|D\|_F$. This bound vanishes if the two observed responses agree, regardless of the size of the unknown block or the spectra of unexcited modes.

**An explicit remainder.** Use the preceding enclosure through shift $J\ge1$. Let $\gamma=1-a/t_{J+1}>0$, $r=\min(d-p,2p)$, $m\ge0$, and put

$$
c_k=\frac{\sqrt r}{\gamma}
\|Z_1 T_1^k Z_1^T-Z_0 T_0^k Z_0^T\|_F\quad (0\le k<m),\qquad
c_m=\frac{1}{\gamma^2}\sum_{i=0}^1\sum_l |\lambda_{il}|^m\|Z_i u_{il}\|^2 ,
$$

where $T_i u_{il}=\lambda_{il} u_{il}$ with orthonormal vectors. The total absolute tail error is at most

$$
\sum_{k=0}^{m}\frac{c_k}{t_1^{k+2}(2k+3)J^{2k+3}} .
$$

In fact $(t+\lambda)^{-1}=\sum_{k<m}(-\lambda)^k t^{-k-1}+(-\lambda)^m/[t^m(t+\lambda)]$. Apply the previous nuclear-norm bound to each difference, bound the last two remainders by sums of rank-one norms and use $t+\lambda\ge\gamma t$. The integral of $x^{-2k-4}$ from $J$ to infinity bounds the remaining series. This finite identity does not require $\|T_i\|<t$. The program uses $J=8$ and $m=3$.

## Isotope readout

Under the frequency-product convention, denote the heavy/light reduced partition factor of a single structure by $\rho$. It is used as $\rho_{\rm reactant}/\rho_{\rm saddle}$. At a minimum $\log\rho=H$. At a first-order saddle discard the negative mode from the stable oscillator sum and include the heavy/light imaginary frequency ratio. The result is

$$
\log\rho=H+g(s_1)-g(s_0),\qquad
g(s)=\psi_b(-s)+\tfrac12\log s=\log[(2/b)\sin(b\sqrt s/2)] .
$$

Take extrema at the root endpoints and include the sine maximum if it lies between them. For the multiplicative one-dimensional correction $z/\sin z$ with **the same frequency scale** the corresponding function becomes $g(s)=\frac12\log s$. This is a separate model choice. The product convention is exact for the usual translation/rotation cancellation on a common physical rigid kernel. For a moving projection with residual rotational curvature, direct external partition factors can introduce the [additional determinant factor](../audit/local_projection.md). Here we target the specified frequency-product convention directly.

Evaluate the two substitutions on each oxygen separately before taking the ratio of their mean reduced partition factors. Average positive quantities on each side with the same weights. Divide lower by upper and upper by lower for an outer interval. An alternative [common-kernel construction](../math/zero_endpoint.md) has no restriction on $t_1$. The results here are algebraic in exact arithmetic. Floating-point evaluation of a bound is a numerical diagnostic until all rounding errors are enclosed.
