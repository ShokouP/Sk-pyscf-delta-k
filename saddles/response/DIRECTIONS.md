# Which nuclear direction deserves the next electronic response solve?

29 December 2026 · Vibrational analysis · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

**Result.** A reference residual matrix can guide single right-hand-side solves for linear combinations of nuclear displacements. For a fixed target metric the largest remaining Hessian interval width after $k$ such solves is bounded by the initial $(k+1)$st width plus a sum of **squared** inner residual costs. Exact solves attain the minimax width for the information model below. The same intervals can certify the sign of a soft mode before the full Hessian is determined.

This is a paper derivation for a stationary electronic reference in exact arithmetic. It uses [the restricted response identity, Eqs. (1)–(3)](VARIATIONAL.md#2-ordered-contraction-and-proof-of-1). No numerical test or runtime claim is made.

## 1. What is available before the first solve?

Fix the mass weighting and a projection onto the vibrational space. Apply the corresponding congruence to the Hessian and the same right transformation to the residual. Write

$$
K_*=K_{\rm ref}-4R^\mathsf{T}QR,\qquad
Q=H^{-1},\qquad 0<mP\preceq H\preceq MP .
\tag{1}
$$

Here $H$ is the real restricted electronic response operator, $P$ is a known positive preconditioner such as a positive diagonal of orbital gaps, $R=B-HX$ contains all reference residual columns, and $K_{\rm ref}$ is the variational Hessian at the same trial $X$. Include nuclear repulsion. A zero virtual trial gives $R=B$ and $K_{\rm ref}=K_0$ in the notation of the linked derivation. This avoids initial virtual response solves. The partial Hessian, overlap-induced terms, reference columns and their assembly still cost work. Keep the reference fixed throughout.

The uncertainty model allows every symmetric inverse in $[A,D]$, initially $A=\ell P^{-1}$ and $D=uP^{-1}$ with $\ell=1/M$, $u=1/m$. If only $m$ is known, take $\ell=0$ and interpret zero eigenvalues of endpoints by closure. All subsequent observations are exact pairs $s=Hw$, equivalently $Qs=w$. The nuclear endpoints and their width are

$$
L=K_{\rm ref}-4R^\mathsf{T}DR,\qquad
U=K_{\rm ref}-4R^\mathsf{T}AR,\qquad
G=U-L=4R^\mathsf{T}(D-A)R .
\tag{2}
$$

Thus $L\preceq K_*\preceq U$. Use one consistent system of units in which the mass-weighted eigenvalues are squared angular frequencies. Electronic stiffness bounds are extra inputs. A positive gap or a few positive electronic Ritz values alone do not certify $m$.

## 2. Updating both endpoints with an unfinished solve

Choose $z$ in nuclear coordinates and approximately solve $Hw=Rz$. Retain the actual action $s=Hw$, even when the residual $e=Rz-s$ is nonzero. Compute

$$
a=w-As,\qquad b=Ds-w,\qquad
A'=A+\frac{aa^\mathsf{T}}{s^\mathsf{T}a},\qquad
D'=D-\frac{bb^\mathsf{T}}{s^\mathsf{T}b}.
\tag{3}
$$

Omit a zero-over-zero update. The nuclear lower endpoint increases by $4(R^\mathsf{T}b)(R^\mathsf{T}b)^\mathsf{T}/(s^\mathsf{T}b)$ and the upper decreases by the analogous term in $a$. Implement $A,D$ by applications of $P^{-1}$ and lists of signed rank-one terms. There is no dense electronic inverse. Cached pairs from other trials of this same $H$ may initialize (3). An occupied-block contribution must first be removed as in [the cached-direction construction](VARIATIONAL.md#4-bounds-and-refinement-with-cached-directions).

**Proof of sharpness.** For any feasible $Q$, $Q-A\succeq0$ maps $s$ to $a$. Cauchy–Schwarz in this quadratic form gives $Q-A\succeq aa^\mathsf{T}/(s^\mathsf{T}a)$, with $a=0$ if the denominator vanishes. Apply the same argument to $D-Q$. Conversely, both new endpoints map $s$ to $w$ and lie in the old interval. Every matrix between them has the same action on $s$, since a positive semidefinite matrix with zero quadratic form on $s$ annihilates $s$. Induction proves that the entire new interval is feasible. If $\ell=0$, mix a singular endpoint with any compatible positive definite inverse and take the mixing weight to zero. Consequently (2) gives simultaneous sharp lower and upper eigenvalue bounds for this model. A negative denominator or inconsistent data invalidate this exact-action argument.

## 3. A budget for the outer directions and the inner residuals

Choose a fixed nuclear matrix $E$ with $d$ columns, usually $I$. Measure uncertainty by $G_E=E^\mathsf{T}GE$. Write $\gamma_j$ for eigenvalues in **decreasing** order, padded by zeros. At a step take a unit leading eigenvector $v$ of $G_E$ and request the single right-hand side $Rz$ for $z=Ev$. If the leading eigenvalue is zero, stop. Ties allow any leading eigenvector.

**Proved bound.** For step $i$ define $\eta_i=4(u-\ell)e_i^\mathsf{T}P^{-1}e_i$. Then

$$
\boxed{\displaystyle
\gamma_1(G_E^{(k)})\le
\gamma_{k+1}(G_E^{(0)})+\sum_{i=1}^k\eta_i.}
\tag{4}
$$

Indeed $0\preceq D'-A'\preceq D-A\preceq(u-\ell)P^{-1}$ and $(D'-A')s=0$. Hence, with $J=G_E'$,

$$
v^\mathsf{T}Jv=4e^\mathsf{T}(D'-A')e\le\eta_i .
$$

Split $J$ as $J^{1/2}(I-vv^\mathsf{T})J^{1/2}$ plus $J^{1/2}vv^\mathsf{T}J^{1/2}$. The first summand has the eigenvalues of the compression of $J$ to $v^\perp$ with a zero appended. Since $J\preceq G_E$, these are at most $\gamma_{j+1}(G_E)$ at index $j$. The second summand has norm at most $\eta_i$. The min–max principle gives $\gamma_j(J)\le\gamma_{j+1}(G_E)+\eta_i$. Iteration proves (4).

For a desired width $\delta$ choose a $k>0$ with $\gamma_{k+1}(G_E^{(0)})<\delta$ and allocate the difference across the $k$ inner budgets, for example equally. Stop each inner solve when its measured $\eta_i$ fits its budget. The endpoint test can stop the outer loop earlier. With $E=I$, exact solves suffice in at most $\operatorname{rank}G^{(0)}$ directions. Substantial savings require a small relevant tail or an early decision.

**Matching worst case for exact queries.** Count one exact vector observation per step. The strategy may adaptively request $Qs$ for any $s$, or $Hw$ for any $w$, and sees no further information about the electronic operator. Answer throughout with the initial midpoint $Q_c=(A_0+D_0)/2$. The midpoint stays fixed under (3) because $a=b=(D-A)s/2$. Each width decrease is positive semidefinite of rank at most one. For $k<d$ there is a direction in the initial leading $(k+1)$-dimensional subspace untouched by all $k$ subtractions. Thus the worst remaining width is at least $\gamma_{k+1}(G_E^{(0)})$, matching (4) for exact inverse queries. This lower bound concerns the interval width. It does not count an entire iterative solve as one observation if its internal products are also supplied.

## 4. Stopping for a saddle or the softest positive frequencies

Now use **increasing** eigenvalues $\lambda_j$ for physical modes. Exactly one negative mode with all remaining modes positive is certified by

$$
\lambda_1(U)<0<\lambda_2(L).
\tag{5}
$$

Two negative modes are guaranteed if $\lambda_2(U)<0$, and no negative mode is possible if $\lambda_1(L)\ge0$. Nuclear stationarity must be checked separately. For each desired positive mode $j$ with $\lambda_j(L)>0$, the angular frequency lies in $[\sqrt{\lambda_j(L)},\sqrt{\lambda_j(U)}]$. Stop when the required signs are established and each requested interval has the desired width. For $E=I$ each such width is at most $\sqrt{\gamma_1(G)}$ by eigenvalue monotonicity and subadditivity of the square root. Using the actual endpoint difference is often sharper. These are ordered frequencies, with no assumption that individual eigenvectors remain identifiable at crossings.

**Optional targeting.** To test a threshold $\tau$ in squared-frequency units, suppose $U-\tau I$ has $j$ negative eigenvalues and no zero. Let $Z$ contain its orthonormal positive eigenvectors and $C=Z^\mathsf{T}(U-\tau I)Z$. If the positive space is nonempty choose $E=ZC^{-1/2}$. Then $\gamma_1(G_E)<1$ implies that $L-\tau I$ is positive on that entire space, so exactly $j$ modes lie below $\tau$. Otherwise $Ev$ targets the largest possible fractional loss of curvature on this space. With $\tau=0$ and one negative mode already certified by $U$, large uncertainty confined to that negative direction does not consume the next solve. Use the direct endpoint test first. If $U-\tau I$ is singular, use $E=I$. Recomputing $E$ after a solve retains the one-step bound in Section 3 but loses its fixed-metric telescoping guarantee.

~~~text
Initialize A, D and the fixed Kref, R. Process any trusted cached action pairs.
For each remaining right-hand-side slot:
    Form L, U, G from (2). Return if the requested signs or intervals are resolved.
    Choose E = I for the global budget, or the positive-space metric above.
    Take the top eigenpair (g, v) of transpose(E) G E.
    If g is zero, return the available bounds or change to the global metric.
    Solve H w = R (E v) approximately, retaining the matching action s = H w.
    Stop the inner solve at its allocated residual budget from (4).
    Update the two inverse endpoints by (3).
Return the final L, U and any unresolved sign or width tests.
~~~

## 5. Limits of the savings

**Some cases require every direction.** Take $P=R=I_n$, $Q_c=\alpha I_n$ with $\ell<\alpha<u$, and $K_{\rm ref}=(\delta+4\alpha)I_n$. Answer fewer than $n$ adaptive exact queries using $Q_c$. Choose a unit $c$ orthogonal to every observed $s$. The alternative $Q_c+\beta cc^\mathsf{T}$ agrees on all observations for $0<\beta\le u-\alpha$. If $0<\delta<4\beta$, the two nuclear Hessians are $\delta I_n$ and $\delta I_n-4\beta cc^\mathsf{T}$. One is positive definite and the other has exactly one negative eigenvalue. Both have a strict gap at zero. This is an algebraic completion argument and makes no assertion that a particular molecule realizes both models.

**Missing stiffness or noisy actions.** Without $m$, any unseen $c$ with $R^\mathsf{T}c\ne0$ permits arbitrarily large positive additions to $Q$ along $c$ while preserving the action record and any upper bound on $H$. A finite lower nuclear endpoint then needs more information. Also, (3) tolerates an incomplete solve, but requires an accurate action. A recursively estimated residual or a noisy matrix product treated as exact can produce a false enclosure. Use separately justified action-error bounds or recompute trustworthy products before applying this construction. Model and stationarity errors remain separate as described in [the reference error analysis](VARIATIONAL.md#6-what-a-low-precision-calculation-can-certify).
