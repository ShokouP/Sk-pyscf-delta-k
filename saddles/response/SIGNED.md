# What the signed exchange–correlation moments determine

29 December 2026 · [Orbital stability question](STIFFNESS.md) · [Experiment](signed.py) · [Response directions](DIRECTIONS.md) · [License](../LICENSE.md)

Which electronic response matrices are still consistent with measured columns of the exchange–correlation kernel and its positive and negative traces? A one-sided trace estimate gives an exact worst case in this information model. The equality is directional. A single missing matrix need not realize every endpoint at once.

## 1. Information supplied by a grid sweep

Use the positive gap-scaled electronic Hessian coordinates of [the static test](NETWORK.md). The word positive here concerns the **scaling gaps**. We test the sign of the response itself. Write the normalized symmetric matrix as

$$
 A=D+K_+-K_-,\qquad
 K_\pm=\sum_g X_g^\mathsf T F_g^\pm X_g,\qquad F_g^\pm\succeq0 .
$$

The baseline $D$ includes the normalized gap, Coulomb and global exchange matrices. In [the grid code](signed.py), the rows of $X_g$ are the transition features divided by the square roots of the gaps. For the occupied–virtual pair $(a,i)$ they are $\phi_a\phi_i$, the three derivatives of this product and, for a kinetic-density functional, $\nabla\phi_a\cdot\nabla\phi_i/2$. The signed local Hessian $F_g$ includes four times the quadrature weight in this convention. This is equivalent to [Eq. (1) of the transfer bound](STIFFNESS.md), where the feature map is twice as large.

A symmetric split of $F_g$ suffices. The code first divides each feature row by its norm (one for an identically zero row) and multiplies the corresponding row and column of the local Hessian by that norm. Splitting this congruence at zero leaves the signed matrix unchanged. It changes the two traces, so scaling is part of the observation protocol. Split after including the weight sign. With $B_{g,\pm}=(F_g^\pm)^{1/2}X_g$ and any fixed probe frame $Y$, one sweep can accumulate

$$
 t_\pm=\sum_g\|B_{g,\pm}\|_F^2,\qquad
 C_\pm=\sum_g B_{g,\pm}^\mathsf T(B_{g,\pm}Y).
$$

The same columns need not be used for both signs in the theorem. The code uses the same frame. For $G$ grid points, $k$ local features, $n$ orbital pairs and $r$ measured columns this costs $O(G(k^3+k^2 n+knr))$ operations once the transitions are available. It retains $O(nr)$ entries in addition to the baseline and work arrays. The example still diagonalizes dense endpoint matrices. This cost can dominate at large $n$.

## 2. Exact uncertainty for one sign

Take a positive semidefinite $K$, an orthonormal $Y$, $C=KY$ and $t=\operatorname{tr}K$. Define

$$
 N=C(Y^\mathsf TC)^\dagger C^\mathsf T,\quad
 J=I-YY^\mathsf T,\quad r=t-\operatorname{tr}N .
$$

Assume consistency of the observations with at least one positive semidefinite input. The compatible matrices are exactly

$$
 K=N+V,\qquad V\succeq0,\quad V=JVJ,\quad \operatorname{tr}V=r. \tag{1}
$$

Indeed $N=K^{1/2}\Pi K^{1/2}$ with the orthogonal projector onto the range of $K^{1/2}Y$. Thus $K-N$ is positive semidefinite and annihilates $Y$. The reverse inclusion follows from $NY=C$ and the trace equality. This is the classical Nyström approximation and trace residual, see [Chen, Epperly, Tropp and Webber, §2](https://tropp.caltech.edu/papers/CETW25-Randomly-Pivoted-CPAM.pdf#page=6) and [Frangella, Tropp and Udell](https://doi.org/10.1137/21M1466244). The argument uses the full measured action, not a requirement that $Y$ select coordinate axes.

For zero residual trace, $V=0$. For a one-dimensional complement $V=rJ$ is known exactly and may be added to $N$ before continuing. Otherwise, for every $x$ the attainable interval for $x^\mathsf T V x$ is $[0,r\|Jx\|^2]$. If $Jx\ne0$, place the trace on the normalized $Jx$ for the maximum and on an orthogonal unit vector in the complement for the minimum. When $Jx=0$ both values are zero. Convexity gives all intermediate values.

## 3. A sharp electronic stability test

After absorbing any one-dimensional complements, write

$$
 A_c=D+N_+-N_-,\quad A_l=A_c-r_-J_-,\quad A_u=A_c+r_+J_+ .
$$

Here $K_+,K_-$ may independently be any matrices with the two sign records. In this enlarged model $A_l\preceq A\preceq A_u$ and

$$
 \min_A\lambda_{\min}(A)=\lambda_{\min}(A_l),\qquad
 \max_A\lambda_{\max}(A)=\lambda_{\max}(A_u). \tag{2}
$$

To attain the first value take a bottom eigenvector of $A_l$. Use (1) to maximize its negative-sign quadratic form and minimize the positive one. Then its Rayleigh quotient equals the lower bound. Reverse the choices for a top eigenvector of $A_u$. This proves both identities. Consequently $A_l\succ0$ is necessary and sufficient to certify strict positivity for **every completion in the stated model**. A failed test alone cannot establish an instability of the true molecule. Geometrically realizable grid features need not allow independent residuals.

## 4. Consequence for nuclear curvature

Assume $A_l\succ0$ and known fixed matrices $K_0=K_0^\mathsf T$ and $R$. In gap-scaled units the possible nuclear matrices are $K=K_0-4R^\mathsf T A^{-1}R$. Keep the overlap, explicit derivatives and right-hand sides fixed as specified in [the response derivation](VARIATIONAL.md). Let $K_l,K_u$ denote this formula with $A_l,A_u$, respectively. Then $K_l\preceq K\preceq K_u$. For **each** nuclear vector $z$ both endpoint quadratic forms are attainable.

For the lower endpoint fix $x=A_l^{-1}Rz$. The construction of Section 3 applied to $x$ gives $x^\mathsf T(A-A_l)x=0$. Positive semidefiniteness forces $(A-A_l)x=0$, so $A^{-1}Rz=x$ and $Kz=K_lz$. The upper endpoint follows by using $A_u$ and the opposite signs. Convex interpolation of the two sign records and continuity of inversion give all scalar values in between. The same proof applies after a fixed mass projection. In particular the smallest possible bottom nuclear eigenvalue and largest possible top eigenvalue are the corresponding endpoint eigenvalues. No such joint claim is made for all intermediate ordered frequencies.

No step requires a tensor geometry assumption. The argument concerns a fixed finite matrix with exact actions. When the measured Gram matrix is nearly singular, [the code](signed.py) drops small directions and uses $I$ instead of the smaller complement projector for that sign. This retains a weaker bound in exact arithmetic. Numerical eigenspaces, signed trace cancellation, fitting error, SCF error and assembly roundoff still require separate allowances. Reference spectra in the small experiment audit the endpoints, without supplying a true spectral bound to form them.
