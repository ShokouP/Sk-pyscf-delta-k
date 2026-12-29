# Local force-constant products for a harmonic isotope ratio at a saddle

29 December 2026 · Molecular vibrations and numerical linear algebra · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

Changing a few nuclear masses leaves a mass-independent Cartesian force-constant matrix unchanged. Can one bound the entire positive-mode partition-function ratio at a first-order saddle using products with the original matrix, starting only at the changed sites?

**Conditional answer.** A local Krylov space that supplies a certified negative direction with a positive orthogonal complement suffices. Two scalar quadratures enclose the original and substituted negative roots. A block projection and the same scalar quadratures then give upper and lower bounds on the positive oscillator ratio at every temperature. The bounds are finite products on small matrices. They require no truncation of the thermal infinite product and have no pole when a thermal shift equals a negative eigenvalue's magnitude.

The local attribute refers to the initial coordinate columns and the mass update. Later Krylov vectors may extend across the molecule. The result assumes a specified exact kernel and a positive spectral endpoint, or comparable independent certification. Local observations alone cannot always establish the index of the entire Hessian.

## 1. Target and information

Let $K$ be a fixed real symmetric Cartesian Hessian, $\mathsf M_{\rm H}$ the original positive diagonal mass matrix with three entries per atom, and $\mathsf M_{\rm D}\succeq\mathsf M_{\rm H}$ a second assignment. H and D label the lighter and heavier assignments. One common light baseline can support many choices of changed atoms. Use

$$
A_{\rm full}=\mathsf M_{\rm H}^{-1/2}K \mathsf M_{\rm H}^{-1/2},\qquad
\mathsf M_{\rm H}^{-1/2}\mathsf M_{\rm D}\mathsf M_{\rm H}^{-1/2}
=I+BB^\top .
$$

The columns of $B$ are the changed coordinate vectors scaled by the square roots of their relative mass increases. For $k$ changed atoms their count is at most $3k$. Assume the exact kernel of $A_{\rm full}$ is known, with orthogonal projector $P_0$. For a nonlinear molecule at a stationary point of a continuously translation- and rotation-invariant potential this can be the six mass-weighted rigid fields, provided there are no other zero modes. The treatment of a finite grid requires care in Section 8.

On $\mathcal X=\ker(P_0)$ write $A=A_{\rm full}|_{\mathcal X}$. Assume

$$
\lambda_1(A)<0<\ell\le\lambda_2(A),\qquad A\preceq U I,
\tag{1}
$$

with eigenvalues ordered increasingly and at least one positive mode. A product with $A$ uses one product with the original $K$ and known mass scalings and projections. No eigenvectors of $A$ are assumed. Neither species needs a point-group symmetry.

Write $-s_i$ for the unique negative eigenvalue at assignment $i\in\{\mathrm H,\mathrm D\}$. Let $\lambda_{ij}>0$ denote all its positive eigenvalues. The targets are $s_{\rm H},s_{\rm D}$ and

$$
\log\frac{Q_{\rm H}^{+}}{Q_{\rm D}^{+}}=
\sum_j\left[\phi_b(\lambda_{{\rm D}j})-\phi_b(\lambda_{{\rm H}j})\right],
\qquad \phi_b(x)=\log[2\sinh(b\sqrt x/2)],\quad b=\hbar/(k_{\rm B}T)>0 .
\tag{2}
$$

Frequencies are angular frequencies. The unstable mode does not enter either oscillator product. The ratio includes the harmonic zero-point factor. Rigid-rotor and translational factors, if wanted, can be computed separately from the two masses and common geometry.

**Eliminate the common null space first.** Set

$$
L=(I-P_0)B(I+B^\top P_0 B)^{-1/2},\qquad
S_{\rm H}=I,\qquad S_{\rm D}=I+LL^\top \quad\text{on }\mathcal X .
\tag{3}
$$

The nonzero eigenvalues at mass $i$ are exactly those of $A x=\lambda S_i x$. Indeed for $\lambda\ne0$ the null-space rows of the full generalized eigen-equation require orthogonality in the new mass metric. Eliminating these rows takes the Schur complement of $I+BB^\top$ on $\mathcal X$. With $B_0=P_0B$ its middle factor is $I-B_0^\top(I+B_0B_0^\top)^{-1} B_0=(I+B_0^\top B_0)^{-1}$, giving (3). This step accounts for movement of the mass-weighted kernel. Simply projecting the diagonal mass change misses this factor. Congruence by an invertible positive mass matrix preserves inertia.

## 2. A saddle direction from the original local products

Take a unit $q$ from the block space $\mathcal K_h(A,L)=\operatorname{span}\{L,AL,\ldots,A^{h-1}L\}$. One choice is a lowest Ritz vector. Form

$$
p=q^\top A q,\quad P=I-qq^\top,\quad z=PAq,\quad
C=PAP|_{q^\perp}.
$$

Require $p<0$ and certify $C\succeq c I$ for some $c>0$. A sufficient test using (1) is

$$
c=\ell-\frac{\|z\|^2}{\ell-p}>0 .
\tag{4}
$$

For any unit $v\perp q$, the larger eigenvalue of the compression to $q,v$ is at least $\ell$ by min–max. Its first diagonal entry is $p<\ell$. Taking the determinant after subtracting $\ell I$ gives $v^\top C v\ge\ell-|v^\top z|^2/(\ell-p)$, proving (4). A failed test can be followed by more local iterations. It does not prove a second negative mode.

If any seed overlaps the negative eigenvector, that vector belongs to the finite cyclic space generated by the seeds. A polynomial that is one on the negative eigenvalue and zero at every distinct positive eigenvalue isolates it. Thus in exact finite dimension the test eventually succeeds for the lowest Ritz direction. There is no general guarantee of a small iteration count.

**One positive complement for both masses.** In the split $q\oplus q^\perp$ write

$$
A=\begin{bmatrix}p&z^\top\\z&C\end{bmatrix},\qquad
S_i=\begin{bmatrix}d_i&h_i^\top\\h_i&M_i\end{bmatrix}.
$$

For D let $Y=PL$ and $v=L^\top q$, so $M_{\rm D}=I+YY^\top$ **on this complement**, $h_{\rm D}=Yv$, $d_{\rm D}=1+v^\top v$. In this split $M_i$ denotes a block of $S_i$ only. For H it is the identity and $h_{\rm H}=0$, $d_{\rm H}=1$. Define

$$
\begin{aligned}
w_i&=M_i^{-1}h_i,\qquad \gamma_i=d_i-h_i^\top w_i>0,\\
\alpha_i&=(p-2z^\top w_i+w_i^\top Cw_i)/\gamma_i,\\
r_i&=M_i^{-1/2}(z-Cw_i)/\sqrt{\gamma_i},\qquad
T_i=M_i^{-1/2}CM_i^{-1/2}.
\end{aligned}
\tag{5}
$$

Replacing the first basis vector by $q-w_i$ eliminates the off-diagonal mass block. Scaling the two new diagonal mass blocks to identity gives the ordinary symmetric matrix

$$
\begin{bmatrix}\alpha_i&r_i^\top\\r_i&T_i\end{bmatrix},\qquad
\frac{c}{\|M_i\|_2}I\preceq T_i\preceq U I .
$$

All powers of $M_i$ used here differ from identity only in $\operatorname{ran}Y$. A thin singular value decomposition of $Y$ suffices to apply them. No product with the substituted Cartesian Hessian is needed.

## 3. Two scalar functions with no singular shift on the positive axis

For $x,t\ge0$ define

$$
R_i(x)=r_i^\top(T_i+xI)^{-1}r_i,\qquad
\beta_i(t,x)=r_i^\top(T_i+tI)^{-1}(T_i+xI)^{-1}r_i .
$$

The strictly increasing scalar function $f_i(x)=\alpha_i+x-R_i(x)$ has derivative at least one, is negative at zero by inertia and has its unique positive zero at $s_i$. The Schur complement of $T_i+tI$ gives

$$
\prod_{j\,:\,\lambda_{ij}>0}(\lambda_{ij}+t)
=\det(T_i+tI)\,[1+\beta_i(t,s_i)] .
\tag{6}
$$

In fact $f_i(t)-f_i(s_i)=(t-s_i)[1+\beta_i(t,s_i)]$. Cancel $t-s_i$ in the determinant before numerical evaluation. Formula (6) extends to $t=s_i$ by continuity. The two functions use a positive spectral measure on the positive complement. In particular $\beta_i(t,x)$ decreases with $x$ and stays finite even when the two shifts coincide.

Define $F_\infty=I+Y^\top Y$ and

$$
F(t)=I+tY^\top(C+tI)^{-1}Y .
$$

The determinant of $T_{\rm D}+tI$ divided by that of $T_{\rm H}+tI=C+tI$ is $\det F(t)/\det F_\infty$, by applying the determinant lemma to $C+t(I+YY^\top)$ and dividing by $\det M_{\rm D}$. Thus the desired shifted positive product is

$$
\boxed{\displaystyle
\mathcal P(t)=
\frac{\prod_j(\lambda_{{\rm D}j}+t)}
     {\prod_j(\lambda_{{\rm H}j}+t)}
=\frac{\det F(t)}{\det F_\infty}
 \frac{1+\beta_{\rm D}(t,s_{\rm D})}{1+\beta_{\rm H}(t,s_{\rm H})}.}
\tag{7}
$$

The remaining task is to bound each factor for **all** $t\ge0$ with a fixed number of original products.

## 4. Scalar bounds for the negative roots and the coupling factors

Use scalar Lanczos on $T_i$ with starting vector $r_i/\|r_i\|$ for $m$ steps. The generated spectral measure has total mass $\|r_i\|^2$ after restoring the normalization. If $r_i=0$, put $s_i=-\alpha_i$, set both functions to zero and omit their quadrature. If Lanczos terminates on an invariant cyclic space, diagonalization of the projected matrix gives the exact measure on that space.

Otherwise let $J_m$ be the real symmetric tridiagonal Lanczos matrix, with positive subdiagonals. Use two small quadratures,

* **G** uses $J_m$ unchanged.
* **L** is left Gauss–Radau. Choose $0<\sigma_i<c/\|M_i\|_2$. For $m\ge2$ replace the last diagonal entry of $J_m$ by $\sigma_i+b_{m-1}^2 e_{m-1}^\top(J_{m-1}-\sigma_i I)^{-1}e_{m-1}$, where $b_{m-1}$ is the last subdiagonal. For $m=1$ use $[\sigma_i]$.

For either matrix let $\theta_j$ denote the eigenvalues and $\omega_j=\|r_i\|^2|e_1^\top u_j|^2$ the weights from unit eigenvectors. All nodes are positive. For $R$ and $\beta$, replace the measure by the same nodes and weights using respectively

$$
(\theta+x)^{-1},\qquad [(\theta+t)(\theta+x)]^{-1}.
$$

For both functions, **G gives a lower bound and L gives an upper bound**. For context see [Golub and Meurant, *Matrices, moments and quadrature*, Theorem 3.1 and the Gauss–Radau construction, pp. 5–6](https://gerard-meurant.fr/mmq_1993.pdf#page=5). Here is a direct justification for these kernels. The $m$-step Jacobi matrix matches the starting-vector moments through degree $2m-1$. A tridiagonal walk from the first entry must use at least $2m$ steps to visit row $m+1$ and return. Changing the last diagonal first affects degree $2m-1$, so L is exact through degree $2m-2$. The chosen entry makes $\sigma_i$ its lowest node by the Schur complement. Both kernels have derivatives of alternating sign on the positive axis by the product rule. For G, Hermite interpolation with doubled nodes has nonnegative error because the derivative of order $2m$ is nonnegative and the nodal polynomial is a square. For L the left endpoint is a simple node and the other nodes are doubled. The derivative of order $2m-1$ is nonpositive and the additional factor $\theta-\sigma_i$ is nonnegative on the true support. Integrating these interpolation errors proves the inequalities, including at $t=x$.

Let $s_i^-$ be the nonnegative root of $\alpha_i+x-R_i^{\rm G}(x)=0$, or zero if this approximate function is already nonnegative at zero. Let $s_i^+$ be the root for $R_i^{\rm L}$. Both approximate functions are strictly increasing. The upper root exists because the L function is negative at zero. Thus

$$
s_i^-\le s_i\le s_i^+,\qquad
1+\beta_i^{\rm G}(t,s_i^+)\le 1+\beta_i(t,s_i)
\le 1+\beta_i^{\rm L}(t,s_i^-).
\tag{8}
$$

Bisection can start at zero and $\max(0,-\alpha_i)+R_i^{\rm L}(0)$. Keep outward root brackets if terminating early. Since $S_{\rm D}\succeq I$, the Rayleigh characterization also gives $s_{\rm H}/\|S_{\rm D}\|_2\le s_{\rm D}\le s_{\rm H}$.

**Determinant form of each scalar bound.** For a rule evaluated at $x$ set $\Theta=\operatorname{diag}(\theta_j)$ and $u_j=\sqrt{\omega_j/(\theta_j+x)}$. Then

$$
1+\sum_j\frac{\omega_j}{(\theta_j+t)(\theta_j+x)}
=\frac{\det(\Theta+uu^\top+tI)}{\det(\Theta+tI)}.
\tag{9}
$$

The lower and upper endpoints are thus ratios of shifted determinants of small positive matrices. This property permits an exact summation of each bound in Section 6.

## 5. Two positive matrix bounds for the mass determinant

Take any column-orthonormal $V$ in $q^\perp$ containing $\operatorname{ran}Y$ in its range, for instance an orthogonalized basis of $\mathcal K_m(C,Y)$ with dependent columns removed. Define

$$
\begin{aligned}
J&=V^\top C V,\qquad D=J^{1/2}V^\top Y,\qquad N=CV-VJ,\\
J_-&=J,\qquad J_+=J+J^{-1/2}N^\top N J^{-1/2},\\
F_\pm(t)&=F_\infty-D^\top(J_\pm+tI)^{-1}D.
\end{aligned}
$$

The sign subscript labels the two bounds. For every $t\ge0$,

$$
I\preceq F_-(t)\preceq F(t)\preceq F_+(t)\preceq F_\infty .
\tag{10}
$$

For related block Gauss and Gauss–Radau bounds see [Zimmerling, Druskin and Simoncini, arXiv:2407.21505, Proposition 3, pp. 12–13](https://arxiv.org/pdf/2407.21505#page=12). The pair in (10) follows from two direct projections. In particular the construction does not need full block rank at every Lanczos step.

**Proof.** For any positive definite $H$, columns $W$ and orthonormal trial basis $V$, one has

$$
W^\top H^{-1}W\succeq W^\top V(V^\top H V)^{-1}V^\top W .
$$

The difference is the Gram matrix of $H^{-1/2}W$ projected off $\operatorname{ran}(H^{1/2}V)$. Apply this inequality with $H=C+tI$, $W=Y$. Multiplication by $t$ and addition of $I$ give $F_-$ because $VV^\top Y=Y$.

For the other direction use

$$
F_\infty-F(t)=(C^{1/2}Y)^\top(C+tI)^{-1}(C^{1/2}Y).
$$

Apply the same projection inequality with trial basis $C^{1/2}V J^{-1/2}$. This basis is orthonormal, its compressed $C$ is $J^{-1/2}V^\top C^2 V J^{-1/2}=J_+$, and the projected right side is $D$. This proves the upper bound. The large square root $C^{1/2}$ occurs only in the proof. When $V$ is invariant, $N=0$ and the bounds coincide.

Set $X_\pm=J_\pm-D F_\infty^{-1}D^\top$. These matrices are positive definite by the Schur complement at $t=0$, since $J_\pm>0$ and $F_\pm(0)\succeq I$. Thus monotonicity of the determinant on positive definite matrices and the determinant lemma give

$$
\frac{\det(X_-+tI)}{\det(J_-+tI)}
\le\frac{\det F(t)}{\det F_\infty}
\le\frac{\det(X_++tI)}{\det(J_++tI)} .
\tag{11}
$$

For $Y=0$ set this entire factor to one. At $t=0$ the central factor is known exactly as $1/\det F_\infty$.

## 6. A finite answer for the entire infinite product

For equal-size positive definite small matrices $X,J$ define

$$
\mathcal D_b(X,J)=\operatorname{tr}\phi_b(X)-\operatorname{tr}\phi_b(J)
-\tfrac12\log\frac{\det X}{\det J}.
$$

If a determinant factor is absent, its contribution is zero. With $t_j=(2\pi j/b)^2$ the [hyperbolic sine product, NIST DLMF Eq. 4.36.1](https://dlmf.nist.gov/4.36.E1) gives

$$
\mathcal D_b(X,J)=\sum_{j\ge1}\log\frac{\det(X+t_j I)}{\det(J+t_j I)},\qquad
\log\frac{Q_{\rm H}^+}{Q_{\rm D}^+}
=\tfrac12\log\mathcal P(0)+\sum_{j\ge1}\log\mathcal P(t_j).
\tag{12}
$$

Each series is absolutely convergent because the two determinants have equal degree and their ratio is $1+O(1/t_j)$. Equation (12) is an identity for finite positive spectra. It holds at every $b>0$.

Use these quantities, all obtainable from the small matrices,

* $D_\pm=\mathcal D_b(X_\pm,J_\pm)$ from (11).
* $B_i^-=\mathcal D_b(\Theta+uu^\top,\Theta)$ from (9) using rule G at $x=s_i^+$, and $B_i^+$ using rule L at $x=s_i^-$. Let $b_i^\pm(t)$ denote the corresponding determinant ratios in (9), including the leading one.
* Bounds on the log product at zero are

$$
\begin{aligned}
Z_-&=-\log\det F_\infty+\log b_{\rm D}^-(0)-\log b_{\rm H}^+(0),\\
Z_+&=-\log\det F_\infty+\log b_{\rm D}^+(0)-\log b_{\rm H}^-(0).
\end{aligned}
$$

One can additionally intersect this zero-shift interval with the information from

$$
\mathcal P(0)=\frac{s_{\rm H}}{s_{\rm D}\det S_{\rm D}},\qquad
\det S_{\rm D}=\det(I+L^\top L).
$$

The equality follows by taking the determinant of the whole nonsingular generalized problem including the negative root. Use it only with outward bounds on the ratio, for instance $1\le s_{\rm H}/s_{\rm D}\le\|S_{\rm D}\|_2$ if scalar lower endpoints are zero.

**Theorem.** Under (1)–(5), with exact projections and quadratures as above,

$$
\boxed{\begin{aligned}
\log(Q_{\rm H}^+/Q_{\rm D}^+)&\ge
\tfrac12 Z_-+ D_-+B_{\rm D}^- - B_{\rm H}^+,\\
\log(Q_{\rm H}^+/Q_{\rm D}^+)&\le
\tfrac12 Z_++ D_++B_{\rm D}^+ - B_{\rm H}^- .
\end{aligned}}
\tag{13}
$$

Indeed combine (7), (8) and (11) pointwise at every shift, take logarithms and apply (12) separately to each bounding determinant ratio. The unstable-root correction remains regular even if $t_j=s_i$. At exact cyclic termination and exact scalar roots, the two endpoints agree. The eigenvalues of the small matrices do not depend on temperature. Their reuse gives intervals over any set of temperatures without further Hessian products.

Two additional checks follow from monotonicity. Each positive eigenvalue can only decrease under a positive mass increase. To see this, at any threshold $t>0$ the number of generalized eigenvalues above $t$ is the positive index of $A-tS_i$, and $A-tS_{\rm D}\preceq A-tI$. Hence $\log\mathcal P(t)\le0$ for every $t\ge0$ and (2) is nonpositive. The upper bound in (13) may be intersected with zero. For a positive definite reactant there is no unstable split. Use $C=A$, $Y=L$, omit both $B_i^\pm$ and set $Z_-=Z_+=-\log\det F_\infty$. This gives the matching reactant bound needed to form a transition-state ratio with the appropriate mass and inertia factors.

## 7. Computation graph and product budget

For a family of isotope substitutions use a common set of seed coordinates covering all changed sites. Let $W$ be those columns projected off the exact kernel, with redundant columns removed. The columns of each $L$ lie in this seed span. All operations below can use the original matrix only.

1. Form an orthonormal basis of $\mathcal K_h(A,W)$ until a lowest Ritz vector $q$ passes (4), or use a separately certified direction. Reuse the same $q,z,C$ across the family.
2. For each assignment form the thin blocks (3), (5). The operations $M_i^{-1}$ and $M_i^{-1/2}$ are identity plus terms with range in $\operatorname{ran}Y$. If $Y=U_Y\Sigma V_Y^\top$ is a thin singular value decomposition, apply $M_i^\nu$ as $I+U_Y[(I+\Sigma^2)^\nu-I]U_Y^\top$ for the D case.
3. For the determinant block take $V$ spanning $\mathcal K_m(C,Y)$, or a larger shared trial space containing it. Store $V^\top CV$ and $(CV)^\top(CV)$ to form both $J_\pm$ in (10). The latter may equivalently be evaluated from the residual $N$.
4. Construct the two $m$-node scalar rules using (5) in the collected basis. Use (8) to bound the roots and (9) to form the two coupling factors for each mass. Diagonalize only the projected matrices in (9) and (11). Evaluate (13) using sums of the scalar function $\phi_b$ on those small spectra.
5. If the interval is too wide, refine the root bisections or enlarge the common Krylov space. Intersect any successive certified intervals. A wide interval is an unresolved decision.

**Why the substituted products are unnecessary.** Write $\mathcal U_j=\mathcal K_j(A,W)$. Then $q,Y,w_i$ lie in $\mathcal U_h$ and $z,Cw_i,r_i$ lie in $\mathcal U_{h+1}$. On these nested spaces $P$ and the mass corrections introduce only vectors in $\mathcal U_h$, while applying $C$ or $T_i$ increases the index by at most one. Thus all required vectors through $m$ scalar Lanczos steps and the last determinant residual lie in $\mathcal U_{h+m+1}$. Products with the original $A$ through degree $h+m$ suffice. With $r$ independent seed columns this costs at most $r(h+m)$ original vector products in exact arithmetic, excluding any independent spectral endpoint certification. The products can be shared across all subsets of these sites and mass choices. A projected representation storing the required Gram matrices and the final Krylov residual suffices for the remaining small-matrix operations.

The bound counts vector products. Storage, orthogonalization and dense projected work are separate costs. If the union of all seed sites covers most of the molecule, or a useful $q$ needs a long recurrence, the method can lose its computational advantage. A fixed collection of Hessian columns without later products generally does not supply the higher moments used here.

**Two independent moment checks.** In the common-kernel model define $G=(I+L^\top L)^{-1}$ and $\Delta_k=\sum_j(\lambda_{{\rm H}j}^{\,k}-\lambda_{{\rm D}j}^{\,k})$ over the positive spectra. Taking traces and separating the negative root gives

$$
\begin{aligned}
\Delta_1&=\operatorname{tr}(G L^\top A L)+s_{\rm H}-s_{\rm D},\\
\Delta_2&=2\operatorname{tr}(G L^\top A^2 L)
-\operatorname{tr}[(G L^\top A L)^2]-s_{\rm H}^2+s_{\rm D}^2 .
\end{aligned}
$$

Indeed $S_{\rm D}^{-1}=I-LGL^\top$ and the first two full spectral moments are the traces of $S_i^{-1}A$ and its square. Only $L$ and $AL$ are needed beyond the root intervals. Both positive differences are nonnegative. For $t>0$,

$$
0\le -\log\mathcal P(t)-\frac{\Delta_1}{t}
+\frac{\Delta_2}{2t^2}
\le \frac{U^2\Delta_1}{t^3}.
$$

To see this, integrate $1/(t+x)=1/t-x/t^2+x^2/[t^2(t+x)]$ between corresponding ordered D and H positive eigenvalues. This supplies a separate check on sampled shifted products. If explicit thermal shifts are preferred, sum the displayed bounds over $j>J$ with $t=t_j$ for the omitted tail. The sums of $t_j^{-k}$ are $(b/2\pi)^{2k}[\zeta(2k)-\sum_{j=1}^{J}j^{-2k}]$. With exact roots the width of this alternative tail bound is $O(J^{-5})$. Equation (13) needs no such cutoff.

## 8. Limits, missing directions and a finite-grid extension

### 8.1 An invisible negative mode

The cyclic space generated by the update columns is invariant under $A$ at exact termination. On its orthogonal complement $S_{\rm D}=I$ and the two operators coincide. If the negative eigenvector lies in that complement, its magnitude cannot be determined from any of the local moments. For example $A=\operatorname{diag}(d,-a)$ with $d,a>0$ and $L=\eta e_1$ gives identical local moments for all $a>0$. The negative root is the same at both masses and cancels from the positive product ratio. On a verified positive cyclic space use the positive-only version of (13). The absence of a negative Ritz value after a few steps does not certify such invisibility.

If the entire update projects into the known kernel, $L=0$ and all nonzero modes are unchanged. If $Y=0$ but $L\ne0$, the coupling terms in (7) still matter. If an exact additional flat direction is present, it must either be part of a justified common kernel or the zero-shift harmonic partition product is undefined. A very small positive gap can make the quadrature bounds wide without causing a false pole at $s_i$.

### 8.2 Why a discarded rotation can require another input

If $P_0$ projects onto reference rigid directions that are removed by convention but $A_{\rm full}P_0\ne0$, the common-kernel reduction is no longer valid. A three-dimensional algebraic example illustrates the information problem. Discard the direction $(e_1+e_2)/\sqrt2$ at the reference mass, take $A_{\rm full}=\operatorname{diag}(1,d,-a)$ with $a,d>0$, and change the mass metric to $\operatorname{diag}(\mu,1,1)$ with $\mu>1$. All products $A_{\rm full}^j e_1$ are independent of $d$. The reference positive curvature on the retained plane is $(1+d)/2$. At the second mass, the removed mass-weighted direction is proportional to $(\sqrt\mu,1,0)$ and the positive curvature is $(1/\mu+\mu d)/(1+\mu)$. Their ratio depends on $d$. This example concerns the linear projection model and requires no claim that the three coordinates form a molecule.

### 8.3 A correction using extra rigid-direction products

Now take $P_0$ to be the **specified reference rigid projector**, independent of whether its range is a kernel, and put $P_X=I-P_0$. On $\mathcal X$ define the embedding

$$
J_{\rm D}^{\,\rm lift}x=x-P_0B(I+B^\top P_0B)^{-1}B^\top x,\qquad
J_{\rm H}^{\,\rm lift}x=x.
$$

The lifted vector is perpendicular to the discarded space in the new mass metric, as direct multiplication by $P_0(I+BB^\top)$ shows. Its induced mass is still $S_{\rm D}$ from (3). Its force-constant matrix is now

$$
A_i=(J_i^{\,\rm lift})^\top A_{\rm full}J_i^{\,\rm lift}\quad\text{on }\mathcal X .
$$

Set $W=P_X B$ and $G=P_0B(I+B^\top P_0B)^{-1}$. Expanding the lift gives

$$
A_{\rm D}-A_{\rm H}=
 -(P_X A_{\rm full}G)W^\top-W(P_X A_{\rm full}G)^\top
 +W(G^\top A_{\rm full}G)W^\top .
\tag{14}
$$

The range lies in at most twice the number of update columns. It is known from the mass geometry and the action of $A_{\rm full}$ on the discarded rigid directions. If translations are exact null modes, at most three additional reference rotation columns are needed to form it. The subsequent Krylov calculation must include the new range as seeds. This is an explicitly enlarged information model.

Suppose a common $q$ has separately certified positive complements $C_i=P A_i P|_{q^\perp}$ with known lower endpoints, where $P=I-qq^\top$ on $\mathcal X$. Apply (5) to each species using its own $p_i,z_i,C_i$. Verify the single negative mode for each, for example by $\alpha_i-R_i^{\rm G}(0)<0$ and complement positivity. This condition is sufficient because $R_i^{\rm G}(0)\le R_i(0)$. A failed sufficient test can be refined. No common mass-only inertia guarantee is assumed here.

Equation (7) now uses $C_{\rm D}$ in $F(t)$ and gains the factor

$$
\frac{\det(C_{\rm D}+tI)}{\det(C_{\rm H}+tI)}.
$$

Take the positive and negative parts of the small-rank difference from (14),

$$
C_{\rm D}-C_{\rm H}=U_+U_+^\top-U_-U_-^\top,\qquad
C_{\rm H}+U_+U_+^\top=C_{\rm D}+U_-U_-^\top.
$$

Using the common matrix on the right gives the exact extra factor as

$$
\frac{\det[I+U_+^\top(C_{\rm H}+tI)^{-1}U_+]}
     {\det[I+U_-^\top(C_{\rm D}+tI)^{-1}U_-]} .
\tag{15}
$$

**Small determinant bounds for (15).** For either pair $(C_i,U)$ choose a trial basis $V$ containing $U$ in its range and a strict positive lower endpoint $0<d_0<\lambda_{\min}(C_i)$. Let $J=V^\top C_i V$. Choose $V_\perp$ spanning just the residual range $(I-VV^\top)C_iV$ with orthonormal columns. Put $N=V_\perp^\top C_iV$. Define

$$
J_{\rm lo}=J,\qquad
J_{\rm hi}=
\begin{bmatrix}J&N^\top\\
N&d_0I+N(J-d_0I)^{-1}N^\top
\end{bmatrix},\qquad
U_{\rm lo}=V^\top U,\quad U_{\rm hi}=\begin{bmatrix}U_{\rm lo}\\0\end{bmatrix}.
$$

Then the lower and upper bounds for $\det[I+U^\top(C_i+tI)^{-1}U]$ are respectively

$$
\frac{\det(J_j+U_j U_j^\top+tI)}{\det(J_j+tI)},\qquad
j={\rm lo},{\rm hi}.
$$

The lower bound follows from the projection inequality of Section 5. For the upper one, write $C_i-d_0 I$ in an orthonormal basis beginning with $V,V_\perp$. The Schur complement of $J-d_0I$ is positive semidefinite. Replacing that Schur complement by zero gives a smaller matrix. After restoring $d_0 I$ its first two blocks form $J_{\rm hi}$ and its remaining block is $d_0 I$. Inverting after a nonnegative shift reverses the order. The remaining block has zero overlap with $U$, proving the claim.

Use these two pairs of positive determinant ratios in (12), taking a lower numerator and upper denominator for a lower bound and reversing them for the upper bound. Include their zero terms with half weight. The shortcut for $\mathcal P(0)$ via mass and negative roots alone and the monotonicity checks after (13) must be omitted when the force matrices also change. The added terms are needed even if both mass-specific projected Hessians happen to have the same index.

## 9. Interpretation and verification status

The use of local spectral moments for equilibrium isotope fractionation has precedents, including [Dauphas et al., *A general moment NRIXS approach to the determination of equilibrium Fe isotopic fractionation factors* (2012), discussion of partial phonon moments](https://static1.squarespace.com/static/5f8e20128af33977c0b6725f/t/5fb5b93c4dcaeb4cd977be02/1622066213584/1_Dauphas_2012_GCA.pdf#page=17). The results here use a fixed finite Cartesian force matrix, a finite mass update and a single negative mode. They do not infer a molecular saddle from a measured partial density of states. The projection and quadrature tools have the sources cited in Sections 4–6. The shifted factorization, its zero-shift bookkeeping and the combined enclosures are derived in this note.

The proofs are in exact arithmetic. Scaled residuals, numerical ranks, loss of orthogonality, the lower spectral endpoint, approximate roots and the small spectral sums all need controlled error bounds for a machine certificate. In particular an ordinary smallest positive Ritz value generally does not certify the lower endpoint in (1). No numerical experiment, electronic-structure accuracy, wall-clock gain or literature priority is asserted.
