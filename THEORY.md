# What the method controls

This note describes the algorithm in the source tree. It separates identities in exact arithmetic, a conditional network bound, finite-precision choices and the checks made on a numerical solution. The calculations concern fixed nuclei and real closed-shell, spin-summed densities.

**Additional results in 0.2.0.** See [cost and cancellation across cuts](NETWORK.md), [monomer moments](MOMENTS.md), [four projections after removing free terms](CENTERED.md), [degree-five construction](experiments/fifth.md), [direct orbital checks](LOCAL.md) and [archived calculations](experiments/README.md). Those arguments concern reusable intermolecular Coulomb blocks. Their conditional storage bound gives no speed estimate for the iterative solver below.

## 1. The target and a trial exchange

Let $S$ be positive definite. A density $D=2 C_o C_o^\top$ uses $C_o^\top S C_o=I$. With real symmetric, Coulomb-metric orthogonalized density-fitting (DF) factors $B_p$, the fitted exchange map is

$$K(D)=\sum_p B_p D B_p.$$

A global hybrid with exact-exchange fraction $a$ contributes $-aK/2$ to the Fock matrix and $-a\langle D,K(D)\rangle/4$ to the energy. Here $\langle A,B\rangle=\mathrm{tr}(A^\top B)$. With range separation, replace $aK$ by $a_{\rm SR} K+(a_{\rm LR}-a_{\rm SR})K_\omega$. The two maps have separate integral tensors and caches. A pure GGA with zero exact exchange has no such cost to remove.

The main comparison keeps the DF approximation identical in all methods. A second option targets conventional four-center integrals. In that option the fitted response is a trial model only.

### Density feedback

Let $D_*$ denote the density actually represented by the cache. Form

$$X=S^{1/2}(D-D_*)S^{1/2}=V\Lambda V^\top.$$

Discard the smallest absolute eigenvalues whose sum of squares does not exceed $\tau^2$. Write $X=X_r+R$. Retain both signs. For $U=S^{-1/2}V_r$ the update of the stored density is $U\Lambda_rU^\top$, and the exchange update is a difference of Gram products with factors $B_p U_\pm|\Lambda_\pm|^{1/2}$. The code also has a single-pass signed multiplication for small ranks. It stores expanded FP32 factors with axes (output AO, auxiliary, input AO), then performs the products and converts the result to FP64 before adding it to the cache. Large movements or expensive ranks use the occupied-space rebuild instead. Ill-conditioned overlap matrices can make absolute FP32 rebuild errors important, so small updates near a native anchor may keep a larger rank.

The returned trial matrix includes a temporary estimate for $R$. In the default method, with $L=S^{1/2}$, $z_{pi}=(B_p)_{ii}/S_{ii}$ and $G=z^\top z$, the estimate is

$$T(R)=L[G\odot R]L.$$

This is a particular tensor-hypercontraction form. The temporary estimate never enters the represented state. Conditional on exact initial data and exact arithmetic, the cache equals $K(D_*)$ after each retained update by linearity. Thus the only truncation error at that step is $T(R)-K(L^{-1}RL^{-1})$. There is no sum of past discarded tails. Floating-point errors in retained contributions can accumulate and are removed by native refreshes. This identity does not bound them. The same distinction applies when a rebuild drops near-zero eigenvalues of an untagged initial density.

For a fixed linear surrogate the error is at most the induced Frobenius norm of the difference of these two maps times $\tau$. The implementation does not pretend to know that norm. Its tolerance is a density tolerance. In particular it does not guarantee any requested energy accuracy.

### Energy and potential matching

For the exact linear exchange map the energy difference between $A$ and $D$ is $-a\langle D-A,K(D)+K(A)\rangle/4$. In a trial SCF run the code uses this trapezoidal expression with the successive trial values to reduce noise. When the surrogate changes, the sum can depend on the path. It is never the reported energy or the reference for accepting a grid correction.

Let $E_h,E_l$ be the high and low models, $f=E_h-E_l$. At anchor $A$ use

$$E_l(D)+ f(A)+\langle Q,D-A\rangle,\qquad Q=\nabla f(A).$$

For the DF target shared by both grids, the high-low difference contains only the semilocal grid contribution. The code removes trial J/K differences before constructing $Q$. For a four-center target it adds the true high-low difference of two-electron potentials, $V_\Delta=J_h-J_l-(a/2)(K_h-K_l)$, and the corresponding energy difference $\langle A,V_\Delta(A)\rangle/2$ at the anchor. The low J/K for this comparison are rebuilt in FP64. Both exchange channels enter $V_\Delta$ for a range-separated functional.

For any self-adjoint linear two-electron map with energy $\langle D,V(D)\rangle/2$, the residual after this match equals $\langle D-A,V_\Delta(D-A)\rangle/2$, by expansion. The anchor constant matters. Using half the dot product of a predicted potential with $D$ would generally lose a cross term. Quantizing $Q$ adds a term bounded by $\|Q_{\rm stored}-Q\|_F\|D-A\|_F$. Grid terms can be nonlinear. The code explicitly evaluates the scalar high-low defect at a trial solution.

### Acceptance

At every fine check, unmodified PySCF J/K routines and the requested quadrature evaluate the actual potential on the trial density. Acceptance requires a positive difference between the least virtual and greatest occupied eigenvalues of the two diagonal Fock blocks, a small orbital gradient and a small model defect. An unsuccessful match leads to native fine-grid iterations. The native path uses the same orbital-gradient gate but does not require a model defect. Computation fails explicitly if the native path does not converge or pass the gate.

These are tests for a stationary closed-shell solution. They do not certify the global minimum, stability against spin or spatial symmetry breaking, completeness of the basis, accurate experimental properties, or a universal bound on energy error.

### A posteriori bounds for a single frozen-Fock step

Work in orthonormal coordinates. Let $P$ be the current rank-$o$ single-spin occupied projector and $Q$ the projector onto the lowest $o$ eigenvectors of this **fixed** Hermitian Fock matrix. Write the matrix in the current occupied/virtual basis as

$$F=\begin{pmatrix}A & B^\top\\ B & C\end{pmatrix},\quad
\delta=\lambda_{\min}(C)-\lambda_{\max}(A)>0,\quad g=2\|B\|_F.$$

The last factor of two is the [PySCF restricted orbital gradient convention](https://pyscf.org/_modules/pyscf/scf/hf.html#get_grad). By the min-max principle $\lambda_o(F)\le\lambda_{\max}(A)$ and $\lambda_{o+1}(F)\ge\lambda_{\min}(C)$ in increasing order. In particular $Q$ is unambiguous. Stack its orthonormal eigenvectors as $(U^\top,V^\top)^\top$ with eigenvalues $\Lambda$. The lower block equation is $CV-V\Lambda=-BU$. Diagonalizing $C$ separates every denominator by at least $\delta$. Since $\|U\|_2\le1$, this gives $\|V\|_F\le\|B\|_F/\delta$. Consequently

$$\|P-Q\|_F=\sqrt{2}\|V\|_F\le\frac{g}{\sqrt{2}\delta},\qquad
\sin\theta_{\max}=\|V\|_2\le\min\{1,g/(2\delta)\}.$$

For the linear energy with spin multiplicity two, set $t=\mathrm{tr}(Q_{vv})=\mathrm{tr}(I-Q_{oo})$. Both diagonal matrices in the traces are positive semidefinite and $\|Q_{vo}\|_F\le\sqrt t$. The variational principle and Cauchy-Schwarz give

$$0\le 2\mathrm{tr}(F(P-Q))\le 2(-\delta t+g\sqrt t)\le g^2/(2\delta).$$

The last step completes the square. A zero gradient with positive gap gives $P=Q$. A nonpositive gap invalidates this diagnostic. The [implementation](deltak/solver.py) evaluates these expressions in floating point on the final native checks. No outward rounding is claimed. These inequalities apply to an exact orthogonal projector and one fixed operator. They do not bound the self-consistent total energy, the response after changing the density, or the distance to another SCF solution. The [audit](audit.py) directly diagonalizes a newly evaluated operator and checks these estimates with stated numerical slack.

## 2. Two-pair screening from arithmetic tensor geometry

This section applies to the optional witness methods. The basic delta method does not invoke a spectral theorem.

### Assumptions and obstruction

Use the planar spectral assumptions and the shared-label correlation theorem of [OpenAI, Arithmetic tensor geometry, source revision 2c4c41bc, planar result](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L234) and [shared-label theorem](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2381). The application is conditional on that spectral system. It uses real or complex tensors and its ordinary correlation bound.

Place the two repeated pairs of $Y_{ijab}=\delta_{ij}\delta_{ab}$ on the two diagonals of a unit square, with $m,n\ge2$ labels. A candidate representation $Z$ sums terms, each obtained by local linear maps at the four vertices from pairwise shared labels on edges $e$ of dimensions $d_e$. Different terms may use different graphs. Define

$$B=\sum_{\rm terms}2^{\frac12\sum_e \ell_e\log_2 d_e},$$

where $\ell_e$ is the edge length. Local map costs are excluded. The planar width of the square is 2. By monotonicity, multiplication on tensor products and direct-sum additivity before taking the logarithm, every such spectral value is at most $2\log_2 B$. Indeed the sum is a restriction of the direct sum of the terms. The weight of $Y$ is $\sqrt{2}\log_2(mn)$. The correlation theorem therefore gives

$$B\ge (mn)^{1/\sqrt{2}}\cos^2(Z,Y).$$

Suppose a nonzero target $H$ admits a known lower bound $c$ for its absolute cosine with $Y$. Any $Z$ with $\|H-Z\|_F\le\epsilon\|H\|_F$, $0\le\epsilon<1$, is within angle $\arcsin\epsilon$ of $H$. This follows by projecting $H$ on the line of $Z$. The triangle inequality for angles, or Cauchy-Schwarz on the orthogonal component, gives

$$B\ge (mn)^{1/\sqrt{2}}
 [c\sqrt{1-\epsilon^2}-\epsilon\sqrt{1-c^2}]_+^2.$$

This is the formula in [network_floor](deltak/witness.py). It applies to a uniform representation of the whole selected block in Frobenius norm. It gives no lower bound on wall time, auxiliary rank, or cost of computing K on one density. A large score motivates a change of representation. It does not prove that a specific implementation wins.

### Computing the score and retaining its direction

For normalized AO blocks $A,B$ take $C_p=N^{-1}B_pN^{-1}$, $N_{ii}=\sqrt{S_{ii}}$. Use $H_{ijab}=\sum_p C_{p,ij}C_{p,ab}$ for $i,j\in A$ and $a,b\in B$. Define $w_{A,p}=\mathrm{tr}(C_{p,AA})$. Let $U_A$ have rows equal to the flattened $C_{p,AA}$ and write $s_A^2=\|U_A^\top U_A\|_F$. Then $\langle H,Y\rangle=w_A^\top w_B$. Moreover $\|H\|_F^2=\langle U_A U_A^\top,U_B U_B^\top\rangle\le s_A^2s_B^2$ by Cauchy-Schwarz. Thus $c=|w_A^\top w_B|/(s_A s_B\sqrt{mn})$ is a valid lower bound, exact on self blocks. Zero denominators are skipped. The implementation stores one copy of each symmetric pair with the off-diagonal entries multiplied by $\sqrt 2$. This preserves all inner products between rows. The numerically evaluated score uses FP64 with a small guard margin. No directed interval rounding is used.

The experimental policy flags both endpoints if the bound exceeds 4 at relative block error 0.10. It takes $Q$ with orthonormal columns spanning the selected $w_A$ and forms $Z_t=\sum_p Q_{pt} B_p$. It applies $\sum_t Z_t(D-D_*)Z_t$ as its temporary response. In exact arithmetic the residual trace for a selected block pair is $w_A^\top(I-QQ^\top)w_B=0$ if either endpoint is protected. This annihilates the tested correlation in the residual. It does not remove all residual interactions. Numerically the code drops singular values below a relative threshold and reports the residual trace-vector norm.

In the normalized AO basis, the residual is a Gram tensor of the projected-out factors. Its exchange operator norm from Frobenius to Frobenius is bounded by their summed squared Frobenius norms, by $\|CXC\|_F\le\|C\|_F^2\|X\|_F$. The reported mass fraction is the ratio of this upper bound to the original one. Its reciprocal, capped at 4, scales the trial tolerance. That scaling is heuristic in the Löwdin metric used for density selection. The same fine tests apply. The all-traces control retains every group. The projection itself uses ordinary linear algebra.

### One collective trace and a constrained diagonal fit

The optional one_trace and collective policies treat all $n$ AOs as one block. Let $W=\mathrm{diag}(1/S_{ii})$, $w_p=\mathrm{tr}(W B_p)$, $U$ the matrix of normalized vectorized factors, and $M=\|U\|_F^2$. A cheap global lower bound is $c=\|w\|^2/(nM)$ because $\|U^\top U\|_F\le M$. This bound can be quite loose. The block is skipped if $w=0$ or the network floor does not exceed the chosen budget. On a skip the usual temporary response is used. The relative block error chosen for the screen is a hypothetical uniform-approximation threshold. It does not change the final acceptance test.

When active, set $q=w/\|w\|$ and $Z=\sum_p q_p B_p$. A single $Z D Z$ retains the full weighted partial trace, since

$$\mathrm{tr}(W Z) Z = \sum_p \mathrm{tr}(W B_p) B_p.$$

This equality holds before multiplying by an input density. It gives no equality of the two exchange matrices on a general density. The one_trace variant uses just this term for the current uncommitted density $D-D_*$. To add an inexpensive estimate of the unprotected directions, write $F_i=L e_i e_i^\top L$ with $L=S^{1/2}$, $h_i=\mathrm{tr}(W F_i)$, $a_i=Z_{ii}/S_{ii}$ and $P=I-hh^\top/(h^\top h)$. The collective variant adds

$$L\left[\left(P(G-aa^\top)P\right)\odot R\right] L.$$

For symmetric $G$ this is the Frobenius-nearest symmetric coefficient matrix to $G-aa^\top$ that annihilates $h$. Indeed $A\mapsto PAP$ is self-adjoint and idempotent and its range on symmetric matrices is exactly that constrained subspace. The added pair tensor $\sum_{ij}(P(G-aa^\top)P)_{ij} F_i\otimes F_j$ thus has both weighted partial traces zero. Both variants use the projected mass fraction to set the trial multiplier. No fourth-order table is needed. These projection identities hold independently of the conditional screen.

## 3. Projected singlet TDA

For a fixed DF-RKS reference and a real occupied-by-virtual amplitude $X$, define $O_p=C_o^\top B_p C_o$, $V_p=C_v^\top B_p C_v$ and $W_{p,ia}=(C_o^\top B_p C_v)_{ia}$. PySCF's singlet Tamm–Dancoff action forms the response density $2C_v X^\top C_o^\top$. Substitution into J and K and projection back give the two-electron action

$$2 W^\top W\,\mathrm{vec}(X) - \mathrm{vec}\bigg(\sum_p a\,O_p X V_p\bigg).$$

The range-separated case sums the two weighted exchange channels. The semilocal derivative and orbital energy differences remain PySCF's. A private mean-field copy returns zero AO J/K only for that grid response. The solver subsequently checks the returned Ritz vectors using an untouched PySCF AO response object.

Denote the weighted exchange table by $H_{ijab}$. The same two-pair score now uses its measured Frobenius norm and trace. If the score exceeds 16, the witness mode separates

$$L_{ij}=\frac1v\sum_a H_{ijaa},\quad
R_{ab}=\frac1o\sum_i H_{iiab}-\frac{\sum_{ia}H_{iiaa}}{ov}\delta_{ab}.$$

The residual $H_{ijab}-L_{ij}\delta_{ab}-\delta_{ij}R_{ab}$ has both partial traces zero by substitution. It is orthogonal to every table of the removed form. Consequently the decomposition minimizes the residual Frobenius norm over this two-term subspace. The code stores that residual as FP32 and applies $LX+XR$ in FP64. The FP32 control stores the entire table in FP32. The FP64 control keeps the entire table in FP64. The reported storage error is measured *before* matrix-vector multiplication. It excludes multiplication rounding, grid errors and the eigensolver error.

The separate scalar control removes and applies only $\mu I$ with $\mu=\mathrm{tr}(H)/(ov)$. With $H$ viewed as an $ov$ by $ov$ matrix, the exact squared relative residual is $1-\cos^2(H,Y)$. This follows by subtracting the orthogonal projection onto the identity. The two-part projection contains the scalar control as a special case. Thus its unrounded residual norm never exceeds the scalar residual norm. This statement need not carry over to each rounded eigenvalue or oscillator strength.

The dense projected table needs $(ov)^2$ values and can be inappropriate for large systems. The user-specified cap limits this array alone. A residual norm bounds the distance to some eigenvalue of a Hermitian operator. It cannot, by itself, identify a root in a near-degenerate multiplet. Compare overlaps or whole invariant subspaces for such cases.

### Precision selection for the table

Let $d=ov$, and let $R$ be the table to store after subtracting the protected terms. With round-to-nearest binary32, no overflow and gradual underflow, an elementwise bound is $2^{-24}|R_{ij}|+2^{-150}$. Applying the triangle inequality in the Euclidean norm of all $d^2$ entries gives

$$\|\mathrm{fl}_{32}(R)-R\|_F \le 2^{-24}\|R\|_F+d\,2^{-150}.$$

The trace direction belongs to the projected subspace. In exact arithmetic this implies $\|R\|_F\le\|H\|_F\sqrt{1-\cos^2(H,Y)}$ when the screen activates. The adaptive policy uses the actual residual norm. It switches to FP64 storage if the FP32 envelope exceeds the relative budget times $\|H\|_F$. It also checks the measured storage error relative to the FP64 source table. This controls one representation step. The code treats the constructed FP64 factors and trace projection as input data, and the floating-point norm evaluations as diagnostics. It does not enclose all sources of error with outward rounding.

For a fixed Hermitian perturbation of a Hermitian matrix, the absolute displacement of each sorted eigenvalue is bounded by the spectral norm of the perturbation, hence by its Frobenius norm. This follows by applying the Rayleigh-quotient perturbation bound to the subspaces in the min-max formula in both directions. The storage perturbation alone satisfies this statement. FP32 evaluation of the action also rounds each input vector and product, so this bound alone is insufficient for the actual iterative solver. The native residual check is essential.
