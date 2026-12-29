# Can a few gradient pairs establish one unstable mode?

29 December 2026 · Mathematical analysis for low symmetry and large vibrational blocks. This note concerns a fixed geometry and a fixed electronic branch. It uses no molecular observations.

**Answer.** Without a prior, the worst case costs as many independent directions as the full Hessian. A verified spectral bound on the unmeasured block changes the problem. Measure the soft block **and its coupling** to the remaining coordinates. A small Schur complement then suffices for the index, with an explicit residual test for the unstable direction. For one proposed reaction axis and a positive tail in $[\alpha,\beta]$, Theorem 4 gives the exact worst-case uncertainty after any prescribed number of queries in sufficiently large dimension.

## Model and decision

Let $H$ be a real symmetric matrix on $n$ orthonormal mass-weighted internal coordinates, with rigid motions already removed. A direction query returns $Hv$ for a real unit vector $v$ of our choice. One central pair of gradients implements this action exactly on quadratic energies. For smooth energies the finite-difference error belongs in the response budget below. Positive overall scaling of a known input is free by linearity in the exact model. Count only target gradient pairs. A cheap matrix, its validation, applications, storage and linear solves are separate costs.

The decision is whether $H$ has **one strictly negative eigenvalue and all other eigenvalues strictly positive**. Zero fails this test. A direction means the corresponding unoriented eigenline. Theorems about deterministic queries allow arbitrary exact arithmetic and adaptivity. A certificate must hold for every matrix consistent with the transcript. No bound here rules out a randomized test with a specified probability of error. Stationarity and reaction-path connectivity require separate checks.

## 1. What still takes all directions

**Proposition 1.** In the unrestricted model the worst case requires exactly $n$ queries. This remains true in any open prior containing a symmetric matrix with one simple zero and all other eigenvalues positive, even if the actual input is promised nonsingular.

For no prior, answer as $I$. For fewer than $n$ queries, a unit vector $z$ orthogonal to their span makes $I-2zz^T$ indistinguishable from $I$. Their indices differ, even with all eigenvalue magnitudes fixed to one. A basis of $n$ queries always suffices.

For the stronger statement maintain a provisional positive semidefinite rank-$n-1$ matrix inside the prior. Its compression $A$ to the span of answered queries must be positive definite. Initially the compression is empty. Write the matrix in observed and unobserved coordinates as
$$
\begin{pmatrix}A&B^T\\ B&C\end{pmatrix}.
$$
Until the last independent query, the unobserved Schur complement $J=C-BA^{-1}B^T$ is positive semidefinite with a simple zero in dimension at least two. For empty $A$, take $J=C$. Before answering the next independent direction, let $u$ be its nonzero component in this complement. If $u$ is in the kernel, rotate $J$ by an arbitrarily small orthogonal conjugation so that $u^TJu>0$. Change only $C$ by the corresponding difference. Openness permits the change, all earlier answers are preserved, and the enlarged compression is positive definite by elimination. Dependent queries add nothing. If the procedure stops before spanning the space, perturb $J$ by either sign of a sufficiently small multiple of its kernel projector. The two nonsingular completions have indices zero and one. This proves the claim. In particular, the prior may be an arbitrarily small norm ball around $\operatorname{diag}(0,\gamma I)$ with $\gamma>0$. Knowing that only one cheap mode is ambiguous does not give a uniform early stop.

**Even an exact direction can cost $n$ queries when the index is known.** For $n\ge2$ consider a small ball about $\operatorname{diag}(-1,1,\ldots,1)$ consisting entirely of index-one matrices. Run the same construction on $H+I$. At the first independent query choose the provisional kernel neither parallel nor perpendicular to it, and preserve nonorthogonality to that query by sufficiently small subsequent changes. Before full coverage the kernel vector $v$ has both an observed and an unobserved component. The provisional $H$ has negative line $v$. Perturbing only the unobserved block by a small multiple of the identity changes this line, since the perturbation sends $v$ to a nonparallel vector. The index remains one. This is why the useful directional output below is an angle bound.

## 2. A conditional test after measuring the soft block

Choose $k<n$ orthonormal columns $Q$ and an orthogonal complement $W$. In this basis write
$$
H=\begin{pmatrix} A&B^T\\B&C\end{pmatrix},\qquad
A=Q^THQ,\quad B=W^THQ .
$$
The $k$ probes give both $A$ and $B$. Assume a cheap symmetric tail $C_0$ and independently justified bounds
$$
\min_i|\lambda_i(C_0)|\ge\gamma,\qquad
\|C-C_0\|_2\le\delta<\gamma.
$$
The tail may be indefinite. Every norm below is Euclidean or induced spectral. Its eigenvalue signs stay fixed along the segment from $C_0$ to $C$, so $C$ and $C_0$ have equal inertia.

**Proposition 2.** With $T=C_0^{-1}$, set
$$
S=A-B^TC^{-1}B,\qquad
S_0=A-B^TTB,\qquad
\kappa=\frac{\delta}{\gamma(\gamma-\delta)} .
$$
Then $\|S-S_0\|\le\kappa\|B\|^2$. If every eigenvalue of $S_0$ has magnitude greater than this radius, add the negative counts of $S_0$ and $C_0$ to decide the index. Otherwise the test can abstain. If an independently verified full gap $\min_i|\lambda_i(H)|$ exceeds the same radius, the count is valid even without testing the gap of $S_0$.

**Proof.** Completing the quadratic form in the tail variable gives a congruence to $\operatorname{diag}(S,C)$, the [Haynsworth inertia formula](https://doi.org/10.1016/0024-3795(68)90050-5). The inverse identity $C^{-1}-T=C^{-1}(C_0-C)T$ gives $\|C^{-1}-T\|\le\kappa$. The first claim follows by the min–max principle. For the full-gap alternative, $S^{-1}=Q^TH^{-1}Q$ in the original coordinates, hence $\|S^{-1}\|\le\|H^{-1}\|$. ∎

If $Q$ spans an invariant space of a cheap full Hessian $H_0$ with $\|H-H_0\|\le\delta$, then $\|B\|\le\delta$. Taking all modes of $H_0$ with magnitude below $\gamma$ gives the radius $\delta^3/[\gamma(\gamma-\delta)]$. The first two powers come from measuring the coupling on both sides of the cheap inverse. A global bound is optional when the tail alone is controlled.

**A sharper test with only one-sided information.** If $C\succeq L\succ0$, then
$$
A-B^TL^{-1}B\preceq S\preceq A .
$$
One negative Rayleigh quotient of $A$ and a strictly positive second-smallest eigenvalue of the lower matrix suffice. For $k=1$ only the negative quotient is needed. If also $C\preceq U$, the upper matrix improves to $A-B^TU^{-1}B$. When the interval is the sole tail prior, testing both endpoints for strict index one is necessary and sufficient for uniform certification. Both endpoints are admissible, and all intermediate ordered eigenvalues lie between their endpoint values.

## 3. Further probes, inexact products and the direction

**Proposition 3.** Choose a trial solution $Z$ to $CZ=B$. Probing an orthonormal basis for its column span supplies $CZ$. Write $R=B-CZ$ and form
$$
S_Z=A-B^TZ-Z^TB+Z^TCZ-R^TTR .
$$
Direct expansion gives $S-S_Z=-R^T(C^{-1}-T)R$, so the radius drops to $\kappa\|R\|^2$. Starting at $Z_0=0$, update $Z_{j+1}=Z_j+TR_j$. Each update costs at most $\operatorname{rank} B$ further pairs, since $R_j=(I-CT)^jB$. It gives
$$
\|S-S_{Z_j}\|\le\kappa\|B\|^2(\delta/\gamma)^{2j}.
$$
This follows from $\|I-CT\|\le\delta/\gamma$. One may stop earlier using the actual residual. The dimension can cap the cost by probing only previously unmeasured directions. If $T$ is an approximate symmetric inverse, replace $\kappa$ by $(\|I-C_0T\|+\delta\|T\|)/(\gamma-\delta)$ and check contraction separately.

**Inexact action budget.** Suppose the measured $Y$ satisfies $\|Y-HQ\|\le\eta$. Take $\widehat A=\operatorname{sym}(Q^TY)$, $\widehat B=W^TY$. Each block error is at most $\eta$. A per-column norm guarantee $\epsilon_g$ for the action gives $\eta\le\sqrt{k}\epsilon_g$. For example, if the projected gradient errors at the two displacements are each bounded in norm by $e$ and the third derivative of that gradient along the line is bounded by $L_3$, central differencing gives $\epsilon_g\le e/h+h^2 L_3/6$.

Let $\widehat D$ estimate $CZ$ with $\|\widehat D-CZ\|\le e_Z$, for instance $e_Z=\xi\|Z\|$ for an orthonormal trial basis with block action error $\xi$. Put $\widehat R=\widehat B-\widehat D$, $d=\eta+e_Z$ and $r=\|\widehat R\|+d$. Replace all measured blocks in $S_Z$ by their estimates, using $\operatorname{sym}(Z^T\widehat D)$ for the quadratic term. A valid radius is
$$
\epsilon_S=\eta(1+2\|Z\|)+e_Z\|Z\|+
\kappa r^2+\|T\|d(r+\|\widehat R\|).
$$
Indeed the first two terms bound direct errors, the third bounds the exact remainder and the last bounds the difference of the two residual quadratic forms, using $\|\widehat R-R\|\le d$. This holds for any data-dependent $Z$ satisfying the supplied bounds. At $Z=0$ no extra products are needed. Additional linear algebra errors require their own enclosures.

**Direction.** Certify index one first. To establish $\lambda_2(H)>s$ for $s\ge0$, apply the same test to $H-sI$ with a verified shifted tail gap and require strict index one again. Use any unit candidate $v$ with trial value $\theta<0$. If $\|(H-\theta I)v\|\le r_v$, then
$$
\sin\angle(v,v_-)\le r_v/(s-\theta).
$$
Expand $v$ in the eigenbasis. Every component orthogonal to the negative line has residual multiplier at least $s-\theta$. For $v=Qu$ use $r_v=\|Yu-\theta v\|+\eta$. For general $v=Qx+Wy$, evaluate the residual with blocks $\widehat A,\widehat B,C_0$ and add $2\eta+\delta\|y\|$. The leading block and symmetric off-diagonal errors have norm at most $\eta$ each. This last test needs no additional target pair. The Schur eigenvector alone need not be the full unstable direction.

**Constructed example.** In a common curvature unit take $n=60$, $k=3$, $C_0=2I$, $\delta=0.1$, $\eta=10^{-5}$, $\widehat A=\operatorname{diag}(0.0005,0.02,0.04)$ and only $\widehat B_{11}=0.04$ nonzero. The data are consistent, for example with exactly these blocks and $C=C_0$. The cheap active block can be zero. All three measured active curvatures are positive. At $Z=0$ the estimated Schur eigenvalues are $-0.0003,0.02,0.04$ with radius below $0.000053$. Shifting by $s=0.019$ gives diagonal entries $-0.0185-0.0016/1.981,0.001,0.021$ with radius below $0.000054$. Thus both index tests pass. Take $v=(e_1-0.02e_4)/\sqrt{1.0004}$ and $\theta=-0.0003$. The approximate residual is $0.000006/\sqrt{1.0004}$. Including uncertainty gives $\sin\angle(v,v_-)<0.105$. The coupling creates a negative mode that the measured principal block alone misses. Three accurate pairs suffice under the stated tail bound. This is a numerical illustration of the inequalities, with no claim about a particular molecule.

## 4. Sharp limit for a single proposed reaction direction

**Theorem 4.** Fix $0<\alpha<\beta$, $r>0$, an integer $q\ge0$ and $n\ge 2q+3$. The first coordinate is known. Allow every
$$
H=\begin{pmatrix}a&b^T\\b&C\end{pmatrix},
\qquad a\in\mathbb R,\quad \|b\|=r,\quad
\alpha I\preceq C\preceq\beta I.
$$
After $q+1$ arbitrary adaptive exact direction queries, the minimax absolute error in estimating $s_*=a-b^TC^{-1}b$ is exactly
$$
\boxed{
D_q=r^2 \frac{\beta-\alpha}{2\alpha\beta}
\left(\frac{\sqrt\beta-\sqrt\alpha}{\sqrt\beta+\sqrt\alpha}\right)^{2q}.
}
$$
Under the promise $|s_*|>D_q$ the index decision is always possible within this budget. Under $|s_*|\ge D_q$ no deterministic algorithm can always decide it. Here the promise concerns the **relaxed curvature** $s_*$ rather than an eigenvalue.

**Upper bound.** First probe the distinguished axis to read $a,b$. Probing normalized tail vectors then yields $b,Cb,\ldots,C^q b$ in tail coordinates. Inner products of two such vectors give every moment $b^TC^j b$ through $j=2q$. Evaluate $a-b^Tp_{2q}(C)b$ using the best uniform polynomial approximation to $1/x$ on $[\alpha,\beta]$. Its error is at most $r^2 E_{2q}$ by spectral decomposition, where
$$
E_m=\frac{\beta-\alpha}{2\alpha\beta}
\left(\frac{\sqrt\beta-\sqrt\alpha}{\sqrt\beta+\sqrt\alpha}\right)^m.
$$
This scalar formula follows from [Kraus, Vassilevski and Zikatanov, v3, Theorem 2.1 and Corollary 2.2](https://arxiv.org/pdf/1002.1859v3#page=3). For $m=0$ use the midpoint of the two endpoint reciprocals. The tail is positive, so $s_*<0$ is equivalent to index one.

**Lower bound, step 1. Matching moments.** Write $m=2q$. At $m+2$ increasing alternation points $x_0,\ldots,x_{m+1}$ of the best polynomial, the signed error alternates between $\pm E_m$. To recall why such points exist, if the compact sets of positive and negative extremal error had at most $m+1$ alternating runs, a polynomial of degree at most $m$ with a simple root in each gap between runs could match the error sign at every extremum. Adding a sufficiently small positive multiple to the approximant would reduce the uniform error, by continuity near the extremal sets and compactness elsewhere.

The weights $w_i=1/\prod_{j\ne i}(x_i-x_j)$ alternate in sign. Lagrange interpolation, comparing the coefficient of degree $m+1$, gives $\sum_i w_i p(x_i)=0$ through degree $m$. Their positive and negative parts have equal mass. Normalize the two parts separately into probability measures $\mu_+,\mu_-$, each on $q+1$ distinct points. They agree on all these moments but their inverse moments differ by exactly $2E_m$, because the approximation errors take opposite extremal values on their supports.

**Step 2. Two chains differing at one site.** For each measure orthonormalize $1,x,\ldots,x^q$ with positive leading coefficients. The coefficients agree through degree $q$ by equality of moments. Multiplication by $x$ on these finite supports becomes a symmetric tridiagonal matrix $J_\pm$ in the polynomial basis. Indeed $xp_j$ is orthogonal to $p_i$ for $i>j+1$. The two matrices agree except possibly at the last diagonal entry, since every other product $p_i xp_j$ has degree at most $2q$. Both spectra lie in $[\alpha,\beta]$ and
$$
e_1^TJ_\pm^{-1}e_1=\int x^{-1}\,d\mu_\pm(x)
$$
because the first basis function is the constant one.

**Step 3. Arbitrary adaptive queries.** Take $a$ equal to $r^2$ times the midpoint of the two inverse moments. Embed either chain on ordered orthonormal tail vectors $u_1,\ldots,u_{q+1}$ and use $\alpha I$ on the remaining tail. Set $b=ru_1$. Choose this frame online. After seeing query $j$, choose $u_j$ orthogonal to the previous $j-1$ frame vectors and the tail parts of all $j$ queries so far. At most $2j-1$ constraints occur in a tail of dimension at least $2q+2$.

The current input has no component along $u_j$ or along future frame vectors. By tridiagonality its tail output involves at most $u_1,\ldots,u_j$, including the contribution from the distinguished axis. It uses only shared chain entries. Thus each answer is fixed before the next query and remains valid for either completed matrix. In the final transcript the last diagonal is invisible. This also covers $q=0$. If an algorithm stops early, pad the transcript with unused queries. The two possible relaxed curvatures are $\pm r^2 E_{2q}$, proving the estimation and decision lower bounds. Coupling zero would make the initial query sufficient. ∎

**Corollary 5. Sharp order in the cheap-matrix error.** Suppose only that
$\|H-\operatorname{diag}(0,\gamma I)\|\le\delta<\gamma$.
For fixed $q$ and the same dimension condition, the worst-case optimal error for $s_*$ after $q+1$ exact queries has order
$$
\Theta_q\left(\frac{\delta^{2q+3}}{\gamma^{2q+2}}\right)
\quad\text{as }\delta/\gamma\to0 .
$$
Proposition 3 with $k=1$ gives the upper bound. For the lower bound use Theorem 4 with $\alpha=\gamma-\delta/2$, $\beta=\gamma+\delta/2$ and $r=\delta/2$. The adversarial midpoint satisfies $0<a\le r^2/\alpha\le\delta/2$. The block-diagonal error has norm at most $\delta/2$ and the off-diagonal error has norm $r$, so both completions lie in the prescribed ball. The square-root ratio equals $\delta/(\sqrt\beta+\sqrt\alpha)^2$, which gives the claimed order. The construction also proves indistinguishable opposite indices on that scale. The constants may depend on $q$.

## 5. How to obtain a usable prior

- **Local blocks.** Bound each tail error block by $\|(C-C_0)_{ij}\|\le d_{ij}$ with symmetric nonnegative entries. Then $\delta=\max_i\sum_j d_{ij}$ suffices. Apply the scalar bound matrix to the vector of block norms and use its maximum row sum. Unmeasured distant interactions need an actual bound.
- **Approximate symmetry.** For a finite orthogonal group with $\|R^THR-H\|\le d_R$, the group average $\bar H$ obeys $\|H-\bar H\|\le\operatorname{mean}_R d_R$. Add this to any verified error bound between the cheap and averaged tails. Small commutators alone leave the values inside an invariant block unrestricted.
- **A positive complement.** A rigorous lower bound on the curvature orthogonal to a proposed reaction direction suffices for the one-sided test in Section 2. An observed negative curvature without this information cannot exclude a second unstable direction. For instance, changing the unprobed second diagonal of $\operatorname{diag}(-1,1)$ to $-1$ leaves the first action unchanged.
- **Validation cost.** A cheap Hessian or agreement on a few sampled columns provides no deterministic operator-norm guarantee on the unobserved space. If verifying the prior requires the full target matrix, no pair saving has been established. With no verified prior the safe output is an unresolved index until additional evidence is available.

### Relation to earlier work

The elimination of environment coordinates is standard in molecular [vibrational subsystem analysis, Woodcock et al. (2008), equations 3–5](https://www.acsu.buffalo.edu/~wjzheng/Woodcock2008.pdf#page=2). [Interval tests for enclosing index-one saddles, §4](https://doi.org/10.1007/s10898-016-0430-8) concern regions of a potential surface. This note asks about a fixed Hessian accessed through expensive directions. Inverse quadratic forms and moment quadrature have a substantial literature, including [Li, Sra and Jegelka, ICML 2016](https://proceedings.mlr.press/v48/lig16.pdf#page=1). The calculation here combines exact directional information, a spectral prior on the unseen block and a deterministic indistinguishability construction. No priority claim follows from this comparison.

All results are finite-dimensional proofs or the constructed example in Section 3. No electronic-structure experiment, runtime comparison or experimental accuracy claim is implied.

Licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
