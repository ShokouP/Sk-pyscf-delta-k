# Choosing a representation for a fragment Coulomb block

Can a proposed tensor network be discarded before generating all electron-repulsion integrals? For a relative Frobenius tolerance on the **whole ordered block**, the [screen](deltak/atg.py) can conditionally exclude every choice of coefficients in a specified network. An independent [construction](deltak/farfield.py) gives an upper bound for a direct product on two translated copies of a molecule. Its inputs are the basis, geometry, one-electron integrals and translation. The two tests can leave an undecided interval.

**Scope.** Electronic repulsion between fragments is one term in a molecular Hamiltonian. A product expectation is the repulsion between two normalized charge distributions. Orbitals are real, spatial and orthonormal within each fragment. The calculation omits interfragment antisymmetrization. Total intermolecular energy, excited-state energies and neutral transition couplings require additional information.

## 1. Conditional correlation test

We assume the [planar spectral rules](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L234), [existence of modular flats](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1279) and [correlation theorem](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2381) in *Arithmetic tensor geometry*, a research preprint at revision 2c4c41bc. We have not independently verified the preprint. This application uses ordinary real or complex spectral functionals. It needs no adelic approximation or bit-divisibility hypothesis.

Put $i,j,a,b$ at $(0,0),(1,1),(1,0),(0,1)$ respectively. Each summand has a shared label on each of six bonds and an arbitrary local linear map at each vertex. The bond dimensions in order $ia,jb,ib,ja,ij,ab$ are $p,q,r,s,x,y$ with absent bonds assigned dimension one. For a sum of such terms write

$$B=\sum_\nu \sqrt{p_\nu q_\nu r_\nu s_\nu} (x_\nu y_\nu)^h,\qquad h=1/\sqrt2.$$

A product $L_{ij}R_{ab}$ of matrices of ranks at most $m,n$ can be represented with cost $(mn)^h$. Additional trace terms consume budget. This cost has no conversion into seconds, FLOPs, bytes or bits.

Take a nonzero real target $H$, dimensions $m,m,n,n$ with $m,n\ge2$, $d=mn$ and $Y_{ijab}=\delta_{ij}\delta_{ab}$. Suppose $c\in[0,1]$ bounds the absolute cosine $|\langle H,Y\rangle|/(\sqrt d\|H\|_F)$ from below. For a tolerance $\epsilon\in[0,1)$ define

$$g=\max(0,c\sqrt{1-\epsilon^2}-\epsilon\sqrt{1-c^2}).$$

**Conditional exclusion.** Every candidate $X$ with $\|H-X\|_F\le\epsilon\|H\|_F$ has $B\ge d^hg^2$. Inversely, with $q=\min(1,B/d^h)$ the relative error is at least

$$e_*=\max(0,c\sqrt{1-q}-\sqrt{q(1-c^2)}).$$

**Attribution and derivation.** The price-gap step below is the square specialization of [Zhu, Ren and Liu, Lemma 7.1, Eq. (7.3)](https://arxiv.org/pdf/2612.31998v1#page=29). Their theorem uses the cited spectral results. The [two-cut Fourier example](https://lowrank.github.io/latent-seminar/2026-Fall/on-using-Euclidean-tensor-geometry-for-lower-bounds) also permits cancellation. The diagonal labels of the identity have spectral weight $\sqrt2\log_2 d$ and the width of the square is 2. Each term is a local image of a product of wires. Its spectral value is at most the sum of lengths times log dimensions. Exponentiating with denominator 2 turns this sum into one term of $B$. The direct sum of the terms maps locally to their ordinary sum. Direct-sum additivity and monotonicity therefore give an upper bound $2\log_2 B$ for every relevant spectral functional. The correlation theorem gives $|\cos(X,Y)|^2\le B/d^h$ for nonzero $X$. The angle from the line of $H$ to that of $X$ must be at most $\arcsin\epsilon$. The triangle inequality for acute angles of lines gives $g$ and, by reversing the calculation, $e_*$. Zero candidates have relative error one.

The test allows arbitrary coefficients, even exact cancellations. An unlisted term invalidates the exclusion unless it is charged or removed by a proved projection. A passed screen is inconclusive. The implementation uses a relative guard of $10^{-10}$ and ordinary floating point.

## 2. What the error means

View $E=H-X$ as a matrix on $(i,a)$ by $(j,b)$. If $\|E\|_F\ge L$, at least one column has response error at least $L/\sqrt d$. The same holds for any complete orthonormal set of probes by invariance of the Frobenius norm. There is no lower bound on a specified low-energy root from this argument.

Suppose **both** tables are real and invariant under each of $i\leftrightarrow j$ and $a\leftrightarrow b$. Some real unit orbitals $u,v$ satisfy

$$|(u\otimes v)^\top E(u\otimes v)|\ge L\sqrt{2/(d(\min(m,n)+2))}.$$

Indeed, let $m\le n$. Contract $E$ against $uu^\top$ on the first pair to obtain a symmetric matrix $C(u)$. The fourth moment of a uniform unit vector is the sum of three Kronecker pairings divided by $m(m+2)$. Thus $m(m+2)\mathbb E\|C(u)\|_F^2=2\|E\|_F^2+\|\sum_i E_{ii\cdot\cdot}\|_F^2$. Some $u$ attains at least the mean and $\|C(u)\|_{\rm op}\ge\|C(u)\|_F/\sqrt n$. Take an extreme eigenvector for $v$. Interchange the roles if $m>n$. Composite symmetry alone is insufficient, as the product of two real skew-symmetric matrices has zero product-state quadratic forms. The orbitals can depend on the approximation.

## 3. Comparison against seven specified tests

Take $2\le n\le k^2$ with $k=\lceil\sqrt{n}\rceil$, equal fragment dimensions $n$, and two opposite orientations. Write $s=2k$, $t=k$. One term is

$$A_{ijab}=\sum_{\alpha,\beta=1}^{s}\sum_{p,q=1}^{t}
U_{i\alpha p} V_{j\beta p} W_{a\alpha q} T_{b\beta q}.$$

The other exchanges $a,b$ with its own independent factors. There are no free shifts. The conditional bound gives squared cosine at most $\min(1,4k^{1+\sqrt2}/n^{\sqrt2})$. At $n=k^2$ this becomes $4/k^{\sqrt2-1}$. A single direct product has a different edge pattern and can carry the full identity.

The comparison rules below use capacities and the same identity test. They leave open stronger arguments or algorithms inspecting all integrals.

1. **Two crossed cuts.** In one flattening each term has rank cap $t^2$. In the other the minimum of $n^2,nst,s^2t^2$ is $n^2$. The opposite term reverses the cuts, so each sum has the full cap.
2. **Single slices.** Fixing a paired coordinate leaves the other alphabet of dimension at most $t^2$. Neither bound incurs a deficit.
3. **All rectangular restrictions.** On any $u,w\le n$ paired dimensions the higher cap is $\min(uw,ust,wst,\min(s,u,w)^2t^2)=uw$, since $t^2\ge\max(u,w)$. The caps follow by fixing crossing labels on a cut, which gives at most one rank-one term per assignment.
4. **One summand's output supports.** The individual leg capacities $st\ge2n$ give no forced complement in which to delete a summand.
5. **Nested column elimination.** On each slice one may kill selected columns of one or both $s$ by $t$ local matrices via linear constraints. This is included in the next rule.
6. **Determinantal slice counts.** Rank losses $a,b$ in two local matrices cost $a(k+a)+b(k+b)$ complex codimensions. The rule guarantees a direction only up to $n-1$ constraints. If $a+b\ge k$ this sum already reaches $k^2$. Otherwise the uncapped remaining slice rank budget is $(2k-a-b)k\ge n$. These are capacity tests, without a claim of full rank for every individual factorization. The codimension follows by specifying the image and a map onto that image.
7. **Eliminate one side bond.** One may rotate its label arbitrarily and choose a product principal block on which all contractions along this bond vanish. The remaining term is charged rank $t^2$. Even many disjoint blocks give no guaranteed deficit by this rule. The following dimension count explains why.

Let the two endpoint maps of the eliminated bond be generic, each mapping a coordinate to $t$ columns of height $s$. Eliminating the bond on spaces of dimensions $p,q>0$ means that all columns from the first space lie in some $\ell$-plane $S$ and those from the second lie in its bilinear annihilator. For fixed spaces this gives $p(s-\ell)t+q\ell t$ independent linear conditions. The spaces have $p(n-p)+q(n-q)+\ell(s-\ell)$ free parameters. In each Grassmannian chart one fixes an invertible minor to the identity and solves the linear equations by pivots. A strict parameter deficit puts the coefficient pair in a proper algebraic subset. The same argument for either endpoint alone gives, with $p_0=n-(s-\ell)t,\ q_0=n-\ell t$,

$$[p(p-p_0)]_+ + [q(q-q_0)]_+ \le \ell(s-\ell).$$

Only finitely many sizes and choices of side bond occur. For $a=\min(p,q)$ the left hand side is at least $a(p+q-2n+st)\ge pq+a^2$. But $\ell(s-\ell)\le s^2/4=t^2$. Thus no such block has area exceeding the retained rank budget for generic endpoint maps. This rules out a universal positive deficit from this particular elimination rule. It leaves open simultaneous cancellation on several bonds, non-product subspaces, tighter joint rank constraints or tied factors.

The restriction to large dimensions matters. For unequal diagonal bonds $x,y$, fix an integer $\ell$ and kill the first $\ell$ labels at one end and the remaining $s-\ell$ at the other. The guaranteed rectangle has sides $[n-(s-\ell)x]_+$ and $[n-\ell y]_+$. Along increasing $\ell$, take orthogonal increments of the first space, keeping the second space for each block. Every block of area $u$ contributes at least $[u-xy]_+$ to $\min_\lambda\|I-\lambda X\|_F^2$, because a compressed matrix of rank at most $xy$ annihilates at least that many directions. At $n=216$, $(s,x,y)=(15,17,18)$ and $\ell=4,6,8,10$ give a deficit of 10,296. At $n=246$, $(12,21,25)$ and $\ell=2,4,6,8$ give 17,052. Elementary arguments therefore exclude these two examples for sufficiently high target cosines. Comparisons limited to six tests would miss this fact.

## 4. Bound a Coulomb block using one-electron integrals

In atomic units take two identical real orbital families $\phi_1,\ldots,\phi_n$ translated by $R e$, $R>0$ and $\|e\|=1$. Coordinates are relative to the mean of $\rho(x)=n^{-1}\sum_i\phi_i(x)^2$. Let $X,Y$ be independent points of density $\rho$, $D=X-Y$, $r=|Re-D|$ and $u=e^\top D$. The projected multiplication operator has entries

$$H_{ijab}=\iint \frac{\phi_i(x)\phi_j(x)\phi_a(y)\phi_b(y)}{|Re-x+y|}\,dx\,dy.$$

Define the one-body covariance $C$, $v=e^\top C e$, $m_2=\operatorname{tr}C$, $m_4=\mathbb E|X|^4$, and mean kinetic energy $T=\sum_i\|\nabla\phi_i\|^2/(2n)$. Then $M_2=\mathbb E|D|^2=2m_2$ and $M_4=\mathbb E|D|^4=2m_4+2m_2^2+4\operatorname{tr}(C^2)$ by independence and centering.

For any kernel difference $f$ its projected matrix has squared Frobenius norm at most $n^2\mathbb E|f|^2$. Apply Bessel's inequality to the output of multiplication on each basis product and sum. Also $\operatorname{tr}(H)/n^2=\mathbb E(1/r)\ge1/\sqrt{R^2+M_2}$ by convexity in $r^2$. Write $b=R/\sqrt{R^2+M_2}$, so $\|H\|_F\ge nb/R$.

Choose $0\le a<R/2$ and an upper bound $p$ on $\Pr(|X|>a)$. On the good set $|X|,|Y|\le a$, the Legendre expansion gives

$$|R/r-1|\le |D|/(R-2a),\qquad |R/r-1-u/R|\le |D|^2/[R(R-2a)].$$

These follow from the [generating function](https://dlmf.nist.gov/14.7#iv), $|P_j(t)|\le1$ on the real interval and geometric summation. On the complement let $P=\min(1,2p)$ and $W=R\sqrt{16Tp}$. The restricted $L^2$ norm of $R/r$ is at most $W$. Indeed, for fixed $X$ use $\int|\phi(y)|^2/|y-z|^2\,dy\le4\|\nabla\phi\|^2$ with $z=X-Re$, then average over $|X|>a$. The other tail is identical. This Hardy inequality follows by integrating the divergence of $(y-z)/|y-z|^2$ by parts and applying Cauchy–Schwarz. The small inner boundary vanishes for Gaussian orbitals.

Define

$$E_0(a)^2=\frac{M_2}{(R-2a)^2}+W^2+P,\qquad
E_1(a)^2=\frac{M_4}{R^2(R-2a)^2}+
\left(W+\sqrt P+\frac{(PM_4)^{1/4}}{R}\right)^2.$$

These bound the squared norm of the constant and linear expansion errors. For the first, $(z-1)^2\le z^2+1$ for $z\ge0$. For the second use the triangle inequality on the tails and Cauchy–Schwarz on $u^2$. The code tries 300 radii and takes the smallest evaluated bound in each family. Put $E_1=\min_a E_1(a)$ and $E=\min(\min_a E_0(a),\sqrt{2v}/R+E_1)$ over this finite set.

Let $Z$ be the one-electron position matrix along $e$ in the centered orthonormal basis. Two approximations of cost at most $(n^2)^h$ are

$$H_0=I\otimes I/R,\qquad H_1=(I+Z/R)\otimes(I-Z/R)/R.$$

The first has relative error at most $E/b$. The second has error at most $(E_1+v/R^2)/b$, since the additional product of the two coordinate functions has $L^2$ norm $v$. Its application to an amplitude matrix takes two matrix multiplications. Neither requires a four-center table.

Finally, $|\cos(H,I)|\ge b/\sqrt{b^2+E^2}$ by projection of the error orthogonally to the identity. Also $|\cos(H,I)|\ge\sqrt{[1-E^2]_+}$ by the distance of the identity to the line of $H$. Use the larger bound in section 1. If one of the products passes, its network cost divided by the best possible cost over the full six-bond model is at most $1/g^2$ for $g>0$, conditional on the spectral input. This ratio compares representations only. Choosing the product with the smaller upper bound uses ordinary inequalities.

### Gaussian tails and numerical status

For overlap $S$, the mean density of the full orthonormal basis is $\chi(x)^\top S^{-1}\chi(x)/n$. Bound it by $\sum_i\chi_i(x)^2/(n\lambda_{\min}(S))$. A normalized spherical primitive with exponent $\alpha$, angular number $\ell$ and center distance $d$ has mass outside the sphere of radius $a$ at most $Q(\ell+3/2,2\alpha[a-d]_+^2)$, by radial integration, where $Q$ is the regularized upper incomplete gamma function. For each normalized contraction sum the square roots of these masses times the absolute normalized-primitive coefficients and square. Cap each mass at one, count all angular components and sum. The program checks primitive normalization, overlap conditioning and numerical orthogonality. It evaluates the exact-arithmetic estimates with standard double-precision routines. It does not provide interval enclosures.

The output reports **unresolved** when neither upper bound meets tolerance. This gives no evidence that either product fails. Long-distance dominance by the scalar part also explains why the result cannot directly validate a neutral transition coupling. For trace-free transition matrices the monopole and first-order terms vanish. See [related algorithms](REFERENCES.md).

## 5. A sharper bound along the translation axis

Use the optional **--directional** calculation when the fragment is thin along the chosen direction. It adds only one-electron integrals, streamed in shell batches. Let $u=e\cdot D$, $M_4=\mathbb E|D|^4$, $U_4=\mathbb E u^4=2\mathbb E(e\cdot X)^4+6v^2$, and $T=R/r-1-u/R$. Choose any $0\le L<R$ and $W(L)\ge\mathbb E[{\bf1}_{u>L}/r^2]$. Then a second valid upper bound on $E_1^2$ is

$$
\frac{M_4}{4R^4}+\frac{U_4}{2R^4}\left[1+\left(\frac R{R-L}\right)^2\right]+R^2 W(L).
$$

Convexity gives $(1+w)^{-1/2}\ge 1-w/2$ with $w=-2u/R+|D|^2/R^2$. Thus the negative part of $T$ is at most $|D|^2/(2R^2)$. On $u\le L$ use $r\ge R-u$ to bound the positive part by $u^2/[R(R-u)]$. Split at zero and use symmetry of $u$ for the fourth moment. On $u>L$ the positive part is at most $R/r$. The sum of the squared positive and negative parts is $T^2$. We take the minimum of the radial and directional estimates.

### A Gaussian bound on the singular tail

Write $\rho(x)=\|\sum_j V_j(x)\|^2$ where the vector contains all orbitals divided by $\sqrt n$. Index $j$ by primitive within a shell, summing all its contractions and angular components in $V_j$. With center $c_j$, exponent $\alpha$, angular degree $\ell$, put $d=|x-c_j|$. Let $h_j$ be the sum over angular components of squared norms of the coefficient vectors for that primitive. For a contraction coefficient vector $b$ from one primitive row, this is $b^\top[\operatorname{tr}_{m}(S^{-1}_{\rm shell}/n)]b$ where the principal block is extracted **after** inversion of the full overlap. The addition theorem and Cauchy–Schwarz give

$$
 \|V_j(x)\|^2\le h_j\frac{2\ell+1}{4\pi}
 \frac{2(2\alpha)^{\ell+3/2}}{\Gamma(\ell+3/2)}
 d^{2\ell}e^{-2\alpha d^2}
 \le w_j(a/\pi)^{3/2}e^{-ad^2}.
$$

For $\ell>0$ take $0<a<2\alpha$ and multiply the initial constant by $(\pi/a)^{3/2}[\ell/((2\alpha-a)\exp(1))]^\ell$ to obtain $w_j$. This maximizes the residual radial power times a Gaussian. For $\ell=0$ take $a=2\alpha$ and omit the power factor.

For any $t\ge0$ a valid bound is

$$
 W(L)=e^{-tL} A_+(t)^2 A_-(t)^2,\qquad
 A_\pm(t)=\sum_j \sqrt{w_j}\,a_j^{1/4}
 \exp\left(\pm t e\cdot c_j/2+t^2/(8a_j)\right).
$$

Indeed, replace the indicator by $e^{t(u-L)}$. Apply the triangle inequality in the weighted $L^2$ space with measure $e^{tu}r^{-2}dx\,dy$ to $\sum_{i,j}V_i(x)\otimes V_j(y)$. Completing the square for each normalized Gaussian shifts its center by $\pm t e/(2a_j)$ and gives the exponential factor above after the square root. The difference of two independent Gaussian samples has exponent $\eta=a_i a_j/(a_i+a_j)$. For any center the expectation of $1/r^2$ is at most $2\eta\le\sqrt{a_i a_j}$. To see this, write $1/r^2=\int_0^\infty e^{-s r^2}ds$. Each Gaussian integral over the difference is maximized at zero offset, leaving $\int_0^\infty(\eta/(\eta+s))^{3/2}ds=2\eta$. The bound now factors into the two sums. Each envelope exponent may be optimized separately at fixed $t$. Trying finitely many tilts and cuts preserves the inequality.

**Decision.** For a feasible direct product and a requested ratio $\rho_*\ge1$, the code reports **stop_network_search** only if $(n^2)^h(1+10^{-10})\le\rho_* (n^2)^h g^2$. A true value means that searching for a lower geometric cost can be stopped at this approximation factor under section 1's assumptions. False leaves the optimization open. The code never uses this decision to skip validation of an electronic state. See [the four-patch example](PATCHES.md) for a setting with free one-body shifts.

## 6. A memory decision under an explicit storage convention

Suppose a proposed data structure stores **every entry** of all four local maps for each term, with no parameter sharing, omitted constants, sparse encodings, reconstruction from a seed, implicit identity maps or additional free terms. Permit all six bonds, arbitrarily many summands, arbitrary real or complex coefficients and arbitrary cancellation. Each summand must satisfy $xy\le D$ on the two diagonal edges. Count $w$ bytes per stored scalar. These restrictions define a layout. Different layouts can have very different capacities.

For the edge order from section 1 the scalar count of one term is
$$
 P_\nu = m x (pr+qs) + n y(ps+qr)
 \ \ge\ 2\sqrt{pqrs}(mx+ny)
 \ \ge\ 4\sqrt{mn}\sqrt{pqrsxy}.
$$
Both inequalities are AM–GM. Since $1/2-h<0$, this gives $P_\nu\ge4\sqrt{mn}\,D^{1/2-h} B_\nu$. Summing and applying the price-gap result yields

$$
 \boxed{w\sum_\nu P_\nu\ \ge\
 4 w (mn)^{1/2+h} D^{1/2-h}g^2.}
$$

In particular the lower bound applies even if the fitting algorithm has unlimited time and uses higher precision during optimization. It concerns the tensor defined by the stored coefficients under exact contraction. Rounding during contraction is a separate source of error. There is no lower bound here for an arbitrary compression algorithm, a peak process footprint or a time.

For $m=n$, choose $D=k^2$, $k=\lceil\sqrt n\rceil$. At 18 Å the estimates for caffeine, estradiol and strychnine at tolerance 0.10 give minimum dense four-core footprints of about 120.28, 116.78 and 147.34 MB with **two bytes per scalar**. The explicit opposite cycles in section 3 take 107.92, 107.69 and 137.79 MB, respectively. Thus a cap of 112, 112 or 144 MB, respectively, would admit those shapes by size. The screen rejects *every* layout above within the respective cap. It accepts a different representation by the constructive bound, namely two dense FP64 matrices at 53.23, 53.00 or 66.26 MB. This direct product uses a different layout with unrestricted diagonal dimensions. The two-byte and eight-byte figures count slots. No FP16 fit was run.

Use [dense_storage](deltak/atg.py) or pass **--storage-mb 112 --word-bytes 2** to the far-field command. The default diagonal product cap is $k^2$. [Recompute the decision](experiments/storage.py) from the saved one-body outputs. All numeric bounds use ordinary floating point and are conditional on the stated inputs.
