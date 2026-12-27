# Neutral Coulomb blocks through degree five

[fifth.py](fifth.py) computes a constructive upper bound and a conditional network lower bound for the **same centered integral table**. It uses one monomer, position integrals through degree four, and scalar Gaussian tail bounds. The optional small-basis check evaluates the direct four-center table.

The analysis assumes exact arithmetic. The implementation reports floating-point estimates without directed rounding. The model uses identical, equally oriented translated copies with internally orthonormal real spatial orbitals. The selected orbitals may mix the entire monomer basis. No particular excited state, transfer rate or experimental spectrum is predicted.

## Reproduction

Use a checkout containing the script under experiments/ and the deltak package. Supply a fresh output path. Command-line distances are in angstrom. All internal lengths are in bohr.

~~~sh
python -B experiments/fifth.py examples/water.xyz --basis def2-svp --threads 1 --tile-rows 4 --k 3 --distances 8 20 40 --dense-check --out water-fifth.json
~~~

The small run compares tiled fields to unsliced integrals, checks signs against direct Legendre evaluations, reconstructs the approximation from all 34 raw monomials and compares centered and projected norms to explicit arrays. The direct integral residual is checked against the remainder with floating-point tolerance. Dense mode is limited to 36 orbitals. A small basis can give a trivial network bound even when the approximation is accurate.

Supply the large molecule's own XYZ file. This example requires at least 3,200 orbitals. The JSON includes the hash of the XYZ input with CRLF converted to LF.

~~~sh
python -B experiments/fifth.py beta-carotene.xyz --basis cc-pvqz --threads 4 --k 40 --distances 60 65 70 75 80 85 90 95 100 150 --out beta-fifth.json
~~~

Compare **centered_relative_lower** and **fifth_centered_relative_upper** in each decision. A strict gap with the upper value smaller means that every tolerance between them accepts the explicit product representation and excludes the specified pair of networks, conditional on the spectral input. For a 10% target check each against 0.10. A null upper value means the denominator estimate did not prove positivity. The separate block ratios use the selected transition block as denominator. A finite grid of distances does not locate a limiting separation.

## Mixed moments

For the monomer basis $\phi$ of size $n$, center coordinates at the mean of $\rho(x)=\sum_i\phi_i(x)^2/n$. Take $e$ along its largest coordinate variance, with the sign fixed by the largest component. Define

$$
 H_{ijab}=\iint\frac{\phi_i(x)\phi_j(x)\phi_a(y)\phi_b(y)}{|Re-x+y|}\,dx\,dy,\quad
 H_c=(\mathcal D\otimes\mathcal D)H,\quad
 \mathcal D A=A-\operatorname{tr}(A)I/n.
$$

The removed subspace consists of all free terms $L\otimes I+I\otimes M$. Use all ordered entries. Set $h_j(z)=|z|^j P_j(e^\top z/|z|)$ with $P_j(1)=1$ and polynomial continuation at zero. Retain the mixed monomials of $h_j(x-y)$, dropping pure terms because each has an identity on one side. In principal coordinates with axial coordinate $u$ and squared transverse radius $v$, the four polynomials $8h_j$ for $j=2,\ldots,5$ are

$$
 8u^2-4v,\quad 8u^3-12uv,\quad
 8u^4-24u^2v+3v^2,\quad 8u^5-40u^3v+15uv^2.
$$

For each term $c_\gamma z^\gamma$ and split $\gamma=\alpha+\beta$ with both degrees positive, the coefficient of $x^\alpha y^\beta$ is $c_\gamma(-1)^{|\beta|}\prod_i{\gamma_i\choose\alpha_i}$. The required monomials have degrees one through four, with dimensions $3,6,10,15$. Let $A_j$ be their mixed coefficient matrices for $h_j$. The rows and columns have the same spans since $A_j^\top=(-1)^j A_j$.

For each degree the code performs rational row reduction on its columns in the vertical stack of the four integer matrices $8A_j$. The resulting row bases have sizes $3,5,5,3$. Place them in a block diagonal matrix $B$ with pivot columns $J$, so $B_{:,J}=I$. Since both the rows and columns are spanned, $A_j=B^\top(A_j)_{J,J}B$. The program checks this identity. The 16 fields $F_i$ are the traceless orthonormal-basis matrices of the resulting polynomial combinations. The approximation to **$R^3 H_c$** is

$$
 K=\sum_{i,j} C_{ij} F_i\otimes F_j,\qquad
 C=\sum_{a=2}^5 R^{2-a}(A_a)_{J,J}.
$$

Grouping by left field takes at most 16 unrestricted Kronecker products. Odd degrees survive in this table even for identical copies. They would cancel under an identical scalar contraction on the two sides. With $G_{ij}=\langle F_i,F_j\rangle_F$, the squared norm is $\langle CGC^\top,G\rangle_F$, also valid for the projected fields.

## Finite-distance error

Let $X,Y$ be independent draws from $\rho$. Write $D=|X-Y|$, $m_j=\mathbb E|X|^j$, $M_j=\mathbb E D^j$ and $T=\sum_i\|\nabla\phi_i\|^2/(2n)$. Let $B_j(a)$ bound $\mathbb E[|X|^j{\bf1}_{|X|>a}]$. The implementation uses the same-center Gaussian shell-pair formula in the package's NEUTRAL.md, with positive AO weight $S^{-1}/n$.

The global Legendre remainder for the first omitted degree six obeys

$$
 \left|\frac1{|Re-z|}-\sum_{j=0}^5\frac{h_j(z)}{R^{j+1}}\right|
 \le\frac{(|z|/R)^6}{|Re-z|}.
$$

Put $t=|z|/R$, $c=e^\top z/|z|$, $b=1-2ct+t^2$. Differentiate $1-\sqrt b\sum_{j=0}^5P_j(c)t^j$ using the Legendre recurrence. Its derivative is $6t^5(P_6(c)-tP_5(c))/\sqrt b$. Representing $P_j(c)$ as the average of $(c+i\sqrt{1-c^2}\cos\theta)^j$ on $[0,\pi]$ bounds the difference in parentheses by $\sqrt b$. This representation follows by summing a geometric series near zero and integrating with $\tan(\theta/2)$ to recover the Legendre generating function. Integrate the derivative from zero and extend to $c=\pm1$ by continuity away from the singularity.

Apply Bessel's inequality to the product orbitals on the bra side for each fixed ket and sum over the kets. Orthogonal trace removal is contractive. Hence

$$
 \|R^3 H_c-K\|_F^2
 \le \frac{n^2}{R^6}\mathbb E\frac{D^{12}}{|Re-X+Y|^2}.
$$

For $2a<R$ split at $D=2a$. In the inner region exchange the two identical copies and average the denominators. With $z=X-Y$ this gives

$$
 \tfrac12\big(|Re-z|^{-2}+|Re+z|^{-2}\big)
 =\frac{R^2+D^2}{(R^2+D^2)^2-4R^2(e^\top z)^2}
 \le\frac{R^2+4a^2}{(R^2-4a^2)^2}.
$$

For exterior pairs the larger radius exceeds $a$, and $D^{12}\le 2^{12}\max(|X|,|Y|)^{12}$. Fix that point and drop the restriction on the other. The latter's inverse-square potential is at most $8T$ by the three-dimensional Hardy bound, obtained by integrating $\operatorname{div}(x/|x|^2)=1/|x|^2$ against a squared translated orbital and applying Cauchy–Schwarz. The two possible larger radii give

$$
 E=\frac n{R^3}\min_{2a<R}
 \sqrt{\overline M_{12}\frac{R^2+4a^2}{(R^2-4a^2)^2}
        +65536\,T B_{12}(a)}
 \ \ge\ \|R^3 H_c-K\|_F .
$$

The minimum is over the finite grid in the implementation.

### Bounding the twelfth moment

For $p=3,4,5,6$ use the smaller of $a^{2p-4}m_4+B_{2p}(a)$ and the following polynomial bound, minimized on the same grid. For $b=a^2>m_4/m_2$ let

$$
 c=\frac{b m_2-m_4}{b-m_2},\quad w=\frac{m_2-c}{b-c},\qquad
 m_{2p}\le (1-w)c^p+w b^p+B_{2p}(a).
$$

Indeed, for $x=|X|^2$ the quadratic interpolating $x^p$ at $c,c,b$ matches its derivative at $c$. It majorizes $x^p$ on $[0,b]$ by the sign of the interpolation remainder $(x-c)^2(x-b)f'''(\xi)/6$. It is nonnegative beyond $b$ by convexity and the nonnegative slope at $c$. Its expectation equals the two-point expression because the distribution with masses $1-w,w$ at $c,b$ matches $1,m_2,m_4$.

For $d=8,12$, convexity in the angle cosine bounds $D^d$ by the chord between the parallel and antiparallel cases. Expand the endpoint powers of $|X|\pm|Y|$. With $\mu_j=\mathbb E[X|X|^{j-1}]$ for odd $j$ this gives

$$
 M_d\le\sum_{j\ {\rm even}}\binom dj m_jm_{d-j}
       -\sum_{j\ {\rm odd}}\binom dj\mu_j^\top\mu_{d-j}.
$$

Use $\mu_1=0$, bound each remaining negative dot product by the product of the norms, and use $\|\mu_j\|\le\sqrt{m_{j-1}m_{j+1}}$. For $j=3,5$ subtracting the mean of $|X|^{j-1}$ inside the expectation also gives $\|\mu_j\|\le\sqrt{m_2(m_{2j-2}-m_{j-1}^2)}$. The subtracted moments are known directly. As a second bound use $M_d\le(2a)^4M_{d-4}+2^{d+1}B_d(a)$ by splitting at $D=2a$. Start with $M_4=2m_4+2m_2^2+4\|\operatorname{Cov}(X)\|_F^2$.

## Spectral comparison

The projection and hypotheses are those of BLOCK.md and NETWORK.md in the checkout. For $r=k^2\le n/2$, take the highest and lowest $r$ eigenvectors of the axial position matrix, each in descending order. Their sums and differences divided by $\sqrt2$ give orthogonal frames $U,V$. Apply $F\mapsto U^\top F V$ on each fragment to define $P$. This removes every free term. Reversing the frames independently on each side gives four orthogonal blocks. The target and remainder have equal norms in all four by separate pair symmetry.

For the two opposite networks of dimensions $(2k,k,k)$ each, the [ATG spectral input, revision 2c4c41bc, Theorems 1.1, 5.8 and 8.3](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex) gives squared cosine at most $q=\min(1,4k^{1-\sqrt2})$ with $I_r\otimes I_r$ after projection. Let $h=|\langle PK,I_r\otimes I_r\rangle|/r$ and $l=\|PK\|_F$. Decomposition into parallel and perpendicular components bounds the distance from $PK$ to each candidate line by at least

$$
 L=[h\sqrt{1-q}-\sqrt{l^2-h^2}\sqrt q]_+ .
$$

Combine the four blocks in squared norm and subtract $E$. The centered relative error of every allowed fit is at least $[2L-E]_+/(\|K\|_F+E)$. The 16-product approximation has relative error at most $E/(\|K\|_F-E)$ for positive denominator. For the projected block replace $\|K\|_F$ by $2l$ in both ratios. The lower bound depends on the spectral input. The constructive upper bound is independent of it.

## Memory and scope

Each field occupies one unweighted lower triangle and is overwritten in place after orthonormalization. Twice the packed Gram minus the diagonal Gram accounts for both orders. At $n=3880$ the 16 fields need about 0.97 GB, the two triangle-index arrays together about 0.12 GB, and the projected fields at $r=1600$ about 0.33 GB. The 81-component fourth moment is read by shell strips, about 0.14 GB for 56 rows before rounding up to a shell boundary. Each dense monomer matrix needs about 0.12 GB. The initial Moments call uses a separate nine-component second-moment array of about 1.08 GB before the field bank is allocated. Different block sizes run sequentially. These are array-size estimates. Peak process memory also depends on the basis, allocator, integral library and BLAS workspaces. No peak measurement is claimed.
