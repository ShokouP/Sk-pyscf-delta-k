# Bounding direct transfer between identical neutral transitions

27 December 2026 · Electronic structure and tensor representations · [Transition-density convention and molecular protocol](TRANSITION.md)

**Status.** The bounds below are derived in exact arithmetic for a fixed finite Gaussian monomer. They require no two-fragment integrals and remain valid at the magic angle. The [implementation](deltak/neutral.py) was checked against [direct molecular integrals](experiments/observations/neutral-bounds.json) in two directions at six separations. These are numerical tests. No timing advantage has been established for this bound.

For implementation, B1 gives the inputs, B2 gives the predictions, B3 bounds both errors and B5 supplies the Gaussian tails. B4 proves an optional sharper outer-region estimate. The basic bound uses one-body moments through degree four, one kinetic expectation and three radial tails.

## B1. Monomer data

Lengths are in bohr and couplings in Hartree. Let $\phi$ be a column of real orthonormal spatial orbitals in a finite contracted Gaussian basis. For any real symmetric $D$ with $\operatorname{tr}D=0$, define

$$
\rho(x)=\phi(x)^\top D\phi(x),\qquad
J(R,e)=\iint\frac{\rho(x)\rho(y)}{|Re-(x-y)|}\,dx\,dy,\qquad R>0,\quad |e|=1.
$$

Both fragments use the same transition, orientation and phase. The second copy is translated by $Re$. There is no exchange or screening in this direct Coulomb contribution. Orthogonality gives $\int\rho=0$. If $D=0$, return zero coupling and zero error. For general $D$, form the spectral absolute value $|D|=(D^2)^{1/2}$ in the orthonormal coordinates. If $\phi=C^\top\chi$ with AO column $\chi$ and $C^\top S C=I$, the AO matrices for the signed and positive densities are $CDC^\top$ and $H=C|D|C^\top$. In AO coordinates neutrality is tested with the overlap $S$.

Write $D=\sum_i\lambda_i u_i u_i^\top$ in an orthonormal eigenbasis and $\psi_i=u_i^\top\phi$. Then

$$
\theta(x)=\sum_i|\lambda_i|\psi_i(x)^2\ge|\rho(x)|,\qquad
A_j=\int |x|^j\theta(x)\,dx,\qquad
B_j(L)=\int_{|x|>L}|x|^j\theta(x)\,dx.
$$

Use the centroid of $\theta$ as the local origin in both fragments. Compute it by dividing the first moment in the input frame by $A_0=\sum_i|\lambda_i|$. Now $\int x\theta(x)\,dx=0$ and $x-y$ is unchanged. Put

$$
Q=\int xx^\top\theta(x)\,dx,\qquad v=\int x|x|^2\theta(x)\,dx,\qquad
K=\sum_i|\lambda_i|\int|\nabla\psi_i|^2\,dx=2\operatorname{tr}(HT_{\rm AO}),\qquad
V=\sqrt{A_0K}.
$$

Here $T_{\rm AO}$ represents $-\Delta/2$ and $A_2=\operatorname{tr}Q$. For every $a\in\mathbb R^3$,

$$
\int \frac{\theta(x)}{|x-a|}\,dx\le V .
\tag{1}
$$

Indeed, integrate $\operatorname{div}((x-a)/|x-a|)=2/|x-a|$ against $\theta$ by parts, and apply Cauchy–Schwarz to the weighted sum of $\psi_i\nabla\psi_i$. The inner boundary term vanishes with the area of a shrinking sphere and the outer one by Gaussian decay. In particular $|J|\le A_0V$ supplies a fallback at short distances.

## B2. Two predictions

Set $z=x-y$, $r=|z|$, $b=e^\top z$ and $h_j(z)=r^jP_j(b/r)$ with the Legendre convention $P_j(1)=1$ and polynomial continuation at zero. The signed pair integral of $h_j$ vanishes for odd degrees by exchange of the copies and at degree zero by neutrality. The two predictions are

$$
J_4=C_2/R^3,\qquad
J_6=J_4+C_4/R^5,\qquad
C_2=\|\mu\|^2-3(e^\top\mu)^2,\qquad \mu=\int x\rho(x)\,dx.
$$

The subscript is the first omitted even degree. For $C_4$, use these **signed** moments, distinct from the positive moments in B1.

$$
S_2=\int xx^\top\rho(x)\,dx,\qquad w=\int x|x|^2\rho(x)\,dx,\qquad
t=\int x(e^\top x)^2\rho(x)\,dx,\qquad
p=e^\top\mu,\quad q=e^\top S_2e,\quad \tau=\operatorname{tr}S_2.
$$

Then

$$
\begin{aligned}
L_{40}&=6q^2-8p\,e^\top t,\\
L_{22}&=2q\tau+4\|S_2e\|^2-4\mu^\top t-4p\,e^\top w,\\
L_{04}&=2\tau^2+4\|S_2\|_F^2-8\mu^\top w,\\
C_4&=(35L_{40}-30L_{22}+3L_{04})/8 .
\end{aligned}
\tag{2}
$$

To verify (2), expand $b=e^\top x-e^\top y$ and $r^2=|x|^2+|y|^2-2x^\top y$. Integrating $b^4,b^2r^2,r^4$ against $\rho(x)\rho(y)$ removes every one-sided term and gives the three $L$ lines, respectively. In particular, the product of $-2(e^\top x)(e^\top y)$ with $|x|^2+|y|^2$ gives $-4p\,e^\top w$. Substitute into $h_4=(35b^4-30b^2r^2+3r^4)/8$. This includes the dipole–octupole contributions along with quadrupole–quadrupole and is invariant under common shifts of the local origin.

## B3. Absolute error using moments through degree four

Let $W_j$ be the integral of $r^j$ with respect to $\theta(x)\theta(y)\,dx\,dy$ and $T_j(a)$ its restriction to $r>a$. At the centered origin of B1,

$$
W_0=A_0^2,\qquad W_2=2A_0A_2,\qquad
W_4=2A_0A_4+2A_2^2+4\|Q\|_F^2.
$$

For each $a\ge0$ take upper bounds $b_j\ge B_j(a/2)$ for $j=0,2,4$. The following quantities bound the corresponding $T_j(a)$ from above.

$$
\begin{aligned}
U_0(a)&=\min\{W_0,2A_0 b_0\},\\
U_2(a)&=\min\{W_2,2(A_0 b_2+A_2 b_0)\},\\
U_4(a)&=\min\big\{W_4,32A_0 b_4,\,
2[A_0 b_4+(2A_2+4\|Q\|_{\rm op})b_2+
4\|v\|\sqrt{b_0b_2}+A_4 b_0]\big\}.
\end{aligned}
\tag{3}
$$

**Derivation.** On $r>a$, at least one of $|x|,|y|$ exceeds $a/2$. The integral on this union is at most twice that with $|x|>a/2$. For degree four, integrate over $y$ first to obtain

$$
A_0 |x|^4+2A_2|x|^2+A_4+4x^\top Qx-4x^\top v .
$$

Integration over all $x$ gives $W_4$. On the restricted region handle the last term by $\int_{|x|>a/2}|x|\theta(x)\,dx\le\sqrt{b_0b_2}$. Alternatively assign each pair to the larger radius and use $r^4\le16\max(|x|,|y|)^4$. Degree two uses $A_0|x|^2+A_2$ in place of the displayed polynomial. This proves (3).

**Bound.** Choose any knots $0<s_1<\dots<s_N=s<R$, allowing one knot. For $m=4,6$ define

$$
\begin{aligned}
f_m(t)&=\frac{(t/R)^{m-4}}{1-(t/R)^2},\\
N_m&=\frac{ f_m(s_1) W_4+
\sum_{i=1}^{N-1}[f_m(s_{i+1})-f_m(s_i)]U_4(s_i)}{R^5},\\
F_m&=2V b_0+\sum_{\substack{0\le j<m\\j\ \mathrm{even}}}\frac{U_j(s)}{R^{j+1}},
\qquad b_0\ge B_0(s/2).
\end{aligned}
\tag{4}
$$

Then

$$
\boxed{\quad |J-J_m|\le E_m=N_m+F_m,\qquad m=4,6 .\quad}
\tag{5}
$$

**Proof.** Split the signed integral of the kernel minus its Taylor polynomial through degree $m-1$ into $r\le s$ and $r>s$. Each region is invariant under $x\leftrightarrow y$, so odd terms integrate to zero separately. In the inner region the convergent generating function of the Legendre polynomials and $|P_j|\le1$ bound the remainder after symmetrizing in $z$ by

$$
\sum_{j=m,m+2,\ldots} \frac{r^j}{R^{j+1}}
=\frac{r^4}{R^5} f_m(r).
$$

The nondecreasing $f_m$ is bounded on $[0,s]$ by $f_m(s_1)+\sum_{i=1}^{N-1}[f_m(s_{i+1})-f_m(s_i)]{\bf1}_{r>s_i}$. Integrate against the positive majorant to obtain $N_m$. On the outer region, the exact kernel contributes at most $2V b_0$ by the union of two tails used in (3) and the uniform bound (1). Each even polynomial contributes at most $U_j(s)/R^{j+1}$. This proves (5) even when the Gaussian tails reach the kernel singularity.

**Practical use.** One knot gives $N_m=f_m(s)W_4/R^5$. For a grid of knots, accumulate (4) from small to large $s$ and try every prefix as an endpoint. The running sum takes one update per knot. Take the smallest valid error estimate for each $m$. Tail data can be reused for every direction. In particular

$$
|J-J_4|\le\min\{E_4,\ |C_4|/R^5+E_6\}.
\tag{6}
$$

An interval for $J$ is the intersection of $[-A_0V,A_0V]$ and $[J_m-E_m,J_m+E_m]$ for $m=4,6$. At the magic angle $C_2=0$, the second approximation can still certify a sign when $|C_4|/R^5>E_6$. An interval containing zero leaves the sign undecided. A relative tolerance $\eta>0$ against the true $|J|$ is guaranteed for a prediction $\widehat J$ with absolute bound $E$ if $|\widehat J|>E$ and $E\le\eta(|\widehat J|-E)$.

**Order of the bounds.** For a fixed finite Gaussian expansion the B5 tails decay exponentially in the squared radius beyond the fixed centers. With fixed positive knot spacing up to $s=R/2$ and a possibly shorter final step, (4) gives $E_4=O(R^{-5})$ and $E_6=O(R^{-7})$. Indeed, $f_4$ stays bounded there and $f_6'(t)\le(32/9)t/R^2$. The sum of the knot increments of $f_6$ times $U_4$ is $O(R^{-2})$ by summability of the Gaussian tail times a linear polynomial. The initial $f_6(s_1)$ has the same order. A single knot at $R/2$ alone gives only $O(R^{-5})$ from (4) for $m=6$.

Applying a relative $O(R^{-2})$ full-table bound to the one-product approximation in [N2](TRANSITION.md) gives an absolute $O(\|D\|_F^2 R^{-3})$ estimate by Frobenius duality, since that table has norm of order $R^{-1}$. This compares sufficient bounds for different approximations asymptotically. The present estimate uses neutrality and the identical-copy symmetry and requires no tensor-network cost theorem. Finite-distance bounds can be loose, especially for diffuse functions or large fragments.

## B4. Optional global remainder estimate

For the same $s$, one may replace $F_m$ in (4) by

$$
\min\left\{F_m,\ \frac{2^{m+1}V\,b_m}{R^m}\right\},\qquad b_m\ge B_m(s/2).
\tag{7}
$$

At $m=4$ the inputs are already available. At $m=6$ B5 can supply a sixth tail moment without a sixth-order molecular integral. This alternative preserves some cancellation between the kernel and the polynomial even outside the usual convergence ball.

**Global kernel lemma.** For $t=r/R\ge0$, $c=e^\top z/r\in[-1,1]$, $h=1-2ct+t^2>0$ and integer $m\ge1$,

$$
\left|\frac1{R\sqrt h}-\frac1R\sum_{j=0}^{m-1}P_j(c)t^j\right|
\le\frac{t^m}{R\sqrt h}.
\tag{8}
$$

At $r=0$ the two kernels coincide. To prove (8), put $\lambda(u)=c+i\sqrt{1-c^2}\cos u$. The representation $P_j(c)=\pi^{-1}\int_0^\pi\lambda(u)^jdu$ follows by averaging the geometric series near $t=0$. In fact the average of $1/(1-t\lambda)$ is $1/\sqrt h$ by the substitution $\tan(u/2)$, with the branch positive at the origin. Equality of Taylor coefficients gives the representation for every degree. Consequently $|P_j|\le1$ and

$$
|P_m(c)-tP_{m-1}(c)|
\le\pi^{-1}\int_0^\pi|\lambda|^{m-1}|\lambda-t|\,du\le\sqrt h.
$$

For $L(t)=1-\sqrt h\sum_{j=0}^{m-1}P_j(c)t^j$, differentiation gives

$$
L'(t)=m t^{m-1}\frac{P_m(c)-tP_{m-1}(c)}{\sqrt h}.
$$

All lower powers cancel by $(j+1)P_{j+1}=(2j+1)cP_j-jP_{j-1}$, obtained by differentiating the generating function. Integrate $|L'|\le mt^{m-1}$ from zero to $t$ for $|c|<1$, then use continuity for $c=\pm1$ away from $h=0$. This proves (8) for unrestricted $t$, without summing a divergent series. The kernel singularity is integrable by (1).

On the outer region use (8), $r\le2\max(|x|,|y|)$ and assign each pair to the larger radius. For each choice the larger radius exceeds $s/2$, and integration of the other variable costs at most $V$ by (1). Summing the two contributions yields (7).

## B5. Gaussian tail bounds from one-center radial integrals

Assume real spherical AOs with orthonormal angular harmonics and normalized primitive radial functions $N_\alpha u^\ell e^{-\alpha u^2}$, where $u$ is distance from the AO center. The proof of B3 only requires valid upper bounds $b_j$. A diagonal variant below also covers Cartesian primitives.

Group AOs by center $a$ and let $d_a$ be its distance from the B1 origin. For requested radius $L$ set $u_0=\max(0,L-d_a)$. Form a block $G_{a,j}(L)$ equal to the local AO Gram matrix for the positive radial weight

$$
{\bf1}_{u>u_0}(d_a+u)^j .
$$

The same-center angular integral makes different $(\ell,m_\ell)$ orthogonal. For equal angular labels, put $\nu=\ell+3/2$, $\beta=\alpha+\alpha'$ for the two primitive exponents $\alpha,\alpha'>0$. The primitive block entry is

$$
\left(\frac{2\sqrt{\alpha\alpha'}}{\beta}\right)^\nu
\sum_{k=0}^{j}{j\choose k} d_a^{\,j-k}\,
\beta^{-k/2}\,
\frac{\Gamma(\nu+k/2,\beta u_0^2)}{\Gamma(\nu)} .
\tag{9}
$$

Here $\Gamma(q,x)$ is the upper incomplete gamma integral. The formula follows by integrating the radial product times $u^{2+k}du$ and normalizing its factors, using $\int_0^\infty u^{2\ell+2}e^{-2\alpha u^2}du=\Gamma(\nu)/(2(2\alpha)^\nu)$. Contract each angular block with the signed primitive coefficients on both sides, including cross terms between distinct shells of the same angular label. At $j=L=0$ the resulting block is the ordinary same-center overlap.

With $H_{aa}$ the AO principal block of $H$ from B1, use

$$
b_j(L)=\left(\sum_a\sqrt{\operatorname{tr}\big(H_{aa}G_{a,j}(L)\big)}\right)^2 .
\tag{10}
$$

If $A_j$ is available one can cap (10) by $A_j$. For the proof write $\theta=\|\sum_a F_a(x)\|^2$, where $F_a$ contains the center-$a$ parts of the functions $\sqrt{|\lambda_i|}\psi_i$. Apply the triangle inequality in vector-valued $L^2$ with weight $\mathbf1_{|x|>L}|x|^j$. On this region $u>L-d_a$ and $|x|\le d_a+u$, so each center's squared norm is bounded by its trace in (10). This retains cancellations within each center and needs no lower bound on the least AO overlap eigenvalue.

An easier but potentially looser implementation uses just diagonal entries $G_{pp}$ of these blocks. Set $b_j=\sum_{pq}|H_{pq}|\sqrt{G_{pp}G_{qq}}$ by Cauchy–Schwarz on each AO pair. Pure Cartesian primitives normalized individually have the same diagonal radial distribution with $\ell$ equal to total Cartesian degree. Use the actual contraction normalization in that convention.

**Implementation scope.** Local PySCF 2.15.1 source was read for the one-body operators in `gto/moleintor.py` and radial conventions in `gto/mole.py`, functions `gto_norm` and `Mole.bas_ctr_coeff`. In spherical mode use `int1e_r`, `int1e_rr`, `int1e_rrr`, `int1e_r4` under the same common origin, plus `int1e_ovlp` and `int1e_kin`. For (9), the regularized upper gamma function needs multiplication by $\Gamma(\nu+k/2)/\Gamma(\nu)$, conveniently computed from log gamma values. Floating-point cancellation, tail underflow and inaccurate centering can spoil a literal enclosure. Ordinary floating-point readouts are diagnostics unless numerical errors are separately bounded. Monomer orbital, response and basis errors remain outside this model. Distinct transitions or relative rotations may invalidate the odd-order cancellation.

## B6. Formaldehyde check

Run from a checkout with PySCF, NumPy, SciPy and threadpoolctl.

~~~bash
python experiments/neutral.py --bounds --threads 1 --out neutral-bounds.json
~~~

The first three singlet TDA solutions included a bright second root. Its dipole lies along the molecular x axis, up to numerical error. The fixed direction $(1,3,1)/\sqrt{11}$ has $a=1/11$. At 40 Å the direct value was +0.2932944 cm⁻¹, the one-product value was −0.0366754, the point-dipole value was +0.2934031 and the fourth-degree value was +0.2932966. Formula (5) gave the interval [0.28686, 0.29973] cm⁻¹ after broadening the printed endpoints. The lower endpoint was positive at 18, 24, 40 and 60 Å. The smaller 8 and 12 Å cases remained unresolved.

The second direction sets the squared cosine to $1/3$. At this magic angle the dipole prediction vanishes. At 24 Å the direct integral was 0.0153771 cm⁻¹ and the fourth-degree estimate was 0.0154087 cm⁻¹. All six intervals from the basic bound included zero. The agreement of the central estimate with the direct value does not make this basic interval a sign test. All 12 reference couplings lay in their intervals within the numerical check tolerance of $5\times10^{-14}$ hartree. Relative signs throughout refer to a common transition phase.

## Higher orders

[Cartesian moments through degree 16 and their tests](MOMENTS.md) extend the low-order intervals. The [recorded comparison](experiments/observations/neutral-high.json) includes two small failures of strict floating-point containment at 60 angstrom.
