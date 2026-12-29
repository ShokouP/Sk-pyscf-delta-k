# A conditional storage exclusion at 75 angstrom

29 December 2026 · [Source](signed_moment.py) · [20 distances](results/signed-moment.json) · [Original calculation](../../CENTERED.md) · [License](../LICENSE.md)

For two identical and equally oriented copies of β-carotene with 3,880 real spatial orbitals each (cc-pVQZ), can one retain the centered direct Coulomb table with relative Frobenius error at most 10% in 200 decimal MB? We reuse the earlier, **post hoc** choice of budget, long principal axis, four projections and distances. The answer depends on how factors are stored.

* **Conditional exclusion.** At 75 Å the earlier lower estimate was 197.51 MB, leaving the question open. Keeping the signs of two cross terms raises the estimate to **200.104 MB** for a sum of dense local networks. The arithmetic lower bound is 200,102,488 bytes before slot rounding. This step assumes the [specific ATG spectral hypotheses and correlation theorem](../../NETWORK.md#1-conditional-correlation-test) at the cited revision, as well as the filed molecular inputs.
* **Construction.** With a different layout, a pair of dense binary32 factors costs **120,435,200 bytes** and gives a relative upper estimate of **7.831%**, including final coefficient rounding. This part requires no spectral assumption. It describes balanced factors of the scaled table at the new amplitude. No new file of factors, full four-center table or runtime measurement is claimed.

The test concerns all ordered entries after removing the two one-body contributions. The fragments are far apart. A global norm bound of 10% alone says little about the relative error of a weak transition, a DFT energy or a reaction barrier.

**Follow-up.** [Two shared square estimates and a covariance correction](MOMENT-PLUS.md) take the 75 Å lower estimate to 200.811 MB and give a [ceiling for this test at 70 Å](MOMENT-PLUS.md#6-a-ceiling-for-the-old-rule-at-70-å). See also [related work and an odd-moment counterexample](MOMENT-PRIOR.md).

## A bound using only the stored even moments

Let $X,Y$ be independent points drawn from $\rho=\sum_i\phi_i^2/n$, with $\phi_i$ the same orthonormal real monomer orbitals in both copies. Center at the mean, so $\mu_1=0$. Put $S=|X|^2$, $m_{2j}=\mathbb E S^j$, $\mu_{2j+1}=\mathbb E[XS^j]$ and $M_{12}=\mathbb E|X-Y|^{12}$. The length unit here is bohr. At fixed radii the sixth power of $S+|Y|^2-2|X||Y|\cos\theta$ is convex in $\cos\theta$. Bound it by the chord through $-1,1$ and expand the endpoint powers. Even terms give products of scalar moments. Odd terms carry a minus sign times the dot product of the vector moments. Zero radii follow by continuity. Thus

$$
 M_{12}\le 2m_{12}+132m_2m_{10}+990m_4m_8+924m_6^2
 -440\mu_3\cdot\mu_9-1584\mu_5\cdot\mu_7 .
$$

For $u=m_6$ and $z=\|\mu_3\|^2$ we have $z\le m_2(m_4-m_2^2)$ by centering $S$ in $\mathbb E[XS]$. Use
$\mu_9=u\mu_3+\mathbb E[(XS-\mu_3)(S^3-u)]$ and the variance $\mathbb E\|XS-\mu_3\|^2=u-z$. Cauchy–Schwarz and $\sqrt{ab}\le4a+b/16$ give

$$
 -\mu_3\cdot\mu_9\le -uz+\sqrt{z(u-z)(m_{12}-u^2)}
 \le 3uz-4z^2+(m_{12}-u^2)/16 .
$$

For any $\lambda>0$, complete a square. Factor $X S^2(S-\lambda)$ as $X\sqrt S$ times $S^{3/2}(S-\lambda)$ to obtain

$$
 -\mu_5\cdot\mu_7\le\frac{\|\mu_7-\lambda\mu_5\|^2}{4\lambda}
 \le\frac{m_4(m_{10}-2\lambda m_8+\lambda^2m_6)}{4\lambda}.
$$

Use $b=m_2$ and upper bounds $C,U,V,W,G$ for $m_4,m_6,m_8,m_{10},m_{12}$ respectively. **Combine the terms first.** The coefficients of $m_4m_8$ and $u^2$ become $990-792$ and $924-440/16$, both positive. The expression now increases in every bounded moment at fixed $z,\lambda$. Insert the bounds, minimize over $\lambda$ at $\sqrt{W/U}$ and maximize over $z$ at $z_*=\min\{b(C-b^2),3U/8\}$. A zero $U$ or $W$ implies a point mass at zero. Otherwise

$$
 M_{12}\le
 2G+132bW+198CV+924U^2+792C\sqrt{UW}
 +440\left(3Uz_*-4z_*^2+(G-U^2)/16\right).
$$

The previous upper estimate of $1.8510415723\times10^{20}$ becomes $1.1369914543\times10^{20}$ in bohr to the twelfth power. This is 61.42% of the old bound. These scalar inequalities are independent of ATG.

## Where the geometry enters

Write $H_c$ for the centered table and $K$ for its [degree-five approximation](../../experiments/fifth.md#finite-distance-error) in units scaled by $R^3$. In the squared bound for $\|R^3H_c-K\|_F$ only the interior term is proportional to the upper bound on $M_{12}$. Keep each archived split radius and the exterior estimate unchanged. With the old interior and exterior radii $I,O$, take $E=\sqrt{I^2 M_{\rm new}/M_{\rm old}+O^2}$. Write $N=\|K\|_F$, $\eta=E/N<1$ and $\beta=\arcsin\eta$.

Allow arbitrary $A\otimes I+I\otimes B$ for free. Each paid term uses four independent dense local maps with output dimension $n=3880$, with any of the six bonds and product of diagonal dimensions $xy\le D_0=1600$. Count every local entry (including repetitions and zeros) at $w=2$ bytes even if chosen over the reals. Neither cancellation nor the number of summands is restricted. This price excludes no tied, implicit, sparse or direct two-matrix layout outside that model.

The four [orthogonal projected blocks](../../BLOCK.md) have leg dimension $r=1600$. Put $c$ equal to the absolute cosine with the identity in any one block of $K$, and $s=2\|K_{\rm block}\|_F/N$. For $\varepsilon=0.10$ let

$$
 t=\min\{1,\sin(\min\{\pi/2,\arcsin\varepsilon+\beta\})/s\},\quad
 g=[c\sqrt{1-t^2}-t\sqrt{1-c^2}]_+.
$$

By [the four-block angle argument and slot count](../../CENTERED.md#2-conditional-minimum-storage-for-the-competing-class), under the stated spectral hypotheses, the storage in bytes is at least

$$
 4wnD_0^{1/2-h}(r^2)^h g^2,\qquad h=1/\sqrt 2 .
$$

This is the conditional step. To see why it can matter, consider just two [opposite cycles](../../NETWORK.md#3-comparison-against-seven-specified-tests) with $(s_{\rm wire},x,y)=(80,40,40)$. They would occupy 198,656,000 bytes. On each projected block the seven capacity tests there give no deficit at $r=40^2$. Neither do the [rank profiles](PROFILE.md) or the [nested side cuts](SIDE.md). A loss of 40 among the two local ranks would require at least $40^2$ constraints under the determinantal rule, exceeding $r-1$. The side lengths $[r-40(80-i)]_+$ and $[r-40i]_+$ cannot both be positive. The paired flattening permits $2\cdot80^2$ products, while $K$ takes at most 16 and its relative error is bounded by $\eta/(1-\eta)=5.927\%$ at 75 Å. These specified rank relaxations leave a candidate. Their feasibility does not produce a network fit or rule out other elementary arguments.

## Direct product and numerical margins

For the leading singular value $\sigma$ of the paired flattening of $K$, put $\alpha=\arccos(\sigma/N)$. If $\alpha+\beta<\pi/2$, choose the leading unit product multiplied by $N\cos\beta\cos(\alpha+\beta)$. The [ball minimax proof](../../CENTERED.md#1-one-product-with-uniform-relative-error) gives relative error at most $\sin(\alpha+\beta)$. Balance the two factors so each has Frobenius norm at most $\sqrt N$. For binary32 rounding to nearest with gradual underflow, each factor changes by at most $\Delta=2^{-24}\sqrt N+n2^{-150}$ in Frobenius norm. The computed $\sqrt N$ is below $2^{126}$. Expand the product and add $(2\sqrt N\Delta+\Delta^2)/(N-E)$ to the relative estimate. This accounts for storage only, with $R^{-3}$ applied separately.

| Separation | Previous lower MB | Revised lower MB | Relative lower at 200 MB | Product upper with binary32 |
|---|---:|---:|---:|---:|
| 70 Å | 189.945 | 193.990 | 6.627% | 10.217% |
| 75 Å | 197.513 | 200.104 | 10.060% | 7.831% |
| 80 Å | 202.419 | 204.196 | 12.538% | 6.242% |

These are rounded estimates. Failure to exclude or to certify an upper bound is inconclusive. The archived 80 Å factor file used a different amplitude. Here the script reads [the old moment data](../../experiments/observations/fifth-beta.json) and [the matching singular values](../../experiments/observations/centered-beta.json), checks their hash linkage and uses rational operations on the **filed decimals**. Square roots are enclosed by consecutive multiples of $2^{-96}$. Since $D_0=r=1600$, use $408/577<h$ and verify $P^{577}\le1600^{408}$ by integers for the proposed lower approximation to $1600^h$. The 75 Å lower result rounds up to 200,107,120 bytes in multiples of $wn$. The excess above the cap is only about 0.05%. The integrals, old remainder inputs and spectral decompositions upstream have no directed-rounding enclosure. Treat the molecular comparison as conditional on those inputs.

Run from the repository root with Python 3.10 or newer and assertions enabled. The optional output must be new.

~~~sh
python -B saddles/response/signed_moment.py --save signed-replay.json
~~~
