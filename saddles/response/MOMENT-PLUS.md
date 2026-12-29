# A tighter twelfth moment from the filed β-carotene summaries

29 December 2026 · [Degree-five remainder](../../experiments/fifth.md#finite-distance-error) · [Filed data](../../experiments/observations/fifth-beta.json) · [Rational check](chord.py) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

**Conditional bound.** For the moment information specified below, the supremum over compatible distributions satisfies

$$
8.9\,10^{19}<\sup\mathbb E|X-Y|^{12}<9.7\,10^{19}\quad\text{in bohr}^{12}.
$$

The upper bound applies to the monomer if the inputs hold. The lower bound is a limitation of this summary alone. It is not a lower bound on the molecule's actual moment. No new molecular integrals are required.

## 1. Information and scaling

Take independent copies $X,Y$ from the centered monomer distribution. Put $x=X/\sqrt{1000}$, $y=Y/\sqrt{1000}$ in bohr units and $t=|x|^2$. Write $(b,c,u,v,w,g)$ for $\mathbb E t^j$, $j=1,\ldots,6$. Use the following entries of the filed radial table after division by $1000^j$.

| Input | Value | Meaning |
|---|---:|---|
| $b$ | 0.3826386717766677 | specified second moment |
| $c$ | 0.2164752001645877 | specified fourth moment |
| $U$ | 0.1964760013382733 | $u\le U$ |
| $V$ | 0.2251003176092774 | $v\le V$ |
| $W$ | 0.27500936578094562 | $w\le W$ |
| $G$ | 0.33939796008843085 | $g\le G$ |

Assume $\mathbb E x=0$ and $\Sigma=\mathbb E xx^\mathsf{T}$ has trace $b$ and entries within $10^{-12}$ of the filed covariance divided by 1000. This allowance accommodates the last-decimal discrepancy in the trace. It does not certify floating-point integral error. The diagonal entry in the first direction and the weighted absolute row sums with weights $(100,1,1)$ give

$$
0.365<\lambda_{\max}(\Sigma)\le b-0.0175 .
$$

For the upper inequality apply the ordinary row-sum bound after diagonal similarity by these weights. The summary model admits all probability distributions with these constraints. In particular it imposes no separate Gaussian tail curve.

## 2. Charge a loss to angular spread

Let $a=|x|^2+|y|^2$, $d=2|x||y|$ and $z$ be the cosine between the two vectors. Use zero for $z$ when $d=0$. The chord of $(a-dz)^6$ between $z=\pm1$ exceeds the function by at least $10a^4d^2(1-z^2)$. Indeed after removing $a^4d^2(1-z^2)$ the polynomial left is

$$
15-20h+(15-6h)(d/a)^2(1+z^2)+(d/a)^4(1+z^2+z^4),\qquad h=dz/a .
$$

For $h\le0$ it is at least 15. For $0\le h\le1$ it is at least $15-20h+30h^2-12h^3+3h^4\ge15-20h+21h^2>10$. Zero factors follow directly.

Keep just $|x|^8+|y|^8$ from $a^4$. Conditioning on $x$ gives $\mathbb E_y[|x|^2|y|^2-(x^\mathsf{T}y)^2]\ge (b-\lambda_{\max}(\Sigma))|x|^2$. Thus the chord overcounts by at least $80(b-\lambda_{\max}(\Sigma))w\ge1.4w$. Expanding that chord as in [the radial moment bound](MOMENT.md#a-bound-using-only-the-stored-even-moments), put $\mu_j=\mathbb E[x\,t^{(j-1)/2}]$. Since $\mu_1=0$,

$$
\mathbb E|x-y|^{12}\le
2g+(132b-1.4)w+990cv+924u^2+L,\qquad
L=-440\mu_3^\mathsf{T}\mu_9-1584\mu_5^\mathsf{T}\mu_7 .
\tag{1}
$$

## 3. Two shared squares for the odd terms

Use $p=t^2-1.5t+0.36$, $Q_3=t^2+1.5t+1.89$, $Q_5=t+0.24$. Polynomial multiplication and centering give

$$
\mu_9-2.295\mu_3=\mathbb E[xpQ_3],\qquad
\mu_7-1.26\mu_5=\mathbb E[xpQ_5].
$$

Completing the square yields $-a^\mathsf{T}b'\le\|b'-\lambda a\|^2/(4\lambda)$ for $\lambda>0$. Define $J_i=\mathbb E[t^i p^2]$, $i=0,1$. Two applications of Cauchy–Schwarz, first with $p$ and then with $\sqrt t\,p$, give

$$
L\le\kappa_i J_i,\qquad
\kappa_i=\frac{110}{2.295}\mathbb E[t^{1-i}Q_3^2]
+\frac{396}{1.26}\mathbb E[t^{1-i}Q_5^2].
$$

Take $x/\sqrt t=0$ at $t=0$ in the second pairing. The coefficients inside the expectations are nonnegative, so the table gives $\kappa_0<330$ and $\kappa_1<525$. Mix the two inequalities with weights $0.72,0.28$ and round upwards to obtain

$$
L\le240J_0+150J_1,\qquad
\begin{aligned}
J_0&=v-3u+2.97c-1.08b+0.1296,\\
J_1&=w-3v+2.97u-1.08c+0.1296b.
\end{aligned}
$$

**Combine before substitution.** Cauchy–Schwarz gives $u\ge c^2/b>0.12$. The secant on $[0.12,U]$ bounds $u^2$ above by $(U+0.12)u-0.12U$. After adding the two squares to (1), the coefficients of $u,v,w,g$ become

$$
924(U+0.12)-720+445.5,\quad 990c+240-450,\quad 132b-1.4+150,\quad 2 .
$$

All are positive. Only now replace the four unknown moments by their caps. With $\widehat J_i$ denoting formal substitution in the two polynomials,

$$
\boxed{
\mathbb E|x-y|^{12}\le
2G+(132b-1.4)W+990cV+924U^2+240\widehat J_0+150\widehat J_1<97 .
}
\tag{2}
$$

For a short decimal check the first four terms are below $0.679,13.51,48.25,35.68$, respectively, while $\widehat J_0<-0.005$ and $\widehat J_1<0$. The substituted values need not be realizable square expectations. The individual upper moments cannot all be attained together. The final factor for returning to bohr is $1000^6$.

## 4. A limit on improvement from these summaries

Set $H=1.25$, $l=(Hb-c)/(H-b)$ and $\pi=(b-l)/(H-l)$. Let $t=H$ with probability $\pi$ and $t=l$ otherwise. This matches $b,c$. Substitution gives $0.3015<l<0.303$, $0.085<\pi<0.086$ and $\pi H^j+(1-\pi)l^j$ below the four caps at $j=3,\ldots,6$.

Let $\lambda_1\ge\lambda_2\ge\lambda_3$ be the eigenvalues of any compatible covariance. Place the entire high-radius mass on its first axis. Place low-radius masses $(\lambda_1-\pi H)/l,\lambda_2/l,\lambda_3/l$ on the respective axes. Split every mass evenly between the two signs. The masses are nonnegative, sum to one including $\pi$, and give precisely the required mean and covariance. A compatible covariance exists by adjusting the last diagonal of the filed matrix to match the trace, which preserves strict diagonal dominance and positive diagonal entries.

The first-axis low mass exceeds $0.85$. Retaining only opposite signs on the first axis, first for two high radii and then for one high and one low, gives

$$
\mathbb E|x-y|^{12}
\ge 2048\,\pi^2 H^6 +0.85\,\pi(\sqrt H+\sqrt l)^{12}>89 .
$$

One can use $\sqrt H>1.118$ and $\sqrt l>0.549$ for the last comparison. The example is a discrete distribution. Any stronger limitation based on actual orbital densities, additional moments or tail data would address a smaller class.

## 5. Reproduction and scope

From a public source checkout with the observations present, the optional standard-library check is

~~~sh
python -B saddles/response/chord.py --base experiments/observations
~~~

The [script](chord.py) uses rational arithmetic for the inequalities and converts only display fields to floating point. The argument above is a paper proof. Execution of the script is a separate check. In the degree-five bound, multiply the filed interior radius by $\sqrt{M_{\rm new}/M_{\rm old}}$ at the same cutoff, preserve the exterior radius and combine the two in quadrature. The resulting [centered comparison](../../CENTERED.md#2-conditional-minimum-storage-for-the-competing-class) at the archived distances is given below.

## 6. A ceiling for the old rule at 70 Å

Use the [same 10% error test and 200 MB layout](MOMENT.md#where-the-geometry-enters). With $M_{12}$ replaced by an upper estimate $M$, the distance radius $\sqrt{I^2M/M_{\rm old}+O^2}$ is increasing. Therefore the continuous storage lower bound from this rule is nonincreasing in $M$. Keep the split radius and every other archived input fixed.

The [rational calculation](moment_cap.py) evaluates (2) as $9.6739163\times10^{19}$ bohr$^{12}$, rounded upward for display. The two-radius example gives more than $9.03024\times10^{19}$. Thus **any** universal upper estimate based only on §1 must be at least that large. Use the exact rational lower value from the example on the right side of this monotonic comparison. At 70 Å the revised formula gives 195.088 MB, and even a sharp universal moment bound could raise the continuous lower estimate to **at most 195,527,431 bytes**. Rounding to multiples of 7,760 bytes still leaves the result below the 200 MB cap. As a second diagnostic, a hypothetical value $M=35\times10^{18}$ would give at least 200,027,606 bytes, while $36\times10^{18}$ would give at most 199,930,733 bytes. For these upper comparisons the script uses $1/\sqrt 2<577/816$ and checks $(184357/1000)^{816}>1600^{577}$ with integers.

This is a limit of a specific decision rule using a specific information set. It gives **no feasible network**. More molecular information, a different inner remainder or a different projection could change the outcome. The original full Gaussian tail curve is outside the summary model. All input and rounding caveats in [the previous estimate](MOMENT.md#direct-product-and-numerical-margins) still apply.

| Separation | Conditional lower MB | Relative lower at 200 MB | Binary32 direct product upper |
|---|---:|---:|---:|
| 70 Å | 195.088 | 7.224% | 9.621% |
| 75 Å | 200.811 | 10.476% | 7.413% |
| 80 Å | 204.685 | 12.846% | 5.933% |

These are rounded estimates. Only the network exclusions require the external spectral assumptions. The independently rounded pair costs 120,435,200 bytes for the two arrays. At 70 Å the bound for that layout now meets the 10% target.

~~~sh
python -B saddles/response/moment_cap.py --save cap-replay.json
~~~

[20 archived distances and exact rational multipliers](results/moment-cap.json) · [Related multipole and moment inequalities](MOMENT-PRIOR.md)
