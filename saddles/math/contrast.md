# What a C1–C6 contrast can tell us without C5 calibration

29 December 2026 · This note uses the two-pool cumulative-product model and the reporting convention in [conversion.md, Section 1](conversion.md#1-the-measured-quantity-and-an-exact-band-test). The question is whether a proposed light-rate ratio $s$ is compatible with two sites when the reference isotope factors are unavailable. The three reporting levels lead to different answers.

| Available observations | What cancels |
|---|---|
| Paired cumulative product ratios from one run | Their quotient cancels C5 exactly. |
| Paired corrected isotope factors from one run | Invert each correction before taking the quotient. |
| Two arithmetic means of corrected factors across runs | No general cancellation. A candidate $s$ can still be excluded without specifying C5. |

## 1. The exact contrast belongs to a run

For run $r$ let $0<f_r<1$ be its light conversion, $\ell_r=-\log(1-f_r)$, and $\tau_r$ the common exposure from the light depletion equation. Write $Y_{ir}$ for cumulative heavy yield at site $i$ and $A_{ir}$ for its corrected apparent factor. Given the reciprocal rates $(a_i,b_i)$ at C1 and C6, the candidate selectivity predicts

$$
 z_r(s)=\frac{Y_{1r}}{Y_{6r}}
 =\frac{2-e^{-a_1\tau_r}-e^{-s b_1\tau_r}}
        {2-e^{-a_6\tau_r}-e^{-s b_6\tau_r}}.
$$

The corresponding observation is exactly

$$
 \frac{Y_{1r}/Y_{5r}}{Y_{6r}/Y_{5r}}
 =\frac{1-e^{-\ell_r/A_{1r}}}{1-e^{-\ell_r/A_{6r}}}.
$$

Thus a paired run needs neither C5 rate. For positive rectangular bands $A_{ir}\in[l_i,u_i]$, the lower and upper bounds on the right use $(u_1,l_6)$ and $(l_1,u_6)$ respectively, by monotonicity. At zero conversion the corrected quotient $A_1/A_6$ tends to $(a_6+s b_6)/(a_1+s b_1)$. It identifies at most one finite positive $s$ for an exact target if $a_1b_6-a_6b_1\ne0$.

## 2. A direct screen from means alone

Put $x_r=A_{6r}$ and $y_r=A_{1r}$. With $L(t)=-\log(1-t)$, the run identity forces

$$
 y_r=g_r(x_r)=\frac{\ell_r}{L(z_r[1-e^{-\ell_r/x_r}])}.
$$

For this section fix one run and suppress the subscript. The domain is $x>b$, where $b=0$ for $z\le1$ and $b=\ell/L(1/z)$ for $z>1$. The increasing function $g$ describes every pair compatible with the contrast alone. A physical reference yield $Y_5<1$ also requires $x<\ell/L(fY_6)$.

**An affine enclosure.** For all $x>b$, the difference $g(x)-x/z$ lies between its two limiting values

$$
 d_{\rm left}=
 \begin{cases}
 \ell/L(z),&z<1,\\
 0,&z=1,\\
 -\ell/[zL(1/z)],&z>1,
 \end{cases}
 \qquad d_\infty=\frac{\ell}{2}(1/z-1).
$$

To prove it put $t=1-e^{-\ell/x}$. Differentiation gives
$$
 g'(x)=\frac{\phi(zt)}{z\phi(t)},\qquad
 \phi(t)=\frac{t^2}{(1-t)L(t)^2}
        =\left[\frac{2\sinh(L(t)/2)}{L(t)}\right]^2 .
$$
The function $\phi$ increases strictly on $(0,1)$ by the positive even-power series of $\sinh(v)/v$. Hence $g(x)-x/z$ is decreasing for $z<1$, increasing for $z>1$, and zero for $z=1$. The left endpoint follows by substitution. The limit at infinity follows from $1/L(t)=1/t-1/2+O(t)$.

Let the reported means $X=\sum_r w_rx_r$ and $Y=\sum_r w_ry_r$ use the same positive weights summing to one. Let $d_r^-,d_r^+$ be the smaller and larger limits above. Then

$$
 \boxed{\quad X\min_r(1/z_r)+\sum_r w_rd_r^-
 \ \le\ Y\ \le\
 X\max_r(1/z_r)+\sum_r w_rd_r^+ .\quad}
$$

For mean bands $X\in[X_-,X_+]$, $Y\in[Y_-,Y_+]$, insert $X_-$ on the left and $X_+$ on the right. Disjointness from the Y band rules out the candidate $s$ **for every reference**, even if it could vary by run. With all $z_r<1$, the lower bound improves on the raw reciprocal-ratio bound by the strictly positive term $\sum_r w_r\ell_r(1/z_r-1)/2$. A passed screen establishes no fit. These inequalities require no estimate of covariance between sites. If the bands come from marginal standard errors, the result remains a descriptive compatibility test.

## 3. A sharper test when ordinary run-level standard errors are known

Assume exactly three paired runs, equal weights, and exact standard errors $e_6,e_1$ calculated as the ordinary sample standard deviation of the **three corrected factors** divided by $\sqrt3$. The three C6 values obey $\sum_r(x_r-X)=0$ and $\sum_r(x_r-X)^2=6e_6^2$. Every possible allocation to the labeled runs therefore has the form

$$
 x_r=X+2e_6\cos(\psi+2\pi(r-1)/3),\quad r=1,2,3,\quad 0\le\psi<2\pi .
$$

The cosine and sine coefficient vectors are orthogonal, have squared norm $3/2$ and span the zero-sum plane, proving completeness. If $e_6=0$, all values equal $X$. For each admissible angle compute $y_r=g_r(x_r)$. The two remaining conditions are

$$
 \sum_r y_r=3Y,\qquad \sum_r(y_r-Y)^2=6e_1^2.
$$

Existence of an angle is necessary and sufficient for the paired summaries under the **contrast equations alone**. This also accounts for unknown pairing with the three conversions. Rounded summaries require their rounding intervals. Standard errors derived from a different replicate structure or used merely as tolerances do not supply these two moment equations.

## 4. Enforcing one common two-pool reference

If a candidate allocation is available, recover the required reference yields as

$$
 Y_{5r}=\frac{f_rY_{6r}}{1-e^{-\ell_r/x_r}} .
$$

Require $0<Y_{5r}<1$. Order the three distinct exposures so $\tau_1<\tau_2<\tau_3$, put $p_r=\tau_r/\tau_1$ and $c_r=2(1-Y_{5r})$. A single positive pair of C5 rates is possible exactly when
$$
 c_r=u^{p_r}+v^{p_r}\quad(r=1,2,3),\qquad 0<u,v<1.
$$
Indeed $u=e^{-a_5\tau_1}$ and $v=e^{-s b_5\tau_1}$. Up to ordering, $v=c_1-u$ and $\max(0,c_1-1)<u\le c_1/2$. The second power sum is strictly decreasing on this interval since $p_2>1$. It has at most one solution. Check its range and then the third power sum. Together with Section 3 this is an exact compatibility criterion under the stated summary assumptions.

**When only means or mean bands are available**, the same two variables give an alternative test without reconstructing run assignments. For each $0<u<1$ let $0<v<1$ vary subject to
$$
 u^{p_r}+v^{p_r}<2[1-f_r\max(Y_{1r},Y_{6r})]
$$
for every run. This enforces the logarithm domain. Both predicted means decrease strictly with $v$, since increasing $v$ decreases every $Y_{5r}$. Each mean band cuts out an interval in $v$ for fixed $u$. A common reference exists exactly when these intervals intersect for some $u$. This is a one-dimensional search with monotone inner inversions. No assumed C5 calibration enters. To certify exclusion, bound both means over boxes using their monotonicity in each variable, subdividing undecided boxes. A scan of finitely many points cannot certify exclusion. Boundary contact can require a separate equality argument.

## 5. Why a ratio of means cannot generally identify selectivity

The loss of cancellation persists even with a single C5 pair shared by all runs. Take any three distinct conversions and positive common weights. Fix $s_0>1$, set $a_5=b_5=1$ and choose $(a_i,b_i)=(a_i,a_i/s_0)$ with $a_1>a_6>0$. At $s_0$, $Y_{5r}=f_r$ and $Y_{ir}=1-e^{-a_i\tau_r}$. Define positive sensitivities $d_{ir}=\partial A_{ir}/\partial a_5$. Direct differentiation at these parameters gives

$$
 d_{ir}=\frac{\ell_r\tau_r e^{-\tau_r}}{2 f_r}
 \frac{e^{a_i\tau_r}-1}{(a_i\tau_r)^2},\qquad
 \frac{\partial A_{ir}}{\partial b_5}
 =d_{ir}\,s_0 e^{-(s_0-1)\tau_r}.
$$

The ratio $d_{1r}/d_{6r}$ increases strictly with exposure. Its variable factor is $(e^{a_1\tau}-1)/(e^{a_6\tau}-1)$, whose log derivative is positive because $v/(1-e^{-v})$ increases for $v>0$. The multiplier of $d_{ir}$ in the second derivative column decreases strictly. With weights proportional to $w_rd_{6r}$ these oppositely ordered sequences have strictly negative covariance, by expanding covariance as a sum of pairwise products of differences. Hence the two rows of the Jacobian of $(Y,X)$ with respect to $(a_5,b_5)$ are independent.

Now perturb $b_1$ slightly so that $a_1b_6-a_6b_1\ne0$. The Jacobian stays invertible by continuity. The implicit function theorem supplies nearby positive **common** C5 rates as functions of $s$ that keep both reported means exactly fixed over an open interval about $s_0$. The zero-conversion quotient would uniquely identify $s$ there. All reciprocal factors can be chosen arbitrarily close to one by choosing the starting parameters near one and the perturbation sufficiently small.

Thus even noiseless corrected means may admit a continuum of selectivities with different common references. The counterexample concerns the two means alone. Paired raw ratios, genuine run moments, independently known reference factors or additional sites can impose further constraints. The claims above are analytic and do not classify any measured data set.

Text licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
