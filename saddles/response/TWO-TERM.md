# Unequal wire dimensions at the two-term storage budget

29 December 2026 · [Original comparison](CHOOSE-PLAN.md) · [Whole-sector counts](ROW-PLUS.md) · [Tests](twoterm.py) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

**Status.** The classification and rejection tests below are independent exact-arithmetic derivations. The accompanying functions have not been run for this note. A complete exclusion needs a successful test on the stated molecule and tolerance. A search that returns false leaves the question open.

Use the positive definite gap-scaled Hessian $A$ on $36$ virtual by $18$ occupied coordinates in virtual-major order, $W=A^{-1}$ and $H=W-I$. The free part is exactly $I$. A feasible correction $T$ must satisfy

$$
R=I-A(I+T),\qquad \|R\|_2\le\tau<1,\qquad H-T=WR. \tag{1}
$$

The two independent terms of [the network model](NETWORK.md) may have **different** positive integer wire dimensions $(s_i,x_i,y_i)$. One term has the form

$$
 \sum_{\alpha,\beta=1}^{s_i}\sum_{p=1}^{x_i}\sum_{r=1}^{y_i}
 U_{j\alpha p} V_{k\beta p} B_{a\alpha r} C_{b\beta r},
$$

with occupied indices $j,k$ and virtual indices $a,b$. The other exchanges $a,b$. Let $a_i=s_ix_i$ and $b_i=s_iy_i$. At two bytes per independent dense entry the total is $72\sum_i(a_i+2b_i)$ bytes. We allow arbitrary real numbers in the counted slots. This model charges zeros and all entries of both terms. Other compression rules require their own arguments.

## 1. A reduction to two small tests

Suppose that (1) forces $\operatorname{sym}T=(T+T^\mathsf T)/2\succ0$. The following implication holds at **every budget up to 7776 bytes**. Either

1. $T$ is a sum of two ordinary products of virtual and occupied matrices, or
2. $T=B\otimes O+S$ with the input and output of $S$ supported on products of spaces of occupied dimension at most $a'$ and virtual dimension at most $b'$, where $a'+2b'\le18$.

In both cases one can choose a distinguished ordinary product such that the remainder has common virtual input and output support dimensions at most **18**. The input and output spaces may differ. In the second case $b'\le8$. Consequently a single successful test in §2 with $b=18$ excludes every candidate. An alternative is to exclude the second case at $b=8$ and the first by §3. A correction consisting of only one term can be treated separately by the same full-support argument below, with zero remainder.

**Positivity check.** For any unit vector $z$, put $\mu=z^\mathsf T Wz$. For $mI\preceq W\preceq MI$,

$$
 z^\mathsf T Tz\ge\mu-1-\tau\|Wz\|,\qquad
 \|Wz\|^2\le (m+M)\mu-mM .
$$

The second inequality follows by applying $(w-m)(w-M)\le0$ to every eigenvalue. It suffices that $m>1$ and that $(\mu-1)^2-\tau^2[(m+M)\mu-mM]$ be positive at its minimum, obtained by clipping $1+\tau^2(m+M)/2$ to $[m,M]$. This is the check in **positive_margin**. Equivalently one can use the sufficient conditions $\lambda_{\max}(A)<1-\tau$ and $2\lambda_{\min}(A)\ge\tau$ from the scalar version of [ROW-PLUS, §2](ROW-PLUS.md). The upper eigenvalue condition by itself ensures rank 648. Check positivity separately.

**Proof of the classification.** The output of term $i$ lies in $V_i\otimes O_i$ with $\dim V_i\le b_i$ and $\dim O_i\le a_i$, by its two output arrays. The input has analogous supports. Full rank forces the two output spaces together to span the entire sector. If $O_1$ and $V_2$ are both proper, a nonzero vector from $V_2^\perp\otimes O_1^\perp$ misses both outputs, which is impossible. The same argument interchanges 1 and 2. Thus either one term has both spaces full, or both occupied spaces are full, or both virtual spaces are full. The last case would cost more than the budget, since $\sum(a_i+2b_i)\le108$.

For any fixed unit occupied vector $u$, write $J_u=I_{36}\otimes u$. The matrix $J_u^\mathsf T T J_u$ is positive in quadratic form, hence invertible. A term contributes rank at most $s_i y_i=b_i$. If $k$ of the $\alpha$ indices obey $\sum_j u_j U_{j\alpha p}=0$ for every $p$, its contribution has rank at most $(s_i-k)y_i$. Indeed on grouping the contracted virtual factor by $(\alpha,r)$ all its other columns have disappeared. The virtual exchange merely changes which side supplies this rank bound. Such a unit $u$ exists whenever $kx_i<18$.

* If both occupied spaces are full and neither term has both spaces full, then $a_1=a_2=18$ and $b_1+b_2=36$ by the budget and the required virtual span. Any $s_i\ge2$ gives $x_i\le9$. Removing one $\alpha$ then makes the compressed matrix singular. Thus $s_1=s_2=1$, which yields two products. One has virtual rank at most 18.
* If one term has both spaces full, it has $a\ge18,b\ge36$. The other satisfies $a'+2b'\le18$, and $b+b'\le44$, $a\le33$. If the large term has $s\ge2$, choose $k=\lfloor s/2\rfloor$. Then $kx\le a/2<18$ and $ky\ge b/3\ge12$. The compressed total rank is at most $44-12<36$. Thus $s=1$ in the large term. For a lone term $b\le45$ and the same argument gives compressed rank at most $45-12<36$ when $s\ge2$ and $a<36$. At $a=36$ the budget forces $b=36$, so killing one $\alpha$ suffices whenever $x<18$. The only exceptional lone dimensions with $s\ge2$ are $s=2,x=18,y=18$. They are addressed below.

**Lone-term boundary.** At $s=2,x=y=18$, let $U_1,U_2$ be the two square occupied arrays indexed by $\alpha$. The homogeneous polynomial $\det(z_1U_1+z_2U_2)$ has a nonzero complex projective zero, since it either vanishes identically or has positive degree. Take a unit complex left null vector $u$ at such a zero. The rows $u^*U_1,u^*U_2$ are dependent. Thus the virtual vectors indexed by $\alpha=1,2$ after contraction span at most one dimension for each $r$, and $J_u^*T J_u$ has rank at most 18 in either orientation. Its Hermitian part must be strictly positive because the real symmetric part of $T$ is positive, a contradiction. This also covers a single paid term without charging for a second term of zero width.

## 2. Eliminating a product without knowing its factors

For two chosen unit occupied pairs $(u_i,v_i)$, $i=0,1$, let

$$
 L_i=J_{u_i}^\mathsf T W,\qquad B_i=L_iL_i^\mathsf T,\qquad
 C_i=J_{u_i}^\mathsf T HJ_{v_i}.
$$

Suppose $T=B\otimes O+S$ and all occupied contractions of $S$ have common virtual input support of dimension at most $b$ (common output support also suffices). There exist $t\in[0,1]$ and $\epsilon\in\{-1,1\}$ such that $(1-t)u_0^\mathsf TOv_0+\epsilon t u_1^\mathsf TOv_1=0$. The same combination of the compressed $T$ matrices has rank at most $b$. When $u_i=v_i$ and $\operatorname{sym}T\succ0$, only $\epsilon=-1$ is needed. Indeed take a nonzero virtual vector perpendicular to the small input support. Positivity on its products with all occupied vectors forces $u^\mathsf TOu$ to have a fixed strict sign. The same argument works on the output side.

Set $C(t)=(1-t)C_0+\epsilon t C_1$. A necessary condition is that

$$
 P(t)=C(t)C(t)^\mathsf T-\tau^2 K(t)
 \quad\text{has at most } b\text{ strictly positive eigenvalues}. \tag{2}
$$

Usually take $K(t)=(1-t)B_0+tB_1$. On any vector $z$ in the left null space of the combined correction, (1) bounds $\|C(t)^\mathsf Tz\|$ by $\tau[(1-t)\|L_0^\mathsf Tz\|+t\|L_1^\mathsf Tz\|]$. Squaring and using convexity proves (2) by a dimension count. For equal right directions use $K(t)=L(t)L(t)^\mathsf T$ with $L(t)=(1-t)L_0+\epsilon tL_1$. For equal left directions use $K(t)=\|(1-t)v_0+\epsilon t v_1\|^2B_0$. Both follow by combining the shared factor in (1) before taking the norm.

The function **pencil** covers the full interval. On a cell with local variable $q\in[0,1]$, write $P=(1-q)^2P_0+2q(1-q)P_m+q^2P_1$. Project all three coefficients onto the same leading $b+1$ eigenvectors at the midpoint. Strict positivity of the three projected matrices suffices throughout the cell by convexity. Bisection uses the intermediate averages $(P_0+P_m)/2,(P_m+P_1)/2$ and their mean. A failed cell marks the search unresolved. The returned intervals and minimum eigenvalues are floating-point diagnostics.

For the small remainder, the same test after interchanging virtual and occupied axes bounds $a'$. If successful tests imply $a'\ge a_{\min}$ and $b'\ge b_{\min}$ with $a_{\min}+2b_{\min}>18$, they exclude the second case jointly.

## 3. Three contractions against two ordinary products

For three freely chosen occupied pairs, the corresponding contractions of any sum of two products are linearly dependent. Normalize a dependence to coefficients $\epsilon_i p_i$, with $\epsilon_0=1$, signs $\epsilon_i=\pm1$, $p_i\ge0$ and $\sum p_i=1$. For every pair of unit virtual vectors $x,y$, (1) then implies

$$
 p^\mathsf T a(x,y)\le0,\qquad
 a_i(x,y)=\epsilon_i x^\mathsf T C_i y-\tau\sqrt{x^\mathsf T B_i x}. \tag{3}
$$

For each of the four sign patterns it suffices to exhibit any convex average of witness rows $a(x,y)$ with all three coordinates strictly positive. This contradicts (3) for every point of the simplex, including its edges. The function **two_products** proposes witnesses by small eigenproblems and chooses trial mixtures by a linear program. Only the explicit averaged margins establish exclusion. Optimality of either search is unnecessary. This test covers even two arbitrary dense products with no rank restriction on their factors.

## 4. Usage and scope

The following calls illustrate the tests. Here $i,j,k$ denote distinct occupied indices selected in advance or varied in a documented search.

~~~python
import numpy as np
from twoterm import positive_margin, pencil, two_products
u, v, w = np.eye(18)[[i, j, k]]
pos = positive_margin(1 / lambda_max, 1 / lambda_min, tau) > 0
whole = pencil(W, [(u, u), (v, v)], tau, b=18, positive=pos)
small = pencil(W, [(u, u), (v, v)], tau, b=8, positive=pos)
ordinary = two_products(W, [(u, u), (v, v), (w, w)], tau)
excluded = pos and (whole["excluded"] or
                    (small["excluded"] and ordinary["excluded"]))
~~~

The interchanged matrix is obtained by reshaping $W$ to $(36,18,36,18)$, transposing the axes to $(1,0,3,2)$ and flattening back to $(648,648)$. Possible trial triples are the first, middle and last coordinate vectors, the corresponding eigenvectors of the partial trace of $H$ over the opposite space, and the leading left and right singular vectors of each of the first three reshaped factors in the occupied-pair versus virtual-pair SVD of $H$. The last choice can give distinct left and right vectors. Use both signs in §2 for those pairs.

Each successful necessary test is valid for its own choice of directions. Different tests may use different directions. For a storage separation, also verify the actual residual of the competing stored correction on the same sector. A positive guard in the code supplies no rigorous bound on errors in the inverse, arithmetic or eigensolves. The LP call requests one HiGHS thread and disables parallel solving.
