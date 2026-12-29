# Two cuts with unrestricted cancellation

29 December 2026 · [Network model](NETWORK.md) · [Bounds using internal supports](SUPPORT.md) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

Let $M,N$ act on $\mathbb C^m\otimes\mathbb C^n$, with $m,n\ge2$. Set

$$
T=M+\Gamma N,\qquad (\Gamma N)_{ia,jb}=N_{ib,ja},\qquad
\operatorname{rank}M\le k,\quad \operatorname{rank}N\le l .
$$

The target is $I_{mn}$. All distances below use the Frobenius norm. No symmetry, positivity, bound on individual norms or internal tensor network is assumed unless stated. Complex test vectors also give lower bounds for real matrices.

## What the crossing literature bounds

* [Rossman and Zhu, ITCS 2026, Lemma 3.5](https://doi.org/10.4230/LIPIcs.ITCS.2026.113) identify the partial-transpose rank as the minimum total rank over grouped cuts. With two equal-sized factors the two allowed cuts here give precisely that minimization for an exact decomposition. Fixing separate rank caps is stronger than fixing their sum. An obstruction to exact equality alone gives no quantitative distance when the summands can grow without bound.
* [Feng, Proposition A.1, pp. 133–135](https://arxiv.org/pdf/2612.21913v1#page=133) gives a sharp unrestricted result for **real** matrices, $m=n=d\ge2$ and $k=l=1$. Squared correlation with the identity is at most $4/d^2$ and equality is attained. Rescaling a candidate along its line therefore gives minimum squared distance $d^2-4$. This result concerns one product on each cut.
* [Zhu, Ren and Liu, Eq. (6.3), p. 24](https://arxiv.org/pdf/2612.31998v1#page=24) and [Pei, v2, §1, p. 2](https://hexagonmath.org/pdf/2612.08067v2#page=2) give a bound with a cancellation budget. For nonzero $T$, if $k,l\le r$ and $(\|M\|_F+\|N\|_F)/\|T\|_F\le K$, the relative error $\epsilon=\|I-T\|_F/\sqrt{mn}$ satisfies $1-\epsilon^2\le K^2r/(mn)$. Indeed, partial transposition preserves trace and $|\operatorname{tr}M|\le\sqrt{k}\|M\|_F$. Apply the two trace bounds and project the identity onto the line through $T$. This argument extends directly to rectangular factor sizes. Pei's matching order of growth is stated for $m=n=2^p$ and $1\le K\le(8/5)^{p/4}$. The [revision record](https://hexagonmath.org/2612.08067v2) distinguishes the elementary bounded-budget result from the unrestricted geometric claims that depend on external preprints. It identifies this work as a research note without human peer review.

## An unconditional corollary from product vectors

**Source theorem.** [Kiem, Kye and Lee, Theorem 1, Eq. (4), p. 5](https://arxiv.org/pdf/1107.1023v3#page=5) and [Theorem 3(ii), p. 8](https://arxiv.org/pdf/1107.1023v3#page=8) concern two arbitrary complex subspaces $D,E$ of codimensions $k,l$. A nonzero $z=x\otimes y\in D$ with $z'=x\otimes\bar y\in E$ exists whenever

$$
F=(\alpha-\beta)^k(\alpha+\beta)^l\ne0
\quad\text{in }\mathbb Z[\alpha,\beta]/(\alpha^m,\beta^n).
$$

Interchanging the conjugated factor or the two exponents only changes signs of coefficients. The polynomial condition always holds for $k+l<m+n-2$. The theorem concerns complex solutions even for real input spaces.

**Distance consequence derived here.** Under the polynomial condition, put $h=m+n-2-k-l$. Then

$$
\|I-T\|_F^2\ge h+1 .
$$

Take codimension $k,l$ subspaces of $\ker M,\ker N$ respectively. Every normalized product solution satisfies $z^*Tz=z^*Mz+(z')^*Nz'=0$. We show there are $h+1$ mutually orthogonal choices of $z$.

After $s$ choices, orthogonality to each earlier $z_j$ can be imposed either in $D$ by $z\perp z_j$ or in $E$ by $z'\perp z'_j$. These are equivalent for product vectors because one factor of the scalar product is conjugated. For $s<h$ the codimension sum stays below $m+n-2$, so the next choice exists.

For $s=h$, distribute the constraints so that $j$ are imposed in $D$ and $h-j$ in $E$. Some such split makes

$$
F(\alpha-\beta)^j(\alpha+\beta)^{h-j}
$$

nonzero in the quotient. Indeed a surviving monomial of $F$ can be multiplied up to $\alpha^{m-1}\beta^{n-1}$ by a monomial of degree $h$. The displayed degree-$h$ multipliers span all homogeneous forms of that degree over $\mathbb Q$ by an invertible linear change of variables. Thus at least one gives a nonzero integer coefficient at the top degree. Dependent added constraints only lower the codimension sum. This proves the final existence step, including $h=0$. In an orthonormal basis extending these vectors, $I-T$ has at least $h+1$ diagonal entries equal to one. The distance bound follows and persists under limits.

For $(m,n,k,l)=(18,18,9,9)$ and $(15,26,15,15)$ this gives squared distances at least 17 and 10. Both are weaker than the corresponding 84 and 77 in [the internal-support argument](SUPPORT.md), which requires additional structure. The orthogonality argument is a deduction from the cited theorem. No optimality or priority claim is made.

Original text licensed under CC BY 4.0. Linked works retain their own licenses.
