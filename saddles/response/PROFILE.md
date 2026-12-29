# Reusing a local factor strengthens the ordinary rank tests

29 December 2026 · [Target](NETWORK.md) · [First 13 tests](CUTOFF.md) · [Complex argument](SUPPORT.md) · [Rational certificate](profile_bound.py) · [License](../LICENSE.md)

**Relation to earlier controls.** The [fragment comparison, Section 3](../../NETWORK.md#3-comparison-against-seven-specified-tests) already considered nested column annihilation and determinantal rank losses for a special choice of wire dimensions. Here we use those ideas at general dimensions and determine the thresholds for the two listed extensions of the 13 tests. The extra side-bond construction in item 7 of that comparison is outside these threshold statements and can be stronger. [Including this extra test](SIDE.md) gives the smaller-leg threshold 143. None of these thresholds concerns all unconditional rank arguments.

**Correction to the scope of the comparison.** The previous threshold of 15 for the smaller leg applies exactly to the stated 13 controls. Those controls use the *same worst-case rank* for every slice. In the architecture studied here the slices reuse local factors. A change of basis chosen **after** the network is specified forces several slices to have lower ranks. Accounting for this changes the first possible separation to 23 with an elementary real construction and 33 with the complex rank constraints below. This comparison of formulas is unconditional. The interpretation of the ATG formula as a network bound still depends on the [spectral assumptions](NETWORK.md#from-a-residual-to-a-tensor-constraint).

The change matters for the chemical question. At the projected size $18\times18$ in the [first uracil protocol](TRANSFER-PLAN.md), with $(s,x,y)=(6,3,3)$, the new elementary estimate already dominates the ATG estimate for **every** target on this projection. A positive result against the first 13 tests cannot by itself establish a practical need for ATG.

## A basis for the occupied slices

Use the real two-orientation network of [the cutoff note](CUTOFF.md). The first term has four local arrays $U,V,W,Z$ and indices $i,j,a,b$ of dimensions $m,m,n,n$. Contract its first occupied leg against a unit vector $u$ and the second against a unit vector $v$. Put

$$
U(u)_{\alpha p}=\sum_i \overline{u_i} U_{i\alpha p},\qquad
V(v)_{\beta p}=\sum_j v_j V_{j\beta p}.
$$

The resulting virtual matrix is a sum over $y$ labels of products through $U(u)V(v)^\mathsf T$. Its rank is at most $y\,\operatorname{rank}U(u)$. The second term has its own $U'$ and a transpose in the virtual indices. Hence the sum has rank at most $y$ times the sum of the two ranks, and also at most $n$. No bound on either summand's norm is needed.

Let $b=\min(s,x)$, $a=\max(s,x)$. Define two nonincreasing rank lists for $0\le i<m$.

* **Real subspaces.** $r_i^{\rm lin}=\max(0,2b-\lfloor i/a\rfloor)$. Use at most $i$ scalar linear equations to annihilate entire rows or columns of the two small matrices along their shorter dimension, at cost $a$ for each. At most $b$ are removed per term. The remaining sum of ranks is at most $r_i^{\rm lin}$. Dependent equations can only help.
* **Complex rank constraints.** $r_i^{\rm alg}$ is the least $c+d$ with $0\le c,d\le b$ and
  $$(s-c)(x-c)+(s-d)(x-d)\le i.$$
  The [projective dimension argument](SUPPORT.md) allows these two rank constraints in any complex subspace of dimension $i+1$. Linear constraints already suffice for the first list.

Select the orthonormal vectors $u_i$ in descending order of $i$, inside the orthogonal complement of all previous choices. Its dimension is $i+1$. The linear rule therefore always has a nonzero solution, as does the complex rule by the cited argument. Choose any real orthogonal product witness $O_{ij}P_{ab}$. Pair $u_i$ on the left with $O^\mathsf T u_i$ on the right. In this pair of bases each diagonal virtual block of the witness is $P$. The sum of the nuclear-norm estimates on the matching blocks and then Cauchy–Schwarz give

$$
|\langle T,O\otimes P\rangle|^2
\le \left(\sum_{i=0}^{m-1}\min(n,yr_i)\right)\|T\|_F^2 .
$$

Indeed the Frobenius norms squared of these disjoint blocks sum to at most the full norm squared after unitary changes of bases. For either list define

$$
F_m=\frac1m\sum_{i=0}^{m-1}\min(1,(y/n)r_i).
$$

The squared cosine is bounded by $F_m$ and by $F_n$ with the two leg dimensions and the two diagonal wire sizes interchanged. In applying the virtual version, contract the two arrays incident to the *same physical leg*. The transpose in the second term exchanges which endpoint is used, without changing the rank argument. Use the smaller cap in the same angle-to-distance conversion as in [the original test](NETWORK.md). The cap is independent of the coefficients and the basis, so the controlling basis never needs to be constructed. The complex proof applies to real tensors without relaxing the target.

## Sharp thresholds for these lists of controls

Augment all 13 original distance tests by the two new cosine tests for a given list. In each comparison the product witness, projected array and residual denominator are the same for the ATG test and the new tests. Taking a maximum over any common set of witnesses preserves domination.

| Set of tests | No strict advantage for ATG when the smaller leg is at most | First example $(m,n,s,x,y)$ |
|---|---:|---|
| First 13 | 14 | $(15,26,5,3,5)$ |
| Add the real subspace tests | 22 | $(23,27,6,4,4)$ |
| Also add the complex tests | 32 | $(33,35,6,5,5)$ |

Here an advantage means a strictly larger **reported distance lower bound**. The existence of a tensor attaining any one of these rank relaxations is not claimed.

**Finite reduction for the two new thresholds.** By symmetry assume $m\le n$. Write $t=xy/(mn)$, $h=1/\sqrt2$, $q=2s t^h$. A strict improvement requires $q<1$. The [necessary conditions in the first cutoff proof](CUTOFF.md#statement-and-proof) imply $m\ge15$, $s\ge5$ and $m>s(2s)^{\sqrt2-1}$. Thus for $m\le32$ one has $s\le9$, using $10^5\,20^2>32^5$ and $\sqrt2>7/5$. Also $q<t+sy/n=t(1+sm/x)$ is necessary. Since $q/t>(2s)^{\sqrt2}$, this gives

$$
x<\frac{sm}{(2s)^{\sqrt2}-1}
<\frac{32s}{(2s)^{7/5}-1}<7 .
$$

The last inequalities use the integer comparisons in the script. They hold for each $s$ under consideration. The endpoint $s=10$ in the preceding inequality also verifies the exclusion of all larger $s$ by monotonicity.

There is **no enumeration cap on** $n$ **or** $y$. For fixed $m,s,x$ relax $t$ to the whole real interval $[0,1]$. By the crossed cut, the fraction of the possible matrix rank is at most $t+\min(1,sx/m)\min(1,smt/x)$. By the slice argument the squared cosine is at most $F_m(t)$ using $y/n=mt/x$. Define

$$
 G(t)=\min\left(1,\ t+\min(1,sx/m)\min(1,smt/x),\ F_m(t)\right).
$$

Any strict improvement requires $q<G(t)$. For $0\le t\le1$, $q\ge 2s t^{29/41}$ since $2\cdot29^2>41^2$. The function $G$ is the lower envelope of finitely many affine functions. To list the lines for $F_m$, sort $r_i$ in descending order and replace its first $j$ minima by 1 and its remaining minima by $(mt/x)r_i$, for $0\le j\le m$. At every $t$ one of these choices attains $F_m$. On every affine piece $G(t)-2st^{29/41}$ is convex, so only endpoints need checking.

[The standard-library certificate](profile_bound.py) constructs the lower envelope by discarding redundant lines and checks $G(t)^{41}\le(2s)^{41}t^{29}$ in rational arithmetic at every remaining breakpoint and endpoint. This is a finite exact calculation for $15\le m\le22$ with the real list and $15\le m\le32$ with the complex list, $5\le s\le9$, $1\le x\le6$. The script verified 728 rational intervals over 240 triples for the real list and 2,205 intervals over 540 triples for the complex list. It verifies a cover by upper lines interval by interval, so even a redundant line in the envelope would leave the certificate valid. The omitted controls could only strengthen the comparison.

**Witnesses for the opposite direction.** Use the identity as the target, with identity witness. Each original matrix-rank relaxation gives exactly the corresponding square root of a missing rank fraction for this target on a crossed cut. The occupied-pair versus virtual-pair cut has target rank one. The single-leg and mixed slice controls have zero distance in the two examples, and the constant slice caps are weaker than the new caps. Thus the best control distance is $\sqrt{1-p}$ where $p$ is the smallest cap among the crossed cut and both new legs.

| Dimensions | Crossed numerator | Occupied numerator | Virtual numerator | $p$ | ATG cap $q$ |
|---|---:|---:|---:|---:|---:|
| $23\times27$ real | 568 | 568 | 582 | $568/621$ | 0.902836 |
| $33\times35$ complex | 925 | 925 | 931 | $925/1155$ | 0.798181 |

Both strict comparisons follow from $70/99<h$ and $(2s)^{99}t^{70}<p^{99}$. The corresponding relative distance bounds are approximately 0.312 versus 0.292 and 0.449 versus 0.446, respectively. The latter gap is small. These are identities chosen to distinguish formulas. Real Coulomb examples in [the shell construction](REALIZATION.md) can be resized by changing the multiplicities. A single free scalar could absorb an identity correction.

## Two earlier examples revisited

| Projected dimensions and wires | ATG distance | Real subspace distance | Complex rank distance |
|---|---:|---:|---:|
| $15\times26$, $(5,3,5)$ | 0.03516 | 0.29957 | 0.44434 |
| $18\times18$, $(6,3,3)$ | 0.21873 | 0.40825 | 0.50918 |

These entries are the relative lower bounds for the identity. More generally, each smaller squared-cosine cap dominates the ATG angle bound for every target with the same witness. Thus the old 15 by 26 example separates ATG from the original list, and the new list reverses that comparison.

Run from the repository root with Python 3 and assertions enabled.

~~~sh
python -B saddles/response/profile_bound.py
~~~

The result concerns one network family with equal wire sizes across the two orientations. It gives no lower bound on wall time or on the number of iterative responses for a molecule.
