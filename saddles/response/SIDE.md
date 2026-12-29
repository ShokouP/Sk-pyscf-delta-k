# Accounting for the earlier side-bond test

29 December 2026 · [Original fragment argument, item 7](../../NETWORK.md#3-comparison-against-seven-specified-tests) · [Rank profiles](PROFILE.md) · [Select the cuts](side.py) · [Rational certificate](side_bound.py) · [License](../LICENSE.md)

The threshold 33 in the preceding analysis applies to the 13 original tests plus both rank profiles. The earlier fragment study also gave a method for eliminating one whole side bond. Adding its nested linear construction moves the first possible smaller dimension to **143**. This is a result about a specified list of Frobenius distance formulas. There is a [separate, stronger comparison in operator norm](BICUT.md) for two small examples. Neither the number 143 nor the ATG cost is a bound on computational time.

## Choosing the nested blocks

Write $m,n$ for the two projected leg dimensions and $(s,x,y)$ for the equal wire sizes of the two orientations. In the first term choose an increasing family of occupied subspaces and a decreasing family of virtual subspaces, of dimensions

$$
p_i=[m-(s-i)x]_+,\qquad q_i=[n-iy]_+,\qquad 0\le i\le s .
$$

The occupied vectors kill the last $s-i$ side labels at one endpoint, costing at most $(s-i)x$ linear conditions. The virtual vectors kill the other $i$ labels at the other endpoint. The resulting kernels are nested. When dimensions exceed the stated counts one can take nested subspaces of precisely these sizes by extending orthonormal bases. The term therefore vanishes on these product subspaces of its two output legs.

Absorb the two orthogonal factors of any product witness into the output maps, reducing the witness to the identity. Use a strictly increasing subsequence of cuts. For a cut $i$ following $j$, take the orthogonal increment of the occupied subspace and the whole virtual subspace at $i$. Put $p_j=0$ at the start. Take the same block on the input legs. On it the first term vanishes. In the opposite crossed flattening the second term has rank at most $xy$, and the identity remains an identity. The squared error to the identity on this block is at least

$$
[(p_i-p_j)q_i-xy]_+ .
$$

The block errors add in squares since the occupied increments are orthogonal. This applies also to every scalar multiple of the candidate. If $D$ is the sum of these deficits, the squared cosine is at most $1-D/(mn)$ by minimizing over the scalar. Interchange the two leg types for the other direction. Do not add their bounds.

The dynamic program in [side.py](side.py) maximizes the sum along this chain. A simpler expression suffices. First drop all cuts with zero side length. Use the entire remaining chain with either endpoint optionally deleted, or return the empty score zero. Take the largest of these **signed** sums, charging $xy$ for every retained rectangle. To prove this, any nonpositive increment can be removed without hurting the next score. Conversely, inserting a missing interior label $i$ between selected labels $j,k$ changes the signed score by

$$
(p_i-p_j)(q_i-q_k)-xy\ge0.
$$

An absent neighbor has corresponding length zero. For interior labels of the full available chain the differences are at least $x,y$ even then. Thus all such labels can be included. The first and last available labels may have shorter increments. This proves the four-choice formula, also for chains of length zero, one or two.

| Dimensions | Wires | Squared deficit $D$ | Squared cosine cap |
|---|---|---:|---:|
| 15 by 26 | 5, 3, 5 | 102 | 48/65 |
| 18 by 18 | 6, 3, 3 | 90 | 13/18 |
| 23 by 27 | 6, 4, 4 | 201 | 140/207 |
| 33 by 35 | 6, 5, 5 | 465 | 46/77 |

For example at 18 by 18 use cuts 2 and 4. Their areas are 72 and 36. Each pays rank 9. The resulting distance from the normalized identity to the network is at least $\sqrt{90/324}$. This is stronger than the joint rank estimate at those dimensions.

## A finite proof with unrestricted larger leg

Use [the earlier proof](PROFILE.md) through smaller dimension 32. Take $33\le m\le142$, $n\ge m$, $z=y/n$, $t=xz/m$ and $h=1/\sqrt2$. An improvement requires $2s t^h<1$ and $s\ge5$. The same necessary inequalities with $\sqrt2>7/5$ leave only

$$
 s^5(2s)^2<m^5,\qquad (sm+x)^5>(2s)^7x^5.
$$

For each of these triples $(m,s,x)$ compare affine upper bounds on **$m$ times** the strongest squared-cosine cap, throughout $0\le z\le m/x$. It suffices to use the following lines.

1. Clipping gives $m$. The crossed rank gives $xz+\min(m,sx)\min(1,sz)$, the minimum of two affine functions.
2. The complex rank test gives $\sum_{i=0}^{m-1}\min(1,zr_i)$. Take each prefix of the descending rank list as saturated, grouping identical ranks as in [the rank calculation](PROFILE.md).
3. For any increasing sequence of cuts ending in $p_k>0$, replace $q_i/n$ by $1-iz$, which can only decrease the deficit. The resulting affine bound is
   $$m-p_k+z\sum_i\big[x+i(p_i-p_j)\big].$$
   For the proof we use prefixes starting at the first or the second positive $p_i$. Even a weak choice here gives a valid upper bound for the best test.

For a line $b+az$ and a rational point $z=u/v$ compare the nonnegative quantities using only integers,

$$
 (bv+au)^{140}\le(2s)^{140}(mv)^{41}(xu)^{99}.
$$

It implies $b+az\le 2sm t^{99/140}\le2sm t^h$. Convexity of the difference extends this inequality from two endpoints to the interval between them. The [certificate](side_bound.py) checks an unbroken cover from 0 to $m/x$ and membership of every line in the list. No assumption on the correctness of its search for a short cover is necessary. It verified 22,730 triples and 214,732 rational intervals. No discretization or upper cutoff for $n$ or $y$ occurs.

## First possible smaller dimension

Take the normalized identity with $(m,n,s,x,y)=(143,155,21,9,9)$. All 13 original distances vanish. Both linear rank lists are dominated by their complex counterparts. The complex rank numerators are 17,603 and 18,328. The nested side deficit is 4,561, giving numerator 17,604. The best cap among these tests is therefore $17603/22165$. It exceeds $42(81/22165)^{1/\sqrt2}$ by about 0.0000331. The script proves strictness by replacing the exponent by the smaller rational $239/338$ and clearing powers. The corresponding ATG and comparison distance bounds are approximately 0.453710 and 0.453674. The interpretation of the former as a network exclusion requires [the original spectral assumptions](NETWORK.md#from-a-residual-to-a-tensor-constraint).

This small difference illustrates the sensitivity of the comparison to the control list. A different argument can dominate the ATG formula on this example. In particular, a single singular slice can already forbid a small uniform operator residual for an identity target. No exact distance to this network class has been calculated here.

~~~sh
python -B saddles/response/profile_bound.py
python -B saddles/response/side.py
python -B saddles/response/side_bound.py
~~~
