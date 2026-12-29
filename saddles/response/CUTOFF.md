# A dimension cutoff for the two-orientation tensor test

29 December 2026 · [Target and the 13 elementary tests](NETWORK.md) · [Integer checks](cutoff.py) · [Molecular scan](results/atg0.json) · [License](../LICENSE.md)

**Scope update.** The cutoff 15 below refers to the original controls. Adding a [joint rank test](SUPPORT.md) shifts the [first possible smaller dimension to 33](PROFILE.md). The 15 by 26 example remains a separation from the first 13 tests alone.

**Result.** For the two-orientation architecture defined below, the square ATG correlation bound cannot improve the specified elementary distance bound when either projected leg dimension is at most **14**. The comparison holds for every real target and every positive integer wire size in this family. A projected 15 by 26 example separates these particular bounds. Whether the extra exclusion is valid for actual networks depends on the cited arithmetic tensor geometry assumptions. The small-dimension comparison between the two numerical formulas requires no such assumption.

This is a threshold for the smaller of two dimensions, allowing the other dimension to vary. It does not say that every pair of dimensions at or above 15 admits a separation. Nor is this a lower bound on runtime or on the number of SCF iterations.

## The formaldehyde test

The molecule has eight occupied and thirty virtual spatial orbitals in def2-SVP. The projections in [the response network test](NETWORK.md) have $(m,n)=(8,30)$ with a fixed inverse gap and $(8,15)$ after removing arbitrary occupied-space damping. Each solve uses the level 0 grid. At a required uniform residual fraction of 0.01 the counts are

| Functional | Free term | Layouts | ATG formula excludes | Elementary tests exclude | Additional ATG exclusions |
|---|---|---:|---:|---:|---:|
| PBE0 | fixed | 1920 | 1 | 877 | 0 |
| M06-2X | fixed | 1920 | 38 | 924 | 0 |
| TPSSh | fixed | 1920 | 0 | 838 | 0 |
| PBE0 | damping | 960 | 0 | 400 | 0 |
| M06-2X | damping | 960 | 0 | 412 | 0 |
| TPSSh | damping | 960 | 0 | 400 | 0 |

The 8,640 entries count layout, functional and projection combinations. Each is a test of bounds using the computed electronic matrix. We did not fit 8,640 networks or carry out that many molecular simulations. The same zero incremental count occurred at residual thresholds 0, 0.001, 0.025, 0.05 and 0.1. The proof explains the absence of additional exclusions beyond the sampled menu.

## Statement and proof

Fix two positive integer output dimensions $m,n\ge2$ and $s,x,y\ge1$. Each tensor is the sum of a term of the form

$$
 \sum_{\alpha,\beta=1}^s\sum_{p=1}^x\sum_{r=1}^y
 U_{i\alpha p}V_{j\beta p}W_{a\alpha r}Z_{b\beta r}
$$

and an independent term with $a,b$ interchanged. Thus both terms have the same wire sizes. Indices $i,j$ have size $m$ and $a,b$ have size $n$. Allow arbitrary cancellations. Let

$$
 t=\frac{xy}{mn},\qquad h=\frac{1}{\sqrt2},\qquad q=2s\,t^h .
$$

The [conditional correlation estimate](NETWORK.md#from-a-residual-to-a-tensor-constraint) caps the squared cosine with any orthogonal product witness by $\min(1,q)$. In this notation the witness entries are $O_{ij}P_{ab}$ for orthogonal $O,P$. It has norm $\sqrt{mn}$. A cap $q'\le q$ supplied by a rank relaxation implies at least as strong a distance lower bound. In detail, let the target have absolute cosine $c$ with that witness. A nonzero tensor having squared witness cosine at most $q'<1$ is at distance at least

$$
 \|Z_{\rm target}\|_F
 \left[c\sqrt{1-q'}-\sqrt{q'(1-c^2)}\right]_+
$$

from the target, by the angle triangle inequality and minimization over its norm. Zero satisfies the same distance inequality. Therefore the **minimum** distance over that rank relaxation, computed by singular value tails, is no smaller than the displayed bound. All comparisons use the same positive denominator in the conversion to a residual lower bound.

Three types of elementary relaxations suffice.

1. In the $(i,a)$ versus $(j,b)$ flattening the rank is at most $(1+s^2)xy$. An orthogonal product is an orthogonal matrix in this flattening. By the nuclear norm inequality the squared cosine for the entire rank relaxation is at most $(1+s^2)t$.
2. The same cut for the opposite term has cap at most $\min(n s x,m s y)$ by isolating a single vertex. Adding the direct term gives another squared cosine bound $t+\min(sx/m,sy/n)$.
3. Fixing $i,j$ leaves a matrix of rank at most $2y\min(s,x)\le 2xy$. For any set of matrices $X_{ij}$ with that rank bound,

$$
 \left|\sum_{ij}O_{ij}\langle P,X_{ij}\rangle\right|
 \le \sqrt{2xy}\sum_{ij}|O_{ij}|\|X_{ij}\|_F
 \le \sqrt{2xym}\,\|X\|_F .
$$

This gives the squared cosine bound $2mt$. Fixing $a,b$ instead gives $2nt$. No change of coordinates in the slice tests is needed. The caps implemented by the elementary tests are at least as restrictive as these relaxations.

For a strict additional exclusion it is thus necessary that

$$
 2st^h < \min\left(1,(1+s^2)t,\ t+\min(sx/m,sy/n),\ 2mt,\ 2nt\right). \tag{1}
$$

Assume without loss of generality $m\le n$. Since $t<(2s)^{-\sqrt2}$, (1) implies

$$
 1+s^2>(2s)^{\sqrt2},\qquad m>s(2s)^{\sqrt2-1}.
$$

The first inequality fails for $s=1,2,3,4$ by $(1+s^2)^5<(2s)^7$. The second requires $m\ge13$ for $s=5$ and $m>14$ for $s\ge6$, using $\sqrt2>7/5$. It remains to treat $s=5$ with $13\le m\le14$.

Here $3/80<t<1/25$. The upper limit follows from $10^7>25^5$. For the lower limit, (1) requires $t^{1-h}>5/13$, whereas $(3/80)^{7/24}<5/13$ and $1-h>7/24$. Thus $q>10(3/80)^{17/24}>73/75$. If $x\le2$ then $sx/m\le10/13$. Otherwise $sx/m\ge15/14$ and $(sx/m)(sy/n)=25t<1$ gives $sy/n<14/15$. In both cases

$$
 t+\min(sx/m,sy/n)<1/25+14/15=73/75.
$$

This contradicts (1). All strict fractional-power comparisons above are reduced to integer products in [cutoff.py](cutoff.py).

## A separating example with smaller dimension 15

Take $m=15,n=26$ and $(s,x,y)=(5,3,5)$. For an identity target the two rank caps add up to $15+375=390=mn$ on both crossed cuts. The other paired flattening has target rank one. Both single-leg and fixed-pair slice caps cover the identity ranks. All mixed slices have rank at most one. Thus each of the 13 control distances vanishes. Yet $q=10/26^{1/\sqrt2}<1$ since $26^{707}>10^{1000}$ and $707/1000<1/\sqrt2$.

For example, in (1) of the [one-step test](NETWORK.md), take $A=I/2$ and $P_0=I$. Then the target correction is $I$, and (3) of that test gives a conditional residual fraction at least $\sqrt{1-q}/2\approx0.01758$. A scalar retuning of the gap inverse would remove this particular example.

The separate damping comparison can also exhibit a separation in the projected tests. Use 52 virtual and 15 occupied coordinates and set

$$
 W=A^{-1}=\begin{pmatrix}I& I/2\\I/2&I\end{pmatrix}
$$

with blocks of size 390. This is positive definite. Project the output onto the first 26 virtual coordinates and the input onto the last 26. This kills every $I_v\otimes D_o$ term. The target becomes $I/2$ and the denominator in (2) of the response test is $\sqrt{5\cdot390/4}$. The conditional residual lower bound is $\sqrt{(1-q)/5}$ with zero elementary distance on that projection.

These are constructed positive electronic operators. A [separate existence proof](REALIZATION.md) now gives finite-basis Coulomb realizations. The constructed basis is deliberately artificial. Stronger rank tests, different projections, several wire menus or other compression models may change the comparison. More importantly, the target is a guarantee over **all** one-electron perturbations. No extra exclusion for a measured vibrational frequency follows from these examples.

## Reproduce

From a source checkout with [the same CPU setup](README.md), run

~~~sh
python -B saddles/response/cutoff.py
python -B saddles/response/atg_orbital.py --save new-network-scan.json
python -B saddles/response/cutoff.py --data new-network-scan.json
~~~

The first command uses the standard library and the saved numerical scan. The second recomputes the three electronic operators and compares their actions with native PySCF. The third checks the resulting finite scan. The dimension proof is independent of all measured molecular values.
