# A neutral block from a molecular orbital space

[Program](experiments/neutral_block.py) · [β-carotene data](experiments/observations/block-beta.json) · [Small direct check](experiments/observations/block-water.json) · [General spectral bound](NETWORK.md)

For two equally oriented, translated copies, allow the fit **all** free terms $A\otimes I+I\otimes B$. Can a small sum of oppositely connected networks still fail to capture the remainder? The following conditional exclusion uses a neutral block on which every such free term vanishes. There is no SCF calculation in this test. The orbitals are combinations of the full orthonormalized monomer space. They need not occupy different sides of the Fermi level or represent energy eigenstates.

## The model and the bounds

Use the definitions and units from [section 4](NETWORK.md). Let $\mathcal D M=M-\operatorname{tr}(M)I/n$ and $H_c=(\mathcal D\otimes\mathcal D)H$ in the two intra-fragment pairs. Subtracting this orthogonal projection leaves exactly the free one-body space. The objective is $\|H-F-Z\|_F/\|H_c\|_F$ with $F$ free, $Z$ paid. The paid part consists of the two independent networks of [section 3](NETWORK.md) with dimensions $s=2k,t=k$, on the full $n$-dimensional physical legs.

Choose the x axis along the largest eigenvector of the monomer position covariance and use the other two principal directions as y and z. Denote by $X_i$ the traceless matrix of coordinate $i$ and by $Q_i$ the traceless matrix of the corresponding quadratic below, both in the Löwdin basis.

$$
 (Q_x,Q_y,Q_z)\ \longleftarrow\ (x^2-(y^2+z^2)/2,\,-xy,\,-xz).
$$

The polynomial through degree three in the Coulomb expansion, scaled by $R^3$ and projected off the free space, is

$$
 K=-2X_x\otimes X_x+X_y\otimes X_y+X_z\otimes X_z+
 \frac3R\sum_{i=x,y,z}(X_i\otimes Q_i-Q_i\otimes X_i).
$$

This follows by expanding $(3u^2-|D|^2)/2$ and $(5u^3-3u|D|^2)/2$ and dropping pure one-fragment terms. Grouping the terms by left factor takes at most six products. Write $E\ge\|R^3H_c-K\|_F$. The constructive relative error is bounded by $E/(\|K\|_F-E)$ if the denominator is positive.

For $r=k^2\le n/2$, take the eigenvectors of $X_x$ in descending order. Let $U$ and $V$ be the columnwise sums and differences of the top $r$ and bottom $r$ vectors, both lists in descending order, each combination divided by $\sqrt2$. Then $U^\top V=0$ and both frames are isometries. Every product from opposite frames integrates to zero. Use the same frames for both fragments. Define $P$ by taking the cross block $U^\top M V$ on each pair. It annihilates $F$. In particular, applying $P$ to $Z$ changes only the local vertex maps, leaving the bond dimensions unchanged.

Write $h=|\langle PK,I_r\otimes I_r\rangle|/r$, $l=\|PK\|_F$ and $q=\min(1,4k^{1-\sqrt2})$. Under the [spectral hypotheses and the price-gap lemma](NETWORK.md), the distance from $PK$ to any line of $PZ$ is at least

$$
 L=\left[h\sqrt{1-q}-\sqrt{l^2-h^2}\sqrt q\right]_+ .
$$

Indeed, the maximum absolute cosine of $PZ$ to the normalized identity is at most $\sqrt q$. Use the triangle inequality for angles between lines, also covering $PZ=0$ by $\|PK\|_F\ge L$. Reversing the frames independently on each fragment gives four orthogonal blocks. In every block $K$ has the same trace and norm by separate pair symmetry. The candidate need not have these symmetries. Summing squared lower bounds and subtracting the remainder gives

$$
 \|H-F-Z\|_F \ \ge\ [2L-E]_+/R^3,\qquad
 \frac{\|H-F-Z\|_F}{\|H_c\|_F}\ \ge\ \frac{[2L-E]_+}{\|K\|_F+E}.
$$

The symmetric remainder itself has equal norms on the four blocks, at most $E/2$ each. Thus on a single selected block one may use denominator $2l+E$ for the second inequality and upper bound $E/(2l-E)$ for the cubic approximation when $2l>E$. The six-by-six Gram matrices of the moment arrays and their cross blocks suffice to evaluate both norms. For coefficient matrix $C$ and Gram matrix $G$, the squared norm is $\langle CGC^\top,G\rangle_F$.

## A finite-distance remainder

Write $m_j=\mathbb E|X|^j$ for a single point of the centered mean orbital density $\rho$, $M_j=\mathbb E|X-Y|^j$ for two independent points, $C_0$ for the one-body covariance, and $T$ for mean kinetic energy. Obtain $B_j(a)\ge\mathbb E[|X|^j{\bf1}_{|X|>a}]$ by the [same-center formula](NEUTRAL.md) using AO matrix $S^{-1}/n$. Then $m_j\le a^{j-4}m_4+B_j(a)$ for $j=6,8$. For $M_8$ use the lesser of
$$
 (2a)^4 M_4+512 B_8(a),\quad
 2m_8+(8m_2+48\|C_0\|_{\rm op})m_6+70m_4^2+112m_4\sqrt{m_6m_2}.
$$

For the first estimate split at $|X-Y|=2a$ and assign each outer pair to the larger radius. For the second expand $(|X|^2+|Y|^2-2X\cdot Y)^4$. The constant power in $X\cdot Y$ contributes $2m_8+8m_6m_2+6m_4^2$. The linear and cubic powers are bounded in absolute value by $48m_5m_3$ and $64m_5m_3$ after using centering. The quadratic power contributes at most $48m_6\|C_0\|_{\rm op}+48m_4^2$ by conditioning first on one point. The fourth power contributes at most $16m_4^2$. Use $m_5m_3\le m_4\sqrt{m_6m_2}$.

For any $0\le 2a<R$, a valid bound is
$$
 E=\frac nR \sqrt{\frac{M_8}{(R-2a)^2}+4096\,T B_8(a)} .
$$
By the [global Legendre bound](NEUTRAL.md), the cubic kernel error is at most $(|X-Y|/R)^4/|Re-X+Y|$. Apply Bessel's inequality as in [section 4](NETWORK.md). On the inner region use $|Re-X+Y|\ge R-2a$. On the outer region assign the larger radius $|X|$ or $|Y|$ as above. For fixed $X$, Hardy's inequality gives $\int\rho(y)|Re-X+y|^{-2}dy\le8T$. The factor is $2\cdot 2^8\cdot 8=4096$. Centering the pairs is an orthogonal projection, so the same error estimate applies. Different finite grids of radii change tightness only.

## What was measured

~~~bash
python examples/public_inputs.py inputs beta-carotene --validate
python experiments/neutral_block.py examples/water.xyz --threads 1 --basis def2-svp --k 3 --dense-check --distances 8 12 18 24 40 80 --out runs/block-water.json
python experiments/neutral_block.py inputs/beta-carotene.xyz --basis cc-pvqz --threads 4 --k 44 42 40 --out runs/block-beta.json
~~~

We used a single [PubChem CID 5280489](https://pubchem.ncbi.nlm.nih.gov/compound/5280489) conformer, ID 005092E900000001. There are 3880 spatial basis functions per side. At 200 Å and $k=40$ the six-product upper bound is 5.43% on the centered table. The spectral lower bound for the two networks is 18.42%. At 100 Å this cubic bound leaves both objectives open. The code does not construct the large integral table. The [small water calculation](experiments/observations/block-water.json) uses independently evaluated direct integrals to check the error estimate, with no positive exclusion at that dimension. These bounds use floating-point values without directed rounding. The distance is deliberately long. No near-contact transfer, site energies, donor--acceptor rates or experimental states are inferred.

## Fifth-degree calculation

The [tiled calculation](experiments/fifth.md) extends the same projection, free one-body space and conditional network argument to a degree-five expansion. It reduces 34 candidate one-body monomials to 16 fields by exact rational row operations and uses a bound on the twelfth moment. The two networks still have side dimensions 80 and diagonal dimensions 40, with $r=1600$.

| Separation in angstrom | Upper error of at most 16 products | Conditional lower error for two networks | At 10% |
|---:|---:|---:|---|
| 70 | 11.16% | 4.75% | Neither decision follows |
| 75 | 7.63% | 8.68% | Product passes, networks unresolved |
| 80 | 5.45% | 11.57% | Product passes, networks excluded |
| 100 | 1.88% | 17.88% | Product passes, networks excluded |
| 200 | 0.097% | 24.42% | Product passes, networks excluded |

These are numerical evaluations of bounds with the same centered norm in the denominator. The 80 angstrom row is the first on this grid giving the 10% decision. It is not an exact threshold. The upper bound uses one-body moments and no ATG hypothesis. The lower bound uses the shared-label correlation input. The bounds decide feasibility, without ordering the costs of the methods.

[Large input results](experiments/observations/fifth-beta.json) · [Small direct integral check](experiments/observations/fifth-water.json) · [Reproduction commands](experiments/README.md)
