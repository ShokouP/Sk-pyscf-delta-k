# A tight set of displacements for isotope reuse

29 December 2026 · Method and finite-dimensional proof · [Implementation](transfer_ops.py) · [Mass changes and information bounds](math/isotopes.md)

A single set of Cartesian force constants can be shared by several isotope masses on the same Born–Oppenheimer surface. A projected spectrum cannot generally be reused that way. For the unbalanced fluoride substitution and its free chloromethane reactant, the same number of probes that gives the internal spectrum at one mass can cover **all translation-free directions**, including rotations. We give explicit weights that also make the group orbit a tight frame.

The query count is a specialization of [bundled irreducible derivatives, Bandi and Marianetti (2023), Section II](https://www.chrismarianetti.org/static/publications/prb_107_174302_2023_bandi.pdf#page=3). The interval construction below gives the actual directions, normalizations and a simple conditioning check for these molecular representations. It does not assert priority for tight frames or for combining irreducible responses.

## Setup and dimensions

Use the Cartesian Euclidean norm to define all unit probes. Let $K$ be a real symmetric Cartesian Hessian, suppose uniform translations are in its kernel, and let $P$ be the orthogonal projection onto their complement. Let the six signed permutations of the aligned $C_{3v}$ or $D_3$ act on Cartesian displacements via $T_g$, including the permutation of equivalent atoms. Assume the full electronic model is covariant under this action on the chosen branch and $K$ commutes with each $T_g$. No rotational zero modes are assumed.

For a noncollinear molecule with $N$ atoms put $n=3N-3$. Write the translation-free space as $a$ copies of the trivial row $A_1$, $b$ copies of the sign row $A_2$ and $m$ copies of the two-dimensional real representation $E$. One probe gives at most one independent multiplicity direction per scalar type and two for $E$. The table concerns full-vector, linear Hessian products.

| Molecule and group | $(a,b,m)$ | $n$ | Minimum $q$ | Loads before adding $E$ |
|---|---|---:|---:|---|
| Planar NH₃, $D_3$ | (1,2,3) | 9 | 2 | 2,1 |
| Symmetric X–CH₃–X⁻, $D_3$ | (2,3,5) | 15 | 3 | 2,2,1 |
| CH₃Cl, $C_{3v}$ | (3,1,4) | 12 | 3 | 1,2,1 |
| F–CH₃–Cl⁻ or vertically aligned F–CH₃–F⁻, $C_{3v}$ | (4,1,5) | 15 | 4 | 1,2,1,1 |

For the identity, the character is $n$. The threefold rotation has zero trace. For a nonidentity generator of order two fixing $f$ atoms the character is $(f-1)\operatorname{tr} O$ for its spatial action $O$, after subtracting translations. This gives $-1,-1,2,3$ down the table. Thus $a+b=m=n/3$ and $a-b$ equals that last character. The minimum $q=\max(a,b,\lceil m/2\rceil)$ follows from the multiplicity argument. If the orbit of the probes fails to span the space, the projector onto its orthogonal complement is a nonzero invariant symmetric perturbation that annihilates all probes. This lower bound allows deterministic adaptivity along a transcript of zeros. The same bound for the two $C_{3v}$ systems already holds for internal spectra because the totally symmetric multiplicity does not decrease on removing rotations.

## Filling the unused rows

Let $\rho=q/n$. In orthonormal, aligned real representation bases, start each probe with one unused vector from every scalar block present in its column, multiplied by $\sqrt\rho$. In the $D_3$ cases put the short $A_1$ block in the first $a$ columns. In the $C_{3v}$ cases put the single $A_2$ vector in the second column. This gives the integer loads $l_j$ shown in the table.

1. Partition $[0,2qm)$ into $m$ consecutive copy intervals of length $2q$.
2. Partition the same line into $q$ consecutive query intervals of lengths $n-ql_j$. These lengths sum to $qn-q(a+b)=2qm$.
3. An overlap of length $u>0$ between copy $i$ and query $j$ contributes coefficient $\sqrt{u/n}$ on that copy in probe $j$. Assign the first touched copy to row one of $E$ and the second to row two. This construction uses the same representation rows in each copy.

The following explicit lists of positive overlaps are ordered by query and then by copy. They show that every probe touches at most two copies, and each copy spanning a boundary uses different rows of $E$ on its two sides.

| Case | Overlap lengths in successive probes |
|---|---|
| $D_3$, $q=2$ | (4,1), (3,4) |
| $D_3$, $q=3$ | (6,3), (3,6), (6,6) |
| $C_{3v}$, $q=3$ | (6,3), (3,3), (3,6) |
| $C_{3v}$, $q=4$ | (8,3), (5,2), (6,5), (3,8) |

Each probe has squared norm $\rho l_j+(n-ql_j)/n=1$. Different probes have disjoint coordinates and hence are orthogonal. Each scalar multiplicity row has squared norm $\rho$. Each $E$ copy, after flattening the two representation rows and the $q$ probe indices, has squared norm $2q/n=2\rho$. Different copies occupy disjoint row–probe slots. Group averaging a symmetric block on $E$ takes the trace over its representation rows and multiplies by $I_2/2$. This follows by commuting first with the order-two generator and then with the threefold rotation. There are no cross terms between inequivalent types. For $X$ made of the probes this proves

$$
 X^TX=I_q,\qquad \sum_g T_gXX^TT_g^T=6\rho P.
$$

The orbit frame has a single nonzero singular value $\sqrt{6\rho}$. A larger condition number cannot improve this ratio of one. For $Y=KX$, recover the translation-free Hessian by

$$
 K=\frac{1}{6\rho}P\left(\sum_g T_g YX^T T_g^T\right)P.
$$

The code symmetrizes the result. For measurement error $N$ of Frobenius norm at most $\eta$ in $Y$, the induced Frobenius error is at most $\eta/\sqrt{\rho}$ under exact group covariance, by the norm of the frame inverse and $\|[T_gN]_g\|_F=\sqrt6\|N\|_F$. This constant is attained with isotropic error proportional to $X$. Any estimate applied to the same data cannot improve the worst-case constant, since the two true operators $\pm(\eta/\sqrt q)P$ can both give zero observations. The same example handles arbitrary adaptive unit queries restricted to the slice. These are statements about exact symmetry and an aggregate error ball.

## From products to measured gradients

A centered numerical product uses two gradients from fresh displacements $\pm h X_j$. The counts for the rate-ratio pair are therefore 6 plus 8 displaced gradients, compared with 30 plus 36 for independent Cartesian stencils. Center gradients are additional. The finite-step product need not agree exactly with applying a Cartesian stencil to the probe. The errors include finite-step truncation, incomplete electronic convergence and any departure from equivariance. [The numerical reanalysis](isotopes.py) uses a pseudoinverse of the entire orbit, separately from the tight-frame formula. Both implementations compare with matched Cartesian stencils and reproject for every isotope.
