# Which orientation minimizes the number of internal displacement pairs?

29 December 2026 · Exact geometry and a finite rank check · [Standard-library certificate](geometry.py)

**For planar NH₃ the minimum is one pair. For symmetric X–CH₃–X⁻ it is two pairs.** In both cases the optimal intersection with the signed coordinate permutations is the proper rotation group $D_3$. The mirror group $C_{3v}$ has the same order and the same abstract multiplication table, yet requires twice as many pairs.

## Scope and cost

Put the central atom at the origin, the three identical hydrogen atoms at the vertices of an equilateral triangle centered there, and the two identical X atoms, when present, on opposite sides at equal distances along the plane normal. Masses agree within each family of identical atoms. Let $O_h$ denote the 48 signed permutation matrices, including reflections. The usable operations at a given orientation are exactly $G=D_{3h}\cap O_h$, acting on displacements by the spatial matrix and its induced permutation of atoms. This models a fixed cubic grid symmetry. A method retaining exact full molecular symmetry has a different usable group.

The task is recovery of the full real symmetric internal Hessian commuting with $G$. Work in mass-weighted coordinates after removing three translations and three rotations. A query may mix all internal coordinates in any real unit direction $v$. It costs one pair of gradients at displacements $\pm h M^{-1/2}v$. Counts are for the linear action $Hv$, exact for quadratic energies or in the derivative limit. At nonzero step, mixed directional differences need not reproduce a Cartesian finite-difference stencil. The counts exclude central gradients, repeat steps and validation calls. They do not imply that one observed negative Rayleigh quotient alone determines the saddle index.

## All possible intersections

Let $n$ be the normal line, $u_i$ the three radial H lines, and $w_i$ the in-plane lines perpendicular to $u_i$. Write $\mathcal L$ for the three coordinate lines and six face diagonals, and $\mathcal B$ for the four body diagonals. In the table, $r$ is a rotation by $120^\circ$ about $n$, $b_i$ a half-turn about $u_i$, $h_0$ reflection in the H plane and $s_i=b_i h_0$ a vertical reflection. Rows are mutually exclusive. A line means an unoriented direction.

| Intersection | Condition | NH₃ pairs | CH₃X₂ pairs |
|---|---|---:|---:|
| $D_3$ | $n\in\mathcal B$, some $u_i\in\mathcal L$ | **1** | **2** |
| $C_{3v}$ | $n\in\mathcal B$, some $w_i\in\mathcal L$ | 2 | 4 |
| $C_3$ | $n\in\mathcal B$, neither of the preceding alignments | 2 | 4 |
| $C_{2v}$ | $n\in\mathcal L$, some $u_i$ or $w_i$ in $\mathcal L$ | 3 | 5 |
| $\{1,h_0\}$ | $n\in\mathcal L$, no such in-plane alignment | 5 | 8 |
| $\{1,b_i\}$ | $n\notin\mathcal B\cup\mathcal L$, some $u_i\in\mathcal L$ | 3 | 6 |
| $\{1,s_i\}$ | $n\notin\mathcal B\cup\mathcal L$, some $w_i\in\mathcal L$ | 4 | 8 |
| $\{1\}$ | all remaining orientations | 6 | 12 |

**Proof of completeness.** A signed permutation of order three is a three-cycle with sign product $+1$. Its axis is a body diagonal, and both nonidentity rotations about each such line occur. A proper half-turn is either diagonal with two minus signs or a signed transposition with equal exchanged signs and a minus sign on the third coordinate. Its axis is therefore in $\mathcal L$, and every line in $\mathcal L$ occurs. Negating these nine half-turn matrices gives all nine plane reflections. Thus $b_i,h_0,s_i$ belong to the cube group precisely when $u_i,n,w_i$, respectively, belong to $\mathcal L$.

The two remaining candidate operations $r^{\pm1}h_0$ have trace $-2$, impossible for signed permutations of three coordinates. In particular a cyclic subgroup of order six cannot occur here. If $r$ is present, $h_0$ is absent. Conjugating one $b_i$ or $s_i$ by $r$ supplies all three of its type. Having both types would generate $h_0$. Without $r$, two distinct $b_i$ or two distinct $s_i$ would generate $r^{\pm1}$. Mixing different indices across types would generate the excluded $r^{\pm1}h_0$. At a single index any two of $b_i,s_i,h_0$ imply the third. This proves the table's group column and shows that $D_3$ and $C_{3v}$ are the only maximum-order possibilities. $C_{2v}$ is also maximal by inclusion.

All listed cases occur. For $C_{2v}$ take $n$ along $z$ and one H along $x$. A generic twist about $z$ retains only $h_0$. Fixing one $u_i$ or one $w_i$ along $x$ and choosing a generic normal perpendicular to it retains just $b_i$ or $s_i$, respectively. A generic rotation removes all nonidentity operations.

## Why the pair counts are sharp

Let $V$ be the internal space and $d=\dim V$, equal to 6 or 12. For a molecular operation $A$ fixing $f$ atoms, the internal trace is
$$
\chi(A)=(f-1-\det A)\operatorname{tr} A .
$$
The full Cartesian trace is $f\operatorname{tr} A$. Translations transform as ordinary vectors, rotations as axial vectors. Subtracting their traces gives the formula. For the possible operations it yields

| operation | $1$ | $r,r^{-1}$ | $b_i$ | $s_i$ | $h_0$ |
|---|---:|---:|---:|---:|---:|
| NH₃ | 6 | 0 | 0 | 2 | 4 |
| CH₃X₂ | 12 | 0 | 0 | 4 | 4 |

A group average projects orthogonally onto the fixed space. Its dimension $k=\sum_{A\in G}\chi(A)/|G|$ gives exactly the two count columns above. Each query orbit projects onto just one vector there. With fewer than $k$ queries some fixed unit vector $z$ is orthogonal to every queried direction. Adding $zz^T$ changes the Hessian without changing any answer. This argument also works for adaptive directions by following the original transcript. On a quadratic surface the pair of energies would not resolve this ambiguity either.

For the upper bound, a spanning union of query orbits suffices since $HAv=AHv$. Here are elementary constructions by group type.

- For subgroups of $C_{2v}$ all operations are commuting orthogonal involutions. Simultaneous sign eigenspaces can be isolated by signed group averages. Each has dimension at most $k$ because its dimension is a signed average of the nonnegative traces in the table. Mix the $j$th basis vector of each eigenspace into query $j$, using zero for an absent vector. Normalize each query.
- For $C_3$, split off the fixed space of $r$ by averaging. On the orthogonal complement $r^2+r+I=0$, so any nonzero vector and its rotated image span a plane. Taking invariant orthogonal complements repeatedly gives $d/3$ such planes and $d/3$ fixed directions. Mix one fixed vector with a vector in each plane.
- For either order-six group write $b$ for one involution outside $C_3$. On the $r$-fixed subspace, $b$ splits the $d/3$ dimensions into plus and minus spaces of dimensions $(d/3\pm\chi(b))/2$, since $b,rb,r^2b$ have equal trace. On the remaining space $J=(r-r^2)/\sqrt3$ satisfies $J^2=-I$ and $bJ=-Jb$. Thus $J$ identifies the plus and minus spaces there, each of dimension $d/3$. In one query combine one basis direction of each sign from the fixed block with $p_{2j-1}+Jp_{2j}$ from the remaining block, where the $p_i$ form a basis of its plus space. Use zeros when indices run out. Averaging over $C_3$, splitting signs with $(I\pm b)/2$ and applying $J$ recover all the constituents and their partners. This uses $\max((d/3+\chi(b))/2,\lceil d/6\rceil)=k$ queries.

## How many optimal orientations?

Take $n=(1,1,1)$. For $D_3$, the only possible in-plane H lines are the three face diagonals perpendicular to $n$. Choose one vertex along $(1,-1,0)$ and cycle coordinates for the other two. The opposite triangle is the only other possibility. The half-turns are negatives of coordinate transpositions and exchange the two axial sites. For $C_{3v}$ the corresponding radial directions instead start at $(2,-1,-1)$, with ordinary coordinate transpositions fixing both axial sites. A generic twist, for example starting at $(3,-2,-1)$, leaves $C_3$.

There are four possible normal lines and two unlabelled triangles for each optimal normal, at fixed radii. Orbit–stabilizer gives $48/6=8$ images under $O_h$, so these exhaust a **single optimal family** modulo the full cube group. Restricting equivalence to proper cube rotations splits them into two orbits of four, since all six stabilizers are proper. Inversion interchanges the opposite triangles. For comparison the $C_{3v}$ family stays a single orbit of eight under proper cube rotations because its proper stabilizer has order three.

## Finite certificate

Run the following with Python 3.12 from this directory, with assertions enabled.

~~~sh
python -B geometry.py
~~~

The script enumerates the 48 matrices and the atom permutations for three rational representatives. It builds internal Cartesian directions exactly from the mass constraints in [check.py](check.py), then checks the rational ranks of their group orbits. Positive rescaling to unit mass norm leaves these ranks unchanged. The synthetic coordinates and integer masses are for linear algebra only. The run gave 9 proper half-turns, 8 order-three rotations and the following ranks.

| Intersection | NH₃ directions / rank | CH₃X₂ directions / rank | Full / proper triangle orbit |
|---|---:|---:|---:|
| $D_3$ | 1 / 6 | 2 / 12 | 8 / 4 |
| $C_{3v}$ | 2 / 6 | 4 / 12 | 8 / 8 |
| $C_3$ | 2 / 6 | 4 / 12 | — |

The enumeration witnesses attainability at these representatives. The geometric argument above supplies the bound for every orientation, independent of the radii and the positive masses respecting the symmetries.

Text licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The script is available under either the project MIT license or CC BY 4.0.
