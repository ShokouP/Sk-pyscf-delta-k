# Exactly 39 force-constant coordinates for two methyl isotope pairs

29 December 2026 · [Complete dimension proof and counterexamples](audit/isotope_storage.md) · [Why the grid matters](PACKING.md) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

At a given geometry a change of nuclear mass changes which displacements are classified as rotations. How many force constants must be retained to recover the complete internal vibration matrices for **both** CH₃ and CD₃?

For one methyl halide and one axial six-atom substitution structure the answer is **15 + 24 = 39 real coordinates**. The geometry, masses, atom order and decoding convention are side information. This count assumes the two Cartesian force matrices can vary independently. It is a lower bound for continuous encodings with arbitrary decoding, attained by a linear encoding. The question concerns the two entire bilinear forms at each structure. It does not ask for only the eigenvalues or one kinetic isotope effect.

| Information required | CH₃X | Y–CH₃–X⁻ | Pair |
|---|---:|---:|---:|
| Upper triangles with no constraints imposed | 120 | 171 | 291 |
| Upper triangles after removing three translations | 78 | 120 | 198 |
| All translation-free, C₃ᵥ-invariant force constants | 17 | 26 | 43 |
| Internal forms for one uniform methyl mass | 12 | 20 | 32 |
| Internal forms for both uniform methyl masses | **15** | **24** | **39** |
| Both and a third distinct transverse constraint from a terminal isotope | 16 | 25 | 41 |
| Both and one singly deuterated assignment | 17 | 26 | 43 |

The relevant comparison is 43 versus 39. Most of the reduction in the table already follows from translation and the point group. In a calculation with six rigorously vanishing rigid columns the answer would be **32 for all masses**. A finite integration grid may retain rotational curvature. The 39-coordinate result does not assume that curvature vanishes.

## Geometry and proof in brief

Use $N=5$ or $6$ atoms. The three H sites form an equilateral triangle of positive radius perpendicular to the threefold axis. The other atoms lie at distinct points on the axis. They need not be symmetric about the H plane. The same real symmetric Cartesian matrix annihilates translations and commutes with the six operations of $C_{3v}$. The only mass change replaces all three equal methyl masses $h$ by $d\ne h$, with every mass positive.

Modulo translations the displacement space has $a=N-2$ copies of the trivial representation, one reflection-sign copy and $m=N-1$ copies of the two-dimensional representation. Its invariant symmetric forms therefore have blocks $A$, $\alpha$ and $C\otimes I_2$, with $A$ and $C$ symmetric of sizes $a$ and $m$. For each mass assignment remove rotations by mass orthogonality. This keeps $A$, drops $\alpha$, and restricts $C$ to one hyperplane in the multiplicity space. The two hyperplanes have linearly independent normals $u,v$ given by the [transverse angular momentum constraints](audit/isotope_storage.md#2-translation-quotient-and-angular-constraints).

The only quadratic form on this multiplicity space that vanishes on **both** hyperplanes is a scalar multiple of $(u^\top x)(v^\top x)$. In coordinates beginning with these two linear functionals, every monomial except their product survives one restriction. Polarization gives the statement for bilinear forms. Thus the joint restrictions lose exactly two scalar coordinates from the invariant form, one from $\alpha$ and one from $C$. The linear dimension is

$$
\frac{a(a+1)}2+\frac{m(m+1)}2-1 .
$$

On a complement of the kernel, the target map is injective. The antipodal theorem on a small sphere in that complement also rules out a continuous encoder of smaller dimension, including on an open family of stable or index-one forms. See [the proof](audit/isotope_storage.md#3-the-exact-kernel-and-the-storage-bound) and [Borsuk (1933)](https://doi.org/10.4064/fm-20-1-177-190). A dimension statement for real coordinates gives no optimal bit count under approximation.

## A stable choice of the omitted entry

Normalize the two normals and choose their signs so $c=u^\top v\ge0$. Let $w=(u+v)/\|u+v\|$ and $z=(u-v)/\|u-v\|$. The unit vectors $w,z$ are orthogonal. A representative of the missing direction is

$$
L=\frac{uv^\top+vu^\top}{1+c}
=ww^\top-\tau zz^\top,\qquad \tau=\frac{1-c}{1+c}.
$$

In an orthonormal basis beginning with $w$, store the upper triangle of

$$
C'=C-(w^\top Cw)L
$$

apart from its first diagonal entry, which is now zero. Either isotope restriction is unchanged. Implementation can use the first expression for $L$, with denominator at least one, so no division by $\|u-v\|$ is needed. The axial block is omitted and the $A$ triangle is stored unchanged.

The exact norm of the linear operation $C\mapsto C'$ in Frobenius norm is $\sqrt{1+\tau^2}\le\sqrt2$. Indeed the orthonormal matrix directions $ww^\top,zz^\top$ have coefficient pair $(s,t)$ mapped to $(0,t+\tau s)$. All other Frobenius directions are unchanged. Choosing $(s,t)$ proportional to $(\tau,1)$ attains the norm. This bound is for encoding from the original invariant matrix. It gives no conditioning claim about deriving an original matrix from two noisy restricted spectra.

## Where the saving ends

An extra terminal mass normally exposes the missing transverse entry. One singly deuterated methyl group exposes **both** missing entries. Reusing the reduced 39-coordinate record in such a calculation has no general justification. The [explicit witnesses](audit/isotope_storage.md#5-one-singly-deuterated-assignment-suffices) use two axial atoms to balance the translation and transverse torque of a displacement. They also show why checking only one extra spectrum can miss an omitted matrix direction.

This is a representation and projection result. It is independent of assumptions on tensor-network arithmetic or on electronic SCF speed. [Seko and Togo (2024), Eqs. (3) and (11)](https://arxiv.org/pdf/2403.03588#page=2) give a related projection-based construction of independent crystal force constants. The present calculation asks for the joint restrictions under two specific mass metrics of a fixed molecule. No priority claim is made.

## 中文要点

固定几何、原子顺序、质量和读取规则后，五原子反应物与六原子取代鞍点的去平移对称力常数本来需要 43 个实数。若只要求准确恢复 CH₃ 和 CD₃ 的四套内部振动矩阵，最低需 39 个。若再要求一种单氘代，恢复到 43 个。这里的下界针对连续编码和完整内部矩阵，不能用于一个速率比或有限精度字节数。
