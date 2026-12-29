# Two low-rank cuts force a missing product response

29 December 2026 · [One-step residual](NETWORK.md) · [Earlier rank tests, §3](../../NETWORK.md#3-comparison-against-seven-specified-tests) · [Joint slice test](SUPPORT.md) · [Coulomb examples](REALIZATION.md) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

**Result.** In real dimensions $15$ by $26$, let $T=M+N^\Gamma$ with $\operatorname{rank}M,\operatorname{rank}N\le15$. A unit product vector $z$ always exists with $z^\mathsf{T}Tz=0$. In particular $\inf_T\|I-T\|_2=1$. The best uniform one-step residual for each of the fixed-gap and occupied-damping shell examples is exactly $1/2$. These statements use neither side-wire dimensions nor the arithmetic tensor geometry assumptions. All factors may be arbitrarily large and cancel. This note gives a proof in exact arithmetic and reports no numerical experiment.

**Relation to prior work.** Product vectors subject to two subspace constraints have an established theory. Kiem, Kye and Lee, [Theorem 1, Eq. (4), and Theorem 3(ii)](https://arxiv.org/pdf/1107.1023v3#page=5), treat complex product vectors and partial conjugation. Kiem, Kye and Na, [Theorem 2.1](https://arxiv.org/pdf/1401.3181#page=6), give a multipartite criterion. Here the real parity argument allows a repeated first vector in simultaneous real constraints, including orthogonality of the second vectors. The consequences below concern residuals and approximation in the two-cut model.

## 1. A real parity test using only the two cuts

Write $T_{ia,jb}=M_{ia,jb}+N_{ib,ja}$ with $i,j$ of size $m$ and $a,b$ of size $n$. This defines $\Gamma$. The two matrices have respective rank caps $r_1,r_2$. Set $k=r_1+r_2$. Suppose integers $p,q$ obey

$$
0\le p<m,\qquad 0\le q<n,\qquad p+q=k,\qquad
\binom{k}{p}\ \text{odd}.
\tag{1}
$$

**Claim.** In every pair of real subspaces of dimensions $p+1,q+1$ there are unit vectors $x,y$ satisfying

$$
M(x\otimes y)=0,\qquad N^\mathsf{T}(x\otimes y)=0 .
\tag{2}
$$

Indeed choose spanning lists for the row space of $M$ and the column space of $N$, padding by zero as needed. Their orthogonality to $x\otimes y$ gives $k$ real bilinear equations. The parity lemma in Section 2 supplies a solution. In the diagonal slice

$$
T_x=(x^\mathsf{T}\otimes I)T(x\otimes I)
=(x^\mathsf{T}\otimes I)(M+N^\mathsf{T})(x\otimes I)
$$

the interchange of $i,j$ in the transposed term has no effect. Thus $T_x y=0$, which proves the stated product zero. The vector ordering here is occupied first. A simultaneous permutation of the coordinates gives virtual-first storage.

The condition is met at $k=30,p=14,q=16$. Modulo two, $(1+t)^{30}=(1+t^2)(1+t^4)(1+t^8)(1+t^{16})$. Successively restrict the second subspace to the orthogonal complement of the preceding $y$ vectors. One obtains $26-16=10$ orthonormal products $z_j=x_j\otimes y_j$, even though the first components need not be orthogonal. In general one can obtain at least $b=\max(m-p,n-q)$ products by choosing the better leg. The matrices $z_jz_j^\mathsf{T}$ are Frobenius orthonormal and perpendicular to $T$. Consequently

$$
\inf_{\lambda}\|I-\lambda T\|_F^2\ge b,\qquad
\frac{|\langle I,T\rangle_F|^2}{mn\|T\|_F^2}\le 1-\frac{b}{mn}
\quad(T\ne0).
\tag{3}
$$

Both the operator and cosine tests transfer to an orthogonal product witness by rotating the output legs. Such rotations preserve the two rank caps, as do independent product projections on the input and output. For the opposite cut the virtual input and output maps exchange roles. The squared deficit $10/390$ beats the conditional $1-10/26^{1/\sqrt2}$ for the identity witness, but falls short of [the structured $77/390$ deficit](SUPPORT.md#3-numerical-constants-by-dimension-counting). The operator result uses only one zero and is sharp because $T=0$ is allowed.

## 2. Why odd parity suffices

Here is the required multihomogeneous root count with its perturbation argument. Take groups of projective variables of dimensions $d_1,\ldots,d_s$. Let $D=\sum_j d_j$ equations each be bilinear in two distinct groups, say $a_i,b_i$ for equation $i$. Suppose the coefficient

$$
[t_1^{d_1}\cdots t_s^{d_s}]
\prod_{i=1}^D(t_{a_i}+t_{b_i})
\tag{4}
$$

is odd. Then **every** real coefficient system has a common real projective zero.

First use the product of two generic linear forms for each equation, with independent choices for every occurrence. Choose which factor vanishes in each equation. At a solution no group can have more than its projective dimension in vanishing factors, by general position. Hence each group has exactly that many, and no equation has both factors zero. Each admissible choice gives one distinct simple point. This counts (4) even over the complex numbers.

For completeness, singular complex systems are contained in the zero set of a nonzero polynomial in the coefficients. In an affine chart a singular solution gives a point and a projective left null vector of its Jacobian. Fix a nonempty support $S$ for that null vector. The point and multiplier together have $D+|S|-1$ parameters. For those fixed parameters the $D$ zero equations are independent linear conditions on the coefficients. The left-null equation imposes one further independent condition for every affine coordinate belonging to a group touched by $S$. Indeed the value and each allowed first derivative of a bilinear equation can be prescribed independently at the point. At least $|S|$ such coordinates are touched, since a nonzero coefficient in (4) assigns every equation to one participating group, with exactly $d_j$ assigned to group $j$.

Solve these independent linear conditions by choosing pivot columns. Over finitely many charts, supports and pivot choices the singular systems are rational images with at most $C-1$ parameters, where $C$ is the coefficient count. Each image satisfies a nonzero polynomial relation. Indeed after clearing a common denominator, the monomials of degree at most $j$ in the $C$ outputs span at most $O(j^{C-1})$ polynomials in the parameters, fewer than the number of monomials for large $j$. Multiply the relations over the charts. Join the split system to any real system off this polynomial zero set by a complex line. There are only finitely many exceptional parameters, and a path can avoid them after leaving the simple starting system. The number of complex solutions stays constant by the implicit function theorem and compactness of the projective product. Nonreal points occur in conjugate pairs. Oddness supplies a real point. Finally approximate arbitrary real coefficients by such systems and use compactness of the real projective product. This proves the parity assertion, including dependent equations.

## 3. Two orthogonal failures for the same first vector

Use two copies of (2), sharing $x$, and add the equation $y_1^\mathsf{T}y_2=0$. Choose the second vectors in subspaces of dimensions $q+1,q+2$ of the same space. The first vector now requires $2p+1$ dimensions. The relevant count is

$$
[u^{2p}v^qw^{q+1}]\,(u+v)^k(u+w)^k(v+w)
=\binom{k}{p}^2+\binom{k}{p+1}\binom{k}{p-1}.
\tag{5}
$$

If this is odd, Section 2 applies even though the coefficients of the two copies coincide. As long as the remaining first space has dimension at least $2p+1$, obtain two orthogonal products for each new first vector. Thereafter use (1) until the remaining dimension drops below $p+1$. Products from different stages are orthogonal by their first vectors.

| $(m,n)$ | $(r_1,r_2)$ | $(p,q)$ | First vectors with two failures | Further first vectors with one | Squared Frobenius deficit |
|---|---|---|---:|---:|---:|
| $(15,26)$ | $(15,15)$ | $(6,24)$ | 3 | 6 | 12 |
| $(18,18)$ | $(9,9)$ | $(2,16)$ | 14 | 2 | 30 |

In each row $k$ is even and $\binom{k}{p}$ is odd, by the binary factorization of $(1+t)^k$ modulo two. The neighboring coefficients vanish modulo two. This strengthens (3) to $b=12$ and $b=30$, respectively, using the two rank caps alone. These are sufficient deficits. No maximality is claimed.

## 4. Operator residuals and the sharp damping example

Let $W=A^{-1}$ and $\mathcal E=I-A(P_0+T)$ in the [gap-scaled solver](NETWORK.md#a-physical-target-and-an-important-restriction). For column-orthonormal product frames $L,R$ the identity $W-P_0-T=W\mathcal E$ yields

$$
\|Z-L^\mathsf{T}TR\|_2\le\|L^\mathsf{T}W\|_2\|\mathcal E\|_2,
\qquad Z=L^\mathsf{T}(W-P_0)R.
\tag{6}
$$

If $Z=\lambda I+E$, the product zero applied to the projected correction gives a numerator lower bound $(|\lambda|-\|E\|_2)_+$. The norm in the denominator is the **operator norm**. A single singular diagonal slice suffices for this argument. For instance [the joint slice rule](SUPPORT.md#1-a-dimension-only-rule) can supply such a slice when the network factors are known to exist. At $18$ by $18$ with $(s,x,y)=(6,3,3)$ one may simply kill a column of the first local $6$ by $3$ matrix by six real linear equations on $x$. The resulting slice rank is at most $3(2+3)=15<18$. Sections 1–3 require no such factorization.

**Fixed inverse gap.** For $W=2I$ on the full $15$ by $26$ space, $P_0=I$ and $L=R=I$, (6) gives $\|\mathcal E\|_2\ge1/2$. Taking $T=0$ attains it.

**Arbitrary occupied damping.** For the two virtual groups in [the Coulomb example](REALIZATION.md#4-separations-and-free-backgrounds) take $W=\operatorname{diag}(w_1 I,w_2 I)$ with $w_1>w_2>0$ and $P_0=I_v\otimes D_o$ in virtual-first order. The full correction has rank at most 15 in each term's own cut. Use virtual frames $\binom{cI}{sI}$ and $\binom{sI}{-cI}$ tensored with the occupied identity, where $c,s>0$, $c^2+s^2=1$. They kill $P_0$. The product zero and (6) give

$$
\|\mathcal E\|_2\ \ge\
\frac{(w_1-w_2)cs}{\sqrt{w_1^2c^2+w_2^2s^2}} .
$$

Choose $c^2=w_2/(w_1+w_2)$. The bound becomes $(w_1-w_2)/(w_1+w_2)$, attained by $T=0$ and $D_o=2w_1w_2I/(w_1+w_2)$. In particular $w_1=6,w_2=2$ gives the exact optimum $1/2$ with $c^2=1/4$ and $D_o=3I$. The equal-weight choice would give only $1/\sqrt5$.

**Two physical groups with a shared occupied direction.** There is also a proof using inputs confined to individual groups. Apply (2) on both group restrictions with the same $x$, one $y_j$ per group and no orthogonality equation. With projective dimensions $12,24,24$ the count in (4) is $\binom{30}{6}^2$, odd. Thus the two unit products have the same scalar damping $d=x^\mathsf{T}D_o x$ and zero correction quadratic forms. Their residuals are at least $|1-d/w_j|$ in norm. Balancing the two gives the same optimum. This last proof needs the cut caps only on the two separate group restrictions.

In a neighborhood $\|W-\operatorname{diag}(w_1I,w_2I)\|_2\le\eta$ the same product vectors imply $|w_j-d|\le\eta+(w_j+\eta)\|\mathcal E\|_2$. Hence

$$
\|\mathcal E\|_2\ge\frac{(w_1-w_2-2\eta)_+}{w_1+w_2+2\eta}.
$$

These statements concern uniform real inputs and a fixed linear response map. They do not force failure on a particular nuclear perturbation or with field-dependent factors. The argument also leaves open other dimensions where the parity conditions vanish.
