# How many directions must an orbital correction repair?

29 December 2026 · [Comparison](CHOOSE-PLAN.md) · [Earlier row test](ROWS.md) · [Streamed Hessian](ctstream.py) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

**Status.** Independent derivations for the frozen charge-transfer sector of [the protocol](TRANSFER-PLAN.md). All bounds below hold in exact arithmetic. No molecular computation was run for this note. The numbers 334 and 505 are decision thresholds, not measured ranks.

Use virtual-major order, $v=36$, $o=18$, $d=vo=648$. Write $A=A^\mathsf T\succ0$ for the restricted gap-normalized Hessian, $W=A^{-1}$, and $D=I-A$. Thus $A$ here is called D in the matrix cache of [transfer.py](transfer.py). The free background is $I$ unless stated otherwise. We require the same real correction $T$ for every input, with

$$
\rho=\|I-A(I+T)\|_2=\|D-AT\|_2\le\tau .
$$

The four counts below test different restrictions. Any single failed necessary condition excludes the proposed fit. No spectral tensor conjecture is needed.

## 1. A storage threshold from the whole Hessian

Let $K_\tau=\#\{j:|\lambda_j(D)|>\tau\}$ with multiplicity. Necessarily $\operatorname{rank}T\ge K_\tau$. Otherwise the span of those eigenvectors contains a nonzero vector in $\ker T$. The residual on that vector exceeds the tolerance.

Use the two opposite terms in [NETWORK.md, Layouts and controls](NETWORK.md). The first has factors $U_{i\alpha p}V_{j\beta p}W'_{a\alpha r}Z_{b\beta r}$ summed over $\alpha,\beta\le s$, $p\le x$, $r\le y$. The second has fresh arrays and interchanges $a,b$. Write $a_0=sx$, $b_0=sy$, $m=\min(o,a_0)$ and $n=\min(v,b_0)$. Each output lies in a product of the occupied and virtual column spaces of its local arrays, hence has dimension at most $mn$. The first term also factors across output versus input with at most $xy$ columns indexed by $(p,r)$. Consequently

$$
 K_\tau\le\operatorname{rank}T\le mn+\min(mn,xy). \tag{1}
$$

For $(s,x,y)=(6,3,3)$ the ceiling is $324+9=333$. In particular $\rho\ge\sigma_{334}(I-A)$ in descending order. This uses every virtual direction.

Charge two bytes per independent dense entry, with the same wire dimensions in both terms and no sharing of entries. The payload is $8(18a_0+36b_0)=144(a_0+2b_0)$ bytes. Four symmetric products cost $4\cdot2(171+666)=6696$ bytes. At that budget $a_0+2b_0\le46$, so $mn\le m(46-m)/2\le252$ for $m\le18$. **A count of at least 505 excludes every such two-term layout at the four-product budget**, even allowing arbitrary real values in the slots. More generally, for $K_\tau>0$ a necessary payload is

$$
144\min_{1\le m\le18}\left\{m+2\left\lceil K_\tau/(2m)\right\rceil\right\}
\quad\text{bytes},
$$

omitting choices with the ceiling above 36. For a specified $s$, impose (1) directly for each integer $x,y$. With $s\ge2$ the ceilings are at most 315 at 6696 bytes and 405 at 7776 bytes. Indeed for $a_0+2b_0\le c$ with $c=46,54$, use $xy\le a_0b_0/4$. For $a_0\le18$ this gives $5a_0(c-a_0)/8$, increasing to $a_0=18$. For $a_0\ge18$ it gives $b_0(18+c/4-b_0/2)$, increasing up to $b_0=(c-18)/2$.

These payload conclusions concern equal wire dimensions in the two terms. For unequal choices the rank ceilings of the two terms must be charged separately. A positive separation additionally requires an actual four-product residual below the excluded tolerance.

### Counting without diagonalizing the Hessian

One stream of the rows of $D$ suffices for a lower estimate. For any unit vector $q$ put $m_q=q^\mathsf TDq$, $s_q^2=\|Dq\|^2-m_q^2$ and $g_q=(|m_q|-\tau)_+$. Let $P$ project onto the eigenvectors counted by $K_\tau$. Then

$$
q^\mathsf TPq\ge \frac{g_q^2}{s_q^2+g_q^2}, \qquad 0/0:=0. \tag{2}
$$

For $g_q>0$ set $G=\operatorname{sign}(m_q)D-\tau I$. On the complement of $P$, $G$ is nonpositive, so $g_q\le(Pq)^\mathsf TGq\le\|Pq\|\|Gq\|$. Sum (2) over any orthonormal family. For coordinate vectors, [CT.panels](ctstream.py) with unit weights supplies both the diagonal and squared row norms. If only the trace and Frobenius norm are retained, the weaker bound is $d\,g^2/(s^2+g^2)$ with $m=\operatorname{tr}D/d$, $s^2=\|D\|_F^2/d-m^2$, $g=(|m|-\tau)_+$. This follows by the same proof with the trace inner product. The summed coordinate test dominates it by Cauchy–Schwarz, or by the common scalar choice below.

For a block of orthonormal columns $Q$ and either sign $\eta=\pm1$, let $G=\eta D-\tau I$, $F=Q^\mathsf TGQ$, $H=(GQ)^\mathsf TGQ$ and $P_\eta={\bf1}_{G>0}$. Every $Y=Y^\mathsf T\succeq0$ gives

$$
\operatorname{tr}(Q^\mathsf TP_\eta Q)\ge 2\operatorname{tr}(YF)-\operatorname{tr}(YHY). \tag{3}
$$

Expand $\|P_\eta Q-GQY\|_F^2\ge0$ and use $P_\eta G\succeq G$. Sum over both signs and disjoint blocks. Diagonal $Y$ with entries $(F_{ii})_+/H_{ii}$ recovers (2), taking zero for vanishing denominators. A common scalar $Y$ recovers the trace test. For another trial, restrict $F,H$ to the positive eigenspace of $F$, solve $HY+YH=2F$ there, and extend by zero. On this subspace $H\succ0$ because $GQz=0$ contradicts $z^\mathsf TFz>0$. The solution is positive by its integral $2\int_0^\infty e^{-tH}F e^{-tH}\,dt$. Keep the best valid score per sign and panel. In a virtual panel of width two, these matrices have order 36. If the dense matrix is available, count $|1-\lambda_j(A)|>\tau$ directly from its spectrum. The minimum and maximum eigenvalues alone generally do not determine the count. Lower estimates must exceed 333 or 504 strictly before rounding them up.

## 2. Nineteen Hessian actions for a fixed gap

Choose a real unit occupied vector $u$ and $k$ orthonormal virtual columns $Q$, and set $J=Q\otimes u$. More generally allow $T=M+N^\Gamma$ where $\Gamma$ transposes the virtual legs and $\operatorname{rank}M+\operatorname{rank}N\le r$. Then $J^\mathsf TTJ$ has rank at most $r$. Take $k=r+1=19$ for the declared two terms. Suppose $0<lI\preceq A\preceq hI$ and $0<\tau<1$. Compute

$$
t=1-\tau,\quad F=J^\mathsf TAJ,\quad \Delta=(AJ-tJ)^\mathsf T(AJ-tJ),\qquad
\gamma=\min\{(2l-\tau)/l^2,(2h-\tau)/h^2\}.
$$

**Reject the fit if**

$$
2(tI-F)+\gamma\Delta\succ0. \tag{4}
$$

More generally the number of positive eigenvalues of this matrix is a necessary lower bound on $r$ for any $k$. With $C=J^\mathsf TWJ$, $B=J^\mathsf TW^2J$, direct expansion gives

$$
(C-I)^2-\tau^2B=(C-I/t)^2+
\frac{\tau}{t^2}\left[2(tI-F)+J^\mathsf T(A-tI)^2(2A-\tau I)A^{-2}J\right].
$$

The scalar function $(2a-\tau)/a^2$ takes its minimum on $[l,h]$ at an endpoint. Thus each positive direction certified by (4) lies in a subspace on which $\|(C-I)z\|>\tau\|WJz\|$. If the positive count exceeds $r$, choose a nonzero such $z$ in the left null space of $J^\mathsf TTJ$. Transposing $W-I-T=W[I-A(I+T)]$ gives the reverse inequality, a contradiction.

When $\tau\le2l$, (4) drops the factor $2\sqrt{lh}/(l+h)$ in [ROWS.md, Eq. (3)](ROWS.md) at that tolerance. For example if $F=fI$ with $0<1-f<2l$ and $l<h$, it certifies $\rho\ge1-f$ by taking limits. The earlier bound at this same $F$ is strictly smaller. If $\gamma<0$, retain both tests. Equation (4) only needs $F$ and $(AJ)^\mathsf T AJ$ from one block action. A spectral interval still has to be justified independently.

## 3. Different occupied directions can expose hidden errors

Take $X=Q\otimes u$ and $Y=R\otimes v_0$ with orthonormal virtual frames and arbitrary real unit occupied vectors. The compressed rank cap remains $r$ because the second term compresses to the transpose of $(R\otimes u)^\mathsf TN(Q\otimes v_0)$. Allow any specified background $P_0$. Use arbitrary trial solves $S,H$ for $WX,WY$ and set

$$
E=X-AS,\quad F_0=Y-AH,\quad c=(1/l+1/h)/2,\quad \delta=(1/l-1/h)/2,
$$
$$
Z=X^\mathsf TH+S^\mathsf TF_0+cE^\mathsf TF_0-X^\mathsf TP_0Y .
$$

For every left weight $L$, feasibility requires

$$
\sigma_{r+1}(LZ)\le
\tau\left(\|L(S+cE)^\mathsf T\|_2+\delta\|LE^\mathsf T\|_2\right)
+\delta\|LE^\mathsf T\|_2\|F_0\|_2 . \tag{5}
$$

Indeed $X^\mathsf T(W-P_0)Y-Z=E^\mathsf T(W-cI)F_0$ and $WX=S+cE+(W-cI)E$. Apply the operator norm bound $\|W-cI\|_2\le\delta$ and the rank tail argument to the transformed residual. The trial $S=X,H=Y$ uses only $AX,AY$. Exact solves with $X=Y$ and $L=(X^\mathsf TW^2X)^{-1/2}$ recover the earlier row test.

**Strict example.** Take $W=I+\epsilon K\otimes B_0$ where $0<\epsilon<1$ and both factors are orthogonal skew-symmetric matrices, available as planar quarter-turns in the two even dimensions. Their product tensor is a symmetric involution. All real same-direction occupied tests on $W-I$ vanish. With $Q=R=I_v$ and $v_0=-B_0u$, the cross target is $\epsilon K$ and $X^\mathsf TW^2X=(1+\epsilon^2)I$. This forces $\rho\ge\epsilon/\sqrt{1+\epsilon^2}$ for $r<36$. Here $A=(I-\epsilon K\otimes B_0)/(1-\epsilon^2)$, so the exact trials follow from one action per column using $W=2I-(1-\epsilon^2)A$. Also all singular values of $D$ are at least $\epsilon/(1+\epsilon)$, giving a strict improvement via (1) for the selected network. This is a positive matrix example. Neither (1) nor a particular cross test dominates every same-direction test on every molecule. Take the maximum of the applicable lower bounds.

## 4. A two-sided check on four symmetric products

Use $X=Q\otimes U$ with three orthonormal columns per factor, $Y=X$, $H=S$, and $P_0=I$ in the definitions above. Nine actions suffice for $S=X$. Reshape $Z$ by the occupied-pair versus virtual-pair cut as in [paired](transfer.py), obtaining $Z_p$. Project each matrix index pair onto its symmetric subspace using Frobenius-orthogonal projections, obtaining $Z_{++}$. A necessary condition for $p$ symmetric products is

$$
\sqrt{\|Z_p-Z_{++}\|_F^2+\sum_{j>p}\sigma_j(Z_{++})^2}
\le \tau\left(\|S+cE\|_F+\delta\|E\|_F\right)+\delta\|E^\mathsf TE\|_F. \tag{6}
$$

The left side is the distance to the projected family. The two errors are orthogonal. In the symmetric sector the usual singular truncation is optimal because a rank-$p$ fit leaves at least the squared tail on its right null space, and truncation attains equality. Each surviving factor reshapes to a symmetric matrix. The residual costs at most $\tau\|WX\|_F$. For the trial error, in singular coordinates of $E$ use $s_i^2s_j^2\le(s_i^4+s_j^4)/2$ and the row and column norm bounds $\delta$ on the rotated $W-cI$. This gives $\|E^\mathsf T(W-cI)E\|_F\le\delta\|E^\mathsf TE\|_F$.

There are six symmetric coordinates per side in this small test. If (6) fails at $p=4$, five or more terms are necessary, costing at least 8370 bytes in the specified packed format. A sufficiently large symmetry defect rules out every $p$. For the two opposite networks, omit the symmetry projection and use $p=2s^2$, since fixing $(\alpha,\beta)$ in each term separates the two index pairs. Thus a failed unrestricted $p=2$ test and $K_\tau>405$ together exclude **all** equal-wire choices up to 7776 bytes.

For implementation, the Hessian actions correspond to CT.operator on the real RHF restriction. The dense normalized matrix also supports the tests for the stated approximate DFT model. The single-scan panel scores and the narrow action tests have different information costs. A small residual of one particular fit is an upper bound and requires its own full-sector check. A floating-point threshold crossing needs numerical margins or an enclosure. No bound here controls later iterations or the subset of perturbations generated by nuclear displacements.
