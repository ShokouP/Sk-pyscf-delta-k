# Certifying electronic stiffness with a coarse XC matrix and one fine-grid pass

29 December 2026 · Closed-shell DF-RKS response · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

**Question.** Can we certify $H\succeq mP$ for the electronic response operator in [the directional stopping rule](DIRECTIONS.md#1-what-is-available-before-the-first-solve) without diagonalizing or assembling the full fine-grid operator? The sufficient test below uses arbitrary coarse or low-precision feature samples, a first-order correction from the target grid and a one-sided **quadratic** remainder. Only the coarse matrix needs a factorization. This is a paper result for a fixed discrete model. No numerical validation or speedup is claimed.

## 1. The target operator

Use the real restricted normalization of [the response identity](VARIATIONAL.md#1-coordinates-overlap-and-the-electronic-operator). Fix the target canonical orbitals, orbital energies, fitting metric and quadrature. Write $n=n_v n_o$, $x=\operatorname{vec}X$ for a virtual-by-occupied rotation, and $P\succ0$ for a diagonal preconditioner in energy units, usually the positive orbital gaps. With $\Delta_{ai}=\epsilon_a-\epsilon_i$ on the diagonal,

$$
H=\Delta+H_{\rm DF}+\sum_{g=1}^{N} L_g^\mathsf{T}F_gL_g .
\tag{1}
$$

The $k$ point features are linear in the spin-summed AO density. $F_g$ is the symmetric Hessian of the **weighted point energy** in those features, including any weight sign. $L_gx$ is half their first variation under $\delta P_{\rm AO}=2(C_vXC_o^\mathsf{T}+C_oX^\mathsf{T}C_v^\mathsf{T})$. For a density and Cartesian gradient use $2\phi_v^\mathsf{T}X\phi_o$ and its three spatial derivatives, with orbital values $\phi_o,\phi_v$ at the point. This factor of two follows from the factor $1/4$ in the density quadratic form. Use full chain derivatives in these linear features. A nonlocal functional needs separate terms.

For symmetric metric-whitened fitting factors with MO blocks $\left[\begin{smallmatrix}O_t&B_t^\mathsf{T}\\B_t&V_t\end{smallmatrix}\right]$, the Coulomb and global exchange action is

$$
H_{\rm DF}X=\sum_t\left[4\langle B_t,X\rangle_F B_t
-a(V_tXO_t+B_tX^\mathsf{T}B_t)\right].
\tag{2}
$$

This follows by inserting $\delta P_{\rm AO}$ into $J-\tfrac12 aK$ and selecting the virtual–occupied block. For multiple exchange channels sum their exchange terms with the channel-specific coefficients and factors. Count the Coulomb term once.

## 2. A signed transfer with a computable remainder

Partition the target points into $c$ cells. For each cell $h$ choose **any** $k\times n$ anchor $M_h$, for example the features at a nearby coarse point evaluated in low precision. Interpret its stored values as fixed. Accumulate on the fine grid

$$
S_h=\sum_{g\in h}F_g,\qquad J_h=\sum_{g\in h} F_gL_g,\qquad
T_h=J_h^\mathsf{T}M_h+M_h^\mathsf{T}J_h-M_h^\mathsf{T}S_hM_h .
$$

Let $F_g=F_g^+-F_g^-$ be its spectral split into positive semidefinite parts. Put $E_g=(L_g-M_h)P^{-1/2}$ and

$$
W_\pm=\sum_g E_g^\mathsf{T}F_g^\pm E_g,\qquad
t_\pm=\operatorname{tr}W_\pm
=\sum_g\|(F_g^\pm)^{1/2}E_g\|_F^2.
$$

Only the scalars $t_\pm$ need to be accumulated. Let $H_c=\Delta+\widetilde H_{\rm DF}+\sum_h T_h$ and assume the normalized DF error has norm at most $d$, with $d=0$ for exact retained factors and arithmetic. Include any additional verified normalized assembly errors in $d$. Then

$$
\boxed{\quad H_c-(d+t_-)P\preceq H\preceq H_c+(d+t_+)P.\quad}
\tag{3}
$$

**Proof.** Expand $L_g=M_h+(L_g-M_h)$. The constant and both linear terms in the cell sum give $T_h$ exactly. The normalized quadratic remainder is $W_+-W_-$. Each positive semidefinite part is bounded above by its trace times the identity. This proves (3) even for indefinite $F_g$. Only the adverse sign is charged to each endpoint.

**First test.** A positive Cholesky factorization of $H_c-(m+d+t_-)P$ proves $H\succ mP$. For an upper endpoint test $(M-d-t_+)P-H_c$ in the same way. Equivalently the coarse generalized minimum minus $d+t_-$ is a lower bound. A successful floating-point factorization requires a verified margin to serve as a mathematical certificate. For example, for the tested matrix $A$ and nonsingular trial factor $B$, $\|A-BB^\mathsf{T}\|_2\,\|B^{-1}\|_2^2<1$ suffices by congruence.

For a cell with large negative remainder one can use separate anchors for each sign. For sign $s$ form $S_h^s,J_h^s$ with $F_g^s$ and set $M_h^s=(S_h^s)^\dagger J_h^s$. The normal equation is consistent since a null vector of $S_h^s$ is annihilated by each $F_g^s$ in that cell. The residual Gram at another anchor differs from the minimizing one by the positive semidefinite square of the anchor difference in $S_h^s$. Use $T_h^+-T_h^-$ in $H_c$. Subdividing cells and refitting can only improve (3) in Loewner order, since each discarded variance decrease $D\succeq0$ in normalized coordinates satisfies $D\preceq\operatorname{tr}(D)I$. Singletons with exact anchors give zero XC remainder.

## 3. When the trace test fails on a soft electronic mode

Let $A=P^{-1/2}H_cP^{-1/2}-(m+d)I$ have positive eigenvalues $\alpha_1\le\cdots\le\alpha_n$. Keep only the first $r$ eigenvectors in $Z$, set $\Lambda=\operatorname{diag}(\alpha_1,\ldots,\alpha_r)$ and accumulate $C_r=Z^\mathsf{T}W_-Z$ from the small products $E_g Z$ in a second pass. A sharper sufficient test is

$$
\lambda_{\max}(\Lambda^{-1/2}C_r\Lambda^{-1/2})
+\frac{t_- -\operatorname{tr}C_r}{\alpha_{r+1}}<1 .
\tag{4}
$$

Omit the first term at $r=0$ and the second at $r=n$. To prove it, write $W_-=Y^\mathsf{T}Y$. Positivity of $A-W_-$ is equivalent to $\|YA^{-1}Y^\mathsf{T}\|_2<1$. Split the inverse into the retained eigenspace and its complement. The first summand has norm equal to the first term of (4). Bound the other by the complementary squared Frobenius norm of $Y$ divided by $\alpha_{r+1}$. The bound decreases weakly with $r$ since the next rank-one term raises the first norm by at most its trace and removes at least this much from the tail bound. This test uses coarse eigenpairs only.

## 4. A DF budget, work and failure cases

**Factor errors.** Suppose approximate factors use a common auxiliary frame. For each $t$ write $b=\|B_t\|_F$, $\tilde b=\|\widetilde B_t\|_F$ and $e_B=\|B_t-\widetilde B_t\|_F$, with the analogous letters $v,o$ for the other blocks. Upper bounds suffice. A valid global-hybrid budget is

$$
d_{\rm DF}=\frac{1}{\min_i P_{ii}}
\sum_t\left[4(b+\tilde b)e_B+
|a|\big(e_V o+\tilde v e_O+(b+\tilde b)e_B\big)\right].
\tag{5}
$$

Subtract the two products in each term of (2) one factor at a time and use Frobenius submultiplicativity. The Coulomb part is a difference of vector outer products. Normalizing by $P$ costs at most $1/\min_i P_{ii}$. With scalar rounding bounds or bounds on discarded factor entries, (5) needs no true spectral data. For a lower test alone, whole exact Coulomb factors can be dropped without penalty because their contributions are positive semidefinite. Omitting their exchange terms still needs a budget. An uncontrolled fitting metric or change of the base orbitals cannot be covered by rounding bounds for the final blocks.

**Work.** Given the orbital features, cell assignments, and $p$ retained DF factors, the fine pass costs $O(N(k^2n+k^3))$ and cell assembly $O(ckn^2)$ for $k\le n$. Dense DF assembly by (2) costs $O(pn^2)$ and a dense factorization costs $O(n^3)$. Storage beyond the inputs is $O(n^2+ckn)$ or less with cell streaming. Test (4) adds $O(Nknr)$ for the projected features with $k,r\le n$, besides evaluating the point kernels again. This targets the regime $c\ll N$ where direct $O(Nkn^2)$ fine-grid Gram assembly is expensive and a dense coarse problem is still affordable. It does not remove the dense electronic bottleneck for large bases.

**Failure and information requirement.** Large negative XC curvature in poorly resolved cells, many small residuals summed by the trace, or loose exchange budgets can consume the entire stiffness margin. Failure of either sufficient test is inconclusive. A small-grid spectrum alone cannot give a model-independent lower bound. For example, take a fine point omitted by the coarse rule with nonzero weight $w_0$, a nonzero density row $l$ of $L_g$, and reference density $\rho_0$ distinct from every other sampled density. Let $\mathcal D$ collect the other distinct reference densities on both grids. Change the same local energy density at all points by

$$
\delta f(\rho)=-\frac{\beta}{2w_0}(\rho-\rho_0)^2
\prod_{s\in\mathcal D}\left(\frac{\rho-s}{\rho_0-s}\right)^3 .
$$

The value and first derivative vanish at every sampled density. The second derivative vanishes on $\mathcal D$ and equals $-\beta/w_0$ at $\rho_0$. Thus the reference orbitals remain stationary with the same gap and coarse matrix, while (1) loses $\beta l^\mathsf{T}l$. Large $\beta$ destroys positivity. This counterexample varies the local functional and makes no claim about any fixed named functional. The fine negative-curvature information in (3), or a justified substitute for it, closes that gap.
