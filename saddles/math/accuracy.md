# Correlated compression errors in a harmonic H/D kinetic isotope effect

29 December 2026 · Numerical molecular vibrations · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

When a Cartesian force-constant matrix is compressed once and reused at two isotope masses, its two frequency errors share a cause. In a rate ratio the relevant first-order error is the difference of two sensitivities pulled back to the **same Cartesian coordinates**. Taking an error norm before subtracting can discard the cancellation. Even the remainder can retain that cancellation.

This note treats conventional harmonic transition-state theory for $\mathrm{F^-+CH_3Cl}$ and $\mathrm{F^-+CD_3Cl}$. Its inputs are the two original Cartesian Hessians, the H and D mass projections at each fixed geometry, a temperature and bounds on the matrix compression errors. It gives

* an exact distance to a projected zero mode, including at the saddle,
* the sharp linear sensitivity of the log rate ratio and a finite remainder bound requiring no separation of repeated positive modes,
* a second bound that cancels a shared log determinant, and a fully correlated alternative using resolvents,
* an exact endpoint calculation for the reactant under stronger rigid-motion assumptions.

The results concern errors in a specified model. They make no claim about experimental rates or the accuracy of an electronic structure method.

## 1. Shared inputs and the quantity to bound

Use the separated methyl chloride reactant $R$ and the six-atom transition structure $S$. The fluoride ion is unchanged. The temperature $T>0$, geometries, absolute electronic energies, masses and rigid-rotor factors are fixed between the original and compressed calculations. Include quantum harmonic zero-point energies exactly once. Take the transmission factor to be unchanged. This is the conventional partition-function calculation, as in [Bigeleisen, J. Chem. Phys. **17**, 675 (1949), Eqs. (4)–(7)](https://doi.org/10.1063/1.1747368), without an added tunneling factor.

At each species use the same symmetric Cartesian Hessian $K$ for the two mass assignments $a\in\{\mathrm H,\mathrm D\}$. Let $M_a$ be the corresponding diagonal mass matrix with each mass entered three times. The columns of $B_a$ are orthonormal in mass-weighted coordinates and perpendicular to the six mass-weighted rigid displacement fields at that geometry. Define

$$
V_a=M_a^{-1/2}B_a,\qquad A_a=V_a^\top K V_a .
$$

For a chosen orthonormal column matrix $Q$ in Cartesian coordinates, allow one shared compression error

$$
\widetilde K=K+Q E Q^\top,\qquad E=E^\top,\quad \|E\|_2\le\epsilon,\qquad
L_a=Q^\top V_a,\qquad \widetilde A_a=A_a+L_a^\top E L_a .
\tag{1}
$$

Use $Q=I$ without structural information. If the compression error annihilates translations, $Q$ can span their Cartesian orthogonal complement. Removing all six rigid directions from $Q$ requires the **error itself** to annihilate them. A finite angular grid can leave nonzero rotation columns. The original $A_a$ always uses the actual $K$, even if only the error is restricted. The two species can have different $K,Q,E,\epsilon$. The H and D perturbations within one species always use the same $E$.

With angular frequencies in consistent units put $b=\hbar/(k_{\rm B}T)$ and define

$$
h(\lambda)=
\begin{cases}
-\log[2\sinh(b\sqrt\lambda/2)],&\lambda>0,\\
0,&\lambda<0 .
\end{cases}
$$

The function is undefined at zero. The unperturbed signs must give nine positive modes at $R$ and eleven positive modes with one negative at $S$ for each mass. The negative mode is excluded from the oscillator product. In a convention using squared wavenumbers, replace $b$ by $hc/(k_{\rm B}T)$ with $h$ in that expression denoting Planck's constant.

Write $\mathcal K=k_{\rm H}/k_{\rm D}$. Only the following part of its natural logarithm changes under (1),

$$
\mathcal F_S-\mathcal F_R,\qquad
\mathcal F_s=\operatorname{tr}h(A_{\rm H})-\operatorname{tr}h(A_{\rm D}).
\tag{2}
$$

The trace evaluates the function on every eigenvalue including multiplicities. Neither a pairing of H and D modes nor a common eigenbasis is assumed.

## 2. How far is the first possible zero mode?

Suppress the species label. For each mass set

$$
P_a=L_a A_a^{-1}L_a^\top,\qquad
\kappa_a=\epsilon\|P_a\|_2,\qquad \kappa=\max_a\kappa_a.
$$

**Proposition 1.** Over the full symmetric error ball in (1), the exact distance to singularity of either isotope block is

$$
\epsilon_*=\frac{1}{\max_a\|P_a\|_2},
\tag{3}
$$

with $1/0=+\infty$. Thus $\kappa<1$ guarantees preservation of both inertias along $tE$ for $0\le t\le1$. Equality at a finite threshold permits a zero mode.

Indeed $\det(A_a+L_a^\top E L_a)/\det A_a=\det(I+E P_a)$ by the determinant identity for products in reverse order. The latter matrix is invertible when $\|E\|_2\|P_a\|_2<1$. Conversely for a unit eigenvector $u$ of $P_a$ with eigenvalue $p$ of largest absolute value, $E=-uu^\top/p$ makes it singular whenever $p\ne0$. The same error acts on the other isotope too. This argument allows indefinite saddle blocks. With further restrictions on $E$, (3) still gives a safe threshold but its attaining direction can be forbidden.

For the remainder estimates choose lower bounds $l_a>0$ on every positive eigenvalue along the segment and, at $S$, $n_a>0$ on the magnitude of the negative eigenvalue. Let $\delta_a=\epsilon\|L_a\|_2^2$. Subtract $\delta_a$ from the two original distances to zero on the relevant sides of the spectrum. These are valid by the Rayleigh min–max principle. When $\kappa<1$ each can be strengthened by taking its maximum with

$$
g_a=\left(\|A_a^{-1}\|_2+
\frac{\epsilon\|A_a^{-1}L_a^\top\|_2^2}{1-\kappa_a}\right)^{-1}.
\tag{4}
$$

To verify (4), write the inverse at $tE$ as $A_a^{-1}$ minus
$t A_a^{-1}L_a^\top(I+tE P_a)^{-1}E L_a A_a^{-1}$, and use the geometric series bound on the middle inverse. The positive-to-negative gap is at least $l_a+n_a$. Degeneracy within one sign sector needs no additional gap.

## 3. The linear error and a finite remainder

For each species put

$$
G_s=L_{\rm H}h'(A_{\rm H})L_{\rm H}^\top-
    L_{\rm D}h'(A_{\rm D})L_{\rm D}^\top,\qquad
h'(\lambda)=
\begin{cases}
-\dfrac{b}{4\sqrt\lambda}\coth(b\sqrt\lambda/2),&\lambda>0,\\
0,&\lambda<0 .
\end{cases}
\tag{5}
$$

**Theorem 2.** For $\epsilon_s<\epsilon_{*,s}$ at each species,

$$
\boxed{\displaystyle
\log\frac{\widetilde{\mathcal K}}{\mathcal K}
=\langle G_S,E_S\rangle_F-\langle G_R,E_R\rangle_F
+\mathcal R_S-\mathcal R_R .}
\tag{6}
$$

Here $\langle X,Y\rangle_F=\operatorname{tr}(X^\top Y)$. If the actual signed compression errors are available, use the two inner products. Given only the two separate norm budgets, the exact worst absolute value of the linear part is

$$
B_1=\epsilon_S\|G_S\|_*+\epsilon_R\|G_R\|_* ,
\tag{7}
$$

where $\|\cdot\|_*$ is the sum of singular values. This optimum allows the two species' errors to be chosen separately. To attain it choose the signs of the eigenvalues of $G_S$ and the opposite signs for $G_R$ in their respective eigenbases, scaled to the budgets. For a Frobenius ball replace the nuclear norm by the Frobenius norm and align the error with the gradient. With known coupling between the two species, optimize the signed expression in (6) over that joint set. The sum in (7) remains an upper bound.

For a finite remainder define

$$
\begin{aligned}
p(l)&=\frac{b}{4\sqrt l}\coth(b\sqrt l/2),\\
d(l)&=\frac{b}{8l^{3/2}}\coth(b\sqrt l/2)
+\frac{b^2}{16l}\operatorname{csch}^2(b\sqrt l/2),\\
j_a&=
\begin{cases}
0,&s=R,\\
p(l_a)/(l_a+n_a),&s=S .
\end{cases}
\end{aligned}
$$

Let $f_a$ bound $\|L_a^\top E L_a\|_F$. One choice is $f_a=\epsilon\|L_a^\top L_a\|_F$. In a singular vector basis of $L_a$, the squared norm is a sum of $\sigma_i^2\sigma_j^2|E'_{ij}|^2$. Use $2\sigma_i^2\sigma_j^2\le\sigma_i^4+\sigma_j^4$ and the row and column squared norm bounds $\epsilon^2$ on the compressed $E'$. With observed errors their actual projected norms are also valid.

For each species the signed interval is

$$
-\tfrac12\bigl(j_{\rm H}f_{\rm H}^2+d(l_{\rm D}) f_{\rm D}^2\bigr)
\le \mathcal R_s\le
\tfrac12\bigl(d(l_{\rm H})f_{\rm H}^2+j_{\rm D}f_{\rm D}^2\bigr).
\tag{8}
$$

**Proof.** The trace derivative in a symmetric direction $B$ is $\operatorname{tr}(h'(A)B)$, by the spectral derivative formula in [A. S. Lewis, *Derivatives of Spectral Functions*, Math. Oper. Res. **21** (1996), Theorem 1.1, p. 577](https://people.orie.cornell.edu/aslewis/publications/96-derivatives.pdf#page=2). One may extend $h$ smoothly through an interval around zero disjoint from the spectra. Pulling $B=L_a^\top E L_a$ through the trace gives (5) and (6).

To control the error let $(\alpha_i,u_i)$ and $(\beta_j,v_j)$ be orthonormal eigenpairs of $A$ and $A+tB$. From $(\beta_j-\alpha_i)v_j^\top u_i=t v_j^\top B u_i$ one gets

$$
\operatorname{tr}\big[(h'(A+tB)-h'(A))B\big]
=t\sum_{ij} h'[\beta_j,\alpha_i]\,|v_j^\top B u_i|^2 .
\tag{9}
$$

Brackets denote divided differences, with the scalar derivative used at coincidence. For positive pairs the difference lies in $[0,d(l_a)]$ because $h''=d$ is positive and decreasing. For negative pairs it is zero. For opposite signs it lies in $[-j_a,0]$. The squared weights sum to $\|B\|_F^2$. Integration from zero to one gives the individual bounds. Subtract the D interval from the H interval to obtain (8). This proof also works for any other trace function with divided differences bounded on the two separated sign ranges.

The triangle inequality makes (7) no larger than the sum from treating the two mass errors independently at first order. Interval (8) can still overestimate their shared second-order effect. The next two constructions address this issue.

## 4. Keeping the cancellation of the classical determinant

For nonzero $\lambda$ write

$$
h(\lambda)=\psi(\lambda)-\log b-\tfrac12\log|\lambda|,\qquad
\psi(\lambda)=
\begin{cases}
\log\dfrac{b\sqrt\lambda}{2\sinh(b\sqrt\lambda/2)},&\lambda>0,\\
\log(b\sqrt{-\lambda}),&\lambda<0 .
\end{cases}
\tag{10}
$$

The negative branch compensates for the determinant's inclusion of the unstable mode. Leaving it out at the saddle would change the quantity being bounded.

**Proposition 3.** For each species, the signed H-minus-D contribution from $-\tfrac12\log|\det A|$, after subtracting its own first-order term $-\tfrac12\langle P_{\rm H}-P_{\rm D},E\rangle_F$, has magnitude at most

$$
B_{\det}=\frac{\epsilon}{2}\|P_{\rm H}-P_{\rm D}\|_*
\frac{\kappa}{1-\kappa}.
\tag{11}
$$

In particular identical projected inverses cancel this contribution exactly throughout the ball, including for indefinite $A_a$.

**Proof.** Along the perturbation segment let $P_a(t)=L_a(A_a+tL_a^\top E L_a)^{-1}L_a^\top$. Direct multiplication gives $P_a(t)=(I+tP_a E)^{-1}P_a$. For $D_0=P_{\rm H}-P_{\rm D}$,

$$
P_{\rm H}(t)-P_{\rm D}(t)
=(I+tP_{\rm H} E)^{-1}D_0(I+tE P_{\rm D})^{-1}.
$$

Expand both inverses in convergent geometric series. Removing the constant term leaves nuclear norm at most $\|D_0\|_*[(1-t\kappa)^{-2}-1]$. The derivative of each log absolute determinant equals $\operatorname{tr}(P_a(t)E)$. Multiplication by $\epsilon/2$ and integration prove (11). The identity also follows directly from (3)'s determinant factorization.

**Bounding the smooth part.** For positive $\lambda$, the [infinite product for the hyperbolic sine, NIST DLMF Eq. 4.36.1](https://dlmf.nist.gov/4.36.E1) gives

$$
\psi(\lambda)=-\sum_{j=1}^\infty\log(1+\lambda/t_j),
\qquad t_j=4\pi^2 j^2/b^2 .
\tag{12}
$$

The first two differentiated series converge uniformly on bounded positive intervals including zero. Thus $-b^2/24\le\psi'\le0$ and $0\le\psi''\le b^4/1440$, with the endpoint constants obtained by expanding $\log[(b\sqrt\lambda/2)/\sinh(b\sqrt\lambda/2)]$ at zero. On the negative branch $\psi'=1/(2\lambda)$ and $\psi''=-1/(2\lambda^2)$. In (9) replace $h$ by $\psi$. Bounds on the divided differences are $[-m_a^-,m_a^+]$ where at the reactant $m_a^-=0$, $m_a^+=b^4/1440$, and at the saddle one may use

$$
m_a^\times=\frac{\max\{b^2/24,\,1/(2n_a)\}}{l_a+n_a},
\qquad
m_a^-=\max\{1/(2n_a^2),m_a^\times\},\qquad
m_a^+=\max\{b^4/1440,m_a^\times\}.
$$

Both first derivatives are nonpositive, so the maximum of their magnitudes bounds their difference across signs. A second interval for the **same** remainder in (6) is therefore

$$
\begin{aligned}
\mathcal R_s&\ge -B_{\det}-\tfrac12(m_{\rm H}^- f_{\rm H}^2+m_{\rm D}^+ f_{\rm D}^2),\\
\mathcal R_s&\le \phantom{-}B_{\det}+\tfrac12(m_{\rm H}^+ f_{\rm H}^2+m_{\rm D}^- f_{\rm D}^2).
\end{aligned}
\tag{13}
$$

If $P_{\rm H}=P_{\rm D}$, the bound no longer has an inverse power of the smallest positive eigenvalue as that value approaches zero with a fixed negative gap. Inertia must still be certified. Computing the gradient in (5) as the difference of the two $\psi'$ terms minus $(P_{\rm H}-P_{\rm D})/2$ can avoid subtracting large nearly equal soft-mode contributions when equality of the inverse terms is known algebraically.

## 5. An optional bound that couples the entire remainder

For this section alone let $l,u$ denote the smallest and largest **original positive** eigenvalues across both masses at one species. Suppose a real number $\delta$ satisfies

$$
\epsilon\max_a\|L_a\|_2^2 < \delta < l.
$$

Take the circle $\Gamma$ centered at $c=(u+l)/2$ with radius $r=(u-l)/2+\delta$. It encloses every perturbed positive eigenvalue, excludes every negative eigenvalue and lies strictly in the right half-plane. Its distance to the original spectra is at least $\delta$. Put

$$
T_a(z)=L_a(zI-A_a)^{-1}L_a^\top,\qquad
D_*=\max_{z\in\Gamma}\|T_{\rm H}(z)-T_{\rm D}(z)\|_*,
\quad \eta=\epsilon\max_a\|L_a\|_2^2/\delta .
$$

Here the nuclear norm for a complex matrix is the sum of its singular values. Then

$$
\boxed{\displaystyle
|\mathcal R_s|\le r\,p(l-\delta)\,\epsilon D_*
\frac{\eta}{1-\eta}.}
\tag{14}
$$

This bound vanishes when the two projected resolvents agree identically. It can be less useful than (8) for a very broad spectrum. It needs only a common positive contour for the two masses.

**Proof.** On the right half-plane extend the positive formula for $h'$ by the principal square root. The bound $|h'(z)|\le p(l-\delta)$ on $\Gamma$ follows from $\operatorname{Re}\sqrt z\ge\sqrt{\operatorname{Re}z}$ and $|\coth w|\le\coth(\operatorname{Re}w)$ for $\operatorname{Re}w>0$. Diagonalizing the real symmetric perturbed matrix and applying the scalar Cauchy integral formula expresses its projected derivative as

$$
L_a h'(A_a+t L_a^\top E L_a)L_a^\top
=\frac{1}{2\pi i}\int_\Gamma h'(z)
   (I-tT_a(z)E)^{-1}T_a(z)\,dz ,
$$

with counterclockwise orientation. The enclosed positive modes give their derivatives and the excluded negative ones contribute zero. The difference of the two resolvent factors has the same two-sided factorization as in Proposition 3 with the sign of $E$ reversed. Removing the value at $t=0$ costs at most $D_*[(1-t\eta)^{-2}-1]$ in nuclear norm at each $z$. Integrating around the circle, pairing with $E$ and integrating in $t$ proves (14).

**A finite upper estimate for $D_*$.** At $m\ge1$ equally spaced points on the circle compute the maximum sampled norm $D_m$. Since the derivative of each resolvent is a negative squared resolvent, its projected derivative in nuclear norm is at most $\|L_a\|_F^2/\delta^2$. The nearest sample has arc distance at most $\pi r/m$. Therefore

$$
D_*\le D_m+\frac{\pi r}{m\delta^2}
\left(\|L_{\rm H}\|_F^2+\|L_{\rm D}\|_F^2\right).
$$

The sampled maximum alone is a lower estimate. For a computer-assisted certificate, linear solve and singular-value errors need to be included in the upper estimate. Equations (8) and (13) need no contour discretization.

## 6. An exact reactant interval when rigid motions are preserved

Suppose $K$ and the compression error both annihilate the same six Cartesian rigid fields, and $K$ is positive definite on their Euclidean orthogonal complement. Take $Q$ spanning that complement and write $K_0=Q^\top K Q$. Assume $\epsilon<\lambda_{\min}(K_0)$. This section applies to the reactant. It does not require simultaneous diagonalization of the isotopic Hessians.

Each $L_a=Q^\top V_a$ is now square and invertible. A vector in its kernel would give a rigid Cartesian displacement whose mass-weighted version is also perpendicular to all mass-weighted rigid displacements. The only such vector is zero. Moreover

$$
A_a=L_a^\top K_0 L_a,\qquad
P_a=K_0^{-1},\qquad
J_a=L_a L_a^\top=Q^\top M_a^{-1}Q .
$$

The last equality follows because the rigid component removed by $B_a B_a^\top$ has the form $M_a^{1/2}$ times a rigid vector, which $Q^\top M_a^{-1/2}$ kills. The shared determinant term in (11) is exactly zero. Also $J_{\rm H}\succeq J_{\rm D}>0$ since the substituted nuclear masses increase.

**Proposition 4.** Let $C_R(K_0)=-\mathcal F_R$ be the reactant contribution in (2) with the rigid quotient $K_0$. In the ball of (1) its exact attainable interval is

$$
\left[C_R(K_0-\epsilon I),\ C_R(K_0+\epsilon I)\right].
\tag{15}
$$

To prove it, let $X$ be any positive definite quotient. The determinant terms have identical derivatives. Each positive term in the derivative of $C_R$ obtained from (12) contributes the matrix

$$
(X+t_j J_{\rm H}^{-1})^{-1}
-(X+t_j J_{\rm D}^{-1})^{-1}\succeq0 .
$$

This identity uses $L_a(L_a^\top X L_a+t_j I)^{-1}L_a^\top=(X+t_j J_a^{-1})^{-1}$ and order reversal under positive definite inversion. The series converges because $t_j$ grows quadratically. Integration along any positive semidefinite increment proves monotonicity in the matrix order. Since $-\epsilon I\preceq E\preceq\epsilon I$, the stated endpoints bracket all values and are themselves allowed. Continuity fills the interval. More restrictive compression sets may exclude the endpoints.

The rigid-kernel assumption need not hold on a finite orientational grid. At the saddle the excluded unstable branch also invalidates this positive-block argument. For either case the earlier bounds remain applicable under their own hypotheses.

## 7. Three ways a cancellation argument can fail

**A shared error can act on D alone.** At a methyl chloride geometry place the carbon at the origin, the chlorine on the $z$ axis and the three equivalent hydrogens around that axis. Let $p_i$ be the positions, $c_{\rm H}$ the H mass center and

$$
u_i=m_{{\rm H}i}\,e_x\times(p_i-c_{\rm H}).
$$

Normalize the assembled vector $u$. Its atomic components sum to zero. Since $V_{\rm H}^\top u=0$, the translation-preserving Cartesian perturbation $\epsilon uu^\top$ leaves the entire H internal matrix unchanged. But $V_{\rm D}^\top u\ne0$. To see this, before normalization suppose $u_i=m_{{\rm D}i}(t+\omega\times p_i)$ were a D-weighted rigid field. The two unchanged axial atoms force $t=-e_x\times c_{\rm H}$ and $\omega-e_x$ parallel to $z$. At any hydrogen with nonzero $y$ coordinate the vertical component would require identical H and D masses, a contradiction. For a positive definite D block the derivative of its log partition factor along this perturbation is strictly negative by (5). No cancellation occurs in this direction. If threefold and mirror symmetry are also desired, average $uu^\top$ over the molecular group. It remains positive semidefinite, kills the H slice and still projects nontrivially on D.

**A zero linear term need not mean zero error.** Use the same unit $u$ and set $d=V_{\rm D}^\top u\ne0$. Choose a nonzero vector $c$ with $d^\top h'(A_{\rm D})c=0$ in the nine-dimensional D internal space. Pick a Cartesian vector $v$ with zero component sum and $V_{\rm D}^\top v=c$. Such $v$ exists since projection off translations leaves $V_{\rm D}$ of full column rank. The perturbation $t(uv^\top+vu^\top)$ is symmetric, kills translations and leaves H unchanged. The D perturbation is $t(dc^\top+cd^\top)$, a nonzero matrix with zero first-order trace contribution. On positive definite matrices $h''>0$ and all positive divided differences of $h'$ are strictly positive. Equation (9) then gives a strictly positive individual D remainder for all sufficiently small nonzero $t$. This is a counterexample in the translation-preserving class without an extra point-group constraint. It explains why (7) alone is not a finite error bar.

**A negative mode may reach zero.** If the budget reaches (3), the model can contain a singular projected Hessian. In particular, with $Q=I$ and a negative eigenpair $A_a w=-\gamma w$ at the saddle, choose $v=V_a(V_a^\top V_a)^{-1}w$ for a unit $w$. The Cartesian change $t vv^\top$ shifts precisely this eigenvalue to $-\gamma+t$ in isotope $a$. At $t=\gamma$ the mode is zero and above it the saddle loses its negative direction in that isotope. The other mass sees the very same perturbation. Its response cannot make the failed sign test valid. Conversely, a budget at or above (3) does not say a given observed error has crossed zero. It says the entire norm ball cannot certify the original mode counts. If an actual error is known, its segment may admit a separate, sharper gap test.

## 8. Using the bounds

1. Fix the two geometries, masses, temperature and normalization. Verify the original counts. Form $A_a,L_a$ and specify whether the error budgets refer to the Cartesian matrix, a rigid complement or another known subspace.
2. Use (3) for the sign check and (4) for the gaps. A frequency floor changes the model and cannot certify a sign.
3. Evaluate (5) on the uncompressed spectra. For stored compression errors use the signed center in (6). For norm budgets alone use the interval $[-B_1,B_1]$ from (7).
4. At each species intersect (8) and (13), and optionally the symmetric interval from (14) if the contour condition holds. For intervals $[a_s,b_s]$ the combined remainder lies in $[a_S-b_R,b_S-a_R]$. Add this to the chosen linear estimate. Under Proposition 4 one can instead replace the **entire** reactant change by (15) minus its unperturbed value.
5. If the resulting log-change interval is $[l,u]$, then the compressed rate ratio divided by the original one lies in $[e^l,e^u]$. If only the compressed ratio is reported, multiply it by $[e^{-u},e^{-l}]$ to enclose the original.

The trace derivative, scalar hyperbolic product, inverse identities and matrix order arguments are established tools. Their use here isolates the common force-constant error, its pole distance and its effect on a ratio of projected oscillator products. All displayed bounds assume exact evaluation or accounted numerical error. A large bound can be uninformative without implying a large observed effect. Changes to the optimized geometry, the potential itself, rotational factors or the kinetic mechanism are outside these bounds.
