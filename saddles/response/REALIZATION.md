# A Coulomb realization of the 15 by 26 response separation

29 December 2026 · [One-step test](NETWORK.md) · [Dimension cutoff](CUTOFF.md) · [DF normalization](STIFFNESS.md) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

**Scope update.** [A stronger joint rank test](SUPPORT.md) gives larger unconditional bounds on both of the main examples. [Local fields](FIELDS.md) describes reachability and its cost. [New dimension thresholds](PROFILE.md) specify the comparison on larger examples.

**Result.** The strict comparison with the 13 specified rank tests survives a point-nucleus Hamiltonian, the ordinary $1/r$ interaction, a globally minimizing finite-basis closed-shell Hartree–Fock solution and exact Coulomb-metric density fitting in a finite contracted Gaussian basis. The construction is an existence proof. It uses high-kinetic-energy radial functions in hollow shells surrounding the whole nuclear geometry. It gives no evidence for a useful basis, a bound molecule, a semilocal functional, or faster solution of nuclear response equations.

The physical constructions and the rank comparisons below are unconditional. Interpreting the extra tensor bound as an exclusion of an actual network retains [the ATG assumptions of the one-step test](NETWORK.md#from-a-residual-to-a-tensor-constraint). This note reports a paper derivation and no numerical experiment.

## 1. Which matrix needs to be realized?

Keep the notation $P$ for the positive orbital gaps, $A=P^{-1/2}HP^{-1/2}$ and $W=A^{-1}$. For product isometries $L,R$ the target is $Z=L^\mathsf{T}(W-P_0)R$, with denominator $\delta=\|L^\mathsf{T}W\|_F$. The charged correction has the [two orientations](NETWORK.md#layouts-and-controls) with $(s,x,y)=(5,3,5)$. Take $m=15$ occupied and $n=26$ virtual coordinates **after** projection, $D=mn$ and $q=10/26^{1/\sqrt2}<1$.

By [the cutoff calculation](CUTOFF.md#a-separating-example-with-smaller-dimension-15), a target $Z=bI_D$, $b\ne0$, gives zero in all 13 controls and a conditional residual lower bound

$$
\frac{|b|\sqrt D}{\delta}\sqrt{1-q}>0 .
\tag{1}
$$

In fact, at these dimensions the only control with a potentially nontrivial cap is the occupied-pair versus virtual-pair flattening, with cap 50. The crossed caps are 390, the single-leg caps reach each leg dimension, and the two same-type slice caps are 30 while mixed slices reach at least 15. Hence any sum of at most 50 Kronecker products gives zero controls on **every** such product projection.

## 2. What algebraic DF alone permits

With virtual-first indexing define $(\Gamma G)_{ai,bj}=G_{aj,bi}$. For real symmetric DF factors with occupied, transition and virtual blocks $O_t,B_t,V_t$, put $G=\sum_t\operatorname{vec}(B_t)\operatorname{vec}(B_t)^\mathsf{T}$. The same factors produce both terms in [the restricted action, Eq. (2)](STIFFNESS.md#1-the-target-operator). In matrix form, with exchange fraction $a$ and no other kernel,

$$
H-P=4G-a\Gamma G-a\sum_t V_t\otimes O_t.
\tag{2}
$$

**Coulomb only.** For $a=0$, exactly $0\prec W\preceq I$ is possible in this algebraic model. Necessity follows from $G\succeq0$. Conversely take $4G=P^{1/2}(W^{-1}-I)P^{1/2}$ and reshape its Gram factors into transition blocks. For $P_0=I$, the positive target $W-I=I$ is impossible, but $W=I/2$ gives the opposite sign and still separates the tests. A free scalar cancels this example.

For arbitrary $P_0=I_v\otimes D_o$ use 52 virtual orbitals, and let $\Pi$ project onto the differences of the two virtual halves, tensored with the occupied identity. Set $P=I$ and $A=I+2\Pi$. Then $W=I-2\Pi/3$ has diagonal blocks $2I/3$ and off-diagonal blocks $I/3$. Project onto opposite virtual halves. The background vanishes and (1) gives $\sqrt{(1-q)/5}$. Even with exchange $0\le a\le1$ this example uses only rank-one positive semidefinite factors. For a unit virtual difference $v$ and occupied coordinate $i$, the factor $(e_i+v)(e_i+v)^\mathsf{T}$ contributes $(4-2a)(v\otimes e_i)(v\otimes e_i)^\mathsf{T}$ by (2). Scale each factor by $\sqrt{2/(4-2a)}$.

**Arbitrary symmetric target with exchange.** For any $0<a\le1$ and desired symmetric increment $T=H-P$, take

$$
G=\frac{4T+a\Gamma T}{16-a^2}+tI\succeq0
$$

by choosing $t$ large. Since $\Gamma^2=I$, the first two terms of (2) give $T+(4-a)tI$. Factor $G$ as above. Complete each transition block to a positive semidefinite factor with $O_j=r_jI$, $V_j=r_jI$, $r_j\ge\|B_j\|_2$. The remaining scalar excess is $(4-a)t-a\sum_j r_j^2$. Increase a radius until it is nonpositive, then add the missing positive scalar using the rank-one construction on every coordinate pair. This proves surjectivity even with positive semidefinite individual factors. A freely chosen symmetric one-body matrix can enforce the prescribed canonical Fock matrix by subtracting the mean field at the chosen projector. This argument enforces an algebraic pair Gram and shared $J,K$ factors. A fixed point-nucleus core and real-space orbital products require a separate construction.

## 3. Exact point-nucleus construction

**Finite-basis theorem.** Fix any finite geometry with total nuclear charge $2p$, and choose $g>0$ so every nucleus lies strictly inside the sphere of radius $1/g$ in atomic units. Given occupied gaps $g_i\ge g$ for $1\le i\le p$ and any finite list $0<c_a<g$, there exists a finite orthonormal spatial basis with $p$ occupied orbitals and one virtual orbital per $a$, for which the unique global restricted minimizing projector has

$$
H_{ai,bj}=(g_i-c_a)\delta_{ab}\delta_{ij},\qquad
W_{ai,bj}=\frac{g_i}{g_i-c_a}\delta_{ab}\delta_{ij}.
\tag{3}
$$

**Proof.** Use real radial functions $\phi_j(\mathbf r)=u_j(r)/(\sqrt{4\pi}\,r)$ with smooth disjoint compact radial supports outside $1/g$ and $\int |u_j|^2\,dr=1$. All occupied supports precede every virtual support. Order the occupied shells from inside to outside. Let $c_j=\int |u_j(r)|^2/r\,dr$, $T_j=\tfrac12\int |u_j'(r)|^2\,dr$, and $D_{jk}=(jj|kk)$ in the usual Coulomb notation. The symbol $D_{jk}$ here denotes a matrix of Coulomb integrals, distinct from the projected dimension $D$.

The spherical average of $1/|\mathbf r-\mathbf s|$ is $1/\max(r,s)$, by integrating $(r^2+s^2-2rsz)^{-1/2}$ over $-1\le z\le1$ with weight $1/2$. Thus the one-body diagonal is $T_j-2p c_j$ and the Coulomb interaction for two ordered disjoint shells is the outer shell's $c_j$. The Coulomb matrix is positive semidefinite by the representation $1/\max(r,s)=\int_{\max(r,s)}^\infty t^{-2}\,dt$. Every entry is strictly less than $g$. All orbital products between distinct basis functions vanish pointwise.

For the projector $Q_0$ filling the $p$ inner shells, the Fock matrix is diagonal with

$$
\epsilon_i=T_i-2p c_i+2(i-1)c_i+2\sum_{j=i+1}^p c_j+D_{ii},
\qquad \epsilon_a=T_a .
\tag{4}
$$

We can arrange $\epsilon_a=E+g$ and $\epsilon_i=E+g-g_i$ for a common sufficiently large $E$.

* Choose the occupied support intervals strictly between $1/g$ and $\min_a 1/c_a$. For each virtual orbital reserve two narrow intervals bracketing $1/c_a$, outside the occupied shells. All intervals can be disjoint even for repeated $c_a$. Put a normalized smooth bump in each interval. Vary their squared mixing weights to give exactly the prescribed mean inverse radius. The two means strictly bracket $c_a$, so these weights vary continuously when both bumps are narrowed about their centers. Kinetic energy grows without bound under narrowing. Every sufficiently large prescribed $T_a$ is therefore attained.
* For each occupied orbital use one normalized bump in its interval. Shrinking its width sends $T_i$ to infinity while all other terms in (4) remain bounded. Choose $E$ above the finitely many starting requirements, using the uniform bounds $c_i,D_{ii}<g$. Tune the occupied energies from outside to inside by continuity. An inner shape cannot change an already fixed outer energy, since each inner electron contributes just the inverse-radius mean of the outer shell.

For any competing rank-$p$ orthogonal spatial projector $Q$ write $Y=Q-Q_0$ and $y=\operatorname{diag}Y$. The restricted energy, apart from a constant, is $2\operatorname{tr}(hQ)+2\sum_{jk}D_{jk}Q_{jj}Q_{kk}-\sum_{jk}D_{jk}|Q_{jk}|^2$. Consequently

$$
\begin{aligned}
\mathcal E(Q)-\mathcal E(Q_0)
&=2\operatorname{tr}(F_0Y)+2y^\mathsf{T}D_{\rm C}y-\sum_{jk}D_{jk}|Y_{jk}|^2\\
&\ge (g-\max_{jk}D_{jk})\|Y\|_F^2 ,
\end{aligned}
$$

where $D_{\rm C}=(D_{jk})$ and $F_0$ is the Fock matrix in (4). Indeed $2\operatorname{tr}(F_0Y)=2\sum_i g_i(1-Q_{ii})\ge g\|Y\|_F^2$. This proves global uniqueness of the projector. Finally the transition densities vanish, so the induced Coulomb term vanishes, whereas the exchange term on $X_{ai}$ is $-(aa|ii)X_{ai}=-c_aX_{ai}$. This gives (3) with the true gaps. The construction uses full exchange and no XC grid.

## 4. Separations and free backgrounds

**Fixed gap inverse in the full 15 by 26 space.** Use $p=15$, all $g_i=g$ and 26 virtual orbitals with $c_a=g/2$. Equation (3) gives $A=I/2$ and $W=2I$. With $P_0=I$ and no projection this realizes the first cutoff example exactly, with bound $\sqrt{1-q}/2$. A freely fitted scalar $P_0=2I$ removes it. For a nonconstant signed correction with the same control ranks in the algebraic DF model, one may instead use Section 2 with $P=I$, $W=I+\theta(S_v\otimes S_o)$, $0<\theta<1$, and symmetric orthogonal reflections on both legs. This inverse is positive definite and its correction has both signs if the product has both signs. Its product witness gives cosine one. An arbitrary free product in addition to the identity removes that correction.

**The scanned damping model.** Take $p=15$, $g_i=g$ and two groups of 26 virtual orbitals with $c_a=5g/6,g/2$. Then $W=\operatorname{diag}(6I_D,2I_D)$. Use normalized sums of paired virtual coordinates on the left and differences on the right, with the same occupied frame. Every $I_v\otimes D_o$ disappears. This includes a free scalar and the fixed gap inverse. The target is $2I_D$ and $\delta^2=20D$, giving exactly $\sqrt{(1-q)/5}$ in (1). The virtual pairing can be read off the two eigenspaces of the occupied partial trace of $W$. An arbitrary virtual-space factor times the occupied identity would absorb this entire example.

**Both additive backgrounds.** Take 15 occupied orbitals at each gap $g,3g$, retaining the same virtual groups. The table of values of $W$ with virtual groups along rows is

$$
\begin{pmatrix}6&18/13\\ 2&6/5\end{pmatrix}.
$$

Use paired sums on both left legs and differences on both right legs. Every $D_v\otimes I_o+I_v\otimes D_o$ vanishes. The remaining target is $(6-2-18/13+6/5)I_D/4=(62/65)I_D$. The denominator squared is $D$ times the mean of the four squared entries. A single additional free Kronecker product could remove the interaction in this two-by-two table.

**One further arbitrary free product.** There is also a uniform separation when

$$
P_0=D_v\otimes I_o+I_v\otimes D_o+F_v\otimes F_o .
\tag{5}
$$

The background is chosen first. The test can then choose the projection, as required for a necessary condition that holds on every product projection. Use three occupied groups of size $m$ at gaps $g,2g,3g$ and three virtual groups of size $b=2n$ with $c=5g/6,g/2,g/3$. Thus $p=45$ and there are 156 virtual orbitals. Let

$$
w_j(c)=\frac{(j+1)g}{(j+1)g-c},\qquad
f_j(c)=\frac{w_0(c)-w_j(c)}2\quad(j=1,2).
$$

For each $j$ the occupied sum and difference of groups $0,j$ yield the virtual contrast $\operatorname{diag}(f_j)\otimes I_b$, where $f_j$ is evaluated at the three specified radii via their $c$ values. These two column vectors together with the constant column are independent. Indeed $2f_1=(30/7,2/3,3/10)^\mathsf{T}$ and $2f_2=(60/13,4/5,3/8)^\mathsf{T}$. Write $u=(1,1,1)^\mathsf{T}/\sqrt3$, $L_0=u\otimes I_b$ and

$$
h_j=(I-uu^\mathsf{T})\operatorname{diag}(f_j)u,\qquad
\sigma=\sigma_{\min}([h_1\ h_2])>0,\qquad
\mathcal S=(\operatorname{ran}L_0+\operatorname{ran}F_v^\mathsf{T}L_0)^\perp.
$$

The space $\mathcal S$ has dimension at least $b$. Left virtual frames inside $\operatorname{ran}L_0$ and right virtual frames inside $\mathcal S$ annihilate the last product in (5) and the occupied damping. The occupied sum and difference annihilate the virtual damping.

Set $M_j=\Pi_{\mathcal S}(h_j\otimes I_b)$. Since $h_1,h_2$ span $u^\perp$, $\sum_j M_jM_j^\mathsf{T}\succeq\sigma^2\Pi_{\mathcal S}$. One $M_j$ has at least $n$ singular values at least $\tau=\sigma/\sqrt2$. Otherwise there is a unit vector in $\mathcal S$ orthogonal to both lists of the first $n-1$ left singular vectors, contradicting the sum bound.

For this $j$ let $M_j r_i=s_i l_i$ be the first $n$ singular pairs. Take the left virtual columns $L_0r_i$. For the right columns use

$$
(\tau/s_i)l_i+\sqrt{1-(\tau/s_i)^2}\,l'_i ,
$$

where the $l'_i$ form an orthonormal list in $\mathcal S$ orthogonal to all selected $l_i$. There is room because $\dim\mathcal S\ge2n$. By construction the projected contrast is $\tau I_n$. Together with the occupied legs this gives $Z=\tau I_D$, uniformly in (5). Since $\|W\|_2=6$, (1) is at least $\tau\sqrt{1-q}/6$. On every product projection of these dimensions the 13 controls vanish, because $W-P_0$ is a sum of at most six Kronecker products.

Allowing an arbitrary free **pairwise diagonal** in the displayed shell coordinates would remove (3) itself. The claim for (5) concerns a fixed background chosen before the diagnostic projection. Permitting a fresh fit on each projected block would change the quantifiers.

## 5. Transfer to finite contracted Gaussians with exact fitting

For each smooth compactly supported radial orbital above, write $y=\exp(-\beta r^2)$ with fixed $\beta>0$ and $\phi(r)=y h(y)$. The function $h$ extends smoothly by zero near both endpoints of $[0,1]$. Approximate $h'$ uniformly by polynomials and integrate, matching the constant at zero. This gives polynomials $p$ approximating $h$ and $h'$ simultaneously by $p$ and $p'$. Then $yp(y)$ is a finite contraction of concentric primitive $s$ Gaussians. For a uniform $C^1$ error $\varepsilon$, the errors of the orbital and its spatial gradient are bounded by $C\varepsilon(1+r)e^{-\beta r^2}$.

Keep only the specified number of contracted orbitals. Their overlap tends to the identity, so symmetric orthonormalization tends to the identity as well. All one- and two-body integrals converge by the Gaussian bounds and local integrability of the Coulomb singularities. The resulting restricted energies converge uniformly on the compact space of rank-$p$ projectors. Every sequence of global minimizers therefore approaches the unique shell projector. The Fock matrices converge there and the occupied–virtual gap stays positive. In frames transported continuously to the limiting occupied and virtual spaces, the gap operator is $X\mapsto F_{vv}X-XF_{oo}$. Its positive inverse square root and the response inverse are continuous. Consequently $W$ converges in these frames. Canonicalization acts by separate orthogonal changes on the two legs, which can be absorbed into the product projections. No choice of individual eigenvectors at an internal degeneracy is needed.

For the scanned damping example, the two separated clusters of the occupied partial trace also converge as subspaces. Pairing any orthonormal bases of these clusters by sums and differences still gives $Z\to2I_D$. For (5), choose the Section 4 frames using the actual background expressed in the transported coordinates. They kill that background exactly, and the target differs from $\tau I_D$ by at most $\sqrt D\|W_{\rm Gaussian}-W_{\rm shell}\|_2$ in Frobenius norm, uniformly over backgrounds. The same norm bound controls the change in $\delta$. Each elementary distance is continuous and tends to zero, whereas the conditional distance using the identity witness stays strictly positive. In fact on any product projection the projected shell tensor with the same background is a feasible comparison for each rank relaxation. This also bounds their distances uniformly when the background coefficients are large. Thus some **finite** contractions already give strict separation.

Finally every product of two contracted orbitals lies in the span of primitive $s$ Gaussians whose exponents are sums of two primitive exponents. Use all distinct such sums as the auxiliary basis. The Coulomb metric is positive definite on this independent finite span, so Coulomb-metric projection reproduces every product exactly, for both $J$ and $K$. In the Gaussian models each occupied–virtual product is a nonzero analytic function, hence has strictly positive Coulomb self-energy. The induced Coulomb term is therefore present, even though it vanishes in the shell limit. There is no screening, rank deletion or floating-point threshold in this statement. The contraction lengths and conditioning could be prohibitive.

**Physical scope.** The one-step test ranges over arbitrary symmetric one-body perturbations, including nonlocal ones. In the disjoint-shell limit every multiplicative perturbation has zero occupied–virtual block. This highlights how little the uniform exclusion alone implies about a nuclear perturbation. The examples have full exchange and no local XC term, so both signed XC records in [the moment problem](SIGNED.md#1-information-supplied-by-a-grid-sweep) vanish. They do not show that arbitrary independent signed-moment completions can come from physical grids. No claim is made for standard molecular or auxiliary bases, chemically accurate energies, or observed vibrational frequencies.
