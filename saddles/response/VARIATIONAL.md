# Residual correction for a block of nuclear Hessian entries

29 December 2026 · Electronic response at a molecular saddle or minimum · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

**Question.** Can a low-accuracy orbital response solve give a more accurate nuclear Hessian without another induced-potential evaluation? For real closed-shell RHF or RKS, the answer is yes if the solver keeps the trial response at which it evaluates its last induced potential. In the normalization of PySCF 2.15.1, subtract $4X^\mathsf{T}R$ from the **ordered** relaxation contribution, where $X$ contains the virtual rows of the trial response and $R=B-HX$ is its unpreconditioned residual. The resulting error relative to the exactly solved response is

$$
K_{\rm var}-K_* = 4R^\mathsf{T}H^{-1}R .
\tag{1}
$$

This is a matrix identity. A positive electronic response operator makes the error positive semidefinite even at a nuclear saddle. The sign alone gives no numerical error bar. A lower bound on electronic stiffness or an equivalent inverse estimate is needed for that.

**Status and scope.** The results below are algebraic, in exact arithmetic for the specified discrete model. The last section separates errors in that model and in its evaluation. No timing, electronic-structure calculation or numerical verification is reported here. The variational second derivative and its relaxation Schur complement have a long history. See Helgaker and Almlöf, [*Int. J. Quantum Chem.* **26**, 275–291 (1984), Eqs. (36)–(38)](https://trygvehelgaker.no/Publications/IntJQuantumChem_026_275_1984.pdf#page=9), for the perturbation-dependent basis and MCSCF setting. Here we derive the factors for the restricted implementation, identify which stored iterate can be used and give blockwise error bounds and a refinement using cached actions.

## 1. Coordinates, overlap and the electronic operator

Fix a smooth finite-basis energy at a stationary electronic solution with occupations 2 and 0. Nuclear stationarity is unnecessary. Let $C=[C_o,C_v]$ be real canonical orbitals in the retained space, $C^\mathsf{T}SC=I$, with diagonal orbital energies $\epsilon$ and occupied block $\epsilon_o$. Row subscripts $o,v$ below mean selection by occupation, irrespective of ordering. We assume the differentiated orbital space and constraints are those of the specified model. A changing discarded basis space may require additional derivatives.

For a Cartesian component $\mu$ (in bohr) let $h_\mu$ be the symmetric AO Fock derivative at fixed AO density and $S_\mu$ the **full** overlap derivative. The latter includes derivatives on both AO indices. Define

$$
s_\mu=C^\mathsf{T}S_\mu C_o,\qquad
b_\mu=C^\mathsf{T}h_\mu C_o-s_\mu\epsilon_o,\qquad
(D_\mu)_o=-\tfrac12(s_\mu)_o,\quad (D_\mu)_v=0 .
$$

Write $U_\mu=D_\mu+E X_\mu$ for the MO coefficients of the occupied orbital derivative $d_\mu=C U_\mu$. Here $E$ embeds a virtual-by-occupied matrix by filling occupied rows with zeros. This choice of $D$ enforces differentiated orthonormality in the symmetric occupied gauge. **Stacking convention.** Flatten each MO-by-occupied or virtual-by-occupied matrix into one column per perturbation. For example, $(b^\mathsf{T}U)_{\mu\nu}=\operatorname{tr}(b_\mu^\mathsf{T}U_\nu)$. All norms of stacked arrays are spectral unless specified. The units of $U,b,H,K$ are respectively $\mathrm{bohr}^{-1}$, $E_h/\mathrm{bohr}$, $E_h$ and $E_h/\mathrm{bohr}^2$.

Let $\mathcal R$ be the fixed-geometry derivative of the AO Fock matrix with respect to the spin-summed density, self-adjoint on symmetric matrices in the Frobenius product. Put

$$
\begin{aligned}
\delta P(U)&=2\big[(CU)C_o^\mathsf{T}+C_o(CU)^\mathsf{T}\big],\\
\mathcal V(U)&=C^\mathsf{T}\mathcal R[\delta P(U)]C_o,\\
\mathcal L U&=\epsilon U-U\epsilon_o+\mathcal V(U),\\
H&=E^\mathsf{T}\mathcal L E,\qquad B=-E^\mathsf{T}(b+\mathcal L D),\\
F_U&=b+\mathcal L U,\qquad R=-E^\mathsf{T}F_U=B-HX .
\end{aligned}
\tag{2}
$$

The same linear map acts on every column. In particular the full density induced by $D$ enters the right-hand side. Since

$$
\langle U,\mathcal V(W)\rangle_F
=\tfrac14\langle\delta P(U),\mathcal R[\delta P(W)]\rangle_F ,
$$

$\mathcal L$ and $H$ are self-adjoint. Differentiating the occupied eigenvalue equation and projecting onto the retained orbitals gives $(F_U)_v=0$ at the exact response and the occupied multiplier derivative $e^{(1)}=(F_U)_o$. The latter includes the commutator $\epsilon_o D_o-D_o\epsilon_o$. These conventions agree with [the RHF response builder](https://github.com/pyscf/pyscf/blob/v2.15.1/pyscf/hessian/rhf.py#L286-L361) and [the overlap-dependent CPHF solver](https://github.com/pyscf/pyscf/blob/v2.15.1/pyscf/scf/cphf.py#L109-L151).

For a real occupied–virtual rotation the first energy variation is $4\langle C_v^\mathsf{T}F_{\rm AO}C_o,\delta X\rangle_F$. Differentiating at the canonical solution gives the rotation Hessian $4H$. Thus $H$ in (1) uses the CPHF normalization. A code using the full rotation Hessian must rescale both the operator and its right-hand side.

## 2. Ordered contraction and proof of (1)

Let $K_p$ denote the symmetric output of the consistent partial Hessian routine. One may add the nuclear repulsion Hessian to it throughout. With matched $U$ and $e^{(1)}=(F_U)_o$, the three ordered contractions in [PySCF 2.15.1, hessian/rhf.py, lines 65–86](https://github.com/pyscf/pyscf/blob/v2.15.1/pyscf/hessian/rhf.py#L65-L86) read

$$
\begin{aligned}
K_{\rm ord}
 &= K_p+4b^\mathsf{T}U-2s_o^\mathsf{T}e^{(1)}
  = K_p+4(b^\mathsf{T}U+D^\mathsf{T}F_U),\\
K_{\rm var}
 &= K_{\rm ord}-4X^\mathsf{T}R\\
 &= K_p+4\big[b^\mathsf{T}U+U^\mathsf{T}b+U^\mathsf{T}\mathcal L U\big].
\end{aligned}
\tag{3}
$$

Here $s_o$ stacks the occupied rows of $s_\mu$. The factor 4 includes double occupancy and the transpose term. The second equality for $K_{\rm var}$ follows from $U^\mathsf{T}F_U=D^\mathsf{T}F_U-X^\mathsf{T}R$. Equation (3) is symmetric for every trial $X$. It needs neither a separate $\mathcal V(D)$ evaluation nor a separately stored $e^{(1)}$.

**Proof.** Define $K_0=K_p+4(b^\mathsf{T}D+D^\mathsf{T}b+D^\mathsf{T}\mathcal LD)$. Expanding (3) gives

$$
K_{\rm var}=K_0+4(X^\mathsf{T}HX-X^\mathsf{T}B-B^\mathsf{T}X).
$$

For invertible $H$ the exact solution $X_*=H^{-1}B$ gives $K_*=K_0-4B^\mathsf{T}H^{-1}B$. Completing the square gives $4(X-X_*)^\mathsf{T}H(X-X_*)$, hence (1). In contrast, $K_{\rm ord}-K_*=4B^\mathsf{T}H^{-1}R$. Even for a scalar $H=B=1$ and $X=1-\eta$ the ordered error is $4\eta$ and the corrected error is $4\eta^2$. Symmetrizing the ordered result alone retains this linear error.

**Gauge.** The symmetric choice above is convenient. Adding a skew occupied block $\Omega$ changes no density. Also $(F_U)_o=C_o^\mathsf{T}h_\mu C_o-\{(s_\mu)_o,\epsilon_o\}/2+\mathcal V(U)_o$ in the symmetric gauge, where $\{A,B\}=AB+BA$. This matrix and $\epsilon_o\Omega-\Omega\epsilon_o$ are symmetric. Pairing either with a skew matrix gives zero. Expansion of (3) therefore leaves $K_{\rm var}$ unchanged under such additions. An arbitrary error in the **symmetric** part of $U_o$ violates the constraint and is outside (1).

## 3. Recovering a matched residual without an additional action

In [scf/cphf.py, lines 137–146](https://github.com/pyscf/pyscf/blob/v2.15.1/pyscf/scf/cphf.py#L137-L146), the solver resets the occupied rows, evaluates the induced potential and then **overwrites the virtual rows**. Write $U^-$ for the input to that evaluation and $U^+$ for the returned response. With $\Delta_{ai}=\epsilon_a-\epsilon_i$ and $t=b+\mathcal V(U^-)$, the final operations give

$$
X^+_{ai}=-t_{ai}/\Delta_{ai},\qquad
e^{(1)}=(F_{U^-})_o,\qquad
R^-=-t_v-\Delta\odot X^-=\Delta\odot(X^+-X^-).
\tag{4}
$$

The quotient requires nonzero denominators. The direct formula $-t_v-\Delta\odot X^-$ makes sense even if some denominators vanish. The solver's level shift cancels in the physical residual.

1. Save $X^-$ **by value** before the overwrite. Use the reset occupied rows and the last potential already computed at $U^-$. Accumulate (3) with $U^-$, or pass $CU^-$ with the returned multiplier to the ordered contraction and subtract $4(X^-)^\mathsf{T}R^-$.
2. If the ordered contraction already used $CU^+$ and the returned multiplier, its conversion to $K_{\rm var}(U^-)$ requires **both** subtractions

   $$
   4b_v^\mathsf{T}(X^+-X^-)+4(X^-)^\mathsf{T}R^- .
   $$

   Only the first term of the ordered contraction changed, since the multiplier still uses $U^-$. The returned arrays alone do not in general record the missing trial point.
3. Correct the ordered $3\times3$ atom blocks **before** copying each off-diagonal transpose. For an already mirrored result, use the original lower atom blocks, correct them in that orientation and mirror again. The diagonal atom blocks use all nine entries. Subtracting an unsymmetrized correction from an already mirrored matrix need not implement (3).

For direct assembly, use arrays of shape $(n_{\rm rhs},n_{\rm mo},n_o)$ prior to flattening. The following is pseudocode for the last action. The contraction $A^\mathsf{T}B$ in (3) becomes a product of arrays with the right-hand sides along rows.

~~~python
# U is the matched trial after the occupied-row reset
# VU is the last fvind(U) already evaluated by the solver
gap = eps[:, None] - eps_o[None, :]
b = h1mo - s1mo * eps_o
F_U = b + (gap * U + VU)
R = -F_U[:, viridx, :]
rows = lambda A: A.reshape(A.shape[0], -1)
Kvar = Kpartial + 4 * (rows(b) @ rows(U).T + rows(U) @ rows(F_U).T)
~~~

Here the nuclear axes of $K_p$ have already been arranged as $(\text{atom},x;\text{atom},y)$ and flattened. If response columns arrive in batches, pair each new batch with stored columns for the cross blocks. No extra induced-potential call is needed. Storage and contractions still have a cost. A solver tolerance or a norm of preconditioned Krylov coefficients cannot replace (4).

## 4. Bounds and refinement with cached directions

**Proved for a stable electronic branch.** Suppose $0<mP\preceq H\preceq MP$ for a known positive definite $P$ on the virtual response space. Then

$$
\frac4M R^\mathsf{T}P^{-1}R
\preceq K_{\rm var}-K_*
\preceq \frac4m R^\mathsf{T}P^{-1}R .
\tag{5}
$$

This follows by inversion and congruence in (1). Either bound can be used alone if only its stiffness inequality is available. For a chosen nuclear direction $z$, the upper error is $4\|P^{-1/2}Rz\|^2/m$. The largest eigenvalue of the small upper matrix bounds every ordered nuclear eigenvalue shift in the same coordinates by the min–max principle. Apply any fixed mass weighting and vibrational projection by congruence first. A sufficient index-one test on that projected space is $\lambda_1(K_{\rm var})<0$ and $\lambda_2(K_{\rm var}-4R^\mathsf{T}P^{-1}R/m)>0$, in increasing order.

**Proved refinement.** Let $W$ have independent columns in the virtual response space and suppose $J=HW$ has been retained. With $G=W^\mathsf{T}J$ and $Y=G^{-1}W^\mathsf{T}R$ define

$$
\begin{aligned}
X_2&=X+WY,& R_2&=R-JY,\\
K_2&=K_{\rm var}-4(R^\mathsf{T}W)G^{-1}(W^\mathsf{T}R).
\end{aligned}
\tag{6}
$$

If $H\succ0$, then $G\succ0$. Expanding (3) at $X+WY$ gives the change $4(Y^\mathsf{T}GY-Y^\mathsf{T}W^\mathsf{T}R-R^\mathsf{T}WY)$. Completing this smaller square proves (6) and

$$
K_{\rm var}\succeq K_2\succeq K_*,
\qquad W^\mathsf{T}R_2=0,\qquad K_2-K_*=4R_2^\mathsf{T}H^{-1}R_2.
$$

Thus $K_{\rm var}-K_2$ gives a computable lower bound on the remaining error of the **original** trial even when no $M$ is known. The improvement vanishes for $W^\mathsf{T}R=0$, as can happen for a Galerkin solve. Dropping dependent directions preserves the proof on the retained subspace. If the cache is empty take $K_2=K_{\rm var}$. A positive $G$ by itself certifies only the sampled subspace.

Two ways to obtain matched columns without further operator evaluations are useful.

* For two trials of the same right-hand side with identical occupied rows, take $W=X_a-X_b$ and $J=R_b-R_a$. More generally, combine cached inputs and outputs linearly so that the **combined occupied input is zero**.
* In the [inner preconditioned action](https://github.com/pyscf/pyscf/blob/v2.15.1/pyscf/scf/cphf.py#L124-L131) let $\sigma$ be the fixed level shift. Its virtual output is $y=(\mathcal V(U)_v-\sigma X)/(\Delta+\sigma)$ entrywise. For a combination with zero occupied input and virtual input $W$, recover $J=(\Delta+\sigma)\odot(W+y_{\rm comb})$. Combining virtual outputs while leaving an uncontrolled occupied input contaminates $J$.

**Projected blocks.** For two fixed nuclear direction matrices $A,Q$, project $b,D$ to $bA,DA$ and $bQ,DQ$ and compute matched trial blocks $U_A,U_Q$. The mixed block

$$
K_{AQ}=A^\mathsf{T}K_pQ+4\big[(bA)^\mathsf{T}U_Q+U_A^\mathsf{T}(bQ)+U_A^\mathsf{T}\mathcal L U_Q\big]
$$

has error $4R_A^\mathsf{T}H^{-1}R_Q$ relative to $A^\mathsf{T}K_*Q$, by applying (1) to the concatenation. A projected square block requires only the projected right-hand sides. A single trial for $q$ gives quadratic accuracy for $q^\mathsf{T}K_*q$. To obtain the same product-of-errors guarantee for a whole column $K_*q$ one must supply the corresponding left responses or equivalent information.

## 5. Occupied-column implementation and derivative consistency

In AO coordinates put $d_\mu=CU_\mu$ and let $F_{\rm AO}$ be the unperturbed Fock matrix. Define

$$
g_\mu=h_\mu C_o-S_\mu C_o\epsilon_o,\qquad
\ell_\mu=F_{\rm AO}d_\mu-Sd_\mu\epsilon_o+\mathcal R[\delta P(U_\mu)]C_o .
$$

Then $C^\mathsf{T}g_\mu=b_\mu$ and $C^\mathsf{T}\ell_\mu=\mathcal L U_\mu$. Applying (3) gives

$$
\begin{aligned}
K_{\rm var}&=K_p+4(g^\mathsf{T}d+d^\mathsf{T}g+d^\mathsf{T}\ell),\\
(R^\mathsf{T}R)_{\mu\nu}
&=\operatorname{tr}\big[(g_\mu+\ell_\mu)^\mathsf{T}
(CC^\mathsf{T}-C_oC_o^\mathsf{T})(g_\nu+\ell_\nu)\big].
\end{aligned}
\tag{7}
$$

For square complete $C$, $CC^\mathsf{T}=S^{-1}$. With deleted AO combinations use the retained-space $CC^\mathsf{T}$. The response contraction uses $n_o$ right columns of each differentiated Fock term and of each induced potential. It never needs a virtual–virtual derivative block. It still requires a correct $K_p$, the action of the unperturbed Fock matrix or its canonical energies, and the virtual projection for a residual bound.

**Density fitting.** With symmetric metric-whitened three-index factors $L_t$, a symmetric density increment $D'$ and global hybrid coefficient $a$, the restricted Coulomb and exchange response is $J[D']-\tfrac12 aK[D']$. Its right actions are

$$
J[D']C_o=\sum_t\langle L_t,D'\rangle_F L_t C_o,\qquad
K[D']C_o=\sum_t L_t D'(L_t C_o).
$$

For $D'=\delta P(U)$, use $D'Z=2[d(C_o^\mathsf{T}Z)+C_o(d^\mathsf{T}Z)]$. Each exchange term is self-adjoint as a map of $D'$, and the Coulomb map is positive semidefinite. For range separation include the corresponding long-range exchange with coefficient $\alpha-a$ or the equivalent short- and long-range decomposition when these represent the same fitted operator. Geometry derivatives at fixed AO density must also differentiate both factors, including the dependence on the auxiliary basis and its metric. A frozen fitting metric changes the model. See [DF-RHF first derivatives, lines 378–473](https://github.com/pyscf/pyscf/blob/v2.15.1/pyscf/df/hessian/rhf.py#L378-L473) and [DF-RKS partial Hessian and first derivatives, lines 37–136](https://github.com/pyscf/pyscf/blob/v2.15.1/pyscf/df/hessian/rks.py#L37-L136).

**XC quadrature.** For a smooth grid energy written in density features linear in the AO density, the fixed-geometry kernel has the form $\mathcal R_{\rm xc}=\mathcal A^*\mathcal F\mathcal A$. Here $\mathcal A$ maps a density increment to feature increments and $\mathcal F$ is the full symmetric Hessian of the weighted point energies in those features. If the chosen intermediate features are nonlinear, include their second chain-rule terms. Position and weight derivatives of the moving grid enter $h_\mu$ and $K_p$ through the corresponding mixed and explicit second derivatives. They do not enter the fixed-geometry density derivative. All three pieces must differentiate the same energy, including any nonlocal terms, with compatible screening, grid selection and rank truncation.

This consistency requires attention in version 2.15.1. [CPU RKS](https://github.com/pyscf/pyscf/blob/v2.15.1/pyscf/hessian/rks.py#L2117-L2130) inherits the RHF contraction. The [CPU DF-RKS routines](https://github.com/pyscf/pyscf/blob/v2.15.1/pyscf/df/hessian/rks.py#L37-L119) raise an exception for enabled grid response. The [ground-state response builder](https://github.com/pyscf/pyscf/blob/v2.15.1/pyscf/scf/_response_functions.py#L45-L118) can select `second_grids` before the SCF grids. A calculation targeting the moving-grid energy needs consistent explicit derivatives and a density kernel on that same reference quadrature. Formula (1) cannot repair a mismatch between them.

**Optional sufficient stiffness test.** For the Coulomb, exchange and linear-feature XC model just described, let $\delta=\min_{ai}\Delta_{ai}$. For each exchange channel $c$ take its coefficient $a_c$ and symmetric factors $L_{ct}$. Let $\chi:X\mapsto\mathcal A[\delta P(EX)]$ and $\mathcal F_-$ be the positive semidefinite negative part of $\mathcal F$. Then

$$
H\succeq
\left[
\delta-\sum_c |a_c|\sum_t\|C^\mathsf{T} L_{ct} C\|_2^2
-\tfrac14\|\mathcal F_-^{1/2}\chi\|_2^2
\right] I .
\tag{8}
$$

Indeed, in MO coordinates the density increment is the symmetric off-diagonal block matrix with blocks $2X$ and $2X^\mathsf{T}$, of squared Frobenius norm $8\|X\|_F^2$. In the quadratic form of $H$, the exchange prefactor is $-a_c/8$ by (2). Cauchy–Schwarz bounds each exchange term by the stated norm contribution. Retain the negative part of the XC form divided by four and drop the nonnegative Coulomb term. This proves (8). A bound on $\|S^{-1/2}L_{ct}S^{-1/2}\|_F$ also bounds the corresponding MO norm by orthonormal compression. These global estimates can be costly or too pessimistic to be positive. They are optional inputs to (5) and are not available for free from the occupied actions.

## 6. What a low-precision calculation can certify

**Error in the last action.** Let $\widehat F_U=F_U+N$ at the same trial $U$, with exact $b,D,K_p$ for now. Assemble the symmetric part of (3) using $\widehat F_U$ and write $\widehat R=-(\widehat F_U)_v$. With $H\succeq mI$,

$$
-\tau I\preceq \widehat K_{\rm var}-K_*
\preceq \left[\tau+\frac4m(\|\widehat R\|+\|N_v\|)^2\right]I,
\qquad \tau=4\|U\|\|N\|.
\tag{9}
$$

Indeed, the assembly changes by $4\operatorname{sym}(U^\mathsf{T}N)$, where $\operatorname{sym}(T)=(T+T^\mathsf{T})/2$, and the exact residual is $\widehat R+N_v$. An independent norm bound on contraction roundoff can be added to $\tau$. In particular the occupied part of the action error can affect the Hessian even when the virtual residual vanishes. Accurate accumulation and a reliable final action matter more than a small printed solver tolerance. If the cached actions in (6) are inaccurate, the exact monotonicity claim does not automatically transfer. One can instead apply (9) to the resulting trial with a budget for its combined action error.

**Nonstationary reference or changed derivative model.** Equations (1)–(7) solve a frozen algebraic response problem even if its inputs were produced by an unconverged SCF calculation. Identifying $K_*$ with the physical derivative of a stationary electronic branch requires stationarity. To compare two models, transport them to common coordinates. Suppose the true target has $H\succeq mI$ and known bounds

$$
\|\widehat K_0-K_0\|\le d_0,\qquad
\|\widehat B-B\|\le d_B,\qquad
\|\widehat H-H\|\le d_H .
$$

For a trial $X$ and the frozen-model residual $\widehat R=\widehat B-\widehat H X$, (9) holds with the replacements

$$
\tau=d_0+8\|X\|d_B+4\|X\|^2d_H,
\qquad \|N_v\|\ \longleftarrow\ d_B+d_H\|X\| .
\tag{10}
$$

This follows by subtracting the two expanded quadratics in Section 2 at the same $X$ and bounding their residual difference. Additional evaluation errors can be added to the corresponding two budgets. Even a zero response residual leaves the model error. Obtaining $d_0,d_B,d_H$ from an SCF stopping rule is a separate problem. For example, in a common orbital chart, a verified strong convexity constant $\gamma>0$ along the segment to a known stationary point bounds the distance to it by the gradient norm divided by $\gamma$, by integration of the Hessian on that segment. Lipschitz constants for the three transported inputs would then supply such budgets. Neither the segment condition nor those constants follow from the orbital gap.

**Counterexample and degeneracies.** In an abstract two-dimensional response space let the gap operator be $I$, $H=\operatorname{diag}(1,\varepsilon)$, $B=(1,r)^\mathsf{T}$, $X=(1,0)^\mathsf{T}$, and $W=(1,0)^\mathsf{T}$ with $r\ne0$. The sampled action, the positive projected matrix $G=1$, the gap and the residual $(0,r)^\mathsf{T}$ are independent of $\varepsilon$. Yet the corrected error is $4r^2/\varepsilon$, unbounded as $\varepsilon\downarrow0$ and negative for $\varepsilon<0$. This is a self-adjoint linear-response counterexample, without a claim of realization by a particular functional. A singular positive semidefinite $H$ admits the algebraic version of (1) with $H^\dagger$ when every column of $B$ is in its range. The value is then independent of the null-space component of a solution. A differentiable stationary branch at a degeneracy still needs separate justification. Fractional occupations, unrestricted spin, complex orbitals and discontinuous grid or fitting changes require their own response equations.
