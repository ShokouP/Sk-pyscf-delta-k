# Electronic guesses for paired nuclear displacements

29 December 2026 · Molecular Hessians · Literature, derivations and proposed controls

The negative-side orbital predictor is an exact specialization of a published Grassmann extrapolation formula. Its use between two opposed molecular displacements is an implementation choice. The empirical question is whether this choice, combined with an electronic response operator shared across geometries, reduces the cost of obtaining an accurate vibrational Hessian. This note contains no timings or electronic-structure calculations.

## 1. The closest electronic extrapolation

For a unit Cartesian direction $d$, write $R(t)=R_0+td$, with $t$ in bohr. Assume real closed-shell orbitals, fixed atom and atomic-orbital (AO) ordering, positive definite overlap $S(t)$, fixed occupied rank $r$ and one smoothly continued electronic solution. In a common labeling of the symmetric Löwdin frames, define

$$
C(t)=S(t)^{1/2}C_{\rm AO,occ}(t),\quad
C(t)^\top C(t)=I_r,\quad P(t)=C(t)C(t)^\top .
$$

$P$ is the rank-$r$ projector. The spin-summed closed-shell density in this frame is $2P$. Write $P_0=P(0)$, $C_+=C(h)$ and $J=2P_0-I$ for $h>0$. The proposed initial occupied frame and projector at $-h$ are

$$
\widehat C_-=JC_+=2C_0(C_0^\top C_+)-C_+,\qquad
\widehat P_-=JP(h)J .
$$

Transform the guess back with $S(-h)^{-1/2}$. An independent change of occupied orbital gauge on either side does not change $\widehat P_-$. Identifying Löwdin frames by index assumes consistent labels and axes through the stencil. Changing the retained AO rank or reorienting individual geometries requires an explicit alignment or a fresh guess.

**Published geometry.** [Hüper and Silva Leite (2023), Remark 2, Eqs. (17)–(22)](https://doi.org/10.3390/math11163545) identify the Grassmann symmetry at $P_0$ with conjugation by $I-2P_0$. Negating both factors leaves this conjugation unchanged. Since $J^\top J=I$, the predicted frame is orthonormal without a separate orthogonalization in exact arithmetic.

**Published electronic method and specialization.** [Polack et al. (2021)](https://doi.org/10.1021/acs.jctc.1c00751) use a tangent-space representation to extrapolate densities for Born–Oppenheimer dynamics. [Pes et al. (2023)](https://doi.org/10.1021/acs.jpclett.3c02098) give the decisive formula in [QTR G-Ext, p. 2, Eq. (3)](https://arxiv.org/pdf/2307.05653#page=2). They work with Löwdin projectors and a fixed reference for an MD trajectory. As a specialization, choose a fresh reference $P_0$ for each pair, order the records as $+h,0,-h$, and take history length $q=2$. With $\Gamma(t)=\operatorname{Log}_{P_0}P(t)$ the prediction becomes

$$
\widehat\Gamma(-h)=-\Gamma(h)+2\alpha_1\Gamma(0)=-\Gamma(h).
$$

No fitted coefficient survives. On a neighborhood where the logarithm is single-valued, the exponential of this negative tangent gives $JP(h)J$. Indeed a Grassmann geodesic through $P_0$ is $e^{sK}P_0e^{-sK}$ for a skew matrix $K$ off-diagonal relative to $P_0$. Then $JKJ=-K$, so conjugation reverses $s$. The two-frame product above implements this particular prediction without a logarithm or singular value decomposition. The product stays defined at the cut locus, where the local logarithm argument no longer gives a unique tangent.

The [2025 geometry-optimization study](https://doi.org/10.1021/acs.jctc.4c01417) and [Song and Lao (2026), abstract](https://doi.org/10.1039/D6CP01718E) also apply Grassmann extrapolation across optimization steps. Their application establishes precedent for changing molecular geometries. A controlled paired-displacement comparison must fix the stencil, SCF target and evaluation order.

**Local accuracy, deduction.** For a twice continuously differentiable projector path, differentiating $P^2=P$ at zero gives $P_0P'_0+P'_0P_0=P'_0$ and $P_0P'_0P_0=0$. Hence $JP'_0J=-P'_0$. Taylor expansion gives

$$
\widehat P_- -P(-h)
=\tfrac12 h^2(JP''_0J-P''_0)+o(h^2).
$$

Thus the reflected guess has second-order projector error. Exact reversal holds along a constant-speed geodesic. The true self-consistent path can curve away from that geodesic. This estimate assumes exact input projectors and does not bound the number of SCF iterations or certify state selection near an orbital crossing.

## 2. What to reuse across a gradient stencil

- **Independent center restarts.** [geomeTRIC, normal_modes.py, lines 171–181](https://github.com/leeping/geomeTRIC/blob/master/geometric/normal_modes.py#L171-L181) evaluates the central gradient and passes the same scratch source to both displaced calculations. The [Q-Chem interface, lines 1483–1501 and 1568–1572](https://github.com/leeping/geomeTRIC/blob/master/geometric/engine.py#L1483-L1572) handles reading the SCF guess and copying the saved calculation. The effect depends on the chosen engine. In the [xTB calculator, hessian and hessian_point](https://github.com/grimme-lab/xtb/blob/main/src/type/calculator.f90), each sign receives its own copy of the center restart. This is a useful low-cost baseline with independent signs.
- **Opposite-side prediction.** Use the same positive-side calculation as for center restarts, then initialize the negative side from its converged projector and the center. Record whether the two signs now have to run serially. Reversing the order tests sensitivity to the first solution. If an exact symmetry already produces the other gradient, omit that displaced solve in every applicable baseline.
- **Richardson sampling.** For $g(t)=\nabla_R E(R(t))$ let $D(h)=[g(h)-g(-h)]/(2h)$. The two-level estimate $[4D(h/2)-D(h)]/3$ is the [Psi4 five-point gradient stencil, lines 956–960](https://github.com/psi4/psi4/blob/master/psi4/driver/driver_findif.py#L956-L960) with inner spacing $h/2$. It cancels the $h^2$ term and has error $O(h^4)$ for $g\in C^5$. If each gradient has norm error at most $\delta$, the absolute coefficient sum gives an additional bound $3\delta/h$, compared with $\delta/h$ for $D(h)$. Here gradients are in hartree/bohr and Hessian actions in hartree/bohr². [Bandi and Marianetti, §III](https://doi.org/10.1103/PhysRevB.107.174302) use multiple spacings and a quadratic error fit for bundled measurements. Their fit uses more samples than this two-level stencil.

**A half-step comparison, proposed and untested.** Given converged projectors at $0,\pm h$, form

$$
Y_\pm=
\left[\tfrac34P_0+\tfrac38P(\pm h)-\tfrac18P(\mp h)\right]C_0 .
$$

Orthonormalize the $r$ columns and use them as the occupied guess for $\pm h/2$. The coefficients interpolate constants, linear terms and quadratic terms at the corresponding half step. For $P\in C^3$, $Y_\pm=P(\pm h/2)C_0+O(h^3)$. The comparison matrix has smallest singular value tending to one and spans the exact occupied space for sufficiently small $h$. The map $Y\mapsto Y(Y^\top Y)^{-1}Y^\top$ is smooth there, so the guessed projector has error $O(h^3)$. Each projector action can use its occupied factors. The interpolated matrix in brackets itself need not be a projector. This comparison uses no additional electronic solutions beyond the Richardson stencil and permits parallel inner signs once both outer signs are available.

## 3. Response at the center and acceptance at the displaced geometry

The response operator here is the derivative of the **orbital** stationarity residual with respect to occupied–virtual rotations. It acts in electronic coordinates. The vibrational Hessian differentiates the nuclear gradient. The distinction matters when reusing an operator.

| Precedent | Established method | Scope of the comparison |
|---|---|---|
| [Sun, CIAH, pp. 2–4, Tables I–II](https://arxiv.org/pdf/1610.08423#page=3) and [PySCF 2.15.1, fast_newton](https://github.com/pyscf/pyscf/blob/v2.15.1/pyscf/scf/addons.py) | Approximate orbital Hessians can use a sparser XC grid or density fitting while gradients are refreshed. The implementation lowers the grid level by three with a floor of zero. [The response code](https://github.com/pyscf/pyscf/blob/v2.15.1/pyscf/scf/_response_functions.py) also accepts a separate response grid. | Same-geometry inexpensive response is an essential control for cross-geometry reuse. |
| [Niklasson (2017), Fig. 7](https://arxiv.org/pdf/1705.10845#page=13), [journal article](https://doi.org/10.1063/1.4985893), and [Niklasson and Negre (2023), Eqs. (58)–(60) and following paragraph](https://arxiv.org/pdf/2302.06703#page=9), [journal article](https://doi.org/10.1063/5.0146431) | The earlier study holds an electronic kernel from the initial MD step fixed. The later work discusses reusing a preconditioner across many steps and computing residual response vectors in a Krylov space. | The kernel acts on a density residual in extended-Lagrangian dynamics. Direct transfer to a Gaussian hybrid occupied–virtual Hessian requires a coordinate map and a convergence test. |
| [VASP, MAXMIX, revision 27068](https://vasp.at/wiki/index.php?title=MAXMIX&oldid=27068) | A positive setting carries the dielectric approximation from charge mixing across ionic steps. Large ionic changes can defeat reuse. | This is a changing low-rank approximation from mixing history. A center response built once and held fixed is a distinct control. |

**Proposed test.** For each displaced frame, map the fine-grid orbital residual into a consistently aligned occupied–virtual frame, apply a coarse-grid FP32 center-response solve for a candidate step, map the step back, then recompute the displaced FP64 fine-grid residual and accept or continue to convergence. Report the actual transport, handling of rank loss, residual tolerance, force convention, failed attempts and fallback cost. If no outer linear iteration uses this operator, describe it as a frozen approximate Newton correction. A preconditioned Krylov solve also needs the target operator action inside the iteration.

Compare independent center restarts, reflection alone, reflection with a fresh coarse response at each displacement, and reflection with the fixed center response. Keep the same precision for the two coarse-response alternatives to isolate reuse. A separate FP64 coarse solve isolates arithmetic precision. Include setup, conversions, electronic convergence, both gradients and any refinement. Compare the final projected spectrum against converged same-frame gradients. An orbital residual alone gives no unconditional bound on the sign of a soft vibrational eigenvalue.

**Scope.** The reviewed sources establish the geometric symmetry, an equivalent specialization of the electronic extrapolation, reuse of center restarts, fourth-order gradient sampling and reuse of electronic response information. I did not locate a direct demonstration combining all these choices with a frozen coarse FP32 occupied–virtual response and independent FP64 acceptance for paired molecular frequency calculations. This targeted search does not establish priority. The proposed controls and half-step estimate have no measured speedup attached.

Original text and deductions are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). External works retain their own terms.
