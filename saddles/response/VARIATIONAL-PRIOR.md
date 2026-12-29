# Which part of a residual-corrected molecular Hessian is already known?

29 December 2026 · [Response equations and conventions](VARIATIONAL.md) · [Earlier precedents](STATIONARY-PRIOR.md) · [Comparison protocol](SOLVE-PLAN.md) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

**Finding.** A published molecular derivative formula explicitly contains the residual contraction. Retaining it for an approximate response restores the stationary quadratic. The implementation question is how to recover a consistent pair of response and residual from a particular solver, and whether this reduces the cost of accurate frequencies. This note reports source inspection and algebra. No calculations were run.

## The term before elimination

[Kristensen, Jørgensen, Thorvaldsen and Helgaker (2008)](https://doi.org/10.1063/1.3023123), [pp. 214103-3–4, Eqs. (16), (20) and (21)](https://trygvehelgaker.no/Publications/JChemPhys_129_214103_2008.pdf#page=3), write the mixed energy derivative with a first-order stationarity condition multiplying the other first-order response. At a stationary reference the term multiplying the second-order response vanishes. The authors then use the exact first-order equation to eliminate the product in their Eq. (20).

To compare the formulas, use real independent orbital coordinates and absorb overlap constraints into the explicit derivatives. Let $a,b$ denote nuclear components, $H$ the symmetric CPHF operator, $X_a$ a trial response and $R_a=B_a-HX_a$. In the restricted convention the electronic energy Hessian is $4H$ and the mixed electronic gradient for $a$ is $-4B_a$. Exchange $a,b$ in Eq. (20) so the response retained in Eq. (21) is $X_b$. Evaluating the two expressions at the same trial gives

$$
K^{(21)}_{ab}=K_{0,ab}-4 B_a^\mathsf T X_b,\qquad
K^{(20)}_{ab}-K^{(21)}_{ab}
=X_a^\mathsf T(4HX_b-4B_b)=-4X_a^\mathsf T R_b .
$$

This identification at an inexact trial is our substitution. The paper studies elimination at stationarity. The $2n+1$ rule specifies which perturbation orders suffice for exact derivatives. It supplies no tolerance for an unfinished linear solve. For invertible $H$, completing the square gives $K^{(20)}-K_*=4R^\mathsf T H^{-1}R$. The [primal–dual derivation](STATIONARY-PRIOR.md) yields the same identity.

For one direction, the quadratic $x^\mathsf T Hx-2x^\mathsf T b$ has the Hylleraas form. [Sharma and Chan, Eqs. (1)–(2), p. 1](https://arxiv.org/pdf/1408.5092#page=1) use it for a multireference second-order energy. Polarization of the quadratic yields the mixed block. Minimization requires positive curvature on the response space.

## Comparisons that clarify the accuracy claim

* [Jørgensen et al. (2024), p. 2, Eqs. (5)–(8) and Fig. 1](https://trygvehelgaker.no/Publications/SciAdv_10_eadn3454_2024.pdf#page=2) add a multiplier times an equation residual to a molecular property. Their water dipole comparison holds the approximate wave function fixed at each order and varies the property evaluation. This is a useful precedent for comparing two contractions on the same trial. Their calculations concern cluster perturbation theory.
* [ABINIT 10.0.7, response guide §§4 and 6.2](https://docs-10-0-7.abinit.org/guide/respfn/) describes iterative minimization, reporting a second derivative and a separate nonvariational value. The [rfmeth documentation](https://docs-10-0-7.abinit.org/variables/dfpt/#rfmeth) specifies nonstationary expressions for the stored matrix. Reporting variational values during iteration does not establish stationary assembly of every mixed entry.
* [Finkelstein et al. (2022)](https://doi.org/10.1021/acs.jctc.2c00274), [§IV.C, Table I, pp. 12–13](https://arxiv.org/pdf/2203.09621#page=13), report four to five digits for RHF/6-31G** water-cluster polarizabilities with mixed FP16/FP32 arithmetic. Only the last step uses this route. The converged Fock matrix and its response came from double precision. The result cannot set an accuracy target for a low-precision nuclear CPKS solve.

## Operational boundaries

[PySCF 2.15.1](https://github.com/pyscf/pyscf/blob/v2.15.1/pyscf/scf/cphf.py#L109-L151) applies a final diagonal update $X^+=X^-+\Delta^{-1}R^-$ with orbital gap matrix $\Delta$ acting entrywise. That Jacobi update changes the trial. Evaluating the stationary expression at $X^-$ requires its saved value and the action at that point. [The ordered blocks](https://github.com/pyscf/pyscf/blob/v2.15.1/pyscf/hessian/rhf.py#L65-L86) must be corrected consistently before transpose copying. Merely averaging the two orientations of the one-sided formula leaves its diagonal unchanged. A common Galerkin space with $X^\mathsf T R=0$ already gives the stationary value at that trial.

Finally, finite differences of inexact gradients contain the additional error $[\delta g(+h)-\delta g(-h)]/(2h)$, bounded by $\epsilon/h$ if each gradient error is at most $\epsilon$. The quadratic response identity assumes fixed electronic inputs and controls a different error. Ground-state errors, inconsistent derivatives and errors in the final action require separate budgets.

The sources inspected do not establish the same pre-overwrite implementation with loose molecular CPHF/CPKS solves and matched full-precision frequency tests. This limited search cannot establish priority. Original text is licensed under CC BY 4.0. Linked works retain their respective licenses.
