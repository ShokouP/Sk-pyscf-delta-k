# Prior work on stationary nuclear Hessians from approximate orbital response

29 December 2026 · Literature and source inspection for [the residual correction](VARIATIONAL.md). No numerical tests were run for this note. Equation and page numbers below refer to the linked copies.

## The closest mathematical identity

For a real, symmetric, invertible electronic operator H, write HX★ = B and R = B − HX. In the restricted normalization of the companion note the relaxation term is −4 BᵀX★.

[Zahm, Billaud-Friess and Nouy, SIAM J. Sci. Comput. (2017)](https://doi.org/10.1137/16M106385X), [§2.2, Eq. (15) and proof of Proposition 2.5, pp. 8–9](https://arxiv.org/pdf/1603.00336#page=8), correct a vector output by contracting a primal residual with an approximate adjoint. Their formula allows arbitrary trial approximations. Apply it column by column with A = H, output map L = Bᵀ and approximate dual operator Q̃ = X. Stacking the corrected outputs gives BᵀX + XᵀR. Their proof specializes immediately to

> BᵀX★ − (BᵀX + XᵀR) = (Bᵀ − XᵀH)(X★ − X) = RᵀH⁻¹R.

Thus the corrected nuclear Hessian minus its exact-response value is 4 RᵀH⁻¹R. This specialization also explains mixed blocks with different left and right response errors. Positivity requires electronic stability. A numerical upper bound needs additional inverse information.

## Electronic-structure precedents

* [Helgaker and Almlöf, Int. J. Quantum Chem. 26, 275–291 (1984), p. 283, Eqs. (36)–(38)](https://trygvehelgaker.no/Publications/IntJQuantumChem_026_275_1984.pdf#page=9) give the mixed second derivative with both first-order parameter responses, their common electronic Hessian equations and the eliminated expression. They explicitly allow the molecular basis to depend on the perturbation. Their MCSCF coordinates differ from the restricted PySCF convention.
* [Savrasov, Phys. Rev. B 54, 16470 (1996)](https://doi.org/10.1103/PhysRevB.54.16470), [Eq. (11) and following paragraphs, p. 4](https://arxiv.org/pdf/cond-mat/9604125#page=4), explicitly connects stationarity of the dynamical matrix to quadratic error in first-order wave functions, faster convergence during self-consistency than for the induced density, and the 2n+1 theorem. This is a static lattice force-constant precedent with incomplete-basis terms. The theorem concerns the perturbation order needed for energy derivatives. The residual identity quantifies error within a given first-order solve.
* [Caldarelli et al., Phys. Rev. B 111, 075137 (2025)](https://doi.org/10.1103/PhysRevB.111.075137), [Eqs. (47)–(53), pp. 6–7](https://arxiv.org/pdf/2410.22889#page=7), derive a stationary two-sided density-matrix response including nonlocal exchange. Their [Fig. 2](https://arxiv.org/pdf/2410.22889#page=16) compares iterative convergence for optical conductivity in graphene. Transferring numerical accuracy to molecular frequencies requires a separate test.

The adjoint role is related to the Z-vector construction for correlated derivatives ([Handy and Schaefer, J. Chem. Phys. 81, 5031–5033 (1984)](https://doi.org/10.1063/1.447489), abstract). Here self-adjointness and the matching output map let the same response columns serve as adjoints. One right response alone generally cannot correct every entry of a mixed column to quadratic accuracy.

## What remains implementation-specific

[ORCA 6.1, §2.22](https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/cpscf.html) documents configurable CP-SCF residual tolerances and separate response grids. It lists a nominal `Z_Tol` of 10⁻³ that varies with other settings. This supplies no equivalence to a physical PySCF residual or to single-precision arithmetic.

In PySCF 2.15.1, [solve_withs1](https://github.com/pyscf/pyscf/blob/v2.15.1/pyscf/scf/cphf.py#L109-L151) evaluates the final induced potential before overwriting virtual rows. The [ordered Hessian assembly](https://github.com/pyscf/pyscf/blob/v2.15.1/pyscf/hessian/rhf.py#L65-L86) copies transposed atom blocks. The concrete proposal saves the matching pre-overwrite trial, corrects the ordered blocks before copying and reuses cached actions for a projected refinement. A noisy final action can enter the output linearly. Any speed or precision claim needs matched-model comparisons against tight solves including the cost of the final action. I found no directly verified molecular FP32 benchmark using this exact sequence in the sources inspected. This search cannot establish priority.

Original text licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Linked works retain their respective licenses.
