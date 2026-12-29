# Fragment orbital response and the long-range denominator

29 December 2026 · [Transfer protocol](TRANSFER-PLAN.md) · [Scaled residual](NETWORK.md) · [S66 inputs](../../examples/s66.py) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

**Scope.** The proposed test freezes all orbital rotations except those taking a selected occupied orbital on one uracil to a selected virtual orbital on the other. Its target is the inverse of a restricted, real, static singlet orbital Hessian. No molecular results are reported here. The [pinned Psi4 S66 records](https://github.com/psi4/psi4/blob/aa0f3f839a19a84f8ddb1a5ad4937191984faa28/psi4/share/psi4/databases/S66.py#L243-L303) identify 17 as hydrogen bonded and 26 as stacked. The additional 6 Å separations are constructed controls.

## Which orbital rotations are allowed?

For AO overlap $S$, orbital coefficients $C$ and a fragment mask $Q$ in the symmetrically orthogonalized AO basis, put $Y=QS^{1/2}C$. Ranking eigenvectors of $Y^\mathsf T Y$ by weight is equivalent to ranking right singular vectors of $Y$ by squared singular value. A tie across a cutoff leaves the selected subspace ambiguous.

* [Claudino and Mayhall, §2.2, SPADE](https://doi.org/10.1021/acs.jctc.9b00682) describe this occupied-space construction and select a partition from the singular-value gap. [Sayfutyarova et al., AVAS, Eqs. (2)–(9)](https://arxiv.org/pdf/1701.07862#page=8) diagonalize projected overlap matrices separately in occupied and virtual spaces using a target valence AO projector. Here the two sectors use opposite fragment masks and fixed counts. Diagonalizing each selected Fock block then defines the frontier windows. These choices do not enforce strict spatial support.
* [Khaliullin, Bell and Head-Gordon, Eqs. (30), (38)–(39)](https://doi.org/10.1063/1.2912041) assign a charge and energy to directional occupied-to-virtual mixing in an ALMO analysis. Their single Roothaan step starts from a polarized, charge-constrained reference. The [amplitude equation](https://khaliullin.com/mcgill/wp-content/uploads/2015/11/J-Chem-Phys-2008-128-184112.pdf) is quadratic in the amplitudes. The present protocol starts at a relaxed dimer and probes the second energy variation under infinitesimal rotations. It supplies neither transferred charge nor an interaction energy decomposition.
* [PySCF 2.15.1, RHF/RKS response matrices](https://github.com/pyscf/pyscf/blob/v2.15.1/pyscf/tdscf/rhf.py#L127-L205) already support freezing selected orbitals while retaining the original occupied density for the XC kernel. The integral transformation in that routine uses conventional integrals. A density-fitted comparison requires matching the fitted operator. With an orthonormal embedding $U$ of the retained rotations, the target uses $(U^\mathsf T H_{\rm full}U)^{-1}$. Allowing the excluded rotations to relax gives $U^\mathsf T H_{\rm full}^{-1}U$ instead. Couplings to the excluded space generally change this result.

## What survives at long range?

[Dreuw, Weisman and Head-Gordon, pp. 2944–2945, Eqs. (3)–(4)](https://doi.org/10.1063/1.1590951) analyze the donor–acceptor limit of TDDFT. In chemists' notation, occupied indices $i,j$ belong to the donor and virtual indices $a,b$ to the acceptor. With negligible transition densities, terms involving products such as $ia$ vanish for a regular local kernel. Nonlocal exchange leaves the electron–hole attraction $-c_x(ij|ab)$ in the static sum of the two singlet response matrices. For a global hybrid $c_x$ is its exact-exchange fraction. In a range-separated treatment the asymptotic coefficient depends on the long-range fraction. [Stein, Kronik and Baer, Eq. (2) and Fig. 2](https://doi.org/10.1021/ja8087482) compare the optical charge-transfer energy of benzene–TCNE with the Mulliken limit. Their ionization-potential and electron-affinity intercept cannot be inferred from the projected orbital gap here.

## A conditional reduction for the proposed comparison

Assume the exact Coulomb monopole approximation $(ij|ab)\approx\delta_{ij}\delta_{ab}/R$ with separation $R$ in bohr. The factors follow from orbital orthonormality on each side. In atomic units let $\gamma=c_x/R$, $P_{ai,ai}=\epsilon_a-\epsilon_i$ and replace the restricted Hessian by $H_0=P-\gamma I$. Provided every $d_{ai}=\epsilon_a-\epsilon_i-\gamma$ is positive, the model correction $W_0-I$ for $W_0=(P^{-1/2}H_0P^{-1/2})^{-1}$ is diagonal. Its entries form a shifted Cauchy array

$$
(W_0-I)_{ai,ai}=\gamma/d_{ai}
=\gamma\int_0^\infty e^{-t\epsilon_a}e^{t(\epsilon_i+\gamma)}\,dt .
$$

This specialization uses the established [Laplace separation of orbital denominators](https://doi.org/10.1016/0009-2614%2891%2980078-C). [Helmich-Paris, Repisky and Visscher, §2.1, Eqs. (1)–(2)](https://doi.org/10.1016/j.chemphys.2018.11.009) illustrate quadrature for a sum of two excitation gaps. Here each quadrature node yields one diagonal virtual factor times one diagonal occupied factor for a single shifted gap.

The derivation explains why a product representation merits testing. Finite overlap, higher multipoles, density fitting and the discretized XC kernel can change the restricted matrix. Even exact integration of the model gives the true scaled residual $I-AW_0=(A_0-A)W_0$ with $A_0=W_0^{-1}$. A quadrature estimate alone cannot bound that mismatch. The protocol's residual test on the full restricted operator remains necessary. None of these precedents establishes a separation between tensor screening rules.

Original text licensed under CC BY 4.0. Linked sources retain their own licenses.
