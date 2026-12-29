# Reusing a projected Hessian after isotopic substitution

29 December 2026 · Molecular vibrations · Literature and conditional derivations

**A full Cartesian force-constant matrix can be shared by all isotopologues at fixed geometry on the same Born–Oppenheimer surface.** If only a projected block survives, the answer depends on the directions removed. A finite laboratory-frame grid can give the electronic energy a small dependence on molecular orientation. Removing rotations can then discard information needed for a different mass assignment.

## Precedents and their scope

- [ORCA 6.0, §6.12.3.8](https://www.faccts.de/docs/orca/6.0/manual/contents/typical/properties.html) changes masses in an existing Hessian file and runs **orca_vib**. [PySCF, harmonic_analysis and _get_TR](https://pyscf.org/_modules/pyscf/hessian/thermo.html) takes Cartesian force constants, recenters the coordinates, applies the new masses and constructs the translation and rotation projector. To compare specific isotopes, supply explicit masses and keep the electronic orientation fixed.
- [Williams and Wilson (2017), SULISO](https://doi.org/10.1016/j.softx.2016.11.001), [Fig. 1 and the CAMVIB DISO option](https://irep.ntu.ac.uk/id/eprint/40028/1/40028_a741_Wilson.pdf#page=4), describes passing a Hessian cleaned of translation and rotation contamination to isotope analysis. It also treats constrained subsets separately. This is direct precedent for reusing a cleaned Hessian. It does not establish that cleaning preserves every mass-specific projection of a rotation-dependent discrete energy.
- [CFOUR, projection of harmonic frequencies](https://cfour.uni-mainz.de/cfour/index.php?n=Main.ProjectionOfHarmonicFrequenciesAndNormalCoordinates) illustrates the effect of a nonzero gradient. [Wang et al., O1NumHess Appendix A, Eqs. (44)–(46)](https://arxiv.org/html/2508.07544v1) reconstruct rotational responses from the gradient for a rotationally invariant energy and use a mass-independent center. [Bootsma and Wheeler, Fig. 1B](https://doi.org/10.26434/chemrxiv.8864204.v5) show that grid orientation can change the sign of a soft mode. [Shang and Yang, Table 3](https://arxiv.org/pdf/1801.00166v2) treat moving integration points and the translational sum rule. Translating atom-centered points does not by itself enforce invariance under arbitrary rotations.

## When can one projected block determine another?

**Assumptions and notation.** Consider one nonlinear geometry with positive nuclear masses, no external field and a real symmetric Cartesian energy Hessian $H$ in hartree/bohr². Ignore mass-dependent electronic corrections and changes in geometry or electronic state. Let $T$ contain the three translations and $R$ the three infinitesimal rotations around the parent center of mass. Write $B=[T,R]$. Each diagonal mass matrix $M$ repeats each mass three times, in atomic mass units. Let

$$
V_M=\ker(B^\top M),\qquad
\operatorname{ran}X_M=V_M,\qquad X_M^\top M X_M=I .
$$

The projected matrix is $K_M=X_M^\top H X_M$. Its eigenvalues determine signed harmonic frequencies after unit conversion. The available record comprises $K_M$, its basis $X_M$ and the geometry. A list of frequencies alone lacks the mode information. The target is $K_{M'}$ for new masses. Moving the rotation origin adds translations to the rotation vectors and leaves $V_{M'}$ unchanged.

**Exact continuous symmetry, deduction.** Translation invariance gives $HT=0$. Differentiating rotation covariance of the gradient $g$ gives $H(\Omega x)=\Omega g$ for each infinitesimal rotation $\Omega$ acting on all atoms, with positions $x$ referred to the chosen origin. At stationarity $HB=0$. In that case

$$
H=M X_M K_M X_M^\top M .
$$

Indeed $X_M X_M^\top M$ projects onto $V_M$ along the rigid space, and subtracting any rigid component from either argument preserves the Hessian bilinear form. At a nonstationary point the missing rigid blocks can instead be obtained from $HB$ and symmetry of $H$ if the gradient and exact covariance are available. Both statements require a consistent energy derivative.

**Only translations known, deduction.** Assume $HT=0$, with no other constraints initially. The record determines the bilinear form on $U=V_M+\operatorname{ran}T=\ker(R^\top M)$, since $R^\top M T=0$. Let $\Pi$ be the ordinary Euclidean orthogonal projector onto $U$. Define

$$
W=(I-\Pi)V_{M'},\qquad
k=\dim W=\operatorname{rank}(R^\top M X_{M'})\le3 .
$$

Exactly $k$ additional **full Cartesian** products $Hw$ suffice in the worst case over symmetric $H$ with $HT=0$. Query a basis of $W$ and use symmetry to fill all cross terms. For necessity, on a transcript with fewer than $k$ queries choose a unit $u\in W$ orthogonal to their inputs. Adding $uu^\top$ to $H$ preserves every response, the parent block and the translation nullspace. It changes the target because $u^\top X_{M'}\ne0$. This argument allows adaptive queries. Extra point symmetry can reduce the count.

The error from setting the unknown blocks to zero can also be localized. Put $X=X_{M'}$ and $D=(I-\Pi)X$. The missing matrix is $D^\top H X+(\Pi X)^\top H D$. Its spectral norm is at most $2\|D\|_2\|H(I-\Pi)\|_2\|X\|_2$ by submultiplicativity. The parent block alone need not bound the middle factor. This estimate concerns a projected curvature matrix. Converting it to relative errors of near-zero frequencies or rate ratios needs more information.

## Consequences for the two geometries

**Planar NH₃ to ND₃.** At an equilateral geometry with N at the center, rotation vectors have zero N component. Replacing all three H nuclei by D multiplies every row of $R^\top M$ by the same scalar. Hence $k=0$, even when arbitrary rotations change the grid energy. If the discrete calculation preserves $D_3$, the umbrella mode is the sole internal $A_2$ coordinate. With the same nitrogen isotope, a nonzero umbrella frequency obeys

$$
\frac{|\omega_{\rm D}|}{|\omega_{\rm H}|}
=\sqrt{\frac{1/m_{\rm N}+1/(3m_{\rm D})}
             {1/m_{\rm N}+1/(3m_{\rm H})}} .
$$

The coordinate is the axial separation of N from the hydrogen plane. Eliminating center-of-mass translation gives reduced mass $m_{\rm N}(3m)/(m_{\rm N}+3m)$, while the curvature in that relative coordinate is unchanged. This is a harmonic consistency check under the stated symmetry.

**Symmetric [F–CH₃–F]⁻ to [F–CD₃–F]⁻.** The axial rotation involves only H, so its constraint just scales. Each transverse rotation has independent contributions from the axial F pair and the equatorial H triangle. Within each group of atoms these displacement patterns have zero sum. The H and F contributions can cancel in the new angular-momentum constraint while leaving a nonzero parent constraint, because only the H mass changed. The two transverse axes give independent patterns. Thus $k=2$. Under exact $D_3$, $W$ carries one two-dimensional $E$ representation. The group orbit of one nonzero $w\in W$ spans $W$, and $H$ commutes with the action. One extra full response therefore suffices. Zero cannot guarantee recovery since adding the projector onto $W$ preserves $D_3$ and all old data. The missing block affects only $E$ symmetry, leaving the axial $A_2$ sector identifiable. This conclusion concerns all frequencies jointly and assumes exact group covariance. An arbitrary orientation or partial deuteration requires a new rank check.

**If the stored block used equal masses.** Set $M=I$ in the rank test. For a family of target masses use the span of all corresponding $W$ spaces, by the same sufficiency and perturbation argument. At the symmetric F/F saddle the two transverse directions span the same missing space for all uniform methyl substitutions that change the relative H-to-F mass from the reference. One additional $D_3$ orbit can therefore serve the whole family. Actual finite-difference gradients may already contain some of the needed information. The lower bound assumes that only the projected parent block was retained.

## What can be compared directly?

| Quantity | Published comparison and limit |
|---|---|
| Local harmonic curvature | [OpenQP 1.3.0, planar NH₃](https://www.openqp.org/manual/worked-examples/nh3-neb/) reports $890.85i\ \mathrm{cm}^{-1}$ at PBE0/6-31G* on a $150\times974$ grid. [Szabó, Telekes and Czakó, Tables V and VII, TS2](https://www2.sci.u-szeged.hu/czako/papers/JCP_142_244301_2015.pdf) report $576i\ \mathrm{cm}^{-1}$ for the central F/F saddle at FC-CCSD(T)-F12b/cc-pVTZ-F12. These are light-isotope references. |
| Asymmetric substitution | [Su, Wang and Hase, Table 3 and notes b–c](https://doi.org/10.1021/jp982386u) tabulate F–CH₃–Cl⁻ saddle reaction-coordinate frequencies of $501i$ and $401i\ \mathrm{cm}^{-1}$ for MP2 and CEPA-1 respectively, and $498i$ on their fitted potential. The unequal axial nuclei preclude operations interchanging them. |
| Kinetic isotope effect | [Davico and Bierbaum, Table 3, bare F⁻ row](https://doi.org/10.1021/ja993093x) give $k_{\rm H}/k_{\rm D}=0.91$ from conventional transition-state theory at 300 K for CH₃Cl/CD₃Cl and quote $0.90\pm0.02$ from [O’Hair et al.](https://doi.org/10.1021/ja00087a061). This compares rates with reactant and transition-state contributions. |
| Inversion tunnelling | [Loreau and van der Avoird, inversion potential discussion](https://doi.org/10.1063/1.4935259) report ground-state doublet splittings of 0.79 and 0.053 $\mathrm{cm}^{-1}$ for NH₃ and ND₃. These splittings involve motion across a double well. A negative local curvature alone cannot determine them. |

**Scope.** I did not verify a matched pair of published raw saddle spectra for NH₃/ND₃ or [F–CH₃–F]⁻/[F–CD₃–F]⁻, or a published numerical bound on grid-induced isotope errors for these saddles. The additional-direction count and mass-specific examples above are paper deductions under the stated assumptions. Their numerical test would reuse one same-frame full Cartesian Hessian, change only the masses, then compare each direct projection with recovery from the parent block. No molecular calculations were run for this note. Original text and deductions are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
