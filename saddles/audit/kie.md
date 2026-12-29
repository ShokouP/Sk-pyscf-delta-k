# A gas-phase H/D rate ratio for F⁻ + CH₃Cl

29 December 2026 · [kie.py](kie.py) computes $k_H/k_D$ for complete methyl deuteration in conventional transition-state theory (TST) with classical translation, nonlinear rigid rotation and unscaled quantum harmonic oscillators. It uses the Python standard library and [check.py](check.py). Run from the directory containing the audit folder.

~~~sh
python -B audit/kie.py neutral.json ts.json --temperature 300
python -B audit/kie.py --self-test
~~~

The default temperature is 300 K. The Python entry point is **analyze(neutral, ts, temperature=300)**. Both files must follow the [Cartesian gradient stencil format](README.md#run), with these atom orders.

| Input | Symbols | Gradient pairs | Internal frequencies required for each isotope |
|---|---|---:|---|
| Separated neutral reactant | C H H H Cl | 15 | 9 real positive |
| Anionic transition state | C H H H F Cl | 18 | 11 real positive, 1 imaginary |

Supply masses in u, coordinates and step in bohr, and energy gradients in $E_h/a_0$. Use identical masses for the common atoms and three equal light H masses. The D calculation replaces only the three H masses by [2.01410177812 u](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=H). Each species retains its own geometry and symmetrized Cartesian Hessian across isotopes under the Born–Oppenheimer assumption. The center of mass, inertia tensor and [vibration subspace](README.md#what-is-exact) are recomputed for each mass set. The script rejects an incorrect exact discrete inertia or a discrepancy in numerical sign counts.

## Four contributions

Use the convention of [Wolfsberg and Stern (1964), Eqs. 1–2](https://doi.org/10.1351/pac196408030225). Denote the neutral by $R$ and the saddle by $S$. Define
$\Delta f=f_{S,H}-f_{S,D}-f_{R,H}+f_{R,D}$.
The isolated fluoride factor cancels. The same holds for the electronic barrier, the TST prefactor, standard-state terms, and isotope-independent degeneracies and symmetry numbers. For total mass $m$, center-of-mass inertia tensor $I$, and $x_i=hc\tilde\nu_i/(k_BT)$ using **only positive** wavenumbers in cm⁻¹ and [SI constants](https://physics.nist.gov/cuu/Constants/Table/allascii.txt), the four output factors are

| Key | Natural log of factor |
|---|---|
| translation | $\frac32\Delta\log m$ |
| rotation | $\frac12\Delta\log\det I$ |
| zero_point | $-\frac12\Delta\sum_i x_i$ |
| thermal | $-\Delta\sum_i\log(1-e^{-x_i})$ |

Their product is **k_H_over_k_D**. The last two rows split each oscillator partition function $e^{-x/2}/(1-e^{-x})$. The imaginary mode is omitted from both sums. The output gives its magnitude separately. No alignment of individual H and D modes is needed.

## High-temperature diagnostic

Replacing each oscillator factor by $1/x$ gives **classical_limit**. For a common Cartesian Hessian $A$ whose kernel consists exactly of the six rigid motions, this limit equals the transition state's ratio of imaginary-frequency magnitudes H over D.

To see this, let $M$ be the Cartesian mass matrix and $U$ an orthonormal basis for the rigid kernel. The coefficient of $t^6$ in $\det(A+tM)$ equals both $\det'(A)\det(U^TMU)$ and $\det(M)\det'(M^{-1/2}AM^{-1/2})$, where primes multiply nonzero eigenvalues. The first identity follows in a basis starting with $U$, the second by factoring out $M^{1/2}$. In a fixed translation and rotation basis the rigid Gram determinant is $m^3\det I$ by shifting rotations to the center of mass. The basis-change factor cancels between isotopes. Taking absolute square roots shows that $m^{3/2}\sqrt{\det I}$ divided by the product of **all** internal frequency magnitudes scales as $\prod_a m_a^{3/2}$ across isotopes. The substituted atom factors cancel between $S$ and $R$. Omitting the unstable oscillator thus leaves the imaginary-frequency ratio.

**high_temperature.relative_difference** is the classical limit divided by that ratio, minus one. Finite differences, residual gradients or broken rigid invariance can spoil the identity. The diagnostic never adjusts the reported finite-temperature result.

## Scope and test

The Python 3.12.10 self-test passed. Synthetic quadratic stencils have a prescribed light-isotope spectrum and exact rigid kernels. At 300 and 600 K the ratio and four-factor product agreed with direct partition functions using $1/(2\sinh(x/2))$ within $10^{-12}$ relative error. The high-temperature discrepancy was below $10^{-11}$ and a fully stable candidate saddle was rejected.

The calculation assumes stationary points on the intended electronic surfaces. Gradient norms and stencil asymmetry are reported as diagnostics. Check the [substitution mode](unequal.md) separately. A soft positive frequency can dominate the thermal term. There is no tunneling, anharmonic correction, recrossing correction or error bound for the physical rate ratio. No molecular calculation enters the synthetic test.

Text licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is available under either the project MIT license or CC BY 4.0.
