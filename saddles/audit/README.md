# One negative internal mode at a candidate saddle

29 December 2026 · Independent finite-difference check for planar NH₃ inversion and a symmetric X–CH₃–X⁻ substitution geometry. [The checker](check.py) and [synthetic tests](test_check.py) use the Python standard library. They do not call an electronic-structure package.

## Run

Use Python 3.12 from this directory. The first invocation reports the observed stencil. The second illustrates how to supply two **hypothetical** uniform error bounds. Replace both with justified values before interpreting a conditional result.

~~~sh
python -B check.py point.json
python -B check.py point.json --grad-error 1e-9 --third-bound 1
python -B test_check.py -v
~~~

A single JSON object goes in and a JSON report comes out. A dash in place of the input filename reads standard input. The Python entry point is `analyze(data, grad_error=None, third_bound=None, stationarity=1e-5, geometry_tol=1e-3, min_overlap=0.5)`.

| Field | Layout and units |
|---|---|
| symbols, mass | $N$ element symbols and positive masses in u. Use NH₃ or CH₃X₂ with two identical F, Cl, Br or I atoms, in any consistent atom order. |
| xyz, gradient | $N\times3$ coordinates in bohr and **energy gradients** in $E_h/a_0$. Negate forces first. |
| step | Positive common displacement $h$ in bohr. |
| plus, minus | Each holds $3N$ gradients of shape $N\times3$. Index $3i+k$ displaces atom $i$ along Cartesian coordinate $k$ by $+h$ or $-h$, with zero-based indices. |
| energy, energy_plus, energy_minus | Optional energy at the center and two lists of $3N$ displaced energies in $E_h$. The two lists must appear together. |

Use the same energy model, charge, spin, electronic branch, basis, grid prescription and Cartesian frame throughout. Identities, branch continuity, gradient sign and consistent ordering are the producer's responsibility.

## Interpretation

**observed_support** requires exactly one negative and no zero internal eigenvalues, a small central gradient, and the expected geometry and mode shape. The last two screens are explicit choices. The default maximum absolute gradient component is $10^{-5}\ E_h/a_0$. The geometry tolerance is $10^{-3}$ bohr. The minimum mode overlap is 0.5. Change them with `--stationarity`, `--geometry-tol` and `--min-overlap`. A false screen is recorded in the JSON. Invalid data, degenerate geometry or numerical failure cause a nonzero exit.

For NH₃ the reaction coordinate is the signed height of N over the H plane. Its differential has coefficient $n$ on N and $-w_i n$ on each H, where $n$ is the plane normal and $w_i$ are the barycentric coordinates of the projected N. This follows by differentiating the plane equation. For substitution we use the difference between the two C–X distances and require opposite signs of their first variations. The geometry screen checks the central atom's distance from the H plane and, for substitution, the C-to-halogen-midpoint distance and both C–X transverse offsets from the H-plane normal. It does not enforce every point-group relation.

For the unit mass-normalized lowest Cartesian mode $v$ and reaction coordinate $q$, the overlap is $|q'v|/\|M^{-1/2}\nabla q\|_2$. The output sign chooses increasing $q$. Signs in a degenerate eigenspace have no unique interpretation. An apparent negative frequency in **signed_cm1** denotes an imaginary harmonic frequency. The sign count in **inertia** takes precedence over a rounded value near zero.

## What is exact

Form $D_{ij}=(g_i^+(j)-g_i^-(j))/(2h)$ and $H=(D+D^T)/2$. With $M$ the diagonal Cartesian mass matrix, assemble the six rigid displacement columns $R$ from translations and rotations about the first atom. Changing the origin only adds translations. Solve $R^TMB=0$ for a full basis $B$ of the internal space. The generalized eigenproblem is

$$K=B^THB,\qquad S=B^TMB,\qquad Kz=\lambda Sz.$$

The command-line parser preserves decimal inputs as rationals. Since $S$ is positive definite, the inertia of $K-tS$ counts generalized eigenvalues below, at and above $t$. The code computes these counts by exact symmetric elimination. A nonzero pivot contributes its own sign. With a zero diagonal, a nonzero off-diagonal pair gives a two-dimensional pivot with opposite signs. The remaining Schur complement is congruent to the uneliminated block. Six rigid directions are removed before diagonalization, including when a soft internal mode is smaller than a spurious rotation.

For frequencies and displacements a separate floating-point calculation orthonormalizes $M^{1/2}B$ and uses symmetric Jacobi rotations. The frequency factor is $\sqrt{E_h/(u a_0^2)}/(2\pi c)$ for $c$ in cm/s, using [2022 CODATA central values](https://physics.nist.gov/cuu/Constants/Table/allascii.txt). See [Vibrational Analysis in Gaussian, §§2.2–2.4](https://gaussian.com/wp-content/uploads/dl/vib.pdf#page=3) for the conventional rigid-mode treatment.

## Uncertainty and failure conditions

Suppose every supplied gradient component differs from its exact same-model value by at most $\eta$ and $|\partial_j^3 g_i|\le L$ along every stencil segment, in $E_h/a_0$ and $E_h/a_0^4$ respectively. Taylor's theorem gives the elementwise Hessian error $\epsilon=\eta/h+h^2L/6$, also valid after symmetrization. If **half_skew_max** exceeds $\epsilon$, the assumptions are inconsistent with the data. Passing that test alone cannot validate the bounds.

For any Cartesian displacement $x$, Cauchy–Schwarz gives
$$|x^T\Delta H x|\le\epsilon\|x\|_1^2\le\beta x^TMx,\qquad
\beta=\epsilon\sum_{j=1}^{3N}M_{jj}^{-1}.$$
Thus the exact projected Hessian lies between $K-\beta S$ and $K+\beta S$ in quadratic-form order. If both have exactly one negative and all other eigenvalues positive, the same follows for the target by the min–max principle. **conditional_index_one** requires this test and skew compatibility. Missing either bound yields null. A false result may reflect insufficient precision. The separate **stationarity_with_error** screen checks $\|g_\mathrm{center}\|_\infty+\eta$.

The checker also finds a conservative discrete distance $m$ from zero by testing both rational shifts $\pm m$. The strict threshold $\eta<h(m/\sum_j M_{jj}^{-1}-h^2L/6)$ suffices to preserve the discrete inertia under the stated assumptions. A nonpositive threshold gives no budget. The zero-truncation threshold is only a sensitivity diagnostic. **exact_margin_fraction** stores the rational shift. Floating frequencies, overlaps and displayed thresholds are approximate.

Optional energy differences check the central gradient and Hessian diagonal. No off-diagonal information follows from those scalar energies alone. A small gradient at a finite-resolution point does not establish an exact stationary point nearby. No bound here covers geometry or mass errors, model error, electronic root changes, the reaction path, or experimental frequencies. Connectivity calls for separate evidence such as an [intrinsic reaction coordinate](https://www.faccts.de/docs/orca/6.1/manual/contents/structurereactivity/irc.html).

The five synthetic tests passed on Python 3.12. They include both shapes, a zero mode, a positive spectrum, axis permutation, skew inconsistency and excessive uncertainty. These tests use constructed quadratic forms. No molecular data enter them.

Text licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The two Python files are available under either the project MIT license or CC BY 4.0.
