# An independent displacement check for F⁻ + CH₃Cl

29 December 2026 · [unequal.py](unequal.py) tests whether a complete gradient stencil supports a first-order saddle with the expected local substitution motion. It uses the [common Cartesian JSON format and linear algebra](README.md) and the Python standard library.

~~~sh
python -B unequal.py point.json
python -B unequal.py point.json --preview-bohr 0.01
python -B unequal.py --self-test
~~~

Use symbols ["C","H","H","H","F","Cl"] or any consistent permutation. Supply six positive masses in u, coordinates in bohr, central energy gradients in $E_h/a_0$, a positive step in bohr, and 18 pairs of displaced gradients in atom-major Cartesian order. Each gradient is a six-by-three array. Keep the electronic state, basis, grid prescription, frame and atom order fixed. Change only the masses for isotope substitution, keeping the element labels. This assumes the same electronic potential and geometry. The projection and normal modes are recomputed for the new masses.

## Geometry and motion

Orient the axis from F toward Cl. Carbon must lie between the axial projections of F and Cl. The geometry defect is the largest of the two transverse halogen distances from the parallel line through C, the transverse H centroid offset, and the ranges of H axial heights and transverse radii. This tests an approximately aligned methyl group while allowing unequal bonds and an offset H plane. The reported signed height of C above the plane uses its normal pointing toward Cl.

Write $M$ for the Cartesian mass matrix, $d_X$ for the C–X distance and $u_X$ for the unit vector from C to X. The lowest internal Cartesian mode $v$ satisfies $v^TMv=1$ and is mass-orthogonal to translations and rotations. The report includes both rigid-motion residuals. Choose its sign to increase $q=d_{Cl}-d_F$. By differentiation,

$$
b_X=u_X^T(v_X-v_C),\qquad
\mathrm{overlap}=\frac{b_{Cl}-b_F}
{\sqrt{1/m_F+1/m_{Cl}+\|u_F-u_{Cl}\|^2/m_C}}.
$$

The denominator is the mass-weighted norm of the differential of $q$. The two entries of **reaction.bond_derivatives** are $b_F,b_{Cl}$ in this order. **observed_support** requires all four conditions below.

- The symmetrized discrete Hessian restricted to the 12 internal directions has inertia $(1,0,11)$ in negative, zero, positive order.
- The central gradient maximum absolute component is at most $10^{-5}\ E_h/a_0$.
- The axial bracketing test passes and the geometry defect is at most $10^{-3}$ bohr.
- $b_F<0<b_{Cl}$ and the overlap is at least 0.5.

The last three screens use adjustable tolerances. **reaction.preview** evaluates the two geometries $r\pm sv$ with maximum atomic shift 0.02 bohr by default. Zero disables the preview. **opposite_changes** checks both bond changes on both sides. This diagnostic has no effect on acceptance. The program evaluates no new gradients or energies.

## Scope and synthetic check

[Exact inertia and uncertainty](README.md#uncertainty-and-failure-conditions) apply unchanged. Both a justified componentwise gradient bound and a third-derivative bound are needed for **uncertainty.conditional_index_one**. This conditional statement covers the projected curvature count only. Numerical eigenvectors can be sensitive near a degeneracy. Local displacements alone establish neither a stationary point nor a path connecting specific reactants and products.

The self-test passed on Python 3.12.10. Its quadratic stencil uses $H=M-2gg^T/(g^TM^{-1}g)$ with axial components $g=(-2,0,0,0,1,1)$ and all transverse components zero. Since $g$ annihilates the six rigid motions, the internal mass-weighted matrix is a reflection with eigenvalues $-1$ once and $+1$ eleven times. The test also changes one H mass, rejects a same-sign stretch with one negative mode, and checks that excessive uncertainty defeats the conditional test. These are synthetic checks only.

Text licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is available under either the project MIT license or CC BY 4.0.
