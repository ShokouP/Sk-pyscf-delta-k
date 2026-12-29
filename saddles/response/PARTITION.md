# Moving Becke weights through second order

29 December 2026 · [partition.c](partition.c) · C11, scalar CPU, double precision. One call handles one block of grid points belonging to one host atom. All coordinates use the same length unit. The angular offsets are fixed in the laboratory frame and move by the translation of their host. The volume factors, atomic radii and supplied energy densities are held constant during differentiation.

~~~c
int sk_partition(int n, int ng, int owner,
    const double *atoms, const double *pos, const double *vol,
    const double *inv, const double *adj, const double *eps,
    double *weight, double *dw, double *hess);
~~~

All arrays are disjoint, row-major, contiguous FP64 buffers supplied by the caller. The host index is zero based. Let $D=3n$. Label Cartesian coordinates by $u=3i+a$ for atom $i$ and component $a$.

| Buffer | Shape | Meaning |
|---|---|---|
| atoms | $n\times3$ | Distinct nuclear positions $X_i$ |
| pos | $n_g\times3$ | Absolute grid positions $p_g=X_o+d_g$ for host $o$ |
| vol | $n_g$ | Radial and angular volumes before partitioning |
| inv | $n\times n$ | Reciprocal interatomic distances at the input geometry |
| adj | $n\times n$ | Fixed radius adjustments in $[-1/2,1/2]$ |
| eps | $n_g$ | Unweighted XC energy per volume, including the density if the functional returns energy per particle |
| weight | $n_g$ | $W_g$, including the volume |
| dw | $D\times n_g$ | $\partial_u W_g$ |
| hess | $D\times D$ | $\sum_g \mathrm{eps}_g\,\partial_u\partial_v W_g$ |

Only the strict lower triangles of **inv** and **adj** are read. A successful call overwrites all three outputs. Add the Hessian contributions of disjoint blocks externally. For a varying energy density $e_g$, the full second derivative of $W_ge_g$ also contains $W_{g,u}e_{g,v}+W_{g,v}e_{g,u}+W_ge_{g,uv}$. Those terms belong to the caller. The kernel stores $O(n^2)$ working memory independent of block length and uses $O(n^3)$ operations per point.

Status 0 means success. Status 1 indicates invalid dimensions, a missing required pointer or a size overflow. Status 2 indicates allocation failure. Status 3 indicates invalid inputs or inconsistent geometry, including a squared normalized pair length differing from one by more than $10^{-8}$. Status 4 indicates detected arithmetic failure, including a nonpositive partition denominator. Discard every output on failure. An empty block clears **hess**. Actual lengths of C buffers must match the supplied dimensions.

## Pair derivatives

For one point, initially hold $p$ fixed. For $i>j$ write
$$
 r_i=\|X_i-p\|,\quad L=\|X_i-X_j\|,\quad
 N=(X_i-X_j)/L,\quad t=(r_i-r_j)/L,\quad v=t+a_{ij}(1-t^2).
$$
The radius convention is $a_{ij}=\operatorname{clip}[(\rho_j/\rho_i-\rho_i/\rho_j)/4,-1/2,1/2]$, with square-root radii for the Treutler adjustment. The reciprocal $1/L$ stored in **inv** is differentiated through its geometric definition.

The original [Becke partition](https://doi.org/10.1063/1.454033) applies $P(v)=(3v-v^3)/2$ three times, giving $f_{ij}=(1-P(P(P(v))))/2$ and $f_{ji}=1-f_{ij}$. The code clamps the normalized distance difference to its geometric range $[-1,1]$ against roundoff. Before smoothing, it evaluates the two complementary fractions as
$$
 (1-t)[1-a_{ij}(1+t)]/2,\qquad (1+t)[1+a_{ij}(1-t)]/2.
$$
It carries the smaller fraction through three applications of $S(x)=x^2(3-2x)$, which is the same switch in endpoint coordinates. The two derivatives propagate as $S'(x)x'$ and $S'(x)x''+S''(x)(x')^2$. This avoids subtracting two nearly equal numbers to obtain a tiny final fraction.

For atom indices $a,b$ in the pair, set $\sigma_i=1,\ \sigma_j=-1$, $e_a=(X_a-p)/r_a$ and $g_a=\sigma_a(e_a-tN)/L$. Then $g_a$ is the gradient of $t$ at atom $a$. Differentiating $Lt=r_i-r_j$ twice gives
$$
 t_{ab}=\frac1L\left[
 \delta_{ab}\sigma_a\frac{I-e_ae_a^T}{r_a}
 -\frac{t\sigma_a\sigma_b}{L}(I-NN^T)
 -\sigma_a N g_b^T-\sigma_b g_aN^T\right].
$$
A pair contributes $f''g_ag_b^T+f't_{ab}$ to its second derivative and the negative of this to the complementary switch. At exact coincidence with a nucleus all competing atom products vanish through order two. Their switch against that nucleus is $O(\|p-X_i\|^8)$ or smaller after three endpoint squarings. The normalized partition therefore has zero first and second derivatives at coincidence.

## Product, quotient and host motion

Write $P_i=\prod_{j\ne i} f_{ij}$, $Z=\sum_i P_i$, $\pi=P_o/Z$ and $W=\mathrm{vol}\,\pi$. Define $\alpha_i=(\mathbf1_{i=o}-\pi)/Z$. The implementation computes $1-\pi$ from the sum of the other products. Differentiating $Z\pi=P_o$ gives
$$
 \nabla\pi=\sum_i\alpha_i\nabla P_i,\qquad
 \nabla^2\pi=\sum_i\alpha_i\nabla^2P_i-
 \frac{\nabla\pi\,\nabla Z^T+\nabla Z\,\nabla\pi^T}{Z}.
$$
When appending a factor $f$ to a prefix $P$, its new gradient is $f\nabla P+P\nabla f$. Its second derivative is $f\nabla^2P+P\nabla^2 f+\nabla f\nabla P^T+\nabla P\nabla f^T$. Multiply the last three terms by the product of all subsequent factors. This accumulates the final second derivative without dividing by any switch. Each $\nabla f$ touches at most two atoms. Directed cross terms are stored once and added to their transpose at the end.

For nonhost nuclear indices these fixed-point derivatives already equal the moving-point derivatives. Translating every atom and the point together leaves all distances unchanged. Hence the host gradient equals the negative sum over other atoms, component by component. The same identity supplies host rows and columns of the Hessian, including the host diagonal block.

## Numerical scope and checks

The target is the differentiated smooth polynomial partition. [PySCF 2.15.1, grid response](https://github.com/pyscf/pyscf/blob/v2.15.1/pyscf/grad/rks.py#L482-L617) uses a reciprocal helper that returns zero at magnitudes at most $10^{-14}$. The present product recurrence has no such switch cutoff. Values near saturation can therefore differ from derivatives using that convention. FP64 underflow and cancellation in the final signed sums remain possible.

For a directional check, displace atoms by $\pm hq$, translate each point by $\pm hq_o$, rebuild **inv**, and keep **adj**, **vol** and **eps** fixed. The centered difference of **weight** should approach $q^T\mathrm{dw}$. The centered difference of $\mathrm{dw}\,\mathrm{eps}$ should approach $\mathrm{hess}\,q$. Check symmetry, the three translation sums, one atom, a point at a nucleus, reversed pair order, unequal radii and a nearly saturated switch. These are proposed checks. No compilation or numerical validation is claimed here.

Text licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is available under either the project MIT license or CC BY 4.0.
