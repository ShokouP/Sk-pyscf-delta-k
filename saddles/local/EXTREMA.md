# How shared force constants reduce isotope queries

29 December 2026 · [Comparison protocol](EXTENSION-PLAN.md) · [Results](results/challenge.json) · [Matrix bounds](extrema.py) · [Direction choice](adapt.py) · [Replay](challenge.py) · [License](../LICENSE.md)

**A second pass with the same width target used 283 directions across the four 132-atom rhodium structures, down from 396.** On the oxygen panel the count fell from 120 to 99. The goal is to approximate ratios derived from a few isotope changes. A full vibrational spectrum is not reconstructed.

The seven matrices come from two [public Kinisot benchmarks](https://github.com/patonlab/Kinisot/tree/b1969d5164b1ef69a5a51d46c60bea8b952925a2/benchmarks) and were available throughout development. The original [oxygen](README.md) and [rhodium](RHODIUM.md) reports give their sources and comparisons to experiment. Here we count Cartesian matrix–vector products on archived data, including all products used to choose directions. These are numerical experiments on a product interface. If the entire Hessian is already available, direct diagonalization is practical at these sizes. Reducing queries need not reduce runtime by the same factor.

## Results on the seven structures

Stop when every heavy label has a log readout interval at most $4\times10^{-5}$ wide for that structure. All full-spectrum results fell in the calculated intervals. Each row includes six rigid vectors, then three directions per substituted atom in the union of all labels. The first pass uses block growth and the [earlier trace estimate](BOUND.md). The second pass chooses individual directions and uses a tighter determinant comparison.

| Structure | Cartesian columns | First pass | Second pass | Second pass with separate negative roots | Max absolute error of new midpoint |
|---|---:|---:|---:|---:|---:|
| Nitrobenzene | 42 | 24 | 17 | 17 | 0.00000634 |
| TS2 | 129 | 49 | 41 | 42 | 0.00000752 |
| TS1B | 129 | 47 | 41 | 41 | 0.00000200 |
| R complex | 396 | 78 | 52 | 52 | 0.00001067 |
| R saddle | 396 | 121 | 92 | 92 | 0.00000692 |
| S complex | 396 | 78 | 51 | 51 | 0.00000971 |
| S saddle | 396 | 119 | 88 | 89 | 0.00000970 |

**What accounts for the saving?** Changing only the unstable-root interval in the second pass saves two directions across all seven structures. Most of the count difference comes from the combination of thermal bounds and adaptive directions. The next comparison holds the observations fixed. Using the earlier bound on the new observations misses the target in every row. We did not establish the smallest possible query counts for these molecules.

At the reaction level the largest absolute midpoint error in the combined rhodium site ratios is $7.00\times10^{-6}$ or less, versus $5.37\times10^{-7}$ in the first pass. The largest new half-width is below 0.000047. For oxygen the largest midpoint error over positions and combinations is below 0.00000462. The new calculation spends less of the tolerance on redundant directions and leaves larger errors on some outputs. The [kinetic tests](RHODIUM.md) continue to use the original saved boxes.

### Same final observations

These are **maximum interval widths**, in log units, across the heavy isotope choices at each structure. The third column bounds the two shifted response terms separately. That procedure discards their strong cancellation. The large widths describe the uncertainty of a relaxation of the problem. They are not measured errors.

| Structure | Earlier common-block bound | Separate responses | New common-block bound |
|---|---:|---:|---:|
| Nitrobenzene | 0.000110 | 0.279 | 0.00003385 |
| TS2 | 0.000157 | 1.25 | 0.00003663 |
| TS1B | 0.000101 | 1.08 | 0.00002846 |
| R complex | 0.000304 | 3.56 | 0.00003652 |
| R saddle | 0.000344 | 2.98 | 0.00003750 |
| S complex | 0.000244 | 0.700 | 0.00003018 |
| S saddle | 0.000439 | 4.53 | 0.00003653 |

### Point estimates with comparable directional budgets

Here entries are **absolute errors**, maximized across the indicated labels for each molecule. No interval is assigned to these controls. The first two methods use their own query paths. The last takes the same adaptive subspace as the new algorithm and evaluates the small spectra alone.

| Structure | Local Cartesian block | Update-support Krylov | Adaptive Ritz only | New interval midpoint |
|---|---:|---:|---:|---:|
| Nitrobenzene | 0.0000587 | 0.00604¹ | 0.0000232 | 0.00000634 |
| TS2 | 0.01193 | 0.00432 | 0.0000159 | 0.00000752 |
| TS1B | 0.00681 | 0.00637 | 0.00000844 | 0.00000200 |
| R complex | 0.0000202 | 0.0000236 | 0.0000279 | 0.00001067 |
| R saddle | 0.000192 | 0.00491 | 0.0000182 | 0.00000692 |
| S complex | 0.0000258 | 0.0000233 | 0.0000242 | 0.00000971 |
| S saddle | 0.000309 | 0.00312 | 0.0000208 | 0.00000970 |

¹ The 17-column cap truncates even the initial complete update support on nitrobenzene. The other six can span the update. The last Krylov block can also be incomplete. These tests do not evaluate the unrestricted accuracy of full-block Krylov methods.

* The local block takes whole atoms in order of increasing distance to the nearest substituted atom and fits the largest such block within the budget. The environment is clamped. We include all block modes without treating the active block as a free rigid molecule. This is a distance-based control inspired by [Williams (2012), equations 11–14](https://doi.org/10.1021/ct200771t) and [Roca and Williams (2020), Figures 2 and 5](https://doi.org/10.1021/jacs.0c07344). It does not use bond identities, hand-picked residues or a force field.
* For the Krylov control we start with the mass-update seed, add the residual support of the aligned low-rank updates and extend by powers of the light matrix. A final incomplete block takes the largest singular directions of the residual. The idea of calculating a trace difference on the update space is established. See [Cortinovis, Kressner and Massei, §2.1 and Theorems 2–3](https://arxiv.org/pdf/2107.04337#page=5). Their polynomial exactness and full-spectrum error bound depend on hypotheses that a truncated last block need not satisfy.
* The adaptive Ritz result is already close in these examples. The practical reason to compute the interval is to decide when to stop before consulting the reference. The selection rule chooses the light or heavy Ritz residual while the unstable mode remains unresolved, then a dominant direction of the first shifted Schur difference for the widest label. A projected residual can be used on stagnation. This is a heuristic. The proof applies to any seed-containing subspace with the stated inertia.
* Mixed displacements with selected extra gradients have substantial precedent. [Świderek et al. (2011), equations 5–8](https://pmc.ncbi.nlm.nih.gov/articles/PMC3168760/) use a cheaper model to construct directions. [Sanders et al. (2015)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4827532/) use compressed sensing and a molecular model. [Wang et al. (2025), §III.4](https://arxiv.org/html/2508.07544v1#S3.SS4) add directions from negative modes to repair a Hessian reconstruction. Their [O1NumHess results](https://doi.org/10.1021/acs.jctc.5c01354) concern a different target and prior information. We did not run their software.

## Why the comparison works

The [common-coordinate derivation](BOUND.md#what-is-known) gives, for light and heavy assignments $i=0,1$, a real symmetric block matrix

$$
 A_i=\begin{pmatrix} T_i& Z_i^T\\ Z_i&C\end{pmatrix}.
$$

All of $T_i,Z_i$ are observed. The unknown symmetric $C$ is shared. Assume both $A_i$ and both measured restrictions $T_i$ have the expected index, zero or one, and no zero modes. Write $G_i=Z_i T_i^{-1} Z_i^T$. Elimination requires $C\succ G_i$. Neither $C$ nor $G_i$ has to be positive at a saddle. At the endpoint $C=G_i$ the matrix for that isotope gains only zero eigenvalues relative to the inertia of $T_i$. Its nonzero eigenvalues are those of $Y_iT_i^{-1}Y_i^T$ with $Y_i=[T_i;Z_i]$. This supplies the most negative possible endpoint. The harmonic Ritz formulation is classical, see [Sleijpen and van den Eshof, §3.2, Proposition 3.1](https://webspace.science.uu.nl/~sleij101/Preprints/1184_revised.pdf#page=6).

The thermal function is $\psi(x)=\sum_{j\ge1}\log(1+x/t_j)$ with $t_j=(2\pi j/b)^2$. Parameter $b$ includes the conversion from the stored squared frequency units, temperature and any frequency scale. Take $t_1$ strictly above the two endpoint negative magnitudes, with zero used for minima. At one such shift $t$ define

$$
 L_i=Z_i(T_i+tI)^{-1}Z_i^T,\quad
 S_i=C+tI-L_i,\quad P_i=G_i+tI-L_i.
$$

The shifted endpoint matrix is positive definite, so $S_i\succeq P_i\succ0$. The part missing from the compressed light-minus-heavy trace at this shift is $\log\det S_0-\log\det S_1$. The two Schur blocks have difference $D=L_1-L_0$, completely observed.

For symmetric $D$ and positive definite $P$, define
$$
 b_+(D,P)=\sum_{\lambda>0}\log(1+\lambda),\qquad
 \lambda\in\operatorname{spec}(P^{-1/2}DP^{-1/2}).
$$

**One-sided comparison.** The missing term is in the interval
$$
 [-b_+(-D,P_0),\ b_+(D,P_1)].
$$

For the upper bound write the term as $\log\det(I+S_1^{-1/2}D S_1^{-1/2})$. All eigenvalues inside the logarithm are positive. Discarding the negative generalized eigenvalues of $(D,S_1)$ can only increase the sum of logarithms. Each positive generalized eigenvalue is bounded above by its counterpart for $(D,P_1)$ by the max–min formula. Indeed a subspace with positive minimum quotient has a positive numerator for every nonzero vector, so decreasing the denominator increases every quotient. Interchange the indices for the lower bound. The comparison only needs the span of the residual columns. Outside it $D$ vanishes and $P_i$ is a scalar matrix.


## Summing the shifts without a spectral ceiling

Let $u$ bound the two endpoint negative magnitudes. All shifted endpoint matrices are bounded below by $(t-u)I$. The same is true of their Schur complements by minimization over the retained coordinates. For the first $N=8$ shifts use the one-sided comparison. For the rest let $c=1-u/(t_1(N+1)^2)>0$. Integrating the derivative of log determinant on the segment $[S_1,S_0]$ bounds each missing term in magnitude by $\|D\|_* /(ct)$, where the star is the sum of singular values. Expand each inverse with $r=3$ terms by the finite geometric identity. For $\ell<r$ put

$$
 M_\ell=Z_1T_1^\ell Z_1^T-Z_0T_0^\ell Z_0^T,\qquad
 a_\ell=\|M_\ell\|_*/c,\qquad
 a_r=\sum_i\operatorname{tr}(Z_i|T_i|^r Z_i^T)/c^2.
$$

For eigenvalue $x$ the remainder of the inverse is $(-x)^r/(t^r(t+x))$, with $t+x\ge ct$ by interlacing. Bounding its transformed trace norm by the sum of the absolute rank-one terms gives the coefficient $a_r$. Summing the resulting powers of $1/t$ by integral comparison bounds the entire missing tail in magnitude by

$$
 \sum_{\ell=0}^r\frac{a_\ell}{t_1^{\ell+2}(2\ell+3)N^{2\ell+3}} .
$$

No series convergence assumption on $T_i/t$ enters this finite expansion.

For comparison we also calculate an interval side by side for each isotope. The loss $\log\det(C+tI)-\log\det S_i$ is nonnegative and decreases with $C$ since its derivative in a positive direction is the trace pairing with $(C+tI)^{-1}-S_i^{-1}\preceq0$. Its maximum at $C=G_i$ summed over the shifts is

$$
 Q_i=\operatorname{tr}\psi(T_i)+\operatorname{tr}\psi(G_i)-
 \operatorname{tr}\psi(A_i(G_i)).
$$

This gives $[-Q_0,Q_1]$ for the missing difference. We intersect it with the one-sided result before stopping. The implementation stores both calculations and the old estimate separately. The old estimate and its further intersection are computed **after** the stop. Related extremal block extensions for individual shifted matrix inverses appear in [Zimmerling, Druskin and Simoncini](https://arxiv.org/pdf/2407.21505#page=12). For a positive matrix with an **exact** rigid kernel and increased masses, a sharper [ordered completion theorem](../math/completion.md) is available. We did not impose that kernel on the seven archived Hessians.

### The unstable pair

For a saddle let $s_i$ be the positive magnitude of its negative eigenvalue. Intersect the separate endpoint estimates of $\log(s_1/s_0)$ with the two directional estimates in [the shared-root derivation, equations (3)–(7)](../math/shared_roots.md). Under the Bell convention the added term is half this log ratio. Without that correction it is $\log\sin z_1-\log\sin z_0$ for $z_i=b\sqrt{s_i}/2$. For a fixed ratio this is monotone in the common scale because $z\cot z$ decreases on $(0,\pi)$. Evaluate both endpoint scales of $s_0$. At either scale include the possible inner maximum at $z_1=\pi/2$ and evaluate both endpoint ratios. If the relaxed rectangle reaches the pole, keep the original independent intervals. All evaluated models require the original upper magnitudes below the first pole.

## Reproduction and limits

Run from this directory with Python and NumPy. The fetch commands retrieve the public input files into the two named directories and verify the pinned bytes. Keep assertions enabled. The final command expects a new output file.

~~~sh
python -B oxygen.py ./ox --fetch
python -B rhodium.py ./rh --fetch
python -B check_extrema.py
python -B challenge.py ./ox ./rh --marginal --save replay.json
~~~

The [algebra check](check_extrema.py) made [792 comparisons](results/check_extrema.json) on 528 generated models including 264 saddle pairs with both conventions. There were no observed misses. The set includes 48 identical pairs and 120 ordered positive cases. For 155 saddle pairs the tested upper magnitude goes beyond the maximum of the sine, while still below the first pole. The [archived calculation](results/challenge.json) records the step history, product counts, final boxes, point controls and full-spectrum comparisons. An [additional oxygen replay](results/simple.json) uses the earlier independent root bounds.

The proof assumes the correct inertia, exact actions and exact arithmetic. The tests use ordinary binary64 and numerical tolerances. They provide neither directed rounding nor a bound on errors in the original Hessian. A wrong saddle index, a mismatched grid or inaccurate directional derivatives can invalidate the interpretation. The [noisy-data analysis](../math/noisy_local.md) gives separate hypotheses for extending such an interval. This replay does not estimate those errors. The counts are conditional on having selected the isotope sites in advance and include no measurements for unrelated labels.
