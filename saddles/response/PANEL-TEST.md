# A streamed two-sided test for the final orbital residual

29 December 2026 · [panel_test.py](panel_test.py) · [One-step target](NETWORK.md#from-a-residual-to-a-tensor-constraint) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

For a fixed real $d$-dimensional restriction, let $A$ be the gap-normalized electronic matrix and let $I+T$ be the **actual** candidate after every fit, power expansion, truncation and rounding step. The question is whether

$$
\|R\|_2\le \tau,\qquad R=I-A(I+T).
$$

The factors can be symmetric without commuting. The test bounds the largest singular value of $R$. It needs no inverse and applies to any real residual supplied in row order. It cannot account for a difference between the supplied operator and a different target. In particular, the product used to produce the panels must use the target $A$ even when the fitting procedure uses an approximation.

**Status.** The brackets below are deterministic in exact arithmetic. Their quality may depend on the starting frame. The code evaluates them in FP64 and reports a diagnostic margin. This note gives the proof and storage counts, with no measured molecular result or interval verification.

## 1. Obtaining a frame

Let $G=R^\mathsf T R$. On a row stream $R_i$, compute a block action as $GU=\sum_i R_i^\mathsf T(R_iU)$. Start from a seeded Gaussian frame and keep successive block Krylov directions, reorthogonalizing twice against earlier columns and removing numerically dependent directions. This is a use of the block-space idea in [Musco and Musco, Algorithm 2, p. 3](https://arxiv.org/pdf/1504.05477v4#page=3), here with a right-hand starting frame and a fixed scan budget. The approximation guarantees of randomized singular value algorithms are unnecessary.

Let $Q$ be **any** orthonormal frame of $q$ columns obtained this way or otherwise. One final scan computes

$$
S_i=R_iQ,\qquad Z_i=R_i-S_iQ^\mathsf T,\qquad
B=\sum_i S_i^\mathsf T S_i,\qquad C=\sum_i Z_i^\mathsf T S_i .
$$

Stack the $Z_i$ conceptually as $Z$. For $x=Qu+y$ with $Q^\mathsf T y=0$,

$$
\|Rx\|^2=u^\mathsf T B u+2 y^\mathsf T C u+\|Z y\|^2 .
\tag{1}
$$

The final scan recomputes every term from its input. Even a poor or rank-deficient initial block cannot invalidate (1) once the retained frame is orthonormal. The frame construction aims to reduce both $C$ and the unresolved tail.

## 2. A matrix bound on the tail

Maintain at most $\ell$ rows in a sketch $F$ of $Z$. The shrink operation is a panel variant of [Ghashami, Liberty, Phillips and Woodruff, Section 3, Algorithm 3.1, pp. 7–8](https://arxiv.org/pdf/1501.01711v2#page=7). At each step stack the preceding sketch and $Z_i$ to form $Y$. If the row budget is exceeded, compute its thin singular value decomposition. Let $\delta_i=\sigma_{\ell+1}(Y)^2$ and keep the first $\ell$ right singular vectors as rows with weights $\sqrt{[\sigma_j^2-\delta_i]_+}$. With room left, keep all rows and take $\delta_i=0$. For $\ell=0$ keep no rows and charge $\|Z_i\|_2^2$.

In the right singular basis, each eigenvalue of $Y^\mathsf T Y-F_{\rm new}^\mathsf T F_{\rm new}$ lies between zero and $\delta_i$. Add the matrix inequalities over the stream. With $\Delta=\sum_i\delta_i$,

$$
 F^\mathsf T F\preceq Z^\mathsf T Z\preceq F^\mathsf T F+\Delta I .
\tag{2}
$$

The rows of $F$ remain in $Q^\perp$, and so do the columns of $C$. Keep the entire common term $F^\mathsf T F$ in the lower and upper comparisons. This preserves information about how the coupling in (1) meets the strong directions of the tail.

## 3. The small eigenproblems

Choose orthonormal columns $V$ in $Q^\perp$ spanning $[C,F^\mathsf T]$. Write $C=VJ$ and $F^\mathsf T=VD$. The code uses only the upper triangular coordinate matrix from an unpivoted thin QR. If some columns are dependent, complete the coordinate frame in $Q^\perp$ as needed. Such a completion exists since $2q+\ell<d$. Equivalently the QR coordinates and the original columns have the same Gram matrix, so an isometry identifies their spans, even at deficient rank.

Define

$$
M(t)=
\begin{pmatrix}
 B&J^\mathsf T\\
 J&DD^\mathsf T+tI
\end{pmatrix}.
$$

Combining (1) and (2), with $y=Vv+y_\perp$, gives

$$
\lambda_{\max}(M(0))\le\|R\|_2^2
\le\max\{\lambda_{\max}(M(\Delta)),\Delta\}.
\tag{3}
$$

For the lower bound restrict to $y_\perp=0$. For the upper bound the unused squared length contributes at most $\Delta\|y_\perp\|^2$. Since $M(\Delta)-M(0)$ has norm at most $\Delta$ and $\lambda_{\max}(M(0))\ge0$, the bracket in (3) has width at most $\Delta$ on the **squared** scale. If the unresolved matrix has rank at most $\ell$, no positive shift is needed and (3) is exact.

**A second upper bound.** For $Z$ and for $R$ separately, take the least of the Frobenius norm, $\sqrt{\|\cdot\|_1\|\cdot\|_\infty}$, the square root of the sum of squared row-panel norms, and the spectral norm of the small nonnegative matrix of individual block norms when stored. The third follows by summing squared output lengths. For the fourth, bound the length in each output block by the sum over input blocks of the individual operator norm times the input length. Taking vector norms gives the claim.

Let $\gamma$ be the smaller of the squared tail bound just obtained and $\|F\|_2^2+\Delta$. Then $\|Z\|_2^2\le\gamma$. The [earlier arrowhead test](ctstream.py) replaces the last term of (1) by $\gamma\|y\|^2$. In the QR coordinates only the first $q$ rows $J_0$ of $J$ can be nonzero. Hence the upper estimate on the squared norm is

$$
\max\left\{\gamma,\lambda_{\max}
\begin{pmatrix}B&J_0^\mathsf T\\ J_0&\gamma I_q\end{pmatrix}\right\}.
\tag{4}
$$

For $\theta=\lambda_{\max}(B)>\gamma$, (4) is at most $\theta+\|C\|_2^2/(\theta-\gamma)$ by bounding the cross term in (1) and solving the scalar two-by-two problem. This explains the interest in a frame with small coupling. Either (3) or (4) can win when the separate block comparison improves the scalar tail cap.

**Lower witnesses.** For a leading unit eigenvector $z$ of $B$ with $\theta>0$, the normalized vector $RQz/\sqrt\theta$ on the left yields

$$
\|R\|_2^2 \ \ge\ \frac{\|R^\mathsf T RQz\|^2}{\theta}
=\theta+\frac{\|Cz\|^2}{\theta}.
$$

Indeed $R^\mathsf T RQ=QB+C$ and $Q^\mathsf T C=0$. The code also keeps the Ritz value, the largest row-panel and column norms for $R$ and $Z$, and (3). Since $Z=R(I-QQ^\mathsf T)$, all are valid lower witnesses. No spectral separation is required.

## 4. Interface, cost and checks

```python
from panel_test import certify

row = certify(stream, d=648, width=36, k=24, steps=2)
lo, hi = row["lower"], row["upper"]
```

Each call to `stream()` must yield `(slice(start, stop), rows)` in contiguous order, covering the square residual once. Rows have shape `(stop-start, d)` after slicing. Only the final panel can be short. The test reads the arrays and accepts a generator that reuses its panel buffer. Supply $d\ge3$, $1\le w<d$ for panel width $w$, positive $k$ and nonnegative `steps`. BLAS and OpenMP pools visible to `threadpoolctl` are limited to one worker inside the test.

Each frame expansion uses one scan. The last scan is always required. The initial seed is 20261229. The frame is capped at $\max(1,\lfloor(d-1)/3\rfloor)$ columns. Expansion stops early at the cap or upon numerical exhaustion. For the actual $q$ the sketch budget is

$$
\ell=\min\{\max(2w,q),\,d-1-2q,\,d-1-w\}.
$$

With the displayed inputs, a full expansion has 72 frame columns, 72 sketch rows, 18 panels per scan and three scans. This reads 1,259,712 scalar entries in 54 panels. Each residual panel has 23,328 entries. Each of $Q,C,F$ has 46,656 entries. A merged sketch has at most 108 rows and the largest reduced eigenproblem has order 216. No square residual, normal matrix or inverse is retained. These are logical array counts. Additional arrays include a second row panel, thin SVD and QR factors, linear algebra workspace, reduced matrices and two block comparisons of order 18. The comparison matrices are omitted when their order exceeds 96 or reaches $d$. The method trades extra scans and small decompositions for reduced storage. It does not imply a wall-time gain over a dense singular value computation.

The output includes `passes`, `counts`, the two small upper estimates, lower witnesses, squared shrink shifts and the hash of the final binary64 row data. `identical_scans` flags whether all scans had the same digest. If the stream changes, the inequalities still concern the last scan, but an end-to-end claim for a single frozen candidate requires reconciling that change.

For comparison to a target $\tau$, an exact upper bound at most $\tau$ is sufficient and a lower bound above $\tau$ is an exclusion. A bracket crossing $\tau$ leaves the test inconclusive. Numerical output includes a heuristic margin of
$[128\epsilon_{\rm mach}(d+N_{\rm panels}+q)+8\|Q^\mathsf T Q-I\|_2]\|R\|_F$ on each side. This margin is a diagnostic for ordinary evaluations. `interval_verified` is false. Resolving a near equality rigorously requires error control for the supplied rows, factorizations, reductions and eigenvalues.

Suggested independent small tests include a zero matrix, a nonsymmetric matrix with a known singular spectrum, unequal final panel lengths and a missed leading singular direction. Compare the returned interval with a dense singular value decomposition of the **same final residual**. In a separate one-pass control set `steps=0`. Any exact-arithmetic upper claim must hold even if the frame is a poor approximation.
