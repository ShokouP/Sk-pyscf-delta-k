# A saddle bound without a supplied positive spectral gap

29 December 2026 · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) · Supplement to [Local force-constant products](local_saddle.md)

Use the common-kernel model and notation of [Sections 1–7](local_saddle.md#1-target-and-information). After kernel elimination assume the real symmetric $A$ has exactly one negative eigenvalue and all others positive. Let $S_{\rm H}=I$, $S_{\rm D}=I+LL^\top$. The following modification of (13) needs only that inertia information and a unit witness $u$ with $u^\top A u<0$. It requires no numerical lower bound on the positive spectrum.

**Positive complement.** Take $q=Au/\|Au\|$. For an orthonormal basis $Q$ of $q^\perp$, the matrix $[u,Q]$ is invertible since $u^\top q\ne0$. Congruence gives

$$
[u,Q]^\top A[u,Q]=\operatorname{diag}(u^\top Au,Q^\top A Q).
$$

Thus $C=Q^\top A Q>0$ by inertia, regardless of the sign of $q^\top A q$. Use this $q$ in (5). Both $T_i$ are positive definite. The generalized Rayleigh principle gives the negative magnitudes a known positive lower bound

$$
s_i\ge l_i=-u^\top Au/(u^\top S_i u)>0.
$$

**Zero-endpoint quadrature.** In [Section 4](local_saddle.md#4-scalar-bounds-for-the-negative-roots-and-the-coupling-factors) set the left Radau node to zero. The same interpolation signs apply to $(\theta+x)^{-1}$ and $[(\theta+t)(\theta+x)]^{-1}$ for $x\ge l_i$ and $t>0$. Use the exact measure at cyclic termination. For $r_i=0$ use $s_i=-\alpha_i$ directly. Otherwise bracket the root within

$$
[l_i,\ -\alpha_i+R_i^{\rm L}(l_i)].
$$

Indeed $s_i=-\alpha_i+R_i(s_i)$ and $R_i$ decreases. On this bracket the increasing functions $\alpha_i+x-R_i^{\rm G}(x)$ and $\alpha_i+x-R_i^{\rm L}(x)$ give lower and upper roots respectively, clipping the lower root to $l_i$ if its function is already nonnegative there. Use (8) only at positive thermal shifts. Neither the Radau resolvent at zero nor its zero-shift coupling is needed.

**Summation.** In (13) use

$$
Z_-=\log\frac{s_{\rm H}^-}{s_{\rm D}^+\det S_{\rm D}},\qquad
Z_+=\log\frac{s_{\rm H}^+}{s_{\rm D}^-\det S_{\rm D}} .
$$

This follows from the full signed determinant including the negative mode. For every small matrix pair in (12) evaluate $\mathcal D_b(X,J)=\operatorname{tr}\psi_b(X)-\operatorname{tr}\psi_b(J)$ with

$$
\psi_b(x)=\log\frac{\sinh(b\sqrt x/2)}{b\sqrt x/2},\qquad \psi_b(0)=0 .
$$

The [hyperbolic product](https://dlmf.nist.gov/4.36.E1) gives $\psi_b(x)=\sum_{j\ge1}\log(1+x/t_j)$ also at zero. Thus a zero quadrature node causes no singular trace subtraction. The physical positive modes still have to be strictly positive.

**Product count.** Let $\mathcal U_j=\operatorname{span}\{W,\ldots,A^{j-1}W\}$ for $r$ seed columns. If $u\in\mathcal U_h$, storing powers through degree $h+m+1$ costs at most $r(h+m+1)$ products for $m$ quadrature steps. A shared witness improves this to **$r(h+m)+1$**. Indeed $q,Y,w_i\in\mathcal U_{h+1}$ columnwise, while $z,Cw_i,r_i$ lie in $\mathcal U_{h+1}+\operatorname{span}\{Aq\}$. Applying $T_i$ repeatedly adds at most one power of $A$ per step, with each mass correction returning to $\operatorname{ran}Y$. Hence $T_i^m r_i$ lies in $\mathcal U_{h+m+1}+\operatorname{span}\{A^{m+1}q\}$. The determinant residual already fits in $\mathcal U_{h+m+1}$. After the degree-$h+m$ seed products, one application to $A^m q$ supplies the only extra vector for all masses.

The count assumes exact arithmetic and excludes independent inertia certification. An invisible negative mode need not supply a local witness. A moving slice with nonzero discarded rotation columns requires the separate treatment in [Section 8](local_saddle.md#8-limits-missing-directions-and-a-finite-grid-extension).
