# Recovering rotational Hessian products on an atom-centered DFT grid

29 December 2026 · This note extends [the torque identity, Eq. (10)](isotopes.md#4-what-a-zero-rotation-approximation-costs) to a quadrature with fixed laboratory angular directions. The target is the Cartesian energy Hessian $K$ at a given geometry, possibly far from a nuclear stationary point. The [isotope update](../local/BOUND.md#what-is-known) uses full products with the rigid columns. A separate formula below suffices when only the three-by-three rotational block is needed.

**Result.** Rotate the angular offsets of all atom-centered grids at fixed nuclei. For each generator $\Omega$, the desired column equals $\Omega g$ minus the **relaxed angular derivative of the nuclear gradient**. The direct angular source is entirely a quadrature derivative when all other energy terms are rotationally covariant. Obtaining a full column generally also requires the action of the mixed nuclear–orbital derivative. The small rotational block avoids that action.

## 1. The two rotations

Write $x$ for the stacked atomic positions, $c$ for a fixed origin repeated over atoms, $\xi=\Omega(x-c)$ and $Q_\alpha=\exp(\alpha\Omega)$. Use the same three-dimensional rotation on each atom. The grid consists of points $r_g=x_{A(g)}+d_g$ on host atoms $A(g)$ with radial and angular weights $w_g^0$ and geometry-dependent partition fractions $p_g$. A grid perturbation replaces $d_g$ by $Q_\alpha d_g$ **at fixed nuclei**. The ordinary nuclear derivative translates the host point with its atom at fixed $d_g$ and differentiates the partition fractions.

Let $\mathcal E(x,u,d)$ be the electronic plus nuclear energy in independent orbital coordinates $u$, with orthogonality constraints already included. Assume a smooth discretization, a locally unique stationary electronic branch with fixed occupations, and a nonsingular orbital Hessian after removing redundant rotations. Let $E(x,d)$ be its stationary value. Assume simultaneous rotation of nuclei, orbital functions and grid leaves the energy unchanged. This requires complete angular shells for the adopted basis and auxiliary space, rotationally scalar interactions and no unrotated external field. Quadrature rules, partition functions and any other numerical approximations must transform consistently. Density screening, point deletion or an electronic branch switch can violate smoothness.

Set $g=E_x$ and $K=E_{xx}$ at fixed offsets. Covariance gives
$$
 E(c+Q_\alpha(x-c),Q_\alpha d)=E(x,d),\qquad
 g(c+Q_\alpha(x-c),Q_\alpha d)=Q_\alpha g(x,d).
$$
Differentiation at zero yields
$$
 \boxed{K\xi=\Omega g-\partial_\alpha g(x,Q_\alpha d)|_0.} \tag{1}
$$
In particular $g^T\xi=-E_\alpha$. The sign in (1) refers to the **energy gradient**. Negate a reported mechanical force first. An exactly co-rotating grid prescription gives a rotation-invariant nuclear energy if the complete prescription transforms covariantly in a neighborhood. Including all derivatives of that prescription then gives $K\xi=\Omega g$. It vanishes at a nuclear stationary point.

For a grid of absolute laboratory points held fixed under nuclear translation, simultaneous rotation acts on the absolute points about $c$. Equation (1) uses that different angular derivative. Translation products can also be nonzero for such a grid. In contrast, atom-centered points that translate with their hosts and use relative-distance partitions preserve translations under the stated hypotheses. Rebuilding such a grid at displaced geometries while dropping its derivatives from the reported gradient may produce a nonsymmetric Jacobian.

The continuous-rotation term appears in [Wang et al., O1NumHess, Appendix A, Eqs. (44)–(46)](https://arxiv.org/html/2508.07544v1#A1). [Shang and Yang, Sec. 3.1 and Table 3](https://arxiv.org/pdf/1801.00166v2) analyze moving numerical grids. [Bootsma and Wheeler, Fig. 1](https://doi.org/10.26434/chemrxiv.8864204.v5) show orientation effects on DFT derivatives. These precedents motivate separating the finite angular response.

## 2. An orbital response driven by quadrature

At the geometry of interest, denote partial derivatives of $\mathcal E$ by
$$
 H=\mathcal E_{uu},\qquad B=\mathcal E_{ux},\qquad
 b=\mathcal E_{u\alpha},\qquad a=\mathcal E_{x\alpha}.
$$
Here $\alpha$ always acts on the offsets alone. The electronic stationary equation gives $u_\alpha=-H^{-1}b$. Stationarity also gives $g=\mathcal E_x$. Consequently
$$
 \boxed{Hz=b,\qquad K\xi=\Omega g-a+B^Tz.} \tag{2}
$$
The three directions share the same coupled-perturbed Kohn–Sham operator. For a previously computed nuclear orbital response $u_v=-H^{-1}Bv$, the scalar correction is $v^TK\xi=v^T(\Omega g-a)-u_v^Tb$. This follows from the symmetry of $H$.

For a semilocal functional let $e_{\rm xc}$ be its **volume** energy density, including the density multiplier when the functional returns energy per particle. If only this term depends on the quadrature orientation, at fixed orbitals
$$
 q=\mathcal E_\alpha
 =\sum_g w_g^0(\Omega d_g)\cdot
 \nabla_r\big[p_g(r;x)e_{\rm xc}(r;x,u)\big]_{r=x_{A(g)}+d_g}.
$$
Thus $b=q_u$ and $a=q_x$. The spatial derivative acts on the partition as well as the density and its required derivatives. A grid-dependent exchange, nonlocal correlation or another numerical integral adds its own angular derivative. The entire target response, including non-grid terms, enters $H$ and $B$.

### A concrete closed-shell implementation

At $x_0$ choose occupied and virtual columns $C,V$ orthonormal together in the AO overlap $S_0$. Use the graph $\operatorname{span}(C+Vu)$. First normalize those columns in $S_0$ to obtain $Y(u)$, then use $Y(u)[Y(u)^TS(x)Y(u)]^{-1/2}$ at neighboring geometries. The graph has fixed AO coefficients at fixed $u$ and the overlap derivative is explicit. Use real closed-shell density $P=2CC^T$ at the reference. For $V_{\rm xc}=\partial\mathcal E_{\rm xc}/\partial P$ in the trace convention and $\dot V_{\rm xc}=\partial_\alpha V_{\rm xc}$ at fixed $P$,
$$
 b=4V^T\dot V_{\rm xc}C,\qquad
 a_k=\partial_\alpha g_{{\rm xc},k}^{P}
   -2\operatorname{tr}\!\left[(C^T\dot V_{\rm xc}C)(C^TS_{x_k}C)\right].
 \tag{3}
$$
Here $g_{\rm xc}^{P}$ differentiates moving AO centers, points and partition weights at fixed density **matrix**. The second term follows from $P_{x_k}=-2C(C^TS_{x_k}C)C^T$ in this graph at $u=0$. The factor four follows by varying $C$ as $V\,du$. A response routine using one quarter of the orbital Hessian must divide $b$ by four too.

Equation (3) can be evaluated by centered differences of two fixed-density XC passes on $Q_{\pm h}d$. Recompute the partition at the rotated points. Use the same offsets for the Fock and the moving-grid gradient. Some gradient routines regenerate atomic points internally, as in [PySCF's grid response generator](https://pyscf.org/_modules/pyscf/grad/rks.html#grids_response_cc). Changing only an assembled coordinate array can leave the derivative on the original grid. For a GGA, differencing complete first derivatives avoids implementing a separate third spatial derivative of the AO functions.

**Combined trial-gradient route.** Let $G(x,u,d)=\mathcal E_x(x,u,d)$ in the graph above, evaluated as a partial nuclear gradient at the supplied occupied space. For a trial solve $\hat z$, form
$$
 \widehat{k}_\Omega=\Omega g-
 \frac{G(x,-h\hat z,Q_h d)-G(x,+h\hat z,Q_{-h}d)}{2h}. \tag{4}
$$
The two evaluations use **identical nuclear coordinates**. The graph follows the first-order relaxed grid response. Equation (4) gives $\Omega g-a+B^T\hat z+O(h^2)$ when the gradient path has bounded third derivative. Each partial gradient must include overlap, auxiliary-basis, moving-grid and other target terms at the supplied density. One can reuse integral objects at a common geometry. The density-dependent contractions still change. A cheaper response operator may generate a trial direction, but the residual for the estimate below must be measured with the target operator.

For $\sigma_{\min}(H)\ge\mu>0$ and an exact angular source, the solve contribution to column error is bounded by $\|B\|_2\|H\hat z-b\|_2/\mu$. If $b$ is approximated, add its error to the residual norm. A bound $M_3$ on the third derivative along the combined path gives $M_3h^2/6$ for the stencil. Each endpoint gradient error bounded by $\epsilon$ adds at most $\epsilon/h$. These are conditional bounds. An occupied–virtual orbital energy gap alone does not establish $\mu$ for the interacting response.

## 3. The smaller block needs no mixed nuclear derivative

Let $W=[\xi_1,\xi_2,\xi_3]$ and use the simultaneous angular chart $Q(\alpha)=\exp(\sum_a\alpha_a\Omega_a)$. Write $b$ now for the three-column source and $D=\mathcal E_{\alpha\alpha}$ for the fixed-orbital angular curvature. Define
$$
 P_{ab}^{\rm geom}=\tfrac12 g^T(\Omega_a\Omega_b+\Omega_b\Omega_a)(x-c).
$$
Then
$$
 \boxed{W^TKW=D-b^TH^{-1}b-P^{\rm geom}.} \tag{5}
$$
Indeed joint covariance identifies $E(x,Q(\alpha)d)$ with $E(c+Q(\alpha)^{-1}(x-c),d)$. Its angular Hessian on the left is the stationary Schur complement. On the right the first derivatives of the coordinate path are $-\xi_a$ and the second derivatives give $P^{\rm geom}$. The connection term remains at a nonstationary geometry. Ordered products of two rotations require care because their mixed derivative can include a commutator. Polarizing single-generator curvatures uses the stated simultaneous chart.

If $H\succeq\mu I>0$, form the approximate block
$$
 T=D-b^T\widehat Z-\widehat Z^Tb+\widehat Z^TH\widehat Z-P^{\rm geom},
 \qquad L=H\widehat Z-b .
$$
Completing the square gives
$$
 T-\mu^{-1}L^TL\preceq W^TKW=T-L^TH^{-1}L\preceq T .
$$
The solve error is quadratic in the residual for this block. With an invertible indefinite $H$, only a two-sided norm bound follows from a singular-value lower bound. This calculation needs $D,b,H$ and the known gradient. It says nothing by itself about the unseen internal rows of $KW$ required by [the full isotope response](../local/paired.py).

**Why the full column needs more information.** In planar relative polar coordinates $(r,\theta)$ with grid angle $\alpha$ take
$$
 \mathcal E=U(r)+\tfrac12 h u^2+\lambda\sin(\theta-\alpha)u+c_1(r-r_0)u,\qquad h>0.
$$
At $r=r_0>0$, $\theta=\alpha=u=0$ the electronic solution is stationary. The nuclear gradient, all derivatives of the angle-dependent integrand, the orbital Hessian $h$ and the pure angular curvature are independent of $c_1$. Yet the relaxed energy subtracts $[\lambda\sin(\theta-\alpha)+c_1(r-r_0)]^2/(2h)$ from $U(r)$. Its mixed radial and angular derivative is $-c_1\lambda/h$. This is the radial component of $K\xi$ there. Gradient and explicit quadrature derivatives cannot determine it without a mixed response or equivalent information.

## 4. Finite electronic residuals

The spatial rotation of a complete AO shell acts by a coefficient map independent of nuclear position. In the fixed AO graph above the induced occupied-subspace transformation $T_\alpha u$ is also independent of $x$. Define $\eta(u)=\partial_\alpha T_\alpha u|_0$. For example, partition the infinitesimal AO coefficient map in the fixed $[C,V]$ basis into occupied and virtual blocks $J_{oo},J_{ov},J_{vo},J_{vv}$. The graph transformation has generator $\eta(u)=J_{vo}+J_{vv}u-uJ_{oo}-uJ_{ov}u$. This follows by transforming the graph columns and dividing on the right by their transformed occupied block.

At any graph point, joint covariance gives
$$
 \mathcal E_x^T\xi+\mathcal E_u^T\eta+\mathcal E_\alpha=0.
$$
Take any smooth approximate electronic path $\hat u(x)$ at fixed offsets. Put $e=\mathcal E_u$, $\hat g=\mathcal E_x$ along it. A directional derivative $D_\xi$ now follows this approximate path. Differentiating the identity separately in $x$ and $u$ gives
$$
 \mathcal E_{xx}\xi=\Omega\hat g-a-B^T\eta,\qquad
 B\xi+H\eta+(\partial_u\eta)^Te+b=0 .
$$
Since $D_\xi e=B\xi+H D_\xi\hat u$, an invertible local $H$ yields
$$
 \boxed{D_\xi\hat g=\Omega\hat g-a+
 B^TH^{-1}\big[b+(\partial_u\eta)^Te+D_\xi e\big].} \tag{6}
$$

At full stationarity along the branch both residual terms vanish. A small central residual alone gives no control on its derivative. A moving orbital gauge may give an extra $-(\partial_x\eta)^Te$ in (6). The derivative of the approximate **energy** also contains $(D_x\hat u)^Te$ beyond $\hat g$. The Jacobian of the usual partial gradient need not be symmetric at finite residual.

If a finite-iteration algorithm and its starting guess transform covariantly under simultaneous rotation, its reported gradient field obeys (1) as a vector-field identity using the algorithm's own angular derivative. This requires consistent stopping decisions, occupied subspaces and grid construction. The identity alone does not certify the stationary Hessian. A switch in solver history or convergence branch can destroy differentiability.

## 5. A proposed discrimination test

1. Choose a nonstationary, generically oriented geometry. Hold the atomic basis, auxiliary model, grid rule, occupation and electronic branch fixed. Confirm the total-gradient translation sum and the scalar sign check $g^T\xi=-E_\alpha$ separately. Torque near zero at one point does not establish a small torque derivative.
2. For each axis compare a direct nuclear stencil along $x\pm h\xi$ with $\Omega g$ minus the centered gradient difference at **fixed geometry** and fully relaxed $Q_{\pm h}d$. These paths agree to first order. Use radians for $h$ and the same unnormalized generator on both sides. Check step halving and tighter electronic stopping separately.
3. Compare Eq. (4) against the relaxed angular stencil. Record the target linear-response residual, the explicit source, the effect of omitting $B^Tz$, and the rigid block discrepancy against Eq. (5). Include full costs for both XC passes, block response solves, mixed contractions and any fallback. No timing reduction follows from column counts alone.
4. For isotope coordinates let the actual normalized rigid columns be $R=[T_{\rm trans},W]L_0$. Under exact translations use $KR=[0,KW]L_0$. A change of rotation origin only adds translation columns. If the isotope corrections occupy a proper subspace of the rotations, apply the formulas to a basis of that subspace as in [the projection update](../audit/local_projection.md#2-force-update-and-the-exact-cost-in-hessian-directions). Retain the gradient sign and normalization when comparing projected products.

These are proposed checks. The identities use a common smooth energy and the explicitly stated response assumptions. No molecular test, speed measurement or experimental claim is made here.

Text licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
