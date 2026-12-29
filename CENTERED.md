# Choosing storage after removing the one-body terms

This is a decision about all ordered entries of a direct Coulomb table. The benchmark permits an arbitrary sum of a left and a right one-body term for free. The error is divided by the norm of the remaining two-body part. No particular transition, density or molecular observable is singled out.

The [degree-five approximation](experiments/fifth.md) gives a center $K$ and an absolute radius $E$ for $X=R^3 H_c$, where $H_c$ denotes the centered table in [the block calculation](BLOCK.md). Throughout, $N=\|K\|_F>E\ge0$, $\eta=E/N$, $\beta=\arcsin\eta$. Distances and the scaling factor use bohr. The program returns unresolved when the ball includes the origin. Numerical examples evaluate real-arithmetic bounds in floating point without directed rounding.

## 1. One product with uniform relative error

Flatten by $(ij)|(ab)$ and let $P$ be the leading left and right singular vectors of $K$ in an outer product with unit Frobenius norm. Choose the sign so $\langle K,P\rangle\ge0$. Write $\alpha=\arccos(\langle K,P\rangle/N)$. For $\alpha+\beta<\pi/2$ a fixed product for the entire ball is

$$
  A=N\cos\beta\cos(\alpha+\beta)\,P,\qquad
  \sup_{\|X-K\|_F\le E}\frac{\|X-A\|_F}{\|X\|_F}
      =\sin(\alpha+\beta).
$$

**Proof.** Write $u=\sin(\alpha+\beta)$, $b=\cos(\alpha+\beta)$ and $a=N b\cos\beta$. Completing the square, the relative test is equivalent to $\|b^2X-aP\|_F\le ua$. The maximum left side on the ball is $\|b^2K-aP\|_F+b^2E=Nb\sin\alpha+b^2 E=ua$. Equality is attained. For any fixed direction $P'$, its line makes an angle of at least $\alpha$ with $K$ when it is a product, by the variational formula for the largest singular value. The ball reaches directions at angle $\beta$ from $K$ by tangency. Moving away from the line in the same plane attains at least $\min(\pi/2,\alpha+\beta)$ as an angle to that line, using an arbitrary perpendicular if the directions coincide. Distance to the line bounds the relative error of any fixed multiple from below. Thus this construction minimizes worst-case relative error over fixed single products for the entire ball. For $\alpha+\beta\ge\pi/2$ the zero estimator attains the optimal value one. This worst case allows every perturbation in the ball, including ones that need not come from a molecule.

The computation is small. Stack the vectorized one-body fields as rows of $F$. If $G=FF^\top=LL^\top$ is positive definite, $L^{-1}F$ has orthonormal rows and the nonzero singular values of $K=F^\top C F$ are those of $L^\top C L$. With unit leading singular vectors $u,v$ of this small matrix the two factors are the fields with weights $L^{-\top}u,L^{-\top}v$. Each is multiplied by $\sqrt{a/R^3}$ to produce a table in hartree. The nonzero columns of the coefficient matrix need not be mutually orthogonal.

The script writes two full FP32 matrices, reloads them, and measures factor differences from their FP64 constructions. For products $A_1\otimes A_2$ and $B_1\otimes B_2$ in unscaled units it adds

$$
 \frac{R^3}{N-E}
 \big(\|A_1-B_1\|_F\|A_2\|_F+\|B_1\|_F\|A_2-B_2\|_F\big)
$$

to the relative upper estimate. This accounts for the observed final conversion. It does not enclose errors in the integrals, Gram computation, singular vectors, inequality evaluations or later contractions. None of this construction uses a spectral geometry assumption.

## 2. Conditional minimum storage for the competing class

Allow arbitrary free $A\otimes I+I\otimes B$. Each charged summand stores all entries of four independent dense local maps in the **original** dimension $n$. Allow all six edges, with $xy\le D_0$ on the product of diagonal dimensions in each summand. Take $w$ bytes per entry. No assumptions on cancellation, number of terms or matrix symmetry of the fit are required. Counting even fixed nonzero coefficients, zeros and repeated parameters is essential. Tied, implicit and sparse storage require separate models.

Use the four orthogonal projections of leg dimension $r$ in [BLOCK.md](BLOCK.md). For the center each projected block has norm $\ell>0$ and absolute inner product $h_0$ with its unit identity. Let $c=h_0/\ell$, $s=2\ell/N$ and $\gamma=1/\sqrt2$. Let $B$ be the sum of the costs in [NETWORK.md](NETWORK.md). Under the cited ATG spectral hypotheses and the price-gap inequality of Zhu, Ren and Liu, the squared cosine in each projected block is bounded by $q=\min(1,B/(r^2)^\gamma)$. This follows because the projection is local at each of the four legs and kills all free terms. The cost does not increase. The projection imposes no requirement to store new arrays.

By the angle inequality and the sum of four squared residuals, the distance from $K$ to the line of any such candidate divided by $N$ is at least

$$
 z=s[c\sqrt{1-q}-\sqrt{1-c^2}\sqrt q]_+ .
$$

The ball can decrease the angle by at most $\beta$. The relative error is therefore at least $[z\sqrt{1-\eta^2}-\eta\sqrt{1-z^2}]_+$. To achieve a tolerance $0\le \varepsilon<1$, necessarily $z\le\sin\min(\pi/2,\arcsin\varepsilon+\beta)$. Write $t$ for this upper bound divided by $s$, clipped at one. Inverting the preceding inequality gives

$$
 B\ge(r^2)^\gamma[c\sqrt{1-t^2}-t\sqrt{1-c^2}]_+^2.
$$

The AM–GM slot count of [NETWORK.md, section 6](NETWORK.md) is at least $4wn D_0^{1/2-\gamma}B$ bytes. The factor $n$ is the number of output rows per local core before projection. This distinction permits a memory test with free one-body terms. The direct product above uses unrestricted matrices stored explicitly in a different layout. The lower bound on this class does not apply to it.

[Implementation](deltak/centered.py) · [Executable comparison](experiments/centered_storage.py) · [Algebraic tests](tests/test_centered.py)

## 3. β-carotene at 80 angstrom

Take the 3,880-orbital cc-pVQZ calculation, two equal translated copies, $r=D_0=1600$, $w=2$ and $\varepsilon=0.10$. We chose a 200 MB example after inspecting the bounds. It accommodates the two explicit cycles of side 80 and diagonal 40 whose raw arrays require 198.656 MB. Even allowing arbitrary combinations of all six edges with the same per-summand diagonal constraint gives a conditional minimum of **202.42 MB**. At 200 MB the conditional lower error is 11.44%. At 75 angstrom the minimum is 197.51 MB. That case remained open with the original remainder. A [29 December update using the signed moments](saddles/response/MOMENT.md) revises the conditional 75 Å lower estimate to 200.104 MB under the same storage rule. The original numerical records below are unchanged.

For the same centered target the [written and reloaded matrix pair](experiments/observations/centered-beta.json) has shape (2,3880,3880) and occupies **120,435,200 bytes** in FP32, plus 128 bytes for the NPY header. Its relative error estimate is at most about **7.34%** including a final-conversion allowance of about $5.50\times10^{-8}$. The matrix is indexed in the symmetric Löwdin basis of each fragment. This is a global estimate. No exact full table was formed. An ordered, fully dense FP64 array of the same dimensions would occupy 1,813 decimal TB. Conventional integral codes generally avoid such an array.

On [water with def2-SVP at 40 angstrom](experiments/observations/centered-water.json), the computed relative upper estimate is 25.984% and the direct four-center relative error is 25.832%. The one-product representation fails the 10% test. The success of this construction depends on the molecular shape and the error metric.

The memory counts apply to retained representations. Building them uses more memory. The bound does not imply a speed ratio, a limit on other formats, or an observable-specific guarantee. A representation that passes the upper test remains useful if the external spectral hypothesis is withdrawn. The conditional exclusion would then be unavailable.
