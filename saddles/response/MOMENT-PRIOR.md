# Multipole errors and signed moments for a neutral Coulomb block

29 December 2026 · [Coulomb storage study](https://github.com/ShokouP/Sk-pyscf-delta-k) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

The comparison in *CENTERED.md*, §§1–2 concerns the direct Coulomb table of two equally oriented translated copies of a monomer. For $n$ real orthonormal orbitals put $\rho=\sum_i\phi_i^2/n$. Removing the trace on each matrix factor replaces each orbital product by the neutral density $\phi_i\phi_j-\delta_{ij}\rho$. This is the orthogonal projection away from all $A\otimes I+I\otimes B$ in the Frobenius norm over ordered entries. Translating the origin to the mean of $\rho$ is a separate operation.

## What the multipole bounds control

* [Anapolitanos and Lewin, v2, Lemma 2.2, Eq. (43), p. 24](https://arxiv.org/pdf/1809.06110v2#page=24) give the mixed multipole expansion through total degree $N$ for two neutral signed measures supported in balls of radius $L/3$ about centers separated by $L$. Their scalar interaction error in the $C^2$ norm over rotations is bounded by $C L^{-N-2}$ times a product of weighted total variations. This already gives the degree-five power $L^{-7}$ for fixed compact sources. Gaussian orbital products have unbounded support.
* [Tymczak and Challacombe, Eqs. (13), (20)–(22), pp. 4–5](https://arxiv.org/pdf/cond-mat/0405678v1#page=4) separate Gaussian penetration from multipole truncation in a periodic Coulomb matrix build. Eq. (22) selects an expansion order for the periodic far field. Its derivation is referred to an unpublished work in that version. [Irmler and Pauly, Eqs. (19)–(20), (24)–(25) and §III B](https://doi.org/10.1063/1.5111054) use moments of individual orbital products to screen a four-center integral. Their [full text](https://opus.bibliothek.uni-augsburg.de/opus4/files/69945/69945.pdf#page=4) explicitly separates the overlap error from the bound for well-separated distributions.

In *experiments/fifth.md*, “Finite-distance error”, the squared kernel remainder passes through Bessel's inequality and the trace projection. For independent $X,Y$ of density $\rho$ and displacement $Re$ with $|e|=1$, the resulting bound on the squared Frobenius error of the **scaled** table $R^3 H_c$ is

$$
\frac{n^2}{R^6}\mathbb E\frac{|X-Y|^{12}}{|Re-X+Y|^2}.
$$

The interior estimate uses a twelfth moment. The exterior estimate still needs the Gaussian tails and the inverse-square potential bound. A sharper interior estimate leaves those inputs unchanged.

## How much does centering alone give?

For centered independent identically distributed Euclidean vectors with finite $m_{12}$, let $m_j=\mathbb E|X|^j$ and $\mu_j=\mathbb E[X|X|^{j-1}]$. The sharp bound using $m_{12}$ alone is

$$
\mathbb E|X-Y|^{12}\le 2^{11}m_{12}.
$$

The scalar case follows from Cox and Kemperman (1983) applied to $X,-Y$, as stated in [Ruzankin, Theorem A, Eqs. (4)–(5)](https://arxiv.org/pdf/1401.1007v1#page=1). For vectors, [Lindqvist, §10, inequality (I)](https://lqvist.folk.ntnu.no/p-laplace.pdf#page=71) bounds $2^{-10}|X-Y|^{12}$ by $(|X|^{10}X-|Y|^{10}Y)\cdot(X-Y)$. Independence and zero means make the latter expectation $2m_{12}$. Equal masses at $v,-v$ for $v\ne0$ attain equality.

**Counterexample to dropping the odd terms.** For scalar draws, the binomial expansion adds
$-440\mu_3\mu_9-1584\mu_5\mu_7$ to the even terms. This contribution can be positive even after centering. Give $-1,2,-t$ the respective weights $2-t^{-7},1,t^{-8}$, normalized by their sum $Z$, with $t>2$. Then $Z\mu_j=2^j-2+t^{-7}-t^{j-8}$ for odd $j$. Thus $\mu_1=0$, the next three odd moments tend to finite positive limits, and $\mu_9$ tends to $-\infty$. The contribution is positive for all sufficiently large finite $t$. This example is a direct check here. The [counterexample of Lifshits, Schilling and Tyurin, §5](https://arxiv.org/pdf/1205.1284#page=6) compares sums and differences without imposing zero mean. The signed-moment calculation uses additional radial moments to bound these cross terms in the angular chord estimate. No optimality for that larger set of inputs is assumed.

## Which fits are excluded?

[Cortes et al., v2, Eqs. (13), (27)–(28)](https://arxiv.org/pdf/2305.07009v2#page=5) already group orbital pairs by monomer for an SVD. [Zhu, Ren and Liu, v1, Lemma 7.1, Eq. (7.3)](https://arxiv.org/pdf/2612.31998v1#page=29) supply a correlation inequality for sums under spectral hypotheses. The storage calculation additionally needs four local projections, the radius above and a count of dense entries. Its 75 Å comparison at 200 MB is conditional on the spectral input and the declared dense, independent storage model. The fit may vary arbitrarily **within that class**. The comparison gives no general exclusion for shared parameters, sparse or implicit representations. This literature check includes no new molecular computation or independent enclosure of the stored numerical inputs.
