# Four patches with neutral Coulomb transitions

Can a pair of tensor networks preserve every transition amplitude between two fragments if the fit can also use arbitrary one-body terms for free? This example separates two choices of representation at **15% relative Frobenius error**. One unrestricted Kronecker product achieves less than 14.5% error on the transition table. The two networks defined below incur more than 22%, conditional on the cited spectral theorems. The comparison counts every ordered entry, including those whose exact value is zero.

## 1. The representation and its spectral bound

Set $k=40$ and $N=k^2=1600$. Each fragment has $2N$ real orthonormal orbitals. In vacuum atomic units let

$$
 H_{ijab}=\iint\frac{\phi_i^A(r)\phi_j^A(r)\phi_a^B(r')\phi_b^B(r')}{|r-r'|}\,dr\,dr'.
$$

After seeing $H$, the fit chooses $X=F+Z$. The free term is $F=L\otimes I+I\otimes M$ for arbitrary matrices $L,M$. The same bounds also hold if the free space is restricted to scalar multiples of $I\otimes I$. The paid part $Z$ sums two networks. The first has the form

$$
 Z^+_{ijab}=\sum_{\alpha,\beta=1}^s\sum_{p=1}^x\sum_{v=1}^y
 U_{i\alpha p}V_{j\beta p}W_{a\alpha v}R_{b\beta v}.
$$

The second exchanges $a,b$ and uses independent factors. Both have $(s,x,y)=(2k,k,k)$. Coefficients may be complex and cancellation is allowed.

Apply any linear map on each of the four indices separately to produce an $N\times N\times N\times N$ tensor $C$ from $Z$. Write $Y_{ijab}=\delta_{ij}\delta_{ab}$ in these dimensions. The spectral input gives, for $C\ne0$,

$$
 \frac{|\langle C,Y\rangle|^2}{\|C\|_F^2N^2}
 \le q=\frac{2s(xy)^{1/\sqrt2}}{N^{\sqrt2}}
 =4k^{1-\sqrt2}<0.87. \tag{1}
$$

For the last inequality use $\sqrt2-1>12/29$ and $40^{12}87^{29}>400^{29}$.

**Source and specialization.** Equation (1) specializes [Zhu, Ren and Liu, Lemma 7.1](https://arxiv.org/pdf/2612.31998v1#page=29). We use [OpenAI, *Arithmetic tensor geometry*, revision 2c4c41bc](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex), Theorems 1.1, 5.8 and 8.3 (*Correlation with shared labels*). Place $i,j$ at opposite vertices of an auxiliary unit square and $a,b$ at the other two vertices. Its half-perimeter is 2. Each network uses two side labels of size $s$ and two diagonal labels of sizes $x,y$. Each compatible spectral functional therefore bounds a single term by $2\log_2 s+\sqrt2\log_2(xy)$. Direct-sum additivity in the exponential normalization and local summation bound the functional on $C$ by $2\log_2(2s(xy)^{1/\sqrt2})$. The target has weight $2\sqrt2\log_2 N$. Substituting in Theorem 8.3 gives (1) for positive correlation. Zero correlation satisfies it immediately. The four maps are absorbed in the factors.

## 2. Local orbitals and the transition table

Place fragments $A,B$ in layers at heights $0,D$ with $D>0$. Each layer has two patch centers at planar coordinates $(\pm\sqrt3 D/2,0)$. In both patches of $A$ copy the same $N$ planar offsets $u_i$. In both patches of $B$ copy offsets $v_a$. All offsets have length at most $D/4$. At each site place a translate of a normalized real smooth radial orbital supported in a ball of radius $\rho$. Require disjoint balls. For example, a centered $k\times k$ grid of spacing $3\rho$ in each patch works with $D=9k\rho$. Its largest offset is $3(k-1)\rho/\sqrt2<D/4$. Centers in different patches of the same layer are at least $(\sqrt3-1/2)D$ apart. This keeps the local orbital size fixed while the separation grows with $k$.

For each fragment combine the two copies of each orbital into

$$
 e_i=(\phi_{+,i}+\phi_{-,i})/\sqrt2,\qquad
 o_i=(\phi_{+,i}-\phi_{-,i})/\sqrt2 .
$$

The two families are mutually orthogonal, so every transition density $e_i o_j$ has integral zero. Let $P$ select $e^A,o^A,e^B,o^B$ on the four indices and put $T=PH$. Both terms of $PF$ vanish. Exchanging the two choices on either fragment gives four mutually orthogonal blocks $P_\nu$, all with $P_\nu H=T$ in their own coordinates. Thus

$$
 \|H-F-Z\|_F^2\ge \sum_{\nu=1}^4\|T-P_\nu Z\|_F^2. \tag{2}
$$

For each pair $(i,a)$ put $\delta=(u_i-v_a)/D$, $r=|\delta|\le1/2$ and $z=\delta_x$. The nonzero entries of $H$ occur when both original orbital pairs are diagonal. For $(i,a)$ their values, multiplied by $D$ and indexed by the two patch signs, are

$$
 K_{ia}=\begin{pmatrix}f&g_+\\g_-&f\end{pmatrix},
 \qquad f=(1+r^2)^{-1/2},\qquad g_\pm=(4+r^2\pm2\sqrt3 z)^{-1/2}.
$$

Indeed, the spherical average of the Coulomb kernel over radius $t$ at distance $R>t$ is $\tfrac12\int_{-1}^1(R^2+t^2-2Rtu)^{-1/2}\,du=1/R$. Integrate over radii and apply the identity to both disjoint balls. Products of distinct site orbitals vanish pointwise. Each diagonal transition density is half the difference of the two site densities. Consequently, with $\bar g=(g_++g_-)/2$,

$$
 T_{ijab}=\delta_{ij}\delta_{ab}\,w_{ia}/D,\qquad
 w_{ia}=(2f-g_+-g_-)/4=(f-\bar g)/2. \tag{3}
$$

This four-distance difference occurs in the extended dipole approximation of [Kenny and Kassal, *J. Phys. Chem. B* **120** (2016), p. 26, Eqs. (2), (4), (5)](https://www.kassal.group/assets/papers/kassal015.pdf#page=2). Here disjoint radial supports make (3) exact. With one electron on each fragment, $T_{ijab}$ is the Coulomb matrix element from $o_j^A\wedge e_a^B$ to $e_i^A\wedge o_b^B$. The exchange term vanishes by disjoint support. This construction makes no assumption that these states are low-energy eigenstates and gives no rate or spectroscopic prediction.

## 3. Error bounds with three different denominators

**Full transition table.** At fixed $r$, convexity of $t^{-1/2}$ makes $\bar g$ smallest at $z=0$ and largest at $|z|=r$. The latter value is the average of $h(\sqrt3\pm r)$ for $h(t)=(1+t^2)^{-1/2}$. Since $h''(t)=(2t^2-1)/(1+t^2)^{5/2}>0$ throughout this interval, the average increases with $r$. Hence

$$
 (4+r^2)^{-1/2}\le\bar g\le
 \tfrac12\big[(17/4+\sqrt3)^{-1/2}+(17/4-\sqrt3)^{-1/2}\big]<0.520.
$$

The two summands are below $0.409$ and $0.631$ by squaring with $1.732<\sqrt3<1.733$. Also $f\ge2/\sqrt5>0.894$, and $f-(4+r^2)^{-1/2}$ decreases with $r$. Thus $\ell=0.187<w_{ia}\le u=0.250$.

Let $\mathbb E$ average over all $N^2$ pairs and set $m=\mathbb Ew$. Then $\|T\|_F=N\sqrt{\mathbb Ew^2}/D$ and $\langle T,Y\rangle=N^2m/D$. Averaging $(w-\ell)(w-u)\le0$ gives $\mathbb Ew^2\le(\ell+u)m-\ell u$. Using $((\ell+u)m-2\ell u)^2\ge0$ gives

$$
 c=\frac{m}{\sqrt{\mathbb Ew^2}}\ge\frac{2\sqrt{\ell u}}{\ell+u}>0.989,\qquad
 \sqrt{1-c^2}\le\frac{u-\ell}{u+\ell}=\frac{63}{437}<0.145.
$$

For $C=P_\nu Z\ne0$, (1) bounds the component of $C/\|C\|_F$ along $Y/N$ by $\sqrt q<c$ in absolute value. Cauchy–Schwarz on the perpendicular components bounds its absolute correlation with $T$ by $c\sqrt q+\sqrt{1-c^2}\sqrt{1-q}$. Taking the distance to the line spanned by $C$ gives

$$
 \frac{\|T-C\|_F}{\|T\|_F}\ge c\sqrt{1-q}-\sqrt{1-c^2}\sqrt q
 >0.989(0.36)-0.145(0.933)>0.22.
$$

The zero candidate has relative error one. The orthogonal projection $(m/D)Y$ is one Kronecker product with relative error $\sqrt{1-c^2}<0.145$.

**Residual after free terms.** Let $H_0$ be the orthogonal residual of $H$ after projection onto the chosen free space. For signs $\sigma,\tau=\pm1$ the corresponding entry of $K_{ia}$ equals

$$
 A+p\sigma-p\tau+w_{ia}\sigma\tau,\qquad
 A=(f+\bar g)/2,\qquad p=(g_+-g_-)/4.
$$

Since $\bar g>0.485$ and $0.408<g_\pm<0.631$, we have $|A-3/4|<0.061$ and $|p|<0.056$. Subtracting the free scalar $(3/(4D))I\otimes I$ and using orthogonality of the four sign functions gives

$$
 \|H_0\|_F^2\le\frac{4N^2}{D^2}(\mathbb Ew^2+0.061^2+2\cdot0.056^2),\qquad
 \frac{2\|T\|_F}{\|H_0\|_F}\ge\frac{\ell}{\sqrt{\ell^2+0.061^2+2\cdot0.056^2}}>0.88.
$$

By (2), $\|H-F-Z\|_F/\|H_0\|_F>0.88(0.22)>0.19$, even after optimizing $F$.

**Original integral table.** For $t=r^2\le1/4$, using $z^2\le t$ gives

$$
 2f^2+g_+^2+g_-^2\le\frac2{1+t}+\frac{2(4+t)}{16-4t+t^2}\le\frac52.
$$

The last inequality reduces to $t(56-23t+5t^2)\ge0$. Thus $\|H\|_F\le\sqrt{5/2}\,N/D$. By (1) the distance from $(\ell+u)Y/(2D)$ to any candidate line is at least $(\ell+u)\sqrt{1-q}\,N/(2D)$. Its distance to $T$ is at most $(u-\ell)N/(2D)$. Subtracting yields $\|T-C\|_F>0.047N/D$, so (2) gives $\|H-F-Z\|_F/\|H\|_F>0.094/\sqrt{5/2}>0.059$. This bound leaves 10% error on the original table undecided.

## 4. Why the zero entries matter

Flatten $T$ with rows $(i,b)$ and columns $(j,a)$. Summing squared output errors over the input basis gives the squared Frobenius error. For each candidate, at least one basis input therefore has relative error above 22% in its complete output vector. The input may depend on the candidate.

If the test checks only $i=j,\ a=b$, one smaller network fits **every** requested value exactly. For an arbitrary array $J_{ia}$ identify $i$ with $(\alpha_i,\beta_i)\in[k]^2$ bijectively. Take $(s,x,y)=(k,1,k)$ in the first network and set

$$
 U_{i\alpha1}=\delta_{\alpha,\alpha_i},\quad
 V_{j\beta1}=\delta_{\beta,\beta_j},\quad
 W_{a\alpha v}=J_{(\alpha,v),a},\quad R_{b\beta v}=\delta_{\beta,v}.
$$

Then $Z^+_{ijab}=J_{(\alpha_i,\beta_j),a}$, so $Z^+_{iiaa}=J_{ia}$. Set $J_{ia}=w_{ia}/D$, pad unused indices with zeros and set the other network to zero. The four factors lift to the original orbital spaces by the four basis inclusions defining $P$. Errors outside the tested positions are unrestricted. A single prescribed linear contraction is easier still, since any nonzero linear functional can be matched by scaling a coordinate tensor. These are statements about representability given the target values.
