# Can finite conversion change the inferred channel selectivity?

29 December 2026 · This note analyzes the cumulative-product convention in [mixture.py](../local/mixture.py), specifically **low**, **finite**, **region** and the arithmetic mean in **assess**. All examples are analytic. No measured or computed isotope factors are evaluated here.

**Answer.** Yes. Even one site with a strictly increasing response to selectivity at both zero and finite conversion can give disjoint admissible selectivity intervals. This can occur for isotope factors arbitrarily close to unity. It does not imply a displacement for a specific panel. The tests below distinguish loss of a fixed proposed ratio from loss of every ratio in the low-conversion fit.

## 1. The measured quantity and an exact band test

Take initially equal, noninterconverting pools R and S. In units of the R light rate, their light rates are $1,s$ with $0<s<\infty$. Scaled time is $\tau$. For a carbon site $j$, including the reference C5, let $a_j=1/K_{Rj}$ and $b_j=1/K_{Sj}$, with positive light-over-heavy factors. Heavy rates are $a_j,sb_j$. Use the same time for light and tracer depletion. The light conversion and the cumulative heavy fraction are

$$
 f=1-\tfrac12(e^{-\tau}+e^{-s\tau}),\qquad
 Y_j=1-\tfrac12(e^{-a_j\tau}+e^{-sb_j\tau}).
$$

For fixed $s$ and $0<f<1$ there is exactly one positive time, since light conversion increases strictly from zero to one. The normalized cumulative product ratio is $Y_j/Y_5$. The reported apparent isotope factor additionally applies a logarithmic correction,

$$
 A_j(f,s)=\frac{L(f)}{L(fY_j/Y_5)},\qquad L(w)=-\log(1-w).
$$

It requires $0<fY_j/Y_5<1$. A domain failure precludes using this convention. For $0<l_j\le u_j<\infty$ define $h_f(v)=[1-(1-f)^{1/v}]/f$. Inverting the strictly decreasing relation between $A_j$ and the product ratio gives

$$
 \boxed{\quad l_j\le A_j(f,s)\le u_j
 \quad\Longleftrightarrow\quad
 h_f(u_j)Y_5\le Y_j\le h_f(l_j)Y_5.\quad}
$$

The right side itself guarantees the logarithm domain. In particular the sign of the shift from any candidate value $v$ is the sign of $h_f(v)Y_5-Y_j$ on that domain. These inequalities give a fixed-$s$ test without subtracting close logarithms. One can enclose $\tau$ by bisection with endpoints $L(f)/\max(1,s)$ and $L(f)/\min(1,s)$, and bound each yield at the endpoints by monotonicity. Numerical certification requires outward bounds including the elementary functions.

At zero conversion the continuous extension is
$$
 A_j(0,s)=\frac{a_5+s b_5}{a_j+s b_j}.
$$
Its two band inequalities are linear after clearing the positive denominator. Intersect them over sites and with $s>0$ to obtain the interval $S_0$, possibly empty or unbounded. Define $S_f$ by the finite inequalities. For a fixed prediction $s_*$ test membership directly. For an unknown selectivity ask separately whether $S_0\subseteq S_f$ (all old fits survive), $S_0\cap S_f\ne\varnothing$ (some fit survives), or $S_f\setminus S_0\ne\varnothing$ (a new fit appears). Band compatibility alone supplies no statistical coverage guarantee.

## 2. The leading bias and inverse sensitivity

Use the initial S flux fraction $p=s/(1+s)$ and scaled time $w=(1+s)\tau/2$. Put

$$
 m_j=(1-p)a_j+p b_j,\qquad
 v_j=((1-p)a_j-p b_j)^2,\qquad A_{0j}=m_5/m_j .
$$

The two rates in $w$ units have mean $m_j$ and variance $v_j$. The light mean is one. As $f\downarrow0$,

$$
 \frac{A_j(f,s)}{A_{0j}}=1+f\,d_j(p)+O(f^2),\qquad
 d_j(p)=\frac12\left[(1-m_5)(1-m_j/m_5)+\frac{v_j}{m_j}-\frac{v_5}{m_5}\right].
$$

Indeed $Y_j=m_jw-(m_j^2+v_j)w^2/2+O(w^3)$ and $w=f+O(f^2)$. Divide the two yield series and use $L(z)=z+z^2/2+O(z^3)$. The expansion is uniform for $p\in[0,1]$ with fixed positive factors. The scaled rates are bounded there, all site means are bounded away from zero, and the light conversion has derivative one at $w=0$. Endpoint values are limiting rate ratios. The reference contribution need not vanish even for small absolute isotope effects.

For one exact target attained at an interior $p_0$ with $A_{0j}'(p_0)\ne0$, the local inverse satisfies

$$
 A_{0j}'(p)=\frac{b_5a_j-a_5b_j}{m_j^2},\qquad
 p_f=p_0-f\frac{A_{0j}(p_0)d_j(p_0)}{A_{0j}'(p_0)}+O(f^2).
$$

This follows by implicit differentiation. A small forward change can move the fitted ratio substantially when the channel contrast is weak. If the derivative vanishes, this site is uninformative about selectivity at zero conversion. The expansion alone cannot certify a finite-conversion threshold crossing.

## 3. Varying selectivity at a fixed conversion

Eliminate time by setting
$$
 x=e^{-\tau},\quad y=2(1-f)-x=e^{-s\tau},\qquad
 s=\log y/\log x .
$$
As $x$ runs from $\max(0,1-2f)$ to $\min(1,2(1-f))$ with endpoints excluded, $s$ increases strictly from zero to infinity. The numerator becomes more negative and the negative denominator increases toward zero or remains bounded away from it. Now

$$
 Y_j=1-\tfrac12(x^{a_j}+y^{b_j}),\qquad
 D_j=a_jx^{a_j-1}-b_jy^{b_j-1}.
$$

Since $dY_j/dx=-D_j/2$, the sign of $\partial A_j/\partial s$ at fixed $f$ is exactly the sign of

$$
 D_jY_5-D_5Y_j .
$$

A fixed sign on the domain makes each band preimage an interval there. The orientation may differ by site. Intersect the site intervals to test compatibility. If the sign changes, retain **all** components. Testing the endpoints of $S_0$ alone can then miss an interior violation.

For a single rational conversion, rational factors and rational band endpoints, an exact algebraic decision is possible even without monotonicity. Let $Q$ clear the denominators of all $a_j,b_j$ and put $x=X^Q$, $y=Y^Q$, $0<X,Y<1$. The light constraint is $X^Q+Y^Q=2(1-f)$ and the two band tests are polynomial inequalities with real algebraic constants. A rational lower limit $s\ge m/n$ means $y^n\le x^m$ for nonnegative $m$ and positive $n$. An upper limit reverses the inequality. Thus intersection with a rational low-conversion interval reduces to a real algebraic feasibility question. The exponents can be large. Monotone interval enclosures are often simpler for separated cases.

## 4. Disjoint selectivity intervals despite strict monotonicity

Take a neutral reference $a_5=b_5=1$ and one informative site $a_j=1$, $b_j=\alpha$ with $0<\alpha<1$. Other sites can be neutral with bands containing one. Let $A_*=2/(1+\alpha)$. At zero conversion $(1+s)/(1+\alpha s)$ is strictly increasing and takes $A_*$ exactly at $s=1$.

For any $0<f\le (1-e^{-1})/2$, $y>1-2f\ge e^{-1}$, so
$$
 D_j=1-\alpha y^{\alpha-1}>0
$$
by $\log\alpha<\alpha-1$. Here $Y_5=f$, so the finite response is also strictly increasing in $s$. It tends to one as $s\downarrow0$. At $s=1$ take $t=L(f)>0$. Strict convexity of the exponential gives
$$
 A_j(f,1)=\frac{t}{-\log[(e^{-t}+e^{-\alpha t})/2]}
 >\frac{2}{1+\alpha}=A_* .
$$

There is exactly one finite-conversion fit $s_f$ to this target and it satisfies $s_f<1$. Choose any $c$ strictly between $s_f$ and one. For every
$$
 0<\eta<\min\{A_*-A_j(0,c),\ A_j(f,c)-A_*\}
$$
the positive-width band $[A_*-\eta,A_*+\eta]$ gives nonempty disjoint fits. Every low-conversion fit exceeds $c$ and every finite-conversion fit lies below $c$. This holds for $\alpha$ arbitrarily close to one, with the allowed width depending on $\alpha$ and $f$. The same proof works for a positive weighted mean over conversions in this range, because the mean retains strict increase and the strict excess at one.

## 5. Varying conversion at a fixed selectivity

With a neutral C5, write $E_j(\tau)=-\log(1-Y_j)=\mu_j\tau-\log\cosh(d_j^*\tau)$, where $\mu_j=(a_j+sb_j)/2$ and $d_j^*=|a_j-sb_j|/2$. Use subscript 0 for light rates $(1,s)$. Then $A_j=E_0/E_j$. For $H(z)=z\tanh z-\log\cosh z$,

$$
 \frac{d\log A_j}{d\log\tau}
 =\frac{H(d_j^*\tau)}{E_j}-\frac{H(d_0^*\tau)}{E_0}.
$$

This follows by differentiation and has the same sign as the conversion derivative. Since $H'(z)=z/\cosh^2 z\ge0$ for $z\ge0$, the conditions $\mu_j\le\mu_0$ and $d_j^*\ge d_0^*$ suffice for a nondecreasing response. Reversing both inequalities suffices for a nonincreasing response.

There is no global monotonicity rule. Take $a_j=b_j=\alpha\in(0,1)$ with $s\ne1$. Then $E_j(\tau)=E_0(\alpha\tau)$. Strict concavity of $E_0$ and $E_0(0)=0$ give $A_j<1/\alpha$ at every finite positive time. At zero and infinite time the limit is $1/\alpha$, since $E_0$ is asymptotically linear with positive slope at both ends. At a fixed $f<1/2$, the same example is symmetric under $s\leftrightarrow1/s$ and has a strict maximum at one. Indeed $D_j=\alpha(x^{\alpha-1}-y^{\alpha-1})$ changes from positive to negative there. Bands strictly between its endpoint and maximum values can give two disjoint selectivity intervals.

## 6. Shared C5 uncertainty and multiple runs

For fixed factors, a reported mean over conversions is the mean of **the corrected responses** from Section 1. One must keep a common $s$ and solve a different time for each conversion. Averaging conversions before applying the response generally changes the result. Individual bands at each conversion are a different observation model. If all individual responses have a common derivative sign for a site, its weighted mean inherits the sign. Otherwise enclose each response on common intervals in $s$ and combine with the stated weights. A strict separation can be certified by bounds. A box touching a band edge by rounding alone remains undecided.

For independent factor intervals and a **single conversion**, monotonicity in the reciprocal rates gives attainable yield intervals $[Y_j^-,Y_j^+]$. At fixed $s$, simultaneous compatibility for **some** factors is equivalent to
$$
 [Y_5^-,Y_5^+]\ \cap\
 \bigcap_j [Y_j^-/h_f(l_j),\,Y_j^+/h_f(u_j)]\ne\varnothing .
$$
Indeed a chosen common reference yield must allow its scaled band to meet every site interval, and continuity realizes each such yield. Requiring compatibility for **all** factors instead gives $Y_j^-\ge h_f(u_j)Y_5^+$ and $Y_j^+\le h_f(l_j)Y_5^-$ for every site. Separately favorable reference endpoints at different sites give only an outer test for simultaneous existence.

For a mean over runs the same factor pair at each site must be used in every run. If all box corners stay in the logarithm domain, one may fix the two C5 factors and bracket each site's mean by its two monotone endpoint choices. Simultaneous existence then requires some **common C5 pair** for which every such mean interval intersects its band. Site independence and continuity make this sufficient. Correlated factor uncertainty requires its own joint feasible set. None of these tests identifies pool interconversion, non-first-order kinetics or unequal initial amounts from the isotope ratios.

Text licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
