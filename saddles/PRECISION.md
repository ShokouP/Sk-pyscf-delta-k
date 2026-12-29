# Why a frequency test can miss a kinetic isotope error

29 December 2026 · [Perturbation analysis](math/accuracy.md) · [Numerical bounds](sensitivity.py) · [Frequency boxes](bands.py) · [Fixed predictions](BROMIDE.md)

For **F⁻ + CH₃Cl**, rounding a force-constant matrix to IEEE binary16 gives a largest frequency error of 0.600 cm⁻¹. It passes a 2 cm⁻¹ frequency test but changes $k_H/k_D$ by −0.00161, missing a 0.001 rate-ratio tolerance. For **F⁻ + CH₃Br**, even both tests together miss a reversal across 1. The calculated ratio moves from 1.000522 to about 0.999811. Both values are close to one, and this is a numerical comparison only.

## Which data were rounded?

Start with the two packed PBE0/def2-SVPD matrices recovered at the geometries in [the chloromethane study](RATES.md) or [the bromide study](BROMIDE.md). Round Cartesian entries in hartree/bohr², read them back in double precision and project out uniform translations. Recompute both isotope projections, keeping the nuclear coordinates, masses and electronic surfaces fixed. The comparison in this section is to the same **unrounded packed matrices**. Electronic gradients were not computed in half precision. All three cases share the same protocol, and the two bromide ratios share the neutral.

| Reaction | K | Max signed frequency change in magnitude (cm⁻¹) | Signed change in $k_H/k_D$ | Bound on absolute change using the signed matrix perturbation | Bound using only matrix error norms |
|---|---:|---:|---:|---:|---:|
| F⁻ + CH₃Cl | 302 | 0.59960 | −0.0016114 | 0.001789 | 0.01941 |
| F⁻ + CH₃Br | 302 | 0.42817 | −0.0007106 | 0.001270 | 0.01025 |
| Cl⁻ + CH₃Br | 300 | 0.21497 | +0.0000044 | 0.000061 | 0.00974 |

All rows retain the numbers of positive and negative modes. The signed bound clears the ratio threshold only on the chloride and methyl bromide pair. For fluoride and methyl bromide the observed error lies inside the tolerance, but this bound is inconclusive. Direct FP32 storage passes the frequency and ratio tests on all three cases. The largest absolute rate-ratio error there is below $1.4\times10^{-7}$. These bounds are numerical evaluations of exact-arithmetic formulas. They do not enclose all floating-point errors of the solver.

Uniform signed integers also behave irregularly. For each species separately the scale is $\max|K_{ij}|/(2^{p-1}-1)$ and ties round to even. For Cl⁻ + CH₃Br the 13-bit stored matrices give a ratio change of +0.000959, while 14 bits give −0.001292. The first passes the tolerance, the second misses it. At 15 and 16 bits all three cases pass. At four bits the chloride saddle develops a near-zero mode whose numerical sign depends on equivalent projection orders. The analysis rejects an unresolved mode below 0.001 cm⁻¹ in magnitude and withholds the corresponding ratio. No frequency floor is substituted.

## The gain from shared errors

The two isotope projections at a given structure are applied to a single Cartesian matrix. Its compression error $E$ is therefore shared. Let $G_H$ and $G_D$ be the two pulled-back log partition gradients. At first order the exact worst error over $\|E\|_2\le\epsilon$ is $\epsilon\|G_H-G_D\|_*$, where the star denotes the sum of singular values. Treating the errors as independent gives $\epsilon(\|G_H\|_*+\|G_D\|_*)$. Both terms combine across the neutral and saddle.

Here is a second test with a different baseline. Use the **full translation-projected Cartesian matrices** of F⁻ + CH₃Cl at 302 K as the reference. Use the differences to the 14-gradient reconstruction as errors. The independent first-order log bound is 0.001819. Combining H and D before taking norms reduces it to 0.000256. The finite norm-only bound on the ratio change is 0.000249 after including the remainder. Keeping the actual signed perturbation gives a bound of 0.00002954. The measured change has magnitude 0.00002946.

The spectral norm distances to a possible zero mode in the translation-free error class are 0.04721 and 0.01475 hartree/bohr² for the neutral and saddle. The two reconstruction errors are $4.39\times10^{-6}$ and $2.27\times10^{-6}$ in the same units. Sensitivity of the rate ratio is a separate issue from proximity to a change in mode count.

[The derivation](math/accuracy.md) gives the exact singularity radius in Eq. (3), the sharp shared linear term in Eqs. (5)–(7), and two finite remainder intervals in Eqs. (8) and (13). The script intersects these intervals. The norm-only calculation takes the observed spectral norm of each perturbation as its budget and uses worst-case projected Frobenius bounds. The directional calculation uses the actual signed matrix, including the first-order term. Both estimates are retrospective. Neither one bounds errors in the unknown electronic potential or a rate measurement.

## A separate test using only frequency errors

Suppose all positive wavenumbers may move **independently** by at most $d$ cm⁻¹, less than the smallest of them. Keep all signs, masses, geometries and multiplicities fixed. Define

$$
f(x)=-\log[2\sinh(hcx/(2k_BT))].
$$

In $\log(k_H/k_D)$ the positive coefficients multiply the saddle H and reactant D terms, while the negative ones multiply saddle D and reactant H. Because $f$ is strictly decreasing, the exact minimum over the box is attained by adding $d$ to the first two lists and subtracting $d$ from the latter two. Reversing the shifts gives the maximum. Bisection gives the first radius that reaches a specified value. This is the exact bound over that independent box. A single shared matrix error need not realize its corners.

| Reaction | Radius to move the ratio by 0.001 in either direction | Radius to reach one | Radius to reach the experimental central value |
|---|---:|---:|---:|
| F⁻ + CH₃Cl | 0.00935 | 0.26536 | 0.69139 |
| F⁻ + CH₃Br | 0.00862 | 0.00450 | 0.17874 |
| Cl⁻ + CH₃Br | 0.00848 | 0.11124 | 2.07761 |

All radii are in cm⁻¹ and start from the packed values. The first column uses the nearer of the two boundaries. For chloride with methyl bromide, even the worst 2 cm⁻¹ shift over all independent modes gives a minimum of about 0.77717. That misses the experimental center of 0.77, although the printed experimental range extends to 0.80. The experiment is not a target used by the numerical method.

## Run from this directory

~~~sh
python -B sensitivity.py fcl
python -B sensitivity.py --storage-only fcl fbr clbr
python -B sensitivity.py --storage-only --json fcl fbr clbr
python -B bands.py
~~~

Only NumPy and the supplied data are needed. The compact output columns are case, storage, fraction of the singularity budget used, maximum frequency error, signed ratio change, linear log change, signed-input bound, norm-only bound, observed joint frequency and ratio pass, signed ratio bound pass and norm-only ratio bound pass. A missing bound or ratio prints a dash. The JSON mode includes the two species, projected mode counts and the minimum absolute frequency. [Study license](https://creativecommons.org/licenses/by/4.0/).

## 中文要点

半精度储存能通过频率门槛，仍可能错过速率比门槛，甚至把比值从 1 的一边推到另一边。把氢和氘看成同一力常数误差的两种投影，可以显著缩小误差界。对于接近 1 的结果，还要检查数值区间是否跨过 1。这些判断限定在给定电子结构模型内。
