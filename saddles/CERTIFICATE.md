# A direction reversal caused by storing the force constants in half precision

29 December 2026 · [Independent rational checker](audit/side.md) · [Raw probes](transfer/packed/) · [Certificate files](transfer/side/) · [Temperature check](transfer/window/) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

For a **fixed discrete harmonic model** of the gas-phase reactions F⁻ + CH₃Br and F⁻ + CD₃Br, the ratio $k_H/k_D$ is strictly above one at 302 K before entrywise half-precision storage and strictly below one after it. This result concerns numerical storage. The [experimental ratio](literature/bromide.md) is reported as 0.98 ± 0.02, which reaches one at the printed upper endpoint. The sign of the small calculated effect is not a claim about the experimental sign.

## What is enclosed?

The following decimal intervals are rounded outward from the saved bounds. Each row keeps the same geometry, masses, rigid-rotor and harmonic-oscillator formulas. No new electronic calculations take place.

| Cartesian matrices consumed by the rate calculation | Lower bound at 302 K | Upper bound at 302 K | Side |
|---|---:|---:|---|
| [Reconstruction from the exact decimal gradient records](transfer/side/exact.json) | 1.000521934178 | 1.000521934190 | Above 1 |
| [Stored binary64 entries interpreted as exact rationals](transfer/side/binary64.json) | 1.000521934178 | 1.000521934190 | Above 1 |
| [Nearest binary16 entries, ties to even](transfer/side/binary16.json) | 0.999811307225 | 0.999811307237 | Below 1 |

The two original matrices need not coincide entry by entry. At the selected dyadic resolution they produce the same eigenvalue brackets. Both lead to **the same rounded binary16 entries**, which the input generator checks exactly. Using a single numerical diagonalization to compare the two sides could not by itself exclude eigensolver error. This computation brackets roots by rational inertia instead.

The change is only about 0.000711. It passes a 0.001 absolute ratio tolerance and all frequency changes are smaller than 0.43 cm⁻¹. A test of the side of one answers an additional question.

## From gradients to a sign

1. [inputs.py](audit/inputs.py) and [halide.py](audit/halide.py) read the decimal coordinates, gradients, displacements and step as exact rationals. They evaluate the group sum with the specified rational normalization. The reference based on stored binary64 instead recovers the binary64 values from their round-trip decimals and calls the exact integer-ratio conversion. The geometry, masses and conversion constants follow [the stated model](audit/side.md).
2. For nonzero $|x|\le 1$, let $e=\lfloor\log_2|x|\rfloor$. In this binade the spacing is $2^{\max(-24,e-10)}$ for a binary16 normal or subnormal number. Divide by that power of two in rational arithmetic, round to the nearest integer with ties to even, then multiply back. Zero is unchanged. Magnitudes greater than one are rejected by this particular test. Apply the same exact two-sided translation projection to the matrices used for analysis.
3. [side.py](audit/side.py) constructs a rational internal basis at each mass, computes the signs of the generalized eigenvalues and encloses each ordered value on a grid of spacing $2^{-48}$ in the projected eigenvalue units. Approximate roots only initialize the search. Integer square roots, rational sums, directed decimal conversions and outward enclosures of the transcendental functions propagate through the partition ratios. The proof and arithmetic assumptions are in [the checker specification](audit/side.md#why-the-enclosure-works).
4. [certify.py](certify.py) requires the upper half-precision endpoint to be below one and both original lower endpoints to be above one. It can check the inputs and intervals against the archived version. This is a computational certificate conditional on the specified discrete records, code and arithmetic semantics. It does not enclose errors of the Born–Oppenheimer approximation, electronic solver or finite displacement.

## What happens over the experimental temperature range?

At fixed spectra the [binary64 ratio](transfer/window/binary64.json) decreases throughout 299–305 K and lies in **[1.00021853, 1.00082012]**. The [binary16 ratio](transfer/window/binary16.json) also decreases, with range enclosed by **[0.99951782, 1.00009940]**. Its unique crossing of one is in **[300.0417063, 300.0417071] K**. Thus the rounded model creates a temperature crossing that the original discrete model lacks in this interval. These digits locate a numerical artifact. They do not specify an experimental transition temperature.

For a positive wavenumber $\nu$, set $x=hc\nu/k_B$, $z=x/(2T)$ and write $q=1/(2\sinh z)$. With the nonvibrational ratio fixed,

$$
T^2\frac{d}{dT}\log(k_H/k_D)=\sum_i s_i p(x_i,T),
\qquad p(x,T)=\tfrac{x}{2}\coth(x/(2T)).
$$

The signs are positive for saddle H and reactant D, negative for saddle D and reactant H. Each $p$ increases with $x$, since $\sinh(2z)>2z$. It also satisfies $0<\partial_Tp=z^2/\sinh^2 z\le1$. On a temperature interval of radius $r$, take the midpoint sum with the known frequency intervals. A displacement from the midpoint changes the signed sum by at most $r\max(n_+,n_-)$ because all unsigned contributions move in the same direction. This gives a derivative sign test which can be refined by subdividing the interval.

[window.py](audit/window.py) uses eight final subintervals for each format. All upper bounds on the signed sum are strictly negative. It then brackets the endpoint ratios by subtracting the oscillator terms at 302 K and adding the corresponding terms at the endpoints, using interval operations. Bisection with disjoint signs encloses the unique crossing for binary16. At an unresolved midpoint the code retains the previous bracket.

## Reproduce with the Python standard library

Run from this directory with assertions enabled. The first command regenerates the inputs and brackets. The second repeats the temperature check. The third and fourth commands illustrate the independent single-file interface in a fresh directory.

~~~sh
python -B certify.py --check transfer/side
python -B audit/window.py transfer/side/binary64.json transfer/side/binary16.json
python -B audit/inputs.py --save example-inputs
python -B audit/side.py example-inputs/binary16.json --bits 48
~~~

## 中文要点

相同几何和力常数来源，直接逐项存成 FP16 会把 302 K 的计算结果从略大于 1 变成略小于 1。两侧由有理数惯性和向外取整区间分别判定。双精度记录在 299–305 K 内始终大于 1，半精度记录在约 300.0417 K 产生了一个额外交点。交点是这个离散模型的数值现象，实验精度没有分辨出这么小的变化。
