# Rounding force constants for an isotope effect

29 December 2026 · [Derivation of the 39 coordinates](JOINT.md) · [12 readable archives](transfer/archives/) · [Exact readout checks](transfer/decoded/) · [License](LICENSE.md)

**At equal storage cost, which half-precision number should be written?** For three PBE0/def2-SVPD reaction pairs, selecting some adjacent values using the derivative of the isotope effect reduced the largest absolute ratio error from 0.001184 to 0.0000281. The test asks whether a computed ratio survives compression. No measured rate enters the encoder. It cannot correct the [model's disagreement with experiment](SCORE.md).

## Read a pair

From this directory with Python 3.12 and NumPy, run the following command. No quantum chemistry package, orbital files or electronic calculation is needed for this readout.

~~~sh
python -B codec.py --read transfer/archives/fbr-pbe0-half2.json --temperature 302
~~~

The output includes the positive and imaginary frequencies of the reactant and saddle at both masses, the [four isotope factors](RATES.md), and their product. The ratio is approximately 1.00052882. A second temperature can be requested from the same file. The encoder selected the coefficients at 302 K.

The format stores 15 neutral and 24 saddle coefficients. With binary16 these occupy **78 bytes of numerical payload per reaction pair**. The JSON files are larger. They also contain a format label, symbols, geometry in bohr, charge, masses, orientation, temperature and the payload encoded in hex. The reader needs the specified symmetry basis and atom ordering. The payload is little-endian, in the order of [frame()](codec.py). Binary32 and binary64 versions take 156 and 312 coefficient bytes. A full symmetric Cartesian upper triangle at each geometry would take 291 coefficients, or 582 bytes at binary16.

## What changes at the same 78 bytes?

The reference is each [paired-displacement calculation](transfer/packed/), prior to coefficient storage. Each signed change is decoded minus reference. Frequency errors are the maximum across both species, H₃ and D₃, including the imaginary mode with negative sign. The fixed numerical targets are 2 cm⁻¹ and 0.001 in the dimensionless rate ratio. The side of one is tested separately.

| Nucleophile + substrate | K | Reference $k_H/k_D$ | Nearest Δ ratio | Coordinated Δ ratio | Max cm⁻¹, nearest → coordinated |
|---|---:|---:|---:|---:|---:|
| F⁻ + CH₃Cl | 302 | 0.97120149 | −0.00118362 | +0.00002802 | 0.3791 → 0.4507 |
| F⁻ + CH₃Br | 302 | 1.00052193 | −0.00107791 | +0.00000689 | 0.4459 → 0.4214 |
| Cl⁻ + CH₃Br | 300 | 0.98680677 | −0.00072855 | +0.00001264 | 0.5173 → 0.6489 |

The nearest rule fails the ratio tolerance twice. For fluoride with methyl bromide it also reverses the direction. The coordinated rule meets both tolerances and preserves the direction on all three cases. It increases the largest frequency error in two cases. None meets a tighter 0.05 cm⁻¹ frequency test at binary16. These small systems were used in developing this method. The three results are demonstrations, not an estimate of its reliability on new chemistry.

## How the choices are made

On each geometry independently, first express the symmetry-invariant internal forms as $K=\sum_j c_j A_j$. The [joint representation](JOINT.md) removes one transverse and one axial-rotation coordinate per molecule. The omitted information can matter for a single deuterium substitution or another terminal isotope. The 39-coordinate lower bound is for continuous lossless encoding of the two complete forms at these masses. It gives no lower bound on lossy storage in bytes.

Let $W_m$ carry internal coordinates to Cartesian displacements for mass assignment $m$, including translation projection. Put $D_m=W_m^T K W_m$ and $b=hc\,5140.48714371583/(k_BT)$ in the units of [rates.py](rates.py). The log harmonic partition contribution is a trace of $f$ over the stable modes. At a positive eigenvalue $\lambda$ its derivative is

$$
f'(\lambda)=-\frac{b}{4\sqrt\lambda}\coth(b\sqrt\lambda/2).
$$

Use derivative zero on the excluded negative mode. This formula requires a gap from zero. The pulled-back difference and scalar weights are

$$
G=W_H f'(D_H) W_H^T-W_D f'(D_D)W_D^T,\qquad
g_j=\mathrm{tr}(G^T A_j).
$$

Write $n_j$ for the nearest binary16 value and $o_j$ for the other finite bracketing value when there is one. Enumerate subsets $S$ of at most two nonexact coefficients. Minimize

$$
\left|\sum_j g_j(n_j-c_j)+\sum_{j\in S}g_j(o_j-n_j)\right|.
$$

Break ties by extra squared distance, then by index. Reversing the sign of a whole species does not affect this minimization. No alternate spectrum or partner molecule enters it. There are at most 121 and 301 candidates respectively. The decoder does not need the chosen subset. The search minimizes a linear approximation over that small set. Curvature can reverse the ordering and a frequency-specific objective may prefer nearest rounding.

## Can one check the conclusion without trusting a numerical eigensolver?

For the fluoride–methyl bromide pair the [uncompressed matrices](CERTIFICATE.md) keep the ratio above one throughout 299–305 K. After decoding the two 78-byte copies the following outward bounds hold.

| Archive | At 302 K | Across 299–305 K |
|---|---|---|
| [Nearest](transfer/decoded/half.json) | [0.999444020766, 0.999444020779] | [0.99915417, 0.99972840] |
| [Coordinated](transfer/decoded/half2.json) | [1.000528822284, 1.000528822297] | [1.00022862, 1.00082377] |

These bounds freeze the **actual decoded binary64 Cartesian entries** as rational inputs, project translations exactly, and use [rational inertia and outward intervals](audit/side.md). The temperature check uses the derivative bound in [CERTIFICATE.md](CERTIFICATE.md). The replay verifies the stored certificate exactly and separately reports any change in binary64 decoding, with a maximum permitted drift of $10^{-12}$ per entry. It does not certify every possible decoder or bound errors made by the electronic calculation. The near-tie changes differently when [rounding Cartesian entries directly](CERTIFICATE.md). That experiment uses another coordinate system.

A faster diagnostic uses the [original eigensystem and the matrix error](math/directional.md). It accounts for coupling to the excluded negative root by a Schur complement, including at coincident expansion points. A determinant and two inverse moments bound the remaining thermal terms. [directional.py](directional.py) forms an estimate without diagonalizing the new matrix, then evaluates the new spectrum separately for comparison. With zero extra direct nonzero shifts, the three coordinated absolute limits are approximately 0.000028024, 0.000006889 and 0.000012638. These diagnostics are ordinary floating-point evaluations of inequalities. The rigorous discrete enclosures above use a separate program. No timing advantage is claimed for either check.

## Reproduce and inspect failures

~~~sh
python -B codec.py
python -B codec.py --json
python -B verify_archives.py --check transfer/decoded
python -B directional.py --test
python -B directional.py
python -B directional.py --storage two
python -B rounding.py
~~~

[verify_archives.py](verify_archives.py) checks the four storage types for each case, compares both full internal forms in binary64, and checks the two half-precision payloads byte for byte. A fresh set of files can be written via `python -B codec.py --save new-archives`. The last three commands concern **Cartesian entries**. In that alternative, [rounding.py](rounding.py) groups entries under the actual unsigned permutations and transpose. It searches at most two orbit switches per structure. Signed or general spatial rotations require other handling. In either representation, compare the decoded frequencies, mode counts and target ratio against the original when they matter. Keep more precision if a check fails.

## Prior work and scope

* [Li and Nikolov, ESA 2020, Theorems 3–4](https://doi.org/10.4230/LIPIcs.ESA.2020.69) analyze one-row linear discrepancy. With adjacent spacings multiplying the derivative weights, the unrestricted first-order problem is of this form. The two-switch heuristic carries no global optimality claim.
* [Jiao et al., PVLDB, §5.2](https://www.vldb.org/pvldb/vol16/p697-liang.pdf) use accumulated error to control a quantity of interest during lossy compression. [Seko and Togo, Eqs. (3) and (11)](https://arxiv.org/pdf/2403.03588#page=2) construct symmetry-adapted force-constant bases.
* [Anisimov and Paneth, ISOEFF98](https://doi.org/10.1023/A:1019173509273) calculate isotope effects and allow force-constant modifications. Here the target is a fixed computed harmonic ratio before numerical storage. All electronic solutions are unchanged. Neither a new electronic solver nor a speedup from arithmetic tensor geometry is inferred from these storage tests.

## 中文要点

用 39 个系数保存指定几何下全氢与全氘的内部振动力常数。半精度系数共占 78 字节，几何、质量、格式和读取规则另计。在三组 PBE0 测试中，每个结构允许至多两个系数改选相邻值，最大速率比绝对误差从 0.001184 降到 0.0000281。对氟离子与溴甲烷，离散区间核算进一步确认，协调舍入在 299–305 K 全段保持原模型的方向。频率误差可能上升，压缩也不能修正化学模型与实验的偏差。
