# A costed second comparison on the uracil sector

29 December 2026 · [First protocol](TRANSFER-PLAN.md) · [Stronger slice bounds](PROFILE.md) · [Original side-bond test](../../NETWORK.md#3-comparison-against-seven-specified-tests) · [License](../LICENSE.md)

## What is already known at this point

The stacked RHF calculations at the original and extended geometries have been read. At the original separation a fixed-gap projection with the first product scaling on the **right** gave numerical lower estimates of 0.000029 from the original rank list and 0.00266 from the conditional correlation rule. We also inspected the ordinary product residuals, including 0.0273 with four terms. A stronger shared-factor bound already dominates the conditional one for these dimensions. The following extension was chosen after those two RHF results. It is exploratory even on the remaining geometries. Results of the original test are kept separately.

## Economic question

Take an inverse-gap background equal to the identity in the normalized basis. The charged network is a sum of two opposite orientations, with equal wires $(s,x,y)=(6,3,3)$. In the original 18 occupied and 36 virtual dimensions it stores

$$
4s(18x+36y)=3888
$$

independent dense entries. At two bytes per entry the payload would be 7,776 bytes. Give this family arbitrary real entries for the lower bound, unlimited fitting work and exact contraction. Only after counting the slots do we compare a numerical representation with a real two-byte encoding. Compressed or tied cores and a different topology need separate arguments.

Test an alternative storing four products of symmetric matrices. Each term stores the lower triangles of an 18 by 18 and a 36 by 36 matrix as little-endian binary16, with the singular value split between the two factors before rounding. Keep ordinary round-to-nearest and no per-entry scale. The payload is 6,696 bytes. In a separate check, allow skew pairs with a sign flag to handle the two parity sectors of the inverse. Include any tag bytes if used. Use the fixed public orbital order for both layouts. Count only the correction coefficients. Common orbital frames, the identity, program code, temporary arrays and file container metadata are separate.

Reconstruct from the bytes and compute the largest singular value of the **full** $I-A(I+T)$, including the cross-block errors. Compare with the corresponding unrounded alternatives and the stored unconstrained singular truncations. Report failures. A successful separation requires the measured whole-sector residual to be below a lower bound for every fit in the competing class by at least $10^{-6}$. Display tests at absolute residual fractions 0.001, 0.005, 0.01, 0.02, 0.03 and 0.05. This is a comparison of representations. The inverse is computed before the fit, so it does not establish a faster way to get the first solution.

## Strengthening the lower bound

Use the three projection pairs in the first protocol. Compare the fixed-gap one with arbitrary occupied-side damping separately. In addition to applying the leading product's inverse factors on the right, apply their transposes on the **left**. For any local maps $L,R$ of the stated dimensions,

$$
\|L^\mathsf T(W-P_0-T)R\|_F
\le \|L^\mathsf T W\|_F\,\|R\|_2\,
\|I-A(P_0+T)\|_2 .
$$

This follows from $W=A^{-1}$ by matrix multiplication. Non-orthogonal maps preserve the tensor architecture. For the fixed block, transposition of a one-sided scaling of a symmetric target interchanges the two placements, but the denominators can differ substantially. In each frame compare the original 13 tests, conditional ATG, real and complex rank caps and the earlier side-bond removal argument. Take no credit for the conditional bound if an unconditional test already supplies the exclusion. Any supplementary analysis must be identified as exploratory.

All errors refer to linear algebra in this restricted, discretized charge-transfer sector. The built-in nuclear geometry and the electronic functional do not acquire higher physical accuracy by changing these storage layouts.
