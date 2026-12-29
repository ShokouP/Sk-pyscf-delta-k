# Carbon isotope effects in a rhodium-catalysed allylic arylation

29 December 2026 · [Directional replay](rhodium.py) · [Saved counts and full-spectrum comparisons](results/rh.json) · [Kinetic model](mixture.py) · [Finite-conversion test](conflict.py) · [Paired observations](contrast.py) · [License](../LICENSE.md)

Four 132-atom structures give five site-specific observables in the product. We used **396 of 1,584 Cartesian force-constant directions** to estimate them. The largest difference from the full-spectrum result was **0.00000054** at the published channel weight. The largest difference from experiment was about 0.0052. The two errors have different origins. One tests the reduction of a fixed matrix. The other also involves thermochemistry, isotope labelling, reaction kinetics and measurement.

## What the experiment measures

[van Dijk and colleagues, Nature Catalysis 4, 284–292 (2021)](https://doi.org/10.1038/s41929-021-00589-y) studied an arylation of racemic 3-chlorocyclohexene. Each enantiomer has its own anti oxidative addition transition structure. The carbon originally bearing chlorine maps to **C1** in the R channel and **C3** in the S channel. The two pathways lead to one product skeleton. The measured isotope effect at a given carbon pools both pathways. See the [author manuscript, Figure 3](https://www.research.ed.ac.uk/files/205033182/20210414_Lloyd_Jones_NATCATAL_19072595D.pdf#page=8).

Our inputs for the measurement are the numerical values and protocol in [van Dijk's Oxford thesis, §2.4, Eq. 1 and Tables S3–S4, printed pp. 121–124](https://ora.ox.ac.uk/objects/uuid%3Ae27c1522-c2c1-4e63-9c0c-49a1b289218c/files/dhq37vn75g#page=123). Three product measurements at **10%, 11% and 17% conversion** use C5 and a full-conversion product as references. Each conversion has one sample. We use the printed conversions as given. The standard errors (SE) are the authors' summaries. They do not include uncertainty of the computational model.

| Product site | Measured mean ± SE | Full spectrum, low conversion | Full spectrum, finite mean | Difference, finite mean minus measured |
|---|---:|---:|---:|---:|
| C1 | 1.00966 ± 0.00438 | 1.005510 | 1.006212 | −0.003448 |
| C2 | 0.99516 ± 0.00162 | 0.995455 | 0.995658 | +0.000498 |
| C3 | 1.02445 ± 0.00267 | 1.026398 | 1.024930 | +0.000480 |
| C4 | 1.00844 ± 0.00399 | 1.005256 | 1.005034 | −0.003406 |
| C6 | 0.99832 ± 0.00483 | 1.003507 | 1.003517 | +0.005197 |

Both calculations use $s=3.3$, the reported effective S/R light-rate ratio. This comparison uses information from the same study. It is retrospective. The low-conversion column follows the [public benchmark's channel convention](https://github.com/patonlab/Kinisot/blob/b1969d5164b1ef69a5a51d46c60bea8b952925a2/kinisot/pathways.py#L788-L811). The finite column is a sensitivity analysis with the additional kinetic assumptions below. Its largest shift, −0.001468 at C3, greatly exceeds the error from reducing the matrix.

## How many directions are needed?

The inputs are [four previously computed Gaussian force matrices, pinned to Kinisot b1969d5](https://github.com/patonlab/Kinisot/tree/b1969d5164b1ef69a5a51d46c60bea8b952925a2/benchmarks/dykat_allyl_arylation). We use the archived coordinates, Hessians and atom identities. With 132 atoms there are 396 Cartesian coordinates and 390 internal ones per structure. No point group is imposed.

| Structure | Directions queried | Simpler negative-mode bound | Full Cartesian columns |
|---|---:|---:|---:|
| R reactant complex | 78 | 78 | 396 |
| R transition structure | 121 | 133 | 396 |
| S reactant complex | 78 | 78 | 396 |
| S transition structure | 119 | 110 | 396 |
| Total | **396** | **399** | **1,584** |

Each query is a matrix times one vector, even inside a block. The 396 include six rigid directions per structure, eighteen carbon directions, the search for the unstable mode and all refinements. The same answers serve the light species and all six single-carbon substitutions. The [common-complement calculation](BOUND.md) adjusts the mass-dependent rigid frame separately for each isotope. It assumes positive internal curvature for each reactant and exactly one negative mode per transition structure. We checked that assumption afterwards on the full data. The stopping threshold is 0.00004 on each structure's log factor **width**. It does not apply to the pooled ratio after division by C5.

Every full low-conversion prediction is inside its estimated interval. The maximum half-width for the five pooled ratios is below 0.000024. The matrix inequalities were evaluated in floating point. The [simpler variant](results/rh-simple.json) needs fewer directions for the S transition structure. A tighter bound may change which residual is sampled next. There is no monotone saving in direction count.

The force matrices have already been generated. This is a replay of matrix queries, with the full spectra reserved for comparison. It establishes neither a fourfold reduction in wall time nor a saving in Gaussian jobs. The full spectra are inexpensive once the matrices exist.

### Conventions

The [benchmark files and settings](https://github.com/patonlab/Kinisot/blob/b1969d5164b1ef69a5a51d46c60bea8b952925a2/benchmarks/dykat_allyl_arylation/channels.json) use the bound complexes and the two transition structures at 313.15 K, unit frequency scale and a one-dimensional Bell correction. The archive is a Gaussian 16 recalculation using ωB97X-D/6-31G(d) with LANL2DZ(f) on Rh. The [benchmark provenance](https://github.com/patonlab/Kinisot/blob/b1969d5164b1ef69a5a51d46c60bea8b952925a2/benchmarks/dykat_allyl_arylation/README.md) distinguishes this archive from Gaussian 09 data and reports residual forces near 0.001 hartree/bohr in the rounded reactant geometries. Those residuals are a further source of model uncertainty. The product sites C1 through C6 correspond to one-based indices 118, 117, 122, 121, 120 and 119. Each changes 12.000000000 u to 13.003354835 u in turn. See also the [thesis §2.8, Tables S19–S20](https://ora.ox.ac.uk/objects/uuid%3Ae27c1522-c2c1-4e63-9c0c-49a1b289218c/files/dhq37vn75g#page=152).

The light frequencies obtained by projecting the rigid modes agree with the printed frequencies to within 0.00136 cm⁻¹. Removing six modes in eigenvalue order after retaining the unstable one gives up to 0.306 cm⁻¹ difference. The corresponding changes in the five pooled ratios are below 0.00000016. Both choices and the results without tunnelling are in the record.

## Finite conversion and a shared selectivity

Let $K_{Rj}, K_{Sj}$ denote the absolute light/heavy isotope effects at site $j$, including C5. Write $a_j=1/K_{Rj}$ and $b_j=1/K_{Sj}$. At low conversion, combine rates first, then normalize the isotope effect to C5,

$$
 A_j(0,s)=\frac{a_5+s b_5}{a_j+s b_j}.
$$

This rate weighting has prior treatments in [Dale, Leach and Lloyd-Jones (2021)](https://doi.org/10.1021/jacs.1c07351) and the [supporting material, pp. S25–30 and S103–112](https://ndownloader.figshare.com/files/31674312#page=25). An effective selectivity may include pre-equilibria. A weighted arithmetic mean of the already normalized site effects need not equal this ratio.

We then suppose initially equal, independently depleted R and S pools, no interconversion, a fixed positive effective ratio $s$, first-order loss at a common exposure and tracer abundance. For each conversion $f$ the remaining light fractions $x,y$ solve $x+y=2(1-f)$ and $y=x^s$. The cumulative tracer yields and reported apparent values are

$$
 Y_j=1-\frac{x^{a_j}+y^{b_j}}2,\qquad
 A_j(f,s)=\frac{\ln(1-f)}{\ln(1-fY_j/Y_5)}.
$$

Take the arithmetic mean of the three $A_j(f,s)$ values. Other choices of kinetics can change the answers. [Derivation, limiting cases and counterexample](../math/conversion.md) · [Numerical comparisons](results/mixture.json)

## Can a different weight fit all five sites?

For fixed channel factors define the standardized maximum discrepancy

$$
 d(s)=\max_j|\overline A_j(s)-m_j|/\mathrm{SE}_j,
$$

where $m_j$ and $\mathrm{SE}_j$ are the printed site mean and SE. This is a descriptive tolerance, with no independence or confidence-level interpretation.

* In the low-conversion model the site constraints become linear after multiplying by $a_j+s b_j$. For the full-spectrum numbers the smallest tolerance is about 1.0634. At two SE the admissible ratios run from about 1.29 to 6.23.
* For the finite-conversion model the [interval calculation](results/conflict.json) gives **$1.04805<\inf_{s>0} d(s)<1.04829$** for the full-spectrum decimal inputs. Even allowing every combination in the reduced calculation's input boxes gives $1.04289<\inf_{s>0}d(s)<1.05332$ for each fixed choice. A single SE at every site is unattainable under these assumptions. At two SE the published $s=3.3$ passes.

**Proof for all positive weights.** For fixed $f$, $x$ increases strictly with $s$ since $x+x^s=2(1-f)$. Both survival fractions lie in $[0.66,1]$. The saved reciprocal exponents lie in $[m,M]=[0.95,1.01]$. Concavity of $1-z^a$ in $a$ and monotonicity gives $mf\le Y_j\le Mf$ on this range. More explicitly, for $a\le1$ we have $a(1-z)\le1-z^a\le 1-z$ and the inequalities reverse for $a\ge1$. In particular all logarithms are defined.

Writing primes for derivatives with respect to $x$ along the survival constraint,

$$
 2Y'_j=b_j y^{b_j-1}-a_j x^{a_j-1}.
$$

Let $h=0.42>-\ln(0.66)$, verified by the cubic lower bound on $\exp(h)$. The function $a z^{a-1}$ increases with $a$ here, since $1/a+\ln z>0$. For each of C1 and C6 let $u=\max a_j<1$ and $v=\min b_j$ on the input box. Using $e^{-t}\ge1-t$ and $e^t\le1/(1-t)$ for $0\le t<1$ gives

$$
 2Y'_j\ge D_j=v\min(1,1-h(v-1))-\frac{u}{1-h(1-u)}.
$$

At C5 all $a_5<1<b_5$, so $2Y'_5\le D_5=\max b_5-\min a_5$. [conflict.py](conflict.py) checks $D_j>0$ and $mD_j>MD_5$ by rational arithmetic. Thus $Y_j/Y_5$ increases and $A_j$ decreases with $s$ for both sites at all three conversions.

At $s_*=83/20=4.15$ the reduced boxes imply $\overline A_1<1.005093$ and $\overline A_6>1.003360$. All $s\ge s_*$ miss the C1 lower edge 1.00528. All $s\le s_*$ miss the C6 upper edge 1.00315. The smaller of the two guaranteed standardized discrepancies at $s_*$ gives the lower bound for the optimum. The largest possible discrepancy over **all five sites** at $s_*$ gives the upper bound. This argument covers a continuum of weights.

For $s=p/q$ the script bisects $w^q+w^p=2(1-f)$ with rational endpoints for 136 steps, then uses $x=w^q$, $y=w^p$. It encloses powers and logarithms by directed input rounding and padding each correctly rounded decimal logarithm and exponential by an adjacent representable number. See [arithmetic primitives](../audit/side.py) and [Python's Decimal specification](https://docs.python.org/3/library/decimal.html#decimal.Decimal.ln). **This proof starts from the saved decimal boxes.** It does not enclose the original Gaussian calculation, its model error, the upstream double-precision linear algebra or uncertainty in the conversion measurements.

## Which of the three samples drives the C1–C6 discrepancy?

Using **paired** values in [Table S4, rows 7 and 8](https://ora.ox.ac.uk/objects/uuid%3Ae27c1522-c2c1-4e63-9c0c-49a1b289218c/files/dhq37vn75g#page=124), undo the correction separately for each sample. With $h_f(A)=[1-(1-f)^{1/A}]/f$,

$$
 z=\frac{h_f(A_1)}{h_f(A_6)}=\frac{Y_1}{Y_6}.
$$

C5 cancels. Forming this ratio from two reported means would lose the pairing. [Derivation and limits](../math/contrast.md) · [Exact input and script](contrast.py) · [Interval results](results/contrast.json)

| Conversion | Observed $z$, rounded | Model $z$ at 3.3, approximate | $s$ fitting this pair alone, ignoring experimental scatter |
|---:|---:|---:|---|
| 10% | 0.972273 | 0.997612 | None |
| 11% | 0.997571 | 0.997572 | Between 3.2 and 3.4 |
| 17% | 0.998469 | 0.997322 | Between 4.3 and 4.6 |

**A weight-independent floor.** Within the saved boxes $a_1<a_6$ and $b_1>b_6$. The function $1-x^a$ is concave in $a$ and vanishes at zero, so $(1-x^{a_1})\ge(a_1/a_6)(1-x^{a_6})$. For the S term the C1 yield is at least the C6 yield. Adding with any common nonnegative pool weights and nonzero denominator gives

$$
 z\ge\frac{\min a_1}{\max a_6}>0.977436.
$$

The first sample gives $z<0.972283$ even with a half-unit in the last printed place of both corrected isotope factors. Neither changing their common C5 calibration nor adjusting the channel ratio can remove this individual discrepancy within the model.

For the other two rows the equal-pool model gives a unique solution for each fixed choice of inputs in the boxes. Use the C1 derivative lower bound above with the upper bound $2Y'_6\le U_6=n/[1-h(1-n)]-r$ where $n=\max b_6<1$, $r=\min a_6$. The rational check $mD_1>M\max(0,U_6)$ implies strict increase of $Y_1/Y_6$. The interval calculations bracket the observed ratio strictly at the two indicated endpoints in each case.

These brackets account for **printing precision only** on the measurements and the saved numerical intervals on the computed factors. The first measurement differs from the other two in a way that the model cannot absorb exactly. A useful experiment would repeat the early-conversion measurement at fixed conversion and preserve the paired peak ratios. One sample per conversion cannot resolve a trend, prove a bad measurement, or exclude a chemical mechanism. In particular the one-SE discrepancy of the mean panel is small.

## Reproduce

From this directory use Python with NumPy, without disabling assertions. The last two checks use only the standard library. The optional download reads four hash-pinned Gaussian outputs from the upstream project. No Gaussian installation or fresh electronic structure run is needed for this replay.

~~~
python -B rhodium.py ./rh-inputs --fetch --save my-rh.json
python -B rhodium.py ./rh-inputs --simple
python -B mixture.py my-rh.json
python -B conflict.py results/rh.json --check results/conflict.json
python -B contrast.py results/rh.json --check results/contrast.json
~~~

Use the archived input for byte-independent comparison of the decimal certificates. A replay on another BLAS implementation may take a different subspace path. To test the resulting boxes run the last two scripts on your own JSON file without the check flag. Their inequalities must pass independently. No upstream program or Gaussian output is redistributed here.
