# Which side of one? A discrete RRHO isotope certificate

29 December 2026 · [side.py](side.py) bounds $k_H/k_D$ for **two supplied rational Cartesian matrices** at fixed geometries. Only the Python standard library and [check.py](check.py) are needed. The calculation uses the conventional rigid-rotor harmonic-oscillator (RRHO) [rate convention and assumptions](kie.md#four-contributions). A pair of opposite, resolved signs for two storage formats establishes a reversal for those two discrete inputs.

~~~sh
python -B audit/side.py case.json
python -B audit/side.py case.json --bits 56
python -B audit/side.py --self-test
~~~

## Input and interpretation

The top-level JSON object has **temperature** in kelvin and two objects **neutral** (CH₃X) and **ts** (CH₃XY). X and Y are halogens. Each species has the following fields.

| Key | Data |
|---|---|
| symbols | Element symbols in input order, with H for all three light atoms |
| mass | Positive masses in u, identical for shared atoms |
| xyz | One Cartesian triple per atom in bohr |
| upper | Full Cartesian Hessian upper triangle in $E_h/a_0^2$, including the diagonal, row by row |

With $d=3N$ and atom-major coordinate order, the triangle is $H_{00},H_{01},\ldots,H_{0,d-1},H_{11},\ldots,H_{d-1,d-1}$. The length is 120 for the reactant and 171 for the saddle. Separate rows of lengths $d,d-1,\ldots,1$ are also accepted. Each scalar may be a JSON integer or decimal, a string such as "302", "1.0e-4" or "13/64", or an integer pair [13,64]. The command reads decimal tokens exactly. To represent a binary stored value exactly, supply its integer ratio. A shortest decimal round-trip string generally denotes a different rational.

The model fixes the following values **as exact numbers**. The frequency multiplier is $5140.48714371583$ cm⁻¹ per square root of the mass-weighted eigenvalue in the stated units. The radiation constant is $c_2=(6.62607015\times10^{-34})(29979245800)/(1.380649\times10^{-23})$ K cm. Every H becomes D of mass $2.01410177812$ u. Each Cartesian matrix and geometry stays fixed across isotopes. The calculation uses no frequency scaling or tunneling correction.

The output intervals **log_k_H_over_k_D** and **k_H_over_k_D** have decimal string endpoints, lower first. The **side** field is **above_one** if the displayed ratio lower endpoint exceeds one, **below_one** if its upper endpoint is below one, and **unresolved** otherwise. Read endpoints as decimals. A rejected matrix or arithmetic failure produces no certificate.

## Why the enclosure works

**1. Rational pencils.** For each of the four mass assignments, form the exact basis $B$ satisfying the [mass-weighted rigid-motion constraints](README.md#what-is-exact). Write $M$ for the diagonal Cartesian mass matrix. The projected pencil has $K=B^THB$ and positive definite $S=B^TMB$. By congruence with $S^{-1/2}$, the negative and zero counts of $K-tS$ count generalized roots strictly below and equal to $t$. At zero the code requires inertia (negative, zero, positive) of $(0,0,9)$ and $(1,0,11)$ for the reactant and saddle respectively. Multiplicity is retained.

**2. Verified root intervals.** For $t=j/2^b$, multiply the shifted matrix by a positive common denominator and use [Bareiss elimination (1968), pp. 565–578](https://doi.org/10.1090/S0025-5718-1968-0226829-0). If the trailing integer block is $A$ and its previous pivot is $p$ (initially 1), the true Schur block is $A/p$. Symmetric permutations preserve inertia. A diagonal pivot $a$ contributes the sign of $a/p$. The updated integer block is $(aA_{\rm rest}-uu^T)/p$, with $u$ the pivot column below the diagonal. Dividing it by the new previous pivot $a$ gives the next true Schur block. Each integer division is checked. With no nonzero diagonal, exact rational symmetric elimination handles the remaining block, including opposite-sign two-dimensional pivots.

For zero-based root $i$, find the first tick $j$ where the count at or below $j/2^b$ exceeds $i$. Exponential bracketing and integer bisection use only exact counts. Floating-point estimates only choose where the search starts. The resulting ticks $[j-1,j]$ enclose the root, and the code collapses the interval if equality is proved. Divide **lambda_ticks** by **lambda_denominator**. Default $b=48$. Increase **--bits** if an interval touches zero or if tighter limits are needed.

**3. Frequencies and partition functions.** Apply integer square root to $\lfloor 10^{68} C^2|\lambda|\rfloor$ at each endpoint, where $C$ is the frequency multiplier. Dividing the resulting integer by $10^{34}$ bounds the frequency below. Adding one before division gives an upper bound. Reverse endpoints for the magnitude of a negative root. Omit the imaginary mode from the oscillator product.

Let $m$ denote total mass and $I$ the inertia tensor about the isotope-specific center of mass. All entries and the determinant use rational arithmetic. Up to isotope-independent constants, the log partition function is

$$
\frac12\log(m^3\det I)+\sum_{\tilde\nu>0}
\left[-x/2-\log(1-\exp(-x))\right],\qquad x=c_2\tilde\nu/T.
$$

Each summand decreases in $x$. The lower bound uses the upper frequency and conversely. Sums and differences of bounds use exact rationals. For each increasing transcendental, the argument is rounded outward at 56 decimal digits. Python's [Decimal.exp](https://docs.python.org/3.12/library/decimal.html#decimal.Decimal.exp) and [Decimal.ln](https://docs.python.org/3.12/library/decimal.html#decimal.Decimal.ln) are correctly rounded to nearest. Taking the adjacent decimal in the outward direction therefore encloses the value. For $x>200$ the simpler $0<e^{-x}<2^{-200}$ also suffices. A nonpositive logarithm argument bound causes rejection. Sum the log bounds with signs $+,-,-,+$ for saddle H, saddle D, reactant H and reactant D, reversing endpoints under subtraction. Outward exponentiation gives the displayed rate ratio.

## Scope

The Python 3.12.10 synthetic test passed. It checks an off-diagonal pivot block, deliberately misplaced root guesses, exact repeated roots, a known imaginary frequency and an above-one ratio. No molecular input is used in this test. The certificate assumes correct input construction and the stated arithmetic semantics. It does not establish correct rounding of a preceding storage conversion, electronic convergence, the physical quality of the Hessian or the sign of an experimental isotope effect.

Text licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is available under either the project MIT license or CC BY 4.0.
