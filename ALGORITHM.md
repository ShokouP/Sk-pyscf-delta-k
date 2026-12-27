# How Sk-pyscf-delta-k spends precision

A separate question in version 0.2.0 is **which representations to try**. We use one-electron moments to bound a fragment interaction, [test candidate network sizes](CENTERED.md) and [protect a chosen orbital space](LOCAL.md). Only the exclusion of competing networks needs the ATG hypothesis. [Numerical and literature comparisons](COMPARISON.md) explain the distinction.

[中文算法简介](ALGORITHM.zh-CN.md) · [Install](README.md) · [Exact definitions and proofs](THEORY.md) · [Controls and limitations](FINDINGS.md) · [Raw measurements](RESULTS.md)

Hybrid density functional theory mixes a density functional with a fraction of Hartree–Fock exchange. Computing that exchange matrix can require repeated passes over a large integral tensor. The program addresses two different workloads. A ground-state calculation has a changing density. A vertical excitation calculation has repeated response vectors on fixed orbitals.

## 1. Reuse the part of the density already paid for

For a fixed geometry, basis and exchange kernel, the map from a density matrix $D$ to exchange is linear.

$$K(D+\Delta D)=K(D)+K(\Delta D).$$

Directly applying a dense kernel to every difference can be expensive. We transform the difference to orthonormal coordinates and retain the largest positive **and** negative eigenmodes until the discarded squared norm is small enough. A short signed expansion lets us contract fewer columns against the density-fitting factors. We use FP32 for the large products and FP64 for the accumulated matrix. If the update becomes too large or too costly, we rebuild from the occupied orbitals.

The cache stores the density actually represented by those contributions. The temporary tail predictor does not advance the cache. Omitted changes therefore participate in the next decision. Native refreshes remove accumulated floating-point drift.

~~~mermaid
flowchart TD
    D[Current density] --> X[Subtract the represented density]
    X --> G{Low rank economical?}
    G -->|Yes| K[Apply signed modes in FP32]
    G -->|No| B[Rebuild from occupied orbitals]
    K --> A[Accumulate in FP64]
    A --> T[Predict the uncommitted tail]
    T --> H[Finish the trial SCF]
    B --> H
    H --> F[Check on the native fine grid]
    F -->|Pass| R[Return energy and density]
    F -->|Fail| N[Correct again or fall back to native SCF]
~~~

The diagram shows one trial round. Its inner SCF iterates on the cheap grid. Between rounds a fine-grid evaluation matches the energy and potential of the two models. The final check uses ordinary PySCF J/K and tests the orbital gradient, block gap and model defect. A failure after the allowed corrections invokes native iterations. Failure of the native result is explicit.

## 2. Use arithmetic tensor geometry to decide what to protect

Some four-index integral tables contain a large component with two repeated pairs of indices, $Y_{ijab}=\delta_{ij}\delta_{ab}$. An optional screen measures or bounds the correlation of a block with this structure. Under the planar spectral assumptions in [Arithmetic tensor geometry](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2381), a high correlation implies a lower bound on the network budget of a uniform block approximation.

The implementation uses that lower bound as a trigger. A network budget does not predict CPU time. The [mathematical note](THEORY.md) gives the exact cost convention and the [screen implementation](deltak/witness.py) shows the code.

* **Ground-state trials.** The optional atom-wise or collective screen selects weighted trace directions of the density-fitting factors. A protected contribution handles the temporary density tail. On our toluene and caffeine replays the extra work cost time. The default ground-state mode uses the faster incremental approach without this screen.
* **Excited states.** For singlet Tamm–Dancoff approximation (TDA) calculations, we form the exchange part of the response on the occupied–virtual space once. When the screen activates, we extract both partial traces. For an amplitude matrix $X$, these terms act as $LX+XR$ in FP64. The remaining table has both partial traces zero in exact arithmetic and can be stored in FP32. The adaptive variant switches back to FP64 storage if the residual's FP32 norm envelope is too large.

The trace decomposition follows from elementary linear algebra. The geometric lower bound motivates when to use it. We test the representation against ordinary FP32, a single scalar shift on smaller examples, and a native AO reference. All reported trial roots pass a separate native residual check.

## 3. Which numbers measure which effect?

| Question | Comparison | Observation on this machine |
|---|---|---|
| Did the complete ground-state calculation run faster? | [Caffeine, full SCF](results/core-4.json) | 41.54 s native, 29.49 s with grid correction, 20.72 s with grid correction and delta K |
| Did exchange itself run faster? | [Caffeine, same densities](results/k-global-core-4.json) | 11.63 s native, 5.91 s FP32 rebuild, 3.95 s delta K |
| Did protecting the partial traces reduce the numerical excitation-energy error? | [Formaldehyde](results/photo-control-formaldehyde.json), [acrolein](results/photo-control-acrolein.json), [p-nitroaniline](results/photo-nitroaniline.json), [trans-azobenzene](results/photo-azobenzene.json) | Maximum absolute differences from native TDA fell by factors of 5.2, 22.9, 6.7 and 1.9 relative to a plain FP32 projected table |
| Did the activation rule itself deliver a speedup? | [Matched-rank ground-state replay](results/k-global-fixed-eps0.01-core-1.json) and [TDA controls](FINDINGS.md) | No reproducible speed gain attributable to the rule alone |
| Can the model predict a spectrum? | [Gas-phase comparisons](FINDINGS.md) | Method and basis errors can greatly exceed the arithmetic error. These are vertical calculations at fixed nuclei |

The comparisons use one requested CPU thread. The number of trials and every order are in the [protocol](BENCHMARKS.md) and raw JSON. The TDA table scales quadratically in the number of occupied–virtual pairs. Check memory before using large systems.

## 4. Try both paths

Run these from a checkout after [installation](README.md). The first command times an actual SCF against the same-target native reference. The second tests the collective screen. The third compares excited-state representations on the same orbitals.

~~~bash
python -m deltak examples/caffeine.xyz --compare
python -m deltak examples/toluene.xyz --method collective --screen-error 0.01 --compare
python photo.py formaldehyde --data-dir examples --basis def2-svp --fp64 --scalar --adaptive --out demo-tda
~~~

The output directory must have no conflicting result files. See [prior methods and data provenance](REFERENCES.md) for incremental Fock updates, density fitting, mixed precision, tensor hypercontraction and related techniques.
