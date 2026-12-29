# Two methyl bromide predictions

29 December 2026 · [Fixed protocol](BROMIDE-PLAN.md) · [Original protocol commit](https://github.com/ShokouP/Sk-pyscf-delta-k/blob/9598f5cda99c028f9a2ff06f5ac04faa5f62d3d8/saddles/BROMIDE-PLAN.md) · [Calculation records](transfer/predictions/) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

**Archive before experimental comparison.** We fixed the two temperatures, the primary isotope, the model, and both target measurements before calculating these structures. A literature reader supplied the source and experimental conditions without passing the two comparison values or their direction into the calculation. The fluoride and chloromethane result was known. These are predictions relative to a fixed protocol for already published experiments. They are not independent new measurements. This snapshot contains only the compressed numerical results. Comparisons will be separate.

| Reagent | T (K) | Predicted $k_H/k_D$ with ⁷⁹Br | Sensitivity with ⁸¹Br | Unstable modes H and D, ⁷⁹Br (cm⁻¹) |
|---|---:|---:|---:|---:|
| [F⁻](transfer/predictions/prediction-f.json) | 302 | **1.00052193** | 1.00055673 | 219.9791i, 219.1593i |
| [³⁵Cl⁻](transfer/predictions/prediction-cl.json) | 300 | **0.98680677** | 0.98684898 | 367.8115i, 367.6402i |

Both ratios refer to bare ions and either CH₃Br or CD₃Br. The first is only 0.00052 above one. This distance is smaller than the preselected numerical tolerance of 0.001. Do not use the tolerance alone to assign the sign of this very small effect. Digits here are for numerical reproducibility.

## Inputs and checks

| Structure | Electrons | Basis functions | Largest absolute gradient component (hartree/bohr) | C–incoming / C–Br distances (Å) |
|---|---:|---:|---:|---|
| [CH₃Br](transfer/centres/ch3br-vert-svpd.json) | 44 | 85 | 1.59 × 10⁻¹⁰ | — / 1.93277 |
| [F–CH₃–Br⁻](transfer/centres/fch3br-vert-svpd.json) | 54 | 108 | 1.48 × 10⁻¹⁰ | 2.20050 / 2.14856 |
| [Cl–CH₃–Br⁻](transfer/centres/clch3br-vert-svpd.json) | 62 | 112 | 8.47 × 10⁻¹¹ | 2.36614 / 2.42890 |

All three geometry searches converged from their first starting points. All-electron, nonrelativistic restricted density-fitted PBE0/def2-SVPD and a level 3 grid were used. We rebuilt the full translation-free matrix with a 0.003 bohr centered step in three, four and four unit directions, respectively. The neutral is reused across the two tests, for **22 displaced gradients** once the geometries are supplied. Centers and searches are additional. Each reagent and bromine mass has nine stable modes at the neutral and one negative plus eleven stable modes at the saddle. C–halogen bond slopes oppose each other in the unstable mode. These are local tests. No paths, rates of capture, relativistic terms or isotope-specific transmission factors were calculated.

For each H/D pair, [predict.py](predict.py) reads the raw probes, checks the two generating symmetries and their numerical grid tests, reconstructs by a pseudoinverse, applies both mass projections and evaluates all partition factors. The files contain checksums of the inputs with CRLF normalized to LF. The separate [standard-library reconstruction](audit/halide.md) ignores stored force constants and agrees to within $10^{-10}$ in the primary ratios.

## Replay

Run from the directory containing this page. Only the first command needs NumPy.

~~~sh
python -B predict.py
python -B audit/halide.py transfer/packed/ch3br-vert-svpd.json transfer/packed/fch3br-vert-svpd.json --temperature 302
python -B audit/halide.py transfer/packed/ch3br-vert-svpd.json transfer/packed/clch3br-vert-svpd.json --temperature 300
~~~

For new electronic calculations, use the [source setup](RUN.md) and run from the repository root in PowerShell with a fresh output directory.

~~~powershell
$env:SK_SADDLE_OUT='runs/bromide-replay'
python -B saddles/bromide.py ch3br fch3br clch3br
python -B saddles/transfer_ops.py ch3br-vert-svpd fch3br-vert-svpd clch3br-vert-svpd
python -B saddles/predict.py --data $env:SK_SADDLE_OUT --save runs/bromide-replay/predictions
~~~

## 中文要点

模型、温度和比较对象已先行固定。对溴甲烷，氟离子取代的预测接近 1，氯离子取代的预测约为 0.987。两项共用中性分子的力常数。本文封存第一次预测，完整差分和实测对照另行记录。
