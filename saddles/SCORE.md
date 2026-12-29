# How the two fixed predictions compare with experiment

29 December 2026 · [Protocol](https://github.com/ShokouP/Sk-pyscf-delta-k/blob/9598f5cda99c028f9a2ff06f5ac04faa5f62d3d8/saddles/BROMIDE-PLAN.md) · [Archived predictions](https://github.com/ShokouP/Sk-pyscf-delta-k/blob/549b4f1b83cfcbdab332bc17c897a45fcab4dbe7/saddles/BROMIDE.md) · [Measurement definitions](literature/bromide.md) · [Scoring code](score.py)

The largest miss is the reaction of chloride with methyl bromide. At 300 K the measured rate of the deuterated molecule is about **30% higher** than the rate of the ordinary molecule. The calculation predicts only **1.3% higher**. This comparison uses $k_D/k_H-1$ for the percentage. The table reports the original $k_H/k_D$ ratio throughout.

| Incident ion | T (K) | Model | Measured | Model − measured | Error if predicting 1 | Direction vs 1 |
|---|---:|---:|---:|---:|---:|---|
| F⁻ | 302 | 1.000522 | [0.98 ± 0.02](https://doi.org/10.1021/ja00087a061) | +0.020522 | 0.020 | Opposite central signs, near unity |
| ³⁵Cl⁻ | 300 | 0.986807 | [0.77 ± 0.03](https://doi.org/10.1016/S1387-3806%2801%2900398-0) | +0.216807 | 0.230 | Correct sign, effect too small |

The absolute errors average **0.118664**, versus **0.125000** for a constant prediction of one. The model improves the chloride result by 0.01319 and worsens the fluoride result by 0.00052 relative to that benchmark. With two tests and one shared substrate, there is little evidence here for a general predictive advantage. Both predictions sit outside the printed uncertainty ranges. The fluoride result exceeds the rounded upper endpoint by only 0.00052. The measurement is reported to two decimal places. Neither its sign relative to one nor this small excess should be treated as resolved by the experiment. The two papers define uncertainty differently.

## How large a change is missing?

A shared electronic barrier shift cancels from the H/D ratio. Holding all other factors fixed, a multiplicative correction to the H-versus-D rate ratio would have to be 0.97949 for F⁻ and 0.78029 for Cl⁻. In energy units the equivalent increase in the H-minus-D activation free energy is $RT\log(\eta_{\rm model}/\eta_{\rm obs})$, or **0.052 and 0.619 kJ/mol**, respectively. These numbers translate the size of the discrepancy. They are neither fitted parameters nor an identification of a physical cause.

For Cl⁻ the computed translation, rotation and combined vibration factors are approximately 1.0128, 1.2355 and 0.7886. [The 2013 theoretical analysis, Tables 5 and 6](https://doi.org/10.3390/molecules18044816) gives corresponding factors of 1.013, 1.234 and 0.732, with 0.915 for TST and 0.916 for the combined model at 300 K. The change from 0.987 to 0.915 is concentrated in vibration. That paper uses a different experimental comparator. We retain the [preselected thermal measurement](literature/bromide.md). A [four-dimensional quantum scattering study](https://doi.org/10.1021/jp0540151) investigates a role for the umbrella bend. Our harmonic calculation does not determine how energy redistribution or recrossing affects the observed ratio.

## Verification

From this directory, run the following command with NumPy. It checks each prediction's input hashes, recomputes the compressed result, then scores the values that were deposited. The experimental values appear only at the scoring stage.

~~~sh
python -B score.py
~~~

For F⁻ + CH₃Cl see the [separate earlier comparison](RATES.md). That result was known before these tests. Neither the fit of a molecular model nor a discrepancy with experiment is a benchmark of electronic runtime.

## 中文要点

两项预测只有氯离子这组与实验中心值的变化方向一致，但数值偏差更大。氟离子这组接近无效应，受实验舍入与误差范围限制，不宜解读成方向已被实验否定。把氯离子这组的偏差换算成活化自由能之差，约为 0.619 kJ/mol。两者共用的电子势垒在速率比中抵消，给这个势垒加一个常数无法解决问题。
