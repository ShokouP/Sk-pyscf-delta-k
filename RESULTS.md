# Local measurements

Source files are linked in the first column of each table. Times are in seconds. The ground-state ratios divide the native median by the trial median. Each row is one geometry with the stated repeated runs. Read the [benchmark protocol](BENCHMARKS.md) before comparing rows.

## End-to-end ground states

| Geometry | XC | Basis | Target | Grid | AO | Runs | Native | Grid only | Trial | vs native | vs grid | Max abs ΔE (Eh) | Max gradient | Fallback | Disabled |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| [toluene](results/basis-1.json) | PBE0 | cc-pvdz | df | 3 | 138 | 2 | 9.661 | — | 5.441 | 1.78 | — | 1.25e-12 | 1.49e-06 | 0 | 0 |
| [toluene](results/basis-2.json) | PBE0 | 6-31g(d) | df | 3 | 114 | 2 | 7.578 | — | 4.153 | 1.82 | — | 4.55e-13 | 1.14e-06 | 0 | 0 |
| [toluene](results/basis-3.json) | PBE0 | 6-31+g(d) | df | 3 | 142 | 2 | 9.935 | — | 5.461 | 1.82 | — | 2.05e-12 | 1.74e-06 | 0 | 0 |
| [toluene](results/basis-4.json) | PBE0 | def2-tzvp | df | 3 | 265 | 2 | 18.871 | — | 11.074 | 1.70 | — | 1.02e-12 | 1.99e-06 | 0 | 0 |
| [salicylaldehyde-in](results/contacts-1.json) | PBE0 | def2-svp | df | 2 | 156 | 1 | 9.643 | — | 5.704 | 1.69 | — | 7.39e-12 | 1.64e-06 | 0 | 0 |
| [salicylaldehyde-in • trace](results/contacts-1.json) | PBE0 | def2-svp | df | 2 | 156 | 1 | 9.643 | — | 5.957 | 1.62 | — | 8.64e-12 | 1.50e-06 | 0 | 0 |
| [salicylaldehyde-out](results/contacts-2.json) | PBE0 | def2-svp | df | 2 | 156 | 1 | 9.821 | — | 6.190 | 1.59 | — | 1.18e-11 | 1.59e-06 | 0 | 0 |
| [salicylaldehyde-out • trace](results/contacts-2.json) | PBE0 | def2-svp | df | 2 | 156 | 1 | 9.821 | — | 6.000 | 1.64 | — | 1.23e-11 | 1.38e-06 | 0 | 0 |
| [betaine](results/contacts-3.json) | PBE0 | def2-svp | df | 2 | 167 | 1 | 12.372 | — | 7.217 | 1.71 | — | 1.34e-11 | 1.88e-06 | 0 | 0 |
| [betaine • trace](results/contacts-3.json) | PBE0 | def2-svp | df | 2 | 167 | 1 | 12.372 | — | 7.700 | 1.61 | — | 1.23e-11 | 1.52e-06 | 0 | 0 |
| [sodium-acetate](results/contacts-4.json) | PBE0 | def2-svp | df | 2 | 86 | 1 | 2.336 | — | 1.629 | 1.43 | — | 2.46e-11 | 8.21e-07 | 0 | 0 |
| [sodium-acetate • trace](results/contacts-4.json) | PBE0 | def2-svp | df | 2 | 86 | 1 | 2.336 | — | 1.670 | 1.40 | — | 2.46e-11 | 6.07e-07 | 0 | 0 |
| [toluene](results/core-1.json) | PBE0 | def2-svp | df | 3 | 138 | 3 | 8.765 | 5.344 | 4.606 | 1.90 | 1.16 | 2.27e-12 | 1.44e-06 | 0 | 0 |
| [naphthalene](results/core-2.json) | PBE0 | 6-31g(d) | df | 3 | 156 | 3 | 12.361 | 8.703 | 7.450 | 1.66 | 1.17 | 6.14e-12 | 1.19e-06 | 0 | 0 |
| [aspirin](results/core-3.json) | PBE0 | cc-pvdz | df | 3 | 222 | 3 | 34.387 | 22.015 | 16.745 | 2.05 | 1.31 | 1.86e-11 | 1.74e-06 | 0 | 0 |
| [caffeine](results/core-4.json) | PBE0 | def2-svp | df | 3 | 246 | 3 | 41.535 | 29.490 | 20.721 | 2.00 | 1.42 | 2.14e-11 | 1.57e-06 | 0 | 0 |
| [anthracene](results/core-5.json) | B3LYP | def2-svp | df | 3 | 246 | 3 | 32.898 | 24.854 | 18.683 | 1.76 | 1.33 | 5.91e-12 | 7.26e-07 | 0 | 0 |
| [toluene](results/eri-1.json) | PBE0 | def2-svp | eri | 3 | 138 | 2 | 10.591 | — | 5.975 | 1.77 | — | 1.59e-12 | 1.42e-06 | 0 | 0 |
| [naphthalene](results/eri-2.json) | PBE0 | def2-svp | eri | 3 | 180 | 2 | 41.133 | — | 19.726 | 2.09 | — | 2.61e-12 | 1.41e-06 | 0 | 0 |
| [iodobenzene](results/functionals-1.json) | CAM-B3LYP | def2-svp | df | 2 | 135 | 1 | 7.570 | — | 5.006 | 1.51 | — | 1.75e-11 | 1.10e-06 | 0 | 0 |
| [p-nitroaniline](results/functionals-2.json) | WB97X | def2-svp | df | 2 | 170 | 1 | 15.432 | — | 9.118 | 1.69 | — | 1.71e-12 | 3.02e-06 | 0 | 0 |
| [p-nitroaniline](results/functionals-3.json) | M06-2X | def2-svp | df | 2 | 170 | 1 | 24.517 | — | 23.560 | 1.04 | — | 1.09e-11 | 6.45e-06 | 1 | 0 |
| [iodobenzene](results/functionals-4.json) | PBE0 | def2-svp | df | 2 | 135 | 1 | 7.072 | — | 4.489 | 1.58 | — | 3.18e-12 | 1.36e-06 | 0 | 0 |
| [estradiol](results/large-1.json) | PBE0 | 6-31g(d) | df | 2 | 328 | 2 | 85.392 | — | 55.981 | 1.53 | — | 4.55e-12 | 2.15e-06 | 0 | 0 |
| [strychnine](results/large-2.json) | PBE0 | 6-31g(d) | df | 2 | 394 | 2 | 158.158 | — | 92.389 | 1.71 | — | 1.82e-12 | 2.39e-06 | 0 | 0 |
| [tetrodotoxin](results/large-3.json) | PBE0 | 6-31g(d) | df | 2 | 342 | 2 | 102.354 | — | 60.045 | 1.70 | — | 1.09e-11 | 2.33e-06 | 0 | 0 |
| [p-nitroaniline • grid 1, 2 steps](results/m06grid-1.json) | M06-2X | def2-svp | df | 2 | 170 | 1 | 25.508 | — | 29.321 | 0.87 | — | 5.68e-13 | 1.47e-06 | 0 | 0 |
| [p-nitroaniline • grid 0, 5 steps](results/m06more-1.json) | M06-2X | def2-svp | df | 2 | 170 | 1 | 27.316 | — | 24.433 | 1.12 | — | 1.02e-12 | 1.68e-06 | 0 | 0 |
| [s66-17](results/s66-1.json) | PBE0 | def2-svp | df | 2 | 264 | 1 | 38.042 | — | 22.208 | 1.71 | — | 1.82e-11 | 1.36e-06 | 0 | 0 |
| [s66-24](results/s66-2.json) | PBE0 | def2-svp | df | 2 | 228 | 1 | 19.093 | — | 14.228 | 1.34 | — | 1.82e-12 | 1.36e-06 | 0 | 0 |
| [s66-26](results/s66-3.json) | PBE0 | def2-svp | df | 2 | 264 | 1 | 38.967 | — | 22.894 | 1.70 | — | 5.91e-12 | 1.55e-06 | 0 | 0 |

## Salicylaldehyde OH rotation

| Difference | Mode | Energy (kcal/mol) | Max abs change vs native (kcal/mol) | Dipole magnitude change (D) | Max abs change vs native (D) |
|---|---:|---:|---:|---:|---:|
| [out](results/contacts-2.json) − [in](results/contacts-1.json) | native | 13.95262263 | 0.000e+00 | 0.986909 | 0.000e+00 |
| [out](results/contacts-2.json) − [in](results/contacts-1.json) | delta | 13.95262263 | 2.782e-09 | 0.986951 | 4.200e-05 |
| [out](results/contacts-2.json) − [in](results/contacts-1.json) | witness | 13.95262263 | 2.283e-09 | 0.986949 | 3.989e-05 |

## Density and dipole checks

| Geometry | XC | Basis | Target | Max ΔP (F) | Max Δμ (D) | Max abs Δq (e) | K cache (MB) | Long-range cache (MB) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| [toluene](results/basis-1.json) | PBE0 | cc-pvdz | df | 8.54e-07 | 6.05e-06 | 7.12e-07 | 51.3 | — |
| [toluene](results/basis-2.json) | PBE0 | 6-31g(d) | df | 6.97e-07 | 3.38e-06 | 7.20e-07 | 35.0 | — |
| [toluene](results/basis-3.json) | PBE0 | 6-31+g(d) | df | 1.53e-06 | 6.67e-06 | 7.77e-07 | 63.4 | — |
| [toluene](results/basis-4.json) | PBE0 | def2-tzvp | df | 1.78e-06 | 2.49e-05 | 1.09e-06 | 187.9 | — |
| [salicylaldehyde-in](results/contacts-1.json) | PBE0 | def2-svp | df | 3.12e-06 | 8.48e-06 | 2.61e-06 | 76.6 | — |
| [salicylaldehyde-in • trace](results/contacts-1.json) | PBE0 | def2-svp | df | 3.16e-06 | 1.03e-05 | 2.82e-06 | 76.6 | — |
| [salicylaldehyde-out](results/contacts-2.json) | PBE0 | def2-svp | df | 3.76e-06 | 4.81e-05 | 2.34e-06 | 76.6 | — |
| [salicylaldehyde-out • trace](results/contacts-2.json) | PBE0 | def2-svp | df | 3.77e-06 | 4.79e-05 | 2.44e-06 | 76.6 | — |
| [betaine](results/contacts-3.json) | PBE0 | def2-svp | df | 4.33e-06 | 3.06e-05 | 2.68e-06 | 89.7 | — |
| [betaine • trace](results/contacts-3.json) | PBE0 | def2-svp | df | 4.22e-06 | 2.79e-05 | 2.30e-06 | 89.7 | — |
| [sodium-acetate](results/contacts-4.json) | PBE0 | def2-svp | df | 6.55e-06 | 2.37e-05 | 4.23e-06 | 13.9 | — |
| [sodium-acetate • trace](results/contacts-4.json) | PBE0 | def2-svp | df | 6.56e-06 | 2.56e-05 | 4.20e-06 | 13.9 | — |
| [toluene](results/core-1.json) | PBE0 | def2-svp | df | 8.02e-07 | 5.68e-06 | — | 51.0 | — |
| [naphthalene](results/core-2.json) | PBE0 | 6-31g(d) | df | 4.43e-06 | 2.40e-06 | — | 86.1 | — |
| [aspirin](results/core-3.json) | PBE0 | cc-pvdz | df | 3.81e-06 | 2.07e-05 | — | 215.7 | — |
| [caffeine](results/core-4.json) | PBE0 | def2-svp | df | 3.62e-06 | 4.07e-05 | — | 300.6 | — |
| [anthracene](results/core-5.json) | B3LYP | def2-svp | df | 4.08e-06 | 5.74e-06 | — | 297.7 | — |
| [toluene](results/eri-1.json) | PBE0 | def2-svp | eri | 8.02e-07 | 5.75e-06 | 7.23e-07 | 51.0 | — |
| [naphthalene](results/eri-2.json) | PBE0 | def2-svp | eri | 4.74e-06 | 2.96e-06 | 5.57e-07 | 115.9 | — |
| [iodobenzene](results/functionals-1.json) | CAM-B3LYP | def2-svp | df | 6.29e-06 | 1.71e-05 | 4.58e-06 | 55.3 | 30.0 |
| [p-nitroaniline](results/functionals-2.json) | WB97X | def2-svp | df | 4.05e-06 | 1.02e-05 | 1.26e-06 | 100.1 | 48.8 |
| [p-nitroaniline](results/functionals-3.json) | M06-2X | def2-svp | df | 5.09e-06 | 3.03e-05 | 3.12e-06 | 100.1 | — |
| [iodobenzene](results/functionals-4.json) | PBE0 | def2-svp | df | 2.34e-06 | 2.16e-05 | 1.52e-06 | 55.3 | — |
| [estradiol](results/large-1.json) | PBE0 | 6-31g(d) | df | 2.30e-06 | 1.27e-05 | 1.35e-06 | 840.0 | — |
| [strychnine](results/large-2.json) | PBE0 | 6-31g(d) | df | 1.55e-06 | 1.27e-05 | 8.79e-07 | 1400.8 | — |
| [tetrodotoxin](results/large-3.json) | PBE0 | 6-31g(d) | df | 2.77e-06 | 3.07e-05 | 1.98e-06 | 903.4 | — |
| [p-nitroaniline • grid 1, 2 steps](results/m06grid-1.json) | M06-2X | def2-svp | df | 1.94e-06 | 6.36e-06 | 6.89e-07 | 100.1 | — |
| [p-nitroaniline • grid 0, 5 steps](results/m06more-1.json) | M06-2X | def2-svp | df | 2.15e-06 | 5.81e-06 | 1.10e-06 | 100.1 | — |
| [s66-17](results/s66-1.json) | PBE0 | def2-svp | df | 3.33e-06 | 3.03e-05 | 2.68e-06 | 379.1 | — |
| [s66-24](results/s66-2.json) | PBE0 | def2-svp | df | 1.74e-06 | 8.72e-06 | 1.39e-06 | 232.1 | — |
| [s66-26](results/s66-3.json) | PBE0 | def2-svp | df | 2.31e-06 | 1.66e-05 | 1.66e-06 | 379.1 | — |

## K alone on the same density trajectory

| Geometry | Mode | Runs | Total | Setup | vs native | Changing only | Max rel K | Max abs ΔEx (Eh) | Max fine K error (F) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| [toluene](results/k-core-1.json) | native | 7 | 0.976 | 0.000 | 1.00 | 1.00 | 0.00e+00 | 0.00e+00 | 0.00e+00 |
| [toluene](results/k-core-1.json) | cached | 7 | 0.795 | 0.000 | 1.23 | 1.03 | 0.00e+00 | 0.00e+00 | 0.00e+00 |
| [toluene](results/k-core-1.json) | mixed | 7 | 0.543 | 0.056 | 1.80 | 2.12 | 4.17e-07 | 4.06e-06 | 0.00e+00 |
| [toluene](results/k-core-1.json) | delta | 7 | 0.401 | 0.058 | 2.44 | 3.62 | 5.61e-06 | 8.91e-06 | 0.00e+00 |
| [toluene](results/k-core-1.json) | witness | 7 | 0.458 | 0.076 | 2.13 | 3.00 | 1.27e-05 | 4.06e-06 | 0.00e+00 |
| [toluene](results/k-core-1.json) | all_traces | 7 | 0.461 | 0.071 | 2.12 | 2.97 | 1.27e-05 | 4.06e-06 | 0.00e+00 |
| [toluene](results/k-core-1.json) | difference | 7 | 3.730 | 0.000 | 0.26 | 0.21 | 8.37e-16 | 4.30e-15 | 2.27e-14 |
| [toluene • ε=0.1](results/k-global-core-1.json) | native | 6 | 0.927 | 0.000 | 1.00 | 1.00 | 0.00e+00 | 0.00e+00 | 0.00e+00 |
| [toluene • ε=0.1](results/k-global-core-1.json) | cached | 6 | 0.761 | 0.000 | 1.22 | 1.00 | 0.00e+00 | 0.00e+00 | 0.00e+00 |
| [toluene • ε=0.1](results/k-global-core-1.json) | mixed | 6 | 0.519 | 0.057 | 1.79 | 2.13 | 4.17e-07 | 4.06e-06 | 0.00e+00 |
| [toluene • ε=0.1](results/k-global-core-1.json) | delta | 6 | 0.395 | 0.059 | 2.35 | 3.45 | 5.61e-06 | 8.91e-06 | 0.00e+00 |
| [toluene • ε=0.1](results/k-global-core-1.json) | witness | 6 | 0.457 | 0.081 | 2.03 | 2.88 | 1.27e-05 | 4.06e-06 | 0.00e+00 |
| [toluene • ε=0.1](results/k-global-core-1.json) | all_traces | 6 | 0.448 | 0.075 | 2.07 | 2.91 | 1.27e-05 | 4.06e-06 | 0.00e+00 |
| [toluene • ε=0.1](results/k-global-core-1.json) | one_trace | 6 | 0.402 | 0.064 | 2.30 | 3.32 | 5.61e-06 | 8.91e-06 | 0.00e+00 |
| [toluene • ε=0.1](results/k-global-core-1.json) | collective | 6 | 0.399 | 0.067 | 2.33 | 3.53 | 5.61e-06 | 8.91e-06 | 0.00e+00 |
| [caffeine • ε=0.1](results/k-global-core-4.json) | native | 2 | 11.626 | 0.000 | 1.00 | 1.00 | 0.00e+00 | 0.00e+00 | 0.00e+00 |
| [caffeine • ε=0.1](results/k-global-core-4.json) | cached | 2 | 10.021 | 0.000 | 1.16 | 0.99 | 3.89e-16 | 5.47e-15 | 1.41e-14 |
| [caffeine • ε=0.1](results/k-global-core-4.json) | mixed | 2 | 5.905 | 0.375 | 1.97 | 2.21 | 5.84e-07 | 1.11e-05 | 2.14e-14 |
| [caffeine • ε=0.1](results/k-global-core-4.json) | delta | 2 | 3.950 | 0.356 | 2.94 | 4.07 | 4.16e-06 | 1.11e-05 | 2.09e-14 |
| [caffeine • ε=0.1](results/k-global-core-4.json) | witness | 2 | 4.353 | 0.446 | 2.67 | 3.67 | 7.59e-06 | 3.72e-05 | 3.65e-14 |
| [caffeine • ε=0.1](results/k-global-core-4.json) | all_traces | 2 | 4.508 | 0.453 | 2.58 | 3.58 | 7.59e-06 | 3.72e-05 | 3.65e-14 |
| [caffeine • ε=0.1](results/k-global-core-4.json) | one_trace | 2 | 4.254 | 0.396 | 2.73 | 3.96 | 4.16e-06 | 1.11e-05 | 3.65e-14 |
| [caffeine • ε=0.1](results/k-global-core-4.json) | collective | 2 | 4.475 | 0.452 | 2.60 | 3.80 | 4.16e-06 | 1.11e-05 | 3.65e-14 |
| [toluene • ε=0.01](results/k-global-eps0.01-core-1.json) | native | 6 | 0.957 | 0.000 | 1.00 | 1.00 | 0.00e+00 | 0.00e+00 | 0.00e+00 |
| [toluene • ε=0.01](results/k-global-eps0.01-core-1.json) | cached | 6 | 0.820 | 0.000 | 1.17 | 0.96 | 0.00e+00 | 0.00e+00 | 0.00e+00 |
| [toluene • ε=0.01](results/k-global-eps0.01-core-1.json) | mixed | 6 | 0.534 | 0.063 | 1.79 | 2.14 | 4.17e-07 | 4.06e-06 | 0.00e+00 |
| [toluene • ε=0.01](results/k-global-eps0.01-core-1.json) | delta | 6 | 0.452 | 0.070 | 2.12 | 3.13 | 5.61e-06 | 8.91e-06 | 0.00e+00 |
| [toluene • ε=0.01](results/k-global-eps0.01-core-1.json) | one_trace | 6 | 0.472 | 0.077 | 2.03 | 3.00 | 1.12e-05 | 4.06e-06 | 0.00e+00 |
| [toluene • ε=0.01](results/k-global-eps0.01-core-1.json) | collective | 6 | 0.453 | 0.083 | 2.11 | 3.23 | 7.47e-06 | 4.06e-06 | 0.00e+00 |
| [toluene • ε=0.01 fixed](results/k-global-fixed-eps0.01-core-1.json) | native | 3 | 1.007 | 0.000 | 1.00 | 1.00 | 0.00e+00 | 0.00e+00 | 0.00e+00 |
| [toluene • ε=0.01 fixed](results/k-global-fixed-eps0.01-core-1.json) | cached | 3 | 0.849 | 0.000 | 1.19 | 0.96 | 0.00e+00 | 0.00e+00 | 0.00e+00 |
| [toluene • ε=0.01 fixed](results/k-global-fixed-eps0.01-core-1.json) | mixed | 3 | 0.547 | 0.054 | 1.84 | 2.14 | 4.17e-07 | 4.06e-06 | 0.00e+00 |
| [toluene • ε=0.01 fixed](results/k-global-fixed-eps0.01-core-1.json) | delta | 3 | 0.415 | 0.055 | 2.43 | 3.50 | 5.61e-06 | 8.91e-06 | 0.00e+00 |
| [toluene • ε=0.01 fixed](results/k-global-fixed-eps0.01-core-1.json) | witness | 3 | 0.501 | 0.080 | 2.01 | 2.92 | 4.09e-06 | 6.20e-06 | 0.00e+00 |
| [toluene • ε=0.01 fixed](results/k-global-fixed-eps0.01-core-1.json) | all_traces | 3 | 0.475 | 0.072 | 2.12 | 2.80 | 4.09e-06 | 6.20e-06 | 0.00e+00 |
| [toluene • ε=0.01 fixed](results/k-global-fixed-eps0.01-core-1.json) | one_trace | 3 | 0.428 | 0.068 | 2.35 | 3.59 | 8.56e-06 | 1.48e-05 | 0.00e+00 |
| [toluene • ε=0.01 fixed](results/k-global-fixed-eps0.01-core-1.json) | collective | 3 | 0.446 | 0.070 | 2.26 | 3.33 | 5.51e-06 | 9.07e-06 | 0.00e+00 |

## Screened channels

| Geometry | Atoms kept | Rank | Max floor | Tail multiplier | vs delta | vs all traces |
|---|---:|---:|---:|---:|---:|---:|
| [toluene](results/k-core-1.json) | 15 | 15 | 17.98 | 2.60 | 0.875 | 1.006 |
| [toluene • ε=0.1](results/k-global-core-1.json) | 15 | 15 | 17.98 | 2.60 | 0.863 | 0.981 |
| [caffeine • ε=0.1](results/k-global-core-4.json) | 24 | 24 | 17.98 | 2.45 | 0.907 | 1.036 |
| [toluene • ε=0.01 fixed](results/k-global-fixed-eps0.01-core-1.json) | 15 | 15 | 21.74 | 1.00 | 0.829 | 0.950 |

## Single collective trace on the K replay

| Geometry | Mode | Rank | Floor | Tail multiplier | vs delta | Max rel K | Max abs ΔEx (Eh) |
|---|---:|---:|---:|---:|---:|---:|---:|
| [toluene • ε=0.1](results/k-global-core-1.json) | one_trace | 0 | 0.041 | 1.000 | 0.980 | 5.61e-06 | 8.91e-06 |
| [toluene • ε=0.1](results/k-global-core-1.json) | collective | 0 | 0.041 | 1.000 | 0.990 | 5.61e-06 | 8.91e-06 |
| [caffeine • ε=0.1](results/k-global-core-4.json) | one_trace | 0 | 0.000 | 1.000 | 0.929 | 4.16e-06 | 1.11e-05 |
| [caffeine • ε=0.1](results/k-global-core-4.json) | collective | 0 | 0.000 | 1.000 | 0.883 | 4.16e-06 | 1.11e-05 |
| [toluene • ε=0.01](results/k-global-eps0.01-core-1.json) | one_trace | 1 | 9.834 | 1.318 | 0.957 | 1.12e-05 | 4.06e-06 |
| [toluene • ε=0.01](results/k-global-eps0.01-core-1.json) | collective | 1 | 9.834 | 1.318 | 0.997 | 7.47e-06 | 4.06e-06 |
| [toluene • ε=0.01 fixed](results/k-global-fixed-eps0.01-core-1.json) | one_trace | 1 | 9.834 | 1.000 | 0.970 | 8.56e-06 | 1.48e-05 |
| [toluene • ε=0.01 fixed](results/k-global-fixed-eps0.01-core-1.json) | collective | 1 | 9.834 | 1.000 | 0.931 | 5.51e-06 | 9.07e-06 |

## Fresh native re-evaluations

| Source | Closure (Eh) | Gradient | Electron number error | ΔE vs tight (Eh) | ΔP vs tight | Rel weighted K | Δμ vs tight (D) |
|---|---:|---:|---:|---:|---:|---:|---:|
| [check-delta-core-1](results/check-delta-core-1.json) | 0.00e+00 | 1.44e-06 | 7.11e-14 | 1.14e-12 | 6.21e-07 | 4.49e-08 | 4.26e-06 |
| [check-delta-core-4](results/check-delta-core-4.json) | 4.55e-13 | 1.57e-06 | 9.95e-14 | 2.96e-12 | 6.59e-07 | 3.25e-08 | 6.78e-07 |
| [check-delta-eri-2](results/check-delta-eri-2.json) | 0.00e+00 | 1.41e-06 | 0.00e+00 | 4.77e-12 | 6.41e-07 | 3.90e-08 | 2.30e-06 |
| [check-delta-functionals-1](results/check-delta-functionals-1.json) | 0.00e+00 | 1.10e-06 | 2.84e-14 | 6.82e-13 | 4.96e-07 | 3.12e-08 | 1.96e-06 |
| [check-delta-large-1](results/check-delta-large-1.json) | 0.00e+00 | 2.14e-06 | 2.84e-14 | 4.55e-13 | 1.11e-06 | 3.92e-08 | 4.47e-06 |
| [check-delta-large-2](results/check-delta-large-2.json) | 0.00e+00 | 2.39e-06 | 5.68e-14 | -2.27e-12 | 1.18e-06 | 3.79e-08 | 5.12e-06 |
| [check-delta-large-3](results/check-delta-large-3.json) | 0.00e+00 | 2.33e-06 | 8.53e-14 | 0.00e+00 | 1.09e-06 | 4.06e-08 | 3.23e-06 |

## One frozen-Fock step, calculated from each recorded gradient and block gap

| Geometry | XC | Basis | Target | Min gap (Eh) | Max projector bound (F) | Max linear drop bound (Eh) |
|---|---:|---:|---:|---:|---:|---:|
| [toluene](results/basis-1.json) | PBE0 | cc-pvdz | df | 0.2513 | 4.19e-06 | 4.41e-12 |
| [toluene](results/basis-2.json) | PBE0 | 6-31g(d) | df | 0.2547 | 3.15e-06 | 2.53e-12 |
| [toluene](results/basis-3.json) | PBE0 | 6-31+g(d) | df | 0.2472 | 4.99e-06 | 6.15e-12 |
| [toluene](results/basis-4.json) | PBE0 | def2-tzvp | df | 0.2467 | 5.71e-06 | 8.05e-12 |
| [salicylaldehyde-in](results/contacts-1.json) | PBE0 | def2-svp | df | 0.1803 | 6.43e-06 | 7.45e-12 |
| [salicylaldehyde-in • trace](results/contacts-1.json) | PBE0 | def2-svp | df | 0.1803 | 5.89e-06 | 6.25e-12 |
| [salicylaldehyde-out](results/contacts-2.json) | PBE0 | def2-svp | df | 0.1948 | 5.78e-06 | 6.52e-12 |
| [salicylaldehyde-out • trace](results/contacts-2.json) | PBE0 | def2-svp | df | 0.1948 | 5.00e-06 | 4.87e-12 |
| [betaine](results/contacts-3.json) | PBE0 | def2-svp | df | 0.2013 | 6.62e-06 | 8.81e-12 |
| [betaine • trace](results/contacts-3.json) | PBE0 | def2-svp | df | 0.2013 | 5.35e-06 | 5.77e-12 |
| [sodium-acetate](results/contacts-4.json) | PBE0 | def2-svp | df | 0.1766 | 3.29e-06 | 1.91e-12 |
| [sodium-acetate • trace](results/contacts-4.json) | PBE0 | def2-svp | df | 0.1766 | 2.43e-06 | 1.04e-12 |
| [toluene](results/core-1.json) | PBE0 | def2-svp | df | 0.2517 | 4.04e-06 | 4.11e-12 |
| [naphthalene](results/core-2.json) | PBE0 | 6-31g(d) | df | 0.1803 | 4.66e-06 | 3.91e-12 |
| [aspirin](results/core-3.json) | PBE0 | cc-pvdz | df | 0.2191 | 5.61e-06 | 6.90e-12 |
| [caffeine](results/core-4.json) | PBE0 | def2-svp | df | 0.2028 | 5.48e-06 | 6.09e-12 |
| [anthracene](results/core-5.json) | B3LYP | def2-svp | df | 0.1182 | 4.34e-06 | 2.23e-12 |
| [toluene](results/eri-1.json) | PBE0 | def2-svp | eri | 0.2516 | 3.98e-06 | 3.99e-12 |
| [naphthalene](results/eri-2.json) | PBE0 | def2-svp | eri | 0.1791 | 5.58e-06 | 5.58e-12 |
| [iodobenzene](results/functionals-1.json) | CAM-B3LYP | def2-svp | df | 0.3145 | 2.47e-06 | 1.91e-12 |
| [p-nitroaniline](results/functionals-2.json) | WB97X | def2-svp | df | 0.3255 | 6.55e-06 | 1.40e-11 |
| [p-nitroaniline](results/functionals-3.json) | M06-2X | def2-svp | df | 0.2461 | 1.85e-05 | 8.45e-11 |
| [iodobenzene](results/functionals-4.json) | PBE0 | def2-svp | df | 0.2295 | 4.18e-06 | 4.01e-12 |
| [estradiol](results/large-1.json) | PBE0 | 6-31g(d) | df | 0.2232 | 6.80e-06 | 1.03e-11 |
| [strychnine](results/large-2.json) | PBE0 | 6-31g(d) | df | 0.2089 | 8.09e-06 | 1.37e-11 |
| [tetrodotoxin](results/large-3.json) | PBE0 | 6-31g(d) | df | 0.2687 | 6.12e-06 | 1.01e-11 |
| [p-nitroaniline • grid 1, 2 steps](results/m06grid-1.json) | M06-2X | def2-svp | df | 0.2461 | 4.22e-06 | 4.38e-12 |
| [p-nitroaniline • grid 0, 5 steps](results/m06more-1.json) | M06-2X | def2-svp | df | 0.2461 | 4.83e-06 | 5.74e-12 |
| [s66-17](results/s66-1.json) | PBE0 | def2-svp | df | 0.2075 | 4.65e-06 | 4.48e-12 |
| [s66-24](results/s66-2.json) | PBE0 | def2-svp | df | 0.2509 | 3.83e-06 | 3.68e-12 |
| [s66-26](results/s66-3.json) | PBE0 | def2-svp | df | 0.2119 | 5.16e-06 | 5.63e-12 |

These diagnostics concern a fixed matrix. They do not bound the self-consistent total energy error.

## Independent diagonalization at the audited density

| Source | Measured ΔP | Bound on ΔP | Linear drop (Eh) | Bound on drop (Eh) |
|---|---:|---:|---:|---:|
| [check-delta-core-1](results/check-delta-core-1.json) | 1.36e-06 | 4.04e-06 | 1.06e-12 | 4.11e-12 |
| [check-delta-core-4](results/check-delta-core-4.json) | 9.46e-07 | 5.48e-06 | 8.53e-13 | 6.09e-12 |
| [check-delta-eri-2](results/check-delta-eri-2.json) | 1.27e-06 | 5.58e-06 | 9.77e-13 | 5.58e-12 |
| [check-delta-functionals-1](results/check-delta-functionals-1.json) | 1.02e-06 | 2.47e-06 | 6.74e-13 | 1.91e-12 |
| [check-delta-large-1](results/check-delta-large-1.json) | 1.47e-06 | 6.78e-06 | 1.80e-12 | 1.03e-11 |
| [check-delta-large-2](results/check-delta-large-2.json) | 1.68e-06 | 8.09e-06 | 2.31e-12 | 1.37e-11 |
| [check-delta-large-3](results/check-delta-large-3.json) | 1.36e-06 | 6.12e-06 | 1.84e-12 | 1.01e-11 |

## S66 interaction energies in kcal/mol, no counterpoise

| Geometry | Basis | Native | Delta | Algo. difference | D3(BJ) | Delta + D3(BJ) |
|---|---:|---:|---:|---:|---:|---:|
| [s66-17](results/interaction-s66-1.json) | def2-svp | -19.842892 | -19.842892 | 2.212e-09 | -2.1113 | -21.9542 |
| [s66-24](results/interaction-s66-2.json) | def2-svp | 0.181498 | 0.181498 | 2.283e-08 | -4.0236 | -3.8421 |
| [s66-26](results/interaction-s66-3.json) | def2-svp | -5.948795 | -5.948795 | 2.440e-08 | -6.0714 | -12.0202 |

## Full counterpoise in kcal/mol

| Geometry | Basis | Uncorrected | Shift | Native CP | Delta CP | Algo. difference | Delta CP + D3(BJ) |
|---|---:|---:|---:|---:|---:|---:|---:|
| [s66-24](results/cp-s66-2.json) | def2-svp | 0.18150 | 1.14033 | 1.32182 | 1.32182 | 2.74e-08 | -2.70180 |

## Singlet TDA excitation energies and length-gauge oscillator strengths

| Geometry | Basis | Mode | Energies in eV | Oscillator strengths |
|---|---:|---:|---:|---:|
| [acrolein](results/photo-acrolein.json) | 6-31g(d) | native | 3.81915643, 7.10905825, 7.55927888 | 4.477e-05, 5.613e-01, 1.374e-04 |
| [acrolein](results/photo-acrolein.json) | 6-31g(d) | witness | 3.81915643, 7.10905826, 7.55927886 | 4.477e-05, 5.613e-01, 1.374e-04 |
| [azobenzene](results/photo-azobenzene.json) | 6-31g(d) | native | 2.85303379, 4.37452876, 4.84897488, 4.85773940, 5.69085278 | 4.038e-26, 1.044e+00, 3.175e-02, 7.083e-23, 1.224e-25 |
| [azobenzene](results/photo-azobenzene.json) | 6-31g(d) | witness | 2.85303382, 4.37452876, 4.84897488, 4.85773940, 5.69085277 | 4.057e-26, 1.044e+00, 3.175e-02, 8.978e-23, 1.382e-25 |
| [acrolein](results/photo-control-acrolein.json) | 6-31g(d) | native | 3.81915643, 7.10905825, 7.55927888 | 4.477e-05, 5.613e-01, 1.374e-04 |
| [acrolein](results/photo-control-acrolein.json) | 6-31g(d) | witness | 3.81915643, 7.10905826, 7.55927886 | 4.477e-05, 5.613e-01, 1.374e-04 |
| [formaldehyde](results/photo-control-formaldehyde.json) | def2-svp | native | 3.99324374, 8.68440347, 10.00191893 | 2.037e-30, 1.689e-01, 4.953e-04 |
| [formaldehyde](results/photo-control-formaldehyde.json) | def2-svp | witness | 3.99324374, 8.68440348, 10.00191890 | 2.083e-30, 1.689e-01, 4.953e-04 |
| [formaldehyde](results/photo-formaldehyde.json) | def2-svp | native | 3.99324374, 8.68440347, 10.00191893 | 2.037e-30, 1.689e-01, 4.953e-04 |
| [formaldehyde](results/photo-formaldehyde.json) | def2-svp | witness | 3.99324374, 8.68440348, 10.00191890 | 2.083e-30, 1.689e-01, 4.953e-04 |
| [nitroaniline](results/photo-nitroaniline.json) | 6-31g(d) | native | 4.77574007, 5.06440048, 6.07762424 | 4.864e-01, 6.511e-03, 1.134e-01 |
| [nitroaniline](results/photo-nitroaniline.json) | 6-31g(d) | witness | 4.77574007, 5.06440048, 6.07762422 | 4.864e-01, 6.511e-03, 1.134e-01 |

## Parity checks for centered planar TDA geometries

| Geometry | Mode | Root | Energy (eV) | Oscillator | Inversion | Mirror xy | C2h |
|---|---:|---:|---:|---:|---:|---:|---:|
| [azobenzene](results/photo-azobenzene.json) | native | 1 | 2.8530338 | 4.04e-26 | 1.00000 | -1.00000 | Bg |
| [azobenzene](results/photo-azobenzene.json) | native | 2 | 4.3745288 | 1.04e+00 | -1.00000 | 1.00000 | Bu |
| [azobenzene](results/photo-azobenzene.json) | native | 3 | 4.8489749 | 3.17e-02 | -1.00000 | 1.00000 | Bu |
| [azobenzene](results/photo-azobenzene.json) | native | 4 | 4.8577394 | 7.08e-23 | 1.00000 | 1.00000 | Ag |
| [azobenzene](results/photo-azobenzene.json) | native | 5 | 5.6908528 | 1.22e-25 | 1.00000 | 1.00000 | Ag |
| [azobenzene](results/photo-azobenzene.json) | fp32 | 1 | 2.8530338 | 4.05e-26 | 1.00000 | -1.00000 | Bg |
| [azobenzene](results/photo-azobenzene.json) | fp32 | 2 | 4.3745288 | 1.04e+00 | -1.00000 | 1.00000 | Bu |
| [azobenzene](results/photo-azobenzene.json) | fp32 | 3 | 4.8489749 | 3.17e-02 | -1.00000 | 1.00000 | Bu |
| [azobenzene](results/photo-azobenzene.json) | fp32 | 4 | 4.8577395 | 1.06e-22 | 1.00000 | 1.00000 | Ag |
| [azobenzene](results/photo-azobenzene.json) | fp32 | 5 | 5.6908527 | 1.30e-25 | 1.00000 | 1.00000 | Ag |
| [azobenzene](results/photo-azobenzene.json) | witness | 1 | 2.8530338 | 4.06e-26 | 1.00000 | -1.00000 | Bg |
| [azobenzene](results/photo-azobenzene.json) | witness | 2 | 4.3745288 | 1.04e+00 | -1.00000 | 1.00000 | Bu |
| [azobenzene](results/photo-azobenzene.json) | witness | 3 | 4.8489749 | 3.17e-02 | -1.00000 | 1.00000 | Bu |
| [azobenzene](results/photo-azobenzene.json) | witness | 4 | 4.8577394 | 8.98e-23 | 1.00000 | 1.00000 | Ag |
| [azobenzene](results/photo-azobenzene.json) | witness | 5 | 5.6908528 | 1.38e-25 | 1.00000 | 1.00000 | Ag |

## Projected TDA exchange storage

| Geometry | Mode | Floor | Cosine | Residual fraction | Dtype | Dense MB | Rel storage error | Rel FP32 envelope |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| [acrolein](results/photo-acrolein.json) | fp32 | 85.37 | 0.9358 | 1.0000 | float32 | 2.161 | 2.55e-08 | 5.96e-08 |
| [acrolein](results/photo-acrolein.json) | witness | 85.37 | 0.9358 | 0.3158 | float32 | 2.161 | 7.83e-09 | 1.88e-08 |
| [azobenzene](results/photo-azobenzene.json) | fp32 | 380.88 | 0.8658 | 1.0000 | float32 | 260.112 | 2.25e-08 | 5.96e-08 |
| [azobenzene](results/photo-azobenzene.json) | witness | 380.88 | 0.8658 | 0.4793 | float32 | 260.112 | 1.20e-08 | 2.86e-08 |
| [acrolein](results/photo-control-acrolein.json) | fp32 | 85.37 | 0.9358 | 1.0000 | float32 | 2.161 | 2.55e-08 | 5.96e-08 |
| [acrolein](results/photo-control-acrolein.json) | witness | 85.37 | 0.9358 | 0.3158 | float32 | 2.161 | 7.83e-09 | 1.88e-08 |
| [acrolein](results/photo-control-acrolein.json) | scalar | 85.37 | 0.9358 | 0.3525 | float32 | 2.161 | 8.79e-09 | 2.10e-08 |
| [formaldehyde](results/photo-control-formaldehyde.json) | fp32 | 41.51 | 0.9606 | 1.0000 | float32 | 0.230 | 2.35e-08 | 5.96e-08 |
| [formaldehyde](results/photo-control-formaldehyde.json) | witness | 41.51 | 0.9606 | 0.2003 | float32 | 0.230 | 5.07e-09 | 1.19e-08 |
| [formaldehyde](results/photo-control-formaldehyde.json) | scalar | 41.51 | 0.9606 | 0.2779 | float32 | 0.230 | 6.87e-09 | 1.66e-08 |
| [formaldehyde](results/photo-formaldehyde.json) | fp64 | 41.51 | 0.9606 | 1.0000 | float64 | 0.461 | 0.00e+00 | 5.96e-08 |
| [formaldehyde](results/photo-formaldehyde.json) | fp32 | 41.51 | 0.9606 | 1.0000 | float32 | 0.230 | 2.35e-08 | 5.96e-08 |
| [formaldehyde](results/photo-formaldehyde.json) | witness | 41.51 | 0.9606 | 0.2003 | float32 | 0.230 | 5.07e-09 | 1.19e-08 |
| [formaldehyde](results/photo-formaldehyde.json) | adaptive | 41.51 | 0.9606 | 0.2003 | float32 | 0.230 | 5.07e-09 | 1.19e-08 |
| [nitroaniline](results/photo-nitroaniline.json) | fp32 | 267.23 | 0.9048 | 1.0000 | float32 | 69.756 | 2.69e-08 | 5.96e-08 |
| [nitroaniline](results/photo-nitroaniline.json) | witness | 267.23 | 0.9048 | 0.4003 | float32 | 69.756 | 1.01e-08 | 2.39e-08 |

## Singlet TDA on fixed orbitals

| Geometry | XC | Mode | Runs | Roots | Solver | Checked | vs native solver | Max abs ΔE (eV) | Max abs Δf | Min overlap | Residual (Eh) | Storage error (F) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| [acrolein](results/photo-acrolein.json) | CAM-B3LYP | native | 1 | 3 | 19.199 | 19.862 | 0.97 | 0.00e+00 | 0.00e+00 | 1.00000000 | 2.55e-07 | — |
| [acrolein](results/photo-acrolein.json) | CAM-B3LYP | fp32 | 1 | 3 | 15.890 | 16.483 | 1.16 | 2.88e-07 | 9.29e-10 | 1.00000000 | 2.55e-07 | 1.26e-07 |
| [acrolein](results/photo-acrolein.json) | CAM-B3LYP | witness | 1 | 3 | 15.130 | 15.792 | 1.22 | 1.25e-08 | 7.75e-09 | 1.00000000 | 2.55e-07 | 3.88e-08 |
| [azobenzene](results/photo-azobenzene.json) | CAM-B3LYP | native | 1 | 5 | 825.448 | 842.429 | 0.98 | 0.00e+00 | 0.00e+00 | 1.00000000 | 4.73e-07 | — |
| [azobenzene](results/photo-azobenzene.json) | CAM-B3LYP | fp32 | 1 | 5 | 400.371 | 418.531 | 1.97 | 6.70e-08 | 2.21e-08 | 1.00000000 | 4.73e-07 | 2.53e-07 |
| [azobenzene](results/photo-azobenzene.json) | CAM-B3LYP | witness | 1 | 5 | 390.877 | 405.410 | 2.04 | 3.55e-08 | 4.71e-09 | 1.00000000 | 4.73e-07 | 1.35e-07 |
| [acrolein](results/photo-control-acrolein.json) | CAM-B3LYP | native | 1 | 3 | 18.029 | 18.628 | 0.97 | 0.00e+00 | 0.00e+00 | 1.00000000 | 2.55e-07 | — |
| [acrolein](results/photo-control-acrolein.json) | CAM-B3LYP | fp32 | 1 | 3 | 15.136 | 15.711 | 1.15 | 2.88e-07 | 9.29e-10 | 1.00000000 | 2.55e-07 | 1.26e-07 |
| [acrolein](results/photo-control-acrolein.json) | CAM-B3LYP | witness | 1 | 3 | 15.157 | 15.763 | 1.14 | 1.25e-08 | 7.75e-09 | 1.00000000 | 2.55e-07 | 3.88e-08 |
| [acrolein](results/photo-control-acrolein.json) | CAM-B3LYP | scalar | 1 | 3 | 15.151 | 15.735 | 1.15 | 6.93e-09 | 2.98e-09 | 1.00000000 | 2.55e-07 | 4.35e-08 |
| [formaldehyde](results/photo-control-formaldehyde.json) | CAM-B3LYP | native | 3 | 3 | 4.273 | 4.466 | 0.96 | 0.00e+00 | 0.00e+00 | 1.00000000 | 1.42e-07 | — |
| [formaldehyde](results/photo-control-formaldehyde.json) | CAM-B3LYP | fp32 | 3 | 3 | 3.929 | 4.123 | 1.04 | 1.63e-07 | 3.50e-09 | 1.00000000 | 1.44e-07 | 8.08e-08 |
| [formaldehyde](results/photo-control-formaldehyde.json) | CAM-B3LYP | witness | 3 | 3 | 3.991 | 4.193 | 1.02 | 3.14e-08 | 1.04e-09 | 1.00000000 | 1.42e-07 | 1.74e-08 |
| [formaldehyde](results/photo-control-formaldehyde.json) | CAM-B3LYP | scalar | 3 | 3 | 3.913 | 4.109 | 1.04 | 1.00e-07 | 1.74e-09 | 1.00000000 | 1.42e-07 | 2.37e-08 |
| [formaldehyde](results/photo-formaldehyde.json) | CAM-B3LYP | native | 3 | 3 | 4.122 | 4.311 | 0.96 | 0.00e+00 | 0.00e+00 | 1.00000000 | 1.42e-07 | — |
| [formaldehyde](results/photo-formaldehyde.json) | CAM-B3LYP | fp64 | 3 | 3 | 3.861 | 4.045 | 1.02 | 7.82e-14 | 6.90e-16 | 1.00000000 | 1.42e-07 | 0.00e+00 |
| [formaldehyde](results/photo-formaldehyde.json) | CAM-B3LYP | fp32 | 3 | 3 | 3.687 | 3.880 | 1.06 | 1.63e-07 | 3.50e-09 | 1.00000000 | 1.44e-07 | 8.08e-08 |
| [formaldehyde](results/photo-formaldehyde.json) | CAM-B3LYP | witness | 3 | 3 | 3.630 | 3.819 | 1.08 | 3.14e-08 | 1.04e-09 | 1.00000000 | 1.42e-07 | 1.74e-08 |
| [formaldehyde](results/photo-formaldehyde.json) | CAM-B3LYP | adaptive | 3 | 3 | 3.681 | 3.882 | 1.06 | 3.14e-08 | 1.04e-09 | 1.00000000 | 1.42e-07 | 1.74e-08 |
| [nitroaniline](results/photo-nitroaniline.json) | CAM-B3LYP | native | 1 | 3 | 142.589 | 146.395 | 0.97 | 0.00e+00 | 0.00e+00 | 1.00000000 | 3.69e-07 | — |
| [nitroaniline](results/photo-nitroaniline.json) | CAM-B3LYP | fp32 | 1 | 3 | 84.725 | 88.359 | 1.61 | 8.97e-08 | 1.67e-08 | 1.00000000 | 3.69e-07 | 2.53e-07 |
| [nitroaniline](results/photo-nitroaniline.json) | CAM-B3LYP | witness | 1 | 3 | 82.913 | 86.723 | 1.64 | 1.35e-08 | 5.12e-09 | 1.00000000 | 3.69e-07 | 9.48e-08 |
