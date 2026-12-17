## Burn placement checked by Monte Carlo

Monte Carlo checks of the linear map: 1000 trials each, 50 revolutions, seeds
1-1000, same error sets as the linear table (injected error displacing the
spacecraft; no SRP, no minimum maneuver). Mean and 99th percentile of the
annual ΔV (m/s per year) with 95% bootstrap intervals; failed trials (targeting
failures or escapes) are counted and left out of the statistics. The ratio is
paired, over the seeds that succeed in both runs, against maneuvers at apolune
every revolution with the same errors.

| error set | φ | TA (°) | cadence | failed | mean [95% CI] | p99 [95% CI] | mean / φ = 0 every revolution [95% CI] | linear mean | Monte Carlo / linear |
|---|---|---|---|---|---|---|---|---|---|
| Gateway baseline | 0.00 | 180.0 | every 1 | 0 | 0.835 [0.829, 0.841] | 1.042 [1.034, 1.073] | 1 | 0.832 | 1.004 |
| Gateway baseline | 0.20 | 190.1 | every 1 | 0 | 0.893 [0.887, 0.899] | 1.124 [1.110, 1.138] | 1.070 [1.060, 1.080] | 0.896 | 0.997 |
| Gateway baseline | 0.35 | 201.7 | every 1 | 0 | 0.953 [0.947, 0.959] | 1.204 [1.184, 1.242] | 1.141 [1.131, 1.152] | 0.956 | 0.997 |
| Gateway baseline | 0.45 | 220.2 | every 1 | 2 | 1.133 [1.125, 1.141] | 1.434 [1.403, 1.487] | 1.358 [1.346, 1.371] | 1.135 | 0.998 |
| Gateway baseline | 0.50 | 0.0 | every 1 | 1000 | — | — | — | 12.847 | — |
| Gateway baseline | 0.55 | 139.8 | every 1 | 0 | 0.951 [0.943, 0.958] | 1.252 [1.220, 1.325] | 1.139 [1.127, 1.152] | 0.931 | 1.021 |
| Gateway baseline | 0.65 | 158.3 | every 1 | 0 | 0.760 [0.755, 0.764] | 0.958 [0.920, 0.985] | 0.910 [0.901, 0.918] | 0.758 | 1.002 |
| Gateway baseline | 0.80 | 169.9 | every 1 | 0 | 0.793 [0.788, 0.798] | 0.985 [0.974, 1.018] | 0.949 [0.941, 0.958] | 0.789 | 1.004 |
| Gateway baseline | 0.00 | 180.0 | every 2 | 0 | 0.993 [0.984, 1.003] | 1.386 [1.352, 1.414] | 1.190 [1.176, 1.204] | 0.968 | 1.026 |
| Gateway baseline | 0.65 | 158.3 | every 2 | 0 | 0.884 [0.874, 0.894] | 1.255 [1.213, 1.378] | 1.059 [1.046, 1.073] | 0.871 | 1.014 |
| Gateway baseline | 0.00 | 180.0 | every 3 | 0 | 1.541 [1.519, 1.566] | 2.531 [2.445, 2.584] | 1.846 [1.816, 1.879] | 1.436 | 1.073 |
| Gateway baseline | 0.65 | 158.3 | every 3 | 3 | 1.392 [1.371, 1.413] | 2.321 [2.204, 2.511] | 1.667 [1.641, 1.693] | 1.285 | 1.083 |
| Davis 2017 low | 0.00 | 180.0 | every 1 | 0 | 0.355 [0.353, 0.357] | 0.450 [0.440, 0.459] | 1 | 0.355 | 1.001 |
| Davis 2017 low | 0.35 | 201.7 | every 1 | 0 | 0.366 [0.363, 0.368] | 0.461 [0.450, 0.465] | 1.029 [1.020, 1.038] | 0.365 | 1.002 |
| Davis 2017 low | 0.50 | 0.0 | every 1 | 1000 | — | — | — | 8.565 | — |
| Davis 2017 low | 0.65 | 158.3 | every 1 | 0 | 0.376 [0.374, 0.378] | 0.463 [0.459, 0.468] | 1.059 [1.049, 1.069] | 0.377 | 0.997 |
| Davis 2017 low | 0.00 | 180.0 | every 2 | 0 | 0.381 [0.377, 0.384] | 0.528 [0.511, 0.542] | 1.072 [1.060, 1.084] | 0.381 | 1.000 |

*commit 41aaa5f; Julia 1.12.3, 12 threads; HaloKeeping 0.1.0-DEV, OrbitalMechanics 1.0.0@98a43ae, LiouvilleMixtures 0.1.0-DEV@fdb1b23, EstimationToolkit 0.9.1@9337396, OrdinaryDiffEqVerner 2.4.2; seeds 1-1000; run time 15715 s for 53000 trials run now, 0 more loaded from checkpoints; 2026-12-17 19:11*

