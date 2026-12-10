## x-axis crossing against tuned linear-quadratic control

x-axis crossing control against linear-quadratic control with weights tuned for
least mean annual ΔV, at equal information (the same state, once per
revolution at apolune). Ratios are x-axis crossing over the other controller,
with paired bootstrap intervals over the same seeds (2000 replicates). Ratios
above 1 mean x-axis crossing costs more. The phase-free LQ measures deviation
the way x-axis crossing does (drift along the orbit is not corrected) and is
the like-for-like comparison. The phase-holding LQ also keeps the spacecraft in
phase with the reference, which x-axis crossing does not.

| error set | other controller | ratio of means [95% CI] | ratio of p99 [95% CI] |
|---|---|---|---|
| Davis 2017 low (1 km, 1 cm/s) | LQ, phase-free (tuned) | 1.119 [1.108, 1.132] | 1.050 [0.996, 1.081] |
| Davis 2017 low (1 km, 1 cm/s) | LQ, phase-holding (tuned) | 1.124 [1.112, 1.135] | 1.054 [1.005, 1.100] |
| Davis 2017 low (1 km, 1 cm/s) | Floquet mode | 0.999 [0.994, 1.003] | 0.996 [0.970, 1.005] |
| Davis 2017 medium (10 km, 10 cm/s) | LQ, phase-free (tuned) | 1.193 [1.180, 1.204] | 1.368 [1.278, 1.457] |
| Davis 2017 medium (10 km, 10 cm/s) | LQ, phase-holding (tuned) | 1.114 [1.099, 1.127] | 1.218 [1.123, 1.330] |
| Davis 2017 medium (10 km, 10 cm/s) | Floquet mode | 1.057 [1.048, 1.066] | 1.283 [1.222, 1.359] |
| Davis 2022 Gateway baseline (1.5 km, 0.8 cm/s, desaturations) | LQ, phase-free (tuned) | 1.141 [1.131, 1.152] | 1.064 [1.033, 1.105] |
| Davis 2022 Gateway baseline (1.5 km, 0.8 cm/s, desaturations) | LQ, phase-holding (tuned) | 0.661 [0.647, 0.674] | 0.397 [0.341, 0.463] |
| Davis 2022 Gateway baseline (1.5 km, 0.8 cm/s, desaturations) | Floquet mode | 1.001 [0.996, 1.006] | 1.001 [0.985, 1.023] |

**Tuning.** The weights are Bryson's rule values σ_r (km) and σ_v (mm/s) with σ_u = 10.0 mm/s
(only the ratios matter), on a grid of 9 by 9 from 3 to 10⁵. The table gives the tuned
pair and its mean annual ΔV on the tuning seeds. A tuned value on the edge of the grid
means the least-ΔV weights lie at or beyond it.

| error set | LQ form | tuned σ_r (km) | tuned σ_v (mm/s) | mean on tuning seeds | on the grid edge |
|---|---|---|---|---|---|
| Davis 2017 low (1 km, 1 cm/s) | phase-free | 3000 | 3000 | 0.311 | no |
| Davis 2017 low (1 km, 1 cm/s) | phase-holding | 1000 | 10000 | 0.314 | no |
| Davis 2017 medium (10 km, 10 cm/s) | phase-free | 300 | 100000 | 3.148 | yes |
| Davis 2017 medium (10 km, 10 cm/s) | phase-holding | 100 | 3000 | 3.340 | no |
| Davis 2022 Gateway baseline (1.5 km, 0.8 cm/s, desaturations) | phase-free | 1000 | 100000 | 0.693 | yes |
| Davis 2022 Gateway baseline (1.5 km, 0.8 cm/s, desaturations) | phase-holding | 100 | 3000 | 1.181 | no |

*commit 6f89cd3+dirty; Julia 1.12.3, 10 threads; HaloKeeping 0.1.0-DEV, OrbitalMechanics 1.0.0@98a43ae, LiouvilleMixtures 0.1.0-DEV@fdb1b23, EstimationToolkit 0.9.1@9337396, OrdinaryDiffEqVerner 2.4.2; seeds 1-1000 (tuning 1001-1200); run time 1232 s for 104400 trials run now, 0 more loaded from checkpoints; 2026-12-10 21:09*

