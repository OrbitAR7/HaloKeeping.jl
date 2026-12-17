## Perilune tracking gap and data cutoff by burn phase

What the tracking schedule costs as a function of burn phase, with an EKF in
the loop (Gateway baseline errors, x-axis crossing control, 1000 trials of 50
revolutions). Each variant against continuous tracking with a 24 h cutoff at the
same phase, paired on seeds: a 4 h cutoff; no data within 24 h of perilune;
the three 8-hour passes per revolution; and the perilune gap with the
pre-maneuver desaturation moved before the data cutoff (0.22 of a period before
the maneuver instead of 0.02).

| tracking | φ | TA (°) | failed | velocity 1σ at the burn (mm/s) | mean [95% CI] | p99 [95% CI] | mean / continuous 24 h [95% CI] | p99 / continuous 24 h [95% CI] |
|---|---|---|---|---|---|---|---|---|
| continuous, 4 h cutoff | 0.00 | 180.0 | 0 | 3.34 | 0.806 [0.800, 0.811] | 1.021 [1.006, 1.037] | 0.995 [0.986, 1.004] | 1.004 [0.981, 1.028] |
| continuous, 4 h cutoff | 0.35 | 201.7 | 0 | 3.34 | 0.929 [0.923, 0.935] | 1.159 [1.147, 1.175] | 0.999 [0.990, 1.008] | 0.979 [0.963, 1.017] |
| continuous, 4 h cutoff | 0.65 | 158.3 | 0 | 3.39 | 0.714 [0.709, 0.718] | 0.897 [0.888, 0.917] | 0.530 [0.525, 0.535] | 0.514 [0.487, 0.536] |
| continuous, no data within 24 h of perilune | 0.00 | 180.0 | 0 | 3.37 | 0.810 [0.805, 0.816] | 1.035 [0.995, 1.045] | 1.001 [0.992, 1.011] | 1.018 [0.977, 1.042] |
| continuous, no data within 24 h of perilune | 0.35 | 201.7 | 0 | 3.35 | 0.928 [0.922, 0.935] | 1.155 [1.146, 1.174] | 0.998 [0.989, 1.008] | 0.976 [0.963, 1.021] |
| continuous, no data within 24 h of perilune | 0.65 | 158.3 | 0 | 12.34 | 1.426 [1.415, 1.437] | 1.906 [1.850, 1.954] | 1.060 [1.049, 1.070] | 1.091 [1.031, 1.144] |
| continuous, no data within 24 h of perilune | 0.80 | 169.9 | 0 | 16.02 | 1.539 [1.528, 1.550] | 1.990 [1.944, 2.085] | 2.028 [2.009, 2.047] | 2.108 [2.010, 2.206] |
| three 8-hour passes | 0.00 | 180.0 | 0 | 3.46 | 0.809 [0.804, 0.814] | 1.029 [1.013, 1.080] | 0.999 [0.990, 1.009] | 1.012 [0.989, 1.065] |
| three 8-hour passes | 0.65 | 158.3 | 0 | 11.60 | 1.367 [1.356, 1.377] | 1.833 [1.760, 1.921] | 1.016 [1.005, 1.027] | 1.050 [0.989, 1.129] |
| no data within 24 h of perilune, desaturation before the cutoff | 0.00 | 180.0 | 0 | 1.73 | 0.758 [0.754, 0.763] | 0.948 [0.927, 0.964] | 0.937 [0.928, 0.946] | 0.932 [0.911, 0.960] |

**Desaturation timing with the perilune gap**, at φ = 0: the early
pre-maneuver desaturation against the usual one, both with no data within 24 h
of perilune: mean ratio 0.936 [0.928, 0.944].

*commit 41aaa5f; Julia 1.12.3, 12 threads; HaloKeeping 0.1.0-DEV, OrbitalMechanics 1.0.0@98a43ae, LiouvilleMixtures 0.1.0-DEV@fdb1b23, EstimationToolkit 0.9.1@9337396, OrdinaryDiffEqVerner 2.4.2; seeds 1-1000; run time 15811 s for 53000 trials run now, 0 more loaded from checkpoints; 2026-12-17 19:12*

