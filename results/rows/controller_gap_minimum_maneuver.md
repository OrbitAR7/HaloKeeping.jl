## x-axis crossing against tuned LQ, with and without the minimum maneuver

The gap between x-axis crossing and the tuned phase-free LQ, with and without
the 0.15 cm/s minimum maneuver (skipped burns are about 15% of all at the low
level and under 2% at the medium level for both controllers), and as predicted
by the linear covariance analysis, which has no minimum maneuver. 1000 trials per
Monte Carlo row, seeds 1 to 1000; ratios are x-axis crossing over LQ with paired
bootstrap intervals.

| error set | with minimum maneuver | without minimum maneuver | linear analysis |
|---|---|---|---|
| Davis 2017 low (1 km, 1 cm/s) | 1.119 [1.108, 1.132] | 1.114 [1.106, 1.121] | 1.116 |
| Davis 2017 medium (10 km, 10 cm/s) | 1.193 [1.181, 1.205] | 1.191 [1.181, 1.201] | 1.126 |
| Davis 2022 Gateway baseline (1.5 km, 0.8 cm/s, desaturations) | 1.130 [1.120, 1.141] | 1.125 [1.119, 1.131] | 1.127 |

The linear analysis omits desaturation impulses, so its ratio for the Gateway
baseline covers navigation and execution errors only.

*commit 246a3f2+dirty; Julia 1.12.3, 6 threads; HaloKeeping 0.1.0-DEV, OrbitalMechanics 1.0.0@98a43ae, LiouvilleMixtures 0.1.0-DEV@fdb1b23, EstimationToolkit 0.9.1@9337396, OrdinaryDiffEqVerner 2.4.2; seeds 1-1000; run time 1356 s for 6000 trials run now, 0 more loaded from checkpoints; 2026-12-01 21:44*

