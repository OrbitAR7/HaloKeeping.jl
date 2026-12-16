## The linear analysis at the largest error levels of the Sobol study, against Monte Carlo

Every error level at the top of its range in the Sobol study (navigation 3 km and 3 cm/s, execution
3 mm/s fixed, 5% and 3°, desaturations 3 cm/s, all 3σ; Cr error 30% 1σ with 5% area error per
maneuver), otherwise as in the budget. Monte Carlo: 1000 nonlinear trials, seeds 1 to 1000. Linear: as
in the Sobol study (the p99 from 10000 linearized runs).

| | linear | Monte Carlo [95% CI] | Monte Carlo / linear | failed |
|---|---|---|---|---|
| mean annual ΔV | 2.511 | 2.635 [2.611, 2.660] | 1.050 | 0 of 1000 |
| 99th percentile | 3.147 | 3.960 [3.668, 4.406] | 1.258 | |

*commit 7c8830e; Julia 1.12.3, 12 threads; HaloKeeping 0.1.0-DEV, OrbitalMechanics 1.0.0@98a43ae, LiouvilleMixtures 0.1.0-DEV@fdb1b23, EstimationToolkit 0.9.1@9337396, OrdinaryDiffEqVerner 2.4.2; seeds 1-1000; run time 316 s for 1000 trials run now, 0 more loaded from checkpoints; 2026-12-16 19:14*

