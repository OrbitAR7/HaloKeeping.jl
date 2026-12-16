## Sobol indices of annual ΔV over the error levels (linear analysis)

Sobol indices of the mean and 99th-percentile annual ΔV of x-axis crossing
control over the error levels, from the linear covariance analysis (setup as in
the budget above; the SRP area error is held at 5%). Each level is
log-uniform between the bounds in the first table, which span the published
sets: Davis et al. (2017) low, the Gateway baseline of Davis et al. (2022) and
this repository's filter in the loop. **The indices depend on these ranges,
which are an assumption.** Navigation stops at three times Davis et al.'s low
level, the largest size at which the linear analysis was checked against Monte
Carlo to within 2% (row "Linear covariance analysis against Monte Carlo"); the
next table checks the upper corner. Saltelli design with 8192 base rows
(81920 evaluations, pseudo-random); first-order Sᵢ by the estimator of Saltelli
et al. (2010), total STᵢ by Jansen's (1999), 95% bootstrap intervals (1000 replicates).
The 99th percentile at each point is from 10000 runs of the linearized loop with
common random numbers across points. Cross-check: the same indices from a
degree-4 polynomial chaos expansion (Legendre, in the log levels) fitted to the
16384 base rows.

| error level | range |
|---|---|
| navigation, position | 0.3 to 3 km (3σ) |
| navigation, velocity | 3 to 30 mm/s (3σ) |
| execution, fixed magnitude σ₁ | 0.3 to 3 mm/s (3σ) |
| execution, proportional magnitude σ₂ | 0.5 to 5 % (3σ) |
| execution, fixed pointing σ₃ | 0.3 to 3 mm/s (3σ) |
| execution, proportional pointing σ₄ | 0.3 to 3 ° (3σ) |
| desaturation impulse | 3 to 30 mm/s (3σ) |
| SRP coefficient error | 5 to 30 % (1σ) |

**mean annual ΔV.** Over the box: median 0.910 m/s per year, 5th to 95th percentile 0.395 to 2.080; at the Gateway
baseline 0.832. Sum of first-order indices 1.009 [0.932, 1.095]. Polynomial chaos leave-one-out error
1.5e-05 of the variance.

| error level | S₁ [95% CI] | S_T [95% CI] | S₁, polynomial chaos | S_T, polynomial chaos |
|---|---|---|---|---|
| navigation, position | 0.003 [-0.002, 0.008] | 0.005 [0.004, 0.005] | 0.004 | 0.004 |
| navigation, velocity | 0.054 [0.035, 0.071] | 0.062 [0.059, 0.064] | 0.055 | 0.062 |
| execution, fixed magnitude σ₁ | -0.000 [-0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 | 0.000 |
| execution, proportional magnitude σ₂ | -0.000 [-0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 | 0.000 |
| execution, fixed pointing σ₃ | 0.000 [-0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 | 0.000 |
| execution, proportional pointing σ₄ | 0.000 [-0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 | 0.000 |
| desaturation impulse | 0.952 [0.877, 1.035] | 0.956 [0.933, 0.978] | 0.934 | 0.941 |
| SRP coefficient error | -0.000 [-0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 | 0.000 |

**99th-percentile annual ΔV.** Over the box: median 1.146 m/s per year, 5th to 95th percentile 0.499 to 2.612; at the Gateway
baseline 1.044. Sum of first-order indices 1.009 [0.931, 1.096]. Polynomial chaos leave-one-out error
2.8e-05 of the variance.

| error level | S₁ [95% CI] | S_T [95% CI] | S₁, polynomial chaos | S_T, polynomial chaos |
|---|---|---|---|---|
| navigation, position | 0.003 [-0.002, 0.008] | 0.005 [0.004, 0.005] | 0.004 | 0.004 |
| navigation, velocity | 0.056 [0.037, 0.074] | 0.064 [0.061, 0.066] | 0.057 | 0.064 |
| execution, fixed magnitude σ₁ | -0.000 [-0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 | 0.000 |
| execution, proportional magnitude σ₂ | 0.000 [-0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 | 0.000 |
| execution, fixed pointing σ₃ | -0.000 [-0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 | 0.000 |
| execution, proportional pointing σ₄ | 0.000 [-0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 | 0.000 |
| desaturation impulse | 0.950 [0.875, 1.033] | 0.953 [0.931, 0.976] | 0.932 | 0.939 |
| SRP coefficient error | -0.000 [-0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 | 0.000 |

*commit 7c8830e; Julia 1.12.3, 12 threads; HaloKeeping 0.1.0-DEV, OrbitalMechanics 1.0.0@98a43ae, LiouvilleMixtures 0.1.0-DEV@fdb1b23, EstimationToolkit 0.9.1@9337396, OrdinaryDiffEqVerner 2.4.2; seeds design 20261216, bootstrap 3, linearized runs 2026; run time 466 s for 0 trials run now, 0 more loaded from checkpoints; 2026-12-16 19:09*

