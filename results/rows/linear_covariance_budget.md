## Budget of annual ΔV by error source, next to Davis et al. (2017) Table 5

Mean annual ΔV of x-axis crossing control from the linear covariance analysis,
one error source at a time, at Davis et al.'s low navigation level (1 km, 1 cm/s,
3σ) under both readings of their "3σ". "Share" is that source's part of
Σₖ E|uₖ|², which, unlike the mean of |u|, adds up exactly across sources.
Execution error: their fixed error, Gaussian reading. SRP: their process-noise
equivalent, 3.0444e-16 m²/s³ per axis (Table 4), over each revolution. "Davis"
is Table 5 of Davis et al. (AAS 17-269), their linear budget for x-axis crossing
control with the same error levels.

Their "initial" navigation errors and our navigation errors are not the same
thing. Here the navigation error is drawn afresh at every maneuver and
displaces the spacecraft, the procedure of their Monte Carlo analysis. Their
linear analysis lists navigation errors as initial values, and its treatment
of later navigation is not described. Rows for the initial dispersion compare
like with like; the navigation rows compare only the pattern.

| source | per axis: mean (m/s/yr) | per axis: share | vector length: mean | vector length: share | Davis Table 5 mean |
|---|---|---|---|---|---|
| Initial x position dispersion | 0.001 | 0.0% | 0.001 | 0.0% | 0.00 |
| Initial y position dispersion | 0.002 | 0.1% | 0.001 | 0.1% | 0.01 |
| Initial z position dispersion | 0.001 | 0.0% | 0.000 | 0.0% | 0.22 |
| Initial x velocity dispersion | 0.003 | 0.3% | 0.002 | 0.3% | 0.00 |
| Initial y velocity dispersion | 0.002 | 0.1% | 0.001 | 0.1% | 0.00 |
| Initial z velocity dispersion | 0.001 | 0.0% | 0.000 | 0.0% | 0.05 |
| x position navigation error | 0.089 | 6.4% | 0.051 | 6.4% | 0.19 |
| y position navigation error | 0.121 | 11.9% | 0.070 | 11.8% | 0.19 |
| z position navigation error | 0.013 | 0.1% | 0.008 | 0.1% | 0.04 |
| x velocity navigation error | 0.285 | 65.4% | 0.164 | 65.3% | 0.44 |
| y velocity navigation error | 0.138 | 15.4% | 0.080 | 15.4% | 0.39 |
| z velocity navigation error | 0.019 | 0.3% | 0.011 | 0.3% | 0.22 |
| Maneuver execution error | 0.010 | 0.1% | 0.010 | 0.2% | 0.02 |
| SRP | 0.001 | 0.0% | 0.001 | 0.0% | 0.01 |
| all of the above together | 0.355 | 100% | 0.205 | 100% | (no quiet-only total given) |

*commit f1aa72a+dirty; Julia 1.12.3, 12 threads; HaloKeeping 0.1.0-DEV, OrbitalMechanics 1.0.0@98a43ae, LiouvilleMixtures 0.1.0-DEV@fdb1b23, EstimationToolkit 0.9.1@9337396, OrdinaryDiffEqVerner 2.4.2; seeds none (linear analysis); run time 6 s for 0 trials run now, 0 more loaded from checkpoints; 2026-12-01 20:05*

