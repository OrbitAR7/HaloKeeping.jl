## Linear covariance analysis against Monte Carlo, by size of the navigation error

x-axis crossing control (6.5-revolution horizon, one maneuver per revolution at
apolune) on the CR3BP 9:2 NRHO, 50 revolutions. Navigation and insertion
errors are isotropic Gaussian, per-axis 1σ of (s/3) km and (10s/3) mm/s, where
s = 1 is the low level of Davis et al. (2017) read per axis and s = 10 their
medium level. Their procedure: the error displaces the spacecraft after
targeting. Execution error: Gaussian, 0.1 mm/s per axis. No SRP and no minimum
maneuver, which the linear model does not represent. Monte Carlo: 1000 nonlinear
trials per row, seeds 1 to 1000. Linear: mean from the covariance recursion
(exact for the linear-Gaussian model); 99th percentile from 20 000 runs of the
linearized loop. Annual ΔV in m/s per year; 95% bootstrap intervals.

| s | linear mean | Monte Carlo mean [95% CI] | Monte Carlo / linear | linear p99 | Monte Carlo p99 [95% CI] | failed |
|---|---|---|---|---|---|---|
| 0.1 | 0.0367 | 0.0367 [0.0365, 0.0370] | 1.000 [0.993, 1.007] | 0.0463 | 0.0462 [0.0453, 0.0475] | 0 of 1000 |
| 0.3 | 0.1068 | 0.1069 [0.1062, 0.1076] | 1.001 [0.994, 1.008] | 0.1347 | 0.1354 [0.1319, 0.1382] | 0 of 1000 |
| 1.0 | 0.3548 | 0.3551 [0.3527, 0.3574] | 1.001 [0.994, 1.007] | 0.4485 | 0.4503 [0.4393, 0.4585] | 0 of 1000 |
| 3.0 | 1.0641 | 1.0685 [1.0613, 1.0756] | 1.004 [0.997, 1.011] | 1.3433 | 1.3635 [1.3355, 1.4025] | 0 of 1000 |
| 10.0 | 3.5470 | 3.7552 [3.7209, 3.7900] | 1.059 [1.049, 1.069] | 4.4774 | 5.7617 [5.4368, 5.8744] | 0 of 1000 |

**Small dispersions (acceptance):** at s = 0.1 the Monte Carlo mean is 0.03% above the linear
prediction (ratio 1.000, interval 0.993 to 1.007), within the 10% required.

**Where linearity ends:** the mean agrees within 1% up to s = 3. At s = 10, Davis et al.'s
medium level, the Monte Carlo mean is 5.9% above the linear one. The 99th percentile departs
first and further: it is within 2% up to s = 3 and 29% above the linear value at s = 10.

*commit 11a5c26+dirty; Julia 1.12.3, 10 threads; HaloKeeping 0.1.0-DEV, OrbitalMechanics 1.0.0@98a43ae, LiouvilleMixtures 0.1.0-DEV@fdb1b23, EstimationToolkit 0.9.1@9337396, OrdinaryDiffEqVerner 2.4.2; seeds 1-1000; run time 1245 s for 5000 trials run now, 0 more loaded from checkpoints; 2026-12-07 03:42*

