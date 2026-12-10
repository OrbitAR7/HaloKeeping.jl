## Navigation filter in the loop: accuracy and consistency

Navigation error at the maneuvers when an EKF (or UKF) estimates the state from
DSN range and range rate (Newman and Davis, AAS 23-114: 1 m and 0.1 mm/s noise,
7.5 m range bias per pass, data cutoff 24 h before each maneuver). Gateway
baseline of Davis et al. (2022) otherwise: desaturations, Gates execution
errors, x-axis crossing control, 50 revolutions. RMS errors and the filter's
1σ are per axis, over maneuvers 2 to 50 of every trial (the first sees the
insertion error). NEES is the normalized estimation error squared in position
and velocity (6 degrees of freedom): its average over the first 200 trials at
each maneuver should lie inside the 95% χ² interval for that many trials, and
its average over all those maneuvers inside the interval given.

| navigation | trials | failed | samples per revolution | position RMS (km) | position 1σ (km) | velocity RMS (mm/s) | velocity 1σ (mm/s) | mean NEES [95% interval] | maneuvers inside the per-maneuver interval | lag-one correlation, largest |
|---|---|---|---|---|---|---|---|---|---|---|
| EKF, three 8-hour passes per revolution | 1000 | 0 | 143 | 0.132 | 0.132 | 3.35 | 3.36 | 5.95 [5.93, 6.07] | 46 of 49 | 0.14 |
| EKF, continuous to the data cutoff | 1000 | 0 | 796 | 0.056 | 0.056 | 3.25 | 3.24 | 5.84 [5.93, 6.07] | 45 of 49 | -0.04 |
| EKF, continuous, none within 24 h of perilune | 1000 | 0 | 509 | 0.084 | 0.084 | 3.27 | 3.26 | 5.96 [5.93, 6.07] | 46 of 49 | 0.02 |
| UKF, three 8-hour passes per revolution | 200 | 0 | 143 | 0.131 | 0.131 | 3.37 | 3.38 | 5.95 [5.93, 6.07] | 47 of 49 | 0.14 |
| EKF, three passes, pre-maneuver desaturation before the last pass | 1000 | 0 | 143 | 0.259 | 0.259 | 2.14 | 2.14 | 5.73 [5.93, 6.07] | 38 of 49 | 0.02 |

**Shape of the average covariance.** The square roots of the eigenvalues of the
filter's average position and velocity covariance at the maneuvers, largest
first. An isotropic error has three equal values.

| navigation | position (km) | velocity (mm/s) |
|---|---|---|
| EKF, three 8-hour passes per revolution | 0.215, 0.064, 0.045 | 3.59, 3.25, 3.24 |
| EKF, continuous to the data cutoff | 0.071, 0.047, 0.046 | 3.26, 3.24, 3.23 |
| EKF, continuous, none within 24 h of perilune | 0.130, 0.051, 0.044 | 3.32, 3.23, 3.23 |
| UKF, three 8-hour passes per revolution | 0.213, 0.066, 0.047 | 3.60, 3.26, 3.26 |
| EKF, three passes, pre-maneuver desaturation before the last pass | 0.439, 0.088, 0.010 | 3.66, 0.60, 0.11 |

*commit 6f89cd3+dirty; Julia 1.12.3, 10 threads; HaloKeeping 0.1.0-DEV, OrbitalMechanics 1.0.0@98a43ae, LiouvilleMixtures 0.1.0-DEV@fdb1b23, EstimationToolkit 0.9.1@9337396, OrdinaryDiffEqVerner 2.4.2; seeds 1-1000 (UKF and NEES 1-200); run time 1753 s for 4200 trials run now, 0 more loaded from checkpoints; 2026-12-10 20:25*

