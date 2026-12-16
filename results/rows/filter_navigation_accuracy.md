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
| EKF, three 8-hour passes per revolution | 1000 | 0 | 143 | 0.131 | 0.131 | 3.45 | 3.46 | 5.98 [5.93, 6.07] | 47 of 49 | 0.15 |
| EKF, continuous to the data cutoff | 1000 | 0 | 796 | 0.050 | 0.050 | 3.34 | 3.34 | 5.91 [5.93, 6.07] | 44 of 49 | -0.05 |
| EKF, continuous, none within 24 h of perilune | 1000 | 0 | 509 | 0.083 | 0.083 | 3.37 | 3.37 | 5.96 [5.93, 6.07] | 43 of 49 | 0.02 |
| UKF, three 8-hour passes per revolution | 200 | 0 | 143 | 0.132 | 0.131 | 3.43 | 3.46 | 5.95 [5.93, 6.07] | 47 of 49 | 0.16 |
| EKF, three passes, pre-maneuver desaturation before the last pass | 1000 | 0 | 143 | 0.260 | 0.260 | 2.15 | 2.15 | 5.75 [5.93, 6.07] | 42 of 49 | 0.03 |

**Shape of the average covariance.** The square roots of the eigenvalues of the
filter's average position and velocity covariance at the maneuvers, largest
first. An isotropic error has three equal values.

| navigation | position (km) | velocity (mm/s) |
|---|---|---|
| EKF, three 8-hour passes per revolution | 0.216, 0.060, 0.038 | 3.68, 3.34, 3.34 |
| EKF, continuous to the data cutoff | 0.067, 0.039, 0.038 | 3.36, 3.34, 3.33 |
| EKF, continuous, none within 24 h of perilune | 0.131, 0.046, 0.038 | 3.43, 3.34, 3.33 |
| UKF, three 8-hour passes per revolution | 0.216, 0.060, 0.038 | 3.68, 3.34, 3.34 |
| EKF, three passes, pre-maneuver desaturation before the last pass | 0.443, 0.085, 0.009 | 3.68, 0.57, 0.10 |

*commit a42bd63; Julia 1.12.3, 12 threads; HaloKeeping 0.1.0-DEV, OrbitalMechanics 1.0.0@98a43ae, LiouvilleMixtures 0.1.0-DEV@fdb1b23, EstimationToolkit 0.9.1@9337396, OrdinaryDiffEqVerner 2.4.2; seeds 1-1000 (UKF and NEES 1-200); run time 1530 s for 4200 trials run now, 0 more loaded from checkpoints; 2026-12-16 18:12*

