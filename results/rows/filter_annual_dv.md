## Annual ΔV with a filter in the loop and with injected error

Annual stationkeeping ΔV (m/s per year) with a filter in the loop and with
injected navigation error, same setup as the previous table (x-axis crossing
control, Gateway baseline errors, 50 revolutions), 95% bootstrap intervals.
Injected errors are knowledge errors (the controller sees them, the spacecraft
is not moved), drawn independently at each maneuver, except in the last row,
which follows Davis et al.'s procedure.

| navigation | trials | failed | mean [95% CI] | median | p99 [95% CI] | largest distance from the orbit, p99 (km) |
|---|---|---|---|---|---|---|
| EKF, three 8-hour passes per revolution | 1000 | 0 | 0.755 [0.750, 0.761] | 0.751 | 0.987 [0.960, 1.024] | 125 |
| UKF, three 8-hour passes per revolution | 200 | 0 | 0.757 [0.746, 0.768] | 0.751 | 0.942 [0.920, 0.982] | 125 |
| injected, the filter's average covariance (three passes) | 1000 | 0 | 0.785 [0.779, 0.790] | 0.786 | 0.999 [0.974, 1.025] | 121 |
| injected, isotropic of the same size (three passes) | 1000 | 0 | 0.786 [0.780, 0.791] | 0.784 | 1.000 [0.978, 1.025] | 132 |
| EKF, continuous to the data cutoff | 1000 | 0 | 0.753 [0.748, 0.759] | 0.751 | 0.948 [0.940, 0.977] | 129 |
| injected, the filter's average covariance (continuous) | 1000 | 0 | 0.789 [0.784, 0.795] | 0.789 | 1.001 [0.977, 1.036] | 127 |
| injected, isotropic of the same size (continuous) | 1000 | 0 | 0.785 [0.779, 0.790] | 0.784 | 1.007 [0.979, 1.050] | 133 |
| EKF, continuous, none within 24 h of perilune | 1000 | 0 | 0.757 [0.751, 0.762] | 0.754 | 0.957 [0.949, 0.988] | 122 |
| EKF, three passes, pre-maneuver desaturation before the last pass | 1000 | 0 | 0.701 [0.696, 0.706] | 0.699 | 0.905 [0.892, 0.931] | 129 |
| injected, Davis et al. 2022 (1.5 km, 0.8 cm/s, 3σ per axis), displacing the spacecraft | 1000 | 0 | 0.784 [0.779, 0.790] | 0.781 | 0.992 [0.974, 1.009] | 123 |

**Paired ratios** over the same seeds (2000 bootstrap replicates). The filter
against injection with its own average covariance is the reduction test: the
same knowledge-error covariance, but drawn independently at each maneuver.

| comparison | ratio of means [95% CI] | ratio of p99 [95% CI] |
|---|---|---|
| EKF / injected with its covariance, three passes | 0.963 [0.953, 0.972] | 0.988 [0.953, 1.037] |
| isotropic / full covariance, injected, three passes | 1.001 [0.993, 1.010] | 1.001 [0.967, 1.039] |
| EKF / injected with its covariance, continuous | 0.954 [0.945, 0.964] | 0.946 [0.914, 0.986] |
| isotropic / full covariance, injected, continuous | 0.994 [0.986, 1.002] | 1.005 [0.969, 1.052] |
| continuous / three passes (EKF) | 0.997 [0.987, 1.008] | 0.960 [0.924, 0.998] |
| continuous without perilune / continuous (EKF) | 1.005 [0.995, 1.015] | 1.010 [0.979, 1.044] |
| UKF / EKF, three passes | 0.997 [0.989, 1.004] | 0.960 [0.887, 1.009] |
| desaturation before the last pass / after the cutoff (EKF, three passes) | 0.928 [0.919, 0.936] | 0.917 [0.883, 0.956] |
| EKF three passes / Davis et al. 2022 injected | 0.963 [0.953, 0.973] | 0.995 [0.964, 1.038] |

*commit 6f89cd3+dirty; Julia 1.12.3, 10 threads; HaloKeeping 0.1.0-DEV, OrbitalMechanics 1.0.0@98a43ae, LiouvilleMixtures 0.1.0-DEV@fdb1b23, EstimationToolkit 0.9.1@9337396, OrdinaryDiffEqVerner 2.4.2; seeds 1-1000 (UKF 1-200); run time 3148 s for 9200 trials run now, 0 more loaded from checkpoints; 2026-12-10 20:48*

