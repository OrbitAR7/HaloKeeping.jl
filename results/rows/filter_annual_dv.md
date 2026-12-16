## Annual ΔV with a filter in the loop and with injected error

Annual stationkeeping ΔV (m/s per year) with a filter in the loop and with
injected navigation error, same setup as the previous table (x-axis crossing
control, Gateway baseline errors, 50 revolutions), 95% bootstrap intervals.
Injected errors are knowledge errors (the controller sees them, the spacecraft
is not moved), drawn independently at each maneuver, except in the last row,
which follows Davis et al.'s procedure.

| navigation | trials | failed | mean [95% CI] | median | p99 [95% CI] | largest distance from the orbit, p99 (km) |
|---|---|---|---|---|---|---|
| EKF, three 8-hour passes per revolution | 1000 | 0 | 0.804 [0.798, 0.809] | 0.799 | 1.007 [0.987, 1.036] | 152 |
| UKF, three 8-hour passes per revolution | 200 | 0 | 0.804 [0.792, 0.816] | 0.802 | 0.989 [0.953, 0.994] | 137 |
| injected, the filter's average covariance (three passes) | 1000 | 0 | 0.837 [0.831, 0.842] | 0.834 | 1.043 [1.028, 1.085] | 147 |
| injected, isotropic of the same size (three passes) | 1000 | 0 | 0.841 [0.835, 0.846] | 0.836 | 1.077 [1.055, 1.086] | 146 |
| EKF, continuous to the data cutoff | 1000 | 0 | 0.802 [0.797, 0.808] | 0.801 | 1.008 [0.997, 1.048] | 140 |
| injected, the filter's average covariance (continuous) | 1000 | 0 | 0.839 [0.833, 0.845] | 0.837 | 1.062 [1.044, 1.106] | 144 |
| injected, isotropic of the same size (continuous) | 1000 | 0 | 0.833 [0.828, 0.839] | 0.831 | 1.071 [1.034, 1.085] | 146 |
| EKF, continuous, none within 24 h of perilune | 1000 | 0 | 0.808 [0.803, 0.814] | 0.807 | 1.020 [1.007, 1.028] | 140 |
| EKF, three passes, pre-maneuver desaturation before the last pass | 1000 | 0 | 0.762 [0.756, 0.767] | 0.757 | 0.957 [0.948, 0.973] | 149 |
| injected, Davis et al. 2022 (1.5 km, 0.8 cm/s, 3σ per axis), displacing the spacecraft | 1000 | 0 | 0.829 [0.824, 0.835] | 0.830 | 1.031 [1.020, 1.050] | 146 |

**Paired ratios** over the same seeds (2000 bootstrap replicates). The filter
against injection with its own average covariance is the reduction test: the
same knowledge-error covariance, but drawn independently at each maneuver.

| comparison | ratio of means [95% CI] | ratio of p99 [95% CI] |
|---|---|---|
| EKF / injected with its covariance, three passes | 0.960 [0.951, 0.969] | 0.966 [0.924, 0.999] |
| isotropic / full covariance, injected, three passes | 1.004 [0.996, 1.012] | 1.032 [0.984, 1.048] |
| EKF / injected with its covariance, continuous | 0.957 [0.947, 0.966] | 0.949 [0.925, 0.990] |
| isotropic / full covariance, injected, continuous | 0.994 [0.985, 1.002] | 1.008 [0.967, 1.030] |
| continuous / three passes (EKF) | 0.999 [0.989, 1.008] | 1.001 [0.970, 1.049] |
| continuous without perilune / continuous (EKF) | 1.007 [0.998, 1.017] | 1.012 [0.971, 1.027] |
| UKF / EKF, three passes | 0.996 [0.989, 1.003] | 1.000 [0.974, 1.022] |
| desaturation before the last pass / after the cutoff (EKF, three passes) | 0.948 [0.939, 0.956] | 0.950 [0.919, 0.976] |
| EKF three passes / Davis et al. 2022 injected | 0.969 [0.960, 0.978] | 0.978 [0.951, 1.011] |

*commit a42bd63; Julia 1.12.3, 12 threads; HaloKeeping 0.1.0-DEV, OrbitalMechanics 1.0.0@98a43ae, LiouvilleMixtures 0.1.0-DEV@fdb1b23, EstimationToolkit 0.9.1@9337396, OrdinaryDiffEqVerner 2.4.2; seeds 1-1000 (UKF 1-200); run time 2801 s for 9200 trials run now, 0 more loaded from checkpoints; 2026-12-16 18:33*

