## Burn placement with a filter in the loop

Annual ΔV (m/s per year) by burn phase with an EKF in the loop (continuous DSN
tracking, 24 h data cutoff before each maneuver), against knowledge error
injected independently at each maneuver with the EKF's average covariance at
that phase (matched) and with its average covariance for maneuvers at apolune
(constant), and against Davis et al. (2022)'s injected error displacing the
spacecraft. Gateway execution and desaturation errors, x-axis crossing control,
1000 trials of 50 revolutions, paired on seeds. Matched against constant
separates the effect of worse knowledge at a phase from the effect of the phase
itself; the EKF against matched is the effect of the filter's errors being
correlated from one maneuver to the next. The linear columns use the survey's
covariance (previous table); the filter's 1σ is from the Monte Carlo runs,
maneuvers 2 to 50.

| φ | TA (°) | EKF failed | velocity 1σ at the burn (mm/s) | EKF mean [95% CI] | matched mean [95% CI] | constant mean [95% CI] | Davis 2022 injected mean [95% CI] | EKF / matched [95% CI] | matched / constant [95% CI] | EKF / EKF at φ = 0 [95% CI] | linear matched | linear constant |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.00 | 180.0 | 0 | 3.34 | 0.809 [0.804, 0.815] | 0.843 [0.837, 0.848] | 0.843 [0.837, 0.848] | 0.835 [0.829, 0.841] | 0.960 [0.951, 0.969] | 1 | 1 | 0.838 | 0.838 |
| 0.20 | 190.1 | 0 | 3.34 | 0.872 [0.867, 0.878] | 0.900 [0.894, 0.906] | 0.901 [0.894, 0.907] | 0.893 [0.887, 0.899] | 0.969 [0.960, 0.978] | 1.000 [0.999, 1.000] | 1.078 [1.068, 1.087] | 0.904 | 0.904 |
| 0.35 | 201.7 | 0 | 3.34 | 0.930 [0.924, 0.936] | 0.949 [0.942, 0.955] | 0.949 [0.943, 0.955] | 0.953 [0.947, 0.959] | 0.980 [0.971, 0.990] | 1.000 [0.999, 1.000] | 1.149 [1.138, 1.160] | 0.953 | 0.953 |
| 0.45 | 220.2 | 0 | 3.40 | 0.882 [0.876, 0.888] | 0.903 [0.897, 0.909] | 0.907 [0.900, 0.912] | 1.133 [1.125, 1.141] | 0.977 [0.967, 0.986] | 0.996 [0.994, 0.999] | 1.090 [1.080, 1.100] | — | 0.910 |
| 0.55 | 139.8 | 5 | 10.86 | 1.294 [1.278, 1.312] | 1.507 [1.489, 1.526] | 0.693 [0.689, 0.698] | 0.951 [0.943, 0.958] | 0.859 [0.845, 0.874] | 2.173 [2.150, 2.198] | 1.598 [1.576, 1.622] | — | 0.693 |
| 0.65 | 158.3 | 0 | 11.33 | 1.346 [1.337, 1.356] | 1.595 [1.582, 1.607] | 0.745 [0.740, 0.749] | 0.760 [0.755, 0.764] | 0.844 [0.835, 0.853] | 2.142 [2.127, 2.155] | 1.663 [1.646, 1.679] | 1.574 | 0.743 |
| 0.80 | 169.9 | 0 | 3.38 | 0.759 [0.754, 0.764] | 0.791 [0.786, 0.796] | 0.791 [0.786, 0.796] | 0.793 [0.788, 0.798] | 0.960 [0.951, 0.969] | 1.000 [0.998, 1.003] | 0.938 [0.928, 0.946] | 0.789 | 0.788 |

**Linear map with the filter's knowledge.** Linear mean annual ΔV over the
survey phases: knowledge error with the survey covariance of each tracking
schedule (matched), with the apolune covariance of continuous tracking held
at every phase (constant), and Davis et al. (2022)'s injected error displacing
the spacecraft (from the first table).

| φ | TA (°) | constant | matched, continuous 24 h | matched, continuous 4 h | matched, perilune gap | matched, three passes | Davis 2022 injected |
|---|---|---|---|---|---|---|---|
| 0.00 | 180.0 | 0.838 | 0.838 | 0.838 | 0.838 | 0.839 | 0.832 |
| 0.05 | 182.3 | 0.855 | 0.855 | 0.855 | 0.855 | 0.855 | 0.848 |
| 0.10 | 184.7 | 0.871 | 0.871 | 0.871 | 0.871 | 0.872 | 0.863 |
| 0.15 | 187.3 | 0.887 | 0.887 | 0.887 | 0.888 | 0.888 | 0.879 |
| 0.20 | 190.1 | 0.904 | 0.904 | 0.904 | 0.904 | 0.905 | 0.896 |
| 0.25 | 193.4 | 0.921 | 0.921 | 0.921 | 0.921 | 0.922 | 0.914 |
| 0.30 | 197.1 | 0.938 | 0.938 | 0.938 | 0.938 | 0.939 | 0.933 |
| 0.35 | 201.7 | 0.953 | 0.953 | 0.953 | 0.953 | 0.954 | 0.956 |
| 0.40 | 208.1 | 0.959 | 0.959 | 0.959 | 0.959 | 0.959 | 0.990 |
| 0.60 | 151.9 | 0.724 | 1.606 | 0.730 | 1.605 | 1.605 | 0.764 |
| 0.65 | 158.3 | 0.743 | 1.574 | 0.744 | 1.671 | 1.593 | 0.758 |
| 0.70 | 162.9 | 0.759 | 0.778 | 0.759 | 1.718 | 0.782 | 0.766 |
| 0.75 | 166.6 | 0.774 | 0.777 | 0.773 | 1.761 | 0.794 | 0.777 |
| 0.80 | 169.9 | 0.788 | 0.789 | 0.788 | 1.805 | 0.792 | 0.789 |
| 0.85 | 172.7 | 0.804 | 0.804 | 0.804 | 0.806 | 0.805 | 0.803 |

*commit 41aaa5f; Julia 1.12.3, 12 threads; HaloKeeping 0.1.0-DEV, OrbitalMechanics 1.0.0@98a43ae, LiouvilleMixtures 0.1.0-DEV@fdb1b23, EstimationToolkit 0.9.1@9337396, OrdinaryDiffEqVerner 2.4.2; seeds 1-1000; run time 15771 s for 53000 trials run now, 0 more loaded from checkpoints; 2026-12-17 19:12*

