## x-axis crossing at Davis et al.'s high navigation level

x-axis crossing control in the setup of the comparison with Davis et al. (2017):
SRP with a modelled nominal, 0.3 mm/s execution error in a random direction,
0.15 cm/s minimum maneuver, navigation error displacing the spacecraft after
targeting. Navigation and insertion errors at their high level, 100 km and
100 cm/s (3σ). 50 revolutions. Annual ΔV in m/s per year with 95% bootstrap
intervals; failed trials are counted and left out of the statistics. Davis et
al. (AAS 17-269, Table 7, p. 11) report, for rp = 3233 km and 500 trials: mean
20.13, σ 7.83, max 49.53, min 13.64, 0.6% failed.

The last row is the earlier version of the targeter, which rejected any
converged burn above 2 m/s instead of checking the orbit. It is shown on the
first 200 seeds only.

| reading of navigation 3σ | spurious-root rejection | trials | failed (targeting / escaped) | mean [95% CI] | median | σ | p99 [95% CI] | largest burn (m/s) | ratio of means to 20.13 |
|---|---|---|---|---|---|---|---|---|---|
| 3σ per axis | orbit check (current) | 1000 | 0 (0 / 0) | 46.69 [46.18, 47.19] | 46.26 | 8.09 | 68.38 [66.60, 70.70] | 9.37 | 2.32 |
| 3σ of the vector length | orbit check (current) | 1000 | 0 (0 / 0) | 25.63 [25.33, 25.92] | 25.07 | 4.81 | 39.23 [37.57, 42.26] | 9.87 | 1.27 |
| 3σ per axis | fixed 2 m/s bound (earlier version) | 200 | 195 (195 / 0) | 37.20 [34.44, 40.16] | 36.77 | 3.59 | 41.70 [36.69, 41.79] | 2.00 | 1.85 |

**Horizon that supplied the burn**, as a share of all revolutions, under the
per-axis reading of each level and the same setup (seeds 1 to 200). The
targeter tries 6.5 revolutions first and falls back to 4.5, 2.5 and 0.5 when the
corrector does not converge or its solution fails the orbit check.

| navigation | trials | revolutions | 6.5 | 4.5 | 2.5 | 0.5 | none (trial failed) |
|---|---|---|---|---|---|---|---|
| low (1 km, 1 cm/s) | 200 | 10000 | 99.2% | 0.8% | 0.0% | 0.0% | 0.0% |
| medium (10 km, 10 cm/s) | 200 | 10000 | 47.2% | 50.7% | 2.1% | 0.0% | 0.0% |
| high (100 km, 100 cm/s) | 200 | 10000 | 2.7% | 11.4% | 43.7% | 42.1% | 0.0% |

*commit 11a5c26+dirty; Julia 1.12.3, 10 threads; HaloKeeping 0.1.0-DEV, OrbitalMechanics 1.0.0@98a43ae, LiouvilleMixtures 0.1.0-DEV@fdb1b23, EstimationToolkit 0.9.1@9337396, OrdinaryDiffEqVerner 2.4.2; seeds 1-1000; run time 159 s for 0 trials run now, 2200 more loaded from checkpoints; 2026-12-07 04:30*

