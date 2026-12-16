## Annual ΔV by controller and error set

Annual stationkeeping ΔV (m/s per year) of four controllers on the CR3BP 9:2 NRHO,
50 revolutions, one maneuver per revolution at apolune, 1000 trials per row
(seeds 1 to 1000), 95% bootstrap intervals. Error sets as in
scripts/controller_comparison.jl: Davis et al. (2017) low and medium navigation
error (3σ read per axis) with their fixed execution error, and the Gateway
baseline of Davis et al. (2022) with desaturations. Navigation error displaces
the spacecraft after targeting (their procedure); 0.15 cm/s minimum maneuver; no
SRP. The LQ weights were tuned on seeds 1001 to 1200 (next table).

| error set | controller | failed | mean [95% CI] | median | p99 [95% CI] | largest distance from the orbit, p99 (km) |
|---|---|---|---|---|---|---|
| Davis 2017 low (1 km, 1 cm/s) | x-axis crossing | 0 of 1000 | 0.350 [0.348, 0.353] | 0.349 | 0.447 [0.434, 0.459] | 29 |
| Davis 2017 low (1 km, 1 cm/s) | Floquet mode | 0 of 1000 | 0.350 [0.348, 0.353] | 0.349 | 0.449 [0.441, 0.460] | 29 |
| Davis 2017 low (1 km, 1 cm/s) | LQ, phase-free (tuned) | 0 of 1000 | 0.313 [0.310, 0.316] | 0.309 | 0.425 [0.417, 0.448] | 23 |
| Davis 2017 low (1 km, 1 cm/s) | LQ, phase-holding (tuned) | 0 of 1000 | 0.312 [0.309, 0.314] | 0.309 | 0.424 [0.413, 0.437] | 23 |
| Davis 2017 medium (10 km, 10 cm/s) | x-axis crossing | 0 of 1000 | 3.759 [3.724, 3.797] | 3.686 | 5.764 [5.516, 6.049] | 371 |
| Davis 2017 medium (10 km, 10 cm/s) | Floquet mode | 0 of 1000 | 3.557 [3.533, 3.582] | 3.527 | 4.491 [4.401, 4.553] | 288 |
| Davis 2017 medium (10 km, 10 cm/s) | LQ, phase-free (tuned) | 0 of 1000 | 3.152 [3.125, 3.178] | 3.135 | 4.214 [4.073, 4.459] | 231 |
| Davis 2017 medium (10 km, 10 cm/s) | LQ, phase-holding (tuned) | 0 of 1000 | 3.374 [3.339, 3.417] | 3.329 | 4.732 [4.416, 5.063] | 222 |
| Davis 2022 Gateway baseline (1.5 km, 0.8 cm/s, desaturations) | x-axis crossing | 0 of 1000 | 0.829 [0.824, 0.835] | 0.830 | 1.031 [1.020, 1.050] | 146 |
| Davis 2022 Gateway baseline (1.5 km, 0.8 cm/s, desaturations) | Floquet mode | 0 of 1000 | 0.831 [0.826, 0.837] | 0.830 | 1.045 [1.030, 1.071] | 144 |
| Davis 2022 Gateway baseline (1.5 km, 0.8 cm/s, desaturations) | LQ, phase-free (tuned) | 0 of 1000 | 0.732 [0.726, 0.739] | 0.729 | 0.969 [0.956, 0.998] | 137 |
| Davis 2022 Gateway baseline (1.5 km, 0.8 cm/s, desaturations) | LQ, phase-holding (tuned) | 0 of 1000 | 1.228 [1.201, 1.255] | 1.139 | 2.743 [2.433, 3.381] | 96 |

*commit a42bd63; Julia 1.12.3, 12 threads; HaloKeeping 0.1.0-DEV, OrbitalMechanics 1.0.0@98a43ae, LiouvilleMixtures 0.1.0-DEV@fdb1b23, EstimationToolkit 0.9.1@9337396, OrdinaryDiffEqVerner 2.4.2; seeds 1-1000 (tuning 1001-1200); run time 1871 s for 104400 trials run now, 0 more loaded from checkpoints; 2026-12-16 17:34*

