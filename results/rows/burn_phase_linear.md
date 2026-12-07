## x-axis crossing against tuned LQ by burn phase (linear analysis)

Mean annual ΔV (m/s per year) from the linear covariance recursion for one
maneuver per revolution at phase φ after apolune (perilune is 0.5, which has no
y = const crossing to time the maneuver on and is left out). x-axis crossing
targets the perilune crossing six or seven revolutions ahead; the phase-free LQ
weights are re-tuned at each phase. Davis et al. (2017) low and medium
navigation error read per axis, their procedure, fixed Gaussian execution
error, 50 revolutions, no SRP, no minimum maneuver. Linear analysis only: the
Monte Carlo harness maneuvers at apolune.


**low (1 km, 1 cm/s).**

| burn phase | x-axis crossing | Floquet mode | tuned LQ | tuned σ_r (km), σ_v (mm/s) | x-axis / LQ | x-axis / Floquet |
|---|---|---|---|---|---|---|
| 0.00 | 0.3548 | 0.3551 | 0.3149 | 1000, 1e+09 | 1.127 | 0.999 |
| 0.10 | 0.3529 | 0.3529 | 0.3130 | 1000, 1e+09 | 1.128 | 1.000 |
| 0.20 | 0.3522 | 0.3521 | 0.3123 | 1000, 1e+09 | 1.128 | 1.000 |
| 0.30 | 0.3557 | 0.3556 | 0.3169 | 1000, 1e+09 | 1.122 | 1.000 |
| 0.40 | 0.3962 | 0.3967 | 0.3923 | 300, 1e+09 | 1.010 | 0.999 |
| 0.45 | 0.5765 | 0.5781 | 0.5283 | 3000, 100000 | 1.091 | 0.997 |
| 0.55 | 0.5653 | 0.5633 | 0.5152 | 3000, 100000 | 1.097 | 1.004 |
| 0.60 | 0.3997 | 0.3995 | 0.3655 | 1e+09, 10000 | 1.094 | 1.000 |
| 0.70 | 0.3671 | 0.3676 | 0.3271 | 1000, 1e+09 | 1.122 | 0.999 |
| 0.80 | 0.3610 | 0.3617 | 0.3208 | 1000, 1e+09 | 1.125 | 0.998 |
| 0.90 | 0.3575 | 0.3580 | 0.3175 | 1000, 1e+09 | 1.126 | 0.999 |

**medium (10 km, 10 cm/s).**

| burn phase | x-axis crossing | Floquet mode | tuned LQ | tuned σ_r (km), σ_v (mm/s) | x-axis / LQ | x-axis / Floquet |
|---|---|---|---|---|---|---|
| 0.00 | 3.5470 | 3.5499 | 3.1478 | 1000, 1e+09 | 1.127 | 0.999 |
| 0.10 | 3.5275 | 3.5281 | 3.1286 | 1000, 1e+09 | 1.128 | 1.000 |
| 0.20 | 3.5203 | 3.5192 | 3.1222 | 1000, 1e+09 | 1.128 | 1.000 |
| 0.30 | 3.5558 | 3.5551 | 3.1678 | 1000, 1e+09 | 1.122 | 1.000 |
| 0.40 | 3.9608 | 3.9656 | 3.9218 | 300, 1e+09 | 1.010 | 0.999 |
| 0.45 | 5.7647 | 5.7806 | 5.2821 | 3000, 100000 | 1.091 | 0.997 |
| 0.55 | 5.6526 | 5.6321 | 5.1514 | 3000, 100000 | 1.097 | 1.004 |
| 0.60 | 3.9960 | 3.9940 | 3.6541 | 1e+09, 10000 | 1.094 | 1.000 |
| 0.70 | 3.6695 | 3.6748 | 3.2703 | 1000, 1e+09 | 1.122 | 0.999 |
| 0.80 | 3.6091 | 3.6154 | 3.2070 | 1000, 1e+09 | 1.125 | 0.998 |
| 0.90 | 3.5737 | 3.5788 | 3.1736 | 1000, 1e+09 | 1.126 | 0.999 |

*commit 11a5c26+dirty; Julia 1.12.3, 1 threads; HaloKeeping 0.1.0-DEV, OrbitalMechanics 1.0.0@98a43ae, LiouvilleMixtures 0.1.0-DEV@fdb1b23, EstimationToolkit 0.9.1@9337396, OrdinaryDiffEqVerner 2.4.2; seeds none (linear analysis); run time 28 s for 0 trials run now, 0 more loaded from checkpoints; 2026-12-07 02:12*

