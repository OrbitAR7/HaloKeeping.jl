## Comparison with Davis et al. (2017): x-axis crossing control, quiet spacecraft

Annual stationkeeping ΔV of x-axis crossing control (horizon 6.5 revolutions,
fallbacks 4.5, 2.5, 0.5; one maneuver per revolution at apolune; 0.15 cm/s
minimum maneuver) on the CR3BP 9:2 NRHO, 50 revolutions, 1000 trials per row with
seeds 1 to 1000. Truth: CR3BP plus cannonball SRP (25 848 kg, 50 m², Cr 2; Cr error
10% per trial, area error 5% per maneuver, 1σ). The targeter models nominal SRP.
Values in m/s per year; intervals are 95% percentile bootstrap (2000 replicates).
Failed trials are counted, and left out of the statistics. The targeter accepts
a converged burn only if the orbit it predicts stays like the reference up to
the target, and otherwise falls back to a shorter horizon (see `XAxisCrossing`).
Without such a check, about 1% of medium-error trials under the per-axis reading
accepted a spurious 6 to 40 m/s solution and left the orbit. How often each
horizon is used is tabulated in the row "x-axis crossing at Davis et al.'s high
navigation level".
"Davis" is Table 7 of Davis et al. (AAS 17-269), rp = 3233 km, 500 trials.

| navigation | reading of navigation 3σ | fixed execution error | navigation mode | failed | mean [95% CI] | median | σ | p99 [95% CI] | Davis mean (σ) | ratio of means |
|---|---|---|---|---|---|---|---|---|---|---|
| low (1 km, 1 cm/s) | 3σ per axis | 0.3 mm/s, random direction | truth displaced (paper) | 0 of 1000 | 0.354 [0.351, 0.356] | 0.352 | 0.040 | 0.449 [0.440, 0.463] | 0.19 (0.05) | 1.86 |
| low (1 km, 1 cm/s) | 3σ per axis | Gaussian, 0.1 mm/s per axis | truth displaced (paper) | 0 of 1000 | 0.351 [0.348, 0.354] | 0.349 | 0.039 | 0.455 [0.433, 0.459] | 0.19 (0.05) | 1.85 |
| low (1 km, 1 cm/s) | 3σ of the vector length | 0.3 mm/s, random direction | truth displaced (paper) | 0 of 1000 | 0.203 [0.201, 0.205] | 0.202 | 0.024 | 0.267 [0.258, 0.276] | 0.19 (0.05) | 1.07 |
| low (1 km, 1 cm/s) | 3σ of the vector length | Gaussian, 0.1 mm/s per axis | truth displaced (paper) | 0 of 1000 | 0.203 [0.201, 0.204] | 0.203 | 0.024 | 0.261 [0.256, 0.270] | 0.19 (0.05) | 1.07 |
| medium (10 km, 10 cm/s) | 3σ per axis | 0.3 mm/s, random direction | truth displaced (paper) | 0 of 1000 | 3.750 [3.715, 3.788] | 3.682 | 0.591 | 5.884 [5.481, 6.143] | 1.88 (0.45) | 1.99 |
| medium (10 km, 10 cm/s) | 3σ per axis | Gaussian, 0.1 mm/s per axis | truth displaced (paper) | 0 of 1000 | 3.753 [3.718, 3.792] | 3.686 | 0.600 | 5.834 [5.480, 6.198] | 1.88 (0.45) | 2.00 |
| medium (10 km, 10 cm/s) | 3σ of the vector length | 0.3 mm/s, random direction | truth displaced (paper) | 0 of 1000 | 2.089 [2.074, 2.103] | 2.074 | 0.241 | 2.662 [2.622, 2.770] | 1.88 (0.45) | 1.11 |
| medium (10 km, 10 cm/s) | 3σ of the vector length | Gaussian, 0.1 mm/s per axis | truth displaced (paper) | 0 of 1000 | 2.093 [2.078, 2.107] | 2.084 | 0.238 | 2.666 [2.593, 2.758] | 1.88 (0.45) | 1.11 |
| low (1 km, 1 cm/s) | 3σ per axis | 0.3 mm/s, random direction | knowledge only | 0 of 1000 | 0.386 [0.383, 0.389] | 0.384 | 0.048 | 0.513 [0.494, 0.523] | 0.19 (0.05) | 2.03 |
| medium (10 km, 10 cm/s) | 3σ per axis | 0.3 mm/s, random direction | knowledge only | 0 of 1000 | 4.195 [4.148, 4.243] | 4.072 | 0.763 | 6.877 [6.440, 7.289] | 1.88 (0.45) | 2.23 |

**Agreement within a factor of two** (the acceptance criterion: ratio of means between 0.5 and 2;
the interval is the bootstrap interval of our mean divided by the paper's mean):

- low, 3σ per axis, 0.3 mm/s, random direction: ratio 1.86 [1.85, 1.87], within
- low, 3σ per axis, Gaussian, 0.1 mm/s per axis: ratio 1.85 [1.83, 1.86], within
- low, 3σ of the vector length, 0.3 mm/s, random direction: ratio 1.07 [1.06, 1.08], within
- low, 3σ of the vector length, Gaussian, 0.1 mm/s per axis: ratio 1.07 [1.06, 1.07], within
- medium, 3σ per axis, 0.3 mm/s, random direction: ratio 1.99 [1.98, 2.01], within, interval reaches the limit
- medium, 3σ per axis, Gaussian, 0.1 mm/s per axis: ratio 2.00 [1.98, 2.02], within, interval reaches the limit
- medium, 3σ of the vector length, 0.3 mm/s, random direction: ratio 1.11 [1.10, 1.12], within
- medium, 3σ of the vector length, Gaussian, 0.1 mm/s per axis: ratio 1.11 [1.11, 1.12], within

**Verdict.** Within a factor of two under either reading of the paper's navigation "3σ". Under
the vector-length reading the agreement is within about 10% (ratios 1.07 and 1.11). That reading
was added after the per-axis results had been seen. Under the per-axis reading, which was chosen
first, the low-error case is at 1.86 and the medium-error case is at the limit, 1.99 (interval
1.98 to 2.01). Neither reading is taken as the verdict on its own; both are reported.

**Trend with navigation error** (medium over low, paper: 1.88/0.19 = 9.9):

- 3σ per axis, 0.3 mm/s, random direction: 10.6
- 3σ per axis, Gaussian, 0.1 mm/s per axis: 10.7
- 3σ of the vector length, 0.3 mm/s, random direction: 10.3
- 3σ of the vector length, Gaussian, 0.1 mm/s per axis: 10.3

**Assumptions, side by side.**

| | Davis et al. 2017 | here |
|---|---|---|
| truth dynamics | Sun, Earth, Moon, Jupiter (DE430), lunar gravity GRGM660PRIM 8×8, SRP | Earth-Moon CR3BP plus cannonball SRP |
| reference orbit | ephemeris NRHO labelled rp = 3233 km, epoch 9 Jan 2020 | CR3BP 9:2 NRHO, rp = 3249.3 km |
| targeting | single shooting, nominal force model | same scheme, CR3BP plus nominal SRP |
| target | vx = vx,ref at perilune 6.5 revolutions ahead; fallbacks 4.5, 2.5, 0.5 | same |
| navigation error | 3σ 1 km, 1 cm/s or 10 km, 10 cm/s, applied to the spacecraft state after targeting | same values, two readings of "3σ"; same procedure, and a knowledge-error variant |
| insertion error | same size as navigation, at apolune | same |
| execution error | fixed 0.03 cm/s random direction, or 1% of magnitude; which one Table 7 uses is not stated | fixed only, two readings |
| SRP | 25 848 kg, 50 m², Cr 2; 5% area, 10% Cr (1σ) | same; Sun in the Earth-Moon plane at 1 au, initial angle 0 |
| minimum maneuver | 0.15 cm/s | same |
| trials, length | 500, 50 revolutions | 1000, 50 revolutions |
| ΔV counted | total stationkeeping ΔV per trial, normalized by propagation time | commanded ΔV, normalized by time flown |

*commit 11a5c26+dirty; Julia 1.12.3, 10 threads; HaloKeeping 0.1.0-DEV, OrbitalMechanics 1.0.0@98a43ae, LiouvilleMixtures 0.1.0-DEV@fdb1b23, EstimationToolkit 0.9.1@9337396, OrdinaryDiffEqVerner 2.4.2; seeds 1-1000; run time 8 s for 0 trials run now, 10000 more loaded from checkpoints; 2026-12-07 04:31*

