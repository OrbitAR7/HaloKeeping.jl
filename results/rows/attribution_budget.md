## Budget of annual ΔV by error source on the Gateway baseline, linear and Monte Carlo

Mean and 99th-percentile annual ΔV (m/s per year) of x-axis crossing control on
the Gateway baseline of Davis et al. (AAS 22-545), each error source alone and
all together: navigation 1.5 km and 0.8 cm/s (3σ per axis), displacing the
spacecraft after targeting; insertion error of the same size; their execution
errors; four desaturations per revolution of 1 cm/s (3σ); SRP of a Gateway-like
spacecraft (10% Cr error per trial, 5% area error per maneuver, 1σ; the
targeter models nominal SRP; the linear analysis carries the errors as a
constant and a per-revolution bias). No minimum maneuver. 50 revolutions, maneuvers at
apolune. Linear: mean from the covariance recursion, 99th percentile from
20 000 runs of the linearized loop, desaturations through Φ(T, pT)B. Monte
Carlo: 1000 nonlinear trials per row, seeds 1 to 1000, 95% bootstrap intervals.
"Share" is the source's part of Σₖ E|uₖ|², which adds across sources (exactly,
apart from the proportional execution terms).

| source | linear mean | Monte Carlo mean [95% CI] | Monte Carlo / linear | linear p99 | Monte Carlo p99 [95% CI] | share of Σ E|u|² | failed |
|---|---|---|---|---|---|---|---|
| insertion error | 0.0046 | 0.0047 [0.0046, 0.0049] | 1.030 | 0.0125 | 0.0118 [0.0114, 0.0128] | 0.1% | 0 of 1000 |
| navigation, position | 0.2267 | 0.2283 [0.2269, 0.2298] | 1.007 | 0.2865 | 0.2837 [0.2785, 0.2908] | 7.5% | 0 of 1000 |
| navigation, velocity | 0.2538 | 0.2542 [0.2525, 0.2557] | 1.001 | 0.3199 | 0.3179 [0.3105, 0.3327] | 9.4% | 0 of 1000 |
| maneuver execution | 0.0451 | 0.0450 [0.0447, 0.0453] | 1.000 | — (note) | 0.0558 [0.0550, 0.0567] | 0.3% | 0 of 1000 |
| desaturations | 0.7542 | 0.7491 [0.7440, 0.7541] | 0.993 | 0.9553 | 0.9296 [0.9172, 0.9483] | 82.7% | 0 of 1000 |
| solar radiation pressure errors | 0.0248 | 0.0294 [0.0285, 0.0304] | 1.186 | 0.0717 | 0.0859 [0.0747, 0.0906] | 0.1% | 0 of 1000 |
| all together | 0.8324 | 0.8364 [0.8308, 0.8421] | 1.005 | 1.0509 | 1.0478 [1.0314, 1.0685] | 100.0% (sum of the rows above) | 0 of 1000 |

Note: with execution error alone, the sampled linear loop starts with no deviation, so it
commands nothing and executes nothing, and its 99th percentile is zero. The covariance
recursion counts the fixed execution error at every scheduled burn, and the Monte Carlo
targeter commands small nonzero burns from round-off, so their means agree.

SRP in the linear analysis: as a bias that holds over the run, as Monte Carlo draws it, 0.0248 m/s per
year; as Davis et al.'s (2017) white process-noise equivalent, 0.0010, 25 times less. Monte Carlo also
includes the deterministic cost of nominal SRP, which the linear model leaves out: 0.0078 m/s per year
with no errors at all (one run).

*commit 7c8830e; Julia 1.12.3, 12 threads; HaloKeeping 0.1.0-DEV, OrbitalMechanics 1.0.0@98a43ae, LiouvilleMixtures 0.1.0-DEV@fdb1b23, EstimationToolkit 0.9.1@9337396, OrdinaryDiffEqVerner 2.4.2; seeds 1-1000; run time 1495 s for 7000 trials run now, 0 more loaded from checkpoints; 2026-12-16 19:01*

