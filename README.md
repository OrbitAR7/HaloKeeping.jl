# HaloKeeping.jl

[![CI](https://github.com/OrbitAR7/HaloKeeping.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/OrbitAR7/HaloKeeping.jl/actions/workflows/CI.yml)

Closed-loop stationkeeping on the Earth-Moon 9:2 near-rectilinear halo orbit
(NRHO), with navigation and maneuver execution errors. Linear covariance analysis
is validated against nonlinear Monte Carlo, and annual ΔV is attributed to its
sources.

**Status: under construction.** The unit system, the reference orbit, the error
and disturbance models and three controllers exist so far. There are no stationkeeping results yet, and nothing below should be read
as a finding.

## Problems

1. How does annual stationkeeping ΔV, in mean and 99th percentile, divide among
   navigation error, maneuver execution error, unmodelled accelerations and
   maneuver placement? A one-at-a-time linear covariance budget of mean annual ΔV
   by error source already exists for x-axis crossing control (Davis et al., AAS
   17-269, Table 5). What this repository adds is a variance-based (Sobol)
   attribution that includes interactions, the same attribution for the 99th
   percentile, and a check of the linear budget against Monte Carlo.
2. Where on the orbit should measurements and burns be placed, and how does that
   change when navigation error depends on orbit position?
3. How far is the standard x-axis crossing heuristic from a tuned linear-quadratic
   feedback policy under the same information?
4. Where does linear covariance analysis stop agreeing with nonlinear Monte Carlo?

## Methods

Built so far: the 9:2 NRHO reference orbit, seeded by single shooting from
[orbital-mechanics-jl](https://github.com/OrbitAR7/orbital-mechanics-jl) (through
[LiouvilleMixtures.jl](https://github.com/OrbitAR7/LiouvilleMixtures.jl)) and
refined by multiple shooting at the exact 9:2 period, with its state transition
matrix history and Floquet multipliers. Integration uses Vern9 at 1e-13. The
equations are in `docs/src/derivations.md`.

Error and disturbance models built so far:
- maneuver execution errors in the four-parameter Gates form (Oguri 2024);
- cannonball solar radiation pressure, with the Sun turning once per synodic
  month in the rotating frame;
- momentum-desaturation impulses;
- white process acceleration, with its covariance integrated along the orbit.

Parameter sets are taken from Davis et al. (AAS 17-269 and AAS 22-545), with every
reading of an ambiguous value stated in the derivations.

Controllers built so far, each tested without noise:
- x-axis crossing control as described by Davis et al. (2017);
- cancellation of the unstable Floquet mode;
- finite-horizon linear-quadratic control.

The first two do not hold the phase along the orbit; the third can, or not. With
its current placeholder weights it removes the whole deviation quickly and costs
four to seven times as much as the other two in the noise-free test, whether or
not it holds phase (see the derivations).

A Monte Carlo harness follows the procedure of Davis et al. (2017), with injected
navigation error and checkpointed, reproducible runs. Its comparison with their
published costs is in `results/summary.md`.

Linear covariance analysis of the same loop: the dispersion is propagated
between apolune crossings with the monodromy matrix and each controller's
linearized gain, and gives the exact mean of the annual ΔV for the
linear-Gaussian model and a budget by error source. It is checked against the
nonlinear Monte Carlo as the navigation error grows (`results/summary.md`).

Planned: filter-based navigation errors and Sobol sensitivity indices.

## Findings

Only the check against published results so far; the research questions are
not yet answered.

- **Agreement with Davis et al. (2017).** Annual ΔV of x-axis crossing control
  agrees with their Table 7 (3233 km orbit, quiet spacecraft) within a factor of
  two under either reading of their navigation "3σ" (1000 trials per case).
  - Read as the length of the error vector, the agreement is within about 10%:
    ratios 1.07 at low and 1.11 at medium navigation error. **This reading was
    added after the per-axis results had been seen.**
  - Read per axis (the reading chosen first), the ratios are 1.86 and 2.00, the
    latter with an interval of 1.98 to 2.02, at the limit.
  - Neither reading is taken as the verdict on its own.
  - The cost rises 10.3 to 10.7 times from low to medium navigation error,
    against 9.9 in the paper.
  - The different force models and other assumption differences are tabulated in
    `results/summary.md`.
- **A failure mode of x-axis crossing targeting.** Over a 6.5-revolution
  horizon the single-equation corrector can converge to a spurious 6 to 40 m/s
  burn that meets the target on a different orbit. Without a guard, about 1% of
  medium-error trials did so and were lost. The targeter now rejects converged
  burns above 2 m/s and falls back to a shorter horizon, as the paper's procedure
  does when a solve fails. No successful trial needed more than 0.84 m/s.

## Verification

The fast test suite runs on every push in CI, on Julia LTS and current stable. A
weekly full tier adds the slow statistical checks.

## Gaps

Everything beyond the reference orbit. For the reference orbit itself:

- The perilune radius is 3249.3 km, against "approximately 3233 km" in Davis et
  al. (AAS 17-269). That paper does not state its mass ratio or units, so the
  16 km difference is recorded, not tuned away. The 9:2 member of the CR3BP
  family depends on the characteristic time unit: with the units of JPL's
  periodic-orbit catalogue it has a perilune radius of 2936 km instead.
- Checked against JPL's Three-Body Periodic Orbits catalogue in nondimensional
  units, with JPL's mass ratio for the catalogue orbit and this package's mass
  ratio for its own orbit (see `docs/src/derivations.md` for which comparison
  uses which).

## Reproduce

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
```

No external data is used (see `data/MANIFEST.md`).
