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

The first two do not hold the phase along the orbit; the third does, and it pays
for it (see the derivations).

Planned: injected and filter-based navigation errors, linear covariance analysis,
Monte Carlo, and Sobol sensitivity indices.

## Findings

None yet.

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
