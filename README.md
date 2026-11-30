# HaloKeeping.jl

[![CI](https://github.com/OrbitAR7/HaloKeeping.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/OrbitAR7/HaloKeeping.jl/actions/workflows/CI.yml)

Closed-loop stationkeeping on the Earth-Moon 9:2 near-rectilinear halo orbit
(NRHO), with navigation and maneuver execution errors. Linear covariance analysis
is validated against nonlinear Monte Carlo, and annual ΔV is attributed to its
sources.

**Status: under construction.** Only the package skeleton and unit system exist
so far. There are no results yet, and nothing below should be read as a finding.

## Problems

1. How does annual stationkeeping ΔV, in mean and 99th percentile, divide among
   navigation error, maneuver execution error, unmodelled accelerations and
   maneuver placement?
2. Where on the orbit should measurements and burns be placed, and how does that
   change when navigation error depends on orbit position?
3. How far is the standard x-axis crossing heuristic from a tuned linear-quadratic
   feedback policy under the same information?
4. Where does linear covariance analysis stop agreeing with nonlinear Monte Carlo?

## Methods

Planned: Earth-Moon circular restricted three-body truth and reference, impulsive
maneuvers, the Gates execution-error model, cannonball solar radiation pressure,
injected and filter-based navigation errors, x-axis crossing, Floquet-mode and
linear-quadratic controllers, linear covariance analysis, Monte Carlo, and Sobol
sensitivity indices.

## Findings

None yet.

## Verification

The fast test suite runs on every push in CI, on Julia LTS and current stable. A
weekly full tier adds the slow statistical checks.

## Gaps

Everything beyond the unit system.

## Reproduce

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
```

No external data is used (see `data/MANIFEST.md`).
