# HaloKeeping.jl

Closed-loop stationkeeping analysis for the Earth-Moon 9:2 near-rectilinear halo
orbit, with navigation and maneuver execution errors, linear covariance analysis
checked against nonlinear Monte Carlo, and attribution of annual ΔV to its sources.

The package holds the 9:2 reference orbit, the error and disturbance models,
three stationkeeping controllers, a Monte Carlo harness, a navigation filter in
the loop, linear covariance analysis and variance-based sensitivity analysis.
It also places the maneuver anywhere along the orbit, every one or more
revolutions, with tracking tied to the orbit and a data cutoff before each
maneuver. The equations are on the Derivations page and every function on the
API page.

```@docs
HaloKeeping
```
