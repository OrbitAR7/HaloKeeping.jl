# HaloKeeping.jl

Closed-loop stationkeeping analysis for the Earth-Moon 9:2 near-rectilinear halo
orbit, with navigation and maneuver execution errors, linear covariance analysis
checked against nonlinear Monte Carlo, and attribution of annual ΔV to its sources.

The package holds the 9:2 reference orbit, the error and disturbance models,
three stationkeeping controllers, a Monte Carlo harness, a navigation filter in
the loop, linear covariance analysis and variance-based sensitivity analysis.
The equations are on the Derivations page and every function on the API page.
Burn and measurement placement is not done yet.

```@docs
HaloKeeping
```
