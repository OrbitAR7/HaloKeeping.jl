"""
    HaloKeeping

Closed-loop stationkeeping analysis for the Earth-Moon 9:2 near-rectilinear halo
orbit (NRHO): navigation and maneuver execution errors, linear covariance analysis
checked against nonlinear Monte Carlo, and attribution of annual ΔV to its sources.

# Units and frames

Unless a docstring says otherwise, every function works in the nondimensional
units of the Earth-Moon circular restricted three-body problem (CR3BP):

- length: the Earth-Moon distance `l*` (km),
- time: `t*`, the time in which the primaries turn through one radian (s),
- frame: the rotating frame centred at the barycentre, with x from the Earth
  towards the Moon, z along the orbital angular momentum, and y completing the
  right-handed set. The Earth is at `(-μ, 0, 0)` and the Moon at `(1 - μ, 0, 0)`.

Dimensional values appear only at the edges, through the conversion functions in
`units.jl` ([`to_km`](@ref), [`from_km`](@ref) and their relatives). No function
takes a mix of dimensional and nondimensional arguments.

The system constants (gravitational parameters and `l*`) are those of
`OrbitalMechanics.EARTH_MOON` and are not redefined here.
"""
module HaloKeeping

using OrbitalMechanics: CR3BPSystem, EARTH_MOON

export SYSTEM, SECONDS_PER_DAY, SYNODIC_MONTH_DAYS
export length_unit, time_unit, velocity_unit, acceleration_unit
export to_km, from_km, to_km_per_s, from_km_per_s, to_mm_per_s, from_mm_per_s
export to_days, from_days, synodic_period, nrho_9_2_period

include("units.jl")

end # module
