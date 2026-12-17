"""
    HaloKeeping

Closed-loop stationkeeping analysis for the Earth-Moon 9:2 near-rectilinear halo
orbit (NRHO): navigation (injected errors or a filter processing simulated ground
tracking) and maneuver execution errors, linear covariance analysis checked
against nonlinear Monte Carlo, and attribution of annual ΔV to its sources.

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

using LinearAlgebra
using Random: AbstractRNG, Xoshiro, rand, randn
using Statistics: mean, quantile, std, var
using StaticArrays
using OrdinaryDiffEqVerner
using OrbitalMechanics: CR3BPSystem, EARTH_MOON, cr3bp_eom, cr3bp_jacobian
import OrbitalMechanics: jacobi_constant, monodromy, stability_index
import LiouvilleMixtures
import EstimationToolkit as ET
using LiouvilleMixtures: nrho_9_2, bootstrap, MCEstimate, propagate_tensors

export SYSTEM, SECONDS_PER_DAY, SYNODIC_MONTH_DAYS
export length_unit, time_unit, velocity_unit, acceleration_unit
export to_km, from_km, to_km_per_s, from_km_per_s, to_mm_per_s, from_mm_per_s
export to_days, from_days, synodic_period, nrho_9_2_period
export PROPAGATION_TOL, propagate, propagate_stm
export ReferenceOrbit, multiple_shooting, reference_orbit
export state_at, stm_between, stm_at, monodromy, monodromy_at
export floquet_multipliers, reciprocal_pairs, stability_index, jacobi_constant
export moon_distance, perilune_radius, apolune_radius, true_anomaly
export SOLAR_IRRADIANCE_1AU, SPEED_OF_LIGHT, SOLAR_PRESSURE_1AU
export GatesModel, gates_covariance, execution_error, execute
export RandomDirectionError, execution_covariance
export davis2022_execution_errors, davis2017_execution_errors
export sun_direction, SRPModel, srp_acceleration, sample_srp, davis2017_srp
export DesaturationModel, desaturation_times, desaturation_impulse, davis2022_desaturations
export ProcessNoise, sample_process_acceleration, process_noise_cov, davis2017_srp_process_noise
export B_VEL, Controller, NoControl, command, xz_crossing, same_orbit
export XAxisCrossing, perilune_horizon, xaxis_for_phase, FloquetMode, nearest_epoch, unstable_mode, LinearQuadratic, closed_loop_matrix
export OrbitTable, orbit_distance, simulate_noise_free
export Navigation, InjectedNavigation, InjectedCovariance, davis2017_navigation, MonteCarloSetup, run_trial, run_monte_carlo, summarize
export EARTH_ROTATION_RATE, EARTH_RADIUS_KM, DSN_COMPLEXES, GroundTracking, newman_davis_tracking
export station_state, elevation, range_and_rate, FilterNavigation
export section_projection, linear_gain, expected_norm, lincov_recursion, lincov, lincov_samples
export desaturation_cov, srp_error_response, linear_loop_samples, burn_map
export second_order_moments, reference_tensors
export saltelli_design, sobol_indices, pce_sobol, ishigami, ishigami_indices

include("units.jl")
include("dynamics.jl")
include("reference.jl")
include("disturbances.jl")
include("control.jl")
include("montecarlo.jl")
include("navigation.jl")
include("lincov.jl")
include("sensitivity.jl")

end # module
