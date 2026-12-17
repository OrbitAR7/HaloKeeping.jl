# API

## Units and constants

```@docs
SYSTEM
SECONDS_PER_DAY
SYNODIC_MONTH_DAYS
length_unit
time_unit
velocity_unit
acceleration_unit
to_km
from_km
to_km_per_s
from_km_per_s
to_mm_per_s
from_mm_per_s
to_days
from_days
synodic_period
nrho_9_2_period
```

## Propagation

```@docs
PROPAGATION_TOL
propagate
propagate_stm
```

## Reference orbit

```@docs
ReferenceOrbit
reference_orbit
multiple_shooting
state_at
stm_between
stm_at
monodromy(::ReferenceOrbit)
monodromy_at
floquet_multipliers
reciprocal_pairs
stability_index(::ReferenceOrbit)
jacobi_constant(::ReferenceOrbit)
moon_distance
perilune_radius
apolune_radius
true_anomaly
```

## Execution errors and disturbances

```@docs
SOLAR_IRRADIANCE_1AU
SPEED_OF_LIGHT
SOLAR_PRESSURE_1AU
GatesModel
gates_covariance
RandomDirectionError
execution_covariance
execution_error
execute
davis2022_execution_errors
davis2017_execution_errors
sun_direction
SRPModel
srp_acceleration
sample_srp
davis2017_srp
DesaturationModel
desaturation_times
desaturation_impulse
davis2022_desaturations
ProcessNoise
sample_process_acceleration
process_noise_cov
davis2017_srp_process_noise
```

## Controllers and the closed loop

```@docs
B_VEL
Controller
command
NoControl
xz_crossing
XAxisCrossing
perilune_horizon
xaxis_for_phase
same_orbit
nearest_epoch
FloquetMode
unstable_mode
LinearQuadratic
closed_loop_matrix
OrbitTable
orbit_distance
simulate_noise_free
```

## Monte Carlo

```@docs
Navigation
InjectedNavigation
InjectedCovariance
davis2017_navigation
MonteCarloSetup
run_trial
run_monte_carlo
summarize
```

## Navigation filter in the loop

```@docs
FilterNavigation
GroundTracking
newman_davis_tracking
DSN_COMPLEXES
EARTH_ROTATION_RATE
EARTH_RADIUS_KM
station_state
elevation
range_and_rate
```

## Linear covariance analysis

```@docs
section_projection
linear_gain
expected_norm
lincov_recursion
lincov
lincov_samples
burn_map
linear_loop_samples
desaturation_cov
srp_error_response
second_order_moments
reference_tensors
```

## Sensitivity analysis

```@docs
saltelli_design
sobol_indices
pce_sobol
ishigami
ishigami_indices
```
