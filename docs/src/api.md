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
```
