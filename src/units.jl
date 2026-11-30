# =============================================================================
# Units and time constants
# =============================================================================
#
# Nondimensional CR3BP units: length l* [km], time t* [s], so velocity l*/t*
# [km/s] and acceleration l*/t*² [km/s²]. Every conversion below takes the system
# as an optional last argument and defaults to SYSTEM.

"""
The Earth-Moon CR3BP used throughout: `OrbitalMechanics.EARTH_MOON`, built from
GM_EARTH = 398600.4418 km³/s², GM_MOON = 4902.800066 km³/s² and a mean Earth-Moon
distance of 384 400 km (constants as defined in OrbitalMechanics.jl, pinned
commit 98a43ae). The mass ratio is μ = GM_MOON / (GM_EARTH + GM_MOON) ≈ 0.0121506.
"""
const SYSTEM = EARTH_MOON

"Seconds in one day [s/day]. Exact by definition (SI day of 86 400 s)."
const SECONDS_PER_DAY = 86400.0

"""
Mean synodic month at J2000 [days]: 29.530588853, the constant term of the
expression attributed to Doggett (1992) in the *Explanatory Supplement to the
Astronomical Almanac*. Taken from a secondary source and not yet checked against
the primary one; the value 29.530588861 quoted from the lunar theory of Chapront,
Chapront-Touzé and Francou (2002) differs by 8e-9 days (0.7 ms), which changes the
9:2 NRHO period by less than 2e-10 days.
"""
const SYNODIC_MONTH_DAYS = 29.530588853

"""
    length_unit(sys = SYSTEM) -> Float64

The length that one nondimensional unit stands for [km]: the distance between the
primaries, `sys.l_star`.
"""
length_unit(sys::CR3BPSystem = SYSTEM) = sys.l_star

"""
    time_unit(sys = SYSTEM) -> Float64

The time that one nondimensional unit stands for [s]: `sys.t_star`, the time in
which the primaries turn through one radian, `√(l*³ / (GM₁ + GM₂))`.
"""
time_unit(sys::CR3BPSystem = SYSTEM) = sys.t_star

"""
    velocity_unit(sys = SYSTEM) -> Float64

One nondimensional unit of speed [km/s]: `l* / t*`.
"""
velocity_unit(sys::CR3BPSystem = SYSTEM) = sys.l_star / sys.t_star

"""
    acceleration_unit(sys = SYSTEM) -> Float64

One nondimensional unit of acceleration [km/s²]: `l* / t*²`.
"""
acceleration_unit(sys::CR3BPSystem = SYSTEM) = sys.l_star / sys.t_star^2

"""
    to_km(x, sys = SYSTEM)

Nondimensional length (scalar or array) to km.
"""
to_km(x, sys::CR3BPSystem = SYSTEM) = x .* length_unit(sys)

"""
    from_km(x_km, sys = SYSTEM)

Length in km (scalar or array) to nondimensional units.
"""
from_km(x, sys::CR3BPSystem = SYSTEM) = x ./ length_unit(sys)

"""
    to_km_per_s(v, sys = SYSTEM)

Nondimensional speed (scalar or array) to km/s.
"""
to_km_per_s(v, sys::CR3BPSystem = SYSTEM) = v .* velocity_unit(sys)

"""
    from_km_per_s(v_kms, sys = SYSTEM)

Speed in km/s (scalar or array) to nondimensional units.
"""
from_km_per_s(v, sys::CR3BPSystem = SYSTEM) = v ./ velocity_unit(sys)

"""
    to_mm_per_s(v, sys = SYSTEM)

Nondimensional speed (scalar or array) to mm/s, the unit in which stationkeeping
maneuvers and their execution errors are usually quoted.
"""
to_mm_per_s(v, sys::CR3BPSystem = SYSTEM) = v .* (velocity_unit(sys) * 1e6)

"""
    from_mm_per_s(v_mms, sys = SYSTEM)

Speed in mm/s (scalar or array) to nondimensional units.
"""
from_mm_per_s(v, sys::CR3BPSystem = SYSTEM) = v ./ (velocity_unit(sys) * 1e6)

"""
    to_days(t, sys = SYSTEM)

Nondimensional time (scalar or array) to days.
"""
to_days(t, sys::CR3BPSystem = SYSTEM) = t .* (time_unit(sys) / SECONDS_PER_DAY)

"""
    from_days(t_days, sys = SYSTEM)

Time in days (scalar or array) to nondimensional units.
"""
from_days(t, sys::CR3BPSystem = SYSTEM) = t ./ (time_unit(sys) / SECONDS_PER_DAY)

"""
    synodic_period(sys = SYSTEM) -> Float64

The mean synodic month ([`SYNODIC_MONTH_DAYS`](@ref)) in nondimensional time. In the
Earth-Moon rotating frame the Sun direction turns once, clockwise, in this time.
"""
synodic_period(sys::CR3BPSystem = SYSTEM) = from_days(SYNODIC_MONTH_DAYS, sys)

"""
    nrho_9_2_period(sys = SYSTEM) -> Float64

Target period of the 9:2 synodic-resonant NRHO, nondimensional: nine revolutions
in two synodic months, `(2/9) × synodic_period(sys)`, about 6.562 days. The
resonance definition follows Zimovan-Spreen, Howell and Davis (CMDA, 2020); see
docs/references.bib.
"""
nrho_9_2_period(sys::CR3BPSystem = SYSTEM) = (2 / 9) * synodic_period(sys)
