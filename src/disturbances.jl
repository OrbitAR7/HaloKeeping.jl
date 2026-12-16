# =============================================================================
# Maneuver execution errors and disturbances
# =============================================================================
#
# Units and frame: every model stores nondimensional quantities (Earth-Moon CR3BP
# units, rotating frame). Constructors that take spacecraft data in SI units
# convert once, at construction, and say so. Random draws take an explicit
# `rng`; nothing here has global state.

# -----------------------------------------------------------------------------
# Physical constants
# -----------------------------------------------------------------------------

"""
Nominal total solar irradiance at 1 au [W/m²]: 1361, IAU 2015 Resolution B3
(Mamajek et al. 2015, arXiv:1510.07674, Table and Note 3; the Cycle 23 mean,
±1 W/m² at 2σ).
"""
const SOLAR_IRRADIANCE_1AU = 1361.0

"Speed of light in vacuum [m/s]. Exact by the SI definition of the metre."
const SPEED_OF_LIGHT = 299_792_458.0

"""
Solar radiation pressure on a perfect absorber at 1 au [N/m²]:
`SOLAR_IRRADIANCE_1AU / SPEED_OF_LIGHT` ≈ 4.540e-6.
"""
const SOLAR_PRESSURE_1AU = SOLAR_IRRADIANCE_1AU / SPEED_OF_LIGHT

# acceleration in m/s² to nondimensional
_from_m_per_s2(a, sys) = a / (1000 * acceleration_unit(sys))

# -----------------------------------------------------------------------------
# Gates execution-error model
# -----------------------------------------------------------------------------

"""
    GatesModel(σ1, σ2, σ3, σ4)

Maneuver execution error after Gates (1963), in the four-parameter form of Oguri
(ACC 2024, arXiv:2403.04062, eqs. 9–10). For a commanded impulse `u` with
direction `û = u/|u|`, the executed impulse is `u + δ` with `δ` zero-mean
Gaussian and covariance

    P(u) = σm² û ûᵀ + σp² (I − û ûᵀ),
    σm² = σ1² + σ2² |u|²   (magnitude: fixed σ1, proportional σ2),
    σp² = σ3² + σ4² |u|²   (pointing:  fixed σ3, proportional σ4).

`σ1` and `σ3` are nondimensional speeds; `σ2` is a fraction and `σ4` an angle in
radians (small-angle pointing error). A zero command is not executed and has no
error. Oguri builds the two pointing axes from the z axis; any orthonormal pair
perpendicular to `û` gives the same covariance, because both pointing axes have
the same variance, and the one used here stays defined for a burn along z.
"""
struct GatesModel
    σ1::Float64
    σ2::Float64
    σ3::Float64
    σ4::Float64
    function GatesModel(σ1, σ2, σ3, σ4)
        all(>=(0), (σ1, σ2, σ3, σ4)) || throw(ArgumentError("Gates parameters must be non-negative"))
        new(σ1, σ2, σ3, σ4)
    end
end

# an orthonormal pair perpendicular to the unit vector n
function _perpendicular_basis(n::SVector{3})
    a = abs(n[1]) < 0.9 ? SVector(1.0, 0.0, 0.0) : SVector(0.0, 1.0, 0.0)
    e1 = normalize(a - dot(a, n) * n)
    return e1, cross(n, e1)
end

function _gates_sigmas(m::GatesModel, unorm)
    σm = sqrt(m.σ1^2 + m.σ2^2 * unorm^2)
    σp = sqrt(m.σ3^2 + m.σ4^2 * unorm^2)
    return σm, σp
end

"""
    gates_covariance(model, u) -> SMatrix{3,3}

Covariance of the execution error for the commanded impulse `u`
(nondimensional), as defined in [`GatesModel`](@ref). Zero for `u = 0`.
"""
function gates_covariance(m::GatesModel, u::AbstractVector)
    v = SVector{3,Float64}(u)
    n = norm(v)
    n == 0 && return zero(SMatrix{3,3,Float64,9})
    û = v / n
    σm, σp = _gates_sigmas(m, n)
    Puu = û * û'
    return σm^2 * Puu + σp^2 * (SMatrix{3,3,Float64,9}(I) - Puu)
end

"""
    execution_error(model, u, rng) -> SVector{3}

One draw of the execution error `δ` for the commanded impulse `u`
(nondimensional): `δ = σm z₁ û + σp (z₂ e₁ + z₃ e₂)`, `zᵢ ~ N(0, 1)`. Zero for
`u = 0`.
"""
function execution_error(m::GatesModel, u::AbstractVector, rng::AbstractRNG)
    v = SVector{3,Float64}(u)
    n = norm(v)
    n == 0 && return zero(SVector{3,Float64})
    û = v / n
    e1, e2 = _perpendicular_basis(û)
    σm, σp = _gates_sigmas(m, n)
    return σm * randn(rng) * û + σp * (randn(rng) * e1 + randn(rng) * e2)
end

"""
    RandomDirectionError(magnitude)

An execution error of fixed `magnitude` (nondimensional speed) in a uniformly
random direction, added to every executed burn. Its covariance is
`magnitude² / 3 · I`. Davis et al. (AAS 17-269, p. 9, Table 2) list their fixed
execution error as "0.03 cm/s, fixed, random direction", while the other rows of
that table read "1σ, 0 mean, Gaussian"; this type is that reading.
"""
struct RandomDirectionError
    magnitude::Float64
    function RandomDirectionError(m::Real)
        m >= 0 || throw(ArgumentError("magnitude must be non-negative"))
        new(m)
    end
end

function execution_error(m::RandomDirectionError, u::AbstractVector, rng::AbstractRNG)
    norm(u) == 0 && return zero(SVector{3,Float64})
    return m.magnitude * normalize(SVector(randn(rng), randn(rng), randn(rng)))
end

"""
    execution_covariance(model, u) -> SMatrix{3,3}

Covariance of the execution error for the commanded impulse `u`: the Gates
covariance for a [`GatesModel`](@ref), `magnitude²/3 · I` for a
[`RandomDirectionError`](@ref). Zero for `u = 0`.
"""
execution_covariance(m::GatesModel, u::AbstractVector) = gates_covariance(m, u)
execution_covariance(m::RandomDirectionError, u::AbstractVector) =
    norm(u) == 0 ? zero(SMatrix{3,3,Float64,9}) : (m.magnitude^2 / 3) * SMatrix{3,3,Float64,9}(I)

"""
    execute(model, u, rng) -> SVector{3}

The executed impulse `u + execution_error(model, u, rng)`.
"""
execute(m::Union{GatesModel,RandomDirectionError}, u::AbstractVector, rng::AbstractRNG) =
    SVector{3,Float64}(u) + execution_error(m, u, rng)

"""
    davis2022_execution_errors(sys = SYSTEM) -> GatesModel

Execution errors of the Gateway baseline in Davis et al. (AAS 22-545, p. 2): 3σ
values of 1.5% in magnitude, 1° in direction, and a fixed 1.42 mm/s in a random
direction. Read here as 1σ values σ2 = 0.5%, σ4 = (1/3)°, and an isotropic
fixed part σ1 = σ3 = 1.42/3 mm/s. The paper does not say whether "3σ" for the
random-direction part refers to its magnitude or to each axis; per axis is
assumed.
"""
davis2022_execution_errors(sys::CR3BPSystem = SYSTEM) =
    GatesModel(from_mm_per_s(1.42 / 3, sys), 0.015 / 3, from_mm_per_s(1.42 / 3, sys), deg2rad(1 / 3))

"""
    davis2017_execution_errors(kind, sys = SYSTEM)

The execution-error models of Davis et al. (AAS 17-269, p. 9). The fixed model is
stated two ways in the paper, so both readings are available:
- `:fixed_uniform`: Table 2, "0.03 cm/s, fixed, random direction": a
  [`RandomDirectionError`](@ref) of magnitude 0.3 mm/s (per-axis rms 0.173 mm/s).
- `:fixed_gaussian`: the linear covariance paragraph, "maneuver execution error
  magnitude of 0.03 cm/s (3σ)": isotropic Gaussian, read as per-axis 1σ of
  0.1 mm/s (a [`GatesModel`](@ref) with σ1 = σ3).
- `:percent`: Table 2, 1% (1σ) of the magnitude (σ2 = 0.01).
"""
function davis2017_execution_errors(kind::Symbol, sys::CR3BPSystem = SYSTEM)
    kind === :fixed_uniform && return RandomDirectionError(from_mm_per_s(0.3, sys))
    kind === :fixed_gaussian && return GatesModel(from_mm_per_s(0.1, sys), 0.0, from_mm_per_s(0.1, sys), 0.0)
    kind === :percent && return GatesModel(0.0, 0.01, 0.0, 0.0)
    throw(ArgumentError("kind must be :fixed_uniform, :fixed_gaussian or :percent"))
end

# -----------------------------------------------------------------------------
# Solar radiation pressure
# -----------------------------------------------------------------------------

"""
    sun_direction(t, sun_angle = 0.0; sys = SYSTEM) -> SVector{3}

Unit vector towards the Sun in the Earth-Moon rotating frame at nondimensional
time `t`. The Sun is taken to lie in the Earth-Moon plane (the 5.1° tilt of the
lunar orbit to the ecliptic is neglected) and infinitely far away (the parallax
of the Earth-Moon system, under 0.3°, is neglected). Seen from the rotating
frame it turns clockwise once per synodic month:
`θ(t) = sun_angle − 2π t / synodic_period(sys)`.

The synodic month here is the real one (29.53 d) converted with `t*`. The model's
own frame turns once per `2π t*` = 27.28 d, not the real sidereal month of 27.32
d, so a synodic rate consistent with the model would be about 0.14% faster. Over
a year that would turn the Sun by about 6° more. The SRP force does not change
in size, and SRP contributes about 0.3% of the annual ΔV of x-axis crossing
control at Davis et al.'s low navigation error, so the choice does not affect any
reported result. The real month is kept because the 9:2 period is defined from
it too.
"""
function sun_direction(t::Real, sun_angle::Real = 0.0; sys::CR3BPSystem = SYSTEM)
    θ = sun_angle - 2π * t / synodic_period(sys)
    s, c = sincos(θ)
    return SVector(c, s, 0.0)
end

"""
    SRPModel(k, sun_angle, sys)
    SRPModel(; cr, area_m2, mass_kg, sun_angle = 0.0, sys = SYSTEM)

Cannonball solar radiation pressure: acceleration `−k ŝ(t)`, away from the Sun,
with `ŝ` from [`sun_direction`](@ref) and `k` constant (nondimensional) because
the Sun's distance is taken as 1 au throughout.

The keyword form converts spacecraft data at construction:
`k = SOLAR_PRESSURE_1AU · cr · area_m2 / mass_kg` [m/s²], then to nondimensional
units. `cr` is the reflectivity coefficient (1 for a perfect absorber).
"""
struct SRPModel
    k::Float64
    sun_angle::Float64
    system::CR3BPSystem
end

SRPModel(; cr::Real, area_m2::Real, mass_kg::Real, sun_angle::Real = 0.0, sys::CR3BPSystem = SYSTEM) =
    SRPModel(_from_m_per_s2(SOLAR_PRESSURE_1AU * cr * area_m2 / mass_kg, sys), sun_angle, sys)

"""
    srp_acceleration(model, t) -> SVector{3}

Nondimensional SRP acceleration at nondimensional time `t`. Depends on time
only, so it can be passed to [`propagate`](@ref) as
`accel = t -> srp_acceleration(model, t)`.
"""
srp_acceleration(m::SRPModel, t::Real) = -m.k * sun_direction(t, m.sun_angle; sys = m.system)

"""
    sample_srp(model, rng; σ_cr, σ_area) -> SRPModel

A truth SRP model for one Monte Carlo run: `k (1 + σ_cr z₁)(1 + σ_area z₂)`,
`zᵢ ~ N(0, 1)`, with `σ_cr` and `σ_area` relative 1σ errors of the reflectivity
coefficient and the area. Drawn once per run and held constant.
"""
function sample_srp(m::SRPModel, rng::AbstractRNG; σ_cr::Real, σ_area::Real)
    f = (1 + σ_cr * randn(rng)) * (1 + σ_area * randn(rng))
    return SRPModel(m.k * f, m.sun_angle, m.system)
end

"""
    davis2017_srp(; sun_angle = 0.0, sys = SYSTEM) -> (model, σ_cr, σ_area)

Gateway-like SRP of Davis et al. (AAS 17-269, p. 9): mass 25 848 kg, area 50 m²,
nominal reflectivity coefficient 2, with 1σ errors of 10% on the coefficient and
5% on the area. The area-to-mass ratio is 1.93e-3 m²/kg. (Davis et al., AAS
22-545, give no nominal coefficient, and their area-to-mass ratio and SRP errors
disagree between text and table: the text on p. 2 gives 0.02 m²/kg with 3σ errors
of 15% in area and 30% in the coefficient, while Table 1 on p. 3 gives 0.01 m²/kg
with 30% in area and 15% in the coefficient.)
"""
davis2017_srp(; sun_angle::Real = 0.0, sys::CR3BPSystem = SYSTEM) =
    (model = SRPModel(; cr = 2.0, area_m2 = 50.0, mass_kg = 25_848.0, sun_angle, sys),
     σ_cr = 0.10, σ_area = 0.05)

# -----------------------------------------------------------------------------
# Momentum-desaturation impulses
# -----------------------------------------------------------------------------

"""
    DesaturationModel(phases, σ)

Small translational impulses left over from momentum-wheel desaturations, at fixed
orbital phases each revolution. `phases` are fractions of the period in `[0, 1)`,
measured from apolune: in [`run_trial`](@ref), from each maneuver at the
spacecraft's own apolune crossing; on the reference's clock in
[`desaturation_times`](@ref). Each impulse is
isotropic Gaussian with per-axis standard deviation `σ` (nondimensional speed).
"""
struct DesaturationModel
    phases::Vector{Float64}
    σ::Float64
    function DesaturationModel(phases::AbstractVector, σ::Real)
        all(p -> 0 <= p < 1, phases) || throw(ArgumentError("phases must lie in [0, 1)"))
        σ >= 0 || throw(ArgumentError("σ must be non-negative"))
        new(sort(collect(float.(phases))), σ)
    end
end

"""
    desaturation_times(model, period, t1, t2) -> Vector{Float64}

Epochs of the desaturation impulses in `[t1, t2)` for an orbit of the given
`period`, in increasing order (nondimensional time).
"""
function desaturation_times(m::DesaturationModel, period::Real, t1::Real, t2::Real)
    t2 >= t1 || throw(ArgumentError("need t2 ≥ t1"))
    ts = Float64[]
    for k in floor(Int, t1 / period):ceil(Int, t2 / period)
        for p in m.phases
            t = (k + p) * period
            t1 <= t < t2 && push!(ts, t)
        end
    end
    return ts
end

"""
    desaturation_impulse(model, rng) -> SVector{3}

One desaturation impulse: isotropic Gaussian, per-axis 1σ `model.σ`.
"""
desaturation_impulse(m::DesaturationModel, rng::AbstractRNG) = m.σ * SVector(randn(rng), randn(rng), randn(rng))

"""
    davis2022_desaturations(sys = SYSTEM) -> DesaturationModel

Desaturations of the Gateway baseline in Davis et al. (AAS 22-545, p. 2): four per
revolution, "once near apolune prior to OM burns, and the rest centered around
perilune", each a 3σ of 1 cm/s in a random direction. The paper gives no exact
timing; phases 0.98 (just before an apolune burn at phase 0) and 0.48, 0.50,
0.52 around perilune are assumed, with a per-axis 1σ of 1/3 cm/s.
"""
davis2022_desaturations(sys::CR3BPSystem = SYSTEM) =
    DesaturationModel([0.48, 0.50, 0.52, 0.98], from_mm_per_s(10 / 3, sys))

# -----------------------------------------------------------------------------
# White process acceleration
# -----------------------------------------------------------------------------

"""
    ProcessNoise(q)
    ProcessNoise(; q_m2_per_s3, sys = SYSTEM)

Zero-mean white acceleration, independent on each axis, with power spectral
density `q` per axis (nondimensional: length² / time³). The keyword form converts
from m²/s³: `q / (1e6 · l*² / t*³)`.
"""
struct ProcessNoise
    q::Float64
    function ProcessNoise(q::Real)
        q >= 0 || throw(ArgumentError("q must be non-negative"))
        new(q)
    end
end

ProcessNoise(; q_m2_per_s3::Real, sys::CR3BPSystem = SYSTEM) =
    ProcessNoise(q_m2_per_s3 / (1e6 * length_unit(sys)^2 / time_unit(sys)^3))

"""
    sample_process_acceleration(noise, Δt, rng) -> SVector{3}

A constant acceleration to hold over one interval of length `Δt`, with per-axis
variance `q / Δt`. As `Δt → 0` the resulting state covariance converges to that
of the white acceleration ([`process_noise_cov`](@ref)).
"""
function sample_process_acceleration(n::ProcessNoise, Δt::Real, rng::AbstractRNG)
    Δt > 0 || throw(ArgumentError("Δt must be positive"))
    return sqrt(n.q / Δt) * SVector(randn(rng), randn(rng), randn(rng))
end

function _eom_cov(u::SVector{42,T}, p, t) where {T}
    μ, q = p
    x = SVector{6,T}(ntuple(i -> u[i], Val(6)))
    P = SMatrix{6,6,T,36}(ntuple(i -> u[6+i], Val(36)))
    A = cr3bp_jacobian(x, μ)
    Bq = SMatrix{6,6,T,36}(Diagonal(SVector(0, 0, 0, q, q, q)))
    return vcat(cr3bp_eom(x, μ), vec(A * P + P * A' + Bq))
end

"""
    process_noise_cov(noise, x0, t; sys = SYSTEM) -> SMatrix{6,6}

State covariance accumulated over `[0, t]` (`t > 0`) by the white acceleration
along the trajectory from `x0`:

    Q(t) = ∫₀ᵗ Φ(t, τ) B q Bᵀ Φ(t, τ)ᵀ dτ,   B = [0; I₃],

obtained by integrating `Q̇ = A Q + Q Aᵀ + B q Bᵀ`, `Q(0) = 0`, together with the
state (Vern9, tolerances `PROPAGATION_TOL`). Nondimensional.
"""
function process_noise_cov(n::ProcessNoise, x0::AbstractVector, t::Real; sys::CR3BPSystem = SYSTEM)
    t > 0 || throw(ArgumentError("t must be positive"))
    u0 = vcat(SVector{6,Float64}(x0), zero(SVector{36,Float64}))
    u = _solve(_eom_cov, u0, t, (sys.μ, n.q), PROPAGATION_TOL, PROPAGATION_TOL, "process_noise_cov")
    Q = SMatrix{6,6,Float64,36}(ntuple(i -> u[6+i], Val(36)))
    return (Q + Q') / 2
end

"""
    davis2017_srp_process_noise(sys = SYSTEM) -> ProcessNoise

The process-noise equivalent of SRP mismodelling used in the linear covariance
analysis of Davis et al. (AAS 17-269, p. 10, Table 4): 3.0444e-16 m²/s³ per axis
(1σ).
"""
davis2017_srp_process_noise(sys::CR3BPSystem = SYSTEM) = ProcessNoise(; q_m2_per_s3 = 3.0444e-16, sys)
