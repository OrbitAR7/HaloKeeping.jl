# =============================================================================
# Ground tracking and a navigation filter in the loop
# =============================================================================
#
# Units and frame: nondimensional Earth-Moon CR3BP, rotating frame, except where
# a name or docstring says otherwise. Tracking noise is given in metres and mm/s,
# and the filter works in scaled coordinates (km, mm/s and metres for the range
# bias), so that its covariance entries are of order one rather than 1e-16.
#
# Simplifications, stated once here and in the README:
# - the Earth's equator is taken to be the xy-plane of the rotating frame (the
#   real equator is inclined to the Moon's orbit by 18° to 29°);
# - measurements are instantaneous and geometric: no light time, troposphere or
#   ionosphere, and two-way range is treated as one-way;
# - the filter's dynamics are the truth's (CR3BP), apart from white process
#   noise; it knows the epochs of the desaturations and maneuvers, not their
#   errors.

"""Earth's rotation rate relative to the stars, ω⊕ (rad/s; IERS Conventions 2010, Table 1.1)."""
const EARTH_ROTATION_RATE = 7.292115e-5

"""Earth's equatorial radius (km; WGS 84)."""
const EARTH_RADIUS_KM = 6378.137

"""
Latitudes and east longitudes (degrees) of the three Deep Space Network
complexes, from the 70 m antennas DSS 14 (Goldstone), DSS 63 (Madrid) and DSS 43
(Canberra) (DSN Telecommunications Link Design Handbook 810-005, module 301),
rounded to 0.01°.
"""
const DSN_COMPLEXES = (goldstone = (35.43, 243.11), madrid = (40.43, 355.75), canberra = (-35.40, 148.98))

"""
    GroundTracking(; stations, σ_range_m, σ_rate_mm_s, σ_bias_m, passes,
                   interval, mask_deg = 10.0, perilune_gap = 0.0, cutoff = 0.0)

Range and range-rate from ground stations, in passes scheduled relative to the
spacecraft's apolune crossing at the start of each revolution (the maneuver,
when maneuvers are at apolune):

- `stations`: `(latitude, east longitude)` pairs in degrees;
- `σ_range_m`, `σ_rate_mm_s`: white measurement noise (1σ, metres and mm/s);
- `σ_bias_m`: a range bias drawn afresh for each pass and constant within it
  (1σ, metres); the filter estimates it, starting from this prior at each pass;
- `passes`: `(start, end)` of each pass as nondimensional times after the
  apolune crossing, in time order, all within one reference period;
- `interval`: spacing of the samples within a pass (nondimensional time);
- `mask_deg`: elevation mask;
- `perilune_gap`: no samples within this time (nondimensional) of perilune,
  taken as half a reference period after the apolune crossing;
- `cutoff`: no samples within this time (nondimensional) before a maneuver,
  the data cutoff for maneuver planning. Maneuver epochs are taken on the
  nominal schedule, `phase` periods after the apolune crossing.

Within a pass one station tracks at a time, chosen on the reference orbit: the
visible station that will see the longest unbroken run of samples. When it sets,
the next such station takes over, with a new range bias. Samples no station
sees are dropped.
"""
struct GroundTracking
    stations::Vector{SVector{2,Float64}}
    σ_range_m::Float64
    σ_rate_mm_s::Float64
    σ_bias_m::Float64
    passes::Vector{SVector{2,Float64}}
    interval::Float64
    mask::Float64
    perilune_gap::Float64
    cutoff::Float64
    function GroundTracking(; stations, σ_range_m::Real, σ_rate_mm_s::Real, σ_bias_m::Real,
                            passes, interval::Real, mask_deg::Real = 10.0, perilune_gap::Real = 0.0,
                            cutoff::Real = 0.0)
        σ_range_m > 0 && σ_rate_mm_s > 0 && σ_bias_m >= 0 ||
            throw(ArgumentError("measurement noise must be positive and the bias non-negative"))
        interval > 0 || throw(ArgumentError("interval must be positive"))
        isempty(stations) && throw(ArgumentError("need at least one station"))
        ps = [SVector{2,Float64}(p[1], p[2]) for p in passes]
        all(p -> 0 <= p[1] < p[2], ps) || throw(ArgumentError("each pass needs 0 ≤ start < end"))
        all(k -> ps[k][2] <= ps[k+1][1], 1:length(ps)-1) ||
            throw(ArgumentError("passes must be in time order and must not overlap"))
        cutoff >= 0 && perilune_gap >= 0 || throw(ArgumentError("cutoff and perilune_gap must be non-negative"))
        st = [SVector{2,Float64}(deg2rad(s[1]), deg2rad(s[2])) for s in stations]
        new(st, σ_range_m, σ_rate_mm_s, σ_bias_m, ps, interval, deg2rad(mask_deg), perilune_gap, cutoff)
    end
end

"""
    newman_davis_tracking(period; schedule = :three_passes, perilune_gap_hours = 0.0,
                          cutoff_hours = 24.0, phase = 0.0, interval_minutes = 10.0,
                          sys = SYSTEM) -> GroundTracking

Deep Space Network tracking of the Gateway as modelled by Newman and Davis (AAS
23-114, pp. 3 and 5, Table 2) and Newman, Davis and Cryan (AAS 21-345, Table 2):
2-way range and range rate from Goldstone, Madrid and Canberra, with 1σ noise of
1 m and 0.1 mm/s and a range bias of 7.5 m (1σ) per pass, and a data cutoff
`cutoff_hours` before each maneuver ("the OMM is targeted 24 hours prior to
execution"). `period` is the reference period (nondimensional); perilune is
taken half a period after the apolune crossing, and maneuvers `phase` periods
after it.

- `schedule = :three_passes`: their uncrewed schedule, three 8-hour passes per
  revolution: ending 24 h before perilune; starting 24 h after perilune; and
  ending at the data cutoff before the maneuver (a pass that would cross the
  apolune crossing is split there, and passes that overlap are merged).
- `schedule = :continuous`: tracking all the time except within the cutoff
  before a maneuver, as for their crewed case ("tracked continuously").

With maneuvers at apolune (`phase = 0`) and the 24-hour cutoff, the passes are
`(Tp − 32 h, Tp − 24 h)`, `(Tp + 24 h, Tp + 32 h)` and `(T − 32 h, T − 24 h)`,
or continuous tracking from the maneuver to `T − 24 h`.

Not from the papers: the 10-minute sample spacing and the 10° elevation mask.
Their range-rate bias, mass and SRP-area errors and lunar gravity mismodelling
are not modelled.
"""
function newman_davis_tracking(period::Real; schedule::Symbol = :three_passes,
                               perilune_gap_hours::Real = 0.0, cutoff_hours::Real = 24.0, phase::Real = 0.0,
                               interval_minutes::Real = 10.0, sys::CR3BPSystem = SYSTEM)
    0 <= phase < 1 || throw(ArgumentError("phase must lie in [0, 1)"))
    h = from_days(1 / 24, sys)
    Tp, Tn = period / 2, float(period)
    c = cutoff_hours * h
    if schedule === :three_passes
        tb = phase * Tn + Tn                       # the next maneuver, seen from the crossing a period before it
        last = (tb - (cutoff_hours + 8) * h, tb - c)
        last = last[2] > Tn ? (last[1] - Tn, last[2] - Tn) : last
        raw = [(Tp - 32h, Tp - 24h), (Tp + 24h, Tp + 32h)]
        if last[1] < 0
            push!(raw, (0.0, last[2]), (last[1] + Tn, Tn))
        else
            push!(raw, last)
        end
        sort!(raw)
        passes = Tuple{Float64,Float64}[]
        for p in raw
            if !isempty(passes) && p[1] <= passes[end][2]
                passes[end] = (passes[end][1], max(passes[end][2], p[2]))
            else
                push!(passes, p)
            end
        end
    elseif schedule === :continuous
        passes = [(0.0, Tn)]
    else
        throw(ArgumentError("schedule must be :three_passes or :continuous"))
    end
    return GroundTracking(; stations = collect(values(DSN_COMPLEXES)), σ_range_m = 1.0, σ_rate_mm_s = 0.1,
                          σ_bias_m = 7.5, passes, interval = interval_minutes * h / 60,
                          perilune_gap = perilune_gap_hours * h, cutoff = c)
end

"""
    station_state(station, θ0, t; sys = SYSTEM) -> (r, v)

Position and velocity (nondimensional, rotating frame) at time `t` of a station
at `(latitude, east longitude)` in radians, on a spherical Earth whose equator is
the xy-plane. `θ0` is the angle from the rotating x-axis to the prime meridian at
`t = 0`. The Earth turns at `ω⊕ t* − 1` relative to the rotating frame.
"""
function station_state(station::SVector{2}, θ0::Real, t::Real; sys::CR3BPSystem = SYSTEM)
    ω = EARTH_ROTATION_RATE * time_unit(sys) - 1
    R = EARTH_RADIUS_KM / length_unit(sys)
    lat, lon = station
    θ = θ0 + lon + ω * t
    c = cos(lat)
    r = SVector(-sys.μ + R * c * cos(θ), R * c * sin(θ), R * sin(lat))
    v = SVector(-ω * R * c * sin(θ), ω * R * c * cos(θ), 0.0)
    return r, v
end

"""
    elevation(r_station, r; sys = SYSTEM) -> Float64

Elevation (radians) of the point `r` above the horizon of a station at
`r_station` on the spherical Earth centred at `(-μ, 0, 0)`.
"""
function elevation(rs::AbstractVector, r::AbstractVector; sys::CR3BPSystem = SYSTEM)
    up = rs - SVector(-sys.μ, 0.0, 0.0)
    d = SVector{3,Float64}(r[1], r[2], r[3]) - rs
    return asin(clamp(dot(d, up) / (norm(d) * norm(up)), -1.0, 1.0))
end

"""
    range_and_rate(x, r_station, v_station) -> (ρ, ρ̇)

Geometric range and range rate (nondimensional) from a station to the state
`x = [r; v]`. Both are the same in the rotating and an inertial frame.
"""
function range_and_rate(x::AbstractVector, rs::AbstractVector, vs::AbstractVector)
    d = SVector(x[1], x[2], x[3]) - rs
    w = SVector(x[4], x[5], x[6]) - vs
    ρ = norm(d)
    return ρ, dot(d, w) / ρ
end

"""
    FilterNavigation(tracking; process_noise = davis2017_srp_process_noise(), filter = :ekf)

Navigation by a filter in the loop. The filter (EstimationToolkit.jl's
`ExtendedKalmanFilter` or `UnscentedKalmanFilter`, by `filter = :ekf` or
`:ukf`) estimates position, velocity and the range bias of the current pass from
the measurements of `tracking` (a [`GroundTracking`](@ref)). Its dynamics are the
CR3BP with white process acceleration `process_noise` (a
[`ProcessNoise`](@ref)). At a desaturation epoch it adds the impulse covariance
to its velocity covariance; at a maneuver it adds the commanded impulse to its
estimate and the execution-error covariance to its covariance. The controller
sees the filter's estimate, predicted to the maneuver epoch. Its initial
estimate is the reference state and its initial covariance that of the
insertion dispersion. The UKF uses α = 1, β = 2, κ = 0.
"""
struct FilterNavigation <: Navigation
    tracking::GroundTracking
    process_noise::ProcessNoise
    filter::Symbol
    function FilterNavigation(tracking::GroundTracking; process_noise::ProcessNoise = davis2017_srp_process_noise(),
                              filter::Symbol = :ekf)
        filter in (:ekf, :ukf) || throw(ArgumentError("filter must be :ekf or :ukf"))
        new(tracking, process_noise, filter)
    end
end

# -----------------------------------------------------------------------------
# Filter models in scaled coordinates z = [r / 1 km; v / (1 mm/s); bias / 1 m]
# -----------------------------------------------------------------------------

_scales(sys) = (r = from_km(1.0, sys), v = from_mm_per_s(1.0, sys), b = from_km(1e-3, sys))
_scale_vector(sys) = (s = _scales(sys); SVector(s.r, s.r, s.r, s.v, s.v, s.v))

function _eom_stm_cov(u::SVector{78,T}, p, t) where {T}
    μ, q = p
    x = SVector{6,T}(ntuple(i -> u[i], Val(6)))
    Φ = SMatrix{6,6,T,36}(ntuple(i -> u[6+i], Val(36)))
    Q = SMatrix{6,6,T,36}(ntuple(i -> u[42+i], Val(36)))
    A = cr3bp_jacobian(x, μ)
    Bq = SMatrix{6,6,T,36}(Diagonal(SVector(0, 0, 0, q, q, q)))
    return vcat(cr3bp_eom(x, μ), vec(A * Φ), vec(A * Q + Q * A' + Bq))
end

_block7(M6::SMatrix{6,6}, m77) =
    SMatrix{7,7,Float64,49}(ntuple(k -> begin
        i, j = mod1(k, 7), cld(k, 7)
        i <= 6 && j <= 6 ? M6[i, j] : (i == 7 && j == 7 ? m77 : 0.0)
    end, Val(49)))

# The EKF asks for the Jacobian, the process noise and the propagated state of
# the same step; one integration of state, STM and process-noise covariance
# serves all three.
mutable struct _FilterModel <: ET.AbstractDynamicsModel{7,0,7}
    sys::CR3BPSystem
    q::Float64
    d::SVector{6,Float64}
    key::Tuple{SVector{7,Float64},Float64}
    zf::SVector{7,Float64}
    F::SMatrix{7,7,Float64,49}
    Q::SMatrix{7,7,Float64,49}
end
_FilterModel(sys, q) = _FilterModel(sys, q, _scale_vector(sys), (SVector{7,Float64}(ntuple(_ -> NaN, 7)), NaN),
                                    zero(SVector{7}), zero(SMatrix{7,7}), zero(SMatrix{7,7}))

function _fill!(m::_FilterModel, z::AbstractVector, dt::Real)
    key = (SVector{7,Float64}(z), float(dt))
    key == m.key && return m
    x = SVector{6,Float64}(ntuple(i -> z[i] * m.d[i], Val(6)))
    u0 = vcat(x, vec(SMatrix{6,6,Float64,36}(I)), zero(SVector{36,Float64}))
    u = _solve(_eom_stm_cov, u0, dt, (m.sys.μ, m.q), PROPAGATION_TOL, PROPAGATION_TOL, "filter prediction")
    xf = SVector{6}(ntuple(i -> u[i], Val(6)))
    Φ = SMatrix{6,6,Float64,36}(ntuple(i -> u[6+i], Val(36)))
    Q = SMatrix{6,6,Float64,36}(ntuple(i -> u[42+i], Val(36)))
    d = m.d
    Φz = SMatrix{6,6,Float64,36}(ntuple(k -> (i = mod1(k, 6); j = cld(k, 6); Φ[i, j] * d[j] / d[i]), Val(36)))
    Qz = SMatrix{6,6,Float64,36}(ntuple(k -> (i = mod1(k, 6); j = cld(k, 6); Q[i, j] / (d[i] * d[j])), Val(36)))
    m.key = key
    m.zf = vcat(xf ./ d, SVector(z[7]))
    m.F = _block7(Φz, 1.0)
    m.Q = _block7((Qz + Qz') / 2, 0.0)
    return m
end

ET.jacobian_x(m::_FilterModel, z::SVector, u, dt) = _fill!(m, z, dt).F
ET.process_noise_cov(m::_FilterModel, z, dt) = _fill!(m, z, dt).Q
function ET.propagate(m::_FilterModel, z, u, dt)
    (SVector{7,Float64}(z), float(dt)) == m.key && return m.zf
    x = SVector{6,Float64}(ntuple(i -> z[i] * m.d[i], Val(6)))
    return vcat(propagate(x, dt; sys = m.sys) ./ m.d, SVector(z[7]))
end

# One range (m) and range-rate (mm/s) pair from a station at rs, vs.
struct _RangeRateModel <: ET.AbstractMeasurementModel{7,2,2}
    rs::SVector{3,Float64}
    vs::SVector{3,Float64}
    sr::Float64     # nondimensional length of 1 km
    sv::Float64     # nondimensional speed of 1 mm/s
    sb::Float64     # nondimensional length of 1 m
    R::SMatrix{2,2,Float64,4}
end

function ET.measure(m::_RangeRateModel, z)
    x = SVector(z[1] * m.sr, z[2] * m.sr, z[3] * m.sr, z[4] * m.sv, z[5] * m.sv, z[6] * m.sv)
    ρ, ρ̇ = range_and_rate(x, m.rs, m.vs)
    return SVector(ρ / m.sb + z[7], ρ̇ / m.sv)
end

function ET.jacobian_x(m::_RangeRateModel, z::SVector)
    r = SVector(z[1], z[2], z[3]) * m.sr
    v = SVector(z[4], z[5], z[6]) * m.sv
    d = r - m.rs
    w = v - m.vs
    ρ = norm(d)
    ρ̇ = dot(d, w) / ρ
    dρ_dr = d / ρ                          # ∂ρ/∂r
    dρ̇_dr = w / ρ - ρ̇ * d / ρ^2            # ∂ρ̇/∂r
    a = dρ_dr * (m.sr / m.sb)
    b = dρ̇_dr * (m.sr / m.sv)
    c = dρ_dr                              # ∂ρ̇/∂v, scaled by sv/sv
    return SMatrix{2,7,Float64,14}(a[1], b[1], a[2], b[2], a[3], b[3],
                                   0.0, c[1], 0.0, c[2], 0.0, c[3], 1.0, 0.0)
end

ET.measurement_noise_cov(m::_RangeRateModel) = m.R

# -----------------------------------------------------------------------------
# The filter during a trial (the hooks called by run_trial)
# -----------------------------------------------------------------------------

mutable struct _Tracker{F}
    filter::F
    model::_FilterModel
    t::Float64                          # epoch of the estimate
    θ0::Float64                         # prime meridian at t = 0
    times::Vector{Float64}              # this revolution's samples
    station::Vector{Int}
    newpass::Vector{Bool}
    next::Int
    bias::Float64                       # true range bias of the current pass (m)
    errors::Vector{SVector{6,Float64}}
    covs::Vector{SMatrix{6,6,Float64,36}}
    nmeas::Int
end

function _nav_start(nav::FilterNavigation, s, rng)
    sys = s.ref.system
    sc = _scales(sys)
    θ0 = 2π * rand(rng)
    z0 = vcat(state_at(s.ref, 0.0) ./ _scale_vector(sys), SVector(0.0))
    σr, σv = s.insertion.σ_r / sc.r, s.insertion.σ_v / sc.v
    P0 = SMatrix{7,7,Float64,49}(Diagonal(SVector(σr^2, σr^2, σr^2, σv^2, σv^2, σv^2,
                                                  nav.tracking.σ_bias_m^2)))
    f = nav.filter === :ekf ? ET.ExtendedKalmanFilter(z0, P0) :
        ET.UnscentedKalmanFilter(z0, P0; α = 1.0, β = 2.0, κ = 0.0)
    return _Tracker(f, _FilterModel(sys, nav.process_noise.q), 0.0, θ0, Float64[], Int[], Bool[], 1, 0.0,
                    SVector{6,Float64}[], SMatrix{6,6,Float64,36}[], 0)
end

function _predict!(tr::_Tracker, t::Real)
    dt = t - tr.t
    dt < 0 && error("filter asked to predict backwards")
    dt > 0 && ET.predict!(tr.filter, tr.model, nothing, dt)
    tr.t = t
    return tr
end

function _nav_knowledge!(nav::FilterNavigation, tr::_Tracker, x, t, rng)
    _predict!(tr, t)
    d = tr.model.d
    z, P = tr.filter.x, tr.filter.P
    x̂ = SVector{6,Float64}(ntuple(i -> z[i] * d[i], Val(6)))
    P6 = SMatrix{6,6,Float64,36}(ntuple(k -> (i = mod1(k, 6); j = cld(k, 6); P[i, j] * d[i] * d[j]), Val(36)))
    push!(tr.errors, x̂ - x)
    push!(tr.covs, P6)
    return x̂, x
end

# add the 3×3 covariance C (scaled units) to the velocity block of the filter
function _add_velocity_cov!(f, C::SMatrix{3,3})
    P = f.P
    f.P = SMatrix{7,7,Float64,49}(ntuple(k -> (i = mod1(k, 7); j = cld(k, 7);
        4 <= i <= 6 && 4 <= j <= 6 ? P[i, j] + C[i-3, j-3] : P[i, j]), Val(49)))
    return f
end

function _nav_burn!(nav::FilterNavigation, tr::_Tracker, s, u)
    iszero(u) && return nothing
    sv = tr.model.d[4]
    z = tr.filter.x
    tr.filter.x = SVector{7,Float64}(z[1], z[2], z[3], z[4] + u[1] / sv, z[5] + u[2] / sv, z[6] + u[3] / sv, z[7])
    s.execution === nothing || _add_velocity_cov!(tr.filter, execution_covariance(s.execution, u) / sv^2)
    return nothing
end

function _nav_desaturation!(nav::FilterNavigation, tr::_Tracker, s, t)
    _predict!(tr, t)
    σ = s.desaturation.σ / tr.model.d[4]
    _add_velocity_cov!(tr.filter, SMatrix{3,3,Float64,9}(σ^2 * I))
    return nothing
end

function _nav_plan!(nav::FilterNavigation, tr::_Tracker, s, t, burns)
    trk = nav.tracking
    ref = s.ref
    sys = ref.system
    T = ref.period
    empty!(tr.times); empty!(tr.station); empty!(tr.newpass)
    tr.next = 1
    cut(τ) = any(tb -> tb - trk.cutoff <= τ < tb, burns)
    for p in trk.passes
        p[2] <= T || throw(ArgumentError("tracking passes must end within one period"))
        n = ceil(Int, (p[2] - p[1]) / trk.interval - 1e-9)       # samples in [start, end)
        τs = [τ for τ in (t + p[1] + j * trk.interval for j in 0:n-1)
              if abs(τ - (t + T / 2)) >= trk.perilune_gap && !cut(τ)]
        isempty(τs) && continue
        # visibility on the reference orbit, at the phase since the apolune crossing
        seen = [[elevation(station_state(st, tr.θ0, τ; sys)[1], state_at(ref, τ - t); sys) >= trk.mask
                 for τ in τs] for st in trk.stations]
        run(k, i) = (n = 0; while i + n <= length(τs) && seen[k][i+n]; n += 1; end; n)
        cur = 0
        for (i, τ) in enumerate(τs)
            newpass = false
            if cur == 0 || !seen[cur][i]
                cands = [k for k in eachindex(seen) if seen[k][i]]
                isempty(cands) && (cur = 0; continue)
                cur = cands[argmax([run(k, i) for k in cands])]
                newpass = true
            end
            push!(tr.times, τ); push!(tr.station, cur); push!(tr.newpass, newpass)
        end
    end
    return nothing
end

_nav_times(nav::FilterNavigation, tr::_Tracker, t1, t2) = [τ for τ in tr.times if t1 <= τ < t2]

function _nav_measure!(nav::FilterNavigation, tr::_Tracker, x, t, rng)
    trk = nav.tracking
    sys = tr.model.sys
    k = tr.next
    tr.times[k] == t || error("tracking sample out of order")
    tr.next += 1
    _predict!(tr, t)
    if tr.newpass[k]
        # a new pass: a new bias, and the filter's bias estimate restarts from its prior
        tr.bias = trk.σ_bias_m * randn(rng)
        z, P = tr.filter.x, tr.filter.P
        tr.filter.x = SVector{7,Float64}(z[1], z[2], z[3], z[4], z[5], z[6], 0.0)
        tr.filter.P = SMatrix{7,7,Float64,49}(ntuple(j -> (r = mod1(j, 7); c = cld(j, 7);
            r == 7 && c == 7 ? trk.σ_bias_m^2 : (r == 7 || c == 7 ? 0.0 : P[r, c])), Val(49)))
    end
    rs, vs = station_state(trk.stations[tr.station[k]], tr.θ0, t; sys)
    sc = _scales(sys)
    ρ, ρ̇ = range_and_rate(x, rs, vs)
    y = SVector(ρ / sc.b + tr.bias + trk.σ_range_m * randn(rng), ρ̇ / sc.v + trk.σ_rate_mm_s * randn(rng))
    R = SMatrix{2,2,Float64,4}(trk.σ_range_m^2, 0.0, 0.0, trk.σ_rate_mm_s^2)
    ET.update!(tr.filter, _RangeRateModel(rs, vs, sc.r, sc.v, sc.b, R), y)
    tr.nmeas += 1
    return nothing
end

_nav_record(nav::FilterNavigation, tr::_Tracker) = (tr.errors, tr.covs, tr.nmeas)
