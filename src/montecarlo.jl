# =============================================================================
# Monte Carlo of the closed loop
# =============================================================================
#
# Units and frame: nondimensional Earth-Moon CR3BP, rotating frame, except the
# annual ΔV reported by `run_trial`, which is in m/s per year (say so wherever it
# is used). Every trial draws from its own `Xoshiro(seed)`, in a fixed order, so
# results do not depend on threading or on which trials run together.

"""
    Navigation

Where the controller's knowledge of the state comes from: an error injected at
each maneuver ([`InjectedNavigation`](@ref), [`InjectedCovariance`](@ref)) or a
filter that processes simulated tracking ([`FilterNavigation`](@ref)).
"""
abstract type Navigation end

"""
    InjectedNavigation(σ_r, σ_v, mode)

Navigation error as a zero-mean Gaussian drawn independently at each maneuver
epoch, isotropic with per-axis 1σ `σ_r` in position and `σ_v` in velocity
(nondimensional). `mode` says what the error does:

- `:knowledge`: the controller sees `x + e`; the spacecraft is not moved. This
  is a knowledge error in the usual sense.
- `:truth`: the controller targets from the true state, then the spacecraft's
  state is displaced by `e` before the burn. This is the procedure of Davis et
  al. (AAS 17-269, p. 11, steps 3 and 5: "compute navigation error and perturb
  spacecraft position and velocity accordingly").
"""
struct InjectedNavigation <: Navigation
    σ_r::Float64
    σ_v::Float64
    mode::Symbol
    function InjectedNavigation(σ_r::Real, σ_v::Real, mode::Symbol)
        mode in (:knowledge, :truth) || throw(ArgumentError("mode must be :knowledge or :truth"))
        σ_r >= 0 && σ_v >= 0 || throw(ArgumentError("σ must be non-negative"))
        new(σ_r, σ_v, mode)
    end
end

_draw(σ_r, σ_v, rng) = SVector(σ_r * randn(rng), σ_r * randn(rng), σ_r * randn(rng),
                               σ_v * randn(rng), σ_v * randn(rng), σ_v * randn(rng))

"""
    InjectedCovariance(P, mode)

Navigation error as a zero-mean Gaussian with the full 6×6 covariance `P`
(nondimensional, rotating frame), drawn independently at each maneuver epoch.
`mode` as in [`InjectedNavigation`](@ref). With `P` diagonal and isotropic it
draws the same errors as `InjectedNavigation` from the same stream. Used to
replace a filter in the loop by its average covariance.
"""
struct InjectedCovariance <: Navigation
    L::SMatrix{6,6,Float64,36}
    mode::Symbol
    function InjectedCovariance(P::AbstractMatrix, mode::Symbol)
        mode in (:knowledge, :truth) || throw(ArgumentError("mode must be :knowledge or :truth"))
        size(P) == (6, 6) || throw(DimensionMismatch("P must be 6×6"))
        new(SMatrix{6,6,Float64,36}(cholesky(Symmetric(Matrix{Float64}(P))).L), mode)
    end
end

"""
    davis2017_navigation(level; reading = :per_axis, mode = :truth, sys = SYSTEM)
        -> InjectedNavigation

Navigation (and insertion) errors of Davis et al. (AAS 17-269, p. 9, Table 1):
3σ of 1 km and 1 cm/s (`:low`), 10 km and 10 cm/s (`:medium`) or 100 km and
100 cm/s (`:high`). The paper does not say whether these are per axis or the
size of the error vector:

- `reading = :per_axis`: per-axis 1σ is a third of each value. Chosen first,
  because the paper's linear covariance budget (Table 5) lists the errors per
  component.
- `reading = :magnitude`: the 3σ value is that of the error vector's length,
  `3σ√3` for an isotropic Gaussian, so per-axis 1σ is a third of the value
  divided by √3. Added as a second reading after the first gave annual costs
  about twice the paper's; reported alongside, not substituted.
"""
function davis2017_navigation(level::Symbol; reading::Symbol = :per_axis, mode::Symbol = :truth,
                              sys::CR3BPSystem = SYSTEM)
    s = level === :low ? 1.0 : level === :medium ? 10.0 : level === :high ? 100.0 :
        throw(ArgumentError("level must be :low, :medium or :high"))
    f = reading === :per_axis ? 1 / 3 : reading === :magnitude ? 1 / (3 * sqrt(3)) :
        throw(ArgumentError("reading must be :per_axis or :magnitude"))
    return InjectedNavigation(from_km(s * f, sys), from_mm_per_s(10s * f, sys), mode)
end

"""
    MonteCarloSetup(; ref, controller, navigation, execution = nothing,
                    srp = nothing, σ_cr = 0.0, σ_area = 0.0, area_per_maneuver = true,
                    desaturation = nothing, insertion = navigation,
                    threshold = 0.0, revs = 50, phase = 0.0, cadence = 1,
                    escape_distance = from_km(50_000.0, ref.system))

One configuration of the closed loop:

- `navigation`: a [`Navigation`](@ref): an [`InjectedNavigation`](@ref) or
  [`InjectedCovariance`](@ref), drawn at every maneuver epoch, or a
  [`FilterNavigation`](@ref), which estimates the state from tracking data.
- `execution`: a [`GatesModel`](@ref), a [`RandomDirectionError`](@ref) or
  `nothing` (perfect execution).
- `srp`: nominal [`SRPModel`](@ref) of the truth, or `nothing`. Each trial
  scales it by `1 + σ_cr z` once, and by `1 + σ_area z` once per revolution if
  `area_per_maneuver`, else once per trial (Davis et al. 2017, p. 11, steps 2
  and 6).
- `desaturation`: a [`DesaturationModel`](@ref) or `nothing`.
- `insertion`: dispersion of the initial state (by default the navigation
  error's size, as in Davis et al. Table 1; required with a filter, whose initial
  covariance it also sets).
- `threshold`: commands below it are skipped.
- `revs`: number of revolutions, each from one of the spacecraft's apolune
  crossings to the next.
- `phase`: when the maneuvers are made, as a fraction of the reference period
  after the spacecraft's apolune crossing, in `[0, 0.9)` (0: at apolune). An
  [`XAxisCrossing`](@ref) controller must target perilune crossings from there
  ([`xaxis_for_phase`](@ref)).
- `cadence`: one maneuver every `cadence` revolutions, in the first of them.
- `escape_distance`: a trial fails if the distance from the reference orbit
  exceeds it.
"""
Base.@kwdef struct MonteCarloSetup{C<:Controller,E,N<:Navigation}
    ref::ReferenceOrbit
    controller::C
    navigation::N
    execution::E = nothing
    srp::Union{Nothing,SRPModel} = nothing
    σ_cr::Float64 = 0.0
    σ_area::Float64 = 0.0
    area_per_maneuver::Bool = true
    desaturation::Union{Nothing,DesaturationModel} = nothing
    insertion::InjectedNavigation = _default_insertion(navigation)
    threshold::Float64 = 0.0
    revs::Int = 50
    phase::Float64 = 0.0
    cadence::Int = 1
    escape_distance::Float64 = from_km(50_000.0, ref.system)
end

_default_insertion(n::InjectedNavigation) = n
_default_insertion(::Navigation) =
    throw(ArgumentError("give the insertion dispersion explicitly with this navigation"))

_execute(::Nothing, u, rng) = SVector{3,Float64}(u)

# -----------------------------------------------------------------------------
# What each kind of navigation does during a trial. Injected errors draw at the
# maneuver and do nothing else; a filter (navigation.jl) also plans tracking,
# processes measurements and accounts for desaturations and burns.
# -----------------------------------------------------------------------------

_nav_start(::Navigation, s, rng) = nothing
_nav_plan!(::Navigation, st, s, t, burns) = nothing
_nav_times(::Navigation, st, t1, t2) = Float64[]
_nav_measure!(::Navigation, st, x, t, rng) = nothing
_nav_desaturation!(::Navigation, st, s, t) = nothing
_nav_burn!(::Navigation, st, s, u) = nothing
_nav_record(::Navigation, st) = (SVector{6,Float64}[], SMatrix{6,6,Float64,36}[], 0)

# returns (state the controller sees, true state after the navigation step)
function _nav_knowledge!(nav::InjectedNavigation, st, x, t, rng)
    e = _draw(nav.σ_r, nav.σ_v, rng)
    return nav.mode === :knowledge ? (x + e, x) : (x, x + e)
end
function _nav_knowledge!(nav::InjectedCovariance, st, x, t, rng)
    e = nav.L * SVector(randn(rng), randn(rng), randn(rng), randn(rng), randn(rng), randn(rng))
    return nav.mode === :knowledge ? (x + e, x) : (x, x + e)
end

# Phases of the desaturation impulses after the apolune crossing. The model's
# phases are those for maneuvers at apolune; its last phase is the impulse
# "prior to OM burns" (0.98 in Davis et al. 2022's baseline) and keeps its time
# before the maneuver when the maneuver moves, so it becomes p + phase (mod 1).
# The others are tied to the orbit and stay. All are applied every revolution,
# with or without a maneuver.
_desat_phases(s) = _shifted_phases(s.desaturation, s.phase)
function _shifted_phases(m::DesaturationModel, phase)
    ps = m.phases
    isempty(ps) && return ps
    return vcat(ps[1:end-1], mod(ps[end] + phase, 1.0))
end

# Desaturation epochs of the revolution that began at the apolune crossing t_a,
# within [t1, t2): t_a + p T for each phase p (_desat_phases). They are counted
# from the spacecraft's own crossing, not from the reference's clock, because the
# spacecraft drifts along the orbit (by hours over a year under x-axis crossing
# control) and the impulses are tied to orbit events (Davis et al. 2022: "near
# apolune prior to OM burns", "centered around perilune").
function _desat_epochs(s, t_a, t1, t2)
    s.desaturation === nothing && return Float64[]
    T = s.ref.period
    return sort!([t_a + p * T for p in _desat_phases(s) if t1 <= t_a + p * T < t2])
end

# Coast from tc to t_end through the desaturations (of the revolution that began
# at the crossing t_a) and measurements in [tc, t_end), in time order. With
# `to_end`, finish at t_end; otherwise stop at the last event. Returns (x, tc,
# number of desaturations).
function _coast(s, nav, st, x, tc, t_end, accel, rng; to_end::Bool, t_a::Real)
    sys = s.ref.system
    desat = _desat_epochs(s, t_a, tc, t_end)
    meas = _nav_times(nav, st, tc, t_end)
    events = sort!(vcat([(td, 1) for td in desat], [(tm, 2) for tm in meas]))
    for (te, kind) in events
        x = propagate(x, te - tc; sys, accel, t0 = tc)
        tc = te
        if kind == 1
            x = x + B_VEL * desaturation_impulse(s.desaturation, rng)
            _nav_desaturation!(nav, st, s, te)
        else
            _nav_measure!(nav, st, x, te, rng)
        end
    end
    if to_end
        x = propagate(x, t_end - tc; sys, accel, t0 = tc)
        tc = t_end
    end
    return x, tc, length(desat)
end
_execute(m, u, rng) = execute(m, u, rng)

"""
    run_trial(setup, seed; table = OrbitTable(setup.ref)) -> NamedTuple

One Monte Carlo trial with `Xoshiro(seed)`. The trial runs revolution by
revolution, each from one of the spacecraft's own crossings of the xz-plane on
the apolune side to the next, as in Davis et al. (AAS 17-269, p. 11: "propagate
spacecraft to next apolune and repeat"), not on the reference's clock, because
controllers that do not hold phase let the spacecraft drift along the orbit.
The first revolution starts from the reference's apolune plus the insertion
dispersion.

In every `setup.cadence`-th revolution, starting with the first, a maneuver is
made `setup.phase` reference periods after the crossing: navigation (an
injected error or the filter's estimate), command, skip if below the threshold,
execution error. Through the revolution the spacecraft is propagated under the
truth SRP through the desaturation impulses (at fixed phases after the
crossing; the one before the maneuver moves with it) and the tracking
measurements, to the next apolune crossing (found within a quarter period of one
reference period later). Events due before that crossing are applied first, so
each is applied once.

With `phase = 0` and `cadence = 1` this is the apolune-only loop of the earlier
studies, sample for sample.

Returns `(; seed, dv, burn_times, total_dv, annual_dv_mps, failed, reason,
revs_completed, max_distance, desaturations, knowledge_errors,
knowledge_covariances, measurements)`:
- `dv`: commanded impulse magnitudes at each maneuver epoch reached
  (nondimensional; zero when skipped), and `burn_times` their epochs;
- `annual_dv_mps`: total commanded ΔV divided by the time flown (to the last
  apolune crossing), in m/s per year of 365.25 days (Davis et al. "normalized by
  the total propagation time");
- `failed`, `reason`: `:none`, `:targeting` (the controller threw) or
  `:escaped` (farther from the reference orbit than `escape_distance`, checked
  at mid-revolution and at each crossing, or the next apolune crossing not
  found);
- `revs_completed`: the number of maneuver epochs reached (one per revolution
  with `cadence = 1`);
- `desaturations`: number of desaturation impulses applied;
- with a [`FilterNavigation`](@ref) only (empty otherwise): the filter's error
  (estimate minus truth) and covariance in position and velocity at each
  maneuver epoch, before the burn (nondimensional), and the number of tracking
  measurements processed.
"""
function run_trial(s::MonteCarloSetup, seed::Integer; table::OrbitTable = OrbitTable(s.ref))
    ref = s.ref
    sys = ref.system
    T = ref.period
    φ = s.phase
    0 <= φ < 0.9 || throw(ArgumentError("phase must lie in [0, 0.9)"))
    s.cadence >= 1 || throw(ArgumentError("cadence must be at least 1"))
    _check_phase(s.controller, φ)
    rng = Xoshiro(seed)
    nav = s.navigation
    t = 0.0
    x = state_at(ref, t) + _draw(s.insertion.σ_r, s.insertion.σ_v, rng)
    f_cr = 1 + s.σ_cr * randn(rng)
    f_area = 1 + s.σ_area * randn(rng)
    st = _nav_start(nav, s, rng)
    dv = Float64[]
    tb = Float64[]
    reason = :none
    maxd = 0.0
    ndesat = 0
    # navigation, command, threshold and execution at t; returns the state after
    # the burn, or nothing if the controller failed
    function burn(x, t)
        x̂, x = _nav_knowledge!(nav, st, x, t, rng)
        u = try
            command(s.controller, ref, t, x̂)
        catch err
            err isa ErrorException || rethrow()
            return nothing
        end
        norm(u) < s.threshold && (u = zero(u))
        push!(dv, norm(u))
        push!(tb, t)
        iszero(u) || (x = x + B_VEL * _execute(s.execution, u, rng))
        _nav_burn!(nav, st, s, u)
        return x
    end
    for k in 1:s.revs
        burns_now = (k - 1) % s.cadence == 0
        t_b = t + φ * T
        if burns_now && φ == 0
            x = burn(x, t)
            x === nothing && (reason = :targeting; break)
        end
        # nominal maneuver epochs that the data cutoff applies to
        planned = Float64[]
        burns_now && push!(planned, t_b)
        k % s.cadence == 0 && push!(planned, t_b + T)
        _nav_plan!(nav, st, s, t, planned)
        s.area_per_maneuver && (f_area = 1 + s.σ_area * randn(rng))
        accel = s.srp === nothing ? nothing :
                (let m = SRPModel(s.srp.k * f_cr * f_area, s.srp.sun_angle, s.srp.system)
                     τ -> srp_acceleration(m, τ)
                 end)
        # to mid-revolution (check the distance) and to the maneuver, in time order
        stops = [(t + T / 2, 1)]
        burns_now && φ > 0 && push!(stops, (t_b, 2))
        sort!(stops)
        tc = t
        for (ts, kind) in stops
            x, tc, n = _coast(s, nav, st, x, tc, ts, accel, rng; to_end = true, t_a = t)
            ndesat += n
            if kind == 1
                d = orbit_distance(table, x)
                maxd = max(maxd, d)
                d > s.escape_distance && (reason = :escaped; break)
            else
                xb = burn(x, ts)
                xb === nothing && (reason = :targeting; break)
                x = xb
            end
        end
        reason === :none || break
        # on to 0.9 of the period, then the apolune crossing near one period
        # after t, first applying any desaturation or measurement due before it
        x, tc, n = _coast(s, nav, st, x, tc, t + 0.9T, accel, rng; to_end = false, t_a = t)
        ndesat += n
        t_from = t + 0.9T
        crossing = nothing
        while true
            crossing = try
                xz_crossing(x, t + T - tc; sys, accel, t0 = tc, window = T / 4)
            catch err
                err isa ErrorException || rethrow()
                nothing
            end
            crossing === nothing && break
            t_cross = tc + crossing[2]
            due = sort!(vcat([(td, 1) for td in _desat_epochs(s, t, t_from, t_cross)],
                             [(tm, 2) for tm in _nav_times(nav, st, t_from, t_cross)]))
            isempty(due) && break
            # measurements up to and including the first desaturation, then find
            # the crossing again (a desaturation moves it; a measurement does not)
            for (te, kind) in due
                x = propagate(x, te - tc; sys, accel, t0 = tc)
                tc = te
                t_from = nextfloat(te)
                if kind == 1
                    x = x + B_VEL * desaturation_impulse(s.desaturation, rng)
                    _nav_desaturation!(nav, st, s, te)
                    ndesat += 1
                    break
                else
                    _nav_measure!(nav, st, x, te, rng)
                end
            end
        end
        crossing === nothing && (reason = :escaped; break)
        xa, τa = crossing
        abs(tc + τa - (t + T)) < T / 4 || (reason = :escaped; break)
        x, t = xa, tc + τa
        d = orbit_distance(table, x)
        maxd = max(maxd, d)
        d > s.escape_distance && (reason = :escaped; break)
    end
    n = length(dv)
    total = sum(dv; init = 0.0)
    years = t * time_unit(sys) / (SECONDS_PER_DAY * 365.25)
    annual = years > 0 ? total * velocity_unit(sys) * 1000 / years : NaN
    errs, covs, nmeas = _nav_record(nav, st)
    return (; seed, dv, burn_times = tb, total_dv = total, annual_dv_mps = annual, failed = reason !== :none,
            reason, revs_completed = n, max_distance = maxd, desaturations = ndesat,
            knowledge_errors = errs, knowledge_covariances = covs, measurements = nmeas)
end

"""
    run_monte_carlo(setup, seeds; table = OrbitTable(setup.ref)) -> Vector

[`run_trial`](@ref) for each seed, spread over the available threads. The order
of the results follows `seeds`.
"""
function run_monte_carlo(s::MonteCarloSetup, seeds::AbstractVector{<:Integer};
                         table::OrbitTable = OrbitTable(s.ref))
    first_result = run_trial(s, seeds[1]; table)
    out = Vector{typeof(first_result)}(undef, length(seeds))
    out[1] = first_result
    Threads.@threads for i in 2:length(seeds)
        out[i] = run_trial(s, seeds[i]; table)
    end
    return out
end

"""
    summarize(values; B = 2000, level = 0.95, rng = Xoshiro(0)) -> NamedTuple

Sample statistics of `values` (for example annual ΔV in m/s): `n`, `mean` and
`p99` as `LiouvilleMixtures.MCEstimate`s with percentile-bootstrap intervals
(`B` replicates; Efron and Tibshirani 1993, ch. 13, via
`LiouvilleMixtures.bootstrap`), plus `median`, `std`, `min` and `max`.
"""
function summarize(values::AbstractVector{<:Real}; B::Integer = 2000, level::Real = 0.95,
                   rng::AbstractRNG = Xoshiro(0))
    v = collect(float.(values))
    N = length(v)
    N >= 2 || throw(ArgumentError("need at least two values"))
    expand(w) = w === nothing ? v : reduce(vcat, (fill(v[i], w[i]) for i in 1:N if w[i] > 0))
    m = bootstrap(w -> sum(expand(w)) / N, N; B, level, rng)
    p99 = bootstrap(w -> quantile(expand(w), 0.99), N; B, level, rng)
    return (; n = N, mean = m, p99, median = quantile(v, 0.5), std = std(v),
            min = minimum(v), max = maximum(v))
end
