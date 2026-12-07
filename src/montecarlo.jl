# =============================================================================
# Monte Carlo of the closed loop with injected navigation error
# =============================================================================
#
# Units and frame: nondimensional Earth-Moon CR3BP, rotating frame, except the
# annual ΔV reported by `run_trial`, which is in m/s per year (say so wherever it
# is used). Every trial draws from its own `Xoshiro(seed)`, in a fixed order, so
# results do not depend on threading or on which trials run together.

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
struct InjectedNavigation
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
                    threshold = 0.0, revs = 50, phase = 0.0,
                    escape_distance = from_km(50_000.0, ref.system))

One configuration of the closed loop:

- `navigation`: an [`InjectedNavigation`](@ref), applied at every maneuver epoch.
- `execution`: a [`GatesModel`](@ref), a [`RandomDirectionError`](@ref) or
  `nothing` (perfect execution).
- `srp`: nominal [`SRPModel`](@ref) of the truth, or `nothing`. Each trial
  scales it by `1 + σ_cr z` once, and by `1 + σ_area z` once per revolution if
  `area_per_maneuver`, else once per trial (Davis et al. 2017, p. 11, steps 2
  and 6).
- `desaturation`: a [`DesaturationModel`](@ref) or `nothing`.
- `insertion`: dispersion of the initial state (by default the navigation
  error's size, as in Davis et al. Table 1).
- `threshold`: commands below it are skipped.
- `revs`: number of revolutions (one maneuver each, at the spacecraft's apolune).
- `phase`: kept for later placement studies; [`run_trial`](@ref) maneuvers at apolune.
- `escape_distance`: a trial fails if the distance from the reference orbit
  exceeds it.
"""
Base.@kwdef struct MonteCarloSetup{C<:Controller,E}
    ref::ReferenceOrbit
    controller::C
    navigation::InjectedNavigation
    execution::E = nothing
    srp::Union{Nothing,SRPModel} = nothing
    σ_cr::Float64 = 0.0
    σ_area::Float64 = 0.0
    area_per_maneuver::Bool = true
    desaturation::Union{Nothing,DesaturationModel} = nothing
    insertion::InjectedNavigation = navigation
    threshold::Float64 = 0.0
    revs::Int = 50
    phase::Float64 = 0.0
    escape_distance::Float64 = from_km(50_000.0, ref.system)
end

_execute(::Nothing, u, rng) = SVector{3,Float64}(u)
_execute(m, u, rng) = execute(m, u, rng)

"""
    run_trial(setup, seed; table = OrbitTable(setup.ref)) -> NamedTuple

One Monte Carlo trial with `Xoshiro(seed)`. Maneuvers happen at the spacecraft's
own crossings of the xz-plane on the apolune side, as in Davis et al. (AAS
17-269, p. 11: "propagate spacecraft to next apolune and repeat"), not on the
reference's clock, because controllers that do not hold phase let the
spacecraft drift along the orbit. Each revolution: navigation error, command,
skip if below the threshold, execution error, then propagation under the truth
SRP and any desaturation impulses to the next apolune crossing (found within a
quarter period of one reference period later). `setup.phase` is not used here.

Returns `(; seed, dv, total_dv, annual_dv_mps, failed, reason, revs_completed,
max_distance)`:
- `dv`: commanded impulse magnitudes per revolution (nondimensional; zero when
  skipped);
- `annual_dv_mps`: total commanded ΔV divided by the time flown, in m/s per
  year of 365.25 days (Davis et al. "normalized by the total propagation time");
- `failed`, `reason`: `:none`, `:targeting` (the controller threw) or
  `:escaped` (farther from the reference orbit than `escape_distance`, or the
  next apolune crossing not found).
"""
function run_trial(s::MonteCarloSetup, seed::Integer; table::OrbitTable = OrbitTable(s.ref))
    ref = s.ref
    sys = ref.system
    T = ref.period
    rng = Xoshiro(seed)
    nav = s.navigation
    t = 0.0
    x = state_at(ref, t) + _draw(s.insertion.σ_r, s.insertion.σ_v, rng)
    f_cr = 1 + s.σ_cr * randn(rng)
    f_area = 1 + s.σ_area * randn(rng)
    dv = Float64[]
    reason = :none
    maxd = 0.0
    for _ in 1:s.revs
        e = _draw(nav.σ_r, nav.σ_v, rng)
        x̂ = nav.mode === :knowledge ? x + e : x
        u = try
            command(s.controller, ref, t, x̂)
        catch err
            err isa ErrorException || rethrow()
            reason = :targeting
            break
        end
        nav.mode === :truth && (x = x + e)
        norm(u) < s.threshold && (u = zero(u))
        push!(dv, norm(u))
        iszero(u) || (x = x + B_VEL * _execute(s.execution, u, rng))
        s.area_per_maneuver && (f_area = 1 + s.σ_area * randn(rng))
        accel = s.srp === nothing ? nothing :
                (let m = SRPModel(s.srp.k * f_cr * f_area, s.srp.sun_angle, s.srp.system)
                     τ -> srp_acceleration(m, τ)
                 end)
        # to mid-revolution, stopping at desaturations; check the distance
        desat = s.desaturation === nothing ? Float64[] : desaturation_times(s.desaturation, T, t, t + T / 2)
        tc = t
        for ts in vcat(desat, t + T / 2)
            x = propagate(x, ts - tc; sys, accel, t0 = tc)
            tc = ts
            ts in desat && (x = x + B_VEL * desaturation_impulse(s.desaturation, rng))
        end
        d = orbit_distance(table, x)
        maxd = max(maxd, d)
        d > s.escape_distance && (reason = :escaped; break)
        # second half, then the apolune crossing near one period after t
        desat = s.desaturation === nothing ? Float64[] : desaturation_times(s.desaturation, T, t + T / 2, t + 0.9T)
        for ts in desat
            x = propagate(x, ts - tc; sys, accel, t0 = tc)
            tc = ts
            x = x + B_VEL * desaturation_impulse(s.desaturation, rng)
        end
        xa, τa = try
            xz_crossing(x, t + T - tc; sys, accel, t0 = tc, window = T / 4)
        catch err
            err isa ErrorException || rethrow()
            reason = :escaped
            break
        end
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
    return (; seed, dv, total_dv = total, annual_dv_mps = annual, failed = reason !== :none,
            reason, revs_completed = n, max_distance = maxd)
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
