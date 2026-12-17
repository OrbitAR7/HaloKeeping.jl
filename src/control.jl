# =============================================================================
# Stationkeeping controllers and the closed loop
# =============================================================================
#
# Units and frame: nondimensional Earth-Moon CR3BP, rotating frame. Maneuvers are
# impulsive changes of velocity. Times are absolute, measured from the reference's
# first patch point (apolune).

"Selects the velocity part of the state: `B = [0; I₃]` (6×3)."
const B_VEL = SMatrix{6,3,Float64,18}(0, 0, 0, 1, 0, 0,
                                      0, 0, 0, 0, 1, 0,
                                      0, 0, 0, 0, 0, 1)

"""
    Controller

Abstract type for a stationkeeping policy. Subtypes implement
`command(controller, ref, t, x) -> SVector{3}`: the impulse to apply at time `t`
given the (estimated) state `x`.
"""
abstract type Controller end

"""
    NoControl()

Never maneuvers. A baseline that shows how fast the orbit departs on its own.
"""
struct NoControl <: Controller end

"""
    command(controller, ref, t, x) -> SVector{3}

The impulse (nondimensional velocity change) the controller applies at absolute
time `t` to the state `x`.
"""
command(::NoControl, ref::ReferenceOrbit, t::Real, x::AbstractVector) = zero(SVector{3,Float64})

# -----------------------------------------------------------------------------
# Plane crossings
# -----------------------------------------------------------------------------

"""
    xz_crossing(x, τ; sys = SYSTEM, accel = nothing, t0 = 0.0, tol = 1e-13, maxiter = 20,
                window = nothing) -> (x_c, τ_c)

Propagate `x` (at absolute time `t0`) and find the crossing of the xz-plane
(`y = 0`) nearest to the elapsed time `τ`, by Newton's method on the time,
`δτ = −y / ẏ`. `accel` is an extra time-dependent acceleration as in
[`propagate`](@ref). Returns the state at the crossing and the elapsed time to
it.

Near perilune `y` changes within an hour, so a Newton step from a guess a few
hours off can jump to a crossing a whole revolution away, or fail. With
`window` (nondimensional time), a Newton result farther than `window` from the
guess, or a Newton failure, is replaced by a bracketed search: `y` is sampled at
48 equal steps over `[τ − window, τ + window]`, and the sign change nearest the
guess is refined by safeguarded Newton (bisection when a step leaves the
bracket). Throws an error if no crossing is found.
"""
function xz_crossing(x::AbstractVector, τ::Real; sys::CR3BPSystem = SYSTEM, accel = nothing,
                     t0::Real = 0.0, tol::Real = 1e-13, maxiter::Integer = 20, window = nothing)
    τ0 = float(τ)
    xc = propagate(x, τ0; sys, accel, t0)
    τn = τ0
    for _ in 1:maxiter
        if abs(xc[2]) < tol
            (window === nothing || abs(τn - τ0) <= window) && return xc, τn
            break
        end
        δ = -xc[2] / xc[5]
        xc = propagate(xc, δ; sys, accel, t0 = t0 + τn)
        τn += δ
    end
    window === nothing && error("xz_crossing: no convergence in $maxiter iterations")
    return _bracketed_crossing(x, τ0, float(window); sys, accel, t0, tol)
end

function _bracketed_crossing(x, τ0, w; sys, accel, t0, tol, n = 48)
    h = 2w / n
    τs = [τ0 - w + k * h for k in 0:n]
    xs = Vector{SVector{6,Float64}}(undef, n + 1)
    xs[1] = propagate(x, τs[1]; sys, accel, t0)
    for k in 2:n+1
        xs[k] = propagate(xs[k-1], h; sys, accel, t0 = t0 + τs[k-1])
    end
    best = 0
    for k in 1:n
        if sign(xs[k][2]) != sign(xs[k+1][2])
            (best == 0 || abs(τs[k] + h / 2 - τ0) < abs(τs[best] + h / 2 - τ0)) && (best = k)
        end
    end
    best == 0 && error("xz_crossing: no crossing within ±$w of the guess")
    a, b = τs[best], τs[best+1]
    xa, ya = xs[best], xs[best][2]
    τc, xcur = a, xa
    for _ in 1:100
        y = xcur[2]
        abs(y) < tol && return xcur, τc
        # Newton step from the current point, kept inside the bracket
        τn = τc - y / xcur[5]
        (a < τn < b) || (τn = (a + b) / 2)
        xn = propagate(xa, τn - a; sys, accel, t0 = t0 + a)
        if sign(xn[2]) == sign(ya)
            a, xa, ya = τn, xn, xn[2]
        else
            b = τn
        end
        τc, xcur = τn, xn
        b - a < 1e-15 * max(1.0, abs(b)) && return xcur, τc
    end
    error("xz_crossing: bracketed search did not converge")
end

# -----------------------------------------------------------------------------
# x-axis crossing control
# -----------------------------------------------------------------------------

"""
    XAxisCrossing(; horizon = 6.5, fallbacks = (4.5, 2.5, 0.5), tol = 1e-11, maxiter = 15,
                  srp = nothing, period_tol = 0.1, max_dv = Inf)

x-axis crossing control as described by Davis et al. (AAS 17-269, pp. 6–7): at
each maneuver epoch, a single-shooting corrector varies the three components of
an impulse to make the rotating-frame x-velocity at the spacecraft's own
xz-plane crossing `horizon` reference periods later equal to the reference's
value at perilune. With maneuvers at apolune, a horizon of `k + 0.5`
revolutions lands on a perilune crossing; the crossing is found on the
spacecraft's trajectory, so drift along the orbit does not matter. For
maneuvers elsewhere on the orbit, [`xaxis_for_phase`](@ref) shifts the horizon
and fallbacks so that they still land on perilune crossings.
If the corrector does not converge, the horizon is shortened to each of
`fallbacks` in turn; if all fail, an error is thrown.

With one equation and three unknowns, each Newton step is the minimum-norm
solution `u ← u − g r / |g|²`, where `r` is the x-velocity residual and `g` its
gradient with respect to the impulse:
`g = (Φ₄· − f₄ Φ₂· / ẏ)[:, 4:6]`, the STM row corrected for the shift of the
crossing time (same form as the single-shooting corrector of
OrbitalMechanics.jl). `tol` is on the x-velocity residual (nondimensional).

`srp`, if given (an [`SRPModel`](@ref)), is the nominal solar radiation pressure
the targeter includes in its predictions. Davis et al. target "with no errors in
propagation": the nominal force model, not the truth.

**Spurious roots.** Over a 6.5-revolution horizon the single equation has
other roots far from the small correction wanted: burns of several to tens of
m/s that meet the target x-velocity at some crossing of a quite different
orbit. A converged solution is therefore accepted only if the trajectory it
predicts stays on an orbit like the reference up to the target
([`same_orbit`](@ref)): the plane crossings alternate between the apolune and
perilune sides, each within `period_tol` (a fraction, default 0.1) of half a
reference period of where it is expected, and the target is the last of them. A root
that fails this counts as a failed solve at that horizon. Spurious roots seen
in Monte Carlo runs gave a first revolution of about 1.27 periods; legitimate
corrections, even at Davis et al.'s high navigation error, change it by a few
percent.

`max_dv` (nondimensional speed, default `Inf`) optionally also rejects a
converged solution larger than it. An earlier version used a fixed 2 m/s here
instead of the orbit check; that bound rejects legitimate burns at Davis et
al.'s high navigation error.
"""
Base.@kwdef struct XAxisCrossing <: Controller
    horizon::Float64 = 6.5
    fallbacks::Tuple{Vararg{Float64}} = (4.5, 2.5, 0.5)
    tol::Float64 = 1e-11
    maxiter::Int = 15
    srp::Union{Nothing,SRPModel} = nothing
    period_tol::Float64 = 0.1
    max_dv::Float64 = Inf
end

_accel(c::XAxisCrossing) = c.srp === nothing ? nothing : (s -> srp_acceleration(c.srp, s))

function _xaxis_solve(c::XAxisCrossing, ref::ReferenceOrbit, t, x, h)
    sys = ref.system
    τ0 = h * ref.period
    vx_ref = state_at(ref, ref.period / 2)[4]     # reference x-velocity at perilune
    x0 = SVector{6,Float64}(x)
    u = zero(SVector{3,Float64})
    τ = τ0
    accel = _accel(c)
    for _ in 1:c.maxiter
        x1 = x0 + B_VEL * u
        xs, Φ = propagate_stm(x1, τ; sys, accel, t0 = t)
        xc, τc = xz_crossing(xs, 0.0; sys, accel, t0 = t + τ, window = ref.period / 4)
        τ += τc                               # follow the crossing as u changes
        r = xc[4] - vx_ref
        if abs(r) < c.tol
            norm(u) <= c.max_dv || return nothing
            return same_orbit(c, ref, t, x1, τ; first = _first_crossing(τ0, ref.period)) ? u : nothing
        end
        f = cr3bp_eom(xs, sys.μ)
        g = SVector{3}(ntuple(j -> Φ[4, 3+j] - f[4] * Φ[2, 3+j] / xs[5], Val(3)))
        u -= g * (r / dot(g, g))
        abs(τ - τ0) < 0.25 * ref.period || return nothing   # lost the crossing
    end
    return nothing
end

"""
    same_orbit(controller::XAxisCrossing, ref, t, x, τ_target; first = T/2) -> Bool

Whether the trajectory from `x` at absolute time `t` (with the targeter's own
force model) behaves like the reference up to the crossing at elapsed time
`τ_target`, a perilune crossing: its xz-plane crossings alternate between the
apolune side and the perilune side (split at the mean of the reference's
apolune and perilune distances from the Moon), ending on the perilune side with
the target. The first is expected `first` after `t` (half a period for a
maneuver on the plane, as at apolune; `(hT mod T/2)` for a nominal horizon `h`
otherwise), the rest `T/2` after the previous one, each within
`period_tol T/2` of that. Used to reject spurious
targeting roots; see [`XAxisCrossing`](@ref).
"""
function same_orbit(c::XAxisCrossing, ref::ReferenceOrbit, t::Real, x::AbstractVector, τ_target::Real;
                    first::Real = ref.period / 2)
    sys = ref.system
    T = ref.period
    accel = _accel(c)
    split = (apolune_radius(ref) + perilune_radius(ref)) / 2
    perilune_side(y) = moon_distance(y, sys) <= split
    τ1 = float(first)
    n = round(Int, 2 * (τ_target - τ1) / T) + 1
    n >= 1 || return false
    xk = SVector{6,Float64}(x)
    τ = 0.0
    for k in 1:n
        expected = k == 1 ? τ1 : T / 2
        xc, dτ = try
            xz_crossing(xk, expected; sys, accel, t0 = t + τ, window = T / 4)
        catch err
            err isa ErrorException || rethrow()
            return false
        end
        abs(dτ - expected) <= c.period_tol * T / 2 || return false
        perilune_side(xc) == iseven(n - k) || return false
        xk, τ = xc, τ + dτ
    end
    return abs(τ - τ_target) < 1e-6 * T
end

# Elapsed time to the first plane crossing on the reference from a maneuver
# whose nominal horizon τ_h lands on a crossing: τ_h mod T/2, or T/2 when that
# is zero (the maneuver is itself on the plane).
function _first_crossing(τ_h, T)
    r = mod(τ_h, T / 2)
    return r < 1e-9 * T || T / 2 - r < 1e-9 * T ? T / 2 : r
end

"""
    perilune_horizon(phase; revolutions = 6) -> Float64

The x-axis crossing horizon, in reference periods, from a maneuver at `phase`
(fraction of the period after apolune, in `[0, 1)`) to the perilune crossing
`revolutions` whole periods after the next one: `revolutions + 0.5 − phase`
up to perilune (`phase ≤ 0.5`) and `revolutions + 1.5 − phase` after it. At
apolune this is the usual `k + 0.5`.
"""
function perilune_horizon(phase::Real; revolutions::Integer = 6)
    0 <= phase < 1 || throw(ArgumentError("phase must lie in [0, 1)"))
    return phase <= 0.5 ? revolutions + 0.5 - phase : revolutions + 1.5 - phase
end

"""
    xaxis_for_phase(phase; revolutions = 6, kwargs...) -> XAxisCrossing

[`XAxisCrossing`](@ref) for maneuvers at `phase` after apolune: horizon
[`perilune_horizon`](@ref)`(phase; revolutions)` and fallbacks two, four and six
revolutions shorter (those under a quarter period are dropped). Other keywords
go to `XAxisCrossing`. At phase 0 this is `XAxisCrossing()` with its default
horizon 6.5 and fallbacks (4.5, 2.5, 0.5).
"""
function xaxis_for_phase(phase::Real; revolutions::Integer = 6, kwargs...)
    h = perilune_horizon(phase; revolutions)
    fb = Tuple(f for f in (h - 2, h - 4, h - 6) if f >= 0.25)
    return XAxisCrossing(; horizon = h, fallbacks = fb, kwargs...)
end

# Whether a controller's timing suits maneuvers at `phase`: an x-axis crossing
# targeter's horizons must land on perilune crossings.
_check_phase(::Controller, phase) = nothing
function _check_phase(c::XAxisCrossing, phase)
    for h in (c.horizon, c.fallbacks...)
        r = mod(phase + h, 1.0)
        abs(r - 0.5) < 1e-9 ||
            throw(ArgumentError("x-axis crossing horizon $h does not reach a perilune crossing from phase $phase; see xaxis_for_phase"))
    end
    return nothing
end

function command(c::XAxisCrossing, ref::ReferenceOrbit, t::Real, x::AbstractVector)
    for h in (c.horizon, c.fallbacks...)
        u = try
            _xaxis_solve(c, ref, t, x, h)
        catch err
            err isa ErrorException || rethrow()
            nothing
        end
        u === nothing || return u
    end
    error("XAxisCrossing: the corrector failed at every horizon")
end

# -----------------------------------------------------------------------------
# Floquet-mode control
# -----------------------------------------------------------------------------

"""
    nearest_epoch(ref, x, t_guess; maxiter = 8) -> Float64

The epoch `τ` within half a period of `t_guess` at which the reference position
is closest to the position of `x`: the best of 64 equally spaced epochs, refined
by Newton's method on `φ(τ) = ½|r − r_ref(τ)|²` (as in
[`orbit_distance`](@ref)). Used to measure a deviation from the reference orbit
without the drift along it.
"""
function nearest_epoch(ref::ReferenceOrbit, x::AbstractVector, t_guess::Real; maxiter::Integer = 8)
    sys = ref.system
    r = SVector(x[1], x[2], x[3])
    # coarse search over one period around the guess, so a phase drift of any
    # size does not send Newton to a distant local minimum
    cands = [float(t_guess) + (j / 64) * ref.period for j in -32:31]
    τ = cands[argmin([sum(abs2, r - state_at(ref, c)[SVector(1, 2, 3)]) for c in cands])]
    s = state_at(ref, τ)
    for _ in 1:maxiter
        d = r - SVector(s[1], s[2], s[3])
        v = SVector(s[4], s[5], s[6])
        a = cr3bp_eom(s, sys.μ)[SVector(4, 5, 6)]
        φ2 = dot(v, v) - dot(d, a)
        φ2 > 0 || break
        δ = dot(d, v) / φ2
        abs(δ) < 1e-14 && break
        τ += δ
        s = propagate(s, δ; sys)
    end
    return τ
end

"""
    FloquetMode(; phase_free = true)

Cancels the component of the deviation from the reference along the unstable
Floquet mode. With `M(τ) = Φ(τ + T, τ)` having unstable multiplier `λ_u`, right
eigenvector `v_u` and left eigenvector `w_u` (`w_uᵀ v_u = 1`), the deviation
`δx = x − x_ref(τ)` has unstable coordinate `c = w_uᵀ δx`. The minimum-norm
impulse that sets it to zero is

    Δv = −c w_v / |w_v|²,

with `w_v` the velocity part of `w_u`. The centre and trivial modes are left
alone, so the controller removes exponential growth but not drift along the
orbit or the family.

With `phase_free = true` the deviation is taken from the nearest point of the
reference, `τ = nearest_epoch(ref, x, t)`, rather than from `x_ref(t)`. Drift
along the orbit is then not counted as deviation; measured at the same time, it
grows without bound under this controller and its nonlinear part leaks into `c`
(in the noise-free test from 1 km and 1 cm/s, 22.6 mm/s over a year against
3.8 mm/s for the phase-free version).
"""
Base.@kwdef struct FloquetMode <: Controller
    phase_free::Bool = true
end

"""
    unstable_mode(ref, t) -> (λ, v, w)

Unstable Floquet multiplier of the reference and its right (`v`) and left (`w`)
eigenvectors at epoch `t`, real, scaled so that `wᵀ v = 1`.
"""
function unstable_mode(ref::ReferenceOrbit, t::Real)
    E = eigen(Matrix(monodromy_at(ref, t)))
    i = argmax(abs.(E.values))
    imag(E.values[i]) == 0 || error("unstable_mode: the largest multiplier is not real")
    W = inv(E.vectors)
    v = real.(E.vectors[:, i])
    w = real.(W[i, :])
    s = dot(w, v)
    return real(E.values[i]), SVector{6}(v), SVector{6}(w / s)
end

function command(c::FloquetMode, ref::ReferenceOrbit, t::Real, x::AbstractVector)
    τ = c.phase_free ? nearest_epoch(ref, x, t) : float(t)
    _, _, w = unstable_mode(ref, τ)
    δx = SVector{6,Float64}(x) - state_at(ref, τ)
    wv = SVector(w[4], w[5], w[6])
    return -(dot(w, δx) / dot(wv, wv)) * wv
end

# -----------------------------------------------------------------------------
# Discrete linear-quadratic control
# -----------------------------------------------------------------------------

"""
    LinearQuadratic(ref, phase; horizon = 10, σ_r, σ_v, σ_u)

Finite-horizon discrete LQ control with one impulse per revolution at orbital
`phase` (fraction of the period from apolune). Between maneuvers the deviation
from the reference obeys `δx_{k+1} = M (δx_k + B u_k)`, with `M` the monodromy
matrix seen from the maneuver epoch, so the problem is time-invariant. The cost

    Σₖ δxₖᵀ Q δxₖ + uₖᵀ R uₖ,   Q = diag(I/σ_r², I/σ_v²),  R = I/σ_u²

(Bryson's rule: σ are the acceptable sizes of each quantity, nondimensional) is
minimized over `horizon` revolutions by the backward Riccati recursion with
`A = M`, `G = M B`:

    K = (R + Gᵀ P G)⁻¹ Gᵀ P A,   P ← Q + Aᵀ P A − Aᵀ P G K,   P_H = Q,

and the first gain is applied at every epoch (receding horizon), `u = −K δx`.
Weights are to be tuned on one seed set and reported on another.

With `phase_free = false` (the default) the deviation is `δx = x − x_ref(t)`,
so the controller also holds the phase along the orbit. With
`phase_free = true` it is taken from the nearest point of the reference,
`τ = nearest_epoch(ref, x, t)`, as for [`FloquetMode`](@ref): the same gain, but
drift along the orbit is not counted as deviation and not paid for.
"""
struct LinearQuadratic <: Controller
    phase::Float64
    gain::SMatrix{3,6,Float64,18}
    phase_free::Bool
end

function LinearQuadratic(ref::ReferenceOrbit, phase::Real; horizon::Integer = 10,
                         σ_r::Real, σ_v::Real, σ_u::Real, phase_free::Bool = false)
    horizon >= 1 || throw(ArgumentError("horizon must be at least 1"))
    A = Matrix(monodromy_at(ref, phase * ref.period))
    G = A * Matrix(B_VEL)
    Q = Diagonal(vcat(fill(1 / σ_r^2, 3), fill(1 / σ_v^2, 3)))
    R = Diagonal(fill(1 / σ_u^2, 3))
    P = Matrix(Q)
    K = zeros(3, 6)
    for _ in 1:horizon
        K = (R + G' * P * G) \ (G' * P * A)
        P = Q + A' * P * A - A' * P * G * K
        P = (P + P') / 2
    end
    return LinearQuadratic(Float64(phase), SMatrix{3,6}(K), phase_free)
end

function command(c::LinearQuadratic, ref::ReferenceOrbit, t::Real, x::AbstractVector)
    τ = c.phase_free ? nearest_epoch(ref, x, t) : float(t)
    δx = SVector{6,Float64}(x) - state_at(ref, τ)
    return -(c.gain * δx)
end

"""
    closed_loop_matrix(c::LinearQuadratic, ref) -> SMatrix{6,6}

`M (I − B K)`: the map of the deviation over one revolution under the LQ gain.
Its spectral radius below 1 means the linearized loop is stable.
"""
closed_loop_matrix(c::LinearQuadratic, ref::ReferenceOrbit) =
    monodromy_at(ref, c.phase * ref.period) * (SMatrix{6,6,Float64,36}(I) - B_VEL * c.gain)

# -----------------------------------------------------------------------------
# Distance from the reference orbit, ignoring phase
# -----------------------------------------------------------------------------

"""
    OrbitTable(ref; n = 2000)

States of the reference at `n` equally spaced epochs over one period, for
[`orbit_distance`](@ref).
"""
struct OrbitTable
    ref::ReferenceOrbit
    times::Vector{Float64}
    states::Vector{SVector{6,Float64}}
end

function OrbitTable(ref::ReferenceOrbit; n::Integer = 2000)
    ts = collect(range(0, ref.period; length = n + 1))[1:n]
    return OrbitTable(ref, ts, [state_at(ref, t) for t in ts])
end

"""
    orbit_distance(table, x) -> Float64

Distance from the position of `x` to the nearest point of the reference orbit,
whatever its phase (nondimensional). Takes the nearest tabulated point, then
refines the epoch by Newton's method on `φ(τ) = ½|r − r_ref(τ)|²`:
`φ' = −(r − p)·v`, `φ'' = |v|² − (r − p)·a`.
"""
function orbit_distance(tab::OrbitTable, x::AbstractVector)
    r = SVector(x[1], x[2], x[3])
    pos(s) = SVector(s[1], s[2], s[3])
    i = argmin([sum(abs2, r - pos(s)) for s in tab.states])
    s = tab.states[i]
    sys = tab.ref.system
    for _ in 1:6
        d = r - pos(s)
        v = SVector(s[4], s[5], s[6])
        a = cr3bp_eom(s, sys.μ)[SVector(4, 5, 6)]
        φ1 = -dot(d, v)
        φ2 = dot(v, v) - dot(d, a)
        φ2 > 0 || break
        δ = -φ1 / φ2
        abs(δ) < 1e-14 && break
        s = propagate(s, δ; sys)
    end
    return norm(r - pos(s))
end

# -----------------------------------------------------------------------------
# The closed loop without noise
# -----------------------------------------------------------------------------

"""
    simulate_noise_free(ref, controller, δx0; revs = 56, phase = 0.0, threshold = 0.0,
                        table = OrbitTable(ref))

Fly `revs` revolutions with one maneuver per revolution at orbital `phase`,
starting from the reference state at the first maneuver epoch plus `δx0`.
Perfect knowledge, perfect execution and no disturbances. Commands smaller than
`threshold` (nondimensional speed) are skipped.

Returns a named tuple:
- `times`: maneuver epochs
- `dv`: executed impulses (`SVector{3}`)
- `deviation`: position deviation from the reference at the same time, at each
  maneuver epoch
- `distance`: [`orbit_distance`](@ref) at each maneuver epoch and at each
  half-revolution point between them (`2 revs` values)
- `final_state`: the state after the last revolution
"""
function simulate_noise_free(ref::ReferenceOrbit, c::Controller, δx0::AbstractVector;
                             revs::Integer = 56, phase::Real = 0.0, threshold::Real = 0.0,
                             table::OrbitTable = OrbitTable(ref))
    T = ref.period
    sys = ref.system
    x = state_at(ref, phase * T) + SVector{6,Float64}(δx0)
    times = Float64[]
    dvs = SVector{3,Float64}[]
    dev = Float64[]
    dist = Float64[]
    for k in 0:revs-1
        t = (k + phase) * T
        u = command(c, ref, t, x)
        norm(u) < threshold && (u = zero(u))
        x = x + B_VEL * u
        push!(times, t)
        push!(dvs, u)
        push!(dev, norm((x - state_at(ref, t))[SVector(1, 2, 3)]))
        push!(dist, orbit_distance(table, x))
        x = propagate(x, T / 2; sys)
        push!(dist, orbit_distance(table, x))
        x = propagate(x, T / 2; sys)
    end
    return (; times, dv = dvs, deviation = dev, distance = dist, final_state = x)
end
