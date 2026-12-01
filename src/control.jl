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
    xz_crossing(x, τ; sys = SYSTEM, accel = nothing, t0 = 0.0, tol = 1e-13, maxiter = 20)
        -> (x_c, τ_c)

Propagate `x` (at absolute time `t0`) and find the crossing of the xz-plane
(`y = 0`) nearest to the elapsed time `τ`, by Newton's method on the time,
`δτ = −y / ẏ`. `accel` is an extra time-dependent acceleration as in
[`propagate`](@ref). Returns the state at the crossing and the elapsed time to
it. Throws an error if it does not converge.
"""
function xz_crossing(x::AbstractVector, τ::Real; sys::CR3BPSystem = SYSTEM, accel = nothing,
                     t0::Real = 0.0, tol::Real = 1e-13, maxiter::Integer = 20)
    xc = propagate(x, τ; sys, accel, t0)
    for _ in 1:maxiter
        abs(xc[2]) < tol && return xc, τ
        δ = -xc[2] / xc[5]
        xc = propagate(xc, δ; sys, accel, t0 = t0 + τ)
        τ += δ
    end
    error("xz_crossing: no convergence in $maxiter iterations")
end

# -----------------------------------------------------------------------------
# x-axis crossing control
# -----------------------------------------------------------------------------

"""
    XAxisCrossing(; horizon = 6.5, fallbacks = (4.5, 2.5, 0.5), tol = 1e-11, maxiter = 15,
                  srp = nothing, max_dv = from_mm_per_s(2000.0))

x-axis crossing control as described by Davis et al. (AAS 17-269, pp. 6–7): at
each maneuver epoch, a single-shooting corrector varies the three components of
an impulse to make the rotating-frame x-velocity at the spacecraft's own
xz-plane crossing `horizon` reference periods later equal to the reference's
value at perilune. With maneuvers at apolune, a horizon of `k + 0.5`
revolutions lands on a perilune crossing; the crossing is found on the
spacecraft's trajectory, so drift along the orbit does not matter.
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

`max_dv` (nondimensional speed, default 2 m/s) rejects a converged solution
larger than it, which then counts as a failed solve at that horizon. Over a
6.5-revolution horizon the single equation has other roots far from the small
correction wanted: burns of 6 to 40 m/s that also give the target x-velocity at
some crossing, on a different orbit. In Monte Carlo runs at Davis et al.'s
medium navigation error, every failed trial (47 of 10 000 across
configurations) had accepted such a root, while no successful trial had a burn
above 0.84 m/s; 2 m/s lies between the two.
"""
Base.@kwdef struct XAxisCrossing <: Controller
    horizon::Float64 = 6.5
    fallbacks::Tuple{Vararg{Float64}} = (4.5, 2.5, 0.5)
    tol::Float64 = 1e-11
    maxiter::Int = 15
    srp::Union{Nothing,SRPModel} = nothing
    max_dv::Float64 = from_mm_per_s(2000.0)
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
        xc, τc = xz_crossing(xs, 0.0; sys, accel, t0 = t + τ)
        τ += τc                               # follow the crossing as u changes
        r = xc[4] - vx_ref
        abs(r) < c.tol && return (norm(u) <= c.max_dv ? u : nothing)
        f = cr3bp_eom(xs, sys.μ)
        g = SVector{3}(ntuple(j -> Φ[4, 3+j] - f[4] * Φ[2, 3+j] / xs[5], Val(3)))
        u -= g * (r / dot(g, g))
        abs(τ - τ0) < 0.25 * ref.period || return nothing   # lost the crossing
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
