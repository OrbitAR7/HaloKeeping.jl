# =============================================================================
# The 9:2 NRHO reference orbit: multiple shooting, STM history, Floquet multipliers
# =============================================================================
#
# Units and frame: nondimensional Earth-Moon CR3BP, rotating frame. Times are
# measured from the first patch point, which lies on the xz-plane at apolune.

"""
    ReferenceOrbit

A periodic CR3BP orbit stored as `N` patch points equally spaced in time, with the
state transition matrix of each segment.

# Fields
- `system::CR3BPSystem`
- `period::Float64`: nondimensional period `T`
- `times::Vector{Float64}`: patch epochs `tᵢ = (i - 1) T / N`, `i = 1..N`
- `states::Vector{SVector{6,Float64}}`: patch states `x(tᵢ)`
- `segment_stms::Vector{SMatrix{6,6,Float64,36}}`: `Φ(tᵢ₊₁, tᵢ)`, the last one
  ending at `T`
- `monodromy::SMatrix{6,6,Float64,36}`: `Φ(T, 0)`, the product of the segment STMs

Build one with [`reference_orbit`](@ref).
"""
struct ReferenceOrbit
    system::CR3BPSystem
    period::Float64
    times::Vector{Float64}
    states::Vector{SVector{6,Float64}}
    segment_stms::Vector{SMatrix{6,6,Float64,36}}
    monodromy::SMatrix{6,6,Float64,36}
end

Base.show(io::IO, r::ReferenceOrbit) =
    print(io, "ReferenceOrbit(period = ", r.period, ", ", length(r.states), " patch points)")

"""
    multiple_shooting(states, period; sys = SYSTEM, tol = 1e-12, maxiter = 20)
        -> Vector{SVector{6,Float64}}

Correct `N` patch states, spaced `period / N` apart in time, into a periodic orbit
with that fixed `period`.

Unknowns are the `6N` patch components. Constraints are the `6N` continuity and
periodicity defects `x(Xᵢ, T/N) - Xᵢ₊₁` (with `X_{N+1} = X₁`) and a phase
condition `y(X₁) = 0` that pins the first patch to the xz-plane. In an autonomous
Hamiltonian system the defect Jacobian is rank deficient by one at a fixed period
(the energy direction), so the `6N + 1` equations are solved by Gauss-Newton
(least squares). The equations are derived in docs/derivations.md.

Stops when the largest defect is below `tol`. Throws an error if that does not
happen within `maxiter` iterations.
"""
function multiple_shooting(states::AbstractVector, period::Real; sys::CR3BPSystem = SYSTEM,
                           tol::Real = 1e-12, maxiter::Integer = 20)
    N = length(states)
    N >= 2 || throw(ArgumentError("need at least two patch points"))
    h = period / N
    X = [SVector{6,Float64}(s) for s in states]
    for iter in 1:maxiter
        F = zeros(6N + 1)
        J = zeros(6N + 1, 6N)
        for i in 1:N
            xf, Φ = propagate_stm(X[i], h; sys)
            j = i == N ? 1 : i + 1
            rows = 6(i - 1)+1:6i
            F[rows] = xf - X[j]
            J[rows, 6(i - 1)+1:6i] = Φ
            J[rows, 6(j - 1)+1:6j] -= I(6)
        end
        F[end] = X[1][2]
        J[end, 2] = 1.0
        maximum(abs, F) < tol && return X
        δ = -(qr(J) \ F)
        X = [X[i] + SVector{6}(δ[6(i - 1)+1:6i]) for i in 1:N]
    end
    error("multiple_shooting: defects not below $tol after $maxiter iterations")
end

"""
    reference_orbit(; sys = SYSTEM, n_patch = 20, seed = nothing, period = nrho_9_2_period(sys))
        -> ReferenceOrbit

The Earth-Moon 9:2 southern L2 NRHO: nine revolutions in two synodic months.

1. Seed: `seed` (an `OrbitalMechanics.PeriodicOrbit` at apolune), by default
   `LiouvilleMixtures.nrho_9_2(sys)`, which continues the southern L2 halo family
   with OrbitalMechanics.jl and solves for the 9:2 period by single shooting.
2. Propagate the seed with Vern9 to `n_patch` epochs equally spaced over `period`.
3. Correct by [`multiple_shooting`](@ref) at the fixed `period`.
4. Store the segment STMs and their product, the monodromy matrix.

The first patch point is the apolune crossing of the xz-plane.
"""
function reference_orbit(; sys::CR3BPSystem = SYSTEM, n_patch::Integer = 20, seed = nothing,
                         period::Real = nrho_9_2_period(sys))
    s = seed === nothing ? nrho_9_2(sys) : seed
    h = period / n_patch
    guess = [propagate(s.x0, (i - 1) * h; sys) for i in 1:n_patch]
    X = multiple_shooting(guess, period; sys)
    stms = [propagate_stm(X[i], h; sys)[2] for i in 1:n_patch]
    M = foldl((A, Φ) -> Φ * A, stms; init = SMatrix{6,6,Float64,36}(I))
    times = [(i - 1) * h for i in 1:n_patch]
    return ReferenceOrbit(sys, Float64(period), times, X, stms, M)
end

# index of the patch segment that contains τ ∈ [0, T)
_segment(r::ReferenceOrbit, τ) = clamp(floor(Int, τ / (r.period / length(r.states))) + 1, 1, length(r.states))

"""
    state_at(ref, t) -> SVector{6}

Reference state at nondimensional time `t` (any real; the orbit is periodic),
propagated from the nearest patch point at or before `t mod T`.
"""
function state_at(r::ReferenceOrbit, t::Real)
    τ = mod(t, r.period)
    i = _segment(r, τ)
    return propagate(r.states[i], τ - r.times[i]; sys = r.system)
end

"""
    stm_between(ref, t1, t2) -> SMatrix{6,6}

State transition matrix `Φ(t2, t1)` along the reference, for `t2 ≥ t1`. Built by
composing propagations between patch epochs, so no matrix is ever inverted. Its
size grows by about the unstable Floquet multiplier per revolution.
"""
function stm_between(r::ReferenceOrbit, t1::Real, t2::Real)
    t2 >= t1 || throw(ArgumentError("stm_between needs t2 ≥ t1"))
    N = length(r.states)
    h = r.period / N
    ε = 1e-12 * max(1.0, abs(t2))        # times closer than this count as equal
    Φ = SMatrix{6,6,Float64,36}(I)
    t = float(t1)
    k = round(Int, t / h)                # patch epoch k·h (unwrapped), if t is on one
    on_patch = abs(t - k * h) <= ε
    on_patch || (k = floor(Int, t / h))
    while t2 - t > ε
        next = (k + 1) * h
        if on_patch && next <= t2 + ε
            Φ = r.segment_stms[mod(k, N)+1] * Φ          # a whole stored segment
            t = next
        else
            stop = min(next, float(t2))
            Φ = propagate_stm(state_at(r, t), stop - t; sys = r.system)[2] * Φ
            t = stop
            stop == next || break
        end
        k += 1
        on_patch = true
    end
    return Φ
end

"""
    stm_at(ref, t) -> SMatrix{6,6}

`Φ(t, 0)` along the reference, for `t ≥ 0`. Shorthand for `stm_between(ref, 0, t)`.
"""
stm_at(r::ReferenceOrbit, t::Real) = stm_between(r, 0.0, t)

"""
    monodromy(ref) -> SMatrix{6,6}

`Φ(T, 0)`, the product of the stored segment STMs.
"""
monodromy(r::ReferenceOrbit) = r.monodromy

"""
    monodromy_at(ref, t) -> SMatrix{6,6}

The monodromy matrix seen from epoch `t`, `Φ(t + T, t)`. It is similar to
`monodromy(ref)`, so it has the same Floquet multipliers; its eigenvectors are the
Floquet modes at that epoch.
"""
monodromy_at(r::ReferenceOrbit, t::Real) = stm_between(r, t, t + r.period)

"""
    floquet_multipliers(ref) -> Vector{ComplexF64}

Eigenvalues of the monodromy matrix, sorted by decreasing magnitude.
"""
floquet_multipliers(r::ReferenceOrbit) =
    sort(ComplexF64.(eigvals(Matrix(r.monodromy))); by = abs, rev = true)

"""
    reciprocal_pairs(λ) -> Vector{Tuple{ComplexF64,ComplexF64}}

Group the six multipliers of a symplectic matrix into the three pairs whose
products are closest to 1 (`λ` with `1/λ`, which for a multiplier on the unit
circle is its complex conjugate). Pairs are chosen greedily by `|λᵢλⱼ − 1|`.
"""
function reciprocal_pairs(λ::AbstractVector)
    iseven(length(λ)) || throw(ArgumentError("need an even number of multipliers"))
    left = collect(ComplexF64.(λ))
    pairs = Tuple{ComplexF64,ComplexF64}[]
    while !isempty(left)
        best, bi, bj = Inf, 0, 0
        for i in eachindex(left), j in i+1:lastindex(left)
            d = abs(left[i] * left[j] - 1)
            d < best && ((best, bi, bj) = (d, i, j))
        end
        push!(pairs, (left[bi], left[bj]))
        deleteat!(left, (bi, bj))
    end
    return pairs
end

"""
    stability_index(ref) -> Float64

`ν = ½ (|λ_max| + 1/|λ_max|)` for the Floquet multiplier of largest magnitude:
Davis et al. (AAS 17-269, 2017), eq. (1). Equal to 1 for a linearly stable orbit.
"""
function stability_index(r::ReferenceOrbit)
    λ = abs(first(floquet_multipliers(r)))
    return (λ + 1 / λ) / 2
end

"""
    jacobi_constant(ref) -> Float64

Jacobi constant `C = 2U − |v|²` of the reference (nondimensional), evaluated at
the first patch point; see `OrbitalMechanics.jacobi_constant`.
"""
jacobi_constant(r::ReferenceOrbit) = jacobi_constant(r.states[1], r.system.μ)

"""
    moon_distance(x, sys = SYSTEM) -> Float64

Distance of the rotating-frame state `x` from the Moon at `(1 − μ, 0, 0)`,
nondimensional.
"""
moon_distance(x::AbstractVector, sys::CR3BPSystem = SYSTEM) =
    sqrt((x[1] - (1 - sys.μ))^2 + x[2]^2 + x[3]^2)

"""
    perilune_radius(ref) -> Float64

Distance from the Moon's centre at perilune, nondimensional (multiply by
`length_unit` for km). The orbit is symmetric about the xz-plane, so perilune is
its second plane crossing, half a period after apolune.
"""
perilune_radius(r::ReferenceOrbit) = moon_distance(state_at(r, r.period / 2), r.system)

"""
    apolune_radius(ref) -> Float64

Distance from the Moon's centre at apolune (the first patch point),
nondimensional.
"""
apolune_radius(r::ReferenceOrbit) = moon_distance(r.states[1], r.system)

"""
    true_anomaly(ref, t) -> Float64

Osculating true anomaly (degrees, in `[0, 360)`) of the reference at time `t`,
about the Moon: the state is moved to the Moon's centre and to inertial axes
aligned with the rotating frame at that instant (`v + ẑ × r`), and the anomaly is
measured from the eccentricity vector of the two-body orbit with the Moon's
gravitational parameter (`μ` in these units). 0° at perilune and 180° at apolune
for the NRHO. Used to state burn phases in the true anomaly that the
literature uses.
"""
function true_anomaly(r::ReferenceOrbit, t::Real)
    sys = r.system
    μ = sys.μ
    x = state_at(r, t)
    p = SVector(x[1] - (1 - μ), x[2], x[3])
    v = SVector(x[4] - p[2], x[5] + p[1], x[6])
    ρ = norm(p)
    e = ((dot(v, v) - μ / ρ) * p - dot(p, v) * v) / μ
    ν = acos(clamp(dot(e, p) / (norm(e) * ρ), -1.0, 1.0))
    d = rad2deg(dot(p, v) >= 0 ? ν : 2π - ν)
    return d >= 360 ? d - 360 : d
end
