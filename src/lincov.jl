# =============================================================================
# Linear covariance analysis of the closed loop
# =============================================================================
#
# Units and frame: nondimensional Earth-Moon CR3BP, rotating frame, except the
# annual ΔV, which is in m/s per year (named *_mps). One maneuver per revolution
# at apolune, as in the Monte Carlo harness. Dispersions are deviations from the
# reference at the apolune crossing of the xz-plane; the map from one crossing to
# the next is the monodromy matrix followed by the projection onto the crossing
# plane, the linearization of the event-based timing that `run_trial` uses.

"""
    section_projection(ref, t = 0.0) -> SMatrix{6,6}

`Π = I − f e₂ᵀ / f₂`, with `f` the vector field on the reference at `t`. A
deviation `δx` taken at a fixed time becomes `Π δx` when it is taken at the
crossing of the plane `y = y_ref(t)` instead: the crossing moves by
`δτ = −δy / ẏ`, which adds `f δτ`. `Π f = 0`, so drift along the orbit is removed.
"""
function section_projection(ref::ReferenceOrbit, t::Real = 0.0)
    f = cr3bp_eom(state_at(ref, t), ref.system.μ)
    e2 = SVector(0.0, 1.0, 0.0, 0.0, 0.0, 0.0)
    return SMatrix{6,6,Float64,36}(I) - f * e2' / f[2]
end

# -----------------------------------------------------------------------------
# Linear gains of the controllers, u = −K δx
# -----------------------------------------------------------------------------

"""
    linear_gain(controller, ref; t = 0.0) -> SMatrix{3,6}

The gain `K` of the controller linearized about the reference at the maneuver
epoch `t`, so that `u ≈ −K δx`.

- [`XAxisCrossing`](@ref): from the targeting sensitivity. With `g` the gradient
  of the crossing x-velocity, `horizon` periods ahead, with respect to the state
  (corrected for the shift of the crossing time, as in the corrector), and
  `g_u = Bᵀ g`, the minimum-norm burn is `u = −g_u (gᵀ δx)/|g_u|²`, so
  `K = g_u gᵀ / |g_u|²`. The nominal SRP model and the fallback horizons are not
  part of the linearization.
- [`FloquetMode`](@ref): `K = w_v w_uᵀ / |w_v|²` (left unstable eigenvector).
- [`LinearQuadratic`](@ref) with `phase_free = true`: the gain composed with the
  projection that removes drift along the orbit,
  `K (I − f [v; 0]ᵀ / |v|²)`. The phase-holding version measures deviation at a
  fixed time, which the crossing-plane formulation here does not represent, so
  it throws an `ArgumentError`.

`K f = 0` for all three: none responds to drift along the orbit.
"""
function linear_gain(c::XAxisCrossing, ref::ReferenceOrbit; t::Real = 0.0)
    τ = c.horizon * ref.period
    Φ = stm_between(ref, t, t + τ)
    xs = state_at(ref, t + τ)
    f = cr3bp_eom(xs, ref.system.μ)
    g = SVector{6}(ntuple(j -> Φ[4, j] - f[4] * Φ[2, j] / xs[5], Val(6)))
    gu = SVector(g[4], g[5], g[6])
    return SMatrix{3,6}(gu * g' / dot(gu, gu))
end

function linear_gain(::FloquetMode, ref::ReferenceOrbit; t::Real = 0.0)
    _, _, w = unstable_mode(ref, t)
    wv = SVector(w[4], w[5], w[6])
    return SMatrix{3,6}(wv * w' / dot(wv, wv))
end

function linear_gain(c::LinearQuadratic, ref::ReferenceOrbit; t::Real = 0.0)
    c.phase_free || throw(ArgumentError("the phase-holding LQ gain is not represented in crossing-plane coordinates"))
    x = state_at(ref, t)
    f = cr3bp_eom(x, ref.system.μ)
    v = SVector(x[4], x[5], x[6])
    p = SVector(v[1], v[2], v[3], 0.0, 0.0, 0.0) / dot(v, v)
    return c.gain * (SMatrix{6,6,Float64,36}(I) - f * p')
end

# -----------------------------------------------------------------------------
# Expected length of a Gaussian impulse
# -----------------------------------------------------------------------------

"""
    expected_norm(Σ) -> Float64

`E|u|` for `u ~ N(0, Σ)` in three dimensions. With eigenvalues `λᵢ` of `Σ`,

    E|u| = √(2/π) ∫₀^∞ (1 − Πᵢ (1 + λᵢ s²)^(−1/2)) / s² ds,

which follows from `√Q = (2√π)⁻¹ ∫₀^∞ (1 − e^(−tQ)) t^(−3/2) dt` and
`E e^(−tQ) = Πᵢ (1 + 2tλᵢ)^(−1/2)` for `Q = Σᵢ λᵢ zᵢ²`. Evaluated by Simpson's rule
after the substitution `s = c tan θ`, which makes the integrand smooth and finite
on `[0, π/2]`; 400 intervals give about 1e-10 relative accuracy.
"""
function expected_norm(Σ::AbstractMatrix)
    λ = max.(eigvals(Symmetric(Matrix(Σ))), 0.0)
    S = sum(λ)
    S == 0 && return 0.0
    c = 1 / sqrt(S / 3)
    g(θ) = θ == 0 ? c * S / 2 :
           θ >= π / 2 ? 1 / c :
           (1 - prod(l -> (1 + l * (c * tan(θ))^2)^(-0.5), λ)) / (c * sin(θ)^2)
    n = 400
    h = (π / 2) / n
    acc = g(0.0) + g(π / 2)
    for k in 1:n-1
        acc += (isodd(k) ? 4 : 2) * g(k * h)
    end
    return sqrt(2 / π) * acc * h / 3
end

# -----------------------------------------------------------------------------
# The covariance recursion
# -----------------------------------------------------------------------------

# Expected execution-error covariance given the command covariance U.
_exec_cov(::Nothing, U) = zero(SMatrix{3,3,Float64,9})
_exec_cov(m::RandomDirectionError, U) = (m.magnitude^2 / 3) * SMatrix{3,3,Float64,9}(I)
function _exec_cov(m::GatesModel, U)
    E = SMatrix{3,3,Float64,9}(I)
    trU = tr(U)
    W = m.σ3^2 * E + m.σ2^2 * U + m.σ4^2 * (trU * E - U)
    # E[û ûᵀ] is not a function of U; approximated by U / tr U. Exact (the term
    # vanishes) when the fixed part is isotropic, σ1 = σ3.
    trU > 0 && (W += (m.σ1^2 - m.σ3^2) * U / trU)
    return W
end

"""
    lincov_recursion(M, Π, K; nav, mode, insertion, Q, execution, revs)
        -> (; P, U, expected_dv)

The covariance recursion for one maneuver per revolution. With `δx` the
dispersion before the maneuver, `e ~ N(0, nav)` the navigation error and `w` the
execution error,

- `mode = :truth` (Davis et al.'s procedure): `u = −K δx`, then
  `δx⁺ = δx + e + B(u + w)`, so
  `P⁺ = (I − BK) P (I − BK)ᵀ + nav + B W Bᵀ` and `U = K P Kᵀ`;
- `mode = :knowledge`: `u = −K (δx + e)`, `δx⁺ = δx + B(u + w)`, so
  `P⁺ = (I − BK) P (I − BK)ᵀ + BK nav KᵀBᵀ + B W Bᵀ` and `U = K (P + nav) Kᵀ`;

then `P ← Π (M P⁺ Mᵀ + Q) Πᵀ`, starting from `P = insertion`. `W` is the expected
execution covariance for the command covariance `U` (exact for the Gates
model's proportional terms and for an isotropic fixed part). Returns the
dispersion covariance before (`P`) and just after (`P_after`, before the coast)
each maneuver, the command covariances `U`, and `E|u|` for each
(`expected_dv`, nondimensional).

The arguments are plain matrices, so the recursion also serves for test loops
that are not orbits.
"""
function lincov_recursion(M::AbstractMatrix, Π::AbstractMatrix, K::AbstractMatrix; nav::AbstractMatrix,
                          mode::Symbol = :truth, insertion::AbstractMatrix, Q::AbstractMatrix = zeros(6, 6),
                          execution = nothing, revs::Integer)
    mode in (:truth, :knowledge) || throw(ArgumentError("mode must be :truth or :knowledge"))
    S(A) = SMatrix{6,6,Float64,36}(A)
    M, Π, R, Q = S(M), S(Π), S(nav), S(Q)
    K = SMatrix{3,6,Float64,18}(K)
    A = SMatrix{6,6,Float64,36}(I) - B_VEL * K
    P = S(insertion)
    Ps = SMatrix{6,6,Float64,36}[]
    Pps = SMatrix{6,6,Float64,36}[]
    Us = SMatrix{3,3,Float64,9}[]
    edv = Float64[]
    for _ in 1:revs
        push!(Ps, P)
        U = mode === :truth ? K * P * K' : K * (P + R) * K'
        U = (U + U') / 2
        push!(Us, U)
        push!(edv, expected_norm(U))
        W = _exec_cov(execution, U)
        noise = mode === :truth ? R : B_VEL * K * R * K' * B_VEL'
        Pp = A * P * A' + noise + B_VEL * W * B_VEL'
        push!(Pps, (Pp + Pp') / 2)
        P = Π * (M * Pp * M' + Q) * Π'
        P = (P + P') / 2
    end
    return (; P = Ps, P_after = Pps, U = Us, expected_dv = edv)
end

_diag6(σ_r, σ_v) = SMatrix{6,6,Float64,36}(Diagonal(SVector(σ_r^2, σ_r^2, σ_r^2, σ_v^2, σ_v^2, σ_v^2)))

"""
    lincov(setup; process_noise = nothing, nav = nothing, insertion = nothing) -> NamedTuple

Linear covariance analysis of a [`MonteCarloSetup`](@ref): its controller's
[`linear_gain`](@ref), navigation error and mode, insertion error, execution
model and number of revolutions, about the reference at apolune. Not
represented: the minimum-maneuver threshold, the fallback horizons, SRP (unless
given as `process_noise`, a [`ProcessNoise`](@ref) applied over each
revolution, as Davis et al. do in their linear analysis), desaturations and
failures. `nav` and `insertion` (6×6) override the setup's isotropic
covariances, for budgets by source.

Returns `(; P, P_after, U, expected_dv, mean_annual_dv_mps)`: the recursion of
[`lincov_recursion`](@ref) and the mean annual ΔV, `Σ E|uₖ|` over the time of
`revs` reference periods, in m/s per year.
"""
function lincov(s::MonteCarloSetup; process_noise::Union{Nothing,ProcessNoise} = nothing,
                nav = nothing, insertion = nothing)
    ref = s.ref
    sys = ref.system
    T = ref.period
    K = linear_gain(s.controller, ref)
    M = monodromy(ref)
    Π = section_projection(ref)
    Q = process_noise === nothing ? zeros(6, 6) : process_noise_cov(process_noise, state_at(ref, 0.0), T; sys)
    R = nav === nothing ? _diag6(s.navigation.σ_r, s.navigation.σ_v) : nav
    P0 = insertion === nothing ? _diag6(s.insertion.σ_r, s.insertion.σ_v) : insertion
    r = lincov_recursion(M, Π, K; nav = R, mode = s.navigation.mode, insertion = P0, Q,
                         execution = s.execution, revs = s.revs)
    years = s.revs * T * time_unit(sys) / (SECONDS_PER_DAY * 365.25)
    annual = sum(r.expected_dv) * velocity_unit(sys) * 1000 / years
    return (; r..., mean_annual_dv_mps = annual)
end

# square root of a positive semidefinite matrix (for sampling with singular covariances)
function _psd_sqrt(A::AbstractMatrix)
    E = eigen(Symmetric(Matrix(A)))
    return E.vectors * Diagonal(sqrt.(max.(E.values, 0.0)))
end

"""
    lincov_samples(setup, n; process_noise = nothing, rng = Xoshiro(0)) -> Vector{Float64}

Annual ΔV (m/s per year) of `n` runs of the linearized loop: the same recursion
as [`lincov`](@ref), but with sampled insertion, navigation, execution and
process noise instead of covariances. Execution errors are drawn from the
execution model for each sampled command. Used for the 99th percentile, which
the covariances alone do not give.
"""
function lincov_samples(s::MonteCarloSetup, n::Integer; process_noise::Union{Nothing,ProcessNoise} = nothing,
                        rng::AbstractRNG = Xoshiro(0))
    ref = s.ref
    sys = ref.system
    T = ref.period
    K = linear_gain(s.controller, ref)
    M = SMatrix{6,6,Float64,36}(monodromy(ref))
    Π = section_projection(ref)
    LQ = process_noise === nothing ? zeros(6, 6) :
         _psd_sqrt(process_noise_cov(process_noise, state_at(ref, 0.0), T; sys))
    LQ = SMatrix{6,6,Float64,36}(LQ)
    nav = s.navigation
    years = s.revs * T * time_unit(sys) / (SECONDS_PER_DAY * 365.25)
    scale = velocity_unit(sys) * 1000 / years
    out = Vector{Float64}(undef, n)
    for i in 1:n
        δx = _draw(s.insertion.σ_r, s.insertion.σ_v, rng)
        total = 0.0
        for _ in 1:s.revs
            e = _draw(nav.σ_r, nav.σ_v, rng)
            u = nav.mode === :truth ? -(K * δx) : -(K * (δx + e))
            total += norm(u)
            w = s.execution === nothing ? zero(SVector{3,Float64}) : execution_error(s.execution, u, rng)
            δx = nav.mode === :truth ? δx + e + B_VEL * (u + w) : δx + B_VEL * (u + w)
            q = LQ * SVector{6}(ntuple(_ -> randn(rng), Val(6)))
            δx = Π * (M * δx + q)
        end
        out[i] = total * scale
    end
    return out
end

# -----------------------------------------------------------------------------
# Second-order moments
# -----------------------------------------------------------------------------

"""
    second_order_moments(Φ, Ψ, P) -> (m, C)

Mean and covariance of `y = Φ x + ½ Ψ(x, x)` for `x ~ N(0, P)`, with
`Ψ[i, j, k] = ∂²yᵢ/∂xⱼ∂xₖ` (a second-order state transition tensor, for example
from `LiouvilleMixtures.propagate_tensors`). For a Gaussian `x` the odd moments
vanish, so

    mᵢ = ½ Σⱼₖ Ψᵢⱼₖ Pⱼₖ,
    Cᵢⱼ = (Φ P Φᵀ)ᵢⱼ + ½ tr(Ψᵢ P Ψⱼ P),

with `Ψᵢ` the matrix `Ψ[i, :, :]`. Exact for the quadratic map; for a flow it is
the second-order prediction of the propagated mean and covariance, which the
linear analysis (`m = 0`, `C = Φ P Φᵀ`) leaves out.
"""
function second_order_moments(Φ::AbstractMatrix, Ψ::AbstractArray{<:Real,3}, P::AbstractMatrix)
    n = size(Φ, 1)
    size(Ψ) == (n, size(P, 1), size(P, 1)) || throw(DimensionMismatch("Ψ must be n×m×m"))
    Pm = Matrix(P)
    Ψs = [Matrix(Ψ[i, :, :]) for i in 1:n]
    m = [0.5 * sum(Ψs[i] .* Pm) for i in 1:n]
    C = Matrix(Φ) * Pm * Matrix(Φ)'
    for i in 1:n, j in 1:n
        C[i, j] += 0.5 * tr(Ψs[i] * Pm * Ψs[j] * Pm)
    end
    return m, (C + C') / 2
end

"""
    reference_tensors(ref, ts; t0 = 0.0) -> LiouvilleMixtures.TransitionTensors

State, first-order (`Φ`) and second-order (`Ψ`) state transition tensors of the
reference from epoch `t0` to each elapsed time in `ts`, from
`LiouvilleMixtures.propagate_tensors` (Vern9, tolerances 1e-13). Fields `t`, `x`,
`Φ`, `Ψ`, one entry per time.
"""
reference_tensors(ref::ReferenceOrbit, ts::AbstractVector; t0::Real = 0.0) =
    propagate_tensors(LiouvilleMixtures.CR3BP(ref.system), state_at(ref, t0), maximum(ts); order = 2, saveat = ts)
