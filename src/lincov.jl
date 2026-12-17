# =============================================================================
# Linear covariance analysis of the closed loop
# =============================================================================
#
# Units and frame: nondimensional Earth-Moon CR3BP, rotating frame, except the
# annual ΔV, which is in m/s per year (named *_mps). Maneuvers at a fixed phase
# after the apolune crossing, every `cadence` revolutions, as in the Monte Carlo
# harness. For maneuvers at apolune, dispersions are deviations from the
# reference at the apolune crossing of the xz-plane, and the map from one
# crossing to the next is the monodromy matrix followed by the projection onto
# the crossing plane, the linearization of the event-based timing that
# `run_trial` uses. Elsewhere, they are deviations at the maneuver epoch, a fixed
# time after the crossing (`burn_map`).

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

`bias`, if given, is a `NamedTuple` `(; b, σ_constant, σ_per_rev)` for an
input that adds `bₖ (ε + ηₖ)` to the dispersion over revolution `k`, before the
projection: `ε ~ N(0, σ_constant²)` is drawn once and held, `ηₖ ~ N(0,
σ_per_rev²)` afresh each revolution, and `b` holds one 6-vector per revolution.
The constant part correlates the revolutions, so its cross-covariance `C` with
the dispersion is carried along: `C⁺ = (I − BK) C`, then `P ← Π(M P⁺ Mᵀ + M C⁺ bₖᵀ
+ bₖ C⁺ᵀ Mᵀ + (σ_constant² + σ_per_rev²) bₖ bₖᵀ + Q)Πᵀ` and `C ← Π(M C⁺ + σ_constant²
bₖ)`. It models an error in the SRP coefficient (constant over a run) and area
(redrawn each revolution), with `bₖ` from [`srp_error_response`](@ref).

The arguments are plain matrices, so the recursion also serves for test loops
that are not orbits.
"""
function lincov_recursion(M::AbstractMatrix, Π::AbstractMatrix, K::AbstractMatrix; nav::AbstractMatrix,
                          mode::Symbol = :truth, insertion::AbstractMatrix, Q::AbstractMatrix = zeros(6, 6),
                          execution = nothing, revs::Integer, bias = nothing)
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
    bias === nothing || length(bias.b) >= revs ||
        throw(ArgumentError("bias.b needs one response per revolution"))
    C = zero(SVector{6,Float64})          # Cov(δx, ε) for the constant part of the bias
    for k in 1:revs
        push!(Ps, P)
        U = mode === :truth ? K * P * K' : K * (P + R) * K'
        U = (U + U') / 2
        push!(Us, U)
        push!(edv, expected_norm(U))
        W = _exec_cov(execution, U)
        noise = mode === :truth ? R : B_VEL * K * R * K' * B_VEL'
        Pp = A * P * A' + noise + B_VEL * W * B_VEL'
        push!(Pps, (Pp + Pp') / 2)
        if bias === nothing
            P = Π * (M * Pp * M' + Q) * Π'
        else
            b = SVector{6,Float64}(bias.b[k])
            Cp = A * C                     # navigation and execution errors are independent of ε
            MC = M * Cp
            P = Π * (M * Pp * M' + MC * b' + b * MC' + (bias.σ_constant^2 + bias.σ_per_rev^2) * (b * b') + Q) * Π'
            C = Π * (MC + bias.σ_constant^2 * b)
        end
        P = (P + P') / 2
    end
    return (; P = Ps, P_after = Pps, U = Us, expected_dv = edv)
end

_diag6(σ_r, σ_v) = SMatrix{6,6,Float64,36}(Diagonal(SVector(σ_r^2, σ_r^2, σ_r^2, σ_v^2, σ_v^2, σ_v^2)))

"""
    desaturation_cov(model, ref) -> SMatrix{6,6}

Covariance that one revolution of desaturation impulses adds to the dispersion
at the next apolune crossing: `Σₖ Φ(T, pₖT) B σ² I Bᵀ Φ(T, pₖT)ᵀ`, with `pₖ` the
model's phases after apolune, `σ` its per-axis 1σ and `B = [0; I₃]`. The
impulses are independent and Gaussian, so this is exact for the linearized
loop. Nondimensional.
"""
function desaturation_cov(m::DesaturationModel, ref::ReferenceOrbit)
    T = ref.period
    Q = zero(SMatrix{6,6,Float64,36})
    for p in m.phases
        Φ = stm_between(ref, p * T, T)
        G = Φ * B_VEL
        Q += m.σ^2 * (G * G')
    end
    return (Q + Q') / 2
end

"""
    srp_error_response(model, ref, revs) -> Vector{SVector{6,Float64}}

The response of the dispersion to a relative error in the SRP acceleration, one
6-vector per revolution: for revolution `k` (from `(k − 1)T` to `kT` on the
reference's clock, starting at apolune),

    bₖ = ∫₀ᵀ Φ(T, τ) B a((k − 1)T + τ) dτ,

with `a` the model's acceleration ([`srp_acceleration`](@ref)), so that a truth
acceleration `(1 + ε) a` adds `ε bₖ` to the deviation at the next apolune. It
changes from one revolution to the next because the Sun turns once per synodic
month. Computed as the central difference `(x(T; +a) − x(T; −a)) / 2` of the
nonlinear flow from the reference state, which cancels the even-order terms
(the second-order term is about 1e-4 of the first at full SRP). Nondimensional.
"""
function srp_error_response(m::SRPModel, ref::ReferenceOrbit, revs::Integer)
    T = ref.period
    sys = ref.system
    x0 = state_at(ref, 0.0)
    out = Vector{SVector{6,Float64}}(undef, revs)
    for k in 1:revs
        t0 = (k - 1) * T
        plus = propagate(x0, T; sys, accel = τ -> srp_acceleration(m, τ), t0)
        minus = propagate(x0, T; sys, accel = τ -> -srp_acceleration(m, τ), t0)
        out[k] = SVector{6,Float64}((plus - minus) / 2)
    end
    return out
end

"""
    burn_map(ref, phase; cadence = 1, desaturation = nothing, process_noise = nothing)
        -> (; M, Q, G_first, Q_first)

The linearized map of the dispersion from one maneuver to the next, for
maneuvers `phase` periods after the spacecraft's apolune crossing, every
`cadence` revolutions. Dispersions are deviations from the reference at the
maneuver epoch, a fixed time `φT` after the crossing, as `run_trial` times them.
Over one revolution the deviation goes from the maneuver to the next crossing
(`Φ(T, φT)`), is projected onto the crossing plane (`Π₀`,
[`section_projection`](@ref) at apolune), and goes on to the next maneuver
(`Φ(φT, 0)`):

    M₁ = Φ(φT, 0) Π₀ Φ(T, φT),   M = M₁ⁿ,   n = cadence.

`Q` is the covariance that `n` revolutions of desaturation impulses and white
process acceleration add, at the next maneuver: `Q₁` sums each impulse mapped
from its epoch (`Φ(φT, 0) Π₀ Φ(T, pT) B` for one after the maneuver, `Φ(φT, pT) B`
for one before the next), with the model's last phase moved with the maneuver
as in `run_trial`, and `Q = Σₖ M₁ᵏ Q₁ M₁ᵏᵀ`, `k = 0 … n − 1`. `G_first = Φ(φT, 0)`
and `Q_first` take the insertion dispersion at the reference's apolune to the
first maneuver, with the impulses and process noise before it. At phase 0 with
cadence 1, `M = Π₀ Φ(T, 0)`: the crossing-to-crossing map of [`lincov`](@ref).
Nondimensional.
"""
function burn_map(ref::ReferenceOrbit, phase::Real; cadence::Integer = 1,
                  desaturation::Union{Nothing,DesaturationModel} = nothing,
                  process_noise::Union{Nothing,ProcessNoise} = nothing)
    0 <= phase < 1 || throw(ArgumentError("phase must lie in [0, 1)"))
    cadence >= 1 || throw(ArgumentError("cadence must be at least 1"))
    T = ref.period
    sys = ref.system
    tb = phase * T
    Id = SMatrix{6,6,Float64,36}(I)
    Π0 = section_projection(ref, 0.0)
    Φa = phase == 0 ? Id : stm_between(ref, 0.0, tb)        # crossing → maneuver
    Φb = stm_between(ref, tb, T)                             # maneuver → next crossing
    L = Φa * Π0
    M1 = L * Φb
    Q1 = zero(SMatrix{6,6,Float64,36})
    Qf = zero(SMatrix{6,6,Float64,36})
    if desaturation !== nothing
        for p in _shifted_phases(desaturation, phase)
            if p >= phase
                G = L * stm_between(ref, p * T, T) * B_VEL
                Q1 += desaturation.σ^2 * (G * G')
            else
                G = stm_between(ref, p * T, tb) * B_VEL
                Q1 += desaturation.σ^2 * (G * G')
                Qf += desaturation.σ^2 * (G * G')
            end
        end
    end
    if process_noise !== nothing
        Qa = process_noise_cov(process_noise, state_at(ref, tb), T - tb; sys)
        Q1 += L * Qa * L'
        if phase > 0
            Qb = process_noise_cov(process_noise, state_at(ref, 0.0), tb; sys)
            Q1 += Qb
            Qf += Qb
        end
    end
    M = Id
    Q = zero(SMatrix{6,6,Float64,36})
    for _ in 1:cadence
        Q = M1 * Q * M1' + Q1
        M = M1 * M
    end
    sym(A) = (A + A') / 2
    return (; M, Q = sym(Q), G_first = Φa, Q_first = sym(Qf))
end

# Navigation covariance of an injected error
_nav_cov(n::InjectedNavigation) = _diag6(n.σ_r, n.σ_v)
_nav_cov(n::InjectedCovariance) = n.L * n.L'

# The recursion's inputs for a setup: gain, maps, noise, navigation and initial
# covariances, number of maneuvers, time flown and the SRP bias input.
function _linear_model(s::MonteCarloSetup, process_noise, desaturation, srp_error, nav, insertion)
    ref = s.ref
    sys = ref.system
    T = ref.period
    R = nav === nothing ? _nav_cov(s.navigation) : nav
    P0 = insertion === nothing ? _diag6(s.insertion.σ_r, s.insertion.σ_v) : insertion
    years = s.revs * T * time_unit(sys) / (SECONDS_PER_DAY * 365.25)
    if s.phase == 0 && s.cadence == 1
        K = linear_gain(s.controller, ref)
        M = monodromy(ref)
        Π = section_projection(ref)
        Q = process_noise === nothing ? zeros(6, 6) : process_noise_cov(process_noise, state_at(ref, 0.0), T; sys)
        desaturation === nothing || (Q = Q + desaturation_cov(desaturation, ref))
        return (; K, M, Π, Q, R, P0, n = s.revs, years, bias = _srp_bias(srp_error, ref, s.revs))
    end
    srp_error === nothing || throw(ArgumentError("the SRP error input is only modelled for maneuvers at apolune every revolution"))
    _check_phase(s.controller, s.phase)
    K = linear_gain(s.controller, ref; t = s.phase * T)
    bm = burn_map(ref, s.phase; cadence = s.cadence, desaturation, process_noise)
    P1 = bm.G_first * SMatrix{6,6,Float64,36}(P0) * bm.G_first' + bm.Q_first
    return (; K, M = bm.M, Π = SMatrix{6,6,Float64,36}(I), Q = bm.Q, R, P0 = (P1 + P1') / 2,
            n = cld(s.revs, s.cadence), years, bias = nothing)
end

"""
    lincov(setup; process_noise = nothing, desaturation = nothing, srp_error = nothing,
           nav = nothing, insertion = nothing) -> NamedTuple

Linear covariance analysis of a [`MonteCarloSetup`](@ref): its controller's
[`linear_gain`](@ref), navigation error and mode, insertion error, execution
model, number of revolutions, maneuver phase and cadence, about the reference.
Not represented: the minimum-maneuver threshold, the fallback horizons, SRP
(unless given as `process_noise`, a [`ProcessNoise`](@ref) applied over each
revolution, as Davis et al. do in their linear analysis), desaturations (unless
given as `desaturation`, a [`DesaturationModel`](@ref), through
[`desaturation_cov`](@ref) or [`burn_map`](@ref); the setup's own desaturations
are not used, so earlier results stay as they were) and failures. `srp_error`,
a `NamedTuple` `(; model, σ_cr, σ_area)` such as [`davis2017_srp`](@ref)
returns, adds the error of the SRP acceleration as Monte Carlo draws it: a
relative error `σ_cr` held over the run and `σ_area` redrawn each revolution
(their product, a second-order term, is left out), through
[`srp_error_response`](@ref) and the `bias` input of [`lincov_recursion`](@ref);
only for maneuvers at apolune every revolution. The nominal SRP, which the
targeter models, is not part of it. `nav` and `insertion` (6×6) override the
setup's covariances (an [`InjectedNavigation`](@ref)'s isotropic one or an
[`InjectedCovariance`](@ref)'s), for budgets by source.

With maneuvers at apolune every revolution the recursion runs on the
crossing-to-crossing map (monodromy and projection). Otherwise it runs on the
maneuver-to-maneuver map of [`burn_map`](@ref), with the gain linearized at
the maneuver epoch, the insertion dispersion carried to the first maneuver, and
one step per maneuver (`cld(revs, cadence)` of them).

Returns `(; P, P_after, U, expected_dv, mean_annual_dv_mps)`: the recursion of
[`lincov_recursion`](@ref) and the mean annual ΔV, `Σ E|uₖ|` over the time of
`revs` reference periods, in m/s per year.
"""
function lincov(s::MonteCarloSetup; process_noise::Union{Nothing,ProcessNoise} = nothing,
                desaturation::Union{Nothing,DesaturationModel} = nothing, srp_error = nothing,
                nav = nothing, insertion = nothing)
    m = _linear_model(s, process_noise, desaturation, srp_error, nav, insertion)
    r = lincov_recursion(m.M, m.Π, m.K; nav = m.R, mode = s.navigation.mode, insertion = m.P0, Q = m.Q,
                         execution = s.execution, revs = m.n, bias = m.bias)
    annual = sum(r.expected_dv) * velocity_unit(s.ref.system) * 1000 / m.years
    return (; r..., mean_annual_dv_mps = annual)
end

_srp_bias(::Nothing, ref, revs) = nothing
_srp_bias(e, ref, revs) = (; b = srp_error_response(e.model, ref, revs), σ_constant = e.σ_cr, σ_per_rev = e.σ_area)

# square root of a positive semidefinite matrix (for sampling with singular covariances)
function _psd_sqrt(A::AbstractMatrix)
    E = eigen(Symmetric(Matrix(A)))
    return E.vectors * Diagonal(sqrt.(max.(E.values, 0.0)))
end

# A factor L with L Lᵀ = A: the diagonal square root for a diagonal A (so that
# isotropic errors draw exactly as `_draw` does), else the eigen square root,
# which also serves singular covariances.
function _factor(A::AbstractMatrix)
    Am = Matrix{Float64}(A)
    isdiag(Am) && return SMatrix{6,6,Float64,36}(Diagonal(sqrt.(max.(diag(Am), 0.0))))
    return SMatrix{6,6,Float64,36}(_psd_sqrt(Am))
end

"""
    linear_loop_samples(M, Π, K, n; nav, insertion, Q = zeros(6, 6), execution = nothing,
                        mode = :truth, revs, rng = Xoshiro(0)) -> Vector{Float64}

`n` runs of the linearized loop of [`lincov_recursion`](@ref), with the same
arguments, sampled instead of propagated as covariances: per run, the total
`Σₖ |uₖ|` over `revs` maneuvers (nondimensional). Each run draws, in this order,
the insertion error (six normals), then per revolution the navigation error
(six), the execution error for the sampled command (from the execution model,
for example three normals for a [`GatesModel`](@ref)) and the coast noise `Q`
(six). With a `bias` (as in [`lincov_recursion`](@ref)), each run also draws
its constant part once, after the insertion error, and its per-revolution part
after the coast noise. The number of draws does not depend on the covariances,
so runs at different error levels from the same `rng` seed use common random
numbers.
"""
function linear_loop_samples(M::AbstractMatrix, Π::AbstractMatrix, K::AbstractMatrix, n::Integer;
                             nav::AbstractMatrix, insertion::AbstractMatrix, Q::AbstractMatrix = zeros(6, 6),
                             execution = nothing, mode::Symbol = :truth, revs::Integer,
                             rng::AbstractRNG = Xoshiro(0), bias = nothing)
    mode in (:truth, :knowledge) || throw(ArgumentError("mode must be :truth or :knowledge"))
    M = SMatrix{6,6,Float64,36}(M)
    Π = SMatrix{6,6,Float64,36}(Π)
    K = SMatrix{3,6,Float64,18}(K)
    LR, LP = _factor(nav), _factor(insertion)
    LQ = SMatrix{6,6,Float64,36}(_psd_sqrt(Matrix{Float64}(Q)))
    z6() = SVector{6}(ntuple(_ -> randn(rng), Val(6)))
    out = Vector{Float64}(undef, n)
    bias === nothing || length(bias.b) >= revs || throw(ArgumentError("bias.b needs one response per revolution"))
    for i in 1:n
        δx = LP * z6()
        ε = bias === nothing ? 0.0 : bias.σ_constant * randn(rng)
        total = 0.0
        for k in 1:revs
            e = LR * z6()
            u = mode === :truth ? -(K * δx) : -(K * (δx + e))
            total += norm(u)
            w = execution === nothing ? zero(SVector{3,Float64}) : execution_error(execution, u, rng)
            δx = mode === :truth ? δx + e + B_VEL * (u + w) : δx + B_VEL * (u + w)
            δx = M * δx + LQ * z6()
            bias === nothing || (δx += SVector{6,Float64}(bias.b[k]) * (ε + bias.σ_per_rev * randn(rng)))
            δx = Π * δx
        end
        out[i] = total
    end
    return out
end

"""
    lincov_samples(setup, n; process_noise = nothing, desaturation = nothing, srp_error = nothing,
                   nav = nothing, insertion = nothing, rng = Xoshiro(0)) -> Vector{Float64}

Annual ΔV (m/s per year) of `n` runs of the linearized loop: the same model as
[`lincov`](@ref), with the same optional arguments, maneuver phase and cadence,
but sampled ([`linear_loop_samples`](@ref)) instead of propagated as
covariances. Execution errors are drawn from the execution model for each
sampled command. Used for the 99th percentile, which the covariances alone do
not give.
"""
function lincov_samples(s::MonteCarloSetup, n::Integer; process_noise::Union{Nothing,ProcessNoise} = nothing,
                        desaturation::Union{Nothing,DesaturationModel} = nothing, srp_error = nothing,
                        nav = nothing, insertion = nothing, rng::AbstractRNG = Xoshiro(0))
    m = _linear_model(s, process_noise, desaturation, srp_error, nav, insertion)
    scale = velocity_unit(s.ref.system) * 1000 / m.years
    tot = linear_loop_samples(m.M, m.Π, m.K, n; nav = m.R, insertion = m.P0, Q = Matrix(m.Q), execution = s.execution,
                              mode = s.navigation.mode, revs = m.n, rng, bias = m.bias)
    return tot .* scale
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
