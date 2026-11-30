# =============================================================================
# CR3BP propagation with the state transition matrix
# =============================================================================
#
# Units and frame: nondimensional Earth-Moon CR3BP, rotating frame (see the module
# docstring). The vector field and its Jacobian are those of OrbitalMechanics.jl
# (`cr3bp_eom`, `cr3bp_jacobian`); only the integrator differs. Integration uses
# Vern9, Verner's 9(8) pair (OrdinaryDiffEqVerner), on static arrays.

"""
Default relative and absolute tolerance of every propagation [-]. At 1e-13 the
one-period closure of the 9:2 NRHO reference is below 1e-11 (nondimensional),
two orders below the 1e-10 the reference orbit is held to, while staying above
the ~1e-15 floor where round-off in a 9th-order step starts to dominate.
"""
const PROPAGATION_TOL = 1e-13

_eom(x, μ, t) = cr3bp_eom(x, μ)

# CR3BP plus an acceleration that depends on time only: p = (μ, accel, t0), and
# accel(t0 + τ) is evaluated at absolute time.
function _eom_accel(x, p, τ)
    μ, accel, t0 = p
    a = accel(t0 + τ)
    return cr3bp_eom(x, μ) + vcat(zero(SVector{3,eltype(x)}), a)
end

function _eom_stm(u::SVector{42,T}, p, t) where {T}
    μ = p isa Tuple ? p[1] : p
    x = SVector{6,T}(ntuple(i -> u[i], Val(6)))
    Φ = SMatrix{6,6,T,36}(ntuple(i -> u[6+i], Val(36)))
    ẋ = cr3bp_eom(x, μ)
    if p isa Tuple
        ẋ += vcat(zero(SVector{3,T}), p[2](p[3] + t))
    end
    Φ̇ = cr3bp_jacobian(x, μ) * Φ
    return vcat(ẋ, vec(Φ̇))
end

function _solve(f, u0, t, p, rtol, atol, caller)
    prob = ODEProblem{false}(f, u0, (zero(float(t)), float(t)), p)
    sol = solve(prob, Vern9(); reltol = rtol, abstol = atol, save_everystep = false,
                save_start = false)
    SciMLBase.successful_retcode(sol) ||
        error("$caller: integration failed with retcode $(sol.retcode)")
    return sol.u[end]
end

"""
    propagate(x0, t; sys = SYSTEM, accel = nothing, t0 = 0.0,
              rtol = PROPAGATION_TOL, atol = PROPAGATION_TOL)

Propagate the rotating-frame state `x0 = [r; v]` (nondimensional) through the
nondimensional time `t` (which may be negative) in the CR3BP of `sys`. Returns the
final state as an `SVector{6}`.

`accel`, if given, is an extra acceleration that depends on time only:
`accel(s)` returns an `SVector{3}` (nondimensional) at absolute time `s`, and the
propagation starts at absolute time `t0`. Solar radiation pressure
([`srp_acceleration`](@ref)) and a constant noise acceleration over one segment
are of this kind. It must be smooth over the interval: split a propagation at any
jump.

Throws an error if the integration does not complete. Works with `ForwardDiff`
dual numbers in `x0`.
"""
function propagate(x0::AbstractVector, t::Real; sys::CR3BPSystem = SYSTEM, accel = nothing,
                   t0::Real = 0.0, rtol::Real = PROPAGATION_TOL, atol::Real = PROPAGATION_TOL)
    length(x0) == 6 || throw(DimensionMismatch("state must have 6 components"))
    u0 = SVector{6}(ntuple(i -> x0[i], Val(6)))
    t == 0 && return u0
    accel === nothing && return _solve(_eom, u0, t, sys.μ, rtol, atol, "propagate")
    return _solve(_eom_accel, u0, t, (sys.μ, accel, float(t0)), rtol, atol, "propagate")
end

"""
    propagate_stm(x0, t; sys = SYSTEM, accel = nothing, t0 = 0.0,
                  rtol = PROPAGATION_TOL, atol = PROPAGATION_TOL) -> (x, Φ)

Propagate `x0` through time `t` together with the state transition matrix
`Φ = ∂x(t)/∂x0`, integrated from the variational equations `Φ̇ = A(x) Φ`,
`Φ(0) = I`, with `A = cr3bp_jacobian` (analytic, OrbitalMechanics.jl). An
`accel` as in [`propagate`](@ref) depends on time only, so it changes the
trajectory but adds nothing to `A`. Units as in [`propagate`](@ref).
"""
function propagate_stm(x0::AbstractVector, t::Real; sys::CR3BPSystem = SYSTEM, accel = nothing,
                       t0::Real = 0.0, rtol::Real = PROPAGATION_TOL, atol::Real = PROPAGATION_TOL)
    length(x0) == 6 || throw(DimensionMismatch("state must have 6 components"))
    x = SVector{6,Float64}(x0)
    t == 0 && return x, SMatrix{6,6,Float64,36}(I)
    u0 = vcat(x, vec(SMatrix{6,6,Float64,36}(I)))
    p = accel === nothing ? sys.μ : (sys.μ, accel, float(t0))
    u = _solve(_eom_stm, u0, t, p, rtol, atol, "propagate_stm")
    return SVector{6}(ntuple(i -> u[i], Val(6))), SMatrix{6,6,Float64,36}(ntuple(i -> u[6+i], Val(36)))
end
