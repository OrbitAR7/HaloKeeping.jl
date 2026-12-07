# How the gap between x-axis crossing and tuned linear-quadratic control depends
# on where along the orbit the maneuver is made, from the linear covariance
# recursion (the exact mean of the linearized loop: no SRP, no minimum maneuver).
#
#   julia --project=scripts scripts/burn_phase_linear.jl
#
# One maneuver per revolution at phase φ (fraction of the period after apolune),
# made where the spacecraft crosses the plane y = y_ref(φT). x-axis crossing
# targets the perilune crossing at least six revolutions ahead
# (horizon 6.5 − φ before perilune, 7.5 − φ after). The phase-free LQ weights
# are re-tuned at each phase over a grid from 3 to 10⁹ (km and mm/s). Davis et
# al.'s (2017) low and medium navigation errors, read per axis, with their
# procedure (the error displaces the spacecraft), insertion error of the same
# size, their fixed execution error (Gaussian reading), 50 revolutions. The
# Monte Carlo harness maneuvers only at apolune, so this is linear evidence only.

include(joinpath(@__DIR__, "common.jl"))
using LinearAlgebra: Diagonal, eigvals

ref = reference_orbit()
T = ref.period
t_start = time()
years = 50T * time_unit() / (SECONDS_PER_DAY * 365.25)
scale = velocity_unit() * 1000 / years
d6(σr, σv) = Matrix(Diagonal([σr^2, σr^2, σr^2, σv^2, σv^2, σv^2]))
exec = davis2017_execution_errors(:fixed_gaussian)

function mean_dv(K, φ, nav)
    M = Matrix(monodromy_at(ref, φ * T))
    Π = Matrix(section_projection(ref, φ * T))
    R = d6(nav.σ_r, nav.σ_v)
    r = lincov_recursion(M, Π, K; nav = R, mode = :truth, insertion = R, execution = exec, revs = 50)
    return sum(r.expected_dv) * scale
end

const GRID = [3.0, 10.0, 30.0, 100.0, 300.0, 1e3, 3e3, 1e4, 1e5, 1e6, 1e9]
function best_lq(φ, nav)
    best = (Inf, 0.0, 0.0)
    for σr in GRID, σv in GRID
        c = LinearQuadratic(ref, φ; σ_r = from_km(σr), σ_v = from_mm_per_s(σv), σ_u = from_mm_per_s(10.0), phase_free = true)
        maximum(abs, eigvals(Matrix(closed_loop_matrix(c, ref)))) < 1 || continue
        m = mean_dv(Matrix(linear_gain(c, ref; t = φ * T)), φ, nav)
        m < best[1] && (best = (m, σr, σv))
    end
    return best
end

phases = [0.0, 0.1, 0.2, 0.3, 0.4, 0.45, 0.55, 0.6, 0.7, 0.8, 0.9]
io = IOBuffer()
println(io, """
Mean annual ΔV (m/s per year) from the linear covariance recursion for one
maneuver per revolution at phase φ after apolune (perilune is 0.5, which has no
y = const crossing to time the maneuver on and is left out). x-axis crossing
targets the perilune crossing six or seven revolutions ahead; the phase-free LQ
weights are re-tuned at each phase. Davis et al. (2017) low and medium
navigation error read per axis, their procedure, fixed Gaussian execution
error, 50 revolutions, no SRP, no minimum maneuver. Linear analysis only: the
Monte Carlo harness maneuvers at apolune.
""")
for (lname, nav) in (("low (1 km, 1 cm/s)", davis2017_navigation(:low)), ("medium (10 km, 10 cm/s)", davis2017_navigation(:medium)))
    println(io, "\n**$lname.**\n")
    println(io, "| burn phase | x-axis crossing | Floquet mode | tuned LQ | tuned σ_r (km), σ_v (mm/s) | x-axis / LQ | x-axis / Floquet |")
    println(io, "|---|---|---|---|---|---|---|")
    for φ in phases
        h = φ <= 0.5 ? 6.5 - φ : 7.5 - φ
        mx = mean_dv(Matrix(linear_gain(XAxisCrossing(horizon = h), ref; t = φ * T)), φ, nav)
        mf = mean_dv(Matrix(linear_gain(FloquetMode(), ref; t = φ * T)), φ, nav)
        ml, σr, σv = best_lq(φ, nav)
        @printf(io, "| %.2f | %.4f | %.4f | %.4f | %g, %g | %.3f | %.3f |\n", φ, mx, mf, ml, σr, σv, mx / ml, mx / mf)
    end
end
record!("burn_phase_linear", "x-axis crossing against tuned LQ by burn phase (linear analysis)",
        String(take!(io)); seeds = "none (linear analysis)", runtime = time() - t_start)
@info "done" runtime = time() - t_start
