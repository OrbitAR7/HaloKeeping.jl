# Where along the orbit linear propagation of the stationkeeping dispersion
# stops being accurate, at five dispersion sizes.
#
#   julia --project=scripts -t auto scripts/linearity_along_orbit.jl
#
# Start: the steady-state dispersion of x-axis crossing control just after an
# apolune maneuver, from the linear covariance analysis, with navigation and
# insertion errors s times Davis et al.'s low level (per axis; Davis's procedure)
# and their fixed execution error (Gaussian reading). That cloud is propagated
# over one revolution without further control in three ways:
#   - linear: Φ(t) P Φ(t)ᵀ;
#   - second order: mean ½Ψ:P and covariance ΦPΦᵀ + ½tr(ΨᵢPΨⱼP), with the
#     second-order state transition tensors of LiouvilleMixtures.jl;
#   - nonlinear Monte Carlo: NS sampled states propagated with the full CR3BP.
# Deviations are taken from the reference at the same time.

include(joinpath(@__DIR__, "common.jl"))
using LinearAlgebra
using Random: Xoshiro

const NS = parse(Int, get(ENV, "HALOKEEPING_SAMPLES", "4000"))
const NT = 40                       # time steps over one revolution
const SIZES = (1.0, 3.0, 5.0, 7.0, 10.0)
ref = reference_orbit()
T = ref.period
# every 0.025 of a period, plus every 0.005 from 0.45 to 0.55 to resolve perilune
ts = T .* sort(unique(round.(vcat(collect(range(0, 1; length = NT + 1))[2:end], collect(0.45:0.005:0.55)); digits = 9)))
t_start = time()

tens = reference_tensors(ref, ts)

function dispersion_after_burn(s)
    st = MonteCarloSetup(; ref, controller = XAxisCrossing(),
        navigation = InjectedNavigation(from_km(s / 3), from_mm_per_s(10s / 3), :truth),
        execution = davis2017_execution_errors(:fixed_gaussian), revs = 60)
    return Matrix(lincov(st).P_after[end])
end

pos(v) = v[1:3]
rmsr(C) = sqrt(tr(C[1:3, 1:3]))
rmsv(C) = sqrt(tr(C[4:6, 4:6]))

rows = Dict{Float64,Any}()
for s in SIZES
    P = dispersion_after_burn(s)
    L = cholesky(Symmetric(P + 1e-30I)).L
    x0 = state_at(ref, 0.0)
    # nonlinear Monte Carlo, all samples to every time step
    D = [zeros(6, NS) for _ in ts]
    Threads.@threads for k in 1:NS
        rng = Xoshiro(10_000 * Int(s) + k)
        x = x0 + L * randn(rng, 6)
        tc = 0.0
        for (j, t) in enumerate(ts)
            x = propagate(x, t - tc)
            tc = t
            D[j][:, k] = x - tens.x[j]
        end
    end
    out = []
    for (j, t) in enumerate(ts)
        Φ, Ψ = tens.Φ[j], tens.Ψ[j]
        Cl = Φ * P * Φ'
        m2, C_so = second_order_moments(Φ, Ψ, P)
        mm = vec(mean(D[j]; dims = 2))
        Cm = cov(D[j]; dims = 2)
        push!(out, (; phase = t / T,
            rms_lin_km = to_km(rmsr(Cl)),
            mc_over_lin_r = rmsr(Cm) / rmsr(Cl), so_over_lin_r = rmsr(C_so) / rmsr(Cl),
            mc_over_lin_v = rmsv(Cm) / rmsv(Cl), so_over_lin_v = rmsv(C_so) / rmsv(Cl),
            mc_shift = norm(pos(mm)) / rmsr(Cl), so_shift = norm(pos(m2)) / rmsr(Cl),
            moon_km = to_km(moon_distance(tens.x[j]))))
    end
    rows[s] = (; P, out)
end

serr = 100 / sqrt(2NS)              # relative standard error of an RMS from NS samples, %
io = IOBuffer()
println(io, """
The closed-loop dispersion of x-axis crossing control just after an apolune
maneuver (steady state of the linear covariance analysis), propagated for one
revolution without control, at five sizes: navigation and insertion errors of
s times Davis et al.'s low level (1 km, 1 cm/s, 3σ, read per axis). Ratios
compare the root-mean-square position (r) and velocity (v) dispersion from
nonlinear Monte Carlo ($NS samples; sampling error about $(round(serr; digits = 1))%) and from the
second-order prediction with the linear one. "Shift" is the length of the
mean position offset in units of the linear RMS position dispersion (0 in the
linear model). Phase is the fraction of the period after apolune; perilune is
at 0.5.
""")
show_phases = vcat([0.1, 0.2, 0.3, 0.4], collect(0.45:0.005:0.55), [0.6, 0.7, 0.8, 0.9, 1.0])
for s in SIZES
    @printf(io, "\n**s = %.0f.**\n\n", s)
    println(io, "| phase | distance from the Moon (km) | linear RMS position (km) | MC/linear r | 2nd/linear r | MC/linear v | 2nd/linear v | MC shift | 2nd shift |")
    println(io, "|---|---|---|---|---|---|---|---|---|")
    for o in rows[s].out
        any(p -> isapprox(o.phase, p; atol = 1e-9), show_phases) || continue
        @printf(io, "| %.3f | %.0f | %.2f | %.3f | %.3f | %.3f | %.3f | %.3f | %.3f |\n", o.phase, o.moon_km,
                o.rms_lin_km, o.mc_over_lin_r, o.so_over_lin_r, o.mc_over_lin_v, o.so_over_lin_v, o.mc_shift, o.so_shift)
    end
end
println(io, "\n**Where the linear prediction first departs** (first phase at which the Monte Carlo RMS position or velocity differs from the linear one by more than 5%, beyond the $(round(serr; digits = 1))% sampling error):\n")
for s in SIZES
    o = rows[s].out
    j = findfirst(x -> abs(x.mc_over_lin_r - 1) > 0.05 || abs(x.mc_over_lin_v - 1) > 0.05, o)
    worst = argmax(x -> max(abs(x.mc_over_lin_r - 1), abs(x.mc_over_lin_v - 1)), o)
    if j === nothing
        @printf(io, "- s = %.0f: nowhere over the revolution; largest difference %.1f%% at phase %.3f.\n", s,
                100 * max(abs(worst.mc_over_lin_r - 1), abs(worst.mc_over_lin_v - 1)), worst.phase)
    else
        @printf(io, "- s = %.0f: phase %.3f (%.0f km from the Moon); largest difference %.0f%% at phase %.3f.\n",
                s, o[j].phase, o[j].moon_km, 100 * max(abs(worst.mc_over_lin_r - 1), abs(worst.mc_over_lin_v - 1)), worst.phase)
    end
end
record!("linearity_along_orbit", "Where linear propagation of the dispersion departs along the orbit",
        String(take!(io)); seeds = "10000s+1 to 10000s+$NS", runtime = time() - t_start)
@info "done" runtime = time() - t_start
