# x-axis crossing at Davis et al.'s high navigation level (100 km, 100 cm/s, 3σ),
# their Table 7 "quiet spacecraft" setup, against their reported values for the
# rp = 3233 km orbit: mean 20.13 m/s per year, σ 7.83, 0.6% of trials failed.
#
#   julia --project=scripts -t auto scripts/high_navigation_check.jl
#
# This level is not used anywhere else in the repository. It is run as a check
# of the targeter's rejection of spurious roots (see XAxisCrossing): a fixed
# 2 m/s bound, used in an earlier version, rejected legitimate burns here, so it
# is run alongside for comparison on fewer trials. A second table gives, for the
# low, medium and high levels, how often each horizon (6.5, 4.5, 2.5, 0.5
# revolutions) supplied the burn.

include(joinpath(@__DIR__, "common.jl"))

const N = parse(Int, get(ENV, "HALOKEEPING_TRIALS", "1000"))
const N_OLD = min(N, 200)
const SEEDS = collect(1:N)

ref = reference_orbit()
srp = davis2017_srp()
t_start = time()

setup(reading, controller) = MonteCarloSetup(; ref, controller,
    navigation = davis2017_navigation(:high; reading),
    execution = davis2017_execution_errors(:fixed_uniform),
    srp = srp.model, σ_cr = srp.σ_cr, σ_area = srp.σ_area, threshold = from_mm_per_s(1.5), revs = 50)

configs = [
    ("3σ per axis", :per_axis, "orbit check (current)", XAxisCrossing(srp = srp.model), SEEDS),
    ("3σ of the vector length", :magnitude, "orbit check (current)", XAxisCrossing(srp = srp.model), SEEDS),
    ("3σ per axis", :per_axis, "fixed 2 m/s bound (earlier version)",
     XAxisCrossing(srp = srp.model, period_tol = Inf, max_dv = from_mm_per_s(2000.0)), SEEDS[1:N_OLD]),
]

io = IOBuffer()
println(io, """
x-axis crossing control in the setup of the comparison with Davis et al. (2017):
SRP with a modelled nominal, 0.3 mm/s execution error in a random direction,
0.15 cm/s minimum maneuver, navigation error displacing the spacecraft after
targeting. Navigation and insertion errors at their high level, 100 km and
100 cm/s (3σ). 50 revolutions. Annual ΔV in m/s per year with 95% bootstrap
intervals; failed trials are counted and left out of the statistics. Davis et
al. (AAS 17-269, Table 7, p. 11) report, for rp = 3233 km and 500 trials: mean
20.13, σ 7.83, max 49.53, min 13.64, 0.6% failed.

The last row is the earlier version of the targeter, which rejected any
converged burn above 2 m/s instead of checking the orbit. It is shown on the
first $N_OLD seeds only.

| reading of navigation 3σ | spurious-root rejection | trials | failed (targeting / escaped) | mean [95% CI] | median | σ | p99 [95% CI] | largest burn (m/s) | ratio of means to 20.13 |
|---|---|---|---|---|---|---|---|---|---|""")
for (rname, reading, gname, c, seeds) in configs
    tag = "high_" * string(reading) * "_" * (c.max_dv < Inf ? "guard2" : "orbitcheck")
    rs = run_checkpointed(tag, tag * " revs=50", setup(reading, c), seeds)
    nt = count(r -> r.reason === :targeting, rs)
    ne = count(r -> r.reason === :escaped, rs)
    ok = [r.annual_dv_mps for r in rs if !r.failed]
    big = maximum(maximum(r.dv; init = 0.0) for r in rs) * velocity_unit() * 1000
    if length(ok) >= 2
        st = summarize(ok)
        @printf(io, "| %s | %s | %d | %d (%d / %d) | %.2f [%.2f, %.2f] | %.2f | %.2f | %.2f [%.2f, %.2f] | %.2f | %.2f |\n",
                rname, gname, length(rs), nt + ne, nt, ne, st.mean.value, st.mean.lo, st.mean.hi, st.median, st.std,
                st.p99.value, st.p99.lo, st.p99.hi, big, st.mean.value / 20.13)
    else
        @printf(io, "| %s | %s | %d | %d (%d / %d) | – | – | – | – | %.2f | – |\n", rname, gname, length(rs), nt + ne, nt, ne, big)
    end
end
# Which horizon supplied each burn: the same loop as `command(::XAxisCrossing)`,
# through the package's internal single-horizon solve, recording the first
# horizon that converged and passed the orbit check.
struct HorizonLog <: HaloKeeping.Controller
    c::XAxisCrossing
    used::Vector{Float64}
end
function HaloKeeping.command(h::HorizonLog, ref::ReferenceOrbit, t::Real, x::AbstractVector)
    for hz in (h.c.horizon, h.c.fallbacks...)
        u = try
            HaloKeeping._xaxis_solve(h.c, ref, t, x, hz)
        catch err
            err isa ErrorException || rethrow()
            nothing
        end
        u === nothing || (push!(h.used, hz); return u)
    end
    push!(h.used, NaN)
    error("XAxisCrossing: the corrector failed at every horizon")
end

const N_H = min(N, 200)
println(io, """

**Horizon that supplied the burn**, as a share of all revolutions, under the
per-axis reading of each level and the same setup (seeds 1 to $N_H). The
targeter tries 6.5 revolutions first and falls back to 4.5, 2.5 and 0.5 when the
corrector does not converge or its solution fails the orbit check.

| navigation | trials | revolutions | 6.5 | 4.5 | 2.5 | 0.5 | none (trial failed) |
|---|---|---|---|---|---|---|---|""")
table = OrbitTable(ref)
for (lname, level) in (("low (1 km, 1 cm/s)", :low), ("medium (10 km, 10 cm/s)", :medium), ("high (100 km, 100 cm/s)", :high))
    used = [Float64[] for _ in 1:N_H]
    Threads.@threads for i in 1:N_H
        s = MonteCarloSetup(; ref, controller = HorizonLog(XAxisCrossing(srp = srp.model), used[i]),
            navigation = davis2017_navigation(level), execution = davis2017_execution_errors(:fixed_uniform),
            srp = srp.model, σ_cr = srp.σ_cr, σ_area = srp.σ_area, threshold = from_mm_per_s(1.5), revs = 50)
        run_trial(s, SEEDS[i]; table)
    end
    all = reduce(vcat, used)
    share(f) = @sprintf("%.1f%%", 100 * count(f, all) / length(all))
    println(io, "| $lname | $N_H | $(length(all)) | ", join([share(==(h)) for h in (6.5, 4.5, 2.5, 0.5)], " | "), " | ", share(isnan), " |")
end

record!("high_navigation_check", "x-axis crossing at Davis et al.'s high navigation level",
        String(take!(io)); seeds = "1-$N", runtime = time() - t_start)
@info "done" runtime = time() - t_start
