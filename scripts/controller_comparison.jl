# Annual stationkeeping ΔV of four controllers under three published error sets,
# and x-axis crossing control against a tuned linear-quadratic controller.
#
#   julia --project=scripts -t auto scripts/controller_comparison.jl
#
# Controllers: x-axis crossing (Davis et al. 2017), cancellation of the unstable
# Floquet mode, and linear-quadratic control in two forms, phase-free (deviation
# from the nearest point of the reference, like the first two) and phase-holding
# (deviation at the same time). The LQ weights are tuned for least mean annual ΔV
# on seeds 1001-1200 and reported on seeds 1-1000, separately for each error set
# and each form.
#
# Error sets (navigation 3σ read per axis, the reading chosen first in the
# comparison with Davis et al. 2017):
# - Davis et al. 2017 low: 1 km, 1 cm/s; fixed execution error (Gaussian reading);
# - Davis et al. 2017 medium: 10 km, 10 cm/s; same execution error;
# - Davis et al. 2022 (AAS 22-545) Gateway baseline: 1.5 km, 0.8 cm/s; their
#   Gates-type execution errors; four desaturation impulses per revolution.
# Davis et al.'s procedure: the navigation error displaces the spacecraft after
# targeting; insertion error of the same size; 0.15 cm/s minimum maneuver.
# No SRP for any controller: only the x-axis crossing targeter carries a force
# model, so SRP would penalize the others for lacking one. (With SRP and a
# modelled nominal, the x-axis crossing cost changed by under 1%.)

include(joinpath(@__DIR__, "common.jl"))
using LinearAlgebra: eigvals
using Random: Xoshiro

const N = parse(Int, get(ENV, "HALOKEEPING_TRIALS", "1000"))
const NT = parse(Int, get(ENV, "HALOKEEPING_TUNING_TRIALS", "200"))
const SEEDS = collect(1:N)
const TUNE_SEEDS = collect(1001:1000 + NT)
const REVS = 50

ref = reference_orbit()
t_start = time()

error_sets = [
    (name = "Davis 2017 low (1 km, 1 cm/s)", key = "d17low",
     navigation = davis2017_navigation(:low), execution = davis2017_execution_errors(:fixed_gaussian),
     desaturation = nothing),
    (name = "Davis 2017 medium (10 km, 10 cm/s)", key = "d17med",
     navigation = davis2017_navigation(:medium), execution = davis2017_execution_errors(:fixed_gaussian),
     desaturation = nothing),
    (name = "Davis 2022 Gateway baseline (1.5 km, 0.8 cm/s, desaturations)", key = "d22",
     navigation = InjectedNavigation(from_km(1.5 / 3), from_mm_per_s(8.0 / 3), :truth),
     execution = davis2022_execution_errors(), desaturation = davis2022_desaturations()),
]

setup(es, c) = MonteCarloSetup(; ref, controller = c, navigation = es.navigation, execution = es.execution,
                               desaturation = es.desaturation, threshold = from_mm_per_s(1.5), revs = REVS)

# -----------------------------------------------------------------------------
# Tuning the LQ weights on held-out seeds
# -----------------------------------------------------------------------------

σr_grid = [3.0, 10.0, 30.0, 100.0, 300.0, 1e3, 3e3, 1e4, 1e5]      # km
σv_grid = [3.0, 10.0, 30.0, 100.0, 300.0, 1e3, 3e3, 1e4, 1e5]      # mm/s
const σU = 10.0                                                 # mm/s; only ratios matter

lq(σr, σv, phase_free) = LinearQuadratic(ref, 0.0; σ_r = from_km(σr), σ_v = from_mm_per_s(σv),
                                         σ_u = from_mm_per_s(σU), phase_free)

tuned = Dict{Any,Any}()
tuning_tables = Dict{Any,Any}()
for es in error_sets, phase_free in (true, false)
    grid = Dict{Tuple{Float64,Float64},Float64}()
    for σr in σr_grid, σv in σv_grid
        c = lq(σr, σv, phase_free)
        maximum(abs, eigvals(Matrix(closed_loop_matrix(c, ref)))) < 1 || continue
        tag = "tune_$(es.key)_$(phase_free ? "free" : "hold")_$(Int(σr))_$(Int(σv))"
        rs = run_checkpointed(tag, tag * " revs=$REVS", setup(es, c), TUNE_SEEDS)
        any(r -> r.failed, rs) && continue
        grid[(σr, σv)] = mean(r.annual_dv_mps for r in rs)
    end
    best = argmin(grid)
    tuned[(es.key, phase_free)] = best
    tuning_tables[(es.key, phase_free)] = grid
end

# -----------------------------------------------------------------------------
# Main runs on seeds 1..N
# -----------------------------------------------------------------------------

controllers(es) = [
    ("x-axis crossing", XAxisCrossing()),
    ("Floquet mode", FloquetMode()),
    ("LQ, phase-free (tuned)", lq(tuned[(es.key, true)]..., true)),
    ("LQ, phase-holding (tuned)", lq(tuned[(es.key, false)]..., false)),
]

results = Dict{Any,Any}()
for es in error_sets, (cname, c) in controllers(es)
    tag = "compare_$(es.key)_" * replace(lowercase(cname), r"[^a-z]+" => "_")
    results[(es.key, cname)] = run_checkpointed(tag, tag * " $(c isa LinearQuadratic ? string(c.gain) : "") revs=$REVS",
                                                setup(es, c), SEEDS)
end

fmt(e) = @sprintf("%.3f [%.3f, %.3f]", e.value, e.lo, e.hi)
annual(rs) = [r.annual_dv_mps for r in rs if !r.failed]

# paired bootstrap of the ratio of a statistic between two controllers on the same seeds
function paired_ratio(a, b, stat; B = 2000, rng = Xoshiro(7))
    ok = [i for i in eachindex(a) if !a[i].failed && !b[i].failed]
    x = [a[i].annual_dv_mps for i in ok]
    y = [b[i].annual_dv_mps for i in ok]
    θ = stat(x) / stat(y)
    reps = Float64[]
    n = length(ok)
    for _ in 1:B
        idx = rand(rng, 1:n, n)
        push!(reps, stat(x[idx]) / stat(y[idx]))
    end
    sort!(reps)
    return θ, reps[round(Int, 0.025B)], reps[round(Int, 0.975B)]
end

# Row 1: distributions
io = IOBuffer()
println(io, """
Annual stationkeeping ΔV (m/s per year) of four controllers on the CR3BP 9:2 NRHO,
$REVS revolutions, one maneuver per revolution at apolune, $N trials per row
(seeds 1 to $N), 95% bootstrap intervals. Error sets as in
scripts/controller_comparison.jl: Davis et al. (2017) low and medium navigation
error (3σ read per axis) with their fixed execution error, and the Gateway
baseline of Davis et al. (2022) with desaturations. Navigation error displaces
the spacecraft after targeting (their procedure); 0.15 cm/s minimum maneuver; no
SRP. The LQ weights were tuned on seeds 1001 to $(1000 + NT) (next table).

| error set | controller | failed | mean [95% CI] | median | p99 [95% CI] | largest distance from the orbit, p99 (km) |
|---|---|---|---|---|---|---|""")
for es in error_sets, (cname, _) in controllers(es)
    rs = results[(es.key, cname)]
    st = summarize(annual(rs))
    dmax = quantile([to_km(r.max_distance) for r in rs if !r.failed], 0.99)
    @printf(io, "| %s | %s | %d of %d | %s | %.3f | %s | %.0f |\n", es.name, cname,
            count(r -> r.failed, rs), length(rs), fmt(st.mean), st.median, fmt(st.p99), dmax)
end
record!("controller_distributions", "Annual ΔV by controller and error set",
        String(take!(io)); seeds = "1-$N (tuning $(first(TUNE_SEEDS))-$(last(TUNE_SEEDS)))", runtime = time() - t_start)

# Row 2: x-axis crossing against tuned LQ
io = IOBuffer()
println(io, """
x-axis crossing control against linear-quadratic control with weights tuned for
least mean annual ΔV, at equal information (the same state, once per
revolution at apolune). Ratios are x-axis crossing over the other controller,
with paired bootstrap intervals over the same seeds (2000 replicates). Ratios
above 1 mean x-axis crossing costs more. The phase-free LQ measures deviation
the way x-axis crossing does (drift along the orbit is not corrected) and is
the like-for-like comparison. The phase-holding LQ also keeps the spacecraft in
phase with the reference, which x-axis crossing does not.

| error set | other controller | ratio of means [95% CI] | ratio of p99 [95% CI] |
|---|---|---|---|""")
for es in error_sets, other in ("LQ, phase-free (tuned)", "LQ, phase-holding (tuned)", "Floquet mode")
    a, b = results[(es.key, "x-axis crossing")], results[(es.key, other)]
    m = paired_ratio(a, b, mean)
    p = paired_ratio(a, b, v -> quantile(v, 0.99))
    @printf(io, "| %s | %s | %.3f [%.3f, %.3f] | %.3f [%.3f, %.3f] |\n", es.name, other, m..., p...)
end
println(io, """

**Tuning.** The weights are Bryson's rule values σ_r (km) and σ_v (mm/s) with σ_u = $σU mm/s
(only the ratios matter), on a grid of 9 by 9 from 3 to 10⁵. The table gives the tuned
pair and its mean annual ΔV on the tuning seeds. A tuned value on the edge of the grid
means the least-ΔV weights lie at or beyond it.

| error set | LQ form | tuned σ_r (km) | tuned σ_v (mm/s) | mean on tuning seeds | on the grid edge |
|---|---|---|---|---|---|""")
for es in error_sets, phase_free in (true, false)
    σr, σv = tuned[(es.key, phase_free)]
    g = tuning_tables[(es.key, phase_free)]
    edge = σr in (first(σr_grid), last(σr_grid)) || σv in (first(σv_grid), last(σv_grid))
    @printf(io, "| %s | %s | %.0f | %.0f | %.3f | %s |\n", es.name, phase_free ? "phase-free" : "phase-holding",
            σr, σv, g[(σr, σv)], edge ? "yes" : "no")
end
record!("controller_xaxis_vs_lq", "x-axis crossing against tuned linear-quadratic control",
        String(take!(io)); seeds = "1-$N (tuning $(first(TUNE_SEEDS))-$(last(TUNE_SEEDS)))", runtime = time() - t_start)
# Row 3: is the gap an effect of the minimum maneuver? Same runs without it, and
# the linear analysis (which has no minimum maneuver) for both controllers.
t3 = time()
TRIALS_RUN[] = 0
TRIALS_CACHED[] = 0
io = IOBuffer()
println(io, """
The gap between x-axis crossing and the tuned phase-free LQ, with and without
the 0.15 cm/s minimum maneuver (skipped burns are about 15% of all at the low
level and under 2% at the medium level for both controllers), and as predicted
by the linear covariance analysis, which has no minimum maneuver. $N trials per
Monte Carlo row, seeds 1 to $N; ratios are x-axis crossing over LQ with paired
bootstrap intervals.

| error set | with minimum maneuver | without minimum maneuver | linear analysis |
|---|---|---|---|""")
for es in error_sets
    lqc = lq(tuned[(es.key, true)]..., true)
    nothr(c) = MonteCarloSetup(; ref, controller = c, navigation = es.navigation, execution = es.execution,
                               desaturation = es.desaturation, threshold = 0.0, revs = REVS)
    a = run_checkpointed("nothreshold_$(es.key)_xaxis", "nothr $(es.key) xaxis revs=$REVS", nothr(XAxisCrossing()), SEEDS)
    b = run_checkpointed("nothreshold_$(es.key)_lqfree", "nothr $(es.key) lqfree $(lqc.gain) revs=$REVS", nothr(lqc), SEEDS)
    with = paired_ratio(results[(es.key, "x-axis crossing")], results[(es.key, "LQ, phase-free (tuned)")], mean)
    without = paired_ratio(a, b, mean)
    lin = lincov(nothr(XAxisCrossing())).mean_annual_dv_mps / lincov(nothr(lqc)).mean_annual_dv_mps
    @printf(io, "| %s | %.3f [%.3f, %.3f] | %.3f [%.3f, %.3f] | %.3f |\n", es.name, with..., without..., lin)
end
println(io, """

The linear analysis omits desaturation impulses, so its ratio for the Gateway
baseline covers navigation and execution errors only.
""")
record!("controller_gap_minimum_maneuver", "x-axis crossing against tuned LQ, with and without the minimum maneuver",
        String(take!(io)); seeds = "1-$N", runtime = time() - t3)
@info "done" runtime = time() - t_start
