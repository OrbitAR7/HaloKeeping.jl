# Navigation by a filter in the loop, against navigation error injected at each
# maneuver.
#
#   julia --project=scripts -t auto scripts/filter_in_the_loop.jl
#
# Setup: x-axis crossing control on the CR3BP 9:2 NRHO, 50 revolutions, the
# Gateway baseline of Davis et al. (2022): Gates-type execution errors, four
# desaturation impulses per revolution, 0.15 cm/s minimum maneuver, insertion
# dispersion of 1.5 km and 0.8 cm/s (3σ per axis). No SRP, as in the controller
# comparison.
#
# Navigation:
# - an EKF processing DSN range and range rate as modelled by Newman and Davis
#   (AAS 23-114): 1 m and 0.1 mm/s noise, 7.5 m range bias per pass, data
#   cutoff 24 h before each maneuver, under three schedules: their uncrewed three
#   8-hour passes per revolution, continuous tracking to the cutoff, and
#   continuous tracking with no data within 24 h of perilune;
# - the same with a UKF (three passes), as a check on the EKF;
# - injected knowledge error with the filter's average covariance at the
#   maneuvers (all six components and their correlations), and with an isotropic
#   covariance of the same size (Davis et al.'s form);
# - the three-pass EKF with the pre-maneuver desaturation moved from 3 h before
#   the maneuver (after the data cutoff) to 0.78 of a period, before the last
#   tracking pass, as a design variant;
# - Davis et al. (2022)'s injected error, 1.5 km and 0.8 cm/s (3σ per axis),
#   displacing the spacecraft after targeting, for reference.

include(joinpath(@__DIR__, "common.jl"))
using LinearAlgebra

const N = parse(Int, get(ENV, "HALOKEEPING_TRIALS", "1000"))
const NC = min(N, 200)            # consistency check and UKF runs
const SEEDS = collect(1:N)
const REVS = 50
chisq_mean_bounds = HaloKeeping.ET.chisq_mean_bounds

ref = reference_orbit()
T = ref.period
t_start = time()

insertion = InjectedNavigation(from_km(1.5 / 3), from_mm_per_s(8.0 / 3), :truth)
base = (; ref, controller = XAxisCrossing(), execution = davis2022_execution_errors(),
        desaturation = davis2022_desaturations(), threshold = from_mm_per_s(1.5), revs = REVS, insertion)
setup(nav) = MonteCarloSetup(; base..., navigation = nav)

schedules = [
    (key = "three", name = "three 8-hour passes per revolution",
     tracking = newman_davis_tracking(T)),
    (key = "cont", name = "continuous to the data cutoff",
     tracking = newman_davis_tracking(T; schedule = :continuous)),
    (key = "contgap", name = "continuous, none within 24 h of perilune",
     tracking = newman_davis_tracking(T; schedule = :continuous, perilune_gap_hours = 24)),
]

describe(trk) = @sprintf("passes %s, interval %.6g, mask %.4g, gap %.6g", string(trk.passes), trk.interval, trk.mask, trk.perilune_gap)

runs = Dict{String,Any}()
for sc in schedules
    nav = FilterNavigation(sc.tracking)
    runs["ekf_" * sc.key] = run_checkpointed("filter_ekf_$(sc.key)", "ekf " * describe(sc.tracking) * " revs=$REVS", setup(nav), SEEDS)
end
# the pre-maneuver desaturation before the last pass (0.78 of the period)
# instead of after the data cutoff (0.98)
early = DesaturationModel([0.48, 0.50, 0.52, 0.78], davis2022_desaturations().σ)
runs["ekf_three_early"] = run_checkpointed("filter_ekf_three_early", "ekf early desat 0.78 " * describe(schedules[1].tracking) * " revs=$REVS",
                                           MonteCarloSetup(; base..., desaturation = early,
                                                           navigation = FilterNavigation(schedules[1].tracking)), SEEDS)
nav_ukf = FilterNavigation(schedules[1].tracking; filter = :ukf)
runs["ukf_three"] = run_checkpointed("filter_ukf_three", "ukf " * describe(schedules[1].tracking) * " revs=$REVS",
                                     setup(nav_ukf), SEEDS[1:NC])

# -----------------------------------------------------------------------------
# The filter's knowledge at the maneuvers
# -----------------------------------------------------------------------------

const BURNS = 2:REVS          # the first maneuver sees the insertion error, not the filter's

errors(rs) = [r.knowledge_errors[k] for r in rs if !r.failed for k in BURNS if k <= length(r.knowledge_errors)]
covs(rs) = [r.knowledge_covariances[k] for r in rs if !r.failed for k in BURNS if k <= length(r.knowledge_covariances)]
mean_cov(rs) = (C = sum(covs(rs)) / length(covs(rs)); (C + C') / 2)
rms_axis(es, idx) = sqrt(mean(sum(abs2, e[idx]) for e in es) / 3)
σ_axis(C, idx) = sqrt(tr(C[idx, idx]) / 3)
nees(e, P) = dot(e, P \ e)

function consistency(rs)
    rs = [r for r in rs if !r.failed && length(r.knowledge_errors) == REVS]
    n = length(rs)
    per_epoch = [mean(nees(r.knowledge_errors[k], r.knowledge_covariances[k]) for r in rs) for k in BURNS]
    lo, hi = chisq_mean_bounds(6, n)
    all_lo, all_hi = chisq_mean_bounds(6, n * length(BURNS))
    return (; n, mean = mean(per_epoch), all_lo, all_hi, inside = count(v -> lo <= v <= hi, per_epoch),
            epochs = length(per_epoch), lo, hi)
end

# lag-one correlation of the normalized errors at successive maneuvers, largest over the six components
function lag_one(rs)
    ρ = zeros(6)
    for i in 1:6
        a = Float64[]; b = Float64[]
        for r in rs
            r.failed && continue
            for k in first(BURNS):length(r.knowledge_errors)-1
                push!(a, r.knowledge_errors[k][i] / sqrt(r.knowledge_covariances[k][i, i]))
                push!(b, r.knowledge_errors[k+1][i] / sqrt(r.knowledge_covariances[k+1][i, i]))
            end
        end
        ρ[i] = cor(a, b)
    end
    return ρ[argmax(abs.(ρ))]
end

io = IOBuffer()
println(io, """
Navigation error at the maneuvers when an EKF (or UKF) estimates the state from
DSN range and range rate (Newman and Davis, AAS 23-114: 1 m and 0.1 mm/s noise,
7.5 m range bias per pass, data cutoff 24 h before each maneuver). Gateway
baseline of Davis et al. (2022) otherwise: desaturations, Gates execution
errors, x-axis crossing control, 50 revolutions. RMS errors and the filter's
1σ are per axis, over maneuvers 2 to 50 of every trial (the first sees the
insertion error). NEES is the normalized estimation error squared in position
and velocity (6 degrees of freedom): its average over the first $NC trials at
each maneuver should lie inside the 95% χ² interval for that many trials, and
its average over all those maneuvers inside the interval given.

| navigation | trials | failed | samples per revolution | position RMS (km) | position 1σ (km) | velocity RMS (mm/s) | velocity 1σ (mm/s) | mean NEES [95% interval] | maneuvers inside the per-maneuver interval | lag-one correlation, largest |
|---|---|---|---|---|---|---|---|---|---|---|""")
labelled = [("EKF, " * sc.name, runs["ekf_" * sc.key]) for sc in schedules]
push!(labelled, ("UKF, " * schedules[1].name, runs["ukf_three"]))
push!(labelled, ("EKF, three passes, pre-maneuver desaturation before the last pass", runs["ekf_three_early"]))
for (name, rs) in labelled
    es = errors(rs)
    C = mean_cov(rs)
    c = consistency(rs[1:min(NC, length(rs))])
    spr = mean(r.measurements / max(r.revs_completed, 1) for r in rs if !r.failed)
    @printf(io, "| %s | %d | %d | %.0f | %.3f | %.3f | %.2f | %.2f | %.2f [%.2f, %.2f] | %d of %d | %.2f |\n",
            name, length(rs), count(r -> r.failed, rs), spr,
            to_km(rms_axis(es, 1:3)), to_km(σ_axis(C, 1:3)),
            to_mm_per_s(rms_axis(es, 4:6)), to_mm_per_s(σ_axis(C, 4:6)),
            c.mean, c.all_lo, c.all_hi, c.inside, c.epochs, lag_one(rs))
end
println(io, """

**Shape of the average covariance.** The square roots of the eigenvalues of the
filter's average position and velocity covariance at the maneuvers, largest
first. An isotropic error has three equal values.

| navigation | position (km) | velocity (mm/s) |
|---|---|---|""")
for (name, rs) in labelled
    C = mean_cov(rs)
    ep = sqrt.(reverse(eigvals(Symmetric(Matrix(C[1:3, 1:3])))))
    ev = sqrt.(reverse(eigvals(Symmetric(Matrix(C[4:6, 4:6])))))
    @printf(io, "| %s | %s | %s |\n", name, join((@sprintf("%.3f", to_km(v)) for v in ep), ", "),
            join((@sprintf("%.2f", to_mm_per_s(v)) for v in ev), ", "))
end
record!("filter_navigation_accuracy", "Navigation filter in the loop: accuracy and consistency", String(take!(io));
        seeds = "1-$N (UKF and NEES 1-$NC)", runtime = time() - t_start)

# -----------------------------------------------------------------------------
# Annual ΔV: filter against injected error of the same covariance
# -----------------------------------------------------------------------------

for key in ("three", "cont")
    C = mean_cov(runs["ekf_" * key])
    σr, σv = σ_axis(C, 1:3), σ_axis(C, 4:6)
    runs["inj_cov_" * key] = run_checkpointed("filter_injected_cov_$key", "injected cov $(vec(C)) revs=$REVS",
                                              setup(InjectedCovariance(C, :knowledge)), SEEDS)
    runs["inj_iso_" * key] = run_checkpointed("filter_injected_iso_$key", "injected iso $σr $σv revs=$REVS",
                                              setup(InjectedNavigation(σr, σv, :knowledge)), SEEDS)
end
runs["davis"] = run_checkpointed("filter_davis2022", "davis2022 truth revs=$REVS", setup(insertion), SEEDS)

rows = [
    ("EKF, " * schedules[1].name, "ekf_three"),
    ("UKF, " * schedules[1].name, "ukf_three"),
    ("injected, the filter's average covariance (three passes)", "inj_cov_three"),
    ("injected, isotropic of the same size (three passes)", "inj_iso_three"),
    ("EKF, " * schedules[2].name, "ekf_cont"),
    ("injected, the filter's average covariance (continuous)", "inj_cov_cont"),
    ("injected, isotropic of the same size (continuous)", "inj_iso_cont"),
    ("EKF, " * schedules[3].name, "ekf_contgap"),
    ("EKF, three passes, pre-maneuver desaturation before the last pass", "ekf_three_early"),
    ("injected, Davis et al. 2022 (1.5 km, 0.8 cm/s, 3σ per axis), displacing the spacecraft", "davis"),
]
io = IOBuffer()
println(io, """
Annual stationkeeping ΔV (m/s per year) with a filter in the loop and with
injected navigation error, same setup as the previous table (x-axis crossing
control, Gateway baseline errors, 50 revolutions), 95% bootstrap intervals.
Injected errors are knowledge errors (the controller sees them, the spacecraft
is not moved), drawn independently at each maneuver, except in the last row,
which follows Davis et al.'s procedure.

| navigation | trials | failed | mean [95% CI] | median | p99 [95% CI] | largest distance from the orbit, p99 (km) |
|---|---|---|---|---|---|---|""")
for (name, key) in rows
    rs = runs[key]
    st = summarize(annual(rs))
    dmax = to_km(quantile([r.max_distance for r in rs if !r.failed], 0.99))
    @printf(io, "| %s | %d | %d | %s | %.3f | %s | %.0f |\n", name, length(rs), count(r -> r.failed, rs),
            fmt(st.mean), st.median, fmt(st.p99), dmax)
end
println(io, """

**Paired ratios** over the same seeds (2000 bootstrap replicates). The filter
against injection with its own average covariance is the reduction test: the
same knowledge-error covariance, but drawn independently at each maneuver.

| comparison | ratio of means [95% CI] | ratio of p99 [95% CI] |
|---|---|---|""")
pairs = [
    ("EKF / injected with its covariance, three passes", "ekf_three", "inj_cov_three"),
    ("isotropic / full covariance, injected, three passes", "inj_iso_three", "inj_cov_three"),
    ("EKF / injected with its covariance, continuous", "ekf_cont", "inj_cov_cont"),
    ("isotropic / full covariance, injected, continuous", "inj_iso_cont", "inj_cov_cont"),
    ("continuous / three passes (EKF)", "ekf_cont", "ekf_three"),
    ("continuous without perilune / continuous (EKF)", "ekf_contgap", "ekf_cont"),
    ("UKF / EKF, three passes", "ukf_three", "ekf_three"),
    ("desaturation before the last pass / after the cutoff (EKF, three passes)", "ekf_three_early", "ekf_three"),
    ("EKF three passes / Davis et al. 2022 injected", "ekf_three", "davis"),
]
for (name, a, b) in pairs
    ra, rb = runs[a], runs[b]
    n = min(length(ra), length(rb))
    m = paired_ratio(ra[1:n], rb[1:n], mean)
    p = paired_ratio(ra[1:n], rb[1:n], v -> quantile(v, 0.99))
    @printf(io, "| %s | %.3f [%.3f, %.3f] | %.3f [%.3f, %.3f] |\n", name, m..., p...)
end
record!("filter_annual_dv", "Annual ΔV with a filter in the loop and with injected error", String(take!(io));
        seeds = "1-$N (UKF 1-$NC)", runtime = time() - t_start)
