# Where along the orbit, and how often, to maneuver: burn phase and cadence for
# x-axis crossing control, with injected navigation error and with a filter in
# the loop, and what a perilune tracking gap and the data cutoff cost.
#
#   julia --project=scripts -t auto scripts/placement.jl
#
# Maneuvers at phase φ (fraction of the period after the spacecraft's own
# apolune crossing), every 1, 2 or 3 revolutions. x-axis crossing targets the
# perilune crossing six revolutions after the next one (`xaxis_for_phase`).
# Desaturations: the three around perilune stay at 0.48, 0.50 and 0.52 of the
# period; the one "prior to OM burns" stays 0.02 of a period before the
# maneuver. 50 revolutions, no SRP and no minimum maneuver, so the Monte Carlo
# and the linear analysis are the same model.
#
# Error sets:
# - Davis et al. (2017) low navigation error (1 km, 1 cm/s, 3σ per axis),
#   displacing the spacecraft, fixed Gaussian execution error, no desaturations:
#   the setting in which maneuvering at apolune was proposed;
# - the Gateway baseline of Davis et al. (2022): 1.5 km and 0.8 cm/s injected
#   (3σ per axis, displacing the spacecraft), Gates execution errors, four
#   desaturations per revolution;
# - the same execution and desaturation errors with an EKF in the loop on DSN
#   range and range rate (Newman and Davis, AAS 23-114), and with knowledge
#   error injected with the filter's average covariance at each phase.
#
# Parts: (1) the linear map over a fine phase grid and three cadences; (2) a
# survey of the filter's covariance at the maneuver by phase (100 trials of 12
# revolutions per phase and tracking schedule), which feeds the linear map; (3)
# Monte Carlo checks, 1000 trials each, paired on seeds 1-1000.

include(joinpath(@__DIR__, "common.jl"))
using LinearAlgebra

const N = parse(Int, get(ENV, "HALOKEEPING_TRIALS", "1000"))
const NSURVEY = min(N, 100)            # filter survey trials per phase
const SEEDS = collect(1:N)
const REVS = 50
const SURVEY_REVS = 12
const SURVEY_BURNS = 3:SURVEY_REVS     # the first maneuver sees the insertion error; one more to settle
const BURNS = 2:REVS

ref = reference_orbit()
T = ref.period
t_start = time()
hr = from_days(1 / 24)

desat = davis2022_desaturations()
gw_nav = InjectedNavigation(from_km(1.5 / 3), from_mm_per_s(8.0 / 3), :truth)
gw = (; ref, execution = davis2022_execution_errors(), desaturation = desat, revs = REVS, insertion = gw_nav)
low = davis2017_navigation(:low)
dl = (; ref, execution = davis2017_execution_errors(:fixed_gaussian), revs = REVS, insertion = low)

setup_gw(φ, nav; cadence = 1, kw...) =
    MonteCarloSetup(; gw..., controller = xaxis_for_phase(φ), navigation = nav, phase = φ, cadence, kw...)
setup_dl(φ; cadence = 1, controller = xaxis_for_phase(φ)) =
    MonteCarloSetup(; dl..., controller, navigation = low, phase = φ, cadence)

ta(φ) = true_anomaly(ref, φ * T)
hours(φ) = to_days(φ * T) * 24
fmtg(x) = isfinite(x) ? (abs(x) >= 100 ? @sprintf("%.3g", x) : @sprintf("%.3f", x)) : "—"
pk(φ) = @sprintf("%.2f", φ)

# -----------------------------------------------------------------------------
# 1. The linear map over phase and cadence
# -----------------------------------------------------------------------------

const PHASES = sort(unique(round.(vcat(collect(0:0.05:0.95), collect(0.41:0.01:0.59)); digits = 2)))
const CADENCES = (1, 2, 3)

lin_dl = Dict((φ, c) => lincov(setup_dl(φ; cadence = c)).mean_annual_dv_mps for φ in PHASES, c in CADENCES)
lin_gw = Dict((φ, c) => lincov(setup_gw(φ, gw_nav; cadence = c); desaturation = desat).mean_annual_dv_mps
              for φ in PHASES, c in CADENCES)
lin_fl_dl = Dict(φ => lincov(setup_dl(φ; controller = FloquetMode())).mean_annual_dv_mps for φ in PHASES)
lin_fl_gw = Dict(φ => lincov(MonteCarloSetup(; gw..., controller = FloquetMode(), navigation = gw_nav, phase = φ);
                             desaturation = desat).mean_annual_dv_mps for φ in PHASES)

# grid phases whose cost is within a factor of the minimum, written as ranges
# of consecutive grid points (the grid is circular: 0.95 is next to 0)
function band(costs::Dict, c, f)
    m = minimum(costs[(φ, c)] for φ in PHASES)
    inside = [costs[(φ, c)] <= f * m for φ in PHASES]
    n = length(PHASES)
    all(inside) && return "all phases"
    start = findfirst(i -> inside[i] && !inside[mod1(i - 1, n)], 1:n)
    parts = String[]
    i = start
    for _ in 1:n
        if inside[i] && !inside[mod1(i - 1, n)]
            j = i
            while inside[mod1(j + 1, n)]
                j = mod1(j + 1, n)
            end
            push!(parts, PHASES[i] == PHASES[j] ? @sprintf("%.2f (%.0f°)", PHASES[i], ta(PHASES[i])) :
                         @sprintf("%.2f to %.2f (%.0f° to %.0f°)", PHASES[i], PHASES[j], ta(PHASES[i]), ta(PHASES[j])))
        end
        i = mod1(i + 1, n)
    end
    return join(parts, "; ")
end

argmin_phase(costs, c) = PHASES[argmin([costs[(φ, c)] for φ in PHASES])]

io = IOBuffer()
println(io, """
Mean annual ΔV (m/s per year) from the linear covariance recursion on the
maneuver-to-maneuver map, for x-axis crossing control with maneuvers at phase
φ after the spacecraft's apolune crossing (TA: the reference's osculating true
anomaly about the Moon there; hours after apolune), every 1, 2 or 3
revolutions, and for Floquet-mode control every revolution. 50 revolutions, no
SRP, no minimum maneuver. Davis 2017 low: 1 km and 1 cm/s (3σ per axis)
displacing the spacecraft, fixed Gaussian execution error, no desaturations.
Gateway: 1.5 km and 0.8 cm/s displacing the spacecraft, Gates execution
errors, four desaturations per revolution, the one before the maneuver moving
with it. The linear analysis leaves out failures and the fallback horizons;
near perilune (φ near 0.5) the targeting sensitivity to the burn becomes small
and the linear cost very large.
""")
for (label, costs, fl) in (("Davis 2017 low", lin_dl, lin_fl_dl), ("Gateway baseline", lin_gw, lin_fl_gw))
    println(io, "\n**$label.**\n")
    println(io, "| φ | TA (°) | hours after apolune | x-axis, every revolution | every 2 | every 3 | Floquet mode, every revolution |")
    println(io, "|---|---|---|---|---|---|---|")
    for φ in PHASES
        @printf(io, "| %.2f | %.1f | %.1f | %s | %s | %s | %s |\n", φ, ta(φ), hours(φ),
                fmtg(costs[(φ, 1)]), fmtg(costs[(φ, 2)]), fmtg(costs[(φ, 3)]), fmtg(fl[φ]))
    end
end
println(io, """

**Minimum and flat region.** The least-cost phase on the grid for each cadence,
and the grid phases within 2% and 5% of that cadence's minimum.

| error set | cadence | minimum | at φ (TA) | within 2% | within 5% | minimum / every-revolution minimum |
|---|---|---|---|---|---|---|""")
for (label, costs) in (("Davis 2017 low", lin_dl), ("Gateway baseline", lin_gw))
    m1 = minimum(costs[(φ, 1)] for φ in PHASES)
    for c in CADENCES
        φm = argmin_phase(costs, c)
        @printf(io, "| %s | every %d | %.3f | %.2f (%.0f°) | %s | %s | %.3f |\n", label, c, costs[(φm, c)], φm, ta(φm),
                band(costs, c, 1.02), band(costs, c, 1.05), costs[(φm, c)] / m1)
    end
end
println(io, """

**Location against cadence.** Cost at each phase relative to the minimum over
all phases and cadences, for a few phases away from perilune.

| error set | cadence | φ = 0 | 0.2 | 0.35 | 0.4 | 0.6 | 0.65 | 0.8 |
|---|---|---|---|---|---|---|---|---|""")
for (label, costs) in (("Davis 2017 low", lin_dl), ("Gateway baseline", lin_gw))
    m = minimum(values(costs))
    for c in CADENCES
        @printf(io, "| %s | every %d | %s |\n", label, c,
                join((@sprintf("%.3f", costs[(φ, c)] / m) for φ in (0.0, 0.2, 0.35, 0.4, 0.6, 0.65, 0.8)), " | "))
    end
end
record!("placement_linear", "Burn placement and cadence (linear analysis)", String(take!(io));
        seeds = "none (linear analysis)", runtime = time() - t_start)
@info "linear map done" runtime = time() - t_start

# -----------------------------------------------------------------------------
# 2. The filter's knowledge at the maneuver, by phase
# -----------------------------------------------------------------------------

const SCHEDULES = [
    (key = "cont24", name = "continuous, 24 h cutoff",
     make = φ -> newman_davis_tracking(T; schedule = :continuous, phase = φ)),
    (key = "cont4", name = "continuous, 4 h cutoff",
     make = φ -> newman_davis_tracking(T; schedule = :continuous, phase = φ, cutoff_hours = 4)),
    (key = "gap", name = "continuous, 24 h cutoff, none within 24 h of perilune",
     make = φ -> newman_davis_tracking(T; schedule = :continuous, phase = φ, perilune_gap_hours = 24)),
    (key = "three", name = "three 8-hour passes, 24 h cutoff",
     make = φ -> newman_davis_tracking(T; phase = φ)),
]
describe(trk) = @sprintf("passes %s, interval %.6g, mask %.4g, gap %.6g, cutoff %.6g", string(trk.passes),
                         trk.interval, trk.mask, trk.perilune_gap, trk.cutoff)
ekf_setup(φ, sc; revs = REVS, kw...) = setup_gw(φ, FilterNavigation(sc.make(φ)); revs, kw...)

covs(rs, burns) = [r.knowledge_covariances[k] for r in rs if !r.failed for k in burns if k <= length(r.knowledge_covariances)]
errs(rs, burns) = [r.knowledge_errors[k] for r in rs if !r.failed for k in burns if k <= length(r.knowledge_errors)]
mean_cov(rs, burns) = (C = sum(covs(rs, burns)) / length(covs(rs, burns)); (C + C') / 2)
σ_axis(C, idx) = sqrt(tr(C[idx, idx]) / 3)
rms_axis(es, idx) = sqrt(mean(sum(abs2, e[idx]) for e in es) / 3)

const SURVEY_PHASES = [φ for φ in PHASES if φ <= 0.85 && !(0.4 < φ < 0.6) && isapprox(20φ, round(20φ); atol = 1e-9)]
survey = Dict{Tuple{String,Float64},Any}()
for sc in SCHEDULES, φ in SURVEY_PHASES
    s = ekf_setup(φ, sc; revs = SURVEY_REVS)
    rs = run_checkpointed("placement_survey_$(sc.key)_$(pk(φ))", "survey ekf φ=$φ " * describe(s.navigation.tracking) *
                          " revs=$SURVEY_REVS", s, collect(1:NSURVEY))
    survey[(sc.key, φ)] = (; C = mean_cov(rs, SURVEY_BURNS), e = errs(rs, SURVEY_BURNS), failed = count(r -> r.failed, rs))
end
C0 = survey[("cont24", 0.0)].C

io = IOBuffer()
println(io, """
The EKF's knowledge of the state at the maneuver as a function of the burn
phase, for four tracking schedules (DSN range and range rate as in Newman and
Davis, AAS 23-114; passes tied to the orbit, data cutoff before each maneuver).
Gateway baseline otherwise, x-axis crossing control. $NSURVEY trials of
$SURVEY_REVS revolutions per phase and schedule, maneuvers $(first(SURVEY_BURNS)) to
$(last(SURVEY_BURNS)) of each (the first sees the insertion error). The filter's
average 1σ per axis, and the RMS of its actual errors.

| tracking | φ | TA (°) | failed | position 1σ (km) | velocity 1σ (mm/s) | velocity RMS (mm/s) |
|---|---|---|---|---|---|---|""")
for sc in SCHEDULES, φ in SURVEY_PHASES
    v = survey[(sc.key, φ)]
    @printf(io, "| %s | %.2f | %.1f | %d | %.3f | %.2f | %.2f |\n", sc.name, φ, ta(φ), v.failed,
            to_km(σ_axis(v.C, 1:3)), to_mm_per_s(σ_axis(v.C, 4:6)), to_mm_per_s(rms_axis(v.e, 4:6)))
end
record!("placement_navigation", "Navigation knowledge at the burn by phase", String(take!(io));
        seeds = "1-$NSURVEY per phase and schedule", runtime = time() - t_start)

# linear cost with knowledge error injected: the filter's covariance at each
# phase (matched), or its covariance at apolune held at every phase (constant)
lin_known(φ, C) = lincov(setup_gw(φ, InjectedCovariance(C, :knowledge)); desaturation = desat).mean_annual_dv_mps
lin_matched = Dict((sc.key, φ) => lin_known(φ, survey[(sc.key, φ)].C) for sc in SCHEDULES for φ in SURVEY_PHASES)
lin_const = Dict(φ => lin_known(φ, C0) for φ in SURVEY_PHASES)
@info "filter survey done" runtime = time() - t_start

# -----------------------------------------------------------------------------
# 3. Monte Carlo checks
# -----------------------------------------------------------------------------

mc(name, key, s) = run_checkpointed("placement_$name", key * " revs=$REVS", s, SEEDS)
runs = Dict{String,Any}()

const GW_PHASES = [0.0, 0.2, 0.35, 0.45, 0.5, 0.55, 0.65, 0.8]       # Gateway injected, every revolution
for φ in GW_PHASES
    runs["gw_$(pk(φ))_1"] = mc("gw_$(pk(φ))_1", "gateway truth φ=$φ cadence=1", setup_gw(φ, gw_nav))
end
# least-cost linear phase among those the Monte Carlo harness flies (below 0.9)
best_gw = Dict(c => (ps = [φ for φ in PHASES if φ < 0.9]; ps[argmin([lin_gw[(φ, c)] for φ in ps])]) for c in (2, 3))
for c in (2, 3), φ in unique([0.0, best_gw[c]])
    runs["gw_$(pk(φ))_$c"] = mc("gw_$(pk(φ))_$c", "gateway truth φ=$φ cadence=$c", setup_gw(φ, gw_nav; cadence = c))
end
for φ in (0.0, 0.35, 0.5, 0.65)
    runs["dl_$(pk(φ))_1"] = mc("dl_$(pk(φ))_1", "davis low φ=$φ cadence=1", setup_dl(φ))
end
runs["dl_0.00_2"] = mc("dl_0.00_2", "davis low φ=0.0 cadence=2", setup_dl(0.0; cadence = 2))

const EKF_PHASES = [0.0, 0.2, 0.35, 0.45, 0.55, 0.65, 0.8]
sched(key) = only(sc for sc in SCHEDULES if sc.key == key)
for φ in EKF_PHASES
    s = ekf_setup(φ, sched("cont24"))
    runs["ekf_cont24_$(pk(φ))"] = mc("ekf_cont24_$(pk(φ))", "ekf φ=$φ " * describe(s.navigation.tracking), s)
end
for (key, φs) in (("cont4", (0.0, 0.35, 0.65)), ("gap", (0.0, 0.35, 0.65, 0.8)), ("three", (0.0, 0.65)))
    for φ in φs
        s = ekf_setup(φ, sched(key))
        runs["ekf_$(key)_$(pk(φ))"] = mc("ekf_$(key)_$(pk(φ))", "ekf φ=$φ " * describe(s.navigation.tracking), s)
    end
end
# the pre-maneuver desaturation before the data cutoff (0.78 of the period,
# 0.22 before the maneuver) instead of after it, with the perilune gap
early = DesaturationModel([0.48, 0.50, 0.52, 0.78], desat.σ)
let s = ekf_setup(0.0, sched("gap"); desaturation = early)
    runs["ekf_gap_early_0.00"] = mc("ekf_gap_early_0.00", "ekf early desat 0.78 φ=0.0 " * describe(s.navigation.tracking), s)
end
# knowledge error injected with the filter's average covariance at the same
# phase (matched), and with its covariance at apolune at every phase (constant)
Cmc = Dict(φ => mean_cov(runs["ekf_cont24_$(pk(φ))"], BURNS) for φ in EKF_PHASES)
for φ in EKF_PHASES
    runs["matched_$(pk(φ))"] = mc("matched_$(pk(φ))", "matched knowledge φ=$φ C=$(vec(Cmc[φ]))",
                                  setup_gw(φ, InjectedCovariance(Cmc[φ], :knowledge)))
    φ == 0 && continue
    runs["const_$(pk(φ))"] = mc("const_$(pk(φ))", "constant knowledge φ=$φ C=$(vec(Cmc[0.0]))",
                                setup_gw(φ, InjectedCovariance(Cmc[0.0], :knowledge)))
end
runs["const_0.00"] = runs["matched_0.00"]

enough(rs) = count(r -> !r.failed, rs) >= 2
stats_of(rs) = enough(rs) ? summarize(annual(rs)) : nothing
fmean(rs) = (s = stats_of(rs); s === nothing ? "—" : fmt(s.mean))
fp99(rs) = (s = stats_of(rs); s === nothing ? "—" : fmt(s.p99))
function fratio(a, b, stat = mean)
    n = count(i -> !a[i].failed && !b[i].failed, eachindex(a))
    n >= 2 || return "—"
    @sprintf("%.3f [%.3f, %.3f]", paired_ratio(a, b, stat)...)
end
nfail(rs) = count(r -> r.failed, rs)
mcmean(rs) = enough(rs) ? mean(annual(rs)) : NaN

io = IOBuffer()
println(io, """
Monte Carlo checks of the linear map: $N trials each, 50 revolutions, seeds
1-$N, same error sets as the linear table (injected error displacing the
spacecraft; no SRP, no minimum maneuver). Mean and 99th percentile of the
annual ΔV (m/s per year) with 95% bootstrap intervals; failed trials (targeting
failures or escapes) are counted and left out of the statistics. The ratio is
paired, over the seeds that succeed in both runs, against maneuvers at apolune
every revolution with the same errors.

| error set | φ | TA (°) | cadence | failed | mean [95% CI] | p99 [95% CI] | mean / φ = 0 every revolution [95% CI] | linear mean | Monte Carlo / linear |
|---|---|---|---|---|---|---|---|---|---|""")
mc_rows = vcat([("Gateway baseline", "gw", φ, 1, lin_gw) for φ in GW_PHASES],
               [("Gateway baseline", "gw", φ, c, lin_gw) for c in (2, 3) for φ in unique([0.0, best_gw[c]])],
               [("Davis 2017 low", "dl", φ, 1, lin_dl) for φ in (0.0, 0.35, 0.5, 0.65)],
               [("Davis 2017 low", "dl", 0.0, 2, lin_dl)])
for (label, key, φ, c, lin) in mc_rows
    rs = runs["$(key)_$(pk(φ))_$c"]
    base = runs["$(key)_0.00_1"]
    l = lin[(φ, c)]
    @printf(io, "| %s | %.2f | %.1f | every %d | %d | %s | %s | %s | %s | %s |\n", label, φ, ta(φ), c, nfail(rs),
            fmean(rs), fp99(rs), rs === base ? "1" : fratio(rs, base), fmtg(l), enough(rs) ? @sprintf("%.3f", mcmean(rs) / l) : "—")
end
record!("placement_monte_carlo", "Burn placement checked by Monte Carlo", String(take!(io));
        seeds = "1-$N", runtime = time() - t_start)

io = IOBuffer()
println(io, """
Annual ΔV (m/s per year) by burn phase with an EKF in the loop (continuous DSN
tracking, 24 h data cutoff before each maneuver), against knowledge error
injected independently at each maneuver with the EKF's average covariance at
that phase (matched) and with its average covariance for maneuvers at apolune
(constant), and against Davis et al. (2022)'s injected error displacing the
spacecraft. Gateway execution and desaturation errors, x-axis crossing control,
$N trials of 50 revolutions, paired on seeds. Matched against constant
separates the effect of worse knowledge at a phase from the effect of the phase
itself; the EKF against matched is the effect of the filter's errors being
correlated from one maneuver to the next. The linear columns use the survey's
covariance (previous table); the filter's 1σ is from the Monte Carlo runs,
maneuvers 2 to 50.

| φ | TA (°) | EKF failed | velocity 1σ at the burn (mm/s) | EKF mean [95% CI] | matched mean [95% CI] | constant mean [95% CI] | Davis 2022 injected mean [95% CI] | EKF / matched [95% CI] | matched / constant [95% CI] | EKF / EKF at φ = 0 [95% CI] | linear matched | linear constant |
|---|---|---|---|---|---|---|---|---|---|---|---|---|""")
for φ in EKF_PHASES
    e, m, c = runs["ekf_cont24_$(pk(φ))"], runs["matched_$(pk(φ))"], runs["const_$(pk(φ))"]
    d = runs["gw_$(pk(φ))_1"]
    lm = haskey(lin_matched, ("cont24", φ)) ? fmtg(lin_matched[("cont24", φ)]) : "—"
    lc = haskey(lin_const, φ) ? fmtg(lin_const[φ]) : fmtg(lin_known(φ, C0))
    @printf(io, "| %.2f | %.1f | %d | %.2f | %s | %s | %s | %s | %s | %s | %s | %s | %s |\n", φ, ta(φ), nfail(e),
            to_mm_per_s(σ_axis(Cmc[φ], 4:6)), fmean(e), fmean(m), fmean(c), fmean(d), fratio(e, m),
            φ == 0 ? "1" : fratio(m, c), φ == 0 ? "1" : fratio(e, runs["ekf_cont24_0.00"]), lm, lc)
end
println(io, """

**Linear map with the filter's knowledge.** Linear mean annual ΔV over the
survey phases: knowledge error with the survey covariance of each tracking
schedule (matched), with the apolune covariance of continuous tracking held
at every phase (constant), and Davis et al. (2022)'s injected error displacing
the spacecraft (from the first table).

| φ | TA (°) | constant | matched, continuous 24 h | matched, continuous 4 h | matched, perilune gap | matched, three passes | Davis 2022 injected |
|---|---|---|---|---|---|---|---|""")
for φ in SURVEY_PHASES
    @printf(io, "| %.2f | %.1f | %s | %s | %s | %s | %s | %s |\n", φ, ta(φ), fmtg(lin_const[φ]),
            fmtg(lin_matched[("cont24", φ)]), fmtg(lin_matched[("cont4", φ)]), fmtg(lin_matched[("gap", φ)]),
            fmtg(lin_matched[("three", φ)]), fmtg(lin_gw[(φ, 1)]))
end
record!("placement_filter", "Burn placement with a filter in the loop", String(take!(io));
        seeds = "1-$N", runtime = time() - t_start)

io = IOBuffer()
println(io, """
What the tracking schedule costs as a function of burn phase, with an EKF in
the loop (Gateway baseline errors, x-axis crossing control, $N trials of 50
revolutions). Each variant against continuous tracking with a 24 h cutoff at the
same phase, paired on seeds: a 4 h cutoff; no data within 24 h of perilune;
the three 8-hour passes per revolution; and the perilune gap with the
pre-maneuver desaturation moved before the data cutoff (0.22 of a period before
the maneuver instead of 0.02).

| tracking | φ | TA (°) | failed | velocity 1σ at the burn (mm/s) | mean [95% CI] | p99 [95% CI] | mean / continuous 24 h [95% CI] | p99 / continuous 24 h [95% CI] |
|---|---|---|---|---|---|---|---|---|""")
variants = [("continuous, 4 h cutoff", "ekf_cont4", (0.0, 0.35, 0.65)),
            ("continuous, no data within 24 h of perilune", "ekf_gap", (0.0, 0.35, 0.65, 0.8)),
            ("three 8-hour passes", "ekf_three", (0.0, 0.65)),
            ("no data within 24 h of perilune, desaturation before the cutoff", "ekf_gap_early", (0.0,))]
for (name, key, φs) in variants, φ in φs
    rs = runs["$(key)_$(pk(φ))"]
    b = runs["ekf_cont24_$(pk(φ))"]
    @printf(io, "| %s | %.2f | %.1f | %d | %.2f | %s | %s | %s | %s |\n", name, φ, ta(φ), nfail(rs),
            to_mm_per_s(σ_axis(mean_cov(rs, BURNS), 4:6)), fmean(rs), fp99(rs), fratio(rs, b),
            fratio(rs, b, v -> quantile(v, 0.99)))
end
println(io, """

**Desaturation timing with the perilune gap**, at φ = 0: the early
pre-maneuver desaturation against the usual one, both with no data within 24 h
of perilune: mean ratio $(fratio(runs["ekf_gap_early_0.00"], runs["ekf_gap_0.00"])).
""")
record!("placement_tracking", "Perilune tracking gap and data cutoff by burn phase", String(take!(io));
        seeds = "1-$N", runtime = time() - t_start)
@info "done" runtime = time() - t_start
