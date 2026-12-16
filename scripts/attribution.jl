# Attribution of annual stationkeeping ΔV to its error sources, for x-axis
# crossing control on the Gateway baseline of Davis et al. (AAS 22-545):
#
# (1) a budget by source from the linear covariance analysis, each source alone,
#     checked against nonlinear Monte Carlo of the same source alone;
# (2) Sobol indices of mean and 99th-percentile annual ΔV over the error
#     levels, each varied over a range that spans the published sets (an
#     assumption, stated in the row), with the linear analysis as the model and
#     a polynomial chaos expansion as a cross-check;
# (3) the linear analysis against Monte Carlo at the corner of those ranges
#     where every error is largest, to show the model holds over the box.
#
#   julia --project=scripts -t auto scripts/attribution.jl
#
# Trials per Monte Carlo configuration: 1000, or HALOKEEPING_TRIALS. Seeds 1..N.
# Sobol base sample: 8192 rows, or HALOKEEPING_SOBOL_N.

include(joinpath(@__DIR__, "common.jl"))
using Random: Xoshiro
using LinearAlgebra: tr, Diagonal

const N = parse(Int, get(ENV, "HALOKEEPING_TRIALS", "1000"))
const SEEDS = collect(1:N)
const REVS = 50
const NSOBOL = parse(Int, get(ENV, "HALOKEEPING_SOBOL_N", "8192"))
const NP99 = 10_000        # linearized runs behind each 99th percentile in the Sobol study

ref = reference_orbit()
sys = ref.system
T = ref.period
t_start = time()

# -----------------------------------------------------------------------------
# The Gateway baseline (Davis et al. 2022, AAS 22-545, p. 2), 3σ read per axis:
# navigation 1.5 km and 0.8 cm/s, displacing the spacecraft after targeting (their
# procedure); insertion error of the same size; their Gates-type execution
# errors; four desaturations per revolution of 1 cm/s (3σ). SRP of the
# Gateway-like spacecraft of Davis et al. (2017): a 10% Cr error per trial and
# 5% area error per maneuver (1σ), with the targeter modelling nominal SRP; the
# linear analysis carries the same errors as a bias (`srp_error`). No minimum
# maneuver, which the linear analysis does not represent.
# -----------------------------------------------------------------------------

nav = InjectedNavigation(from_km(1.5 / 3), from_mm_per_s(8.0 / 3), :truth)
zero_nav = InjectedNavigation(0.0, 0.0, :truth)
exec = davis2022_execution_errors()
desat = davis2022_desaturations()
srp = davis2017_srp()
q_srp = davis2017_srp_process_noise()
z6 = zeros(6, 6)
Rpos = Matrix(Diagonal([nav.σ_r^2, nav.σ_r^2, nav.σ_r^2, 0, 0, 0]))
Rvel = Matrix(Diagonal([0, 0, 0, nav.σ_v^2, nav.σ_v^2, nav.σ_v^2]))
R = Rpos + Rvel

mc_setup(; navigation = zero_nav, insertion = zero_nav, execution = nothing, desaturation = nothing, with_srp = false) =
    MonteCarloSetup(; ref, controller = XAxisCrossing(srp = with_srp ? srp.model : nothing), navigation, insertion,
                    execution, desaturation, revs = REVS,
                    srp = with_srp ? srp.model : nothing, σ_cr = with_srp ? srp.σ_cr : 0.0,
                    σ_area = with_srp ? srp.σ_area : 0.0, area_per_maneuver = true)
lin_setup(; execution = nothing) = MonteCarloSetup(; ref, controller = XAxisCrossing(), navigation = nav,
                                                   execution, revs = REVS)

sources = [
    (name = "insertion error", key = "insertion",
     lin = (; setup = lin_setup(), nav = z6, insertion = R),
     mc = mc_setup(; insertion = nav)),
    (name = "navigation, position", key = "navpos",
     lin = (; setup = lin_setup(), nav = Rpos, insertion = z6),
     mc = mc_setup(; navigation = InjectedNavigation(nav.σ_r, 0.0, :truth))),
    (name = "navigation, velocity", key = "navvel",
     lin = (; setup = lin_setup(), nav = Rvel, insertion = z6),
     mc = mc_setup(; navigation = InjectedNavigation(0.0, nav.σ_v, :truth))),
    (name = "maneuver execution", key = "exec",
     lin = (; setup = lin_setup(; execution = exec), nav = z6, insertion = z6),
     mc = mc_setup(; execution = exec)),
    (name = "desaturations", key = "desat",
     lin = (; setup = lin_setup(), nav = z6, insertion = z6, desaturation = desat),
     mc = mc_setup(; desaturation = desat)),
    (name = "solar radiation pressure errors", key = "srp",
     lin = (; setup = lin_setup(), nav = z6, insertion = z6, srp_error = srp),
     mc = mc_setup(; with_srp = true)),
    (name = "all together", key = "all",
     lin = (; setup = lin_setup(; execution = exec), nav = R, insertion = R, desaturation = desat, srp_error = srp),
     mc = mc_setup(; navigation = nav, insertion = nav, execution = exec, desaturation = desat, with_srp = true)),
]

# -----------------------------------------------------------------------------
# (1) Budget by source, linear and Monte Carlo
# -----------------------------------------------------------------------------

budget = map(sources) do src
    kw = Base.structdiff(src.lin, NamedTuple{(:setup,)})
    lc = lincov(src.lin.setup; kw...)
    ls = lincov_samples(src.lin.setup, 20_000; kw..., rng = Xoshiro(1))
    rs = run_checkpointed("attribution_$(src.key)", "attribution $(src.key) revs=$REVS", src.mc, SEEDS)
    sm = summarize(annual(rs))
    (; src.name, lin_mean = lc.mean_annual_dv_mps, lin_p99 = quantile(ls, 0.99), trU = sum(tr, lc.U),
     mc = sm, failed = count(r -> r.failed, rs))
end
trU_all = budget[end].trU
sum_parts = sum(b.trU for b in budget[1:end-1])
# SRP as Davis et al. (2017) model it in their linear analysis, a white
# process-noise equivalent, for comparison with the bias model above
srp_white = lincov(lin_setup(); nav = z6, insertion = z6, process_noise = q_srp).mean_annual_dv_mps
# nominal SRP without errors costs something deterministic too (the reference
# orbit has no SRP); one Monte Carlo run with no errors at all measures it
srp_nominal = run_trial(mc_setup(; with_srp = true) |> s -> MonteCarloSetup(; ref, controller = s.controller,
    navigation = zero_nav, insertion = zero_nav, srp = srp.model, revs = REVS), 1).annual_dv_mps

io = IOBuffer()
println(io, """
Mean and 99th-percentile annual ΔV (m/s per year) of x-axis crossing control on
the Gateway baseline of Davis et al. (AAS 22-545), each error source alone and
all together: navigation 1.5 km and 0.8 cm/s (3σ per axis), displacing the
spacecraft after targeting; insertion error of the same size; their execution
errors; four desaturations per revolution of 1 cm/s (3σ); SRP of a Gateway-like
spacecraft (10% Cr error per trial, 5% area error per maneuver, 1σ; the
targeter models nominal SRP; the linear analysis carries the errors as a
constant and a per-revolution bias). No minimum maneuver. $REVS revolutions, maneuvers at
apolune. Linear: mean from the covariance recursion, 99th percentile from
20 000 runs of the linearized loop, desaturations through Φ(T, pT)B. Monte
Carlo: $N nonlinear trials per row, seeds 1 to $N, 95% bootstrap intervals.
"Share" is the source's part of Σₖ E|uₖ|², which adds across sources (exactly,
apart from the proportional execution terms).

| source | linear mean | Monte Carlo mean [95% CI] | Monte Carlo / linear | linear p99 | Monte Carlo p99 [95% CI] | share of Σ E|u|² | failed |
|---|---|---|---|---|---|---|---|""")
for b in budget
    share = b.name == "all together" ? @sprintf("%.1f%% (sum of the rows above)", 100 * sum_parts / trU_all) :
            @sprintf("%.1f%%", 100 * b.trU / trU_all)
    lp99 = b.lin_p99 == 0 ? "— (note)" : @sprintf("%.4f", b.lin_p99)
    @printf(io, "| %s | %.4f | %.4f [%.4f, %.4f] | %.3f | %s | %.4f [%.4f, %.4f] | %s | %d of %d |\n",
            b.name, b.lin_mean, b.mc.mean.value, b.mc.mean.lo, b.mc.mean.hi, b.mc.mean.value / b.lin_mean,
            lp99, b.mc.p99.value, b.mc.p99.lo, b.mc.p99.hi, share, b.failed, N)
end
println(io, """

Note: with execution error alone, the sampled linear loop starts with no deviation, so it
commands nothing and executes nothing, and its 99th percentile is zero. The covariance
recursion counts the fixed execution error at every scheduled burn, and the Monte Carlo
targeter commands small nonzero burns from round-off, so their means agree.""")
@printf(io, """

SRP in the linear analysis: as a bias that holds over the run, as Monte Carlo draws it, %.4f m/s per
year; as Davis et al.'s (2017) white process-noise equivalent, %.4f, %.0f times less. Monte Carlo also
includes the deterministic cost of nominal SRP, which the linear model leaves out: %.4f m/s per year
with no errors at all (one run).
""", budget[end-1].lin_mean, srp_white, budget[end-1].lin_mean / srp_white, srp_nominal)
record!("attribution_budget", "Budget of annual ΔV by error source on the Gateway baseline, linear and Monte Carlo",
        String(take!(io)); seeds = "1-$N", runtime = time() - t_start)

# -----------------------------------------------------------------------------
# (2) Sobol indices over the error levels
# -----------------------------------------------------------------------------
#
# Each level is log-uniform between the bounds below (3σ, per axis where it is a
# vector error). The ranges span the published sets: Davis et al. 2017 low
# (1 km, 1 cm/s; fixed execution 0.3 mm/s; 3% proportional), the Gateway baseline
# (1.5 km, 0.8 cm/s; 1.42 mm/s fixed, 1.5% and 1°; desaturations 1 cm/s) and the
# filter in the loop of this repository (about 0.4 km and 1 cm/s at the
# maneuver). Navigation stops at three times Davis et al.'s low level, the
# largest size at which the linear analysis was checked to within 2% in mean
# and 99th percentile; part (3) checks the corner of the box.

t2 = time()
TRIALS_RUN[] = 0
TRIALS_CACHED[] = 0
inputs = [
    (name = "navigation, position", lo = 0.3, hi = 3.0, unit = "km (3σ)"),
    (name = "navigation, velocity", lo = 3.0, hi = 30.0, unit = "mm/s (3σ)"),
    (name = "execution, fixed magnitude σ₁", lo = 0.3, hi = 3.0, unit = "mm/s (3σ)"),
    (name = "execution, proportional magnitude σ₂", lo = 0.5, hi = 5.0, unit = "% (3σ)"),
    (name = "execution, fixed pointing σ₃", lo = 0.3, hi = 3.0, unit = "mm/s (3σ)"),
    (name = "execution, proportional pointing σ₄", lo = 0.3, hi = 3.0, unit = "° (3σ)"),
    (name = "desaturation impulse", lo = 3.0, hi = 30.0, unit = "mm/s (3σ)"),
    (name = "SRP coefficient error", lo = 5.0, hi = 30.0, unit = "% (1σ)"),
]
d = length(inputs)
level(x, i) = inputs[i].lo * (inputs[i].hi / inputs[i].lo)^x       # log-uniform from the unit interval
unit_of(v, i) = log(v / inputs[i].lo) / log(inputs[i].hi / inputs[i].lo)

K = linear_gain(XAxisCrossing(), ref)
M = monodromy(ref)
Π = section_projection(ref)
b_srp = srp_error_response(srp.model, ref, REVS)
Q_desat1 = Matrix(desaturation_cov(DesaturationModel(desat.phases, 1.0), ref))
years = REVS * T * time_unit(sys) / (SECONDS_PER_DAY * 365.25)
to_mps = velocity_unit(sys) * 1000 / years

function model(x)
    v = [level(x[i], i) for i in 1:d]
    σr, σv = from_km(v[1] / 3), from_mm_per_s(v[2] / 3)
    Rx = Matrix(Diagonal([σr^2, σr^2, σr^2, σv^2, σv^2, σv^2]))
    ex = GatesModel(from_mm_per_s(v[3] / 3), v[4] / 300, from_mm_per_s(v[5] / 3), deg2rad(v[6] / 3))
    Q = Q_desat1 * from_mm_per_s(v[7] / 3)^2
    bias = (; b = b_srp, σ_constant = v[8] / 100, σ_per_rev = srp.σ_area)
    r = lincov_recursion(M, Π, K; nav = Rx, mode = :truth, insertion = Rx, Q, execution = ex, revs = REVS, bias)
    s = linear_loop_samples(M, Π, K, NP99; nav = Rx, insertion = Rx, Q, execution = ex, mode = :truth,
                            revs = REVS, rng = Xoshiro(2026), bias)
    return sum(r.expected_dv) * to_mps, quantile(s, 0.99) * to_mps
end

A, B, AB = saltelli_design(NSOBOL, d; rng = Xoshiro(20261216))
rows = vcat([A], [B], AB)
X = reduce(vcat, rows)
@info "Sobol design" rows = size(X, 1)
Y = Vector{NTuple{2,Float64}}(undef, size(X, 1))
Threads.@threads for j in axes(X, 1)
    Y[j] = model(X[j, :])
end
nA = NSOBOL
pick(k) = [y[k] for y in Y]
results = map(1:2) do k
    y = pick(k)
    fA, fB = y[1:nA], y[nA+1:2nA]
    fAB = [y[(i + 1) * nA + 1:(i + 2) * nA] for i in 1:d]
    si = sobol_indices(fA, fB, fAB; B = 1000, rng = Xoshiro(3))
    pce = pce_sobol(vcat(A, B), vcat(fA, fB); degree = 4)
    (; si, pce, y = vcat(fA, fB))
end
gateway = model([unit_of(1.5, 1), unit_of(8.0, 2), unit_of(1.42, 3), unit_of(1.5, 4), unit_of(1.42, 5),
                 unit_of(1.0, 6), unit_of(10.0, 7), unit_of(10.0, 8)])

io = IOBuffer()
println(io, """
Sobol indices of the mean and 99th-percentile annual ΔV of x-axis crossing
control over the error levels, from the linear covariance analysis (setup as in
the budget above; the SRP area error is held at 5%). Each level is
log-uniform between the bounds in the first table, which span the published
sets: Davis et al. (2017) low, the Gateway baseline of Davis et al. (2022) and
this repository's filter in the loop. **The indices depend on these ranges,
which are an assumption.** Navigation stops at three times Davis et al.'s low
level, the largest size at which the linear analysis was checked against Monte
Carlo to within 2% (row "Linear covariance analysis against Monte Carlo"); the
next table checks the upper corner. Saltelli design with $NSOBOL base rows
($(size(X, 1)) evaluations, pseudo-random); first-order Sᵢ by the estimator of Saltelli
et al. (2010), total STᵢ by Jansen's (1999), 95% bootstrap intervals (1000 replicates).
The 99th percentile at each point is from $NP99 runs of the linearized loop with
common random numbers across points. Cross-check: the same indices from a
degree-4 polynomial chaos expansion (Legendre, in the log levels) fitted to the
$(2NSOBOL) base rows.

| error level | range |
|---|---|""")
for inp in inputs
    @printf(io, "| %s | %g to %g %s |\n", inp.name, inp.lo, inp.hi, inp.unit)
end
for (k, label) in enumerate(("mean annual ΔV", "99th-percentile annual ΔV"))
    r = results[k]
    y = r.y
    @printf(io, """

**%s.** Over the box: median %.3f m/s per year, 5th to 95th percentile %.3f to %.3f; at the Gateway
baseline %.3f. Sum of first-order indices %.3f [%.3f, %.3f]. Polynomial chaos leave-one-out error
%.1e of the variance.

| error level | S₁ [95%% CI] | S_T [95%% CI] | S₁, polynomial chaos | S_T, polynomial chaos |
|---|---|---|---|---|
""", label, quantile(y, 0.5), quantile(y, 0.05), quantile(y, 0.95), gateway[k],
            r.si.sum_S1, r.si.sum_S1_lo, r.si.sum_S1_hi, r.pce.loo_error)
    for i in 1:d
        @printf(io, "| %s | %.3f [%.3f, %.3f] | %.3f [%.3f, %.3f] | %.3f | %.3f |\n", inputs[i].name,
                r.si.S1[i], r.si.S1_lo[i], r.si.S1_hi[i], r.si.ST[i], r.si.ST_lo[i], r.si.ST_hi[i],
                r.pce.S1[i], r.pce.ST[i])
    end
end
record!("attribution_sobol", "Sobol indices of annual ΔV over the error levels (linear analysis)",
        String(take!(io)); seeds = "design $(20261216), bootstrap 3, linearized runs 2026", runtime = time() - t2)

# -----------------------------------------------------------------------------
# (3) The linear analysis at the upper corner of the box, against Monte Carlo
# -----------------------------------------------------------------------------

t3 = time()
TRIALS_RUN[] = 0
TRIALS_CACHED[] = 0
hi = [inp.hi for inp in inputs]
corner_nav = InjectedNavigation(from_km(hi[1] / 3), from_mm_per_s(hi[2] / 3), :truth)
corner_exec = GatesModel(from_mm_per_s(hi[3] / 3), hi[4] / 300, from_mm_per_s(hi[5] / 3), deg2rad(hi[6] / 3))
corner_desat = DesaturationModel(desat.phases, from_mm_per_s(hi[7] / 3))
corner_mc = MonteCarloSetup(; ref, controller = XAxisCrossing(srp = srp.model), navigation = corner_nav,
                            insertion = corner_nav, execution = corner_exec, desaturation = corner_desat,
                            srp = srp.model, σ_cr = hi[8] / 100, σ_area = srp.σ_area, area_per_maneuver = true,
                            revs = REVS)
corner_lin = model(ones(d))
rs = run_checkpointed("attribution_corner", "attribution corner revs=$REVS", corner_mc, SEEDS)
sm = summarize(annual(rs))
io = IOBuffer()
@printf(io, """
Every error level at the top of its range in the Sobol study (navigation 3 km and 3 cm/s, execution
3 mm/s fixed, 5%% and 3°, desaturations 3 cm/s, all 3σ; Cr error 30%% 1σ with 5%% area error per
maneuver), otherwise as in the budget. Monte Carlo: %d nonlinear trials, seeds 1 to %d. Linear: as
in the Sobol study (the p99 from %d linearized runs).

| | linear | Monte Carlo [95%% CI] | Monte Carlo / linear | failed |
|---|---|---|---|---|
| mean annual ΔV | %.3f | %.3f [%.3f, %.3f] | %.3f | %d of %d |
| 99th percentile | %.3f | %.3f [%.3f, %.3f] | %.3f | |
""", N, N, NP99, corner_lin[1], sm.mean.value, sm.mean.lo, sm.mean.hi, sm.mean.value / corner_lin[1],
        count(r -> r.failed, rs), N, corner_lin[2], sm.p99.value, sm.p99.lo, sm.p99.hi, sm.p99.value / corner_lin[2])
record!("attribution_corner", "The linear analysis at the largest error levels of the Sobol study, against Monte Carlo",
        String(take!(io)); seeds = "1-$N", runtime = time() - t3)
@info "done" runtime = time() - t_start
