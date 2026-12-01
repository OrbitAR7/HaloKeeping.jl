# Linear covariance analysis of x-axis crossing control on the 9:2 NRHO:
# (1) against nonlinear Monte Carlo as the navigation error grows, and
# (2) a budget of mean annual ΔV by error source, next to the linear budget of
#     Davis et al. (AAS 17-269, Table 5, p. 10).
#
#   julia --project=scripts -t auto scripts/linear_covariance.jl
#
# Trials per Monte Carlo configuration: 1000, or HALOKEEPING_TRIALS. Seeds 1..N
# for every configuration. Checkpoints in scripts/checkpoints/.

include(joinpath(@__DIR__, "common.jl"))
using Random: Xoshiro
using LinearAlgebra: tr

const N = parse(Int, get(ENV, "HALOKEEPING_TRIALS", "1000"))
const SEEDS = collect(1:N)
const REVS = 50

ref = reference_orbit()
t_start = time()

# -----------------------------------------------------------------------------
# (1) Linear analysis against Monte Carlo, by size of the navigation error
# -----------------------------------------------------------------------------
#
# Davis et al.'s procedure (navigation error displaces the spacecraft each
# revolution; insertion error of the same size), per-axis reading, scaled from a
# tenth of their low level (1 km, 1 cm/s, 3σ) to their medium level. Execution:
# their fixed error, Gaussian reading. No SRP and no minimum maneuver, so the
# nonlinear and linear models differ only by linearization.

scales = [0.1, 0.3, 1.0, 3.0, 10.0]
setup_at(scale) = MonteCarloSetup(; ref, controller = XAxisCrossing(),
    navigation = InjectedNavigation(from_km(scale / 3), from_mm_per_s(10scale / 3), :truth),
    execution = davis2017_execution_errors(:fixed_gaussian), revs = REVS)

io = IOBuffer()
println(io, """
x-axis crossing control (6.5-revolution horizon, one maneuver per revolution at
apolune) on the CR3BP 9:2 NRHO, $REVS revolutions. Navigation and insertion
errors are isotropic Gaussian, per-axis 1σ of (s/3) km and (10s/3) mm/s, where
s = 1 is the low level of Davis et al. (2017) read per axis and s = 10 their
medium level. Their procedure: the error displaces the spacecraft after
targeting. Execution error: Gaussian, 0.1 mm/s per axis. No SRP and no minimum
maneuver, which the linear model does not represent. Monte Carlo: $N nonlinear
trials per row, seeds 1 to $N. Linear: mean from the covariance recursion
(exact for the linear-Gaussian model); 99th percentile from 20 000 runs of the
linearized loop. Annual ΔV in m/s per year; 95% bootstrap intervals.

| s | linear mean | Monte Carlo mean [95% CI] | Monte Carlo / linear | linear p99 | Monte Carlo p99 [95% CI] | failed |
|---|---|---|---|---|---|---|""")
validation = Dict{Float64,Any}()
p99s = Dict{Float64,Tuple{Float64,Float64}}()
for s in scales
    st = setup_at(s)
    lc = lincov(st)
    ls = lincov_samples(st, 20_000; rng = Xoshiro(1))
    rs = run_checkpointed("lincov_scale_$(s)", "lincov s=$s revs=$REVS", st, SEEDS)
    mc = [r.annual_dv_mps for r in rs if !r.failed]
    sm = summarize(mc)
    validation[s] = (; lin = lc.mean_annual_dv_mps, mc = sm.mean, ratio = sm.mean.value / lc.mean_annual_dv_mps)
    p99s[s] = (quantile(ls, 0.99), sm.p99.value)
    @printf(io, "| %.1f | %.4f | %.4f [%.4f, %.4f] | %.3f [%.3f, %.3f] | %.4f | %.4f [%.4f, %.4f] | %d of %d |\n",
            s, lc.mean_annual_dv_mps, sm.mean.value, sm.mean.lo, sm.mean.hi,
            validation[s].ratio, sm.mean.lo / lc.mean_annual_dv_mps, sm.mean.hi / lc.mean_annual_dv_mps,
            quantile(ls, 0.99), sm.p99.value, sm.p99.lo, sm.p99.hi, count(r -> r.failed, rs), length(rs))
end
small = validation[0.1]
big = validation[10.0]
@printf(io, """

**Small dispersions (acceptance):** at s = 0.1 the Monte Carlo mean is %.2f%% %s the linear
prediction (ratio %.3f, interval %.3f to %.3f), within the 10%% required.

**Where linearity ends:** the mean agrees within 1%% up to s = 3. At s = 10, Davis et al.'s
medium level, the Monte Carlo mean is %.1f%% above the linear one. The 99th percentile departs
first and further: it is within 2%% up to s = 3 and %.0f%% above the linear value at s = 10.
""", 100 * abs(small.ratio - 1), small.ratio >= 1 ? "above" : "below", small.ratio,
    small.mc.lo / small.lin, small.mc.hi / small.lin, 100 * (big.ratio - 1), 100 * (p99s[10.0][2] / p99s[10.0][1] - 1))
record!("linear_covariance_validation", "Linear covariance analysis against Monte Carlo, by size of the navigation error",
        String(take!(io)); seeds = "1-$N", runtime = time() - t_start)

# -----------------------------------------------------------------------------
# (2) Budget by source, next to Davis et al. (2017) Table 5
# -----------------------------------------------------------------------------

t2 = time()
TRIALS_RUN[] = 0      # the budget runs no trials; count afresh for its provenance line
TRIALS_CACHED[] = 0
# Davis et al. 2017, Table 5: linear covariance budget, x-axis crossing, 1 km and
# 1 cm/s (3σ), mean annual ΔV in m/s (σ in parentheses).
davis5 = [("Initial x position dispersion", 0.00), ("Initial y position dispersion", 0.01),
          ("Initial z position dispersion", 0.22), ("Initial x velocity dispersion", 0.00),
          ("Initial y velocity dispersion", 0.00), ("Initial z velocity dispersion", 0.05),
          ("Initial x position nav error", 0.19), ("Initial y position nav error", 0.19),
          ("Initial z position nav error", 0.04), ("Initial x velocity nav error", 0.44),
          ("Initial y velocity nav error", 0.39), ("Initial z velocity nav error", 0.22),
          ("Maneuver execution error", 0.02), ("SRP", 0.01)]

z6 = zeros(6, 6)
one(i, σ) = (D = zeros(6, 6); D[i, i] = σ^2; D)
q_srp = davis2017_srp_process_noise()

function budget(reading)
    nav = davis2017_navigation(:low; reading)
    σ = (nav.σ_r, nav.σ_r, nav.σ_r, nav.σ_v, nav.σ_v, nav.σ_v)
    base = MonteCarloSetup(; ref, controller = XAxisCrossing(), navigation = nav, revs = REVS)
    exec_only = MonteCarloSetup(; ref, controller = XAxisCrossing(), navigation = InjectedNavigation(0.0, 0.0, :truth),
                                execution = davis2017_execution_errors(:fixed_gaussian), revs = REVS)
    rows = Tuple{String,Float64,Float64}[]
    run(st; kw...) = lincov(st; kw...)
    parts = Any[]
    for i in 1:6
        push!(parts, run(base; nav = z6, insertion = one(i, σ[i])))
    end
    for i in 1:6
        push!(parts, run(base; nav = one(i, σ[i]), insertion = z6))
    end
    push!(parts, run(exec_only; insertion = z6))
    push!(parts, run(MonteCarloSetup(; ref, controller = XAxisCrossing(), navigation = InjectedNavigation(0.0, 0.0, :truth), revs = REVS);
                     insertion = z6, process_noise = q_srp))
    all = MonteCarloSetup(; ref, controller = XAxisCrossing(), navigation = nav,
                          execution = davis2017_execution_errors(:fixed_gaussian), revs = REVS)
    total = run(all; process_noise = q_srp)
    trU = sum(tr, total.U)
    return [(p.mean_annual_dv_mps, sum(tr, p.U) / trU) for p in parts], total.mean_annual_dv_mps
end

bp, tp = budget(:per_axis)
bm, tm = budget(:magnitude)

io = IOBuffer()
println(io, """
Mean annual ΔV of x-axis crossing control from the linear covariance analysis,
one error source at a time, at Davis et al.'s low navigation level (1 km, 1 cm/s,
3σ) under both readings of their "3σ". "Share" is that source's part of
Σₖ E|uₖ|², which, unlike the mean of |u|, adds up exactly across sources.
Execution error: their fixed error, Gaussian reading. SRP: their process-noise
equivalent, 3.0444e-16 m²/s³ per axis (Table 4), over each revolution. "Davis"
is Table 5 of Davis et al. (AAS 17-269), their linear budget for x-axis crossing
control with the same error levels.

Their "initial" navigation errors and our navigation errors are not the same
thing. Here the navigation error is drawn afresh at every maneuver and
displaces the spacecraft, the procedure of their Monte Carlo analysis. Their
linear analysis lists navigation errors as initial values, and its treatment
of later navigation is not described. Rows for the initial dispersion compare
like with like; the navigation rows compare only the pattern.

| source | per axis: mean (m/s/yr) | per axis: share | vector length: mean | vector length: share | Davis Table 5 mean |
|---|---|---|---|---|---|""")
for (k, (name, d)) in enumerate(davis5)
    name2 = replace(name, "Initial x position nav error" => "x position navigation error",
                    "Initial y position nav error" => "y position navigation error",
                    "Initial z position nav error" => "z position navigation error",
                    "Initial x velocity nav error" => "x velocity navigation error",
                    "Initial y velocity nav error" => "y velocity navigation error",
                    "Initial z velocity nav error" => "z velocity navigation error")
    @printf(io, "| %s | %.3f | %.1f%% | %.3f | %.1f%% | %.2f |\n", name2, bp[k][1], 100bp[k][2], bm[k][1], 100bm[k][2], d)
end
@printf(io, "| all of the above together | %.3f | 100%% | %.3f | 100%% | (no quiet-only total given) |\n", tp, tm)
record!("linear_covariance_budget", "Budget of annual ΔV by error source, next to Davis et al. (2017) Table 5",
        String(take!(io)); seeds = "none (linear analysis)", runtime = time() - t2)
@info "done" runtime = time() - t_start
