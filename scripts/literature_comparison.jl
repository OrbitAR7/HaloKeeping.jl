# Comparison with Davis et al. (AAS 17-269, 2017), Table 7, p. 11: annual
# stationkeeping ΔV of x-axis crossing control on the 9:2 NRHO (rp = 3233 km row),
# quiet spacecraft, low and medium navigation error.
#
#   julia --project=scripts -t auto scripts/literature_comparison.jl
#
# Trials per configuration: 1000, or HALOKEEPING_TRIALS. Checkpoints in
# scripts/checkpoints/. Every configuration uses the same seeds 1..N (common
# random numbers), so differences between configurations are not seed noise.
#
# Two statements in the paper can be read two ways, and both readings are run:
# - the navigation 3σ (per axis, chosen first; or the length of the error vector,
#   added after the first reading gave about twice the paper's cost);
# - the fixed execution error (Table 2: fixed magnitude in a random direction;
#   the linear covariance text: a 3σ Gaussian).
# The paper's own procedure displaces the spacecraft by the navigation error
# ("truth" mode); a knowledge-error run is added for comparison.

include(joinpath(@__DIR__, "common.jl"))

const N = parse(Int, get(ENV, "HALOKEEPING_TRIALS", "1000"))
const SEEDS = collect(1:N)

# Davis et al. 2017, Table 7, rp = 3233 km, quiet spacecraft, 500 trials, 50 revs:
# annual ΔV in m/s (max, min, mean, σ).
const DAVIS = Dict(:low => (max = 0.27, min = 0.12, mean = 0.19, σ = 0.05),
                   :medium => (max = 2.45, min = 1.41, mean = 1.88, σ = 0.45))

ref = reference_orbit()
srp = davis2017_srp()

function setup_for(level, nav_reading, exec, mode)
    MonteCarloSetup(; ref, controller = XAxisCrossing(srp = srp.model),
        navigation = davis2017_navigation(level; reading = nav_reading, mode),
        execution = davis2017_execution_errors(exec),
        srp = srp.model, σ_cr = srp.σ_cr, σ_area = srp.σ_area, area_per_maneuver = true,
        threshold = from_mm_per_s(1.5), revs = 50)
end

configs = NamedTuple[]
for level in (:low, :medium), nav_reading in (:per_axis, :magnitude), exec in (:fixed_uniform, :fixed_gaussian)
    push!(configs, (; level, nav_reading, exec, mode = :truth))
end
for level in (:low, :medium)
    push!(configs, (; level, nav_reading = :per_axis, exec = :fixed_uniform, mode = :knowledge))
end

label(c) = "$(c.level)-$(c.nav_reading)-$(c.exec)-$(c.mode)"

t_start = time()
results = Dict{Any,Any}()
for c in configs
    s = setup_for(c.level, c.nav_reading, c.exec, c.mode)
    rs = run_checkpointed("literature_" * label(c), label(c) * " revs=50 thr=1.5mm/s", s, SEEDS)
    results[c] = rs
end
runtime = time() - t_start

fmt(e) = @sprintf("%.3f [%.3f, %.3f]", e.value, e.lo, e.hi)
navtext(r) = r === :per_axis ? "3σ per axis" : "3σ of the vector length"
exectext(e) = e === :fixed_uniform ? "0.3 mm/s, random direction" : "Gaussian, 0.1 mm/s per axis"

io = IOBuffer()
println(io, """
Annual stationkeeping ΔV of x-axis crossing control (horizon 6.5 revolutions,
fallbacks 4.5, 2.5, 0.5; one maneuver per revolution at apolune; 0.15 cm/s
minimum maneuver) on the CR3BP 9:2 NRHO, 50 revolutions, $N trials per row with
seeds 1 to $N. Truth: CR3BP plus cannonball SRP (25 848 kg, 50 m², Cr 2; Cr error
10% per trial, area error 5% per maneuver, 1σ). The targeter models nominal SRP.
Values in m/s per year; intervals are 95% percentile bootstrap (2000 replicates).
Failed trials are counted, and left out of the statistics. The targeter accepts
a converged burn only if the orbit it predicts stays like the reference up to
the target, and otherwise falls back to a shorter horizon (see `XAxisCrossing`).
Without such a check, about 1% of medium-error trials under the per-axis reading
accepted a spurious 6 to 40 m/s solution and left the orbit. How often each
horizon is used is tabulated in the row "x-axis crossing at Davis et al.'s high
navigation level".
"Davis" is Table 7 of Davis et al. (AAS 17-269), rp = 3233 km, 500 trials.
""")
println(io, "| navigation | reading of navigation 3σ | fixed execution error | navigation mode | failed | mean [95% CI] | median | σ | p99 [95% CI] | Davis mean (σ) | ratio of means |")
println(io, "|---|---|---|---|---|---|---|---|---|---|---|")
ratios = Dict{Any,Float64}()
for c in configs
    rs = results[c]
    ok = [r.annual_dv_mps for r in rs if !r.failed]
    nf = count(r -> r.failed, rs)
    st = summarize(ok)
    d = DAVIS[c.level]
    ratio = st.mean.value / d.mean
    ratios[c] = ratio
    lvl = c.level === :low ? "low (1 km, 1 cm/s)" : "medium (10 km, 10 cm/s)"
    @printf(io, "| %s | %s | %s | %s | %d of %d | %s | %.3f | %.3f | %s | %.2f (%.2f) | %.2f |\n",
            lvl, navtext(c.nav_reading), exectext(c.exec), c.mode === :truth ? "truth displaced (paper)" : "knowledge only",
            nf, length(rs), fmt(st.mean), st.median, st.std, fmt(st.p99), d.mean, d.σ, ratio)
end

println(io, """

**Agreement within a factor of two** (the acceptance criterion: ratio of means between 0.5 and 2;
the interval is the bootstrap interval of our mean divided by the paper's mean):
""")
ratio_ci = Dict{Any,Tuple{Float64,Float64}}()
for c in configs
    c.mode === :truth || continue
    st = summarize([r.annual_dv_mps for r in results[c] if !r.failed])
    d = DAVIS[c.level].mean
    ratio_ci[c] = (st.mean.lo / d, st.mean.hi / d)
    @printf(io, "- %s, %s, %s: ratio %.2f [%.2f, %.2f], %s\n", c.level, navtext(c.nav_reading), exectext(c.exec),
            ratios[c], ratio_ci[c]..., ratio_ci[c][2] <= 2 && ratio_ci[c][1] >= 0.5 ? "within" :
            0.5 <= ratios[c] <= 2 ? "within, interval reaches the limit" : "outside")
end
key(level, nr) = (; level, nav_reading = nr, exec = :fixed_uniform, mode = :truth)
@printf(io, """

**Verdict.** Within a factor of two under either reading of the paper's navigation "3σ". Under
the vector-length reading the agreement is within about 10%% (ratios %.2f and %.2f). That reading
was added after the per-axis results had been seen. Under the per-axis reading, which was chosen
first, the low-error case is at %.2f and the medium-error case is at the limit, %.2f (interval
%.2f to %.2f). Neither reading is taken as the verdict on its own; both are reported.
""", ratios[key(:low, :magnitude)], ratios[key(:medium, :magnitude)], ratios[key(:low, :per_axis)],
    ratios[key(:medium, :per_axis)], ratio_ci[key(:medium, :per_axis)]...)
println(io, "\n**Trend with navigation error** (medium over low, paper: 1.88/0.19 = 9.9):\n")
for nr in (:per_axis, :magnitude), ex in (:fixed_uniform, :fixed_gaussian)
    lo = mean(r.annual_dv_mps for r in results[(; level = :low, nav_reading = nr, exec = ex, mode = :truth)] if !r.failed)
    me = mean(r.annual_dv_mps for r in results[(; level = :medium, nav_reading = nr, exec = ex, mode = :truth)] if !r.failed)
    @printf(io, "- %s, %s: %.1f\n", navtext(nr), exectext(ex), me / lo)
end

println(io, """

**Assumptions, side by side.**

| | Davis et al. 2017 | here |
|---|---|---|
| truth dynamics | Sun, Earth, Moon, Jupiter (DE430), lunar gravity GRGM660PRIM 8×8, SRP | Earth-Moon CR3BP plus cannonball SRP |
| reference orbit | ephemeris NRHO labelled rp = 3233 km, epoch 9 Jan 2020 | CR3BP 9:2 NRHO, rp = 3249.3 km |
| targeting | single shooting, nominal force model | same scheme, CR3BP plus nominal SRP |
| target | vx = vx,ref at perilune 6.5 revolutions ahead; fallbacks 4.5, 2.5, 0.5 | same |
| navigation error | 3σ 1 km, 1 cm/s or 10 km, 10 cm/s, applied to the spacecraft state after targeting | same values, two readings of "3σ"; same procedure, and a knowledge-error variant |
| insertion error | same size as navigation, at apolune | same |
| execution error | fixed 0.03 cm/s random direction, or 1% of magnitude; which one Table 7 uses is not stated | fixed only, two readings |
| SRP | 25 848 kg, 50 m², Cr 2; 5% area, 10% Cr (1σ) | same; Sun in the Earth-Moon plane at 1 au, initial angle 0 |
| minimum maneuver | 0.15 cm/s | same |
| trials, length | 500, 50 revolutions | $N, 50 revolutions |
| ΔV counted | total stationkeeping ΔV per trial, normalized by propagation time | commanded ΔV, normalized by time flown |
""")

record!("literature_comparison", "Comparison with Davis et al. (2017): x-axis crossing control, quiet spacecraft",
        String(take!(io)); seeds = "1-$N", runtime)
@info "done" runtime
