using Statistics

# Full tier only (weekly in CI, or HALOKEEPING_FULL_TESTS=true): a reduced version
# of scripts/literature_comparison.jl, 60 trials per configuration. Checks what
# must hold whichever reading of Davis et al.'s "3σ" is adopted. The
# factor-of-two comparison itself is reported by the script with 1000 trials.
@testset "literature comparison, reduced (full tier)" begin
    srp = davis2017_srp()
    table = OrbitTable(REF)
    seeds = collect(1:60)
    annual(level, reading) = begin
        s = MonteCarloSetup(; ref = REF, controller = XAxisCrossing(srp = srp.model),
            navigation = davis2017_navigation(level; reading),
            execution = davis2017_execution_errors(:fixed_uniform),
            srp = srp.model, σ_cr = srp.σ_cr, σ_area = srp.σ_area,
            threshold = from_mm_per_s(1.5), revs = 50)
        rs = run_monte_carlo(s, seeds; table)
        @test count(r -> r.failed, rs) == 0          # the paper reports no failures at these levels
        [r.annual_dv_mps for r in rs]
    end
    lp, mp = annual(:low, :per_axis), annual(:medium, :per_axis)
    lm, mm = annual(:low, :magnitude), annual(:medium, :magnitude)
    # Trend: more navigation error costs more (paper: 0.19 → 1.88 m/s).
    @test mean(mp) > 5 * mean(lp)
    @test mean(mm) > 5 * mean(lm)
    # At low navigation error the cost is set by the navigation error, so it
    # scales with its size: the per-axis reading is √3 larger than the vector
    # reading and costs √3 more, to within 5% (1000-trial run: 1.75).
    @test mean(lp) / mean(lm) ≈ sqrt(3) rtol = 0.05
    # At medium error the scaling is steeper than linear (1000-trial run: 1.9):
    # the orbit wanders farther and the response is no longer linear.
    @test mean(mp) / mean(mm) > sqrt(3)
end
