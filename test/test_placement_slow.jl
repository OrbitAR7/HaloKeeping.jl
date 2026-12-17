using Statistics

# Full tier only: the maneuver-to-maneuver linear map against the nonlinear
# closed loop away from apolune, at a small dispersion where the loop is close to
# linear. scripts/placement.jl makes the same comparison with 1000 trials.
@testset "placement, linear map against Monte Carlo (full tier)" begin
    table = OrbitTable(REF)
    for (φ, cad) in ((0.3, 1), (0.7, 2))
        s = MonteCarloSetup(; ref = REF, controller = xaxis_for_phase(φ), navigation = davis2017_navigation(:low),
                            execution = davis2017_execution_errors(:fixed_gaussian), phase = φ, cadence = cad, revs = 30)
        rs = run_monte_carlo(s, collect(1:200); table)
        @test count(r -> r.failed, rs) == 0
        v = [r.annual_dv_mps for r in rs]
        l = lincov(s).mean_annual_dv_mps
        @test abs(mean(v) - l) < 4 * std(v) / sqrt(length(v))
    end
end
