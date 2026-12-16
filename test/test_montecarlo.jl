using LinearAlgebra, StaticArrays, Random, Statistics

@testset "Monte Carlo harness" begin
    T = REF.period
    TABLE = OrbitTable(REF)
    srp = davis2017_srp()
    davis_setup(; kw...) = MonteCarloSetup(; ref = REF, controller = XAxisCrossing(srp = srp.model),
        navigation = davis2017_navigation(:low), execution = davis2017_execution_errors(:fixed_uniform),
        srp = srp.model, σ_cr = srp.σ_cr, σ_area = srp.σ_area, threshold = from_mm_per_s(1.5),
        revs = 4, kw...)

    @testset "published error sets" begin
        n = davis2017_navigation(:medium)
        @test to_km(n.σ_r) ≈ 10 / 3 rtol = 1e-14
        @test to_mm_per_s(n.σ_v) ≈ 100 / 3 rtol = 1e-14
        @test n.mode === :truth
        m = davis2017_navigation(:medium; reading = :magnitude, mode = :knowledge)
        @test to_km(m.σ_r) ≈ 10 / (3 * sqrt(3)) rtol = 1e-14
        @test m.mode === :knowledge
        @test to_km(davis2017_navigation(:high).σ_r) ≈ 100 / 3 rtol = 1e-14
        @test_throws ArgumentError davis2017_navigation(:other)
        @test_throws ArgumentError davis2017_navigation(:low; reading = :other)
        @test_throws ArgumentError InjectedNavigation(1.0, 1.0, :other)
        @test_throws ArgumentError InjectedNavigation(-1.0, 1.0, :truth)
    end

    @testset "trials are reproducible and independent of threading" begin
        s = davis_setup()
        a = run_trial(s, 7; table = TABLE)
        b = run_trial(s, 7; table = TABLE)
        @test a.dv == b.dv && a.annual_dv_mps == b.annual_dv_mps
        rs = run_monte_carlo(s, [7, 8, 9]; table = TABLE)
        @test rs[1].dv == a.dv
        @test rs[3].dv == run_trial(s, 9; table = TABLE).dv
        @test !a.failed && a.reason === :none && a.revs_completed == 4
        # Commands below the 0.15 cm/s threshold are skipped, the rest kept.
        @test all(d -> d == 0 || d >= from_mm_per_s(1.5), a.dv)
        # Annualized by the time flown (four revolutions of about T each).
        years = 4T * time_unit() / (86400 * 365.25)
        @test a.annual_dv_mps ≈ a.total_dv * velocity_unit() * 1000 / years rtol = 1e-3
    end

    @testset "no errors, no ΔV" begin
        # No navigation, execution or SRP error and no insertion dispersion: the
        # loop flies the reference and costs nothing (bound as in the noise-free
        # controller tests).
        zero_nav = InjectedNavigation(0.0, 0.0, :truth)
        s = MonteCarloSetup(; ref = REF, controller = XAxisCrossing(), navigation = zero_nav, revs = 4)
        r = run_trial(s, 1; table = TABLE)
        @test to_mm_per_s(r.total_dv) < 1e-5
        @test to_km(r.max_distance) < 1e-5
    end

    @testset "knowledge error does not move the spacecraft" begin
        # Without control the only effect of a knowledge error is on what the
        # controller sees, so the trajectory equals the error-free one; the same
        # error applied to the truth (Davis et al.'s procedure) moves it.
        base = (; ref = REF, controller = NoControl(), insertion = InjectedNavigation(0.0, 0.0, :truth), revs = 3)
        r0 = run_trial(MonteCarloSetup(; base..., navigation = InjectedNavigation(0.0, 0.0, :truth)), 3; table = TABLE)
        rk = run_trial(MonteCarloSetup(; base..., navigation = davis2017_navigation(:medium; mode = :knowledge)), 3; table = TABLE)
        rt = run_trial(MonteCarloSetup(; base..., navigation = davis2017_navigation(:medium)), 3; table = TABLE)
        @test rk.max_distance == r0.max_distance
        @test to_km(rt.max_distance) > 1
    end

    @testset "failures are recorded, not thrown" begin
        # A corrector that cannot converge marks the trial as a targeting failure.
        s = davis_setup(controller = XAxisCrossing(maxiter = 1, srp = srp.model))
        r = run_trial(s, 4; table = TABLE)
        @test r.failed && r.reason === :targeting && r.revs_completed == 0
        @test isnan(r.annual_dv_mps)
        # Without control and with a large dispersion the spacecraft leaves.
        s = MonteCarloSetup(; ref = REF, controller = NoControl(), navigation = davis2017_navigation(:high),
                            revs = 30, escape_distance = from_km(20_000.0))
        r = run_trial(s, 5; table = TABLE)
        @test r.failed && r.reason === :escaped
    end

    @testset "desaturations are timed from each maneuver" begin
        # The epochs follow the maneuver, not the reference's clock: a revolution
        # that began 0.3 of a period late has its impulses 0.3 of a period late.
        m = davis2022_desaturations()
        s = MonteCarloSetup(; ref = REF, controller = XAxisCrossing(), navigation = InjectedNavigation(0.0, 0.0, :truth),
                            desaturation = m, revs = 1)
        tm = 7.3T
        @test HaloKeeping._desat_epochs(s, tm, tm, tm + T) ≈ tm .+ m.phases .* T
        @test HaloKeeping._desat_epochs(s, tm, tm, tm + T / 2) ≈ [tm + 0.48T]
        @test isempty(HaloKeeping._desat_epochs(MonteCarloSetup(; ref = REF, controller = XAxisCrossing(),
                      navigation = InjectedNavigation(0.0, 0.0, :truth), revs = 1), tm, tm, tm + T))
    end

    @testset "desaturations, per-trial area and knowledge mode run" begin
        s = davis_setup(desaturation = davis2022_desaturations(), area_per_maneuver = false,
                        navigation = davis2017_navigation(:low; mode = :knowledge))
        a = run_trial(s, 11; table = TABLE)
        @test !a.failed
        @test a.dv == run_trial(s, 11; table = TABLE).dv
        # Davis et al.'s procedure with perfect execution also runs.
        @test !run_trial(davis_setup(execution = nothing), 12; table = TABLE).failed
    end

    @testset "summary statistics" begin
        # Bootstrap intervals for the mean and the 99th percentile of a known
        # distribution cover the true values (fixed seed; 95% intervals).
        v = randn(Xoshiro(3), 1000) .+ 2.0
        st = summarize(v; B = 500)
        @test st.n == 1000
        @test 2.0 in st.mean
        @test 2.0 + 2.3263478740408408 in st.p99      # z_0.99 of the standard normal
        @test st.mean.value ≈ mean(v)
        @test st.median ≈ median(v) && st.std ≈ std(v)
        @test st.min == minimum(v) && st.max == maximum(v)
        @test_throws ArgumentError summarize([1.0])
    end

    @testset "phase-free linear-quadratic control" begin
        lq = LinearQuadratic(REF, 0.0; σ_r = from_km(10.0), σ_v = from_mm_per_s(10.0),
                             σ_u = from_mm_per_s(10.0), phase_free = true)
        x = state_at(REF, 0.01T) + SVector(from_km(1.0), 0, 0, 0, 0, 0)
        τ = nearest_epoch(REF, x, 0.0)
        @test command(lq, REF, 0.0, x) ≈ -(lq.gain * (x - state_at(REF, τ))) rtol = 1e-9
        # The nearest epoch is found even half a period from the guess.
        @test nearest_epoch(REF, state_at(REF, 0.45T), 0.0) ≈ 0.45T atol = 1e-9
        # From the noise-free 1 km / 10 mm/s start it returns to the orbit for
        # 22.15 mm/s (regression value), against 26.18 mm/s for the
        # phase-holding gain: with these weights most of the cost is in removing
        # the whole deviation quickly, not in holding phase.
        δ = DEVIATION
        r = simulate_noise_free(REF, lq, δ; table = TABLE)
        @info "phase-free linear-quadratic, noise-free return" total_mm_s = to_mm_per_s(sum(norm, r.dv)) final_distance_km = to_km(r.distance[end])
        @test to_km(maximum(r.distance)) < 10
        @test to_km(r.distance[end]) < 1
        @test to_mm_per_s(sum(norm, r.dv)) ≈ 22.15 rtol = 1e-3
    end
end
