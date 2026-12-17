using LinearAlgebra, StaticArrays, Random, Statistics
import EstimationToolkit as ET

@testset "navigation" begin
    T = REF.period
    TABLE = OrbitTable(REF)
    sys = SYSTEM
    h = from_days(1 / 24)

    @testset "station geometry" begin
        st = SVector(deg2rad(35.43), deg2rad(243.11))
        r, v = station_state(st, 0.3, 0.7)
        earth = SVector(-sys.μ, 0.0, 0.0)
        @test to_km(norm(r - earth)) ≈ EARTH_RADIUS_KM rtol = 1e-12
        # velocity is the derivative of position (central difference)
        δ = 1e-6
        rp, _ = station_state(st, 0.3, 0.7 + δ)
        rm, _ = station_state(st, 0.3, 0.7 - δ)
        @test v ≈ (rp - rm) / (2δ) rtol = 1e-8
        # one turn relative to the rotating frame takes 2π / (ω⊕ t* − 1)
        ω = EARTH_ROTATION_RATE * time_unit() - 1
        @test station_state(st, 0.3, 0.7 + 2π / ω)[1] ≈ r rtol = 1e-10
        # a point straight above the station is at 90° elevation, one along the
        # local horizontal at 0°
        up = (r - earth) / norm(r - earth)
        @test rad2deg(elevation(r, r + 0.1 * up)) ≈ 90 atol = 1e-6
        side = normalize(cross(up, SVector(0.0, 0.0, 1.0)))
        @test rad2deg(elevation(r, r + 0.1 * side)) ≈ 0 atol = 1e-6
    end

    @testset "range rate is the derivative of range" begin
        st = SVector(deg2rad(-35.40), deg2rad(148.98))
        x = state_at(REF, 0.2T)
        t, δ = 0.4, 1e-5
        rate(τ) = range_and_rate(propagate(x, τ - t), station_state(st, 1.1, τ)...)
        ρp, _ = rate(t + δ)
        ρm, _ = rate(t - δ)
        _, ρ̇ = rate(t)
        @test ρ̇ ≈ (ρp - ρm) / (2δ) rtol = 1e-7
    end

    @testset "filter models" begin
        sc = HaloKeeping._scales(sys)
        d = HaloKeeping._scale_vector(sys)
        x = state_at(REF, 0.3T)
        z = vcat(x ./ d, SVector(2.0))
        # measurement Jacobian against central differences
        rs, vs = station_state(SVector(deg2rad(40.43), deg2rad(355.75)), 0.5, 1.0)
        m = HaloKeeping._RangeRateModel(rs, vs, sc.r, sc.v, sc.b, SMatrix{2,2}(1.0, 0, 0, 0.01))
        H = ET.jacobian_x(m, z)
        Hfd = reduce(hcat, [(ET.measure(m, z + 1e-3 * e) - ET.measure(m, z - 1e-3 * e)) / 2e-3
                            for e in eachcol(Matrix{Float64}(I, 7, 7))])
        @test H ≈ Hfd rtol = 1e-6
        @test ET.measure(m, z)[1] ≈ range_and_rate(x, rs, vs)[1] / sc.b + 2.0 rtol = 1e-14
        # dynamics: the Jacobian is the scaled STM, Q the scaled process-noise
        # covariance, and the cached propagation equals a fresh one
        q = davis2017_srp_process_noise()
        fm = HaloKeeping._FilterModel(sys, q.q)
        dt = 0.05T
        F = ET.jacobian_x(fm, z, nothing, dt)
        _, Φ = propagate_stm(x, dt)
        @test F[1:6, 1:6] ≈ Diagonal(1 ./ d) * Φ * Diagonal(d) rtol = 1e-10
        @test F[7, 7] == 1 && all(iszero, F[7, 1:6]) && all(iszero, F[1:6, 7])
        Q = ET.process_noise_cov(fm, z, dt)
        @test Q[1:6, 1:6] ≈ Diagonal(1 ./ d) * process_noise_cov(q, x, dt) * Diagonal(1 ./ d) rtol = 1e-8
        @test ET.propagate(fm, z, nothing, dt)[1:6] ≈ propagate(x, dt) ./ d rtol = 1e-12
        fresh = HaloKeeping._FilterModel(sys, q.q)
        @test ET.propagate(fresh, z, nothing, dt) ≈ ET.propagate(fm, z, nothing, dt) rtol = 1e-12
    end

    @testset "published tracking schedule" begin
        trk = newman_davis_tracking(T)
        @test length(trk.passes) == 3
        @test all(p -> p[2] - p[1] ≈ 8h, trk.passes)
        @test trk.passes[1][2] ≈ T / 2 - 24h          # ends 24 h before perilune
        @test trk.passes[2][1] ≈ T / 2 + 24h          # starts 24 h after perilune
        @test trk.passes[3][2] ≈ T - 24h              # data cutoff 24 h before the maneuver
        @test trk.σ_range_m == 1.0 && trk.σ_rate_mm_s == 0.1 && trk.σ_bias_m == 7.5
        @test trk.cutoff ≈ 24h
        c = newman_davis_tracking(T; schedule = :continuous)
        @test only(c.passes) ≈ SVector(0.0, T) && c.cutoff ≈ 24h
        @test_throws ArgumentError newman_davis_tracking(T; schedule = :other)
        @test_throws ArgumentError FilterNavigation(trk; filter = :other)
    end

    ins = InjectedNavigation(from_km(1.5 / 3), from_mm_per_s(8 / 3), :truth)
    base = (; ref = REF, controller = XAxisCrossing(), execution = davis2022_execution_errors(),
            desaturation = davis2022_desaturations(), threshold = from_mm_per_s(1.5), revs = 3)

    @testset "every desaturation is applied once" begin
        # Four per revolution, including the one just before each burn (phase
        # 0.98), which falls between 0.9 of a period and the apolune crossing.
        r = run_trial(MonteCarloSetup(; base..., navigation = ins), 5; table = TABLE)
        @test !r.failed && r.desaturations == 12
    end

    @testset "full-covariance injection" begin
        # An isotropic diagonal covariance draws the same errors as the
        # per-axis form, from the same stream.
        P = Diagonal(SVector(fill(ins.σ_r^2, 3)..., fill(ins.σ_v^2, 3)...))
        a = run_trial(MonteCarloSetup(; base..., navigation = ins), 6; table = TABLE)
        b = run_trial(MonteCarloSetup(; base..., navigation = InjectedCovariance(P, :truth), insertion = ins), 6; table = TABLE)
        @test b.dv ≈ a.dv rtol = 1e-10
        @test_throws ArgumentError InjectedCovariance(P, :other)
        @test_throws ArgumentError MonteCarloSetup(; base..., navigation = FilterNavigation(newman_davis_tracking(T)))
    end

    @testset "filter in the loop" begin
        for f in (:ekf, :ukf)
            nav = FilterNavigation(newman_davis_tracking(T); filter = f)
            s = MonteCarloSetup(; base..., navigation = nav, insertion = ins)
            r = run_trial(s, 7; table = TABLE)
            @test !r.failed
            @test length(r.knowledge_errors) == length(r.knowledge_covariances) == 3
            # three 8-hour passes of 10-minute samples each revolution; a few
            # samples are lost where no station has the spacecraft above 10°
            @test 0.95 * 3 * 3 * 48 <= r.measurements <= 3 * 3 * 48
            # the first knowledge error is the insertion error, with its covariance
            @test to_km(sqrt(r.knowledge_covariances[1][1, 1])) ≈ 0.5 rtol = 1e-12
            # later errors are within a generous χ²(6) bound of the filter's covariance
            nees = [dot(e, P \ e) for (e, P) in zip(r.knowledge_errors, r.knowledge_covariances)]
            @test all(<(30), nees)
            @test run_trial(s, 7; table = TABLE).dv == r.dv
        end
    end
end
