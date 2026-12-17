using LinearAlgebra, StaticArrays, Random, Statistics

@testset "maneuver placement and cadence" begin
    T = REF.period
    TABLE = OrbitTable(REF)
    h = from_days(1 / 24)
    ins = InjectedNavigation(from_km(1.5 / 3), from_mm_per_s(8 / 3), :truth)
    zero_nav = InjectedNavigation(0.0, 0.0, :truth)
    gateway(; kw...) = MonteCarloSetup(; ref = REF, controller = XAxisCrossing(), execution = davis2022_execution_errors(),
                                       desaturation = davis2022_desaturations(), threshold = from_mm_per_s(1.5),
                                       revs = 4, insertion = ins, kw...)

    @testset "maneuvers at apolune are unchanged" begin
        # Trials from before maneuver phase and cadence were added, pinned on
        # Julia 1.12 (the generic loop at phase 0 reproduces them bit for bit
        # there, run the same way). Random's normal stream may differ between
        # Julia versions, so the pins are checked only on 1.12. The filter's
        # arithmetic rounds differently with bounds checking on (as Pkg.test
        # runs), by about 1e-9 relative, so its pins hold to 1e-6.
        srp = davis2017_srp()
        davis(; kw...) = MonteCarloSetup(; ref = REF, controller = XAxisCrossing(srp = srp.model),
            navigation = davis2017_navigation(:low), execution = davis2017_execution_errors(:fixed_uniform),
            srp = srp.model, σ_cr = srp.σ_cr, σ_area = srp.σ_area, threshold = from_mm_per_s(1.5),
            desaturation = davis2022_desaturations(), revs = 5, kw...)
        pins = [
            (davis(), 1, 0.0, [5.315321701480485e-6, 1.9609084163407116e-6, 1.4412800504044179e-5,
                          1.2826541643295737e-5, 5.0708763214527594e-6], 0),
            (davis(navigation = davis2017_navigation(:low; mode = :knowledge), area_per_maneuver = false), 2, 0.0,
             [3.081770753941413e-6, 3.5449044358241887e-6, 1.6658021601617774e-5, 1.5084982219603605e-5,
              3.863821539037223e-5], 0),
            (gateway(navigation = FilterNavigation(newman_davis_tracking(T))), 1, 1e-6,
             [0.0, 4.472535059482376e-6, 3.8555417174201026e-5, 1.7628744096236543e-5], 571),
            (gateway(navigation = FilterNavigation(newman_davis_tracking(T; schedule = :continuous))), 2, 1e-6,
             [0.0, 1.3718685233540567e-5, 4.709606660767727e-6, 6.736102325000083e-6], 3182),
            (gateway(navigation = FilterNavigation(newman_davis_tracking(T; schedule = :continuous,
                                                                         perilune_gap_hours = 24))), 1, 1e-6,
             [0.0, 3.953763052477609e-5, 8.184502688836142e-6, 2.0138782497600284e-5], 2031),
        ]
        if v"1.12" <= VERSION < v"1.13"
            for (s, seed, rtol, dv, nmeas) in pins
                r = run_trial(s, seed; table = TABLE)
                @test rtol == 0 ? r.dv == dv : isapprox(r.dv, dv; rtol)
                @test r.measurements == nmeas
            end
        else
            @test_skip "phase-zero pins are for Julia 1.12"
        end
    end

    @testset "horizons and timing checks" begin
        @test perilune_horizon(0.0) == 6.5
        @test perilune_horizon(0.3) ≈ 6.2
        @test perilune_horizon(0.5) == 6.0
        @test perilune_horizon(0.65) ≈ 6.85
        c0 = xaxis_for_phase(0.0)
        @test c0.horizon == XAxisCrossing().horizon && c0.fallbacks == XAxisCrossing().fallbacks
        @test xaxis_for_phase(0.5).fallbacks == (4.0, 2.0)          # a zero horizon is dropped
        @test_throws ArgumentError perilune_horizon(1.0)
        # an apolune targeter cannot fly maneuvers elsewhere; nor can a phase past 0.9
        @test_throws ArgumentError run_trial(gateway(navigation = ins, phase = 0.3), 1; table = TABLE)
        @test_throws ArgumentError run_trial(gateway(navigation = ins, controller = NoControl(), phase = 0.95), 1; table = TABLE)
        @test_throws ArgumentError run_trial(gateway(navigation = ins, cadence = 0), 1; table = TABLE)
    end

    @testset "the orbit check from a maneuver off the plane" begin
        # From phase 0.3 the perilune crossing 6.2 periods ahead is the 13th
        # crossing, the first 0.2 of a period out.
        x = state_at(REF, 0.3T)
        xc, τ = xz_crossing(x, 6.2T; t0 = 0.3T, window = T / 4)
        c = xaxis_for_phase(0.3)
        @test τ ≈ 6.2T rtol = 1e-6
        @test same_orbit(c, REF, 0.3T, x, τ; first = 0.2T)
        # counted as if from apolune, the crossings do not match
        @test !same_orbit(c, REF, 0.3T, x, τ)
        # the targeter returns a small burn for a small deviation
        u = command(c, REF, 0.3T, x + SVector(from_km(1.0), 0, 0, 0, 0, 0))
        @test to_mm_per_s(norm(u)) < 5
    end

    @testset "maneuver epochs, cadence and desaturations" begin
        for (φ, cad) in ((0.3, 1), (0.65, 2), (0.0, 3))
            s = gateway(navigation = ins, controller = xaxis_for_phase(φ), phase = φ, cadence = cad, revs = 6)
            r = run_trial(s, 3; table = TABLE)
            @test !r.failed
            # one maneuver every `cadence` revolutions, φT after the crossing
            @test length(r.dv) == length(r.burn_times) == cld(6, cad)
            @test r.burn_times[1] == φ * T
            @test all(d -> abs(d - cad * T) < 0.01T, diff(r.burn_times))
            # four desaturations every revolution, with or without a maneuver
            @test r.desaturations == 4 * 6
        end
        # the impulse before the maneuver keeps its 0.02 of a period lead; those
        # around perilune stay where they are
        s = gateway(navigation = ins, controller = xaxis_for_phase(0.3), phase = 0.3)
        ta = 7.1T
        @test HaloKeeping._desat_epochs(s, ta, ta, ta + T) ≈ ta .+ [0.28, 0.48, 0.50, 0.52] .* T
        s = gateway(navigation = ins, controller = xaxis_for_phase(0.01), phase = 0.01)
        @test HaloKeeping._desat_epochs(s, ta, ta, ta + T) ≈ ta .+ [0.48, 0.50, 0.52, 0.99] .* T
    end

    @testset "tracking tied to the orbit, with a data cutoff" begin
        for φ in (0.3, 0.6)
            for trk in (newman_davis_tracking(T; schedule = :continuous, phase = φ, perilune_gap_hours = 24),
                        newman_davis_tracking(T; schedule = :continuous, phase = φ, cutoff_hours = 4),
                        newman_davis_tracking(T; phase = φ))
                nav = FilterNavigation(trk)
                s = gateway(navigation = nav, controller = xaxis_for_phase(φ), phase = φ)
                st = HaloKeeping._nav_start(nav, s, Xoshiro(1))
                ta = 2.05T
                tb = ta + φ * T
                HaloKeeping._nav_plan!(nav, st, s, ta, [tb, tb + T])
                τs = st.times
                @test !isempty(τs) && issorted(τs)
                @test all(τ -> ta <= τ < ta + T, τs)
                @test !any(τ -> tb - trk.cutoff <= τ < tb, τs)                 # the cutoff
                @test all(τ -> abs(τ - (ta + T / 2)) >= trk.perilune_gap, τs)   # the perilune gap
                # without the next maneuver in the plan, tracking runs past its cutoff
                HaloKeeping._nav_plan!(nav, st, s, ta, Float64[])
                @test length(st.times) >= length(τs)
            end
        end
        # the three passes: around perilune, and ending at the cutoff before the maneuver
        p = newman_davis_tracking(T; phase = 0.35).passes
        @test length(p) == 3
        @test p[1] ≈ SVector(0.35T - 32h, 0.35T - 24h)
        @test p[2][2] ≈ T / 2 - 24h && p[3][1] ≈ T / 2 + 24h
        # a pass that would run across the apolune crossing is split there
        p = newman_davis_tracking(T; phase = 0.18).passes
        @test p[1] ≈ SVector(0.0, 0.18T - 24h) && p[end] ≈ SVector(T + 0.18T - 32h, T)
        # overlapping passes are merged
        @test length(newman_davis_tracking(T; phase = 0.85).passes) == 2
        @test_throws ArgumentError newman_davis_tracking(T; phase = 1.0)
        @test_throws ArgumentError GroundTracking(; stations = [(0.0, 0.0)], σ_range_m = 1.0, σ_rate_mm_s = 0.1,
                                                  σ_bias_m = 1.0, passes = [(0.5, 0.6), (0.1, 0.2)], interval = 0.01)
    end

    @testset "filter in the loop away from apolune" begin
        φ = 0.35
        nav = FilterNavigation(newman_davis_tracking(T; schedule = :continuous, phase = φ))
        s = gateway(navigation = nav, controller = xaxis_for_phase(φ), phase = φ, revs = 3)
        r = run_trial(s, 2; table = TABLE)
        @test !r.failed && length(r.knowledge_errors) == 3
        nees = [dot(e, P \ e) for (e, P) in zip(r.knowledge_errors, r.knowledge_covariances)]
        @test all(<(30), nees)
        @test run_trial(s, 2; table = TABLE).dv == r.dv
    end

    @testset "noise-free loop away from apolune" begin
        for φ in (0.3, 0.65)
            c = xaxis_for_phase(φ)
            # on the reference, nothing to do
            s = MonteCarloSetup(; ref = REF, controller = c, navigation = zero_nav, phase = φ, revs = 4)
            r = run_trial(s, 1; table = TABLE)
            @test !r.failed
            @test to_mm_per_s(r.total_dv) < 1e-4
            @test to_km(r.max_distance) < 1e-4
            # from a 1 km, 1 cm/s insertion error the loop holds the orbit
            s = MonteCarloSetup(; ref = REF, controller = c, navigation = zero_nav, phase = φ, revs = 8,
                                insertion = InjectedNavigation(from_km(1.0), from_mm_per_s(10.0), :truth))
            r = run_trial(s, 4; table = TABLE)
            @test !r.failed
            @test to_km(r.max_distance) < 1000
            @test to_mm_per_s(r.dv[end]) < 1
        end
    end

    @testset "true anomaly" begin
        @test true_anomaly(REF, 0.0) ≈ 180 atol = 1e-6
        ν = true_anomaly(REF, T / 2)
        @test min(ν, 360 - ν) < 1e-6
        # increasing through the revolution (unwrapped at perilune)
        ts = range(0, T; length = 201)[1:end-1]
        νs = [true_anomaly(REF, t) for t in ts]
        u = [t < T / 2 && ν < 90 ? ν + 360 : (t >= T / 2 && ν > 270 ? ν - 360 : ν) for (t, ν) in zip(ts, νs)]
        u = [t >= T / 2 ? ν + 360 : ν for (t, ν) in zip(ts, u)]
        @test issorted(u)
        # most of the period is spent near apolune: a quarter period on, within 20°
        @test abs(true_anomaly(REF, 0.25T) - 180) < 20
    end

    @testset "maneuver-to-maneuver linear map" begin
        Π0 = section_projection(REF)
        m = davis2022_desaturations()
        # at apolune every revolution it is the crossing-to-crossing map
        b0 = burn_map(REF, 0.0; desaturation = m)
        @test b0.M ≈ Π0 * monodromy(REF) rtol = 1e-12
        @test b0.Q ≈ Π0 * desaturation_cov(m, REF) * Π0' rtol = 1e-10
        @test b0.G_first == I && iszero(b0.Q_first)
        # against central differences of the nonlinear flow from one maneuver,
        # through the crossing, to the next (measured 4e-8 relative; bound 1e-6)
        φ = 0.3
        b = burn_map(REF, φ; desaturation = m)
        xb = state_at(REF, φ * T)
        δ = 1e-8 * normalize(SVector(1.0, -2.0, 1.5, 3.0, -1.0, 2.0))
        next(x) = (c = xz_crossing(x, (1 - φ) * T; t0 = φ * T, window = T / 4); propagate(c[1], φ * T))
        fd = (next(xb + δ) - next(xb - δ)) / 2
        @test norm(fd - b.M * δ) < 1e-6 * norm(fd)
        # cadence: n revolutions are n one-revolution maps
        b3 = burn_map(REF, φ; cadence = 3, desaturation = m)
        @test b3.M ≈ b.M^3 rtol = 1e-10
        @test b3.Q ≈ b.M^2 * b.Q * (b.M^2)' + b.M * b.Q * b.M' + b.Q rtol = 1e-8
        # the impulse before the maneuver (0.28) reaches the first maneuver; the
        # others come after it
        Gd = stm_between(REF, 0.28T, φ * T) * B_VEL
        @test b.Q_first ≈ m.σ^2 * Gd * Gd' rtol = 1e-10
        # with process noise, both parts of the revolution count
        q = davis2017_srp_process_noise()
        bq = burn_map(REF, φ; process_noise = q)
        @test tr(bq.Q) > 0 && tr(bq.Q_first) > 0
        @test_throws ArgumentError burn_map(REF, 1.0)
        @test_throws ArgumentError burn_map(REF, 0.3; cadence = 0)
    end

    @testset "linear covariance at a phase and cadence" begin
        nav = davis2017_navigation(:low)
        exec = davis2017_execution_errors(:fixed_gaussian)
        base = (; ref = REF, navigation = nav, execution = exec, revs = 30)
        # at apolune the generic map gives the crossing-to-crossing result
        s0 = MonteCarloSetup(; base..., controller = XAxisCrossing())
        l0 = lincov(s0)
        b = burn_map(REF, 0.0)
        r = lincov_recursion(b.M, Matrix(1.0I, 6, 6), linear_gain(XAxisCrossing(), REF); nav = HaloKeeping._diag6(nav.σ_r, nav.σ_v),
                             insertion = HaloKeeping._diag6(nav.σ_r, nav.σ_v), execution = exec, revs = 30)
        @test sum(r.expected_dv) ≈ sum(l0.expected_dv) rtol = 1e-9
        # off apolune and every second revolution: sampled runs of the same
        # linear loop agree with the covariance recursion (4 standard errors)
        for (φ, cad) in ((0.3, 1), (0.7, 2))
            s = MonteCarloSetup(; base..., controller = xaxis_for_phase(φ), phase = φ, cadence = cad)
            l = lincov(s; desaturation = davis2022_desaturations())
            @test length(l.expected_dv) == cld(30, cad)
            v = lincov_samples(s, 4000; desaturation = davis2022_desaturations(), rng = Xoshiro(5))
            @test abs(mean(v) - l.mean_annual_dv_mps) < 4 * std(v) / sqrt(length(v))
        end
        # a full-covariance injection is read from the setup
        P = Diagonal(SVector(fill(nav.σ_r^2, 3)..., fill(nav.σ_v^2, 3)...))
        sc = MonteCarloSetup(; base..., navigation = InjectedCovariance(P, :truth), insertion = nav,
                             controller = xaxis_for_phase(0.3), phase = 0.3)
        sn = MonteCarloSetup(; base..., controller = xaxis_for_phase(0.3), phase = 0.3)
        @test lincov(sc).mean_annual_dv_mps ≈ lincov(sn).mean_annual_dv_mps rtol = 1e-10
        # the SRP error input is only for apolune maneuvers; targeting must match the phase
        @test_throws ArgumentError lincov(sn; srp_error = davis2017_srp())
        @test_throws ArgumentError lincov(MonteCarloSetup(; base..., controller = XAxisCrossing(), phase = 0.3))
    end
end
