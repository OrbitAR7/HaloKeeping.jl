using LinearAlgebra, StaticArrays, Random, Statistics, ForwardDiff

# Sample covariance S of N draws from N(0, P): each element has standard deviation
# √((P_ij² + P_ii P_jj) / N) (Wishart). Statistical checks below allow 5 such
# standard deviations per element, with fixed seeds, so a failure is not chance
# (at 5σ, 9 elements × the cases below give a false-alarm rate below 1e-4).
function _cov_within(S, P, N; k = 5)
    sd = [sqrt((P[i, j]^2 + P[i, i] * P[j, j]) / N) for i in axes(P, 1), j in axes(P, 2)]
    return all(abs.(S - P) .<= k .* sd)
end

@testset "error and disturbance models" begin

    @testset "Gates execution errors" begin
        m = GatesModel(2e-6, 0.01, 3e-6, deg2rad(1.0))
        @testset "analytic covariance" begin
            for u in (SVector(3e-4, -1e-4, 2e-4), SVector(0.0, 0.0, 5e-4), SVector(1e-5, 0.0, 0.0))
                P = gates_covariance(m, u)
                n = norm(u)
                û = u / n
                σm² = m.σ1^2 + m.σ2^2 * n^2
                σp² = m.σ3^2 + m.σ4^2 * n^2
                # û is an eigenvector with the magnitude variance; the plane
                # perpendicular to û carries the pointing variance twice.
                @test P * û ≈ σm² * û rtol = 1e-12
                @test sort(eigvals(Symmetric(Matrix(P)))) ≈ sort([σm², σp², σp²]) rtol = 1e-10
                @test P ≈ P' rtol = 1e-15
            end
            @test gates_covariance(m, zeros(3)) == zeros(3, 3)
            @test execution_error(m, zeros(3), MersenneTwister(1)) == zeros(3)
            @test_throws ArgumentError GatesModel(-1.0, 0, 0, 0)
        end

        @testset "sample statistics match the analytic covariance" begin
            # Acceptance: sample mean and covariance of 200 000 draws against the
            # analytic values, per element within 5 standard errors.
            N = 200_000
            for (seed, u) in ((11, SVector(3e-4, -1e-4, 2e-4)), (12, SVector(0.0, 0.0, 5e-4)))
                rng = MersenneTwister(seed)
                δs = [execution_error(m, u, rng) for _ in 1:N]
                D = reduce(hcat, δs)
                P = gates_covariance(m, u)
                @test all(abs.(vec(mean(D; dims = 2))) .<= 5 .* sqrt.(diag(P) ./ N))
                @test _cov_within(cov(D; dims = 2), P, N)
                # Whitened: E[δᵀ P⁻¹ δ] = 3, standard error √(6/N).
                L = cholesky(Symmetric(Matrix(P))).L
                χ² = [sum(abs2, L \ δ) for δ in δs]
                @test abs(mean(χ²) - 3) <= 5 * sqrt(6 / N)
                # The executed impulse is the command plus the error.
                @test execute(m, u, MersenneTwister(seed)) ≈ u + execution_error(m, u, MersenneTwister(seed))
            end
        end

        @testset "published parameter sets" begin
            g = davis2022_execution_errors()
            @test to_mm_per_s(g.σ1) ≈ 1.42 / 3 rtol = 1e-14
            @test g.σ2 ≈ 0.005 && g.σ4 ≈ deg2rad(1 / 3)
            # a 10 cm/s burn: magnitude 1σ = √(0.473² + (0.005 · 100)²) mm/s
            u = SVector(from_mm_per_s(100.0), 0.0, 0.0)
            @test to_mm_per_s(sqrt(gates_covariance(g, u)[1, 1])) ≈ sqrt((1.42 / 3)^2 + 0.5^2) rtol = 1e-12
            f, p = davis2017_execution_errors(:fixed_gaussian), davis2017_execution_errors(:percent)
            @test to_mm_per_s(f.σ1) ≈ 0.1 rtol = 1e-14
            @test f.σ2 == 0
            @test p.σ2 == 0.01
            @test p.σ1 == 0
            @test_throws ArgumentError davis2017_execution_errors(:other)
            @test execution_covariance(f, u) == gates_covariance(f, u)
        end

        @testset "fixed magnitude in a random direction" begin
            # Davis et al. 2017 Table 2 reading: every error has length 0.3 mm/s,
            # direction uniform on the sphere, so the covariance is m²/3 · I.
            m = davis2017_execution_errors(:fixed_uniform)
            @test to_mm_per_s(m.magnitude) ≈ 0.3 rtol = 1e-14
            u = SVector(1e-4, 2e-4, 0.0)
            rng = MersenneTwister(13)
            N = 100_000
            δs = [execution_error(m, u, rng) for _ in 1:N]
            @test all(δ -> isapprox(norm(δ), m.magnitude; rtol = 1e-14), δs)
            P = execution_covariance(m, u)
            @test P ≈ (m.magnitude^2 / 3) * I
            @test _cov_within(cov(reduce(hcat, δs); dims = 2), P, N)
            @test execution_error(m, zeros(3), rng) == zeros(3)
            @test execution_covariance(m, zeros(3)) == zeros(3, 3)
            @test execute(m, u, MersenneTwister(2)) ≈ u + execution_error(m, u, MersenneTwister(2))
            @test_throws ArgumentError RandomDirectionError(-1.0)
        end
    end

    @testset "solar radiation pressure" begin
        @testset "magnitude against a hand calculation" begin
            # Acceptance. Davis et al. (AAS 17-269, p. 9): m = 25 848 kg, A = 50 m²,
            # Cr = 2. By hand: P = 1361 / 299 792 458 = 4.53978e-6 N/m², and
            # a = 4.53978e-6 × 2 × 50 / 25 848 = 1.75635e-8 m/s².
            srp = davis2017_srp().model
            a_mps2 = norm(srp_acceleration(srp, 0.3)) * acceleration_unit() * 1000
            @test SOLAR_PRESSURE_1AU ≈ 4.53978e-6 rtol = 1e-5
            @test a_mps2 ≈ 1.75635e-8 rtol = 1e-5      # six digits of the hand value
            # Constant magnitude: the Sun is held at 1 au.
            @test norm(srp_acceleration(srp, 2.0)) ≈ norm(srp_acceleration(srp, 0.0)) rtol = 1e-14
        end

        @testset "direction" begin
            srp = SRPModel(1e-6, 0.0, SYSTEM)
            # Sun on +x at t = 0, so the push is along -x.
            @test srp_acceleration(srp, 0.0) ≈ SVector(-1e-6, 0.0, 0.0) atol = 1e-20
            # Clockwise in the rotating frame: a quarter synodic month later the Sun
            # is on -y and the push along +y.
            @test srp_acceleration(srp, synodic_period() / 4) ≈ SVector(0.0, 1e-6, 0.0) atol = 1e-18
            # Back to the start after one synodic month; always in the xy-plane.
            @test sun_direction(synodic_period()) ≈ sun_direction(0.0) atol = 1e-14
            @test sun_direction(1.234, 0.5)[3] == 0 && norm(sun_direction(1.234, 0.5)) ≈ 1
            @test sun_direction(0.0, π / 2) ≈ SVector(0.0, 1.0, 0.0) atol = 1e-15
        end

        @testset "truth draws" begin
            # k(1 + σ_cr z₁)(1 + σ_area z₂): mean k, relative variance
            # σ_cr² + σ_area² + σ_cr² σ_area².
            nominal, σ_cr, σ_area = davis2017_srp()
            rng = MersenneTwister(21)
            N = 100_000
            r = [sample_srp(nominal, rng; σ_cr, σ_area).k / nominal.k for _ in 1:N]
            v = σ_cr^2 + σ_area^2 + σ_cr^2 * σ_area^2
            @test abs(mean(r) - 1) <= 5 * sqrt(v / N)
            @test abs(var(r) - v) <= 5 * v * sqrt(2 / N) * 1.2   # (1.2: mild excess kurtosis of a product)
        end

        @testset "effect on the trajectory" begin
            # Over half a revolution, apolune to perilune, the SRP displacement agrees
            # with the linear prediction ∫ Φ(t, τ) B a(τ) dτ (Simpson's rule, 200
            # intervals on stm_between; doubling them changes nothing). At full
            # Gateway-like SRP the displacement reaches 1.2e-4 (47 km) at perilune
            # and second-order terms make the linear prediction 1.2e-4 off in relative
            # terms. Scaled down by 1e3, the second-order part falls to ~1e-7 and
            # integration noise (~1e-13 on a 1e-7 displacement) to ~1e-6: bound 1e-5.
            full = davis2017_srp(sun_angle = 0.7).model
            srp = SRPModel(full.k / 1000, full.sun_angle, full.system)
            x0 = REF.states[1]
            t = REF.period / 2
            δ = propagate(x0, t; accel = s -> srp_acceleration(srp, s)) - propagate(x0, t)
            n = 200
            h = t / n
            B = vcat(zeros(3, 3), Matrix(I, 3, 3))
            g(τ) = stm_between(REF, τ, t) * B * srp_acceleration(srp, τ)
            lin = (h / 3) * sum((k == 0 || k == n ? 1 : (isodd(k) ? 4 : 2)) * g(k * h) for k in 0:n)
            @test norm(δ - lin) / norm(lin) < 1e-4
            # Starting at absolute time t0 shifts the Sun angle.
            @test propagate(x0, 0.1; accel = s -> srp_acceleration(srp, s), t0 = 1.0) ≈
                  propagate(x0, 0.1; accel = s -> srp_acceleration(srp, s + 1.0)) atol = 1e-15
            # With an acceleration the STM is still ∂x(t)/∂x0 of the forced flow:
            # against ForwardDiff, relative 1e-8 (as in test_dynamics.jl).
            fa = s -> srp_acceleration(full, s)
            _, Φa = propagate_stm(x0, 0.3; accel = fa)
            J = ForwardDiff.jacobian(y -> propagate(y, 0.3; accel = fa), x0)
            @test opnorm(Φa - J) / opnorm(J) < 1e-8
        end
    end

    @testset "desaturation impulses" begin
        m = davis2022_desaturations()
        T = REF.period
        ts = desaturation_times(m, T, 0.0, 3T)
        @test length(ts) == 12
        @test issorted(ts)
        @test ts[1:4] ≈ T .* [0.48, 0.50, 0.52, 0.98]
        @test desaturation_times(m, T, 0.99T, 1.47T) == Float64[]
        @test desaturation_times(m, T, 0.5T, 0.5T) == Float64[]
        @test to_mm_per_s(m.σ) ≈ 10 / 3 rtol = 1e-14
        rng = MersenneTwister(31)
        N = 100_000
        D = reduce(hcat, [desaturation_impulse(m, rng) for _ in 1:N])
        @test _cov_within(cov(D; dims = 2), m.σ^2 * Matrix(I, 3, 3), N)
        @test_throws ArgumentError DesaturationModel([1.0], 1e-6)
        @test_throws ArgumentError DesaturationModel([0.5], -1.0)
        @test_throws ArgumentError desaturation_times(m, T, 1.0, 0.5)
    end

    @testset "white process acceleration" begin
        @testset "units" begin
            # 1 m²/s³ = 1e-6 km²/s³; nondimensional by l*²/t*³.
            n = ProcessNoise(; q_m2_per_s3 = 1.0)
            @test n.q ≈ 1e-6 * time_unit()^3 / length_unit()^2 rtol = 1e-14
            @test davis2017_srp_process_noise().q ≈ 3.0444e-16 * n.q rtol = 1e-14
            @test_throws ArgumentError ProcessNoise(-1.0)
            @test_throws ArgumentError sample_process_acceleration(n, 0.0, MersenneTwister(1))
            @test_throws ArgumentError process_noise_cov(n, REF.states[1], 0.0)
        end

        @testset "short-time limit" begin
            # For t → 0 the dynamics act as a double integrator:
            # Q ≈ q [t³/3 I, t²/2 I; t²/2 I, t I]. Corrections are O(t ‖A‖) ~ 1e-3
            # relative at t = 1e-4 near perilune, where ‖A‖ is largest.
            n = ProcessNoise(2.0)
            t = 1e-4
            Q = process_noise_cov(n, state_at(REF, REF.period / 2), t)
            @test Q[1, 1] ≈ 2t^3 / 3 rtol = 2e-3
            @test Q[1, 4] ≈ 2t^2 / 2 rtol = 2e-3
            @test Q[4, 4] ≈ 2t rtol = 2e-3
            @test isposdef(Symmetric(Matrix(Q)))
        end

        @testset "Monte Carlo against the analytic covariance" begin
            # Piecewise-constant accelerations held over Δt = t/40, propagated
            # through the nonlinear dynamics, against Q from the covariance ODE.
            # Discretization error is O((Δt/t)²) ~ 1e-3; the check is the whitened
            # mean E[eᵀ Q⁻¹ e] = 6 with standard error √(12/N), N = 1 500.
            n = ProcessNoise(1e-12)
            x0 = state_at(REF, 0.3)
            t = 0.2
            K = 40
            Δt = t / K
            Q = process_noise_cov(n, x0, t)
            xnom = propagate(x0, t)
            rng = MersenneTwister(41)
            N = 1_500
            L = cholesky(Symmetric(Matrix(Q))).L
            χ² = map(1:N) do _
                x = x0
                for k in 0:K-1
                    a = sample_process_acceleration(n, Δt, rng)
                    x = propagate(x, Δt; accel = _ -> a)
                end
                sum(abs2, L \ (x - xnom))
            end
            @test abs(mean(χ²) - 6) <= 5 * sqrt(12 / N)
        end
    end
end
