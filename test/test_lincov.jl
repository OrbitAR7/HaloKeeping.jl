using LinearAlgebra, StaticArrays, Random, Statistics

@testset "linear covariance analysis" begin
    T = REF.period
    TABLE = OrbitTable(REF)

    @testset "expected length of a Gaussian impulse" begin
        # Isotropic: |u|/σ is chi-distributed with 3 degrees of freedom, mean
        # 2√(2/π). One-dimensional: E|z|√λ = √λ √(2/π). The quadrature is good to
        # about 1e-10 relative; bounds 1e-9.
        @test expected_norm(Matrix(4.0I, 3, 3)) ≈ 2 * 2 * sqrt(2 / π) rtol = 1e-9
        @test expected_norm(Diagonal([9.0, 0.0, 0.0])) ≈ 3 * sqrt(2 / π) rtol = 1e-9
        @test expected_norm(zeros(3, 3)) == 0
        # Strongly anisotropic, rotated: against 10⁶ samples (4 standard errors).
        Rot = qr(randn(Xoshiro(1), 3, 3)).Q
        Σ = Rot * Diagonal([1.0, 1e-4, 1e-8]) * Rot'
        L = SMatrix{3,3}(cholesky(Symmetric(Σ + 1e-20I)).L)
        rng = Xoshiro(3)
        s = [norm(L * SVector(randn(rng), randn(rng), randn(rng))) for _ in 1:1_000_000]
        @test abs(expected_norm(Σ) - mean(s)) < 4 * std(s) / sqrt(length(s))
    end

    @testset "crossing-plane projection and linear gains" begin
        Π = section_projection(REF)
        f = HaloKeeping.cr3bp_eom(state_at(REF, 0.0), SYSTEM.μ)
        @test norm(Π * f) < 1e-15 * norm(f)
        @test Π * Π ≈ Π rtol = 1e-14
        @test norm(Π[2, :]) < 1e-15                     # the y-deviation is removed
        x0 = state_at(REF, 0.0)
        δ = 1e-7 * normalize(SVector(0.3, -0.5, 0.2, 0.6, 0.1, -0.4))
        lqf = LinearQuadratic(REF, 0.0; σ_r = from_km(10.0), σ_v = from_mm_per_s(10.0),
                              σ_u = from_mm_per_s(10.0), phase_free = true)
        for c in (XAxisCrossing(), FloquetMode(), lqf)
            K = linear_gain(c, REF)
            # No response to drift along the orbit.
            @test norm(K * f) < 1e-9 * opnorm(Matrix(K)) * norm(f)
            # The nonlinear command for a 1e-7 deviation is -K δ to first order
            # (measured 4e-6 relative for x-axis crossing; bound 1e-4).
            u = command(c, REF, 0.0, x0 + δ)
            @test norm(u + K * δ) < 1e-4 * norm(K * δ)
        end
        @test_throws ArgumentError linear_gain(LinearQuadratic(REF, 0.0; σ_r = 1.0, σ_v = 1.0, σ_u = 1.0), REF)
    end

    @testset "linear test loop against sampling" begin
        # Acceptance: on a linear time-invariant loop the recursion matches Monte
        # Carlo of the same loop within sampling error. A 6×6 map with one
        # unstable direction, velocity-only control with an LQ gain, isotropic
        # navigation and execution errors, both navigation modes.
        rng = Xoshiro(11)
        Qr = qr(randn(rng, 6, 6)).Q
        M = Qr * Diagonal([1.8, 0.95, 0.9, 0.8, 0.7, 0.5]) * Qr'
        G = M * Matrix(B_VEL)
        P = Matrix(1.0I, 6, 6)
        K = zeros(3, 6)
        for _ in 1:50
            K = (I + G' * P * G) \ (G' * P * M)
            P = I + M' * P * M - M' * P * G * K
        end
        R = Diagonal(fill(0.04, 6))
        ins = Diagonal(fill(0.25, 6))
        exec = GatesModel(0.05, 0.0, 0.05, 0.0)
        revs = 12
        for mode in (:truth, :knowledge)
            lc = lincov_recursion(M, I(6), K; nav = R, mode, insertion = ins, execution = exec, revs)
            N = 20_000
            sums = zeros(N)
            last = zeros(6, N)
            Ms, Ks = SMatrix{6,6}(M), SMatrix{3,6}(K)
            r6() = SVector{6}(ntuple(_ -> randn(rng), Val(6)))
            for i in 1:N
                δ = 0.5 * r6()                         # insertion, σ = 0.5
                for k in 1:revs
                    e = 0.2 * r6()                     # navigation, σ = 0.2
                    u = mode === :truth ? -(Ks * δ) : -(Ks * (δ + e))
                    sums[i] += norm(u)
                    k == revs && (last[:, i] = δ)
                    w = execution_error(exec, u, rng)
                    δ = mode === :truth ? δ + e + B_VEL * (u + w) : δ + B_VEL * (u + w)
                    δ = Ms * δ
                end
            end
            @test abs(sum(lc.expected_dv) - mean(sums)) < 4 * std(sums) / sqrt(N)
            # The dispersion covariance before the last maneuver, element by element
            # within 5 Wishart standard errors.
            Pp = lc.P[end]
            S = cov(last; dims = 2)
            sd = [sqrt((Pp[i, j]^2 + Pp[i, i] * Pp[j, j]) / N) for i in 1:6, j in 1:6]
            @test all(abs.(S - Pp) .<= 5 .* sd)
        end
        @test_throws ArgumentError lincov_recursion(M, I(6), K; nav = R, mode = :other, insertion = ins, revs = 2)
    end

    @testset "second-order moments" begin
        # Exact for a quadratic map y = Φx + ½Ψ(x, x): against 200 000 samples
        # (mean within 4 standard errors, covariance within 5 Wishart ones).
        rng = Xoshiro(21)
        Φ = randn(rng, 3, 3)
        Ψ = randn(rng, 3, 3, 3)
        for i in 1:3
            Ψ[i, :, :] = (Ψ[i, :, :] + Ψ[i, :, :]') / 2
        end
        A = randn(rng, 3, 3)
        P = A * A' / 3
        m, C = second_order_moments(Φ, Ψ, P)
        L = cholesky(Symmetric(P)).L
        N = 200_000
        Y = zeros(3, N)
        for k in 1:N
            x = L * randn(rng, 3)
            Y[:, k] = Φ * x + 0.5 * [x' * Ψ[i, :, :] * x for i in 1:3]
        end
        @test all(abs.(vec(mean(Y; dims = 2)) - m) .<= 4 .* sqrt.(diag(C) ./ N))
        S = cov(Y; dims = 2)
        # the quadratic term makes y non-Gaussian; allow 8 normal-theory standard errors
        sd = [sqrt((C[i, j]^2 + C[i, i] * C[j, j]) / N) for i in 1:3, j in 1:3]
        @test all(abs.(S - C) .<= 8 .* sd)
        # Without the quadratic term it is the linear propagation.
        m0, C0 = second_order_moments(Φ, zeros(3, 3, 3), P)
        @test all(iszero, m0) && C0 ≈ Φ * P * Φ'
        @test_throws DimensionMismatch second_order_moments(Φ, zeros(3, 2, 2), P)
        # Tensors of the reference: Φ over one period is the monodromy matrix
        # (relative 1e-8, the agreement of two integrations), Ψ is symmetric in
        # its last two indices, and the state returns to apolune.
        tt = reference_tensors(REF, [0.3T, T])
        @test opnorm(tt.Φ[2] - monodromy(REF)) / opnorm(monodromy(REF)) < 1e-8
        @test maximum(abs, tt.Ψ[2] - permutedims(tt.Ψ[2], (1, 3, 2))) < 1e-9 * maximum(abs, tt.Ψ[2])
        @test tt.x[2] ≈ REF.states[1] atol = 1e-10
    end

    @testset "execution covariance used by the recursion" begin
        U = SMatrix{3,3}(Diagonal(SVector(4.0, 1.0, 1.0)))
        # Isotropic fixed part plus proportional terms: exact second moments.
        g = GatesModel(0.1, 0.01, 0.1, 0.02)
        W = HaloKeeping._exec_cov(g, U)
        @test W ≈ 0.01I + 1e-4 * U + 4e-4 * (tr(U) * I - U)
        @test HaloKeeping._exec_cov(RandomDirectionError(0.3), U) ≈ 0.03I
        @test HaloKeeping._exec_cov(nothing, U) == zeros(3, 3)
        # Anisotropic fixed part: approximated with U / tr U.
        @test HaloKeeping._exec_cov(GatesModel(0.2, 0.0, 0.1, 0.0), U) ≈ 0.01I + 0.03 * U / 6
    end

    # The NRHO configuration: x-axis crossing, Davis et al.'s procedure (navigation
    # error displaces the spacecraft), isotropic Gaussian navigation and
    # execution errors at a tenth of their low level, no SRP and no threshold
    # (neither is in the linear model).
    small = MonteCarloSetup(; ref = REF, controller = XAxisCrossing(),
        navigation = InjectedNavigation(from_km(0.1 / 3), from_mm_per_s(1 / 3), :truth),
        execution = GatesModel(from_mm_per_s(0.01), 0.0, from_mm_per_s(0.01), 0.0), revs = 10)

    @testset "NRHO: linear analysis against nonlinear Monte Carlo (fast check)" begin
        lc = lincov(small)
        mc = [r.annual_dv_mps for r in run_monte_carlo(small, collect(1:24); table = TABLE)]
        @info "linear analysis vs Monte Carlo, small dispersions, 10 revolutions, 24 trials" lincov = lc.mean_annual_dv_mps mc = mean(mc) se = std(mc) / sqrt(24)
        @test abs(mean(mc) - lc.mean_annual_dv_mps) < 4 * std(mc) / sqrt(24)
        # The linearized loop sampled gives the same mean (4 standard errors).
        ls = lincov_samples(small, 4000)
        @test abs(mean(ls) - lc.mean_annual_dv_mps) < 4 * std(ls) / sqrt(4000)
        # Knowledge mode and a process-noise term run and are larger.
        kn = MonteCarloSetup(; ref = REF, controller = XAxisCrossing(),
            navigation = InjectedNavigation(small.navigation.σ_r, small.navigation.σ_v, :knowledge),
            execution = RandomDirectionError(from_mm_per_s(0.03)), revs = 10)
        @test lincov(kn).mean_annual_dv_mps > 0
        q = davis2017_srp_process_noise()
        @test lincov(small; process_noise = q).mean_annual_dv_mps > lc.mean_annual_dv_mps
        @test mean(lincov_samples(small, 200; process_noise = q)) > 0
        # Budgets by source: covariances add, so the per-source traces of the
        # command covariance sum to the whole.
        z = zeros(6, 6)
        Rn = HaloKeeping._diag6(small.navigation.σ_r, small.navigation.σ_v)
        Pi = HaloKeeping._diag6(small.insertion.σ_r, small.insertion.σ_v)
        exec_only = MonteCarloSetup(; ref = REF, controller = XAxisCrossing(),
            navigation = InjectedNavigation(0.0, 0.0, :truth), execution = small.execution, revs = 10)
        noexec = MonteCarloSetup(; ref = REF, controller = XAxisCrossing(), navigation = small.navigation, revs = 10)
        parts = [lincov(noexec; nav = Rn, insertion = z), lincov(noexec; nav = z, insertion = Pi),
                 lincov(exec_only; insertion = z)]
        total = sum(tr, lc.U)
        @test sum(p -> sum(tr, p.U), parts) ≈ total rtol = 1e-3   # exec covariance is constant here
    end

    if FULL_TESTS
        @testset "NRHO: linear analysis against nonlinear Monte Carlo (full tier)" begin
            # Acceptance: at small dispersions the linear analysis matches the
            # Monte Carlo mean annual ΔV within 10% (200 trials, 50 revolutions).
            s = MonteCarloSetup(; ref = REF, controller = small.controller, navigation = small.navigation,
                                execution = small.execution, revs = 50)
            lc = lincov(s)
            mc = [r.annual_dv_mps for r in run_monte_carlo(s, collect(1:200); table = TABLE)]
            @test abs(mean(mc) / lc.mean_annual_dv_mps - 1) < 0.10
            @test abs(mean(mc) - lc.mean_annual_dv_mps) < 4 * std(mc) / sqrt(200)
        end
    end
end
