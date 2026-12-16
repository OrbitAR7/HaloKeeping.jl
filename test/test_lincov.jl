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

    @testset "desaturations in the linear analysis" begin
        # Each desaturation enters through Φ(T, pT) B. Check those columns against
        # central differences of the nonlinear flow: an impulse of h = 1 mm/s
        # along each axis at each phase, propagated to one period. The second
        # difference cancels, so the error is O(h²) relative (measured below
        # 1e-6; bound 1e-5).
        m = davis2022_desaturations()
        h = from_mm_per_s(1.0)
        G = zeros(6, 3, length(m.phases))
        for (k, p) in enumerate(m.phases), j in 1:3
            e = SVector{3}(ntuple(i -> i == j ? h : 0.0, 3))
            x = state_at(REF, p * T)
            plus = propagate(x + B_VEL * e, (1 - p) * T; t0 = p * T)
            minus = propagate(x - B_VEL * e, (1 - p) * T; t0 = p * T)
            G[:, j, k] = (plus - minus) / (2h)
            Φ = stm_between(REF, p * T, T)
            @test norm(G[:, j, k] - (Φ*B_VEL)[:, j]) < 1e-5 * norm((Φ*B_VEL)[:, j])
        end
        Qd = desaturation_cov(m, REF)
        @test Qd ≈ m.σ^2 * sum(G[:, :, k] * G[:, :, k]' for k in eachindex(m.phases)) rtol = 1e-5
        @test issymmetric(Qd)
        @test desaturation_cov(DesaturationModel([0.5], 0.0), REF) == zeros(6, 6)

        # In the loop: desaturations add cost, and the sampled loop has the
        # covariance recursion's mean (4 standard errors).
        s = MonteCarloSetup(; ref = REF, controller = XAxisCrossing(),
            navigation = InjectedNavigation(from_km(0.1), from_mm_per_s(1.0), :truth),
            execution = davis2022_execution_errors(), revs = 10)
        base = lincov(s).mean_annual_dv_mps
        with = lincov(s; desaturation = m).mean_annual_dv_mps
        @test with > base
        smp = lincov_samples(s, 4000; desaturation = m, rng = Xoshiro(2))
        @test abs(mean(smp) - with) < 4 * std(smp) / sqrt(4000)
        # The setup's own desaturations are not used unless passed.
        s2 = MonteCarloSetup(; ref = REF, controller = XAxisCrossing(), navigation = s.navigation,
            execution = s.execution, desaturation = m, revs = 10)
        @test lincov(s2).mean_annual_dv_mps == base
    end

    @testset "SRP error as a bias in the linear analysis" begin
        # bₖ against Simpson's rule on ∫ Φ(T, τ) B a(t₀ + τ) dτ, for the first
        # revolution and one a third of a synodic month later (the Sun has turned
        # by about 120°). 4000 intervals; measured agreement about 1e-7, bound 1e-5.
        srp = davis2017_srp()
        b = srp_error_response(srp.model, REF, 6)
        @test length(b) == 6
        for k in (1, 6)
            t0 = (k - 1) * T
            n = 4000
            h = T / n
            g(τ) = stm_between(REF, τ, T) * B_VEL * srp_acceleration(srp.model, t0 + τ)
            acc = g(0.0) + g(T)
            for j in 1:n-1
                acc += (isodd(j) ? 4 : 2) * g(j * h)
            end
            @test norm(b[k] - acc * h / 3) < 1e-5 * norm(b[k])
        end
        @test norm(b[1] - b[6]) > 0.1 * norm(b[1])     # the response turns with the Sun

        # The recursion with the bias (constant and per-revolution parts) has the
        # mean of the sampled loop (4 standard errors), with each part alone too.
        s = MonteCarloSetup(; ref = REF, controller = XAxisCrossing(), navigation = InjectedNavigation(0.0, 0.0, :truth),
                            revs = 12)
        z = zeros(6, 6)
        for e in ((; srp.model, σ_cr = 0.3, σ_area = 0.0), (; srp.model, σ_cr = 0.0, σ_area = 0.3), srp)
            lc = lincov(s; srp_error = e, insertion = z)
            ls = lincov_samples(s, 4000; srp_error = e, insertion = z, rng = Xoshiro(5))
            @test lc.mean_annual_dv_mps > 0
            @test abs(mean(ls) - lc.mean_annual_dv_mps) < 4 * std(ls) / sqrt(4000)
        end
        # A constant error costs more than the same error redrawn each revolution,
        # because it pushes the same way every time.
        c = lincov(s; srp_error = (; srp.model, σ_cr = 0.1, σ_area = 0.0), insertion = z).mean_annual_dv_mps
        w = lincov(s; srp_error = (; srp.model, σ_cr = 0.0, σ_area = 0.1), insertion = z).mean_annual_dv_mps
        @test c > w
        @test_throws ArgumentError lincov_recursion(monodromy(REF), section_projection(REF), linear_gain(XAxisCrossing(), REF);
            nav = z, insertion = z, revs = 3, bias = (; b = b[1:2], σ_constant = 0.1, σ_per_rev = 0.0))
    end

    @testset "sampled linear loop" begin
        # Without execution error the loop is linear in the errors, and the draws
        # do not depend on the covariances: scaling every covariance by c² scales
        # each run's total by c exactly (common random numbers).
        M = monodromy(REF)
        Π = section_projection(REF)
        K = linear_gain(XAxisCrossing(), REF)
        R = Diagonal([1e-6, 2e-6, 1e-6, 1e-4, 3e-4, 1e-4]) .^ 2
        P0 = Matrix(R)
        Qn = 1e-14 * Matrix(I, 6, 6)
        a = linear_loop_samples(M, Π, K, 50; nav = R, insertion = P0, Q = Qn, revs = 5, rng = Xoshiro(9))
        b = linear_loop_samples(M, Π, K, 50; nav = 9R, insertion = 9P0, Q = 9Qn, revs = 5, rng = Xoshiro(9))
        @test b ≈ 3a rtol = 1e-10
        # A full (non-diagonal) covariance is factored, and knowledge mode runs.
        Rf = Matrix(R)
        Rf[1, 2] = Rf[2, 1] = 0.5 * sqrt(R[1, 1] * R[2, 2])
        k = linear_loop_samples(M, Π, K, 2000; nav = Rf, insertion = P0, mode = :knowledge, revs = 5, rng = Xoshiro(1))
        lr = lincov_recursion(M, Π, K; nav = Rf, insertion = P0, mode = :knowledge, revs = 5)
        @test abs(mean(k) - sum(lr.expected_dv)) < 4 * std(k) / sqrt(2000)
        @test_throws ArgumentError linear_loop_samples(M, Π, K, 2; nav = R, insertion = P0, mode = :other, revs = 1)
    end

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
