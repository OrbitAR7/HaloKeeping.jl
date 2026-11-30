using LinearAlgebra, StaticArrays, Random, ForwardDiff
import OrbitalMechanics as OM
import LiouvilleMixtures as LM

# REF and SEED are built once in runtests.jl.

@testset "reference orbit (9:2 NRHO)" begin
    T = REF.period
    x0 = REF.states[1]
    M = monodromy(REF)

    @testset "period and phase" begin
        @test T == nrho_9_2_period()
        @test to_days(T) ≈ 6.562353 atol = 1e-6      # (2/9) × 29.530588853 d
        @test x0[2] == 0.0                            # phase condition: on the xz-plane
        @test length(REF.states) == 20
        @test occursin("20 patch points", sprint(show, REF))
    end

    @testset "periodicity" begin
        # Acceptance: closure below 1e-10 over one full-period Vern9 integration
        # (not just the patch defects).
        closure = maximum(abs, propagate(x0, T) - x0)
        @info "one-period closure (Vern9, tol 1e-13)" closure
        @test closure < 1e-10
        # Backing evidence: an independent integrator (Dormand-Prince 5(4) of
        # OrbitalMechanics.jl) lands on the same final state to below 1e-9.
        x_dp5 = OM.propagate_cr3bp(SYSTEM, x0, T; rtol = 1e-13, atol = 1e-13)
        @info "Vern9 vs DP5 after one period" maximum(abs, propagate(x0, T) - x_dp5)
        @test maximum(abs, propagate(x0, T) - x_dp5) < 1e-9
        # Every patch defect is below the shooting tolerance (1e-12).
        h = T / 20
        defects = [maximum(abs, propagate(REF.states[i], h) - REF.states[mod1(i + 1, 20)]) for i in 1:20]
        @test maximum(defects) < 1e-12
    end

    @testset "multiple shooting against single shooting" begin
        # The seed comes from single shooting (OrbitalMechanics via
        # LiouvilleMixtures.nrho_9_2, DP5 at 1e-12, crossing conditions to 1e-11).
        @test maximum(abs, x0 - SEED.x0) < 1e-9
        @test REF.period ≈ SEED.period atol = 1e-12
        # Multiple shooting recovers the orbit from patch points perturbed by up to
        # 1e-5. Recovery is limited to ~2e-11 by the conditioning of the
        # fixed-period problem (condition number ~1e7: the period varies slowly
        # along the family here), so the bound is 1e-10.
        rng = MersenneTwister(20261130)
        for amp in (1e-7, 1e-5)
            guess = [s + amp * SVector{6}(randn(rng, 6)) for s in REF.states]
            X = multiple_shooting(guess, T)
            @test maximum(s -> maximum(abs, s), X .- REF.states) < 1e-10
        end
        @test_throws ArgumentError multiple_shooting(REF.states[1:1], T)
        bad = [s + 1e-3 * SVector{6}(randn(rng, 6)) for s in REF.states]
        @test_throws ErrorException multiple_shooting(bad, T; maxiter = 1)
    end

    @testset "Jacobi constant along the orbit" begin
        # Conserved to 1e-12 at 200 epochs over one period, perilune included.
        C0 = jacobi_constant(REF)
        Cs = [OM.jacobi_constant(state_at(REF, t), SYSTEM.μ) for t in range(0, T; length = 200)]
        @test maximum(abs, Cs .- C0) < 1e-12
        # Independent: the single-shooting seed (DP5) gives the same value.
        @test C0 ≈ OM.jacobi_constant(SEED) atol = 1e-10
    end

    @testset "monodromy matrix" begin
        # Product of the 20 stored segment STMs against one full-period integration.
        _, M_single = propagate_stm(x0, T)
        dM = opnorm(M - M_single)
        @info "monodromy: product of segments vs single integration" dM opnorm(M)
        @test dM / opnorm(M) < 1e-9
        # Monodromy acceptance: symplectic with the rotating-frame form,
        # det M = 1, and every reciprocal pair multiplies to 1 within 1e-8.
        @test LM.symplectic_residual(LM.CR3BP(SYSTEM), M) < 1e-9
        @test abs(det(M) - 1) < 1e-10
        λ = floquet_multipliers(REF)
        pairs = reciprocal_pairs(λ)
        @test length(pairs) == 3
        @test all(p -> abs(p[1] * p[2] - 1) < 1e-8, pairs)
        # The trivial pair (+1, a Jordan block: along the orbit and along the
        # family) splits by about √δ when M carries an error δ. With δ = ‖M -
        # M_single‖ as the measured integration error, the split must be of that
        # order and no larger.
        trivial = argmin(p -> abs(p[1] - 1) + abs(p[2] - 1), pairs)
        split = maximum(abs, (trivial[1] - 1, trivial[2] - 1))
        @info "trivial Floquet pair" trivial split prediction = sqrt(dM)
        @test split < 10 * sqrt(dM)
        # The other two pairs: one real (unstable/stable) and one on the unit circle.
        @test abs(real(λ[1])) > 2 && abs(imag(λ[1])) < 1e-12
        @test count(z -> abs(abs(z) - 1) < 1e-8 && abs(imag(z)) > 0.1, λ) == 2
        @test_throws ArgumentError reciprocal_pairs(λ[1:5])
    end

    @testset "STM history" begin
        rng = MersenneTwister(7)
        for _ in 1:3
            t1 = rand(rng) * T
            t2 = t1 + rand(rng) * 1.5T
            Φ = stm_between(REF, t1, t2)
            # against one direct integration from the reference state at t1
            Φd = propagate_stm(state_at(REF, t1), t2 - t1)[2]
            @test opnorm(Φ - Φd) / opnorm(Φd) < 1e-9
            # against ForwardDiff of the flow (relative 1e-8, see test_dynamics.jl)
            J = ForwardDiff.jacobian(y -> propagate(y, t2 - t1), state_at(REF, t1))
            @test opnorm(Φ - J) / opnorm(J) < 1e-8
            # composition Φ(t2, t0) = Φ(t2, t1) Φ(t1, t0)
            t0 = t1 * rand(rng)
            Φ20 = stm_between(REF, t0, t2)
            @test opnorm(Φ20 - stm_between(REF, t1, t2) * stm_between(REF, t0, t1)) / opnorm(Φ20) < 1e-10
        end
        @test stm_at(REF, T) ≈ M rtol = 1e-14            # whole stored segments
        @test stm_between(REF, 0.4, 0.4) == I
        @test_throws ArgumentError stm_between(REF, 1.0, 0.5)
        # periodicity of the stored history: Φ(t + T, T) = Φ(t, 0)
        @test opnorm(stm_between(REF, T, T + 0.6) - stm_between(REF, 0.0, 0.6)) < 1e-10
        @test state_at(REF, 3T + 0.25) ≈ state_at(REF, 0.25) atol = 1e-13
        # a full year: 56 revolutions composed from stored segments, still
        # symplectic to round-off relative to its size
        Φyear = stm_at(REF, 56T)
        @test LM.symplectic_residual(LM.CR3BP(SYSTEM), Φyear) / opnorm(Φyear)^2 < 1e-12
    end

    @testset "Floquet modes" begin
        λ = floquet_multipliers(REF)
        # Multipliers do not depend on the epoch the monodromy is taken from.
        for t in (0.37T, 0.5T, 0.81T)
            μt = sort(ComplexF64.(eigvals(Matrix(monodromy_at(REF, t)))); by = abs, rev = true)
            @test abs(μt[1] - λ[1]) < 1e-8 && abs(μt[end] - λ[end]) < 1e-8
            # The unstable mode is carried by the flow: v(t) ∥ Φ(t, 0) v(0).
            E0, Et = eigen(Matrix(M)), eigen(Matrix(monodromy_at(REF, t)))
            v0 = real(E0.vectors[:, argmax(abs.(E0.values))])
            vt = real(Et.vectors[:, argmax(abs.(Et.values))])
            w = stm_at(REF, t) * v0
            @test abs(dot(normalize(w), normalize(vt))) ≈ 1 atol = 1e-8
        end
    end

    @testset "geometry and literature" begin
        rp, ra = to_km(perilune_radius(REF)), to_km(apolune_radius(REF))
        # Perilune and apolune are the extremes of a dense sample of the orbit.
        d = [moon_distance(state_at(REF, t)) for t in range(0, T; length = 2001)]
        @test to_km(minimum(d)) >= rp - 1e-6
        @test to_km(maximum(d)) <= ra + 1e-6
        # Perilune is over the north pole (southern family).
        @test state_at(REF, T / 2)[3] > 0
        # Stability index ν = ½(|λmax| + 1/|λmax|), Davis et al. AAS 17-269 eq. (1).
        # Published for the 9:2 NRHO: "approximately 1.3" (Davis et al., AAS 22-545,
        # p. 2). Matched to the one decimal given.
        ν = stability_index(REF)
        @test round(ν; digits = 1) == 1.3
        @test ν ≈ OM.stability_index(SEED) atol = 1e-8
        # Regression values (this code, OrbitalMechanics constants). Davis et al.
        # (AAS 17-269, p. 3) give rp ≈ 3233 km for the CR3BP 9:2 NRHO without
        # stating μ or the length and time units; this orbit's 3249.3 km differs by
        # 16 km (0.5%). Along the family rp changes by ~2900 km per day of period
        # here, so a 0.006 d difference in the period convention would explain it.
        # Recorded, not tuned.
        @test rp ≈ 3249.317 atol = 0.01
        @test ra ≈ 71222.077 atol = 0.01
        @test jacobi_constant(REF) ≈ 3.046493749 atol = 1e-9
        @test ν ≈ 1.323012 atol = 1e-6
    end
end
