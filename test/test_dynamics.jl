using LinearAlgebra, StaticArrays, ForwardDiff
import OrbitalMechanics as OM
import LiouvilleMixtures as LM

@testset "propagation" begin
    # A state on the 9:2 NRHO at apolune (rounded, so not exactly periodic).
    x0 = SVector(1.0220215, 0.0, -0.1820968, 0.0, -0.1032563, 0.0)
    μ = SYSTEM.μ

    @testset "conservation and reversibility" begin
        # Jacobi constant is an integral of the CR3BP. With tolerances of 1e-13 the
        # drift over one revolution through perilune stays below 1e-11.
        x = propagate(x0, 1.5)
        @test OM.jacobi_constant(x, μ) ≈ OM.jacobi_constant(x0, μ) atol = 1e-11
        # Forward then backward returns to the start; error is a few integration
        # tolerances amplified by the STM norm (~10 over this arc).
        @test propagate(x, -1.5) ≈ x0 atol = 1e-10
        @test propagate(x0, 0.0) === SVector{6,Float64}(x0)
    end

    @testset "agrees with the OrbitalMechanics integrator" begin
        # Independent integrator (Dormand-Prince 5(4)) on the same vector field.
        # Both at 1e-13; they agree to the level of the looser method.
        @test propagate(x0, 1.0) ≈ OM.propagate_cr3bp(SYSTEM, x0, 1.0; rtol = 1e-13, atol = 1e-13) atol = 1e-11
    end

    @testset "STM against automatic differentiation" begin
        # Variational equations (analytic Jacobian) against ForwardDiff through the
        # integrator. Relative 1e-8: both are integrated to 1e-13, and the dual
        # parts follow the step-size control of the primal, which costs digits.
        for t in (0.3, 1.2, -0.7)
            x, Φ = propagate_stm(x0, t)
            # The STM shares the error control, so the step sequence (and the
            # state, at the 1e-13 level) differs from a state-only propagation.
            @test x ≈ propagate(x0, t) atol = 1e-11
            J = ForwardDiff.jacobian(y -> propagate(y, t), x0)
            @test opnorm(Φ - J) / opnorm(J) < 1e-8
        end
        x, Φ = propagate_stm(x0, 0.0)
        @test Φ == I && x == x0
    end

    @testset "STM is symplectic and volume preserving" begin
        # Φᵀ Ω Φ = Ω with the rotating-frame form Ω (LiouvilleMixtures), and
        # det Φ = 1 because tr A = 0.
        _, Φ = propagate_stm(x0, 1.0)
        @test LM.symplectic_residual(LM.CR3BP(SYSTEM), Φ) < 1e-10
        @test det(Φ) ≈ 1 atol = 1e-10
    end

    @testset "errors" begin
        @test_throws DimensionMismatch propagate([1.0, 0.0, 0.0], 1.0)
        @test_throws DimensionMismatch propagate_stm([1.0, 0.0, 0.0], 1.0)
        # Integrator failure raises an error rather than returning a bad state.
        # (The solver also prints its own NaN warnings here; that is expected.)
        @test_throws ErrorException propagate(SVector(NaN, 0, 0, 0, 0, 0), 1.0)
        @test_throws ErrorException propagate_stm(SVector(NaN, 0, 0, 0, 0, 0), 1.0)
    end
end
