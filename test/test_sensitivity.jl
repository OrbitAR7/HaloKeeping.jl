using Random: Xoshiro
using Statistics: mean, var
using LinearAlgebra: I

@testset "Sensitivity analysis" begin
    @testset "Saltelli design" begin
        A, B, AB = saltelli_design(50, 3; rng = Xoshiro(2))
        @test size(A) == size(B) == (50, 3)
        @test length(AB) == 3
        for i in 1:3
            @test AB[i][:, i] == B[:, i]
            @test AB[i][:, setdiff(1:3, i)] == A[:, setdiff(1:3, i)]
        end
        @test all(x -> 0 <= x < 1, A)
        @test_throws ArgumentError saltelli_design(1, 3)
    end

    evaluate(f, A, B, AB) = ([f(A[j, :]) for j in axes(A, 1)], [f(B[j, :]) for j in axes(B, 1)],
                            [[f(M[j, :]) for j in axes(M, 1)] for M in AB])

    @testset "Ishigami function (acceptance)" begin
        # Acceptance (brief, M7): the estimators recover the analytic indices
        # within their confidence intervals, and the first-order indices sum to
        # at most one within error. 99% intervals: six indices are tested at
        # once, so 95% intervals would miss one about a quarter of the time.
        A, B, AB = saltelli_design(20_000, 3; rng = Xoshiro(11))
        fA, fB, fAB = evaluate(ishigami, A, B, AB)
        s = sobol_indices(fA, fB, fAB; B = 500, level = 0.99, rng = Xoshiro(12))
        exact = ishigami_indices()
        @info "Ishigami, N = 20 000" S1 = round.(s.S1; digits = 4) exact_S1 = round.(exact.S1; digits = 4) ST = round.(s.ST; digits = 4) exact_ST = round.(exact.ST; digits = 4)
        for i in 1:3
            @test s.S1_lo[i] <= exact.S1[i] <= s.S1_hi[i]
            @test s.ST_lo[i] <= exact.ST[i] <= s.ST_hi[i]
            # and the intervals are informative (half-widths under 0.05)
            @test s.S1_hi[i] - s.S1_lo[i] < 0.1
            @test s.ST_hi[i] - s.ST_lo[i] < 0.1
        end
        @test s.sum_S1_lo <= 1
        # interaction: x₁ and x₃ act together, so ST₃ > 0 while S₃ = 0
        @test s.ST_lo[3] > 0.2
        @test s.S1_lo[3] <= 0 <= s.S1_hi[3]
        # the analytic values to four digits
        @test exact.S1 ≈ [0.3139, 0.4424, 0.0] atol = 1e-4
        @test exact.ST ≈ [0.5576, 0.4424, 0.2437] atol = 1e-4
    end

    @testset "additive linear model" begin
        # f = Σ aᵢ xᵢ: no interactions, Sᵢ = STᵢ = aᵢ² / Σ aⱼ².
        a = [1.0, 2.0, 0.5, 0.0]
        f(x) = sum(a .* x)
        A, B, AB = saltelli_design(4000, 4; rng = Xoshiro(3))
        s = sobol_indices(evaluate(f, A, B, AB)...; B = 300)
        exact = a .^ 2 ./ sum(abs2, a)
        @test s.S1 ≈ exact atol = 0.05
        # Jansen's estimator is exact here up to the variance estimate
        @test s.ST ≈ exact rtol = 0.05 atol = 1e-12
        @test s.ST[4] == 0
        @test s.sum_S1_lo <= 1 <= s.sum_S1_hi
        @test_throws DimensionMismatch sobol_indices(ones(3), ones(4), [ones(3)])
    end

    @testset "polynomial chaos" begin
        # The basis is orthonormal under U[0, 1].
        xs = range(0, 1; length = 20_001)
        L = [HaloKeeping._legendre_unit(x, 4) for x in xs]
        G = [sum(l[i] * l[j] for l in L) / length(L) for i in 1:5, j in 1:5]
        @test G ≈ I(5) atol = 1e-3
        @test length(HaloKeeping._multi_indices(3, 2)) == 10
        @test HaloKeeping._multi_indices(3, 2)[1] == [0, 0, 0]
        # A polynomial inside the basis is fitted exactly, with exact indices:
        # f = P₁(x₁) + 2 P₁(x₂) + P₁(x₁)P₁(x₃) in orthonormal Legendre terms,
        # so V = 1 + 4 + 1, S = (1, 4, 0)/6, ST = (2, 4, 1)/6.
        ϕ(x) = sqrt(3) * (2x - 1)
        f(x) = ϕ(x[1]) + 2ϕ(x[2]) + ϕ(x[1]) * ϕ(x[3])
        X = rand(Xoshiro(4), 200, 3)
        p = pce_sobol(X, [f(X[j, :]) for j in 1:200]; degree = 3)
        @test p.S1 ≈ [1, 4, 0] ./ 6 atol = 1e-10
        @test p.ST ≈ [2, 4, 1] ./ 6 atol = 1e-10
        @test p.loo_error < 1e-20
        # Ishigami: a degree-12 expansion gives the analytic indices to about 0.01.
        X = rand(Xoshiro(5), 3000, 3)
        p = pce_sobol(X, [ishigami(X[j, :]) for j in 1:3000]; degree = 12)
        exact = ishigami_indices()
        @info "Ishigami by polynomial chaos, degree 12" S1 = round.(p.S1; digits = 4) ST = round.(p.ST; digits = 4) loo = p.loo_error
        @test p.S1 ≈ exact.S1 atol = 0.01
        @test p.ST ≈ exact.ST atol = 0.01
        @test p.loo_error < 0.01
        @test_throws ArgumentError pce_sobol(X[1:10, :], ones(10); degree = 12)
        @test_throws ArgumentError pce_sobol(2 .* X, ones(3000); degree = 2)
        @test_throws DimensionMismatch pce_sobol(X, ones(5); degree = 2)
    end
end
