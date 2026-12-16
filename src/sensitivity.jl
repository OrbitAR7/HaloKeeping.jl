# =============================================================================
# Variance-based sensitivity analysis
# =============================================================================
#
# Inputs are on the unit cube [0, 1]^d; a model maps them to its own ranges.
# Sobol indices by the first-order estimator of Saltelli et al. (Comput. Phys.
# Commun. 181, 2010) and the total-index estimator of Jansen (Comput. Phys.
# Commun. 117, 1999), with bootstrap intervals, and the same indices from a least-squares
# polynomial chaos expansion (Sudret, Reliab. Eng. Syst. Saf. 93, 2008) as an
# independent check.

"""
    saltelli_design(N, d; rng = Xoshiro(0)) -> (A, B, AB)

The sample design for [`sobol_indices`](@ref): two independent `N × d` matrices
`A` and `B` of uniform draws on `[0, 1)`, and the `d` matrices `AB[i]`, equal to
`A` with column `i` taken from `B`. The model is evaluated on `N (d + 2)` rows in
all. Plain pseudo-random draws, not a low-discrepancy sequence, so that the
bootstrap intervals are valid.
"""
function saltelli_design(N::Integer, d::Integer; rng::AbstractRNG = Xoshiro(0))
    N >= 2 && d >= 1 || throw(ArgumentError("need N ≥ 2 and d ≥ 1"))
    A = rand(rng, N, d)
    B = rand(rng, N, d)
    AB = [(M = copy(A); M[:, i] = B[:, i]; M) for i in 1:d]
    return A, B, AB
end

# point estimates from the model values on the design, for the rows `idx`
function _sobol_point(fA, fB, fAB, idx)
    a, b = view(fA, idx), view(fB, idx)
    V = var(vcat(a, b))
    d = length(fAB)
    S1 = [mean(b .* (view(fAB[i], idx) .- a)) / V for i in 1:d]
    ST = [mean((a .- view(fAB[i], idx)) .^ 2) / (2V) for i in 1:d]
    return S1, ST
end

"""
    sobol_indices(fA, fB, fAB; B = 1000, level = 0.95, rng = Xoshiro(1)) -> NamedTuple

First-order and total Sobol indices from model values on a
[`saltelli_design`](@ref): `fA` and `fB` (length `N`) on `A` and `B`, `fAB[i]`
on `AB[i]`. With `V` the variance of all `2N` values of `fA` and `fB`,

    Sᵢ  = (1/N) Σⱼ f(B)ⱼ (f(ABᵢ)ⱼ − f(A)ⱼ) / V           (Saltelli et al. 2010),
    STᵢ = (1/2N) Σⱼ (f(A)ⱼ − f(ABᵢ)ⱼ)² / V                (Jansen 1999).

Percentile-bootstrap intervals resample the `N` rows of the design together
(`B` replicates). Returns `(; S1, ST, S1_lo, S1_hi, ST_lo, ST_hi, sum_S1,
sum_S1_lo, sum_S1_hi, variance)`. The sum of the first-order indices is at most
one for any model; its interval tests that up to sampling error.
"""
function sobol_indices(fA::AbstractVector, fB::AbstractVector, fAB::AbstractVector;
                       B::Integer = 1000, level::Real = 0.95, rng::AbstractRNG = Xoshiro(1))
    N = length(fA)
    length(fB) == N && all(f -> length(f) == N, fAB) || throw(DimensionMismatch("model values must all have length N"))
    S1, ST = _sobol_point(fA, fB, fAB, 1:N)
    d = length(fAB)
    r1 = zeros(B, d)
    rT = zeros(B, d)
    for k in 1:B
        idx = rand(rng, 1:N, N)
        a, t = _sobol_point(fA, fB, fAB, idx)
        r1[k, :] = a
        rT[k, :] = t
    end
    α = (1 - level) / 2
    q(v, p) = quantile(v, p)
    sums = vec(sum(r1; dims = 2))
    return (; S1, ST,
            S1_lo = [q(r1[:, i], α) for i in 1:d], S1_hi = [q(r1[:, i], 1 - α) for i in 1:d],
            ST_lo = [q(rT[:, i], α) for i in 1:d], ST_hi = [q(rT[:, i], 1 - α) for i in 1:d],
            sum_S1 = sum(S1), sum_S1_lo = q(sums, α), sum_S1_hi = q(sums, 1 - α),
            variance = var(vcat(fA, fB)))
end

# -----------------------------------------------------------------------------
# Polynomial chaos
# -----------------------------------------------------------------------------

# Legendre polynomials orthonormal on U[0, 1]: √(2n + 1) Pₙ(2x − 1), n = 0..p
function _legendre_unit(x::Real, p::Integer)
    t = 2x - 1
    P = zeros(p + 1)
    P[1] = 1.0
    p >= 1 && (P[2] = t)
    for n in 1:p-1
        P[n+2] = ((2n + 1) * t * P[n+1] - n * P[n]) / (n + 1)
    end
    return [sqrt(2n + 1) * P[n+1] for n in 0:p]
end

# all multi-indices in d dimensions of total degree at most p, the constant first
function _multi_indices(d::Integer, p::Integer)
    out = Vector{Vector{Int}}()
    function rec(prefix, left, k)
        if k > d
            push!(out, copy(prefix))
            return
        end
        for a in 0:left
            push!(prefix, a)
            rec(prefix, left - a, k + 1)
            pop!(prefix)
        end
    end
    rec(Int[], p, 1)
    sort!(out; by = α -> (sum(α), map(-, α)))
    return out
end

"""
    pce_sobol(X, y; degree) -> NamedTuple

Sobol indices from a polynomial chaos expansion fitted by least squares: `X`
(`n × d`, inputs uniform on `[0, 1]`) and model values `y`, with a basis of
products of orthonormal Legendre polynomials of total degree at most `degree`.
For an orthonormal basis the variance is the sum of the squared coefficients
other than the constant, so

    Sᵢ  = Σ over terms in xᵢ alone of cₐ² / V,    STᵢ = Σ over terms containing xᵢ of cₐ² / V.

Returns `(; S1, ST, coefficients, multi_indices, loo_error)`, where `loo_error`
is the leave-one-out mean squared error over the variance of `y` (from the hat
matrix; small means the expansion represents the model). Needs more rows than
basis terms.
"""
function pce_sobol(X::AbstractMatrix, y::AbstractVector; degree::Integer)
    n, d = size(X)
    length(y) == n || throw(DimensionMismatch("y must have one value per row of X"))
    all(x -> 0 <= x <= 1, X) || throw(ArgumentError("inputs must lie in [0, 1]"))
    αs = _multi_indices(d, degree)
    m = length(αs)
    n > m || throw(ArgumentError("need more rows ($n) than basis terms ($m)"))
    Ψ = ones(n, m)
    for r in 1:n
        L = [_legendre_unit(X[r, i], degree) for i in 1:d]
        for (k, α) in enumerate(αs)
            v = 1.0
            for i in 1:d
                α[i] > 0 && (v *= L[i][α[i]+1])
            end
            Ψ[r, k] = v
        end
    end
    F = qr(Ψ)
    c = F \ collect(float.(y))
    Qm = Matrix(F.Q)[:, 1:m]
    h = vec(sum(abs2, Qm; dims = 2))
    res = y .- Ψ * c
    loo = mean((res ./ (1 .- h)) .^ 2) / var(y)
    V = sum(abs2, c[2:end])
    S1 = [sum(c[k]^2 for k in 2:m if αs[k][i] > 0 && count(>(0), αs[k]) == 1; init = 0.0) / V for i in 1:d]
    ST = [sum(c[k]^2 for k in 2:m if αs[k][i] > 0; init = 0.0) / V for i in 1:d]
    return (; S1, ST, coefficients = c, multi_indices = αs, loo_error = loo)
end

"""
    ishigami(x; a = 7, b = 0.1) -> Float64

The Ishigami function (Ishigami and Homma 1990) on the unit cube,
`sin X₁ + a sin² X₂ + b X₃⁴ sin X₁` with `Xᵢ = π (2xᵢ − 1)` uniform on `[−π, π]`:
a standard test of sensitivity estimators, with known indices
([`ishigami_indices`](@ref)).
"""
function ishigami(x::AbstractVector; a::Real = 7, b::Real = 0.1)
    X = π .* (2 .* x .- 1)
    return sin(X[1]) + a * sin(X[2])^2 + b * X[3]^4 * sin(X[1])
end

"""
    ishigami_indices(; a = 7, b = 0.1) -> (; S1, ST)

Analytic Sobol indices of [`ishigami`](@ref), from its ANOVA decomposition:
`V₁ = ½(1 + bπ⁴/5)²`, `V₂ = a²/8`, `V₁₃ = 8b²π⁸/225`, `V = V₁ + V₂ + V₁₃`
(`E X⁴ = π⁴/5` and `E X⁸ = π⁸/9` for `X` uniform on `[−π, π]`).
"""
function ishigami_indices(; a::Real = 7, b::Real = 0.1)
    V1 = 0.5 * (1 + b * π^4 / 5)^2
    V2 = a^2 / 8
    V13 = 8 * b^2 * π^8 / 225
    V = V1 + V2 + V13
    return (; S1 = [V1, V2, 0.0] ./ V, ST = [V1 + V13, V2, V13] ./ V)
end
