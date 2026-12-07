using LinearAlgebra, StaticArrays, Random

@testset "controllers without noise" begin
    T = REF.period
    TABLE = OrbitTable(REF)
    LQ = LinearQuadratic(REF, 0.0; σ_r = from_km(10.0), σ_v = from_mm_per_s(10.0), σ_u = from_mm_per_s(10.0))
    CONTROLLERS = (("x-axis crossing", XAxisCrossing()), ("Floquet mode", FloquetMode()), ("linear-quadratic", LQ))

    # Injected deviation: 1 km in position and 10 mm/s in velocity (fixed directions, runtests.jl).
    δ = DEVIATION

    @testset "building blocks" begin
        # xz-plane crossing: from apolune, the next crossing is perilune at T/2.
        xc, τ = xz_crossing(REF.states[1], 0.49T)
        @test τ ≈ T / 2 atol = 1e-10
        @test abs(xc[2]) < 1e-13
        @test_throws ErrorException xz_crossing(REF.states[1], 0.49T; maxiter = 0)
        # With a window, a failed or far-off Newton search falls back to a
        # bracketed one: here Newton is given no iterations, and the guess is
        # 0.15 T off; the perilune crossing at T/2 is still found.
        xb, τb = xz_crossing(REF.states[1], 0.65T; maxiter = 0, window = T / 4)
        @test τb ≈ T / 2 atol = 1e-10
        @test abs(xb[2]) < 1e-12
        # No crossing inside a narrow window away from any: an error, not a guess.
        @test_throws ErrorException xz_crossing(REF.states[1], 0.25T; maxiter = 0, window = 0.01T)

        # Distance from the orbit: zero on it, and the size of a radial offset.
        @test orbit_distance(TABLE, state_at(REF, 0.37T)) < 1e-12
        x = state_at(REF, 0.2T)
        n = normalize(cross(SVector(x[4], x[5], x[6]), SVector(0.0, 0.0, 1.0)))
        @test orbit_distance(TABLE, x + vcat(from_km(2.0) * n, zeros(3))) ≈ from_km(2.0) rtol = 1e-3
        # Nearest epoch recovers a shift along the orbit.
        @test nearest_epoch(REF, state_at(REF, 0.3T + 1e-3), 0.3T) ≈ 0.3T + 1e-3 atol = 1e-10

        # Unstable mode: real multiplier λ ≈ -2.19 with M v = λ v and wᵀ v = 1.
        λ, v, w = unstable_mode(REF, 0.25T)
        @test λ ≈ real(floquet_multipliers(REF)[1]) rtol = 1e-8
        @test monodromy_at(REF, 0.25T) * v ≈ λ * v rtol = 1e-8
        @test dot(w, v) ≈ 1 rtol = 1e-12
    end

    @testset "each controller does what it says" begin
        x = state_at(REF, 0.0) + δ
        # x-axis crossing: after the impulse, the x-velocity at the perilune
        # crossing 6.5 revolutions on equals the reference's, within the
        # corrector's tolerance (1e-11) plus integration error.
        u = command(XAxisCrossing(), REF, 0.0, x)
        xc, τc = xz_crossing(x + B_VEL * u, 6.5T)
        @test abs(xc[4] - state_at(REF, 6.5T)[4]) < 1e-10
        # With too few iterations at every horizon the corrector gives up loudly.
        @test_throws ErrorException command(XAxisCrossing(maxiter = 1), REF, 0.0, x)
        # The orbit check accepts the genuine correction and rejects a large burn
        # that leaves the orbit; with no tolerance on the half-period spacing it
        # rejects even the genuine one. The target is the crossing itself, not the
        # nominal 6.5 periods.
        @test same_orbit(XAxisCrossing(), REF, 0.0, x + B_VEL * u, τc)
        @test !same_orbit(XAxisCrossing(), REF, 0.0, x + B_VEL * from_mm_per_s(40_000.0) * normalize(SVector(1.0, -1.0, 0.5)), τc)
        @test !same_orbit(XAxisCrossing(period_tol = 0.0), REF, 0.0, x + B_VEL * u, τc)
        @test !same_orbit(XAxisCrossing(), REF, 0.0, x + B_VEL * u, 0.1T)
        # A converged solution larger than max_dv is rejected at every horizon
        # (here the genuine 3.7 mm/s correction, against a 1 mm/s bound); a
        # 10 mm/s bound accepts it.
        @test_throws ErrorException command(XAxisCrossing(max_dv = from_mm_per_s(1.0)), REF, 0.0, x)
        @test command(XAxisCrossing(max_dv = from_mm_per_s(10.0)), REF, 0.0, x) ≈ u
        # Floquet mode: the impulse removes the unstable coordinate (linear,
        # exact up to round-off).
        uf = command(FloquetMode(), REF, 0.0, x)
        τ = nearest_epoch(REF, x, 0.0)
        _, _, w = unstable_mode(REF, τ)
        @test abs(dot(w, x + B_VEL * uf - state_at(REF, τ))) < 1e-12 * norm(w)
        # The phase-locked variant uses the deviation at the same time.
        us = command(FloquetMode(phase_free = false), REF, 0.0, x)
        _, _, w0 = unstable_mode(REF, 0.0)
        @test abs(dot(w0, x + B_VEL * us - REF.states[1])) < 1e-12 * norm(w0)
        # Linear-quadratic: u = -K δx, and the linearized loop is stable. δx is
        # recovered as x - x_ref, which loses ~1e-16 absolute on components of
        # size ~1e-6, so the comparison is relative 1e-9.
        @test command(LQ, REF, 0.0, x) ≈ -(LQ.gain * δ) rtol = 1e-9
        ρ = maximum(abs, eigvals(Matrix(closed_loop_matrix(LQ, REF))))
        @info "linear-quadratic closed-loop spectral radius per revolution" ρ
        @test ρ < 1
        @test_throws ArgumentError LinearQuadratic(REF, 0.0; horizon = 0, σ_r = 1.0, σ_v = 1.0, σ_u = 1.0)
        @test command(NoControl(), REF, 0.0, x) == zeros(3)
    end

    @testset "no deviation, no ΔV" begin
        # Acceptance: starting exactly on the reference, a year of control costs
        # nothing "to numerical precision". Integration error (~1e-13 per
        # revolution) is amplified by the unstable mode (×2.19 per revolution)
        # and, for x-axis crossing, by the 6.5-revolution horizon; measured totals
        # are below 1.3e-5 mm/s, so the bound is 1e-4 mm/s over 56 revolutions.
        # The orbit stays within 1 cm of the reference (measured 1 mm).
        for (name, c) in CONTROLLERS
            r = simulate_noise_free(REF, c, zeros(6); table = TABLE)
            @test to_mm_per_s(sum(norm, r.dv)) < 1e-4
            @test to_km(maximum(r.distance)) < 1e-5
        end
        # With the 0.15 cm/s minimum maneuver of Davis et al. (AAS 17-269, p. 9)
        # the tiny corrections are skipped, so round-off grows by 2.19 per
        # revolution until a correction exceeds the threshold. The first 20
        # revolutions execute nothing, and the orbit is still kept for the year.
        r = simulate_noise_free(REF, XAxisCrossing(), zeros(6); table = TABLE, threshold = from_mm_per_s(1.5))
        @test all(iszero, r.dv[1:20])
        @test all(u -> iszero(u) || norm(u) >= from_mm_per_s(1.5), r.dv)
        @test to_km(maximum(r.distance)) < 10
    end

    @testset "return from a small deviation and stay for a year" begin
        # Acceptance, from 1 km and 10 mm/s off the reference, over 56
        # revolutions. The brief asks that each controller "returns to the
        # reference and keeps position deviation bounded for one year". Taken
        # literally, only the linear-quadratic controller does that. x-axis
        # crossing and Floquet-mode control remove the unstable component and
        # leave the neutral (centre and family) components alone by design, so
        # they settle on a neighbouring bounded motion about 0.86 km from the
        # reference orbit and drift along it. The tests say exactly that.
        _, _, w0 = unstable_mode(REF, 0.0)
        c0 = dot(w0, δ)
        for (name, c) in CONTROLLERS
            r = simulate_noise_free(REF, c, δ; table = TABLE)
            total = to_mm_per_s(sum(norm, r.dv))
            x = r.final_state
            τ = nearest_epoch(REF, x, 56T)
            _, _, w = unstable_mode(REF, τ)
            unstable_left = abs(dot(w, x - state_at(REF, τ)) / c0)
            @info "noise-free return" name total_mm_s = total first_mm_s = to_mm_per_s(norm(r.dv[1])) max_distance_km = to_km(maximum(r.distance)) final_distance_km = to_km(r.distance[end]) final_time_deviation_km = to_km(r.deviation[end]) unstable_left
            # Bounded, for all three: never more than 10 km from the orbit
            # (measured 3.1 km at most).
            @test to_km(maximum(r.distance)) < 10
            # Settled: the last five revolutions cost under 10% of the first burn
            # (measured 6% for x-axis crossing, which keeps trimming towards a
            # target 6.5 revolutions ahead, and under 0.1% for the other two).
            @test sum(norm, r.dv[end-4:end]) < 0.1 * norm(r.dv[1])
            if name == "linear-quadratic"
                # Returns to the reference, literally: after a year both the
                # distance from the orbit and the deviation at the same time are
                # below 1 m (measured 7e-8 km).
                @test to_km(r.distance[end]) < 1e-3
                @test to_km(r.deviation[end]) < 1e-3
            else
                # The unstable component is removed: under 2% of its initial
                # value is left (measured 1.1% for x-axis crossing, which
                # targets an x-velocity rather than the mode, and 0.01% for
                # Floquet-mode control).
                @test unstable_left < 0.02
                # The neutral components stay: the orbit remains 0.5 to 1 km
                # from the reference (measured 0.86 km), not back on it.
                @test 0.5 < to_km(r.distance[end]) < 1
            end
            # Regression values of this noise-free case (mm/s), to catch changes.
            # x-axis crossing keeps trimming small burns towards a target 6.5
            # revolutions ahead, so its yearly total carries integration
            # round-off amplified over that horizon: 5.911 on Julia 1.12, 5.885
            # on the LTS with its solver versions (0.45%). Pinned to 1%.
            name == "x-axis crossing" && @test total ≈ 5.911 rtol = 1e-2
            name == "Floquet mode" && @test total ≈ 3.762 rtol = 1e-3
            name == "linear-quadratic" && @test total ≈ 26.18 rtol = 1e-3
        end
        # x-axis crossing also leaves a drift along the orbit (about 90 km after a
        # year here).
        rx = simulate_noise_free(REF, XAxisCrossing(), δ; table = TABLE)
        @test to_km(rx.deviation[end]) > 50
        # The phase-locked Floquet variant keeps paying for that drift: 22.6
        # against 3.8 mm/s over the year (6 times; bound 4 times).
        rs = simulate_noise_free(REF, FloquetMode(phase_free = false), δ; table = TABLE)
        @test sum(norm, rs.dv) > 4 * sum(norm, simulate_noise_free(REF, FloquetMode(), δ; table = TABLE).dv)
    end

    @testset "without control the orbit is lost" begin
        # Baseline: the same deviation, no maneuvers. The unstable mode grows by
        # 2.19 per revolution and the spacecraft leaves the NRHO within the year.
        r = simulate_noise_free(REF, NoControl(), δ; table = TABLE)
        @test to_km(maximum(r.distance)) > 1e5
    end
end
