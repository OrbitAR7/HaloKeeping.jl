using OrbitalMechanics: CR3BPSystem, GM_EARTH, GM_MOON

@testset "units" begin
    @testset "system constants" begin
        # μ = GM_moon / (GM_earth + GM_moon), computed independently of the pinned
        # package; equality to rounding (both are the same three-operation formula).
        @test SYSTEM.μ ≈ 4902.800066 / (398600.4418 + 4902.800066) rtol = 1e-15
        @test SYSTEM.μ ≈ GM_MOON / (GM_EARTH + GM_MOON) rtol = 1e-15
        @test length_unit() == 384400.0

        # t* = √(l*³ / (GM₁ + GM₂)): about 4.343 days, the usual Earth-Moon time unit
        @test time_unit() ≈ sqrt(384400.0^3 / (398600.4418 + 4902.800066)) rtol = 1e-15
        @test 4.34 < time_unit() / SECONDS_PER_DAY < 4.35
        # l*/t* ≈ 1.0245 km/s, l*/t*² ≈ 2.73e-6 km/s²
        @test velocity_unit() ≈ length_unit() / time_unit() rtol = 1e-15
        @test 1.024 < velocity_unit() < 1.025
        @test acceleration_unit() ≈ velocity_unit() / time_unit() rtol = 1e-15
    end

    @testset "conversions round-trip" begin
        # Each pair is x -> x·c -> (x·c)/c, so the round trip is exact to a few ulps.
        x = [0.0, 1e-9, 0.25, -3.0, 1e3]
        @test from_km(to_km(x)) ≈ x rtol = 4eps()
        @test from_km_per_s(to_km_per_s(x)) ≈ x rtol = 4eps()
        @test from_mm_per_s(to_mm_per_s(x)) ≈ x rtol = 4eps()
        @test from_days(to_days(x)) ≈ x rtol = 4eps()
        @test to_km(1.0) == length_unit()
        @test to_mm_per_s(1.0) ≈ 1e6 * velocity_unit() rtol = 1e-15
        @test to_days(1.0) ≈ time_unit() / 86400 rtol = 1e-15
        # 1 km/s = 1e6 mm/s
        @test to_mm_per_s(from_km_per_s(1.0)) ≈ 1e6 rtol = 1e-14
    end

    @testset "another system" begin
        # A made-up system with l* = 1, GM₁ + GM₂ = 1, so t* = 1 and every unit is 1.
        sys = CR3BPSystem(0.9, 0.1, 1.0)
        @test time_unit(sys) ≈ 1.0 rtol = 1e-15
        @test to_km(2.5, sys) == 2.5
        @test to_days(86400.0, sys) ≈ 1.0 rtol = 1e-15
        @test synodic_period(sys) ≈ SYNODIC_MONTH_DAYS * 86400 rtol = 1e-15
    end

    @testset "synodic and 9:2 periods" begin
        @test to_days(synodic_period()) ≈ SYNODIC_MONTH_DAYS rtol = 1e-14
        # 9 revolutions in 2 synodic months: 6.5624 days, the value the pinned
        # OrbitalMechanics test suite checks its 9:2 NRHO against (to 1e-4 days).
        @test 9 * nrho_9_2_period() ≈ 2 * synodic_period() rtol = 1e-15
        @test to_days(nrho_9_2_period()) ≈ 6.5624 atol = 1e-4
        # About 1.511 nondimensional units; one year is 55.66 revolutions.
        @test 1.51 < nrho_9_2_period() < 1.52
        @test 55.6 < 365.25 / to_days(nrho_9_2_period()) < 55.7
    end
end
