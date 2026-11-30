using LinearAlgebra, StaticArrays
import OrbitalMechanics as OM
import LiouvilleMixtures as LM

# Published check: NASA/JPL Three-Body Periodic Orbits API (version 1.0),
# Earth-Moon, halo family, L2, southern branch, periods 1.49 to 1.53 TU,
# queried 30 Nov 2026 (docs/references.bib, jplperiodicorbits2026):
#   https://ssd-api.jpl.nasa.gov/periodic_orbits.api?sys=earth-moon&family=halo&libr=2&branch=S&periodmin=1.49&periodmax=1.53&periodunits=TU
# All comparisons below use JPL's own mass ratio and are made in nondimensional
# units only: the catalogue's length and time units (389703.264829278 km,
# 382981.289129055 s) differ from this package's (384 400 km and the t* that
# follows from it), so dimensional values are not comparable.
const JPL_MU = 1.215058560962404e-02
const JPL_SYS = OM.CR3BPSystem(JPL_MU, 389703.264829278, 382981.289129055, "Earth-Moon (JPL catalogue)")
# Catalogue rows 8, 9 and 10 of the query (x, y, z, vx, vy, vz, jacobi, period,
# stability). Row 9 is the member nearest this package's 9:2 period.
const JPL_ROWS = (
    (x = SVector(1.0221904025346882e+00, 3.4089044275089142e-27, -1.8221292697303196e-01,
                 -1.7599545591446402e-14, -1.0362395926968587e-01, -3.8370494833129004e-13),
     jacobi = 3.04633273426409, period = 1.5133369412016822, stability = 1.32749246734159),
    (x = SVector(1.0220210834341630e+00, -3.9638274612841937e-27, -1.8209648779790591e-01,
                 -2.0727271973044928e-13, -1.0325542020688042e-01, -3.4507560139418661e-12),
     jacobi = 3.04650084239252, period = 1.5111054628730460, stability = 1.32281454559499),
    (x = SVector(1.0218518717507739e+00, 1.7409508732424042e-28, -1.8197961208783606e-01,
                 2.4343322975258332e-14, -1.0288652303287728e-01, 1.5653890576039999e-13),
     jacobi = 3.04666945444885, period = 1.5088751752777743, stability = 1.31811730084062),
)

@testset "JPL periodic-orbit catalogue" begin
    row = JPL_ROWS[2]

    @testset "catalogue state under this integrator" begin
        # The Jacobi constant of JPL's state, by this package's formula, equals the
        # catalogue value to every printed digit (15 significant: rounding ≤ 5e-15,
        # plus ~1e-15 for evaluating C).
        @test abs(OM.jacobi_constant(row.x, JPL_MU) - row.jacobi) < 1e-14
        # JPL's state closes after JPL's period under Vern9 (measured 1.1e-12).
        # The bound is 1e-11: the catalogue does not publish its own convergence
        # tolerance, so allow an order of magnitude above what is measured.
        @test maximum(abs, propagate(row.x, row.period; sys = JPL_SYS) - row.x) < 1e-11
    end

    @testset "correction from the catalogue state" begin
        # Multiple shooting from JPL's state at JPL's period, with JPL's μ.
        seed = OM.PeriodicOrbit(JPL_SYS, row.x, row.period)
        ref = reference_orbit(sys = JPL_SYS, seed = seed, period = row.period)
        @test ref.period == row.period                         # the period is an input
        # The corrected state stays within 1e-10 of JPL's (measured 3.5e-12), the
        # same bound as the perturbed-patch recovery in test_reference.jl.
        @test maximum(abs, ref.states[1] - row.x) < 1e-10
        # Jacobi constant: measured 1.3e-13 from the catalogue value. The corrected
        # state moves by ~3e-12 and ∂C/∂x is of order one, so C is held to 1e-12,
        # not to the 5e-15 of the printed digits (which JPL's own state meets above).
        @test abs(jacobi_constant(ref) - row.jacobi) < 1e-12
        # Stability index: JPL's documentation says stability requires an index ≤ 1,
        # the convention ν = ½(|λmax| + 1/|λmax|) used here (Davis et al. 2017,
        # eq. 1), not |λmax| (≈ 2.19, which would fail by far). Measured 2.5e-12;
        # bound 1e-10, the relative integration error of the monodromy matrix
        # (test_reference.jl).
        @test abs(stability_index(ref) - row.stability) < 1e-10
    end

    @testset "this package's 9:2 orbit lies on the catalogue family" begin
        # Quadratic interpolation of the catalogue's Jacobi constant in period
        # (rows 8 to 10) at this package's 9:2 period. Rows are 2.2e-3 TU apart and
        # the third difference of C is ~1e-9, so interpolation error is below 1e-9;
        # the mass ratios differ by 1.5e-9, which moves C by less than that. Bound
        # 1e-8. (The 7e-6 gap between REF's C and row 9 is the period difference,
        # 9.4e-5 TU, not the mass ratio.)
        T = REF.period
        Ts = [r.period for r in JPL_ROWS]
        Cs = [r.jacobi for r in JPL_ROWS]
        ℓ(k) = prod((T - Ts[j]) / (Ts[k] - Ts[j]) for j in 1:3 if j != k)
        C_interp = sum(Cs[k] * ℓ(k) for k in 1:3)
        @test min(Ts...) < T < max(Ts...)
        @test abs(jacobi_constant(REF) - C_interp) < 1e-8
        νs = [r.stability for r in JPL_ROWS]
        ν_interp = sum(νs[k] * ℓ(k) for k in 1:3)
        @test abs(stability_index(REF) - ν_interp) < 1e-7
    end

    @testset "the 9:2 member depends on the time unit" begin
        # The resonance fixes the period in days; the nondimensional period, and so
        # the orbit, depends on t*. With JPL's units the 9:2 member is a different
        # orbit (perilune about 2936 km, ν ≈ 1.256) from the one with this package's
        # units (3249 km, ν ≈ 1.323). Regression values, recorded to explain why
        # published 9:2 perilune radii differ (3233 km in Davis et al. 2017).
        o = LM.nrho_9_2(JPL_SYS)
        @test o.period ≈ 1.480457 atol = 1e-6
        @test OM.secondary_distance_range(o)[1] * JPL_SYS.l_star ≈ 2936.1 atol = 0.1
        @test OM.stability_index(o) ≈ 1.2564 atol = 1e-4
    end
end
