using HaloKeeping
using Test
import StaticArrays

# Full tier: slow statistical checks (long Monte Carlo runs). CI runs them weekly
# and on manual dispatch:
#   HALOKEEPING_FULL_TESTS=true julia --project=. -e 'using Pkg; Pkg.test()'
const FULL_TESTS = get(ENV, "HALOKEEPING_FULL_TESTS", "false") == "true"
@info "HaloKeeping tests: $(FULL_TESTS ? "full" : "fast") tier, $(Threads.nthreads()) threads"

# The 9:2 NRHO takes several seconds to build, so build it once.
import LiouvilleMixtures
const SEED = LiouvilleMixtures.nrho_9_2(SYSTEM)
const REF = reference_orbit(seed = SEED)

# A fixed deviation for the closed-loop tests: 1 km in position and 10 mm/s in
# velocity along fixed directions. Written out rather than drawn, because
# randn's stream differs between Julia versions and the closed-loop totals are
# pinned as regression values.
const DEVIATION = let r = [0.6, -0.48, 0.64], v = [-0.36, 0.8, 0.48]
    StaticArrays.SVector{6}(vcat(from_km(1.0) * r / sqrt(sum(abs2, r)), from_mm_per_s(10.0) * v / sqrt(sum(abs2, v))))
end

@testset "HaloKeeping" verbose = true begin
    include("test_aqua.jl")
    include("test_units.jl")
    include("test_dynamics.jl")
    include("test_reference.jl")
    include("test_jpl_catalogue.jl")
    include("test_disturbances.jl")
    include("test_control.jl")
    include("test_montecarlo.jl")
    include("test_navigation.jl")
    include("test_lincov.jl")
    include("test_placement.jl")
    include("test_sensitivity.jl")
    FULL_TESTS && include("test_literature_slow.jl")
    FULL_TESTS && include("test_placement_slow.jl")
end
