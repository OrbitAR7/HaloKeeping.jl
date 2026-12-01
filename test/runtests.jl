using HaloKeeping
using Test

# Full tier: slow statistical checks (long Monte Carlo runs). CI runs them weekly
# and on manual dispatch:
#   HALOKEEPING_FULL_TESTS=true julia --project=. -e 'using Pkg; Pkg.test()'
const FULL_TESTS = get(ENV, "HALOKEEPING_FULL_TESTS", "false") == "true"
@info "HaloKeeping tests: $(FULL_TESTS ? "full" : "fast") tier, $(Threads.nthreads()) threads"

# The 9:2 NRHO takes several seconds to build, so build it once.
import LiouvilleMixtures
const SEED = LiouvilleMixtures.nrho_9_2(SYSTEM)
const REF = reference_orbit(seed = SEED)

@testset "HaloKeeping" verbose = true begin
    include("test_aqua.jl")
    include("test_units.jl")
    include("test_dynamics.jl")
    include("test_reference.jl")
    include("test_jpl_catalogue.jl")
    include("test_disturbances.jl")
    include("test_control.jl")
    include("test_montecarlo.jl")
    FULL_TESTS && include("test_literature_slow.jl")
end
