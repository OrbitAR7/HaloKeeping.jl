using HaloKeeping
using Test

# Full tier: slow statistical checks (long Monte Carlo runs). CI runs them weekly
# and on manual dispatch:
#   HALOKEEPING_FULL_TESTS=true julia --project=. -e 'using Pkg; Pkg.test()'
const FULL_TESTS = get(ENV, "HALOKEEPING_FULL_TESTS", "false") == "true"
@info "HaloKeeping tests: $(FULL_TESTS ? "full" : "fast") tier, $(Threads.nthreads()) threads"

@testset "HaloKeeping" verbose = true begin
    include("test_aqua.jl")
    include("test_units.jl")
end
