using Aqua

@testset "package hygiene (Aqua)" begin
    # Method ambiguities, unbound type parameters, undefined exports, stale
    # dependencies, missing [compat] entries and type piracy.
    Aqua.test_all(HaloKeeping)
end
