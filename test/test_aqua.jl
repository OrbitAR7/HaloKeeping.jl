using Aqua

@testset "package hygiene (Aqua)" begin
    # Method ambiguities, unbound type parameters, undefined exports, stale
    # dependencies, missing [compat] entries and type piracy.
    # EstimationToolkit is not used yet. It is listed (pinned) because
    # LiouvilleMixtures depends on it and Julia does not follow a dependency's
    # own [sources]; it becomes a direct dependency with the navigation filter.
    Aqua.test_all(HaloKeeping; stale_deps = (ignore = [:EstimationToolkit],))
end
