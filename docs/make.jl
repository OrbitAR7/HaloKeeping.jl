using Documenter
using HaloKeeping

makedocs(;
    sitename = "HaloKeeping.jl",
    modules = [HaloKeeping],
    format = Documenter.HTML(prettyurls = get(ENV, "CI", nothing) == "true", edit_link = nothing, repolink = nothing,
                             size_threshold_warn = 200 * 2^10),
    pages = ["Home" => "index.md", "Derivations" => "derivations.md", "API" => "api.md"],
    remotes = nothing,   # no public remote yet; set when the repository is published
    checkdocs = :exports,
)
