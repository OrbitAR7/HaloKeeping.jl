# Regenerate every result and results/summary.md from a clean checkout:
#
#   julia --project=scripts -e 'using Pkg; Pkg.instantiate()'
#   julia --project=scripts -t auto scripts/reproduce_all.jl
#
# Each script can also be run on its own. Long Monte Carlo runs checkpoint to
# scripts/checkpoints/ and resume when rerun.

const SCRIPTS = ["literature_comparison.jl", "high_navigation_check.jl", "linear_covariance.jl",
                 "controller_comparison.jl", "filter_in_the_loop.jl", "burn_phase_linear.jl", "linearity_along_orbit.jl",
                 "attribution.jl", "placement.jl", "figures.jl"]

for s in SCRIPTS
    @info "running $s"
    t = @elapsed include(joinpath(@__DIR__, s))
    @info "finished $s in $(round(t; digits = 1)) s"
end
