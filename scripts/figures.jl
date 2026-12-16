# Figures for the README, drawn from the result tables in results/rows/, so every
# plotted number is one that appears in results/summary.md. Run after the
# experiment scripts:
#
#   julia --project=scripts scripts/figures.jl
#
# Writes PNG and PDF files to results/figures/.

using CairoMakie
using Printf

const ROOT = normpath(joinpath(@__DIR__, ".."))
const ROWS = joinpath(ROOT, "results", "rows")
const FIGS = joinpath(ROOT, "results", "figures")
mkpath(FIGS)

# Okabe-Ito colours, distinguishable with the common forms of colour blindness;
# markers and line styles also differ, so the figures read in greyscale.
const BLUE, VERMILION, GREEN, PURPLE, ORANGE, BLACK =
    colorant"#0072B2", colorant"#D55E00", colorant"#009E73", colorant"#CC79A7", colorant"#E69F00", colorant"#000000"

set_theme!(Theme(fontsize = 13, Axis = (xgridvisible = false, ygridstyle = :dot, ygridcolor = (:black, 0.15))))

# -----------------------------------------------------------------------------
# Reading the markdown tables
# -----------------------------------------------------------------------------

"""Rows of the markdown table whose header line starts with `header`, in the
part of `file` after the line `after` (if given), as Dicts keyed by column."""
function read_table(file, header; after = nothing)
    lines = readlines(joinpath(ROWS, file))
    start = after === nothing ? 1 : findfirst(l -> startswith(l, after), lines)
    start === nothing && error("$file: no line starting with $after")
    h = findnext(l -> startswith(l, header), lines, start)
    h === nothing && error("$file: no table starting with $header")
    cells(l) = strip.(split(strip(l), "|")[2:end-1])
    cols = cells(lines[h])
    out = Dict{String,String}[]
    for l in lines[h+2:end]
        startswith(l, "|") || break
        push!(out, Dict(zip(cols, cells(l))))
    end
    return out
end

"`\"0.350 [0.348, 0.353]\"` → (0.350, 0.348, 0.353)"
function ci(s)
    m = match(r"^([-\d.eE+]+)\s*\[([-\d.eE+]+),\s*([-\d.eE+]+)\]", s)
    m === nothing && error("not a value with an interval: $s")
    return parse.(Float64, (m[1], m[2], m[3]))
end

num(s) = parse(Float64, first(split(s)))

# -----------------------------------------------------------------------------
# Annual ΔV by controller and error set
# -----------------------------------------------------------------------------

function controller_figure()
    rows = read_table("controller_distributions.md", "| error set | controller")
    sets = unique(r["error set"] for r in rows)
    ctrls = unique(r["controller"] for r in rows)
    lit = read_table("literature_comparison.md", "| navigation |")
    davis = Dict{String,Tuple{Float64,Float64}}()
    vector = Dict{String,Any}()     # x-axis crossing in Davis's setup, errors read as vector length
    for r in lit
        r["navigation mode"] == "truth displaced (paper)" || continue
        r["fixed execution error"] == "Gaussian, 0.1 mm/s per axis" || continue
        key = startswith(r["navigation"], "low") ? sets[1] : sets[2]
        m = match(r"([\d.]+) \(([\d.]+)\)", r["Davis mean (σ)"])
        davis[key] = (parse(Float64, m[1]), parse(Float64, m[2]))
        if r["reading of navigation 3σ"] == "3σ of the vector length"
            vector[key] = (mean = ci(r["mean [95% CI]"]), p99 = ci(r["p99 [95% CI]"])[1])
        end
    end

    labels = ["Davis 2017 low\n(1 km, 1 cm/s)", "Davis 2017 medium\n(10 km, 10 cm/s)", "Davis 2022 Gateway\nbaseline"]
    colours = [BLUE, GREEN, VERMILION, PURPLE]
    markers = [:circle, :rect, :utriangle, :diamond]
    fig = Figure(size = (820, 460))
    ax = Axis(fig[1, 1]; yscale = log10, ylabel = "annual ΔV (m/s per year)",
              xticks = (1:length(sets), labels), yticks = [0.2, 0.3, 0.5, 1, 2, 3, 5],
              ytickformat = vs -> [@sprintf("%g", v) for v in vs],
              title = "Annual stationkeeping ΔV on the 9:2 NRHO, 1000 trials per case")
    off = range(-0.27, 0.27; length = length(ctrls))
    for (j, c) in enumerate(ctrls), (i, s) in enumerate(sets)
        r = only(filter(x -> x["error set"] == s && x["controller"] == c, rows))
        m, lo, hi = ci(r["mean [95% CI]"])
        p = ci(r["p99 [95% CI]"])[1]
        x = i + off[j]
        rangebars!(ax, [x], [lo], [hi]; color = colours[j], whiskerwidth = 6)
        scatter!(ax, [x], [m]; color = colours[j], marker = markers[j], markersize = 11,
                 label = i == 1 ? c : nothing)
        scatter!(ax, [x], [p]; color = :white, strokecolor = colours[j], strokewidth = 1.5,
                 marker = markers[j], markersize = 9)
    end
    for (i, s) in enumerate(sets)
        haskey(davis, s) || continue
        d, σ = davis[s]
        x = i + 0.40
        rangebars!(ax, [x], [d - σ], [d + σ]; color = BLACK, whiskerwidth = 6)
        scatter!(ax, [x], [d]; color = BLACK, marker = :star5, markersize = 13,
                 label = i == 1 ? "Davis et al. 2017, Table 7 (mean ± σ)" : nothing)
        v = vector[s]
        xv = i + 0.52
        rangebars!(ax, [xv], [v.mean[2]], [v.mean[3]]; color = BLACK, whiskerwidth = 6)
        scatter!(ax, [xv], [v.mean[1]]; color = :gray45, strokecolor = BLACK, strokewidth = 1.2,
                 marker = :hexagon, markersize = 12,
                 label = i == 1 ? "x-axis crossing, Davis setup with SRP, errors read as vector length" : nothing)
        scatter!(ax, [xv], [v.p99]; color = :white, strokecolor = BLACK, strokewidth = 1.5,
                 marker = :hexagon, markersize = 10)
    end
    scatter!(ax, [NaN], [NaN]; color = :white, strokecolor = :gray30, strokewidth = 1.5, label = "99th percentile (open)")
    axislegend(ax; position = :lt, framevisible = false, labelsize = 11, rowgap = 0)
    xlims!(ax, 0.5, length(sets) + 0.62)
    save(joinpath(FIGS, "annual_dv_by_controller.png"), fig; px_per_unit = 2)
    save(joinpath(FIGS, "annual_dv_by_controller.pdf"), fig)
end

# -----------------------------------------------------------------------------
# Linear covariance analysis against Monte Carlo, by dispersion size
# -----------------------------------------------------------------------------

function lincov_size_figure()
    rows = read_table("linear_covariance_validation.md", "| s |")
    s = [num(r["s"]) for r in rows]
    mean_ratio = [ci(r["Monte Carlo / linear"]) for r in rows]
    p99 = [ci(r["Monte Carlo p99 [95% CI]"]) ./ num(r["linear p99"]) for r in rows]
    fig = Figure(size = (620, 400))
    ax = Axis(fig[1, 1]; xscale = log10, xlabel = "navigation and insertion error s, in multiples of Davis et al.'s low level",
              ylabel = "Monte Carlo / linear prediction", xticks = (s, [@sprintf("%g", v) for v in s]),
              title = "Linear covariance analysis against 1000-trial Monte Carlo")
    band!(ax, [0.07, 14], [0.9, 0.9], [1.1, 1.1]; color = (:gray, 0.15))
    hlines!(ax, [1.0]; color = :gray40, linestyle = :dash)
    for (vals, col, mk, ls, lab) in ((mean_ratio, BLUE, :circle, :solid, "mean annual ΔV"),
                                     (p99, VERMILION, :utriangle, :dash, "99th percentile"))
        lines!(ax, s, first.(vals); color = col, linestyle = ls)
        rangebars!(ax, s, getindex.(vals, 2), getindex.(vals, 3); color = col, whiskerwidth = 6)
        scatter!(ax, s, first.(vals); color = col, marker = mk, markersize = 10, label = lab)
    end
    text!(ax, 0.08, 1.085; text = "±10%", fontsize = 11, color = :gray30)
    xlims!(ax, 0.07, 14)
    axislegend(ax; position = :lt, framevisible = false)
    save(joinpath(FIGS, "linear_vs_monte_carlo_by_size.png"), fig; px_per_unit = 2)
    save(joinpath(FIGS, "linear_vs_monte_carlo_by_size.pdf"), fig)
end

# -----------------------------------------------------------------------------
# Linearity along the orbit
# -----------------------------------------------------------------------------

function along_orbit_figure()
    fig = Figure(size = (980, 430))
    full = Axis(fig[1, 1]; xlabel = "phase after apolune (fraction of the period)",
                ylabel = "RMS spread: Monte Carlo / linear", title = "one revolution")
    zoom = Axis(fig[1, 2]; xlabel = "phase after apolune", title = "around perilune")
    styles = Dict(1.0 => (GREEN, :circle), 3.0 => (BLUE, :rect), 5.0 => (ORANGE, :diamond),
                  7.0 => (PURPLE, :xcross), 10.0 => (VERMILION, :utriangle))
    for ax in (full, zoom)
        vlines!(ax, [0.5]; color = :gray60, linestyle = :dot)
        hlines!(ax, [1.0]; color = :gray40, linestyle = :dash)
    end
    text!(full, 0.51, 1.06; text = "perilune", fontsize = 11, color = :gray30)
    for s in (1.0, 3.0, 5.0, 7.0, 10.0)
        rows = read_table("linearity_along_orbit.md", "| phase |"; after = @sprintf("**s = %.0f.**", s))
        ph = [num(r["phase"]) for r in rows]
        col, mk = styles[s]
        v = [num(r["MC/linear v"]) for r in rows]
        p = [num(r["MC/linear r"]) for r in rows]
        for (ax, sel) in ((full, trues(length(ph))), (zoom, 0.45 .<= ph .<= 0.55))
            scatterlines!(ax, ph[sel], v[sel]; color = col, marker = mk, markersize = 6,
                          label = ax === full ? @sprintf("s = %g, velocity", s) : nothing)
            s in (1.0, 3.0, 10.0) && lines!(ax, ph[sel], p[sel]; color = col, linestyle = :dash,
                                            label = ax === full ? @sprintf("s = %g, position", s) : nothing)
            if s == 10.0
                so = [num(r["2nd/linear v"]) for r in rows]
                lines!(ax, ph[sel], so[sel]; color = BLACK, linestyle = :dot,
                       label = ax === full ? "s = 10, velocity, second order" : nothing)
            end
        end
    end
    xlims!(full, 0, 1.02)
    xlims!(zoom, 0.45, 0.55)
    linkyaxes!(full, zoom)
    Legend(fig[1, 3], full, "s = navigation and insertion error,\nin multiples of Davis et al.'s\nlow level";
           framevisible = false, labelsize = 11, titlesize = 11, titlefont = :regular)
    Label(fig[0, 1:2], "Where linear propagation of the dispersion departs along the orbit"; font = :bold)
    save(joinpath(FIGS, "linearity_along_orbit.png"), fig; px_per_unit = 2)
    save(joinpath(FIGS, "linearity_along_orbit.pdf"), fig)
end

# -----------------------------------------------------------------------------
# Filter in the loop against injected navigation error
# -----------------------------------------------------------------------------

function filter_figure()
    rows = read_table("filter_annual_dv.md", "| navigation | trials")
    kind(name) = startswith(name, "EKF") || startswith(name, "UKF") ? 1 :
                 occursin("average covariance", name) ? 2 :
                 occursin("isotropic", name) ? 3 : 4
    colours = [BLUE, GREEN, ORANGE, BLACK]
    markers = [:circle, :rect, :diamond, :star5]
    kinds = ["filter in the loop", "injected, the filter's average covariance",
             "injected, isotropic of the same size", "injected, Davis et al. 2022 (displaces the spacecraft)"]
    short(name) = replace(name, "three 8-hour passes per revolution" => "three passes",
                          "the filter's average covariance" => "filter's covariance",
                          "isotropic of the same size" => "isotropic",
                          "pre-maneuver desaturation before the last pass" => "desaturation before the last pass",
                          r"Davis et al. 2022 \(.*" => "Davis et al. 2022")
    n = length(rows)
    fig = Figure(size = (900, 120 + 32n))
    ax = Axis(fig[1, 1]; xlabel = "annual ΔV (m/s per year)", yreversed = true,
              yticks = (1:n, [short(r["navigation"]) for r in rows]), ygridvisible = false, xgridvisible = true,
              xgridstyle = :dot, xgridcolor = (:black, 0.15),
              title = "Filter in the loop against injected navigation error, 1000 trials per case (UKF 200)")
    seen = falses(4)
    for (i, r) in enumerate(rows)
        k = kind(r["navigation"])
        m, lo, hi = ci(r["mean [95% CI]"])
        p = ci(r["p99 [95% CI]"])[1]
        rangebars!(ax, [i], [lo], [hi]; direction = :x, color = colours[k], whiskerwidth = 6)
        scatter!(ax, [m], [i]; color = colours[k], marker = markers[k], markersize = 11,
                 label = seen[k] ? nothing : kinds[k])
        scatter!(ax, [p], [i]; color = :white, strokecolor = colours[k], strokewidth = 1.5,
                 marker = markers[k], markersize = 9)
        seen[k] = true
    end
    scatter!(ax, [NaN], [NaN]; color = :white, strokecolor = :gray30, strokewidth = 1.5, label = "99th percentile (open)")
    Legend(fig[2, 1], ax; framevisible = false, labelsize = 11, nbanks = 3, orientation = :horizontal)
    save(joinpath(FIGS, "filter_vs_injected.png"), fig; px_per_unit = 2)
    save(joinpath(FIGS, "filter_vs_injected.pdf"), fig)
end

# -----------------------------------------------------------------------------
# Attribution: budget by source and Sobol indices
# -----------------------------------------------------------------------------

function attribution_figure()
    bud = read_table("attribution_budget.md", "| source | linear mean")
    filter!(r -> r["source"] != "all together", bud)
    sob_mean = read_table("attribution_sobol.md", "| error level | S₁"; after = "**mean annual")
    sob_p99 = read_table("attribution_sobol.md", "| error level | S₁"; after = "**99th-percentile")
    fig = Figure(size = (1000, 400))
    n = length(bud)
    tk = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0]
    ax1 = Axis(fig[1, 1]; xscale = log10, xticks = (tk, string.(tk)),
               xlabel = "mean annual ΔV with that source alone (m/s per year)",
               yreversed = true, yticks = (1:n, [r["source"] for r in bud]), ygridvisible = false,
               xgridvisible = true, xgridstyle = :dot, xgridcolor = (:black, 0.15),
               title = "Gateway baseline, x-axis crossing: each source alone")
    for (i, r) in enumerate(bud)
        m, lo, hi = ci(r["Monte Carlo mean [95% CI]"])
        rangebars!(ax1, [i], [lo], [hi]; direction = :x, color = BLUE, whiskerwidth = 6)
        scatter!(ax1, [m], [i]; color = BLUE, marker = :circle, markersize = 11,
                 label = i == 1 ? "Monte Carlo, 1000 trials" : nothing)
        scatter!(ax1, [num(r["linear mean"])], [i]; color = :transparent, strokecolor = VERMILION, strokewidth = 1.5,
                 marker = :diamond, markersize = 15, label = i == 1 ? "linear covariance analysis" : nothing)
    end
    axislegend(ax1; position = :rt, framevisible = false, labelsize = 11)
    k = length(sob_mean)
    ax2 = Axis(fig[1, 2]; xlabel = "total Sobol index S_T", yreversed = true,
               yticks = (1:k, [r["error level"] for r in sob_mean]), ygridvisible = false,
               xgridvisible = true, xgridstyle = :dot, xgridcolor = (:black, 0.15), limits = ((-0.02, 1.02), nothing),
               title = "Error levels varied over the published ranges")
    for (rows, dy, colour, marker, label) in ((sob_mean, -0.15, BLUE, :circle, "mean"),
                                               (sob_p99, 0.15, GREEN, :rect, "99th percentile"))
        for (i, r) in enumerate(rows)
            m, lo, hi = ci(r["S_T [95% CI]"])
            rangebars!(ax2, [i + dy], [lo], [hi]; direction = :x, color = colour, whiskerwidth = 5)
            scatter!(ax2, [m], [i + dy]; color = colour, marker, markersize = 9, label = i == 1 ? label : nothing)
        end
    end
    axislegend(ax2; position = :rt, framevisible = false, labelsize = 11)
    save(joinpath(FIGS, "attribution.png"), fig; px_per_unit = 2)
    save(joinpath(FIGS, "attribution.pdf"), fig)
end

controller_figure()
lincov_size_figure()
along_orbit_figure()
filter_figure()
attribution_figure()
@info "figures written" dir = FIGS files = readdir(FIGS)
