# One panel for the abstract from the array runs: tissue necrotic against vessels clotted, one curve
# per vessel spacing. Nothing is recomputed here: run scripts/rule_in_array.jl first, once for each
# spacing wanted (no argument for 180 um; 140, 220 and 240 as the first argument for the others).
#
#   julia --project=. scripts/array_figure.jl
#
# Writes figures/abstract_panel_C.svg and prints the numbers plotted. The curves stop at 80% of the
# vessels clotted; beyond that every spacing approaches complete necrosis (the full range is in the
# CSV files and in figures/step3_array_share.svg).
using HemoOS

const RES = joinpath(@__DIR__, "..", "results")
const FIG = joinpath(@__DIR__, "..", "figures")
mkpath(FIG)

"Read a comma-separated file with one header line into a vector of rows of Float64."
function read_csv(path)
    rows = Vector{Vector{Float64}}()
    for (i, line) in enumerate(eachline(path))
        i == 1 && continue
        isempty(strip(line)) && continue
        push!(rows, parse.(Float64, split(line, ',')))
    end
    rows
end

# one hue, light to dark as the vessels get farther apart
runs = ((140, "_140_cv0.7", "#86b6ef"), (180, "", "#3987e5"), (220, "_220_cv0.7", "#1c5cab"), (240, "_240_cv0.7", "#0d366b"))
series = Any[(x = [0.0, 80.0], y = [0.0, 80.0], label = "upper limit", color = "#888888", dash = "6,4")]
notes = Any[]
println("tissue necrotic (%) against vessels clotted (%), means over the draws, up to 80% clotted")
for (spacing, tag, color) in runs
    path = joinpath(RES, "step3_array$(tag).csv")
    if !isfile(path)
        println("  vessels ", spacing, " um apart: no results (", path, " is missing); curve left out")
        continue
    end
    rows = [r for r in read_csv(path) if r[4] <= 80]            # columns: 4 = vessels blocked, 7 = tissue necrotic (means)
    x = [r[4] for r in rows]; y = [r[7] for r in rows]
    push!(series, (x = x, y = y, label = "$(spacing) µm apart", color = color, marker = true))
    push!(notes, (x[end] + 2.5, y[end] - 1.5, "$(spacing) µm"))
    println("  vessels ", spacing, " um apart: ", join((string(round(a, digits = 1), " -> ", round(b, digits = 1)) for (a, b) in zip(x, y)), ", "))
end
length(series) > 1 || error("no array results found: run scripts/rule_in_array.jl first")
# keep the names at the ends of the curves from touching: at least 6 units apart, working down from the top
let order = sortperm([n[2] for n in notes], rev = true)
    for k in 2:length(order)
        above = notes[order[k - 1]]; here = notes[order[k]]
        here[2] > above[2] - 6 && (notes[order[k]] = (here[1], above[2] - 6, here[3]))
    end
end

svg_lines(joinpath(FIG, "abstract_panel_C.svg"), series; notes = notes,
          xlabel = "vessels clotted (%)", ylabel = "tissue necrotic (%)",
          title = "Necrosis after clotting depends on vessel spacing", width = 520, height = 380,
          xlim = (0.0, 94.0), ylim = (0.0, 86.0), legend = :topleft)
println("wrote figures/abstract_panel_C.svg")
