# Try the cell model yourself: block some vessels of a small array and watch what happens.
#
#   julia --project=. scripts/cells_try.jl                      (240 um apart, 7 vessels blocked, 10 days)
#   julia --project=. scripts/cells_try.jl 300 7 10             (spacing in um, vessels blocked, days)
#   julia --project=. scripts/cells_try.jl 240 7 10 1.0         (last number: oxygen use of low-oxygen cells,
#                                                                1.0 = they keep the full rate; the model's value is 0.2)
#   julia --project=. scripts/cells_try.jl 240 7 10 0.2 24      (fifth number: hours the switch to the low-oxygen
#                                                                state takes; anoxia then kills cells in either state)
#
# The array has 19 vessels. The blocked ones are the central vessel and its nearest neighbours.
# Writes figures/cells_try_start.svg, cells_try_end.svg and cells_try.html (open the last one in a browser:
# it plays the whole run back), and appends one line to results/cells_try_runs.csv.
using HemoOS

const FIG = joinpath(@__DIR__, "..", "figures")
const OUT = joinpath(@__DIR__, "..", "results")
mkpath(FIG); mkpath(OUT)
const um = 1e-6
const day = 86400.0
r1(x) = round(x, digits = 1)

spacing_um = length(ARGS) >= 1 ? parse(Float64, ARGS[1]) : 240.0
nblock = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 7
ndays = length(ARGS) >= 3 ? parse(Float64, ARGS[3]) : 10.0
use_h = length(ARGS) >= 4 ? parse(Float64, ARGS[4]) : 0.2
switch_h = length(ARGS) >= 5 ? parse(Float64, ARGS[5]) : NaN      # not given: the model as published (1 h, only switched cells die)
(100 <= spacing_um <= 400) || error("spacing must lie between 100 and 400 um")
(0 <= nblock <= 19) || error("the array has 19 vessels: block between 0 and 19 of them")
(0 < ndays <= 60) || error("days must lie between 0 and 60")
(0 <= use_h <= 1) || error("the oxygen use of low-oxygen cells must lie between 0 and 1")
(isnan(switch_h) || 0.2 <= switch_h <= 240) || error("the switch time must lie between 0.2 and 240 hours")

tissue = OxygenTissue()
model = isnan(switch_h) ? CellModel(use_h = use_h) : CellModel(use_h = use_h, tau_nh = switch_h * 3600, death_needs_switch = false)
geom = hex_vessels(spacing_um * um; rings = 2, h = 4um)
centre = geom.vessels[1]
order = sortperm([hypot(v.x - centre.x, v.y - centre.y) for v in geom.vessels])
blocked = falses(length(geom.vessels)); blocked[order[1:nblock]] .= true
vessels = [blocked[k] ? with_open(v, false) : v for (k, v) in enumerate(geom.vessels)]

println("HemoOS Step 5: ", nblock, " of 19 vessels blocked, ", r1(spacing_um), " um apart; low-oxygen cells use ", use_h, " of the full oxygen rate")
isnan(switch_h) || println("variant: the switch to the low-oxygen state takes ", r1(switch_h), " h, and anoxia kills cells in either state")
G = cell_grid(geom.slice, vessels; domain = geom.domain)
st = tissue_cells(G)
settle_oxygen!(st, model, tissue, G; cold = true, tol = 1e-6)
s0 = cell_summary(st, tissue, G)
println("at the moment the vessels block: ", r1(100 * s0.anoxic), "% of the tissue is below ", tissue.P_necrosis, " mmHg (the Step 3 \"necrotic\" label), ",
        r1(100 * s0.low_oxygen), "% below ", tissue.P_hypoxia, " mmHg")
svg_cells(joinpath(FIG, "cells_try_start.svg"), G, cell_snapshot(st), tissue; vessels = vessels, title = "Living cells when the vessels block")
t0 = time()
out = advance!(st, model, tissue, G, ndays * day; dt = 300.0, oxygen_tol = 1e-4, record_every = day / 8, snapshot_every = ndays * day / 60)
println("ran ", r1(ndays), " days in ", round(Int, time() - t0), " s")
println()
println("  day    living %   in the low-oxygen state %   dead %   mostly-dead tissue %   below ", tissue.P_necrosis, " mmHg %")
for d in (0.0, 0.25, 0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0, 14.0, 21.0, 30.0, 45.0, 60.0)
    d > ndays + 1e-9 && break
    r = out.history[findfirst(q -> q[1] >= d * day - 1, out.history)]
    println("  ", rpad(d, 6), " ", rpad(r1(100 * r[2]), 10), " ", rpad(r1(100 * r[3]), 27), " ", rpad(r1(100 * r[4]), 8), " ", rpad(r1(100 * r[5]), 22), " ", r1(100 * r[7]))
end
last = out.history[end]
println()
println("after ", r1(ndays), " days ", r1(100 * last[4]), "% of the tissue is dead; the Step 3 label said ", r1(100 * s0.anoxic), "%")
svg_cells(joinpath(FIG, "cells_try_end.svg"), G, cell_snapshot(st), tissue; vessels = vessels, title = "Living cells after $(r1(ndays)) days")
cells_movie(joinpath(FIG, "cells_try.html"), out.snapshots, G, tissue; vessels = vessels, history = out.history,
            title = "Tissue after $(nblock) of 19 vessels block",
            subtitle = "Vessels $(r1(spacing_um)) µm apart. Low-oxygen cells use $(use_h) of the full oxygen rate" *
                       (isnan(switch_h) ? "" : "; the switch takes $(r1(switch_h)) h and anoxia kills cells in either state") *
                       ". Cell model of Martinez-Gonzalez et al. (2012) on the HemoOS oxygen map.",
            notes = "A model run, not a measurement. Dead tissue is drawn where more than half of what is there is dead.")
println("wrote figures/cells_try_start.svg, cells_try_end.svg and cells_try.html")
runs = joinpath(OUT, "cells_try_runs.csv")
header = "spacing_um,vessels_blocked,days,oxygen_use_of_low_oxygen_cells,switch_hours_variant,label_below_0p7_pct,dead_pct_end,mostly_dead_tissue_pct_end"
if isfile(runs)
    first(eachline(runs)) == header || error("results/cells_try_runs.csv has another header: move it away and run again")
else
    open(io -> println(io, header), runs, "w")
end
open(io -> println(io, join((spacing_um, nblock, ndays, use_h, isnan(switch_h) ? "as published" : switch_h, 100 * s0.anoxic, 100 * last[4], 100 * last[5]), ",")), runs, "a")
