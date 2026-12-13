# Try the loop yourself: one array of vessels, one draw of the shear rates.
#
#   julia --project=. scripts/loop_try.jl                   (220 um apart, 350 um of TF, gain 2, own territory, draw 7)
#   julia --project=. scripts/loop_try.jl 220 350 2 200 5   (spacing in um, TF length at the start in um, gain,
#                                                            reach of a vessel's zone in um (0 = its own territory),
#                                                            which of the 16 draws of the shear rates)
#
# Low oxygen raises tissue factor (src/loop.jl): a working vessel exposes TF over a length
# L0 (1 + gain h), where h is the share of the tissue in its zone that is below 7 mmHg. The script
# prints the rounds of the loop, writes figures/loop_try_first.svg and loop_try_end.svg (the oxygen
# map with the blocked vessels, before and after) and adds a line to results/loop_try_runs.csv.
#
# The rule of Step 2 is read from results/step6_rule.csv when scripts/step6.jl has written it.
# Otherwise it is computed here first, which takes a minute or two.
using HemoOS

const FIG = joinpath(@__DIR__, "..", "figures")
const OUT = joinpath(@__DIR__, "..", "results")
mkpath(FIG); mkpath(OUT)
const um = 1e-6
r1(x) = round(x, digits = 1)

spacing_um = length(ARGS) >= 1 ? parse(Float64, ARGS[1]) : 220.0
tf_um = length(ARGS) >= 2 ? parse(Float64, ARGS[2]) : 350.0
gain = length(ARGS) >= 3 ? parse(Float64, ARGS[3]) : 2.0
reach_um = length(ARGS) >= 4 ? parse(Float64, ARGS[4]) : 0.0
draw = length(ARGS) >= 5 ? parse(Int, ARGS[5]) : 7
(100 <= spacing_um <= 400) || error("spacing must lie between 100 and 400 um")
(10 <= tf_um <= 2000) || error("the TF length must lie between 10 and 2000 um")
(0 <= gain <= 100) || error("the gain must lie between 0 and 100")
(reach_um == 0 || 20 <= reach_um <= 1000) || error("the reach must be 0 (own territory) or lie between 20 and 1000 um")
(1 <= draw <= 16) || error("there are 16 draws: choose 1 to 16")

# the rule of Step 2 for a 20 um vessel
rule_file = joinpath(OUT, "step6_rule.csv")
if isfile(rule_file)
    rows = [split(l, ",") for l in readlines(rule_file)[2:end] if !isempty(strip(l))]
    lengths = [parse(Float64, r[1]) for r in rows]; thresholds = [parse(Float64, r[2]) for r in rows]
else
    println("computing the rule of Step 2 (a minute or two; scripts/step6.jl saves it for next time) ...")
    clot = SurfaceClotting()
    lengths = [100.0, 200.0, 400.0, 800.0]
    thresholds = zeros(4)
    Threads.@threads for k in 1:4
        thresholds[k] = switch_shear(clot, lengths[k] * um; lo = 2.0, hi = 2000.0, tol = 0.002, H = 20um, dy = 1e-6).gamma_crit
    end
end
rule = rule_from_table(lengths .* um, thresholds)

# the shear rates: the generator and the draws of scripts/rule_in_array.jl
mutable struct Lcg; state::UInt64; end
function uniform!(g::Lcg)
    g.state = g.state * 0x5851f42d4c957f2d + 0x14057b7ef767814f
    ((g.state >> 11) + 0.5) / 9007199254740992.0
end
normal!(g::Lcg) = sqrt(-2 * log(uniform!(g))) * cos(2pi * uniform!(g))
sigma = sqrt(log(1 + 0.7^2))
mu = log(77.0) - sigma^2 / 2
generator = Lcg(UInt64(20261115))
for _ in 1:20
    uniform!(generator)
end
rings = spacing_um < 160 ? 4 : 3
nv = 1 + 3 * rings * (rings + 1)
all_draws = [[exp(mu + sigma * normal!(generator)) for _ in 1:61][1:nv] for p in 1:16]

tissue = OxygenTissue()
geom = hex_vessels(spacing_um * um; rings = rings, h = 4um)
centre = geom.vessels[1]
inner = [hypot(v.x - centre.x, v.y - centre.y) <= 2.05 * spacing_um * um for v in geom.vessels]
vessels = [MicroVessel(x = v.x, y = v.y, radius = v.radius, shear = all_draws[draw][k]) for (k, v) in enumerate(geom.vessels)]
territory = vessel_zones(geom.slice, vessels; domain = geom.domain)
zones = reach_um == 0 ? territory : vessel_zones(geom.slice, vessels; domain = geom.domain, reach = reach_um * um)
scored = reduce(vcat, territory[inner])

println("HemoOS Step 6: ", nv, " vessels ", r1(spacing_um), " um apart, ", r1(tf_um), " um of TF at the start, gain ", gain, ", zone: ",
        reach_um == 0 ? "own territory" : "within $(r1(reach_um)) um", ", draw ", draw)
println("coagulation starts below ", r1(rule(tf_um * um)), " 1/s at the start; the shear rates of this draw run from ", r1(minimum(all_draws[draw])), " to ", r1(maximum(all_draws[draw])), " 1/s")
tf_um < 100 && println("note: the rule of Step 2 was computed for 100 to 800 um of TF; below 100 um the threshold is read off a straight line continued beyond the table")
tf_um * (1 + gain) > 1600 && println("note: with this gain the TF length can reach ", r1(tf_um * (1 + gain)), " um; the straight line of the rule was checked up to 1600 um only")
spacing_um >= 235 && println("note: with vessels this far apart part of the tissue is at or below 7 mmHg before any clot on this grid, so TF is raised from the start (refs/step6_notes.md, limitation 10)")
t0 = time()
o = tf_loop(tissue, geom.slice, vessels, rule; L0 = tf_um * um, gain = gain, domain = geom.domain, zones = zones, tol = 1e-5)
println("ran in ", round(Int, time() - t0), " s")
println()
println("  round   vessels blocked (of ", nv, ")   tissue below 7 mmHg %   tissue below 0.7 mmHg %")
for r in o.history
    println("  ", rpad(r.round, 7), " ", rpad(r.blocked, 26), " ", rpad(r1(100 * r.hypoxic_tissue), 23), " ", r1(100 * r.anoxic_tissue))
end
share(P, level) = 100 * count(i -> P[i] < level, scored) / length(scored)
first_pct = 100 * count(o.first_blocked .& inner) / 19
last_pct = 100 * count(o.blocked .& inner) / 19
println()
println("of the 19 scored vessels ", r1(first_pct), "% were blocked at first and ", r1(last_pct), "% in the end, after ", o.rounds, o.rounds == 1 ? " more round" : " more rounds")
println("scored tissue below 0.7 mmHg: ", r1(share(o.P_first, tissue.P_necrosis)), "% at first, ", r1(share(o.P, tissue.P_necrosis)), "% in the end")
working = [k for k in 1:nv if !o.blocked[k]]
isempty(working) || println("the vessels still working expose TF over ", r1(minimum(o.L[working]) / um), " to ", r1(maximum(o.L[working]) / um), " um in the end")

xs = xcenters(geom.slice); ys = ycenters(geom.slice)
shown = falses(geom.slice.nx, geom.slice.ny); shown[scored] .= true
for (k, v) in enumerate(geom.vessels)
    inner[k] && (shown .|= vessel_cells(geom.slice, v))
end
function map_of(path, P, blocked, title)
    Z = [shown[i, j] ? P[i, j] : NaN for i in axes(P, 1), j in axes(P, 2)]
    svg_field(path, xs ./ um, ys ./ um, Z; zmax = tissue.P_blood, title = title, xlabel = "µm", ylabel = "µm", zlabel = "oxygen (mmHg)",
              grey = shown .& (P .< tissue.P_necrosis), grey_label = "below $(tissue.P_necrosis) mmHg",
              contours = [(tissue.P_hypoxia, string(round(Int, tissue.P_hypoxia), " mmHg"), "")],
              open_vessels = [(v.x / um, v.y / um, v.radius / um) for (k, v) in enumerate(geom.vessels) if !blocked[k]],
              closed_vessels = [(v.x / um, v.y / um, v.radius / um) for (k, v) in enumerate(geom.vessels) if blocked[k]])
end
map_of(joinpath(FIG, "loop_try_first.svg"), o.P_first, o.first_blocked, "The first clots")
map_of(joinpath(FIG, "loop_try_end.svg"), o.P, o.blocked, "After the loop (gain $(gain))")
println("wrote figures/loop_try_first.svg and loop_try_end.svg")
runs = joinpath(OUT, "loop_try_runs.csv")
header = "spacing_um,tf_length_start_um,gain,reach_um,draw,blocked_first_pct,blocked_end_pct,below_0p7_first_pct,below_0p7_end_pct,rounds"
if isfile(runs)
    first(eachline(runs)) == header || error("results/loop_try_runs.csv has another header: move it away and run again")
else
    open(io -> println(io, header), runs, "w")
end
open(io -> println(io, join((spacing_um, tf_um, gain, reach_um, draw, first_pct, last_pct, share(o.P_first, tissue.P_necrosis), share(o.P, tissue.P_necrosis), o.rounds), ",")), runs, "a")
