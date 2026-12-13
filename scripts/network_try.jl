# Try the network yourself: one honeycomb, one draw of the vessel widths.
#
#   julia --project=. scripts/network_try.jl                      (125 um of TF, fixed pressure difference, clots together, draw 7)
#   julia --project=. scripts/network_try.jl 100 flow one 3       (TF length in um; what drives the flow; the order of the clots; which of the 16 draws)
#
# What drives the flow: "pressure" (a fixed pressure difference across the network), "flow" (a
# fixed total flow), "half" (the vessels that feed the network take half the pressure drop), a
# number between 0 and 1 (that share), or "alone" (vessels that do not know of each other: every
# segment below its threshold clots and the flow is never computed again, as in steps 3 to 6).
# The order: "together" (all segments below their threshold clot before the flow changes) or
# "one" (the segment furthest below its threshold clots, the flow changes, and so on).
#
# The honeycomb, the widths and the rule are those of scripts/step7.jl. The script prints the
# rounds, lays the network on the tissue of step 3, writes figures/network_try.svg (the oxygen
# map with the open and the clotted segments) and adds a line to results/network_try_runs.csv.
#
# The rule of Step 2 is read from results/step7_rule.csv when scripts/step7.jl has written it.
# Otherwise it is computed here first, which takes a few minutes.
using HemoOS

const FIG = joinpath(@__DIR__, "..", "figures")
const OUT = joinpath(@__DIR__, "..", "results")
mkpath(FIG); mkpath(OUT)
const um = 1e-6
r1(x) = round(x, digits = 1)
r2(x) = round(x, digits = 2)

tf_um = length(ARGS) >= 1 ? parse(Float64, ARGS[1]) : 125.0
drive = length(ARGS) >= 2 ? ARGS[2] : "pressure"
order_word = length(ARGS) >= 3 ? ARGS[3] : "together"
draw = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 7
(10 <= tf_um <= 800) || error("the TF length must lie between 10 and 800 um")
(1 <= draw <= 16) || error("there are 16 draws: choose 1 to 16")
order_word in ("together", "one") || error("the order is \"together\" or \"one\"")
alone = drive == "alone"
share = drive == "pressure" || alone ? 0.0 : drive == "flow" ? 1.0 : drive == "half" ? 0.5 : something(tryparse(Float64, drive), -1.0)
(0 <= share <= 1) || error("what drives the flow: pressure, flow, half, alone, or a number between 0 and 1")

# the rule of Step 2: a 20 um vessel at six TF lengths, and six widths at 350 um of TF
rule_lengths = [25, 50, 100, 200, 400, 800]
rule_widths = [8, 10, 14, 20, 28, 40]
rule_jobs = vcat([(L, 20) for L in rule_lengths], [(350, w) for w in rule_widths])
rule_thr = zeros(length(rule_jobs))
rule_file = joinpath(OUT, "step7_rule.csv")
saved = isfile(rule_file) ? [split(l, ",") for l in readlines(rule_file)[2:end] if !isempty(strip(l))] : Vector{SubString{String}}[]
if length(saved) == length(rule_jobs) && all((parse(Int, saved[k][1]), parse(Int, saved[k][2])) == rule_jobs[k] for k in eachindex(rule_jobs))
    rule_thr .= [parse(Float64, r[3]) for r in saved]
else
    println("computing the rule of Step 2 (a few minutes; scripts/step7.jl saves it for next time) ...")
    clot = SurfaceClotting()
    Threads.@threads for k in eachindex(rule_jobs)
        rule_thr[k] = switch_shear(clot, rule_jobs[k][1] * um; lo = 2.0, hi = 2000.0, tol = 0.002, H = rule_jobs[k][2] * um, dy = 1e-6).gamma_crit
    end
end
at(L, w) = rule_thr[findfirst(==((L, w)), rule_jobs)]
rule20 = rule_from_table(rule_lengths .* um, [at(L, 20) for L in rule_lengths])
threshold = rule_with_width(rule20, rule_widths .* um, [at(350, w) / at(350, 20) for w in rule_widths])

# the honeycomb and the widths: the generator and the draws of scripts/step7.jl
mutable struct Lcg; state::UInt64; end
function uniform!(g::Lcg)
    g.state = g.state * 0x5851f42d4c957f2d + 0x14057b7ef767814f
    ((g.state >> 11) + 0.5) / 9007199254740992.0
end
normal!(g::Lcg) = sqrt(-2 * log(uniform!(g))) * cos(2pi * uniform!(g))
side = 200um
hc = honeycomb_network(8, 14; side = side, diameter = 20um)
net0 = hc.net
ns = nsegments(net0)
sigma = sqrt(log(1 + 0.3^2))
generator = Lcg(UInt64(20261116))
for _ in 1:20
    uniform!(generator)
end
all_draws = [net0.diam .* [exp(-sigma^2 / 2 + sigma * normal!(generator)) for _ in 1:ns] for _ in 1:16]
net = with_diameters(net0, all_draws[draw])
mx = [(net.x[net.from[e]] + net.x[net.to[e]]) / 2 for e in 1:ns]
my = [(net.y[net.from[e]] + net.y[net.to[e]]) / 2 for e in 1:ns]
margin = 1e-6 * side                                         # mid points that lie exactly on a limit are left out, whatever the rounding
inner = BitVector([minimum(net.x) + 2 * side + margin < mx[e] < maximum(net.x) - 2 * side - margin &&
                   minimum(net.y) + 1.5 * side + margin < my[e] < maximum(net.y) - 1.5 * side - margin for e in 1:ns])
ninner = count(inner)
dp = pressure_for_mean_shear(net, 77.0; among = inner)

println("HemoOS Step 7: a honeycomb of ", ns, " segments (", ninner, " inner ones scored), ", r1(tf_um), " um of TF on every segment, draw ", draw)
println(alone ? "vessels that do not know of each other: the flow is not computed again after a clot" :
        string("what drives the flow: ", share == 0 ? "a fixed pressure difference" : share == 1 ? "a fixed total flow" : "the feeding vessels take $(r2(share)) of the pressure drop",
               "; the clots form ", order_word == "together" ? "together" : "one by one"))
c = clot_cascade(net, threshold; L = tf_um * um, dp = dp, upstream_share = share, order = order_word == "together" ? :together : :one_by_one, redistribute = !alone)
println("before any clot the wall shear rates of the inner segments run from ", r1(minimum(c.shear_first[inner])), " to ", r1(maximum(c.shear_first[inner])), " 1/s (mean 77.0)")
println()
if order_word == "together" || alone
    println("  round   segments that clot   blocked so far (of ", ns, ")")
    so_far = 0
    for r in 0:maximum(c.clot_round)
        k = count(==(r), c.clot_round)
        global so_far += k
        println("  ", rpad(r, 7), " ", rpad(k, 20), " ", so_far)
    end
else
    println("  ", count(c.blocked), " segments clot, one after another")
end
first_pct = 100 * count(c.first_blocked .& inner) / ninner
last_pct = 100 * count(c.blocked .& inner) / ninner
println()
println("of the ", ninner, " inner segments ", r1(first_pct), "% were below their threshold at first and ", r1(last_pct), "% are blocked in the end")
println("the flow that still passes: ", r1(100 * c.flow / c.flow_first), "% of the flow before any clot; a way through is ", c.connected ? "left" : "not left")
alone || share == 0 || println("the pressure difference across the network in the end: ", isfinite(c.drop) ? string(r2(c.drop / dp), " times the start") : "without limit (a fixed flow with no way through)")

# the network on the tissue of step 3
tissue = OxygenTissue()
lay = network_layout(net; h = 4um, margin = side / 2)
scored = reduce(vcat, lay.territory[inner])
o = network_oxygen(tissue, lay, .!c.blocked; tol = 1e-5)
below(level) = 100 * count(i -> o.P[i] < level, scored) / length(scored)
println("scored tissue below ", tissue.P_necrosis, " mmHg: ", r1(below(tissue.P_necrosis)), "%; below ", tissue.P_hypoxia, " mmHg: ", r1(below(tissue.P_hypoxia)), "%")
shown = falses(lay.slice.nx, lay.slice.ny); shown[scored] .= true
for e in 1:ns
    inner[e] && (shown[lay.lumen[e]] .= true)
end
seg(e) = ((net.x[net.from[e]] - lay.x0) / um, (net.y[net.from[e]] - lay.y0) / um, (net.x[net.to[e]] - lay.x0) / um, (net.y[net.to[e]] - lay.y0) / um, net.diam[e] / um)
svg_field(joinpath(FIG, "network_try.svg"), xcenters(lay.slice) ./ um, ycenters(lay.slice) ./ um, [shown[i, j] ? o.P[i, j] : NaN for i in axes(o.P, 1), j in axes(o.P, 2)];
          zmax = tissue.P_blood, title = "$(round(Int, tf_um)) um of TF, $(alone ? "vessels alone" : drive), draw $(draw)", xlabel = "µm", ylabel = "µm", zlabel = "oxygen (mmHg)",
          grey = shown .& (o.P .< tissue.P_necrosis) .& .!lay.vessel, grey_label = "below $(tissue.P_necrosis) mmHg",
          contours = [(tissue.P_hypoxia, string(round(Int, tissue.P_hypoxia), " mmHg"), "")],
          open_segments = [seg(e) for e in 1:ns if !c.blocked[e]], closed_segments = [seg(e) for e in 1:ns if c.blocked[e]], width = 640, height = 470)
println("wrote figures/network_try.svg")
runs = joinpath(OUT, "network_try_runs.csv")
header = "tf_length_um,drive,order,draw,below_threshold_first_pct,blocked_end_pct,flow_left_pct,way_through_left,below_0p7_pct,below_7_pct"
if isfile(runs)
    first(eachline(runs)) == header || error("results/network_try_runs.csv has another header: move it away and run again")
else
    open(io -> println(io, header), runs, "w")
end
open(io -> println(io, join((tf_um, drive, alone ? "-" : order_word, draw, first_pct, last_pct, 100 * c.flow / c.flow_first, c.connected, below(tissue.P_necrosis), below(tissue.P_hypoxia)), ",")), runs, "a")
