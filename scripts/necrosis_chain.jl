# From tissue factor to necrosis, end to end, in the crudest form that runs.
#
#   julia --project=. scripts/necrosis_chain.jl
#
# One vessel in a regular array exposes tissue factor (TF) along a length of its wall.
#   1. Step 2 (src/surface.jl) decides whether coagulation starts there, from the TF length and
#      the vessel's wall shear rate, in a channel as tall as the vessel is wide.
#   2. If it starts, the vessel is treated as blocked. THIS IS AN ASSUMPTION: the model does not
#      grow a clot or narrow a vessel.
#   3. Step 3 (src/oxygen.jl) computes the oxygen left in the tissue, and labels as necrotic
#      whatever falls below the necrosis threshold.
#
# Writes results/step3_chain.txt, figures/step3_chain_rule.svg and figures/step3_chain_map.svg.
using HemoOS

const OUT = joinpath(@__DIR__, "..", "results")
const FIG = joinpath(@__DIR__, "..", "figures")
mkpath(OUT); mkpath(FIG)
const LINES = String[]
say(s...) = (line = string(s...); println(line); push!(LINES, line); flush(stdout))
const um = 1e-6
r1(x) = round(x, digits = 1)

clot = SurfaceClotting()
tissue = OxygenTissue()
spacing = 240um
radius = 10um
tumor_shear = 77.0            # mean wall shear rate measured in human tumor vessels, 1/s (see refs/step3_notes.md)

say("HemoOS: tissue factor -> coagulation -> blocked vessel (assumed) -> oxygen -> necrosis")
say("array: 19 vessels of radius ", r1(radius / um), " um, ", r1(spacing / um), " um apart; only the central vessel exposes tissue factor")
say("")

# oxygen with every vessel open, and with the central vessel blocked
g = hex_vessels(spacing; rings = 2, radius = radius)
open_field = oxygen_field(tissue, g.slice, g.vessels; domain = g.domain, tol = 1e-7)
open_state = tissue_state(tissue, g.slice, open_field)
blocked = copy(g.vessels); blocked[1] = with_open(blocked[1], false)
blocked_field = oxygen_field(tissue, g.slice, blocked; domain = g.domain, tol = 1e-7)
blocked_state = tissue_state(tissue, g.slice, blocked_field)
core = blocked_state.area_necrotic - open_state.area_necrotic
say("oxygen, all vessels open:        lowest ", r1(open_state.P_min), " mmHg, hypoxic ", r1(100 * open_state.frac_hypoxic), "%, necrotic ", r1(100 * open_state.frac_necrotic), "%")
say("oxygen, central vessel blocked:  lowest ", r1(blocked_state.P_min), " mmHg, hypoxic ", r1(100 * blocked_state.frac_hypoxic), "%, necrotic core ",
    round(Int, core / um^2), " um^2 (", r1(2 * sqrt(core / pi) / um), " um wide)")
say("")

# Step 2's decision for the central vessel, over TF length and wall shear rate
lengths = (100, 200, 400, 800)                 # um of wall exposing TF
shears = (10.0, 30.0, tumor_shear, 150.0)      # 1/s
say("does coagulation start? (Step 2 surface model, channel ", r1(2 * radius / um), " um tall)")
say("  TF length um | " * join([rpad(string("shear ", s, " 1/s"), 16) for s in shears], "| "))
outcomes = Dict{Tuple{Int,Float64},Bool}()
for L in lengths
    cells = String[]
    for s in shears
        v = MicroVessel(x = g.vessels[1].x, y = g.vessels[1].y, radius = radius, shear = s, tf_length = L * um)
        on = coagulation_starts(clot, v)
        outcomes[(L, s)] = on
        push!(cells, rpad(on ? "starts" : "no", 16))
    end
    say("  ", rpad(L, 12), " | ", join(cells, "| "))
end
say("wherever it starts, the vessel is taken as blocked and the necrotic core above follows (", r1(2 * sqrt(core / pi) / um), " um wide)")
say("")

# the same decision as a threshold: the shear rate below which each TF length starts coagulation
say("threshold wall shear rate in this vessel (coagulation starts below it):")
thr = Float64[]
for L in lengths
    t = switch_shear(clot, L * um; lo = 2.0, hi = 2000.0, tol = 0.02, H = 2 * radius, dy = min(2e-6, radius / 10))
    push!(thr, t.gamma_crit)
    say("  TF length ", rpad(L, 4), " um: ", r1(t.gamma_crit), " 1/s  (", round(t.gamma_crit / L, digits = 3), " 1/s per um)")
end
# consistency of the table with the thresholds
consistent = all(outcomes[(L, s)] == (s < thr[i]) for (i, L) in enumerate(lengths), s in shears)
say(consistent ? "PASS  the table agrees with the thresholds" : "FAIL  the table disagrees with the thresholds")
# TF length that would start coagulation at the measured tumor-vessel shear rate (linear interpolation)
k = findfirst(>(tumor_shear), thr)
if k !== nothing && k > 1
    Lstar = lengths[k - 1] + (tumor_shear - thr[k - 1]) * (lengths[k] - lengths[k - 1]) / (thr[k] - thr[k - 1])
    say("at ", tumor_shear, " 1/s, the mean measured in human tumor vessels, coagulation starts once about ", round(Int, Lstar), " um of wall expose TF")
end

# How much that length rests on Step 2's one fitted number. The default source strength J_tf was fitted
# to an experiment with flow (Shen et al. 2008). Tuned instead to experiments without flow (Kastrup et al.
# 2006, 2007), J_tf is 10 to 18 times lower. The value used here makes the model's no-flow threshold strip
# 50 um wide, which matches a round patch about 90 um across, the lower end of what they measured.
# The model cannot match both experiments with one value, so both answers are shown.
say("")
alt = SurfaceClotting(J_tf = 5.352e-8)
say("the same rule with the source strength tuned to the no-flow experiment instead (J_tf ", alt.J_tf, ", ", r1(clot.J_tf / alt.J_tf), " times lower):")
alt_lengths = (800, 1600)
alt_thr = Float64[]
for L in alt_lengths
    t = switch_shear(alt, L * um; lo = 0.2, hi = 200.0, tol = 0.02, H = 2 * radius, dy = min(2e-6, radius / 10))
    push!(alt_thr, t.gamma_crit)
    say("  TF length ", rpad(L, 4), " um: ", r1(t.gamma_crit), " 1/s  (", round(t.gamma_crit / L, digits = 3), " 1/s per um)")
end
Lalt = alt_lengths[2] + (tumor_shear - alt_thr[2]) * (alt_lengths[2] - alt_lengths[1]) / (alt_thr[2] - alt_thr[1])
say("  thresholds are ", r1(thr[end] / alt_thr[1]), " times lower; at ", tumor_shear, " 1/s coagulation would need about ", r1(Lalt / 1000),
    " mm of wall exposing TF (extrapolated)")
# and with the upper end of the no-flow measurements: a threshold strip of about 101 um, which matches a
# round patch about 159 um across (Kastrup et al. 2007 bracket the threshold between 90 and 165 um)
alt2 = SurfaceClotting(J_tf = 2.996e-8)
say("and tuned to the upper end of the no-flow measurements (J_tf ", alt2.J_tf, ", ", r1(clot.J_tf / alt2.J_tf), " times lower):")
alt2_thr = Float64[]
for L in alt_lengths
    t = switch_shear(alt2, L * um; lo = 0.2, hi = 200.0, tol = 0.02, H = 2 * radius, dy = min(2e-6, radius / 10))
    push!(alt2_thr, t.gamma_crit)
    say("  TF length ", rpad(L, 4), " um: ", r1(t.gamma_crit), " 1/s  (", round(t.gamma_crit / L, digits = 3), " 1/s per um)")
end
Lalt2 = alt_lengths[2] + (tumor_shear - alt2_thr[2]) * (alt_lengths[2] - alt_lengths[1]) / (alt2_thr[2] - alt2_thr[1])
say("  thresholds are ", r1(thr[end] / alt2_thr[1]), " times lower; at ", tumor_shear, " 1/s coagulation would need about ", r1(Lalt2 / 1000),
    " mm of wall exposing TF (extrapolated)")
if @isdefined(Lstar)
    say("  so these tunings would need ", r1(Lalt / Lstar), " to ", r1(Lalt2 / Lstar), " times more exposed TF at tumor shear rates")
end
# They are not an alternative for flowing plasma, though: they contradict the flow experiment that the
# default value was fitted to. With the first tuning, a 200 um patch in the 200 um channel of Step 2:
t_flow = switch_shear(alt, 200um; lo = 0.05, hi = 20.0, tol = 0.02)
say("  but with the first tuning a 200 um patch in the 200 um channel starts coagulation only below ", round(t_flow.gamma_crit, digits = 2), " 1/s,")
say("  whereas Shen et al. (2008) saw it start at 5 1/s. Tuned to the no-flow experiments, the model contradicts the flow")
say("  experiment. One source strength cannot match both; for flowing plasma the flow experiment is the relevant one, and the")
say("  mismatch means that the model is not valid without flow. Under any of these values, coagulation starts first where")
say("  flow is slow and the exposed length is long.")

svg_lines(joinpath(FIG, "step3_chain_rule.svg"),
          [(x = collect(Float64, lengths), y = thr, label = "coagulation starts below this line", color = "#2a78d6", marker = true)];
          xlabel = "length of vessel wall exposing tissue factor (µm)", ylabel = "wall shear rate (s⁻¹)",
          title = "When one vessel clots", width = 520, height = 380, xlim = (0.0, 850.0), ylim = (0.0, 160.0),
          hlines = [(tumor_shear, "human tumor vessels, mean")], legend = :topleft)

let x = xcenters(g.slice) ./ um, y = ycenters(g.slice) ./ um
    svg_field(joinpath(FIG, "step3_chain_map.svg"), x, y, blocked_field.P; zmax = tissue.P_blood, title = "Central vessel clotted",
              xlabel = "µm", ylabel = "µm", zlabel = "oxygen (mmHg)", grey = blocked_state.necrotic, grey_label = "necrotic",
              contours = [(tissue.P_hypoxia, string(round(Int, tissue.P_hypoxia), " mmHg"), "")],
              open_vessels = [(v.x / um, v.y / um, v.radius / um) for v in blocked if v.open],
              closed_vessels = [(v.x / um, v.y / um, v.radius / um) for v in blocked if !v.open])
end
say("wrote figures/step3_chain_rule.svg and figures/step3_chain_map.svg")
open(joinpath(OUT, "step3_chain.txt"), "w") do io
    foreach(l -> println(io, l), LINES)
end
consistent || exit(1)
