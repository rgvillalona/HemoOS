# Two compact panels for a one-page abstract, drawn from the CSV files that the full Step 2 run
# writes. Run scripts/step2.jl first (it makes results/step2_switch_curve.csv and
# results/step2_switch_shear.csv), then:
#
#   julia --project=. scripts/abstract_figure.jl
#   julia --project=. scripts/abstract_figure.jl shen400     (also marks Shen's threshold patch of
#                                                              about 400 um at 40 1/s in panel B; use
#                                                              it only once that number has been read
#                                                              in the paper itself, Fig. 2D)
#   julia --project=. scripts/abstract_figure.jl shen400 published
#                                                             (also marks the thresholds of a published
#                                                              model, Bouchnita et al.: 12, 27.5 and
#                                                              42.5 1/s at 0.1, 0.2 and 0.3 mm; again
#                                                              only once read in the paper itself)
#   julia --project=. scripts/abstract_figure.jl hysteresis  (also draws, in panel A, the curve for a
#                                                              patch that is already on; see below)
# If scripts/cross_check.jl has been run, panel B also shows the model's own point at 300 um.
#
# Writes figures/abstract_panel_A.svg (wall thrombin against shear rate, starting from clean
# plasma) and figures/abstract_panel_B.svg (switch shear against patch length, with Shen's two
# observations). The numbers are the ones in the CSV files; nothing is recomputed here. The
# canvas is small so that the lettering stays readable at half a page width.
#
# Why the "already on" curve is no longer drawn by default (15 November). Up to what shear rate a
# patch that is already on stays on depends on the grid: 61 1/s with the usual cells 5 um long,
# between 40 and 45 1/s with cells 2.5 um long, and it has not settled. The curve from clean
# plasma and the threshold do not have this problem (the threshold moves by about 2% when the
# cells are halved). So the abstract's Figure 1 shows the clean start only.
using HemoOS

const RES = joinpath(@__DIR__, "..", "results")
const FIG = joinpath(@__DIR__, "..", "figures")

"Read a comma-separated file with one header line into a vector of rows of Float64."
function read_csv(path)
    isfile(path) || error("missing $(path): run scripts/step2.jl (the full run, without `quick`) first")
    rows = Vector{Vector{Float64}}()
    for (i, line) in enumerate(eachline(path))
        i == 1 && continue
        isempty(strip(line)) && continue
        push!(rows, parse.(Float64, split(line, ',')))
    end
    rows
end

p = SurfaceClotting()
mkpath(FIG)

curve = read_csv(joinpath(RES, "step2_switch_curve.csv"))       # shear, clean start, already on
shear = [r[1] for r in curve]
clean = [r[2] for r in curve]
fromon = [r[3] for r in curve]
with_on = "hysteresis" in ARGS
panel_a = Any[(x = shear, y = clean, label = "from clean plasma", color = "#2a78d6", marker = true)]
with_on && push!(panel_a, (x = shear, y = fromon, label = "patch already on (depends on the grid)", color = "#eb6834", marker = true, dash = "6,4"))
svg_lines(joinpath(FIG, "abstract_panel_A.svg"), panel_a;
          xlog = true, ylog = true, xlabel = "wall shear rate (s⁻¹)", ylabel = "thrombin at the wall (nM)",
          title = "200 µm TF patch", width = 470, height = 350,
          hlines = [(p.K, "K = $(fmt_g(p.K)) nM")], vlines = [(5.0, "Shen: on"), (40.0, "Shen: off")],
          legend = with_on ? :bottomleft : :none)

sw = read_csv(joinpath(RES, "step2_switch_shear.csv"))          # patch um, vessel height um, switch shear
main = [r for r in sw if r[2] == 200]                           # the 200 um tall vessel
cross = joinpath(RES, "step2_cross_check.csv")                  # patch um, model threshold, published model
if isfile(cross)
    for r in read_csv(cross)
        any(m -> m[1] == r[1], main) || push!(main, [r[1], 200.0, r[2]])
    end
    sort!(main, by = first)
end
panel_b = Any[(x = [r[1] for r in main], y = [r[3] for r in main], label = "model: threshold", color = "#2a78d6", marker = true),
              (x = [200.0], y = [5.0], label = "Shen: initiates", color = "#1baf7a", marker = true, line = false),
              (x = [200.0], y = [40.0], label = "Shen: none", color = "#c0392b", fill = "white", marker = true, line = false)]
"shen400" in ARGS && push!(panel_b, (x = [400.0], y = [40.0], label = "Shen: at threshold", color = "#eb6834", marker = true, line = false))
"published" in ARGS && push!(panel_b, (x = [100.0, 200.0, 300.0], y = [12.0, 27.5, 42.5], label = "published model", color = "#52514e", fill = "white", marker = true, line = false))
svg_lines(joinpath(FIG, "abstract_panel_B.svg"), panel_b;
          xlabel = "patch length (µm)", ylabel = "threshold shear rate (s⁻¹)",
          title = "Threshold rises with patch length", width = 470, height = 350,
          xlim = (0.0, 450.0), ylim = (0.0, 80.0))

println("wrote figures/abstract_panel_A.svg and figures/abstract_panel_B.svg")
println("panel A: ", length(shear), " shear rates from ", fmt_g(minimum(shear)), " to ", fmt_g(maximum(shear)), " 1/s, from clean plasma; last shear rate at which it switches on: ",
        fmt_g(maximum(shear[clean .>= p.K])), " 1/s")
with_on && println("         also drawn: a patch that is already on (still on at ", fmt_g(maximum(shear[fromon .>= p.K])), " 1/s on this grid; that value depends on the grid)")
println("panel B: threshold shear ", join((fmt_fixed(r[3], 2) for r in main), ", "), " 1/s for patches of ", join((fmt_g(r[1]) for r in main), ", "), " um")
