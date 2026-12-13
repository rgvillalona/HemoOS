# Try one vessel of your own with the Step 4 model, and watch it.
#
#   julia --project=. scripts/clot_try.jl TF_um shear vessel_um [pressure|flow] [release]
#
#   TF_um      length of wall exposing tissue factor, um                     (for example 350)
#   shear      wall shear rate of the vessel before any clot, 1/s            (for example 40)
#   vessel_um  how far the vessel runs on after the tissue factor, um        (for example 500)
#   pressure   keep the pressure drop fixed, as for a vessel in a network (the default), or
#   flow       keep the flow rate fixed, as a pump does
#   release    leave out to use the Step 2 switch; or give a number to make the patch release
#              thrombin at that many times the model's own rate from the start (5 is the release
#              measured on tissue-factor surfaces in whole blood)
#
# Examples (each takes from a few seconds to about two minutes):
#   julia --project=. scripts/clot_try.jl 350 40 500
#   julia --project=. scripts/clot_try.jl 350 55 300
#   julia --project=. scripts/clot_try.jl 350 55 300 pressure 5
#   julia --project=. scripts/clot_try.jl 350 30 100 flow
#
# A caution about the Step 2 switch (no fifth argument). Up to about 30 1/s (the script uses 32)
# a patch that starts is on along its whole length, on every grid tried. Above that only its downstream part switches
# on, and the grid used here (cells 5 um long) makes that part too long, so the run releases more
# thrombin than the model would on a fine grid (refs/step4_notes.md, section 5.2). The script says
# so when it applies. With a release given by hand the result does not depend on the grid.
#
# The vessel is a channel 20 um tall with plasma (no platelets, no red cells). The script says
# whether clotting starts, whether a fibrin gel forms and whether it closes the vessel, and writes
# figures/clot_try.html (plays the run back; open it with: start figures\clot_try.html) and
# figures/clot_try.svg (the last moment of the run). Read refs/step4_notes.md for what the model
# assumes. This is a way to explore the model, not a prediction for a real vessel.
using HemoOS

length(ARGS) >= 3 || error("usage: julia --project=. scripts/clot_try.jl TF_um shear vessel_um [pressure|flow] [release]")
L_tf = parse(Float64, ARGS[1])
shear = parse(Float64, ARGS[2])
down = parse(Float64, ARGS[3])
mode = length(ARGS) >= 4 ? Symbol(ARGS[4]) : :pressure
release = length(ARGS) >= 5 ? parse(Float64, ARGS[5]) : NaN
(mode === :pressure || mode === :flow) || error("the fourth argument must be pressure or flow")
(20 <= L_tf <= 2000 && 1 <= shear <= 500 && 20 <= down <= 5000) || error("use a TF length of 20 to 2000 um, a shear rate of 1 to 500 1/s and a vessel of 20 to 5000 um")
(isnan(release) || 0 < release <= 20) || error("the release must be between 0 and 20 times the model's own")
# steady_rtol below ends a run whose gel has stopped growing; a vessel that stays open is then reported with "(steady)"

um = 1e-6
p = SurfaceClotting()
m = FibrinModel()
ch = clot_channel(L_tf * um, shear; H = 20um, down = down * um, dy = 1e-6)
flux = isnan(release) ? nothing : release * p.J_amp
println("HemoOS: one vessel, 20 um tall, plasma")
println("  tissue factor on ", L_tf, " um of wall; the vessel runs on ", down, " um after it; wall shear rate ", shear, " 1/s")
println("  held fixed: ", mode === :pressure ? "the pressure drop (a vessel in a network)" : "the flow rate (a pump)")
println(isnan(release) ? "  thrombin: the Step 2 switch (clotting has to start by itself)" :
        "  thrombin: released at $(release) times the model's own rate from the start ($(release * 1e-13) nmol/um^2/s)")
println("  the rule of Step 2 says clotting starts in a vessel like this below about ", round(0.18 * L_tf, digits = 1), " 1/s")
println()
t0 = time()
r = run_clot(m, p, ch; mode = mode, t_end = 300.0, steady_rtol = 1e-5, snapshot_every = 0.5, after_block = 15.0, flux = flux)
st = r.state
println("after ", round(r.t, digits = 1), " s of the vessel's time (", round(time() - t0), " s of computing):")
if isnan(r.t_on)
    println("  clotting did not start: thrombin at the wall stayed below ", p.K, " nM. The flow was too fast for this length of tissue factor.")
else
    println("  clotting started at ", round(r.t_on, digits = 1), " s")
    if isnan(r.t_gel)
        println("  no fibrin gel formed: the plasma left the vessel before enough fibrin had built up next to a wall")
        println("  (largest share of fibrinogen converted next to the lower wall: ", round(100 * maximum(view(st.P, :, 1)) / m.F0, digits = 1), "%; the gel point is ", round(Int, 100 * m.theta), "%)")
    else
        println("  first fibrin gel at ", round(r.t_gel, digits = 1), " s")
        if !isnan(r.t_stop_flow)
            isnan(r.t_rbc) || println("  too narrow for red cells (opening under 3 um) at ", round(r.t_rbc, digits = 1), " s")
            filled = any(i -> st.kb[i] + st.kt[i] >= ch.ny, 1:ch.nx)
            println("  flow below 1% of its starting value at ", round(r.t_stop_flow, digits = 1), " s: ",
                    filled ? "the gel spans the vessel, which is closed" :
                    r.min_gap <= 0 ? "the vessel is closed (no passage left between neighbouring columns of gel)" :
                    "the vessel is all but closed (smallest opening $(round(r.min_gap / um, digits = 1)) um)")
        else
            println("  the vessel stayed open: gel up to ", round((maximum(st.kb) + maximum(st.kt)) * ch.dy / um, digits = 1), " um thick on the walls, smallest opening ",
                    round(r.min_gap / um, digits = 1), " um, flow ", round(Int, 100 * r.Q), "% of its starting value", r.steady ? " (steady: the gel has stopped growing)" : " (still changing when the run ended)")
        end
    end
end
if isnan(release) && !isnan(r.t_on) && shear > 32          # the same limit as scripts/lumen_reach.jl: settled at 31.5 1/s on every grid tried
    println()
    println("  caution: at ", shear, " 1/s the switch may turn on only the downstream part of the patch, and this grid (cells 5 um long)")
    println("  makes that part too long. The run above may overstate the thrombin released and so how readily the vessel closes.")
    println("  Up to about 30 1/s this does not arise. See refs/step4_notes.md, section 5.2.")
end
fig = joinpath(@__DIR__, "..", "figures")
mkpath(fig)
cap = string(round(Int, L_tf), " um of tissue factor, ", shear, " 1/s, vessel ", round(Int, down), " um after it, ", mode === :pressure ? "fixed pressure drop" : "fixed flow rate",
             isnan(release) ? "" : ", thrombin release x$(release)")
short_cap = string(round(Int, L_tf), " um of TF, ", shear, " 1/s, ", round(Int, down), " um of vessel after it, ", mode === :pressure ? "fixed pressure" : "fixed flow",
                   isnan(release) ? "" : ", release x$(release)")          # the still is 900 px wide
svg_clot(joinpath(fig, "clot_try.svg"), r.snapshots[end], ch, m; title = short_cap)
clot_movie(joinpath(fig, "clot_try.html"), r.snapshots, ch, m; title = "One vessel of the Step 4 model", subtitle = cap, t_on = r.t_on,
           notes = "Model output, not a measurement. Plasma only: no platelets and no red cells. The vessel's height is drawn stretched.")
println()
println("wrote figures/clot_try.html (", min(length(r.snapshots), 200), " frames) and figures/clot_try.svg")
println("to watch it:   start figures\\clot_try.html")
