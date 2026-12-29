# The fibrin part of Step 4 on its own: thrombin enters a flowing fibrinogen solution through a
# stretch of the lower wall at a FIXED rate. Does a fibrin gel form, where, and how thick?
#
#   julia --project=. scripts/fibrin_flux.jl H_um L_um shear flux [fibrinogen_mg_per_mL] [seconds] [inactivation_per_s] [after_um]
#
#   H_um     channel height, um
#   L_um     length of the stretch of wall that releases thrombin, um
#   shear    wall shear rate, 1/s
#   flux     thrombin released, nmol per um^2 per s (for example 1e-12)
#   fibrinogen_mg_per_mL   default 3.0 (plasma)
#   seconds  how long to run, default 120
#   inactivation_per_s     rate at which thrombin is inactivated in the solution, default 0: a
#            solution of purified fibrinogen has no antithrombin. For plasma give 0.024, the rate
#            the rest of HemoOS uses.
#   after_um               how much channel is computed after the release stretch, default the
#            larger of 500 um and twice the stretch. The outcome can depend on it: if the gel
#            reaches the end of the computed channel the script says so, and the run should be
#            repeated with a longer one.
#
# Example (a few minutes):  julia --project=. scripts/fibrin_flux.jl 100 250 10 1e-12
#
# Why this script exists. Neeves, Illing and Diamond (Biophys J 2010;98:1344) did this experiment:
# a membrane let thrombin into flowing fibrinogen at 1e-13 to 1e-11 nmol/um^2/s, at wall shear
# rates of 10 to 100 1/s, and they recorded whether a thin film, a mat of fibres or a
# three-dimensional gel formed. That is a direct test of the fibrin part of this model, with
# nothing fitted. The paper's conditions were read on 29 December 2026
# (refs/fibrin_experiment_prediction.md), and scripts/fibrin_experiment.jl runs the twelve of
# them, with the flow driven as in the experiment. This script remains for single runs with
# inputs of your choice. It holds the flow rate fixed, which the experiment did not once its
# channel was nearly shut.
#
# The flow rate is held fixed, as a pump does. The run stops five seconds after the flow path
# has closed. Prints the result and adds a line to results/fibrin_flux_runs.csv.
using HemoOS

length(ARGS) >= 4 || error("usage: julia --project=. scripts/fibrin_flux.jl H_um L_um shear flux [fibrinogen_mg_per_mL] [seconds] [inactivation_per_s] [after_um]")
H_um = parse(Float64, ARGS[1])
L_um = parse(Float64, ARGS[2])
shear = parse(Float64, ARGS[3])
flux_lit = parse(Float64, ARGS[4])                       # nmol / um^2 / s
fib_mg = length(ARGS) >= 5 ? parse(Float64, ARGS[5]) : 3.0
t_end = length(ARGS) >= 6 ? parse(Float64, ARGS[6]) : 120.0
kinh = length(ARGS) >= 7 ? parse(Float64, ARGS[7]) : 0.0
after_um = length(ARGS) >= 8 ? parse(Float64, ARGS[8]) : max(500.0, 2 * L_um)
(H_um > 0 && L_um > 0 && shear > 0 && flux_lit >= 0 && fib_mg > 0 && t_end > 0 && kinh >= 0 && after_um > 0) ||
    error("the height, length, shear rate, fibrinogen, time and computed length must be positive, the flux and the inactivation rate zero or more")

um = 1e-6
flux = flux_lit * 1e9                                    # nM*m/s: 1 nM*m/s is 1e-9 nmol/um^2/s
m = FibrinModel(F0 = fib_mg / 0.340)                     # uM, at 340 kDa
p = SurfaceClotting(kinh = kinh)                        # only its diffusivity and inactivation rate are used here
dy = max(1e-6, H_um * um / 50)
ch = clot_channel(L_um * um, shear; H = H_um * um, up = 100 * um, down = after_um * um, dy = dy)
println("HemoOS: thrombin released at a fixed rate into flowing fibrinogen")
println("channel ", H_um, " um tall; thrombin enters over ", L_um, " um of the lower wall at ", flux_lit, " nmol/um^2/s (", flux, " nM*m/s)")
println("wall shear rate ", shear, " 1/s; fibrinogen ", fib_mg, " mg/mL (", round(m.F0, digits = 2), " uM); gel point at ", round(Int, 100 * m.theta),
        "% converted")
println("thrombin inactivated at ", kinh, " per s", kinh == 0 ? " (none: purified fibrinogen)" : "", "; grid ", ch.nx, " by ", ch.ny, " cells; ",
        round((ch.L - ch.x1) / um, digits = 1), " um computed after the release stretch")
t0 = time()
r = run_clot(m, p, ch; mode = :flow, t_end = t_end, flux = flux, after_block = 5.0)
st = r.state
thick_b = maximum(st.kb) * ch.dy / um
thick_t = maximum(st.kt) * ch.dy / um
cols = [i for i in 1:ch.nx if st.kb[i] + st.kt[i] > 0]
filled = any(i -> st.kb[i] + st.kt[i] >= ch.ny, 1:ch.nx)                    # a column filled with gel from wall to wall
at_end = st.kb[ch.nx] + st.kt[ch.nx] > 0 || maximum(view(st.P, ch.nx, :)) >= m.theta * m.F0   # gel, or fibrin past the gel point, in the last computed column
rising_at_end = isnan(r.t_gel) && argmax(view(st.P, :, 1)) == ch.nx && maximum(view(st.P, :, 1)) > 0   # no gel, and the wall's fibrin is highest in the last column
wall_c = maximum(view(st.P, :, 1)) / m.F0     # fibrin next to the lower wall over the inflowing fibrinogen; gel keeps collecting fibrin, so this can pass 1
println()
println("after ", round(r.t, digits = 1), " s (", round(time() - t0), " s of computing):")
println("  largest thrombin at the wall: ", round(maximum(view(st.A, :, 1)) + flux * ch.dy / (2 * p.D), digits = 1), " nM")
if isnan(r.t_gel)
    println("  no gel: the largest share of fibrinogen converted next to the wall is ", round(100 * wall_c, digits = 1), "% (the gel point is ", round(Int, 100 * m.theta), "%)")
else
    println("  first gel at ", round(r.t_gel, digits = 1), " s")
    println("  gel on the lower wall up to ", round(thick_b, digits = 1), " um thick, on the upper wall up to ", round(thick_t, digits = 1), " um (of ", H_um, ")")
    println("  gel from ", round((first(cols) - first(ch.ipatch)) * ch.dx / um), " to ", round((last(cols) - first(ch.ipatch) + 1) * ch.dx / um),
            " um after the start of the release stretch")
    println(isnan(r.t_stop_flow) ? "  the channel stays open: smallest opening $(round(r.min_gap / um, digits = 1)) um" :
            "  the flow path closed at $(round(r.t_stop_flow, digits = 1)) s" *
            (filled ? "; five seconds later the gel spans the channel from wall to wall" :
                      "; five seconds later no column is filled from wall to wall yet (the openings of neighbouring columns do not overlap)"))
end
if at_end || rising_at_end
    println(at_end ? "  NOTE: gel, or fibrin past the gel point, reaches the end of the " : "  NOTE: the fibrin at the wall is highest, and still rising, at the end of the ",
            round((ch.L - ch.x1) / um, digits = 1), " um computed after the release stretch.")
    println("  The outcome then depends on that length: run again with a longer one (the eighth argument), until this note is gone or")
    println("  the length is that of the real channel.", kinh == 0 ? " (With no inactivation the fibrin goes on rising downstream, so a long enough channel always gels.)" : "")
end
out = joinpath(@__DIR__, "..", "results")
mkpath(out)
path = joinpath(out, "fibrin_flux_runs.csv")
header = "channel_um,release_length_um,computed_after_um,shear_per_s,flux_nmol_per_um2_s,fibrinogen_mg_per_mL,inactivation_per_s,seconds,first_gel_s,gel_lower_wall_um,gel_upper_wall_um,flow_path_closed_at_s,outcome_depends_on_computed_length,largest_wall_fibrin_pct_of_inflow_fibrinogen"
if isfile(path) && readline(path) != header
    error("results/fibrin_flux_runs.csv has other columns than this version writes; move it away and run again")
end
new = !isfile(path)
open(path, "a") do io
    new && println(io, header)
    println(io, H_um, ",", L_um, ",", round((ch.L - ch.x1) / um, digits = 1), ",", shear, ",", flux_lit, ",", fib_mg, ",", kinh, ",", r.t, ",", r.t_gel, ",", thick_b, ",", thick_t, ",",
            r.t_stop_flow, ",", at_end || rising_at_end, ",", 100 * wall_c)
end
println("added a line to results/fibrin_flux_runs.csv")
