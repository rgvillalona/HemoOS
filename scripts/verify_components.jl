# Component checks: each piece of the model is tested on its own, before the pieces are combined.
#
#   julia --project=. scripts/verify_components.jl
#
# Part 1  Stage 1 formulation: the rate table against the BioModels file, entry by entry.
#         Needs refs/BIOMD0000000335_url.xml (see scripts/check_sbml.jl); skipped if it is absent.
# Part 2  Stage 1 dynamics: thrombin curves against an independent implementation of the same
#         table (Python, SciPy; the solvers LSODA, Radau and BDF at rtol 1e-10 agreed with each
#         other to 7 digits, 12 November 2026). Their values are the reference numbers below.
# Part 3  Stage 1 conservation: the nine conserved groups of the network.
# Part 4  Stage 2 transport: the finite-volume advection-diffusion solver against Leveque's
#         analytical solution for a wall patch that releases a constant flux into a shear flow,
#         with no reaction:  c_wall(x) = (J / D) * (9 D x / shear)^(1/3) / Gamma(2/3),
#         x measured from the patch's upstream edge. The largest wall value is at x = patch length.
#
# The oxygen solver of Step 3 has its own checks in scripts/step3.jl.
# Writes results/verify_components.txt.
using HemoOS

const OUT = joinpath(@__DIR__, "..", "results")
mkpath(OUT)
const LINES = String[]
say(s...) = (line = string(s...); println(line); push!(LINES, line); flush(stdout))

# first time a curve on a time grid reaches a level, by linear interpolation
function crossing(t, y, level)
    i = findfirst(>=(level), y)
    (i === nothing || i == 1) && return NaN
    t[i - 1] + (level - y[i - 1]) * (t[i] - t[i - 1]) / (y[i] - y[i - 1])
end

# ---------------------------------------------------------------------------------------
say("Part 1. Stage 1 rate table against the BioModels file")
sbml_path = joinpath(@__DIR__, "..", "refs", "BIOMD0000000335_url.xml")
if isfile(sbml_path)
    m = read_sbml(sbml_path)
    cmp = compare_with_table(m)
    matched = vcat(cmp.agree, cmp.differ)
    say("  entries in the table: ", length(TABLE), "; matched to a reaction in the file: ", length(matched),
        "; in the table only: ", length(cmp.missing_in_sbml), "; in the file only: ", length(cmp.extra_in_sbml))
    worst = sort(matched, by = r -> -r.rel)
    say("  largest relative difference between a constant here and in the file: ", worst[1].rel)
    for r in worst[1:min(3, length(worst))]
        say("    k", r.k_index, ": here ", r.mine, ", file ", r.sbml, ", relative difference ", r.rel)
    end
    say("  constants identical to 12 digits: ", count(r -> r.rel <= 1e-12, matched), " of ", length(matched))
else
    say("  SKIPPED: refs/BIOMD0000000335_url.xml is not in this folder. Run this on the machine that has")
    say("  the file, or copy the file into refs/ first.")
end

# ---------------------------------------------------------------------------------------
say("")
say("Part 2. Stage 1 thrombin curves against an independent implementation (Python, SciPy)")
# TF (pM) => (peak nM, time of peak s, time to 2 nM s, time to 10 nM s)
reference = [(5.0, 395.183416, 699.0, 198.7116, 371.9550),
             (10.0, 467.653923, 474.0, 113.4471, 203.1186),
             (25.0, 574.015506, 295.0, 69.7732, 104.3434)]
net = hockin_mann()
say("  TF pM   peak nM (here / reference)      rel. difference   t(2 nM) s (here / ref.)   t(10 nM) s (here / ref.)")
worst_peak = 0.0
worst_time = 0.0
drift = 0.0
for (tf, peak_ref, tpeak_ref, t2_ref, t10_ref) in reference
    t, Y, _ = simulate(net, initial_conditions(net; tf_pM = tf), 1200.0)
    thr = thrombin(net, Y)
    s = summarize(net, t, Y)
    thr_nM = thr .* (s.peak_nM / maximum(thr))            # the same curve in nM, whatever unit Y is in
    t2 = crossing(t, thr_nM, 2.0)
    t10 = crossing(t, thr_nM, 10.0)
    rel = abs(s.peak_nM - peak_ref) / peak_ref
    global worst_peak = max(worst_peak, rel)
    global worst_time = max(worst_time, abs(t2 - t2_ref), abs(t10 - t10_ref))
    global drift = max(drift, maximum(values(conservation(net, Y[:, 1], Y[:, end]))))
    say("  ", rpad(fmt_g(tf), 7), rpad(string(round(s.peak_nM, digits = 6), " / ", peak_ref), 32), rpad(fmt_sci(rel, 1), 18),
        rpad(string(round(t2, digits = 4), " / ", t2_ref), 26), round(t10, digits = 4), " / ", t10_ref)
    s.t_peak_s == tpeak_ref || say("    NOTE: time of peak here ", s.t_peak_s, " s, reference ", tpeak_ref, " s")
end
say("  largest relative difference in peak thrombin: ", fmt_sci(worst_peak, 1))
say("  largest difference in the times to 2 and 10 nM: ", fmt_sci(worst_time, 1), " s")

# ---------------------------------------------------------------------------------------
say("")
say("Part 3. Stage 1 conservation")
say("  largest drift of a conserved group over the three runs above: ", fmt_sci(drift, 1), " (relative)")

# ---------------------------------------------------------------------------------------
say("")
say("Part 4. Stage 2 transport against Leveque's analytical solution (constant wall flux, no reaction)")
const GAMMA_2_3 = 1.3541179394264004
leveque(J, D, shear, L) = (J / D) * cbrt(9 * D * L / shear) / GAMMA_2_3
flux_only = SurfaceClotting(J_amp = 0.0, kinh = 0.0)      # constant flux J_tf on the patch, no clearance
geometry = SurfaceClotting()                             # the usual vessel (margins before and after the patch)
say("  patch um  shear 1/s  dx um  dy um  solver nM   Leveque nM  difference")
worst_lev = 0.0
for (L, g, dx, dy) in ((200e-6, 28.0, 5e-6, 2e-6), (200e-6, 5.0, 5e-6, 2e-6), (200e-6, 40.0, 5e-6, 2e-6),
                       (100e-6, 28.0, 5e-6, 2e-6), (400e-6, 28.0, 5e-6, 2e-6), (200e-6, 28.0, 2.5e-6, 1e-6))
    ch, a, b = surface_vessel(geometry, L, g; dx = dx, dy = dy)
    r = run_surface(flux_only, ch; x0 = a, x1 = b, t_end = 4000.0)
    r.steady || say("    NOTE: the next run did not reach a steady state")
    exact = leveque(flux_only.J_tf, flux_only.D, g, L)
    d = 100 * (r.Awall / exact - 1)
    dx == 5e-6 && (global worst_lev = max(worst_lev, abs(d)))
    say("  ", rpad(round(Int, L * 1e6), 10), rpad(g, 11), rpad(dx * 1e6, 7), rpad(dy * 1e6, 7),
        rpad(round(r.Awall, digits = 5), 12), rpad(round(exact, digits = 5), 12), round(d, digits = 1), "%")
end
say("  largest difference on the default grid (dx 5 um, dy 2 um): ", round(worst_lev, digits = 1), "%")
say("  (the last row repeats the first on a grid twice as fine)")

open(joinpath(OUT, "verify_components.txt"), "w") do io
    foreach(l -> println(io, l), LINES)
end
println("\nwrote results/verify_components.txt")
