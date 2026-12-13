# Once coagulation has started on a patch, how far across the vessel does thrombin reach?
#
#   julia --project=. scripts/lumen_reach.jl          (about 5 to 10 minutes)
#
# The array calculation (scripts/rule_in_array.jl) treats a vessel in which coagulation starts
# as blocked. That is an assumption: the model has no fibrin and no platelets. This script
# asks the one question about it that the Step 2 model can answer. After the patch has switched
# on, is thrombin above the level K that defines initiation (2 nM) only in a layer at the wall,
# or across the whole vessel?
#
# It runs the Step 2 surface model to its steady state and reads the thrombin field
#   - in a channel 20 um tall, which stands in for a tumor vessel, for five TF lengths, each at
#     0.5, 0.8, 0.9 and 0.95 of its own threshold shear rate (started) and at 1.05 of it (not
#     started); for each length it then finds, by bisection, the highest shear rate at which
#     thrombin is still above K across the whole vessel, and
#   - in the channel 200 um tall of the flow experiment (Shen et al. 2008), for the cases of the
#     Step 2 checks in which coagulation starts.
# For each case it reports the share of the vessel height above K at the downstream end of the
# patch, the flow-weighted mean thrombin leaving the patch, and the distance downstream of the
# patch at which thrombin is above K at every height (if it ever is, within the 1 mm computed).
#
# What this does and does not show. Thrombin above K across the whole vessel is a necessary
# condition for fibrin to form across the whole vessel and not only at the wall. It is not a
# sufficient one: nothing here forms fibrin, platelets are absent, and the walls away from the
# patch are inert (healthy endothelium binds thrombin).
#
# WHAT DEPENDS ON THE GRID (found on 15 November, in the review of Step 4). Above about 30 1/s
# the switch turns on only the downstream part of a patch, and on the cells 5 um long used here
# that part comes out too long: finer grids show less of the patch on (scripts/step4.jl, Part 3).
# So the thrombin leaving the patch is overstated in every row with a shear rate above about
# 30 1/s, and with it the table "highest shear rate at which thrombin is still above K across
# the whole vessel". Do not quote that table or the phrase "except close to the threshold".
# What stands: the rows at or below about 30 1/s that are also clear of their own threshold (at
# most 0.8 of it; the threshold itself moves by 2 to 3% with the grid, so a row at 0.9 or 0.95 of
# it may not start at all on a fine grid), the not-started rows, and the 200 um channel's result
# as an upper limit.
#
# Writes results/step2_lumen_reach.txt and results/step2_lumen_reach.csv.
using HemoOS

const OUT = joinpath(@__DIR__, "..", "results")
mkpath(OUT)
const LINES = String[]
say(s...) = (line = string(s...); println(line); push!(LINES, line); flush(stdout))
const CHECKS = Bool[]
function check(ok::Bool, what::AbstractString)
    push!(CHECKS, ok)
    say(ok ? "PASS  " : "FAIL  ", what)
end
r1(x) = string(round(x, digits = 1))
r2(x) = string(round(x, digits = 2))

const um = 1e-6
p = SurfaceClotting()
const DOWNSTREAM = 20          # plain wall after the patch, in inhibition lengths (about 1 mm)

"One steady run; returns what the thrombin field says about reach across the vessel."
function reach(L_um::Real, shear::Real, H_um::Real)
    dy = min(2e-6, H_um * um / 20)
    ch, a, b = surface_vessel(p, L_um * um, shear; H = H_um * um, dy = dy, margin = DOWNSTREAM)
    r = run_surface(p, ch; x0 = a, x1 = b, t_end = 800.0, save = true)
    A = r.A
    mask = patch_mask(ch, a, b)
    iend = findlast(mask)                                   # last column of the patch
    mixed(i) = sum(A[i, j] * ch.u[j] for j in 1:ch.ny) / sum(ch.u)
    share_end = count(>=(p.K), view(A, iend, :)) / ch.ny
    share_max = maximum(count(>=(p.K), view(A, i, :)) / ch.ny for i in 1:ch.nx)
    first_full = findfirst(i -> minimum(view(A, i, :)) >= p.K, iend:ch.nx)
    dist_full = first_full === nothing ? NaN : (first_full - 1) * ch.dx / um
    full_at_outlet = minimum(view(A, ch.nx, :)) >= p.K
    # steady mass balance: what the patch releases leaves through the outlet or is inactivated
    made = 0.0
    for i in findall(mask)
        made += wall_value(p, A[i, 1], ch.dy, p.J_tf)[2] * ch.dx
    end
    out = sum(A[ch.nx, j] * ch.u[j] for j in 1:ch.ny) * ch.dy
    lost = p.kinh * sum(A) * ch.dx * ch.dy
    (on = r.on, steady = r.steady, Awall = r.Awall, share_end = share_end, share_max = share_max,
     mixed_end = mixed(iend), dist_full = dist_full, full_at_outlet = full_at_outlet,
     balance = abs(made - out - lost) / made, length_down = (ch.nx - iend) * ch.dx / um)
end

say("HemoOS: once coagulation has started, how far across the vessel does thrombin reach?")
say("K = ", p.K, " nM is the wall thrombin that defines initiation; steady states of the Step 2 surface model")
say("")

rows = String[]
all_runs = []

# ---- the 20 um vessel ------------------------------------------------------------------
H20 = 20.0
lengths = (100, 200, 350, 400, 600)
fractions = (0.5, 0.8, 0.9, 0.95)
say("channel 20 um tall (stands in for a tumor vessel); each TF length at fractions of its own threshold shear rate")
say("  TF length  threshold  shear   fraction of   wall      height above K     flow-weighted mean   whole height above K")
say("  um         1/s        1/s     threshold     nM        at patch end, %    leaving patch, nM    from (um downstream of patch)")
started20 = []
off_clean = true
thresholds = Dict{Int,Float64}()
for L in lengths
    t = switch_shear(p, L * um; lo = 2.0, hi = 2000.0, tol = 0.002, H = H20 * um, dy = 1e-6).gamma_crit
    thresholds[L] = t
    for f in fractions
        g = f * t
        r = reach(L, g, H20)
        push!(all_runs, r)
        push!(started20, (L = L, f = f, r = r))
        where_full = isnan(r.dist_full) ? "nowhere within $(round(Int, r.length_down)) um" :
                     string(round(Int, r.dist_full), r.full_at_outlet ? " (and to the end of the $(round(Int, r.length_down)) um computed)" : "")
        say("  ", rpad(L, 10), " ", rpad(r1(t), 10), " ", rpad(r1(g), 7), " ", rpad(f, 13), " ", rpad(r1(r.Awall), 9), " ",
            rpad(round(Int, 100 * r.share_end), 18), " ", rpad(r2(r.mixed_end), 20), " ", where_full)
        push!(rows, string(H20, ",", L, ",", t, ",", g, ",", f, ",", r.on, ",", r.Awall, ",", 100 * r.share_end, ",", r.mixed_end, ",", r.dist_full))
    end
    r = reach(L, 1.05 * t, H20)
    push!(all_runs, r)
    global off_clean &= !r.on && r.share_max == 0
    say("  ", rpad(L, 10), " ", rpad(r1(t), 10), " ", rpad(r1(1.05 * t), 7), " ", rpad(1.05, 13), " ", rpad(r1(r.Awall), 9), " ",
        rpad(round(Int, 100 * r.share_end), 18), " ", rpad(r2(r.mixed_end), 20), " not started")
    push!(rows, string(H20, ",", L, ",", t, ",", 1.05 * t, ",", 1.05, ",", r.on, ",", r.Awall, ",", 100 * r.share_end, ",", r.mixed_end, ",", r.dist_full))
end
say("")
check(all(s -> s.r.on && s.r.steady, started20), "below its threshold every case started and reached a steady state")
check(off_clean, "at 1.05 of the threshold no case started, and thrombin stayed below K everywhere")

# the highest shear rate, as a share of the threshold, at which thrombin is above K at every height
# somewhere within the 1 mm computed downstream of the patch (bisection to 0.01 of the threshold)
say("")
say("highest shear rate at which thrombin is still above K across the whole vessel (20 um channel)")
say("  TF length um   threshold 1/s   filled up to, 1/s   share of threshold")
filled_to = Dict{Int,Float64}()
for L in lengths
    t = thresholds[L]
    filled(f) = !isnan(reach(L, f * t, H20).dist_full)
    lo, hi = 0.5, 0.995
    if filled(hi)
        lo = hi
    else
        while hi - lo > 0.01
            mid = (lo + hi) / 2
            filled(mid) ? (lo = mid) : (hi = mid)
        end
    end
    filled_to[L] = lo
    say("  ", rpad(L, 14), " ", rpad(r1(t), 15), " ", rpad(r1(lo * t), 19), " ", lo >= 0.995 ? "0.99 or more" : r2(floor(lo * 100) / 100))
    push!(rows, string(H20, ",", L, ",", t, ",", lo * t, ",", lo, ",filled_limit,,,,"))
end

# ---- the 200 um channel of the experiment ----------------------------------------------
say("")
H200 = 200.0
say("channel 200 um tall (the flow experiment); the cases of the Step 2 checks in which coagulation starts")
say("  TF length  shear   wall      height above K     largest height above K     flow-weighted mean")
say("  um         1/s     nM        at patch end, %    anywhere, %                leaving patch, nM")
started200 = []
for (L, g) in ((200, 5.0), (200, 20.0), (200, 27.0), (400, 40.0))
    r = reach(L, g, H200)
    push!(all_runs, r)
    push!(started200, (L = L, g = g, r = r))
    say("  ", rpad(L, 10), " ", rpad(r1(g), 7), " ", rpad(r1(r.Awall), 9), " ", rpad(round(Int, 100 * r.share_end), 18), " ",
        rpad(round(Int, 100 * r.share_max), 26), " ", r2(r.mixed_end))
    push!(rows, string(H200, ",", L, ",", NaN, ",", g, ",", NaN, ",", r.on, ",", r.Awall, ",", 100 * r.share_end, ",", r.mixed_end, ",", r.dist_full))
end
say("")
check(all(s -> s.r.on && s.r.steady, started200), "every one of these cases started and reached a steady state")
worst = maximum(r.balance for r in all_runs)
check(worst < 0.02, "mass balance in every run: release from the patch = outflow + inactivation, largest mismatch " *
                    string(round(100 * worst, digits = 2), "%"))
w5 = started200[1].r.Awall
w40 = started200[end].r.Awall
check(abs(w5 - 30.82) < 0.05 && abs(w40 - 19.92) < 0.05,
      "the longer channel computed here leaves the Step 2 checks unchanged: wall thrombin " * r2(w5) *
      " nM at 5 1/s and " * r2(w40) * " nM for 400 um at 40 1/s (Step 2: 30.82 and 19.92)")

# ---- what was found --------------------------------------------------------------------
say("")
say("what was found")
full20 = [s for s in started20 if !isnan(s.r.dist_full)]
notfull20 = [s for s in started20 if isnan(s.r.dist_full)]
say("  20 um vessel: thrombin above K at every height in ", length(full20), " of the ", length(started20), " started cases",
    isempty(full20) ? "" : string(", from ", round(Int, minimum(s.r.dist_full for s in full20)), " to ",
                                  round(Int, maximum(s.r.dist_full for s in full20)), " um downstream of the patch"))
for f in fractions
    sub = [s for s in started20 if s.f == f]
    n = count(s -> !isnan(s.r.dist_full), sub)
    say("    at ", f, " of the threshold: ", n, " of ", length(sub), " TF lengths",
        n == length(sub) ? "" : string(" (not at ", join([string(s.L) for s in sub if isnan(s.r.dist_full)], ", "), " um)"))
end
isempty(notfull20) || say("  where it did not, the flow-weighted mean leaving the patch was ",
                          r2(minimum(s.r.mixed_end for s in notfull20)), " to ", r2(maximum(s.r.mixed_end for s in notfull20)),
                          " nM (K is ", p.K, " nM): close to its threshold a long patch is only weakly on")
say("  thrombin fills the vessel up to ", r2(floor(minimum(values(filled_to)) * 100) / 100), " to ",
    maximum(values(filled_to)) >= 0.995 ? "0.99 or more" : r2(floor(maximum(values(filled_to)) * 100) / 100),
    " of the threshold shear rate, depending on the TF length (table above)")
say("  200 um channel: thrombin above K in at most ", round(Int, 100 * maximum(s.r.share_max for s in started200)),
    "% of the height (the layer at the wall), and a flow-weighted mean of at most ",
    r2(maximum(s.r.mixed_end for s in started200)), " nM")
say("  So on this grid a started patch in the small vessel puts thrombin above the initiation level across the whole vessel,")
say("  except close to the threshold for the longer TF lengths; in the experiment's channel it never does. That is a necessary")
say("  condition for a blocked vessel, not a proof of one: fibrin and platelets are not modeled, and the other walls are inert.")
say("")
say("what depends on the grid (15 November)")
say("  Above about 30 1/s only the downstream part of a patch switches on, and the cells 5 um long used here make that part")
say("  too long (finer grids show less; scripts/step4.jl, Part 3). The rows above about 30 1/s therefore overstate the thrombin")
say("  leaving the patch, and the table of highest shear rates overstates how close to the threshold thrombin fills the vessel.")
settled = 32.0            # 1/s: at 31.5 1/s the whole patch is on, on every grid tried (scripts/step4.jl, Part 3)
clear = 0.8               # share of the threshold: the threshold itself moves by 2 to 3% with the grid (scripts/grid_check.jl)
stands(s) = s.f * thresholds[s.L] <= settled && s.f <= clear
n_low = count(stands, started20)
n_low_full = count(s -> stands(s) && !isnan(s.r.dist_full), started20)
say("  What stands: of the ", n_low, " started cases up to ", settled, " 1/s and at most ", clear, " of their threshold, thrombin is above K at every height in ",
    n_low_full, ";")
say("  the not-started cases; and the 200 um channel's layer at the wall as an upper limit. (Rows at 0.9 or 0.95 of a threshold are")
say("  within the grid's shift of that threshold, so on a fine grid they may not start at all.)")

open(joinpath(OUT, "step2_lumen_reach.csv"), "w") do io
    println(io, "channel_um,tf_length_um,threshold_per_s,shear_per_s,fraction_of_threshold,started,wall_nM,height_above_K_at_patch_end_pct,flow_weighted_mean_nM,whole_height_above_K_from_um")
    # rows with started = filled_limit give, per TF length, the highest shear rate at which the whole height is above K
    foreach(l -> println(io, l), rows)
end
say("")
say(count(CHECKS), " of ", length(CHECKS), " checks passed")
open(joinpath(OUT, "step2_lumen_reach.txt"), "w") do io
    foreach(l -> println(io, l), LINES)
end
println("wrote results/step2_lumen_reach.txt and results/step2_lumen_reach.csv")
all(CHECKS) || exit(1)
