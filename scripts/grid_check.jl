# What depends on the size of the grid's cells, and what does not (15 November).
#
#   julia --project=. scripts/grid_check.jl          (about 45 to 90 minutes)
#   julia --project=. scripts/grid_check.jl quick    (part 3 only, about 10 to 15 minutes)
#
# Steps 2 and 3 use cells 5 um long. The code review of Step 4 found that some results change
# when the cells are made shorter. This script shows which.
#
# Part 1  The threshold shear rate at which a patch switches on from clean plasma, with cells
#         5 um and 2.5 um long (and, for two of the three cases, 1.25 um). This is the number
#         the rule and the abstract rest on.
# Part 2  Up to what shear rate a 200 um patch that is already on stays on (the upper end of the
#         hysteresis of Step 2), with cells 5 um and 2.5 um long.
# Part 3  How much of a 350 um patch in the 20 um channel switches on from clean plasma, at 0.3,
#         0.5 and 0.65 of its threshold, with cells from 5 um down to 0.625 um long and 1 um or
#         0.5 um tall.
#
# What to expect. Part 1 holds: the threshold moves by about 2% when the cells are halved, and
# by less again when they are halved a second time, so it is settling. Part 2 does not: the upper end
# falls from about 61 1/s to between 40 and 45 1/s. Part 3: at 0.3 and 0.5 of the threshold the
# whole patch is on, on every grid; at 0.65 less and less of it is on as the cells get shorter.
#
# Why. The edge of the switched-on region is about 2 um long, shorter than a 5 um cell, and the
# solver's advection is first order: it spreads thrombin along the vessel as an extra diffusion
# of (flow speed) x (cell length) / 2 would. That lets the switched-on state creep upstream
# against the flow where real diffusion would not carry it.
#
# Writes results/grid_check.txt and results/grid_check.csv (with `quick`: grid_check_quick.txt
# and grid_check_quick.csv, so that a quick run does not replace the files of a full one).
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

"Steady state of the switch on a patch from clean plasma: share of the patch on, flow-weighted thrombin leaving it (nM)."
function switch_state(p, L, shear; H, dx, dy)
    ch, a, b = surface_vessel(p, L, shear; H = H, dy = dy, dx = dx)
    r = run_surface(p, ch; x0 = a, x1 = b, t_end = 1500.0, save = true)
    dxa = ch.L / ch.nx
    i0 = round(Int, a / dxa) + 1
    i1 = round(Int, b / dxa)
    on = count(i -> wall_value(p, r.A[i, 1], ch.dy, p.J_tf)[1] >= p.K, i0:i1)
    first_on = findfirst(i -> wall_value(p, r.A[i, 1], ch.dy, p.J_tf)[1] >= p.K, i0:i1)
    num = 0.0
    den = 0.0
    for k in 1:ch.ny
        y = (k - 0.5) * ch.dy
        u = y * (ch.H - y)
        num += u * r.A[i1, k]
        den += u
    end
    (on = on / (i1 - i0 + 1), from = first_on === nothing ? NaN : (first_on - 1) * dxa / um, leaving = num / den, steady = r.steady,
     cell_x = dxa / um, cell_y = ch.dy / um)
end

function main()
    quick = "quick" in ARGS
    p = SurfaceClotting()
    rows = String[]
    say("HemoOS: what depends on the size of the grid's cells", quick ? " (quick: part 3 only)" : "")
    say("")

    first_steps = Float64[]       # relative change of the threshold on the first halving, one per case
    second_steps = Float64[]      # the same on the second halving, for the cases taken a grid further
    second_ratio = Float64[]      # second change over first change
    if !quick
        # ---- Part 1 -----------------------------------------------------------------------
        say("Part 1. The threshold shear rate from clean plasma (1/s), by the length of the cells")
        say("  channel   TF length   5 um      2.5 um    change    1.25 um   change")
        for (H, dy, L, third) in ((200.0, 2e-6, 200.0, true), (200.0, 2e-6, 100.0, false), (20.0, 1e-6, 350.0, true))
            guess = (H == 200.0 ? 0.14 : 0.18) * L          # the rule of Step 2; the first two searches run from half to twice this
            function threshold(dx, lo, hi)
                r = switch_shear(p, L * um; lo = lo, hi = hi, tol = 0.002, H = H * um, dy = dy, dx = dx)
                isempty(r.note) || error("grid_check: the threshold is outside the searched range (" * r.note * ")")
                r.gamma_crit
            end
            t1 = threshold(5e-6, guess / 2, 2 * guess)
            t2 = threshold(2.5e-6, guess / 2, 2 * guess)
            c1 = (t2 - t1) / t1
            push!(first_steps, c1)
            push!(rows, string("threshold,", H, ",", L, ",5.0,,", t1))
            push!(rows, string("threshold,", H, ",", L, ",2.5,,", t2))
            line = string("  ", rpad(string(round(Int, H), " um"), 9), " ", rpad(string(round(Int, L), " um"), 11), " ", rpad(r2(t1), 9), " ", rpad(r2(t2), 9), " ",
                          rpad(string(r1(100 * c1), "%"), 9), " ")
            if third                                       # a third grid: is the threshold settling?
                t3 = threshold(1.25e-6, 0.95 * t2, 1.01 * t2)
                c2 = (t3 - t2) / t2
                push!(second_steps, c2)
                push!(second_ratio, (t3 - t2) / (t2 - t1))
                push!(rows, string("threshold,", H, ",", L, ",1.25,,", t3))
                say(line, rpad(r2(t3), 9), " ", r1(100 * c2), "%")
            else
                say(line, "-")
            end
        end
        check(maximum(abs, first_steps) < 0.04, "halving the cell length once moves the threshold by less than 4% (by " * r1(100 * minimum(abs, first_steps)) *
              " to " * r1(100 * maximum(abs, first_steps)) * "%)")
        check(all(q -> 0 < q < 1, second_ratio), "the threshold is settling: where the cells were halved a second time, the second change is " *
              join((r2(q) for q in second_ratio), " and ") * " times the first")
        say("")

        # ---- Part 2 -----------------------------------------------------------------------
        say("Part 2. A 200 um patch that is already on (200 um channel): does it stay on when the shear rate is stepped up from 40 1/s?")
        last_on = Dict{Float64,Float64}()
        first_off = Dict{Float64,Float64}()
        for dx in (5e-6, 2.5e-6)
            ch, a, b = surface_vessel(p, 200um, 40.0; dx = dx)
            A_on = zeros(ch.nx, ch.ny)
            A_on[:, 1:3] .= 3 * p.K
            base = run_surface(p, ch; x0 = a, x1 = b, A_init = A_on, save = true)
            cell = round(dx / um, digits = 3)
            say("  cells ", cell, " um long: at 40 1/s ", base.on ? "on" : "off", " (", r2(base.Awall), " nM at the wall)")
            push!(rows, string("already_on,200.0,200.0,", cell, ",40.0,", base.Awall))
            last_on[dx] = base.on ? 40.0 : NaN
            first_off[dx] = NaN
            base.on || continue
            for g in (45.0, 50.0, 55.0, 60.0, 62.0, 64.0)
                chg, ag, bg = surface_vessel(p, 200um, g; dx = dx)
                r = run_surface(p, chg; x0 = ag, x1 = bg, A_init = base.A, t_end = 1200.0)
                say("    stepped to ", g, " 1/s: ", r.on ? "on" : "off", " (", r2(r.Awall), " nM)")
                push!(rows, string("already_on,200.0,200.0,", cell, ",", g, ",", r.Awall))
                if r.on
                    last_on[dx] = g
                else
                    first_off[dx] = g
                    break
                end
            end
        end
        say("  stays on up to ", r1(last_on[5e-6]), " 1/s with cells 5 um long (off at ", r1(first_off[5e-6]), "), up to ", r1(last_on[2.5e-6]),
            " 1/s with cells 2.5 um long (off at ", r1(first_off[2.5e-6]), ")")
        check(last_on[5e-6] >= 60.0 && first_off[5e-6] <= 64.0, "with cells 5 um long an active patch stays on up to about 61 1/s, as the Step 2 notes say")
        check(last_on[2.5e-6] < last_on[5e-6] - 10, "known limit, still present: with cells 2.5 um long it shuts off at a much lower shear rate (the upper end of the hysteresis is not a converged result)")
        say("")
    end

    # ---- Part 3 ---------------------------------------------------------------------------
    say("Part 3. How much of a 350 um patch switches on from clean plasma (20 um channel; threshold 63.0 1/s with cells 5 um long)")
    say("  share of    shear   cells, um          share of the patch   switched on from, um    thrombin leaving")
    say("  threshold   1/s     long x tall        switched on, %       after the patch start   the patch, nM")
    thr = 63.0
    grids = ((5e-6, 1.0000001e-6), (2.5e-6, 1.0000001e-6), (1.25e-6, 1.0000001e-6), (0.625e-6, 1.0000001e-6), (1.25e-6, 0.5e-6), (0.625e-6, 0.5e-6))
    st = Dict{Tuple{Float64,Int},Any}()
    for f in (0.3, 0.5, 0.65), (k, (dx, dy)) in enumerate(grids)
        s = switch_state(p, 350um, f * thr; H = 20um, dx = dx, dy = dy)
        st[(f, k)] = s
        say("  ", rpad(f, 11), " ", rpad(r1(f * thr), 7), " ", rpad(string(round(s.cell_x, digits = 3), " x ", round(s.cell_y, digits = 1)), 18), " ", rpad(r1(100 * s.on), 20), " ",
            rpad(r1(s.from), 23), " ", r2(s.leaving), s.steady ? "" : "   (not steady)")
        push!(rows, string("patch_on,20.0,350.0,", s.cell_x, ",", f * thr, ",", 100 * s.on, ",", s.cell_y, ",", s.leaving))
    end
    say("")
    for f in (0.3, 0.5)
        all_on = all(st[(f, k)].on >= 0.98 for k in eachindex(grids))
        spread = maximum(st[(f, k)].leaving for k in eachindex(grids)) - minimum(st[(f, k)].leaving for k in eachindex(grids))
        check(all_on && spread <= 0.01 * st[(f, 1)].leaving, "at " * string(f) * " of the threshold the whole patch is on, on every grid, and thrombin leaving the patch agrees within 1%")
    end
    check(st[(0.65, 4)].on < st[(0.65, 1)].on - 0.2, "known limit, still present: at 0.65 of the threshold less of the patch is on as the cells get shorter (not a converged result)")
    say("")
    say("what this means")
    if quick
        say("  (quick run: Parts 1 and 2, the threshold and the hysteresis, were skipped)")
    else
        span(v) = (a = r1(100 * minimum(abs, v)); b = r1(100 * maximum(abs, v)); a == b ? a : string(a, " to ", b))
        say("  The threshold at which clotting starts holds on finer grids: it falls by ", span(first_steps), "% when the cells are halved once and by ",
            span(second_steps), "% more when they are halved again.")
    end
    say("  Two things do not hold on finer grids: how far the hysteresis extends, and how much of a started patch is on above")
    say("  about 30 1/s. Use the model's 'does it start' answers. Do not quote how strongly a patch is on near its threshold, or")
    say("  the upper end of the hysteresis, until the solver has a second-order advection scheme or finer cells on the patch.")

    open(joinpath(OUT, quick ? "grid_check_quick.csv" : "grid_check.csv"), "w") do io
        println(io, "what,channel_um,tf_length_um,cell_length_um,shear_per_s,value,cell_height_um,thrombin_leaving_patch_nM")
        # value: threshold in 1/s (what = threshold), wall thrombin in nM (already_on), share of the patch on in % (patch_on)
        foreach(l -> println(io, l), rows)
    end
    say("")
    say(count(CHECKS), " of ", length(CHECKS), " checks passed")
    open(joinpath(OUT, quick ? "grid_check_quick.txt" : "grid_check.txt"), "w") do io
        foreach(l -> println(io, l), LINES)
    end
    println("wrote results/", quick ? "grid_check_quick.txt and results/grid_check_quick.csv" : "grid_check.txt and results/grid_check.csv")
    all(CHECKS) || exit(1)
end

main()
