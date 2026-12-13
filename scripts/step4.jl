# Step 4 (first version): once clotting has started, does a fibrin gel close the vessel?
#
#   julia --project=. scripts/step4.jl          (about 10 to 30 minutes)
#
# Step 2 decides whether clotting starts on a tissue-factor (TF) patch. The array calculation of
# Step 3 then treats the vessel as blocked. This script puts a first model between the two:
# thrombin converts the plasma's fibrinogen to fibrin, fibrin gels where enough of it has formed
# next to a wall or to gel, the gel narrows the vessel, and the flow is recomputed
# (src/fibrin.jl). Everything here is for a channel 20 um tall, the stand-in for a tumor vessel,
# with 350 um of exposed TF, the length at which half of the vessels of the Step 3 array clot.
#
# Part 1  How fast fibrin gels in still plasma at a given thrombin level.
# Part 2  A patch that is switched on along its whole length (it releases thrombin at the model's
#         rate everywhere), flow held fixed, no gel allowed: how far downstream of the patch the
#         plasma passes the gel point. Then the same with only the downstream part of the patch on.
# Part 3  The Step 2 switch itself: how much of the patch switches on, on the usual grid and on
#         finer ones. At half the threshold shear rate the whole patch is on, on every grid. Nearer
#         the threshold only the downstream part is, and how much depends on the grid: there the
#         usual grid overstates the thrombin released. This is why Part 2 gives two cases.
# Part 4  Gel allowed, pressure drop held fixed (and, for contrast, the flow rate): does the vessel
#         close, and when?
# Part 5  What the answer depends on: five times the thrombin release (the release measured on TF
#         surfaces in whole blood), as a fixed release and from a switch five times as strong, and
#         fibrin gelling ten times more slowly.
# Part 6  What Parts 2 to 4 mean for the vessel array of Step 3: of the vessels in which clotting
#         starts, how many would also close, as an upper and a lower estimate.
# Part 7  Grid check, and pictures: three stills and a page that plays one run back.
#
# The kinetic constants are from the literature and nothing is fitted. They were seen only in
# search-engine excerpts of the papers (refs/step4_notes.md lists them): read them in the papers
# before quoting a number. Plasma only: no platelets, no red cells.
#
# Writes results/step4.txt, step4_reach.csv, step4_grid.csv, step4_closure.csv, step4_array.csv
# and, in figures/, step4_before.svg, step4_closed.svg, step4_after.svg, step4_flow.svg and
# step4_clot.html.
using HemoOS

const OUT = joinpath(@__DIR__, "..", "results")
const FIG = joinpath(@__DIR__, "..", "figures")
mkpath(OUT)
mkpath(FIG)
const LINES = String[]
say(s...) = (line = string(s...); println(line); push!(LINES, line); flush(stdout))
const CHECKS = Bool[]
function check(ok::Bool, what::AbstractString)
    push!(CHECKS, ok)
    say(ok ? "PASS  " : "FAIL  ", what)
end
r0(x) = isnan(x) ? "-" : string(round(Int, x))
r1(x) = isnan(x) ? "-" : string(round(x, digits = 1))
r2(x) = isnan(x) ? "-" : string(round(x, digits = 2))
const um = 1e-6

"Distance beyond the end of the patch, for the tables."
function where_text(d_um::Real, down_um::Real)
    isnan(d_um) && return string("not within ", round(Int, down_um))
    d_um <= 0 ? "on the patch" : string(round(Int, d_um))
end

"Thrombin and fibrinogen balances of a steady run without gel, as relative mismatches."
function balances(r, ch, m, p)
    st = r.state
    made = ch.dx * sum(st.J)                                              # nM m^2/s per unit width
    out = sum(st.A[ch.nx, j] * st.fx[ch.nx + 1, j] for j in 1:ch.ny)
    lost = p.kinh * sum(st.A) * ch.dx * ch.dy
    fin = sum(st.fx[1, j] for j in 1:ch.ny) * m.F0
    fout = sum((st.F[ch.nx, j] + st.P[ch.nx, j]) * st.fx[ch.nx + 1, j] for j in 1:ch.ny)
    (thrombin = abs(made - out - lost) / made, fibrinogen = abs(fin - fout) / fin)
end

"Share of a standard normal population below `z` (Abramowitz and Stegun 26.2.17, error below 1e-7)."
function normal_cdf(z)
    t = 1 / (1 + 0.2316419 * abs(z))
    tail = exp(-z^2 / 2) / sqrt(2pi) * t * (0.319381530 + t * (-0.356563782 + t * (1.781477937 + t * (-1.821255978 + t * 1.330274429))))
    z >= 0 ? 1 - tail : tail
end

"Flow-weighted mean thrombin leaving the patch (nM)."
mixed_thrombin(st, ch) = sum(st.A[last(ch.ipatch), j] * st.fx[last(ch.ipatch) + 1, j] for j in 1:ch.ny) / st.Q

"""
Steady state of the Step 2 switch on a patch, from clean plasma, with the Step 2 solver: the share
of the patch that is switched on (wall thrombin at or above K), the mean release over the patch as
a share of the full rate J_amp, and the flow-weighted thrombin leaving the patch (nM).
"""
function switch_state(p, L, shear; H, dx, dy = 1.0000001e-6)
    ch, a, b = surface_vessel(p, L, shear; H = H, dy = dy, dx = dx)
    r = run_surface(p, ch; x0 = a, x1 = b, t_end = 1500.0, save = true)
    dxa = ch.L / ch.nx
    i0 = round(Int, a / dxa) + 1
    i1 = round(Int, b / dxa)
    on = 0
    rel = 0.0
    for i in i0:i1
        w, j = wall_value(p, r.A[i, 1], ch.dy, p.J_tf)
        on += w >= p.K
        rel += j
    end
    num = 0.0
    den = 0.0
    for k in 1:ch.ny
        y = (k - 0.5) * ch.dy
        u = y * (ch.H - y)
        num += u * r.A[i1, k]
        den += u
    end
    n = i1 - i0 + 1
    (on = on / n, release = rel / n / p.J_amp, leaving = num / den, steady = r.steady, cell = dxa)
end

"""
Largest shear rate whose distance is at most `len`, with straight lines between the points
`(shear, distance)`, as `(shear, cut)`. `shear` is NaN if no point qualifies. `cut` says that the
answer is a computed point beyond which nothing is known (the last point, or the next distance
is not reached within the computed stretch): the true value is then that shear rate or more.
"""
function closes_below(pts, len)
    k = findlast(q -> !isnan(q[2]) && q[2] <= len, pts)
    k === nothing && return (shear = NaN, cut = false)
    (k == length(pts) || isnan(pts[k + 1][2])) && return (shear = pts[k][1], cut = true)
    (shear = pts[k][1] + (len - pts[k][2]) / (pts[k + 1][2] - pts[k][2]) * (pts[k + 1][1] - pts[k][1]), cut = false)
end

function main()
    p = SurfaceClotting()
    m = FibrinModel()
    L_tf = 350.0
    H = 20.0
    full_rate = p.J_amp                  # nM*m/s: what a switched-on stretch of the patch releases
    say("HemoOS Step 4 (first version): once clotting has started, does a fibrin gel close the vessel?")
    say("channel ", round(Int, H), " um tall, ", round(Int, L_tf), " um of exposed TF, plasma; fibrinogen ", m.F0, " uM, kcat ", m.kcat,
        " 1/s, Km ", m.Km, " uM, gel point at ", round(Int, 100 * m.theta), "% of the fibrinogen converted")
    say("")

    # ---- Part 1 ---------------------------------------------------------------------------
    say("Part 1. Still plasma held at a constant thrombin level: time to the gel point")
    for a in (2.0, 5.0, 10.0, 20.0)
        say("  thrombin ", rpad(a, 5), " nM: ", r1(gel_time(m, a)), " s")
    end
    say("  (inversely proportional to thrombin; clinical clotting times are about ten times longer or more, see the notes)")
    say("")

    thr = switch_shear(p, L_tf * um; lo = 2.0, hi = 2000.0, tol = 0.002, H = H * um, dy = 1e-6).gamma_crit
    say("threshold shear rate of Step 2 for this patch and channel: ", r1(thr), " 1/s (clotting starts below it)")
    say("")
    shares = (0.5, 0.65, 0.8, 0.9, 0.95, 1.0)                # of the threshold shear rate (1.0: at the threshold itself)
    part_shares = (0.5, 0.55, 0.6, 0.65, 0.8, 0.9, 0.95)     # the cases with only the downstream part of the patch on
    down2 = 3000.0
    reach_rows = String[]
    full = Dict{Float64,Any}()
    part = Dict{Float64,Any}()

    # Fixed flow, no gel, a stretch of L_on um releasing `rate`: where the gel point is reached. Distances from the END of the stretch.
    function reach_run(L_on, shear, rate; fibrin = m, down = down2, dx = 5e-6, dy = 1e-6)
        ch = clot_channel(L_on * um, shear; H = H * um, up = (160 + L_tf - L_on) * um, down = down * um, dx = dx, dy = dy)
        r = run_clot(fibrin, p, ch; mode = :flow, gel = false, t_end = 1500.0, steady_rtol = 1e-5, flux = rate)
        g = gel_reach(r.state, ch, fibrin)
        b = balances(r, ch, fibrin, p)
        (dw = g.x_wall / um - L_on, dt = g.x_top / um - L_on, df = g.x_full / um, am = mixed_thrombin(r.state, ch),
         out = 100 * g.c_out_mixed, steady = r.steady, bal_a = b.thrombin, bal_f = b.fibrinogen)
    end
    function reach_line(f, g, down)
        string(rpad(f, 10), " ", rpad(r1(f * thr), 7), " ", rpad(r2(g.am), 18), " ", rpad(r1(gel_time(m, g.am)), 20), " ",
               rpad(where_text(g.dw, down), 15), " ", rpad(where_text(g.dt, down), 15), " ", rpad(where_text(g.df, down), 20), " ", r0(g.out))
    end

    # ---- Part 2 ---------------------------------------------------------------------------
    say("Part 2. Flow held fixed, no gel allowed: where the plasma passes the gel point (steady state, ", round(Int, down2), " um computed after the patch)")
    say("  (a) the patch switched on along its whole length: it releases ", full_rate, " nM*m/s (1e-13 nmol/um^2/s) everywhere")
    say("  share of   shear   thrombin leaving   gel time of still    gel point reached, um after the END of the patch     fibrinogen converted")
    say("  threshold  1/s     the patch, nM      plasma at that, s    lower wall      upper wall      whole vessel         at the outlet, %")
    steady_all = true
    worst_a = 0.0
    worst_f = 0.0
    for f in shares
        g = reach_run(L_tf, f * thr, full_rate)
        full[f] = g
        steady_all &= g.steady
        worst_a = max(worst_a, g.bal_a)
        worst_f = max(worst_f, g.bal_f)
        say("  ", reach_line(f, g, down2))
        push!(reach_rows, string("whole patch on,1,", L_tf, ",", f, ",", f * thr, ",", g.am, ",", g.dw, ",", g.dt, ",", g.df, ",", g.out))
    end
    say("  (b) only the downstream part of the patch switched on. On a fine grid, and with no spreading along the vessel, the switch turns")
    say("      on from the point where the thrombin made by the tissue factor alone has built up enough; at a share f of the threshold")
    say("      that point lies about f of the way along the patch (Part 3). So the last (1 - f) of the patch releases, the rest does not.")
    say("      (At 0.5 itself the whole patch is on, Part 3; the 0.5 row is the limit for shear rates just above it.)")
    say("  share of   shear   length switched   thrombin leaving   gel point reached, um after the END of the patch     fibrinogen converted")
    say("  threshold  1/s     on, um            the patch, nM      lower wall      upper wall      whole vessel         at the outlet, %")
    for f in part_shares
        L_on = (1 - f) * L_tf
        g = reach_run(L_on, f * thr, full_rate)
        part[f] = g
        steady_all &= g.steady
        worst_a = max(worst_a, g.bal_a)
        worst_f = max(worst_f, g.bal_f)
        say("  ", rpad(f, 10), " ", rpad(r1(f * thr), 7), " ", rpad(r1(L_on), 17), " ", rpad(r2(g.am), 18), " ",
            rpad(where_text(g.dw, down2), 15), " ", rpad(where_text(g.dt, down2), 15), " ", rpad(where_text(g.df, down2), 20), " ", r0(g.out))
        push!(reach_rows, string("downstream part on,1,", L_on, ",", f, ",", f * thr, ",", g.am, ",", g.dw, ",", g.dt, ",", g.df, ",", g.out))
    end
    say("")
    check(steady_all, "every run of Part 2 reached a steady state")
    check(worst_a < 0.01 && worst_f < 0.01, "balances at the steady state: thrombin released = carried out + inactivated (largest mismatch " *
          string(round(100 * worst_a, digits = 2), "%), fibrinogen in = fibrinogen + fibrin out (", round(100 * worst_f, digits = 2), "%)"))
    far(g, key) = isnan(getfield(g, key)) ? Inf : getfield(g, key)
    ordered(d, keys_) = all(issorted([far(d[f], key) for f in keys_]) for key in (:dw, :dt, :df))
    falling(d, keys_, key) = issorted([getfield(d[f], key) for f in keys_]; rev = true)
    check(ordered(full, shares) && falling(full, shares, :out), "whole patch on: the faster the flow, the farther downstream the gel point is reached and the less fibrinogen is converted")
    check(ordered(part, part_shares) && falling(part, part_shares, :out) && falling(part, part_shares, :am),
          "downstream part on: the same, and less thrombin leaves the patch at each higher shear rate (tested on the conversion and the thrombin, which are finite in every row)")
    both = [f for f in part_shares if f in shares]
    check(all(far(part[f], :dw) > far(full[f], :dw) && part[f].am < full[f].am for f in both),
          "with only the downstream part on, less thrombin leaves the patch and the gel point lies farther downstream")
    say("")

    # ---- Part 3 ---------------------------------------------------------------------------
    say("Part 3. The Step 2 switch itself, from clean plasma: how much of the patch switches on (Step 2 solver; cells 1 um tall)")
    say("  share of    cell length   share of the patch   mean release, % of   thrombin leaving")
    say("  threshold   um            switched on, %       the full rate        the patch, nM")
    grid_rows = String[]
    sw = Dict{Tuple{Float64,Float64},Any}()
    for f in (0.5, 0.65, 0.8), dxg in (5.0, 2.5, 1.25)
        s = switch_state(p, L_tf * um, f * thr; H = H * um, dx = dxg * um)
        sw[(f, dxg)] = s
        say("  ", rpad(f, 11), " ", rpad(dxg, 13), " ", rpad(r1(100 * s.on), 20), " ", rpad(r1(100 * s.release), 20), " ", r2(s.leaving), s.steady ? "" : "   (not steady)")
        push!(grid_rows, string(f, ",", f * thr, ",", dxg, ",", 100 * s.on, ",", 100 * s.release, ",", s.leaving))
    end
    say("  At half the threshold the whole patch is on, on every grid, and releases at the full rate: case (a) of Part 2 is this model's")
    say("  answer there. At 0.65 and 0.8 of the threshold the usual grid (5 um) shows nearly the whole patch on, and finer grids show less:")
    say("  the 5 um numbers overstate the thrombin released there, and the answer has not settled even at 1.25 um. On a fine grid the")
    say("  switched-on stretch should end up between case (b) of Part 2 and the whole patch.")
    say("")
    half = [sw[(0.5, d)] for d in (5.0, 2.5, 1.25)]
    check(all(s -> s.steady && s.on >= 0.98 && s.release >= 0.97, half) && maximum(s.leaving for s in half) - minimum(s.leaving for s in half) <= 0.01 * half[1].leaving,
          "at half the threshold the whole patch is on at the full rate on all three grids, and thrombin leaving the patch agrees within 1%")
    check(sw[(0.8, 1.25)].release < sw[(0.8, 5.0)].release - 0.1 && sw[(0.65, 1.25)].release < sw[(0.65, 5.0)].release - 0.05,
          "known limit, still present: nearer the threshold the release falls as the grid is refined (not a converged result)")
    chs = clot_channel(L_tf * um, 0.5 * thr; H = H * um, down = 1000 * um, dy = 1e-6)
    rs = run_clot(m, p, chs; mode = :flow, gel = false, t_end = 1500.0, steady_rtol = 1e-5)
    gs = gel_reach(rs.state, chs, m)
    ams = mixed_thrombin(rs.state, chs)
    say("  the Step 4 solver with the Step 2 switch at half the threshold: thrombin leaving the patch ", r2(ams), " nM, whole vessel past the gel point from ",
        r0(gs.x_full / um), " um after the patch; with the fixed release of Part 2(a): ", r2(full[0.5].am), " nM and ", r0(full[0.5].df), " um")
    check(rs.steady && !isnan(rs.t_on) && abs(ams - full[0.5].am) <= 0.03 * full[0.5].am && abs(gs.x_full / um - full[0.5].df) <= 0.15 * full[0.5].df + 10,
          "at half the threshold the switch and the fixed release agree (thrombin within 3%, distance within 15% plus 10 um)")
    cho = clot_channel(L_tf * um, 1.05 * thr; H = H * um, down = 1000 * um, dy = 1e-6)
    roff = run_clot(m, p, cho; mode = :flow, gel = false, t_end = 300.0, steady_rtol = 1e-5)
    goff = gel_reach(roff.state, cho, m)
    say("  the switch at 1.05 of the threshold (", r1(1.05 * thr), " 1/s): not started; largest conversion anywhere ", r1(100 * maximum(roff.state.P) / m.F0), "%")
    check(isnan(roff.t_on) && isnan(goff.x_wall) && maximum(roff.state.P) < 0.05 * m.F0,
          "at 1.05 of the threshold clotting does not start and less than 5% of the fibrinogen is converted anywhere")
    say("")

    # ---- Part 4 ---------------------------------------------------------------------------
    say("Part 4. Gel allowed, pressure drop held fixed (two rows with the flow rate held fixed, for contrast): does the vessel close?")
    say("  thrombin        share of   vessel after     first gel   too narrow for      flow below    outcome")
    say("  from            threshold  the patch, um    at, s       red cells at, s     1% at, s")
    closure_rows = String[]
    flows = Any[]
    function closure(f, down, mode; rate = nothing, snapshot = 0.0, after = 5.0, show = true)
        ch = clot_channel(L_tf * um, f * thr; H = H * um, down = down * um, dy = 1e-6)
        r = run_clot(m, p, ch; mode = mode, t_end = 600.0, steady_rtol = 1e-5, snapshot_every = snapshot, after_block = after, flux = rate, record_every = 0.25)
        st = r.state
        layer = (maximum(st.kb) + maximum(st.kt)) * ch.dy / um
        filled = any(i -> st.kb[i] + st.kt[i] >= ch.ny, 1:ch.nx)       # a column filled with gel from wall to wall
        outcome = !isnan(r.t_stop_flow) ? (filled ? "closed: the gel spans the vessel" : r.min_gap <= 0 ? "closed: no passage left between neighbouring columns" :
                                           string("flow stopped; smallest opening ", r1(r.min_gap / um), " um")) :
                  isnan(r.t_gel) ? string("no gel (", r.steady ? "steady" : "still changing", " after ", r0(r.t), " s)") :
                  string("gel on the wall, up to ", r0(layer), " um thick; flow ", r0(100 * r.Q), "% after ", r0(r.t), " s", r.steady ? " (steady)" : "")
        src = rate === nothing ? "switch" : "whole patch on"
        if show
            say("  ", rpad(src, 15), " ", rpad(f, 10), " ", rpad(string(round(Int, down), mode === :flow ? " (fixed flow)" : ""), 16), " ", rpad(r1(r.t_gel), 11), " ",
                rpad(r1(r.t_rbc), 19), " ", rpad(r1(r.t_stop_flow), 13), " ", outcome)
            push!(closure_rows, string(src, ",", f, ",", f * thr, ",", down, ",", mode, ",", r.t_on, ",", r.t_gel, ",", r.t_rbc, ",", r.t_stop_flow, ",", r.Q, ",", r.min_gap / um))
        end
        (r, ch)
    end
    closed(r) = !isnan(r.t_stop_flow)
    in_order(r) = closed(r) && r.t_on <= r.t_gel <= r.t_stop_flow && (isnan(r.t_rbc) || r.t_gel <= r.t_rbc)
    # the Step 2 switch at half the threshold, where it is the same on every grid
    ra, _ = closure(0.5, 50.0, :pressure)
    rb, _ = closure(0.5, 400.0, :pressure)
    push!(flows, ("the switch at 0.5 of the threshold", 400.0, rb.history))
    rflow, _ = closure(0.5, 50.0, :flow)
    rflow400, _ = closure(0.5, 400.0, :flow)
    ok_switch = closed(ra) && closed(rb) && in_order(ra) && in_order(rb)
    # the patch on along its whole length at 0.8 and 0.95: a shorter and a longer vessel than Part 2(a) says is needed
    ok_short = true
    ok_long = true
    for f in (0.8, 0.95)
        g = full[f]
        short = max(50.0, 50 * floor((g.dw - 100) / 50))
        long = max(200.0, 100 * ceil((g.df + 200) / 100))
        r, _ = closure(f, short, :pressure; rate = full_rate)
        ok_short &= isnan(r.t_gel)
        r, _ = closure(f, long, :pressure; rate = full_rate)
        ok_long &= in_order(r)
        push!(flows, ("whole patch on at " * string(f) * " of the threshold", long, r.history))
    end
    say("  the shortest vessel that closes with the whole patch on at 0.8 of the threshold, in steps of 50 um:")
    crit_lo = NaN
    crit_hi = NaN
    start = 50 * floor(full[0.8].dw / 50) - 50
    for down in (start, start + 50, start + 100, start + 150, start + 200)
        r, _ = closure(0.8, down, :pressure; rate = full_rate)
        if closed(r)
            crit_hi = down
            break
        else
            crit_lo = down
        end
    end
    say("  closes from ", r0(crit_hi), " um after the patch (not at ", r0(crit_lo), "); Part 2(a) put the gel point at the lower wall at ", r0(full[0.8].dw), " um")
    say("")
    check(ok_switch, "the Step 2 switch at half the threshold closes a vessel that ends 50 um after the patch and one that ends 400 um after it, " *
          "in the order: clotting starts, first gel, flow stops")
    check(!closed(rflow) && !isnan(rflow.t_gel) && rflow.steady && closed(rflow400),
          "with the flow rate held fixed instead, the vessel that ends 50 um after the patch gets a layer of gel and stays open (steady), " *
          "and the one that ends 400 um after it closes as well")
    check(ok_short, "with the whole patch on, a vessel shorter than Part 2(a) says is needed forms no gel")
    check(ok_long, "and a longer one closes")
    check(!isnan(crit_hi) && abs(crit_hi - full[0.8].dw) <= 100, "the shortest vessel that closes is within 100 um of where Part 2(a) puts the gel point at the lower wall")
    say("")

    # ---- Part 5 ---------------------------------------------------------------------------
    say("Part 5. What the answer depends on")
    say("  (a) five times more thrombin, 5e-4 nM*m/s = 5e-13 nmol/um^2/s: as a fixed release for both cases of Part 2, then from a stronger switch")
    say("      patch          share of   thrombin leaving   gel point reached, um after the END of the patch     vessel with 100 um after the patch,")
    say("      switched on    threshold  the patch, nM      lower wall      upper wall      whole vessel         fixed pressure: flow below 1% at, s")
    strong_full = Dict{Float64,Bool}()
    strong_part = Dict{Float64,Bool}()
    for (name, fs, on_len, store) in (("whole", (0.5, 0.8, 0.95), f -> L_tf, strong_full), ("downstream", (0.65, 0.8, 0.95), f -> (1 - f) * L_tf, strong_part))
        for f in fs
            L_on = on_len(f)
            g = reach_run(L_on, f * thr, 5 * full_rate; down = 1000.0)
            chc = clot_channel(L_on * um, f * thr; H = H * um, up = (160 + L_tf - L_on) * um, down = 100 * um, dy = 1e-6)   # the same vessel in both cases
            rc = run_clot(m, p, chc; mode = :pressure, t_end = 300.0, steady_rtol = 1e-5, flux = 5 * full_rate)
            store[f] = !isnan(rc.t_stop_flow)
            say("      ", rpad(name, 14), " ", rpad(f, 10), " ", rpad(r1(g.am), 18), " ", rpad(where_text(g.dw, 1000), 15), " ", rpad(where_text(g.dt, 1000), 15), " ",
                rpad(where_text(g.df, 1000), 20), " ", isnan(rc.t_stop_flow) ? (isnan(rc.t_gel) ? "no gel" : "gel, stays open") : r1(rc.t_stop_flow))
            push!(reach_rows, string(name == "whole" ? "whole patch on" : "downstream part on", ",5,", L_on, ",", f, ",", f * thr, ",", g.am, ",", g.dw, ",", g.dt, ",", g.df, ",", g.out))
        end
    end
    say("      the same release from a switch five times as strong (J_amp x 5 and J_tf / 5, which leaves the threshold where it is); clotting")
    say("      has to start by itself; cells 0.5 um tall, which this steeper switch needs:")
    q = alternative_switch(5.0)
    strong_switch = true
    for f in (0.8, 0.95)
        s5 = switch_state(q, L_tf * um, f * thr; H = H * um, dx = 5e-6, dy = 0.5e-6)
        s1 = switch_state(q, L_tf * um, f * thr; H = H * um, dx = 1.25e-6, dy = 0.5e-6)
        chq = clot_channel(L_tf * um, f * thr; H = H * um, down = 100 * um, dy = 0.5e-6)
        rq = run_clot(m, q, chq; mode = :pressure, t_end = 300.0, steady_rtol = 1e-5)
        strong_switch &= s5.on >= 0.98 && s1.on >= 0.98 && !isnan(rq.t_stop_flow)
        say("      share of threshold ", f, ": ", r0(100 * s5.on), "% of the patch on with cells 5 um long, ", r0(100 * s1.on), "% with 1.25 um; ", r1(s1.leaving),
            " nM leave the patch; the vessel with 100 um after the patch: started ", r1(rq.t_on), " s, flow below 1% at ", r1(rq.t_stop_flow), " s")
    end
    strength(model, shear) = model.J_amp / (model.K * sqrt(model.D * shear))
    say("      (how strongly the switch holds against the flow, J_amp / (K sqrt(D shear)): ", r2(strength(q, 0.95 * thr)), " here; for the model's own switch ",
        r2(strength(p, 0.5 * thr)), " at half the")
    say("      threshold, where the whole patch is on, and ", r2(strength(p, 0.65 * thr)), " at 0.65 of it, where only part is: Part 3)")
    check(all(values(strong_full)), "with five times the thrombin release and the whole patch on, every one of the three shear rates closes a vessel that ends 100 um after the patch")
    check(strong_switch, "a switch five times as strong has the whole patch on at 0.8 and 0.95 of the threshold on both grids, and closes that vessel: the whole-patch rows are the model's answer for five times the release")
    check(strong_part[0.65] && !strong_part[0.8] && !strong_part[0.95],
          "what-if only (the stronger switch does not stay in this state): with five times the release on the downstream part alone, that vessel would close at 0.65 of the threshold and not at 0.8 or 0.95")
    say("  (b) fibrin gelling ten times more slowly (kcat divided by 10), the whole patch on at the model's rate:")
    slow = FibrinModel(kcat = m.kcat / 10)
    slow_g = Dict{Float64,Any}()
    for (f, down) in ((0.5, 5000.0), (0.8, 8000.0))
        g = reach_run(L_tf, f * thr, full_rate; fibrin = slow, down = down)
        slow_g[f] = g
        say("      share of threshold ", f, ": lower wall ", where_text(g.dw, down), ", whole vessel ", where_text(g.df, down),
            " um after the patch (", r0(down), " um computed); converted at the outlet ", r0(g.out), "%")
        push!(reach_rows, string("whole patch on slow fibrin,1,", L_tf, ",", f, ",", f * thr, ",", g.am, ",", g.dw, ",", g.dt, ",", g.df, ",", g.out))
    end
    slow_factor = slow_g[0.5].df / full[0.5].df
    say("      at half the threshold the whole vessel passes the gel point ", r0(slow_factor), " times farther downstream than with the literature's rate (", r0(full[0.5].df), " um)")
    say("")

    # ---- Part 6 ---------------------------------------------------------------------------
    say("Part 6. What this means for the vessel array of Step 3 (shear rates log-normal, mean 77 1/s, coefficient of variation 0.7)")
    sig = sqrt(log(1 + 0.7^2))
    mu = log(77.0) - sig^2 / 2
    below(shear) = normal_cdf((log(shear) - mu) / sig)
    started = below(thr)
    say("  clotting starts in the ", r1(100 * started), "% of vessels below ", r1(thr), " 1/s. A vessel is counted as closing if the gel point is reached at its")
    say("  lower wall before the vessel ends (Part 2); in the gel runs of Part 4 closing needed a few tens of um more than that.")
    say("  Upper estimate: every patch that starts is on along its whole length (Part 2a). Lower estimate: that holds only up to")
    say("  half the threshold, where finer grids confirm it (Part 3); above that only the downstream part of the patch is on")
    say("  (Part 2b). Straight lines between the computed shear rates.")
    say("  vessel after     upper estimate                               lower estimate")
    say("  the patch, um    closes below, 1/s   share of the vessels     closes below, 1/s   share of the vessels")
    say("                                       that started, %                              that started, %")
    pts_full = [(f * thr, full[f].dw) for f in shares]
    pts_part = [(f * thr, part[f].dw) for f in part_shares]
    array_rows = String[]
    up250 = NaN
    lo250 = NaN
    for len in (50.0, 100.0, 250.0, 500.0, 1000.0, 2000.0)
        up = closes_below(pts_full, len)
        lo = far(part[first(part_shares)], :dw) <= len ? closes_below(pts_part, len) :
             (full[first(shares)].dw <= len ? (shear = first(shares) * thr, cut = false) : (shear = NaN, cut = false))
        s_up = isnan(up.shear) ? 0.0 : 100 * below(up.shear) / started
        s_lo = isnan(lo.shear) ? 0.0 : 100 * below(lo.shear) / started
        len == 250.0 && ((up250, lo250) = (s_up, s_lo))
        all_up = up.cut && up.shear >= thr * (1 - 1e-9)             # the last point of the upper case is the threshold itself: every started vessel
        say("  ", rpad(round(Int, len), 16), " ", rpad(isnan(up.shear) ? "-" : r1(up.shear) * (all_up ? " (all)" : up.cut ? " or more" : ""), 19), " ",
            rpad(r0(s_up) * (up.cut && !all_up ? " or more" : ""), 24), " ",
            rpad(isnan(lo.shear) ? "-" : r1(lo.shear) * (lo.cut ? " or more" : ""), 19), " ", r0(s_lo), lo.cut ? " or more" : "")
        push!(array_rows, string(len, ",", up.shear, ",", s_up, ",", up.cut && !all_up, ",", lo.shear, ",", s_lo, ",", lo.cut))
    end
    margin = 50.0                                   # um: what closing needed beyond the gel point's distance at 0.8 of the threshold (Part 4)
    up_m = closes_below(pts_full, 250.0 - margin)
    lo_m = far(part[first(part_shares)], :dw) <= 250.0 - margin ? closes_below(pts_part, 250.0 - margin) :
           (full[first(shares)].dw <= 250.0 - margin ? (shear = first(shares) * thr, cut = false) : (shear = NaN, cut = false))
    up250m = isnan(up_m.shear) ? 0.0 : 100 * below(up_m.shear) / started
    lo250m = isnan(lo_m.shear) ? 0.0 : 100 * below(lo_m.shear) / started
    say("  (if closing needs ", r0(margin), " um more than the gel point's distance, as in Part 4, the 250 um row reads ", r0(up250m), "% and ", r0(lo250m), "% instead of ",
        r0(up250), "% and ", r0(lo250), "%)")
    say("  (the model's own thrombin release. With five times the release the switch holds the whole patch on right up to the threshold,")
    say("  and every started vessel closes within 100 um: Part 5a)")
    say("")

    # ---- Part 7 ---------------------------------------------------------------------------
    say("Part 7. Grid check and pictures")
    say("  the whole patch on at 0.8 of the threshold, 1500 um computed after the patch:")
    base = reach_run(L_tf, 0.8 * thr, full_rate; down = 1500.0)
    fine_y = reach_run(L_tf, 0.8 * thr, full_rate; down = 1500.0, dy = 0.5e-6)
    fine_x = reach_run(L_tf, 0.8 * thr, full_rate; down = 1500.0, dx = 2.5e-6)
    for (name, g) in (("cells 5 by 1 um (as used)", base), ("cells half as tall", fine_y), ("cells half as long", fine_x))
        say("    ", rpad(name, 27), " thrombin leaving the patch ", r2(g.am), " nM; gel point at the lower wall ", r0(g.dw), " um, whole vessel ", r0(g.df), " um after the patch")
    end
    near(a, b, tol) = abs(a - b) <= tol * abs(b)
    check(near(fine_y.am, base.am, 0.02) && near(fine_x.am, base.am, 0.02) && near(fine_y.dw, base.dw, 0.1) && near(fine_x.dw, base.dw, 0.1) &&
          near(fine_y.df, base.df, 0.1) && near(fine_x.df, base.df, 0.1),
          "with a fixed release, halving the cell height or the cell length moves thrombin by less than 2% and the distances by less than 10%")
    r, ch = closure(0.5, 400.0, :pressure; snapshot = 0.25, after = 20.0, show = false)
    snaps = r.snapshots
    k_before = something(findlast(s -> s.t <= r.t_gel - 0.25, snaps), 1)
    k_closed = something(findfirst(s -> s.Q < 0.01, snaps), length(snaps))
    cap = string(round(Int, L_tf), " um of exposed TF, wall shear rate ", r0(0.5 * thr), " 1/s (half the threshold), plasma, fixed pressure drop")
    short_cap = string(round(Int, L_tf), " um of TF, ", r0(0.5 * thr), " 1/s (half the threshold), plasma, fixed pressure")    # the stills are 900 px wide
    svg_clot(joinpath(FIG, "step4_before.svg"), snaps[k_before], ch, m; title = "Just before the first gel: " * short_cap)
    svg_clot(joinpath(FIG, "step4_closed.svg"), snaps[k_closed], ch, m; title = "The flow has stopped: " * short_cap)
    svg_clot(joinpath(FIG, "step4_after.svg"), snaps[end], ch, m; title = "20 s after the flow stopped: " * short_cap)
    clot_movie(joinpath(FIG, "step4_clot.html"), snaps, ch, m; title = "A fibrin gel closing a 20 um vessel (model)", subtitle = cap, t_on = r.t_on,
               notes = "Model output, not a measurement. Plasma only: no platelets and no red cells. The gel is assumed to stick to the wall and to hold. " *
                       "The vessel's height is drawn stretched.")
    colors = ("#86b6ef", "#3987e5", "#0d366b")
    series = [(x = [h[1] for h in hist], y = [100 * h[2] for h in hist],
               label = string(name, ", ", r0(len), " µm of vessel after the patch"), color = colors[i])
              for (i, (name, len, hist)) in enumerate(flows)]
    svg_lines(joinpath(FIG, "step4_flow.svg"), series; xlabel = "time (s)", ylabel = "flow, % of its starting value",
              title = "Flow through a 20 µm vessel after clotting starts (fixed pressure)", ylim = (0, 150), legend = :topright)
    say("  wrote figures/step4_before.svg, step4_closed.svg, step4_after.svg, step4_flow.svg and step4_clot.html (", length(snaps), " frames)")
    say("")

    # ---- what was found -------------------------------------------------------------------
    say("what was found")
    say("  1. Fibrin forms fast. A patch that is on along its whole length brings the plasma next to the lower wall to the gel point ",
        join((where_text(full[f].dw, down2) for f in (0.5, 0.8, 0.95)), ", "), " um")
    say("     after the patch at 0.5, 0.8, 0.95 of the threshold shear rate. A vessel that runs on a few tens of um farther than that closes")
    say("     within a minute at fixed pressure (Part 4); one that ends sooner forms no gel. At a fixed flow rate a short vessel only gets a")
    say("     layer of gel on its wall and stays open; a longer one closes as well.")
    say("  2. Whether the whole patch is on is the open point. At half the threshold it is, on every grid tried, and the vessel closes")
    say("     even if it ends 50 um after the patch. Nearer the threshold the switch turns on only the downstream part of the patch, and how")
    say("     much depends on the grid (Part 3): the usual 5 um grid overstates it. With only the downstream part on, the gel point at the")
    say("     lower wall is reached ", join((where_text(part[f].dw, down2) for f in (0.65, 0.8)), ", "), " um after the patch at 0.65, 0.8 of the threshold.")
    say("  3. So in this model 'clotting starts' becomes 'vessel blocked' up to about half the threshold shear rate. Between half and the")
    say("     whole threshold it is not settled: of the array's vessels in which clotting starts, between ", r0(lo250), "% and ", r0(up250), "% would close")
    say("     if the vessel runs on 250 um after the patch (Part 6; ", r0(lo250m), "% to ", r0(up250m), "% if closing needs ", r0(margin), " um more than the gel point's distance).")
    say("     This is for 350 um of exposed TF, where half the threshold is about 30 1/s; other TF lengths were not computed on fine grids.")
    say("  4. It also depends on things this model does not fix. With the thrombin release measured on TF surfaces in whole blood (five")
    say("     times the model's) the switch is strong enough to hold the whole patch on right up to the threshold, on both grids tried, and")
    say("     the vessel closes within 100 um at every shear rate tried. If fibrin gels ten times more slowly, which is about what")
    say("     clinical clotting times suggest, the gel point at half the threshold is reached ", r0(slow_factor), " times farther downstream (", r1(slow_g[0.5].df / 1000), " mm),")
    say("     and at 0.8 of it not within 8 mm: a vessel of ordinary length would then not close.")
    say("     Plasma only: no platelets, no red cells; the gel is assumed to stick and to hold.")

    open(joinpath(OUT, "step4_reach.csv"), "w") do io
        println(io, "thrombin_source,release_times_model,length_switched_on_um,share_of_threshold,shear_per_s,thrombin_leaving_patch_nM,lower_wall_um_after_patch,upper_wall_um_after_patch,whole_vessel_um_after_patch,converted_at_outlet_pct")
        foreach(l -> println(io, l), reach_rows)
    end
    open(joinpath(OUT, "step4_grid.csv"), "w") do io
        println(io, "share_of_threshold,shear_per_s,cell_length_um,patch_switched_on_pct,mean_release_pct_of_full_rate,thrombin_leaving_patch_nM")
        foreach(l -> println(io, l), grid_rows)
    end
    open(joinpath(OUT, "step4_array.csv"), "w") do io
        println(io, "vessel_after_patch_um,upper_closes_below_shear_per_s,upper_share_of_started_vessels_pct,upper_is_or_more,lower_closes_below_shear_per_s,lower_share_of_started_vessels_pct,lower_is_or_more")
        foreach(l -> println(io, l), array_rows)
    end
    open(joinpath(OUT, "step4_closure.csv"), "w") do io
        println(io, "thrombin_from,share_of_threshold,shear_per_s,vessel_after_patch_um,held_fixed,clotting_started_s,first_gel_s,too_narrow_for_red_cells_s,flow_below_1pct_s,flow_share_at_end,smallest_opening_um")
        foreach(l -> println(io, l), closure_rows)
    end
    say("")
    say(count(CHECKS), " of ", length(CHECKS), " checks passed")
    open(joinpath(OUT, "step4.txt"), "w") do io
        foreach(l -> println(io, l), LINES)
    end
    println("wrote results/step4.txt, step4_reach.csv, step4_grid.csv, step4_closure.csv, step4_array.csv")
    all(CHECKS) || exit(1)
end

main()
