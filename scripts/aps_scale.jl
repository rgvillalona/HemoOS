# APS 2027, part C: the twin's calculation at the scale of a tumour, and what it costs.
#
#   julia --project=. scripts/aps_scale.jl          (about an hour on one processor core; the largest network has about a million segments)
#   julia --project=. scripts/aps_scale.jl quick    (up to about 50,000 segments; a few minutes)
#
# Run it without -t: its timings are for one thread (with more threads the coarse grid's maps use them all).
#
# A twin of a tumour has to take the rule of step 2 from a few vessels to millions. This script builds
# three-dimensional networks with three segments at every junction (chain_lattice_network) from about a
# thousand to about a million segments and times every stage of the calculation a twin would make:
#
#   1. the flow through the network (conjugate gradients, src/bignet.jl), every segment open;
#   2. the rule of step 2 on every segment, with the flow recomputed after every set of clots until
#      nothing clots, with clots together at a fixed pressure difference and at a fixed total flow, and
#      the January count for comparison (every segment below its threshold before any clot, the flow
#      never recomputed);
#   3. the share of the tissue farther than the oxygen reach of a single vessel from every segment that
#      still carries blood (anoxic_share_3d), for the default oxygen parameters and for those measured
#      in tumours (vessel-wall pO2 26 mmHg, consumption 10.7 mmHg/s; see refs/aps_notes.md).
#
# The twin's calculation for one drive is the three stages: one flow solve, one cascade and one map.
#
# Widths are drawn as in parts A and B (log-normal, CV 0.3), the mean wall shear rate of the scored
# segments is 77 1/s, and 100 um of TF is exposed in every segment. The timings are for one thread of
# the machine that runs the script; they are printed, not checked.
#
# The coarse grid in three dimensions (src/oxygen3d.jl), the shortcut for the anoxic tissue that agreed with the full model
# in scripts/aps_necrosis.jl, is run on the first draw of the networks up to 40^3 as well.
#
# Writes results/aps_scale.txt, results/aps_scale.csv and results/aps_scale_coarse.csv (the coarse grid).
using HemoOS

const OUT = joinpath(@__DIR__, "..", "results")
mkpath(OUT)
const LINES = String[]
const RESULTS = Bool[]
say(s...) = (line = string(s...); println(line); push!(LINES, line); flush(stdout))
check(label, ok) = (push!(RESULTS, ok); say((ok ? "PASS  " : "FAIL  ") * label))
const um = 1e-6
r1(x) = round(x, digits = 1)
r2(x) = round(x, digits = 2)
r3(x) = round(x, digits = 3)
quick = "quick" in ARGS
suffix = quick ? "_quick" : ""
const SIDE = 100um                   # segment length; the flow and the cascade do not depend on it, the oxygen does
const L_TF = 100um
const MEAN_SHEAR = 77.0
const SIZES = quick ? [(12, 3), (20, 3), (30, 2), (40, 1)] : [(12, 3), (20, 3), (30, 3), (40, 3), (60, 1), (80, 1), (110, 1)]
const NPOINTS = quick ? 50_000 : 200_000
const COARSE_SIZES = quick ? [12, 20] : [20, 30, 40]        # networks whose anoxic tissue is also computed on the 3-D coarse grid (first draw)
const H3 = 20um

say("HemoOS, APS part C: the twin's calculation at the scale of a tumour")
println("(running on ", Threads.nthreads(), Threads.nthreads() == 1 ? " thread: every stage below is timed on one)" :
        " threads: the flow, the cascades and the maps by distance are timed on one, the coarse grid's maps on all of them)")
say("")

rule_file = joinpath(OUT, "step7_rule.csv")
isfile(rule_file) || error("results/step7_rule.csv is missing: run scripts/step7.jl (or its quick mode) once first")
saved = [split(l, ",") for l in readlines(rule_file)[2:end] if !isempty(strip(l))]
rule_jobs = [(parse(Int, r[1]), parse(Int, r[2])) for r in saved]
rule_thr = [parse(Float64, r[3]) for r in saved]
at(L, w) = rule_thr[findfirst(==((L, w)), rule_jobs)]
rule20 = rule_from_table([25, 50, 100, 200, 400, 800] .* um, [at(L, 20) for L in [25, 50, 100, 200, 400, 800]])
threshold = rule_with_width(rule20, [8, 10, 14, 20, 28, 40] .* um, [at(350, w) / at(350, 20) for w in [8, 10, 14, 20, 28, 40]])

# the oxygen reach of one vessel (radius 10 um) from its axis: where the radial profile of step 3 falls below the anoxia level
function label_radius(p)
    r, P = radial_profile(p; Rc = 10um, Rt = 600um, n = 6000)
    k = findfirst(<(p.P_necrosis), P)
    k === nothing && error("label_radius: no anoxic tissue within 600 um")
    r[k]
end
p_default = OxygenTissue()
p_measured = OxygenTissue(P_blood = 26.0, M0 = 10.7 * 1.06e-3)
reach_default = label_radius(p_default)
reach_measured = label_radius(p_measured)
say("oxygen reach of one vessel (radius 10 um), from its axis to where the tissue falls below ", p_default.P_necrosis, " mmHg: default parameters (",
    p_default.P_blood, " mmHg, ", r1(p_default.M0 / p_default.alpha), " mmHg/s) ", r1(reach_default / um), " um; measured in tumours (26 mmHg, 10.7 mmHg/s) ",
    r1(reach_measured / um), " um")
say("")

mutable struct Lcg; state::UInt64; end
function uniform!(g::Lcg)
    g.state = g.state * 0x5851f42d4c957f2d + 0x14057b7ef767814f
    ((g.state >> 11) + 0.5) / 9007199254740992.0
end
normal!(g::Lcg) = sqrt(-2 * log(uniform!(g))) * cos(2pi * uniform!(g))
function width_draw(net0, cv, seed)
    sigma = sqrt(log(1 + cv^2)); mu = -sigma^2 / 2
    g = Lcg(UInt64(seed))
    for _ in 1:20
        uniform!(g)
    end
    with_diameters(net0, net0.diam .* [exp(mu + sigma * normal!(g)) for _ in 1:nsegments(net0)])
end
timed(f) = (t = time(); v = f(); (v, time() - t))

say("    (clots together at both drives; 'after' columns: after the fixed-pressure cascade / after the fixed-flow cascade)")
say("    n x n x n   segments   draw   build s  flow s (iterations)  cascade s (rounds)  fixed-flow cascade s  January s   lost %: fixed pressure / fixed flow / January   way through   anoxic % default: all open / after (pressure / flow) / January   measured: all open / after (pressure / flow) / January   anoxic map s")
rows = []
kept = Dict{Int,Any}()                                        # the first draw of the networks for the coarse grid
for (n, ndr) in SIZES
    (cl, t_build) = timed(() -> chain_lattice_network(n, n, n; side = SIDE))
    ns = nsegments(cl.net)
    inner = cl.inner
    box = ((2.5SIDE, (n - 1.5) * SIDE), (SIDE, (n - 2) * SIDE), (SIDE, (n - 2) * SIDE))
    for d in 1:ndr
        net = width_draw(cl.net, 0.3, 20261116 + 1000n + d)
        (f, t_flow) = timed(() -> network_flow_cg(net))
        dp = MEAN_SHEAR / (sum(f.shear[inner]) / count(inner))
        (c, t_casc) = timed(() -> clot_cascade(net, threshold; L = L_TF, dp = dp, solver = :cg))
        (c0, t_alone) = timed(() -> clot_cascade(net, threshold; L = L_TF, dp = dp, redistribute = false, solver = :cg))
        (cf, t_flowdrive) = timed(() -> clot_cascade(net, threshold; L = L_TF, dp = dp, upstream_share = 1.0, solver = :cg))
        lost = 100 * count(c.blocked[inner]) / count(inner)
        lost_f = 100 * count(cf.blocked[inner]) / count(inner)
        lost0 = 100 * count(c0.blocked[inner]) / count(inner)
        an(perf, reach) = anoxic_share_3d(net, cl.z, perf; reach = reach, box = box, npoints = NPOINTS, seed = n + d, longest = 1.5SIDE)
        allopen = trues(ns)
        ((a_open, a_net, a_jan, a_flow), t_map) = timed(() -> (an(allopen, reach_default), an(.!c.blocked, reach_default), an(.!c0.blocked, reach_default), an(.!cf.blocked, reach_default)))
        m_open = an(allopen, reach_measured); m_net = an(.!c.blocked, reach_measured); m_jan = an(.!c0.blocked, reach_measured); m_flow = an(.!cf.blocked, reach_measured)
        row = (n = n, draw = d, segments = ns, t_build = t_build, t_flow = t_flow, iterations = f.iterations, t_casc = t_casc, rounds = c.rounds, t_alone = t_alone,
               lost = lost, lost0 = lost0, lost_f = lost_f, t_flowdrive = t_flowdrive, rounds_f = cf.rounds, connected = c.connected,
               a_open = 100a_open.share, a_net = 100a_net.share, a_jan = 100a_jan.share, a_flow = 100a_flow.share,
               m_open = 100m_open.share, m_net = 100m_net.share, m_jan = 100m_jan.share, m_flow = 100m_flow.share, t_map = t_map / 4, imbalance = f.imbalance)
        push!(rows, row)
        (d == 1 && n in COARSE_SIZES) && (kept[n] = (cl = cl, net = net, network = .!c.blocked, flowdrive = .!cf.blocked, january = .!c0.blocked, box = box))
        say("    ", rpad(string(n, "^3"), 11), " ", rpad(ns, 10), " ", rpad(d, 6), " ", rpad(r2(t_build), 8), " ", rpad(string(r2(t_flow), " (", f.iterations, ")"), 21), " ",
            rpad(string(r2(t_casc), " (", c.rounds, ")"), 19), " ", rpad(string(r2(t_flowdrive), " (", cf.rounds, ")"), 21), " ", rpad(r2(t_alone), 11), " ",
            rpad(string(r1(lost), " / ", r1(lost_f), " / ", r1(lost0)), 34), " ", rpad(c.connected ? "yes" : "no", 13), " ",
            rpad(string(r1(row.a_open), " / ", r1(row.a_net), " / ", r1(row.a_flow), " / ", r1(row.a_jan)), 58), " ",
            rpad(string(r1(row.m_open), " / ", r1(row.m_net), " / ", r1(row.m_flow), " / ", r1(row.m_jan)), 52), " ", r2(row.t_map))
    end
end
say("    (anoxic shares from ", NPOINTS, " random points in the scored box of each network; standard error at most ", r2(100 * sqrt(0.25 / NPOINTS)), " points;",
    " the January column lets every segment below its threshold at first clot and keeps all others supplying)")
say("")
say("largest imbalance at an inner node, as a share of the largest segment flow: ", maximum(r.imbalance for r in rows), " (conjugate gradients to a relative residual of 1e-12)")
check("the flow solver conserves blood at every inner node in every network (imbalance below 1e-6 of the largest segment flow)", all(r.imbalance < 1e-6 for r in rows))
check("with a fixed total flow the cascade still loses more segments than the January count in every network", all(r.lost_f > r.lost0 for r in rows))
check("in every network the cascade loses more segments than the January count", all(r.lost > r.lost0 for r in rows))

# how the cost grows: least-squares slope of log(time) against log(segments), over the sizes run (means over draws)
function slope(xs, ys)
    lx = log.(xs); ly = log.(ys)
    mx = sum(lx) / length(lx); my = sum(ly) / length(ly)
    sum((lx .- mx) .* (ly .- my)) / sum((lx .- mx) .^ 2)
end
sizes = unique([r.segments for r in rows])
meanof(f, s) = (v = [f(r) for r in rows if r.segments == s]; sum(v) / length(v))
big = sizes[sizes .>= 5000]
if length(big) >= 3
    b_flow = slope(big, [meanof(r -> r.t_flow, s) for s in big])
    b_casc = slope(big, [meanof(r -> r.t_casc, s) for s in big])
    b_map = slope(big, [meanof(r -> r.t_map, s) for s in big])
    b_round = slope(big, [meanof(r -> r.rounds, s) for s in big])
    say("cost against size (segments N, sizes from 5,000 up): one flow solve ~ N^", r2(b_flow), ", the cascade ~ N^", r2(b_casc), " (rounds ~ N^", r2(b_round),
        "), the anoxic share from ", NPOINTS, " points ~ N^", r2(b_map))
    nmax = maximum(sizes)
    tc = meanof(r -> r.t_casc, nmax)
    for target in (1e7, 1e8)
        say("  extrapolated (not run): a cascade on ", round(Int, target / 1e6), " million segments ~ ", r1(tc * (target / nmax)^b_casc / 60), " min on one thread")
    end
end
say("")
let g = [r for r in rows if r.segments == maximum(sizes)]
    r = g[1]
    say("the largest network: ", r.segments, " segments, a cube ", r1(r.n * SIDE / 1e-3), " mm on a side (", r1(r.segments * SIDE / 1e-3 / (r.n * SIDE / 1e-3)^3), " mm of vessel per mm^3)")
    say("  the twin's three stages (one flow solve, one cascade with clots together, one anoxic map by distance) on one thread: at fixed pressure ", r1(r.t_flow + r.t_casc + r.t_map),
        " s (", r2(r.t_flow), " + ", r1(r.t_casc), " + ", r2(r.t_map), "), at fixed flow ", r1(r.t_flow + r.t_flowdrive + r.t_map), " s (", r2(r.t_flow), " + ", r1(r.t_flowdrive), " + ", r2(r.t_map), ")")
end
say("")

# ---------------------------------------------------------------------------------------
say("The anoxic tissue by the coarse grid in three dimensions (cubic cells of ", r1(H3 / um), " um, every perfused segment the line of cells it crosses,",
    " held at an effective pressure set on one straight vessel; the form that agreed with the full model in scripts/aps_necrosis.jl), first draw:")
ring_default = calibrate_coarse_3d(p_default; h = H3, ring = true)
ring_measured = calibrate_coarse_3d(p_measured; h = H3, ring = true)
Pe_default = ring_default.P_eff
Pe_measured = ring_measured.P_eff
say("  effective pressure: ", r2(Pe_default), " mmHg (default), ", r2(Pe_measured), " mmHg (measured): the ring of cells nearest one straight vessel's oxygenated cross-section",
    " (", round(Int, ring_default.cells), " cells against ", r2(ring_default.target_cells), "; ", round(Int, ring_measured.cells), " against ", r2(ring_measured.target_cells),
    "); the same ring up to ", r2(ring_default.hi), " and ", r2(ring_measured.hi), " mmHg (the smallest network is also run there)")
coarse_rows = []
coarse_top_rows = []
for n in sort(collect(keys(kept)))
    K = kept[n]
    dims = (ceil(Int, (n + 2) * SIDE / H3), ceil(Int, n * SIDE / H3), ceil(Int, n * SIDE / H3))     # from -SIDE/2 past the last node in x
    origin = (-SIDE / 2, -SIDE / 2, -SIDE / 2)                  # every node inside a cell, none on a face
    (bx0, bx1), (by0, by1), (bz0, bz1) = K.box
    inbox = BitArray([bx0 <= origin[1] + (i - 0.5) * H3 <= bx1 && by0 <= origin[2] + (j - 0.5) * H3 <= by1 && bz0 <= origin[3] + (k - 0.5) * H3 <= bz1
                      for i in 1:dims[1], j in 1:dims[2], k in 1:dims[3]])
    parts = String[]
    for (pname, pp, Pe) in (("default", p_default, Pe_default), ("measured", p_measured, Pe_measured))
        q = OxygenTissue(D = pp.D, alpha = pp.alpha, M0 = pp.M0, Pm = pp.Pm, P_blood = Pe, P_hypoxia = pp.P_hypoxia, P_necrosis = pp.P_necrosis)
        shares = Float64[]; t_all = 0.0
        for perf in (trues(nsegments(K.net)), K.network, K.january, K.flowdrive)
            cells = segment_cells(K.net, K.cl.z, perf; h = H3, origin = origin, dims = dims, longest = 1.5SIDE)
            (f, t) = timed(() -> oxygen_field_3d(q, cells; h = H3, tol = 1e-5))
            t_all += t
            sc = f.tissue .& inbox
            push!(shares, 100 * count(x -> x < pp.P_necrosis, f.P[sc]) / count(sc))
        end
        push!(coarse_rows, (n = n, params = pname, open = shares[1], network = shares[2], january = shares[3], flowdrive = shares[4], seconds = t_all / 4, cells = prod(dims)))
        push!(parts, string(pname, ": all open ", r1(shares[1]), "%, after the cascade at fixed pressure ", r1(shares[2]), "% and at fixed flow ", r1(shares[4]), "%, January ", r1(shares[3]),
                            "% (", r1(t_all / 4), " s per map)"))
    end
    if n == minimum(keys(kept))                       # the top of the rings, on the smallest network
        for (pname, pp, Pe) in (("default", p_default, ring_default.hi - 1e-6), ("measured", p_measured, ring_measured.hi - 1e-6))
            q = OxygenTissue(D = pp.D, alpha = pp.alpha, M0 = pp.M0, Pm = pp.Pm, P_blood = Pe, P_hypoxia = pp.P_hypoxia, P_necrosis = pp.P_necrosis)
            shares = Float64[]
            for perf in (trues(nsegments(K.net)), K.network, K.january, K.flowdrive)
                cells = segment_cells(K.net, K.cl.z, perf; h = H3, origin = origin, dims = dims, longest = 1.5SIDE)
                f = oxygen_field_3d(q, cells; h = H3, tol = 1e-5)
                sc = f.tissue .& inbox
                push!(shares, 100 * count(x -> x < pp.P_necrosis, f.P[sc]) / count(sc))
            end
            push!(parts, string(pname, " at the top of its ring (", r2(Pe), " mmHg): all open ", r1(shares[1]), "%, after the cascade at fixed pressure ", r1(shares[2]),
                                "% and at fixed flow ", r1(shares[4]), "%, January ", r1(shares[3]), "%"))
            push!(coarse_top_rows, (n = n, params = pname, P_eff = Pe, open = shares[1], network = shares[2], january = shares[3], flowdrive = shares[4]))
        end
    end
    row = [r for r in rows if r.n == n && r.draw == 1][1]
    say("  ", n, "^3 (", row.segments, " segments, ", prod(dims), " cells): ", join(parts, "; "))
    say("      (the distance rule on the same draw, all open / after at fixed pressure / after at fixed flow / January: default ", r1(row.a_open), " / ", r1(row.a_net), " / ", r1(row.a_flow), " / ",
        r1(row.a_jan), "%, measured ", r1(row.m_open), " / ", r1(row.m_net), " / ", r1(row.m_flow), " / ", r1(row.m_jan), "%)")
end
check("on the coarse grid too, the tissue left without oxygen after the cascade (either drive) is never less than the January count's, and with the measured oxygen parameters it is more in every network computed",
      all(r.network >= r.january && r.flowdrive >= r.january for r in coarse_rows) && all(r.network > r.january && r.flowdrive > r.january for r in coarse_rows if r.params == "measured"))
say("")

open(joinpath(OUT, "aps_scale$(suffix).csv"), "w") do io
    println(io, "n,draw,segments,t_build_s,t_flow_s,iterations,t_cascade_s,rounds,t_january_s,lost_network_pct,lost_january_pct,lost_fixed_flow_pct,t_fixed_flow_s,way_through,",
            "anoxic_default_open_pct,anoxic_default_network_pct,anoxic_default_january_pct,anoxic_measured_open_pct,anoxic_measured_network_pct,anoxic_measured_january_pct,t_map_s,",
            "rounds_fixed_flow,anoxic_default_fixed_flow_pct,anoxic_measured_fixed_flow_pct")
    for r in rows
        println(io, join((r.n, r.draw, r.segments, r.t_build, r.t_flow, r.iterations, r.t_casc, r.rounds, r.t_alone, r.lost, r.lost0, r.lost_f, r.t_flowdrive, r.connected ? 1 : 0,
                          r.a_open, r.a_net, r.a_jan, r.m_open, r.m_net, r.m_jan, r.t_map, r.rounds_f, r.a_flow, r.m_flow), ","))
    end
end
open(joinpath(OUT, "aps_scale_coarse$(suffix).csv"), "w") do io
    println(io, "n,draw,segments,cells,parameters,anoxic_open_pct,anoxic_network_pct,anoxic_january_pct,distance_open_pct,distance_network_pct,distance_january_pct,seconds_per_map,",
            "anoxic_fixed_flow_pct,distance_fixed_flow_pct")
    for r in coarse_rows
        row = [x for x in rows if x.n == r.n && x.draw == 1][1]
        dist = r.params == "default" ? (row.a_open, row.a_net, row.a_jan) : (row.m_open, row.m_net, row.m_jan)
        println(io, join((r.n, 1, row.segments, r.cells, r.params, r.open, r.network, r.january, dist..., r.seconds, r.flowdrive, r.params == "default" ? row.a_flow : row.m_flow), ","))
    end
    for r in coarse_top_rows                           # the top of the calibration's ring of cells (parameters "<name>_top"); the distance columns repeat the draw's
        row = [x for x in rows if x.n == r.n && x.draw == 1][1]
        dist = r.params == "default" ? (row.a_open, row.a_net, row.a_jan) : (row.m_open, row.m_net, row.m_jan)
        cells = [x.cells for x in coarse_rows if x.n == r.n][1]
        println(io, join((r.n, 1, row.segments, cells, string(r.params, "_top"), r.open, r.network, r.january, dist..., "", r.flowdrive, r.params == "default" ? row.a_flow : row.m_flow), ","))
    end
end
say(count(RESULTS), " of ", length(RESULTS), " checks passed")
open(io -> foreach(l -> println(io, l), LINES), joinpath(OUT, "aps_scale$(suffix).txt"), "w")
exit(all(RESULTS) ? 0 : 1)
