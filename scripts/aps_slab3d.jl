# APS 2027, part F: the fast oxygen rules in three dimensions. Part D tests them in a 2-D slice where every
# segment of the honeycomb is a disc at its midpoint, a construct. Here the same networks lie flat in a slab
# of tissue 140 um thick, every segment a cylinder of radius 10 um along its whole length, and the oxygen is
# solved in 3-D (no flux through the slab's faces, which is the same as a stack of identical networks 140 um
# apart; the disc construct of part D has about the same length of vessel per volume of tissue, one 150-um
# segment per 19,500 um^2 of slice, against one per 0.0077 / um of network plane over 140 um here).
#
#   julia --project=. -t auto scripts/aps_slab3d.jl            (16 networks, both oxygen value sets)
#   julia --project=. -t auto scripts/aps_slab3d.jl quick      (2 networks, default values)
#
# The reference: the oxygen equations of step 3 in 3-D on cubic cells of 4 um, every perfused segment's lumen
# (the cells within 10 um of its centre line) held at the wall pressure (60 mmHg, or 26 with the values measured
# in a rat carcinoma). The fast rules, each with one number set on one straight vessel as in part D: the 20-um
# grid (cubic cells of 20 um, every perfused segment the line of cells it passes through, held at the effective
# pressure of calibrate_coarse_3d) and the distance rule (tissue farther than the reach R from every perfused
# segment's centre line). Cases: every segment open, and after the cascades of part D (TF 100 um at fixed
# pressure, clots together; TF 150 um at fixed flow, clots one by one), on the same width draws. The tissue
# scored is that whose nearest segment (in the plane) is an inner segment of part D, lumens left out.
#
# Writes results/aps_slab3d.txt and results/aps_slab3d.csv.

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
avg(v) = sum(v) / length(v)
quick = "quick" in ARGS
suffix = quick ? "_quick" : ""

say("HemoOS, APS part F: the fast oxygen rules in three dimensions, the networks of part D lying in a slab of tissue")
println("(running on ", Threads.nthreads(), " threads)")
say("")

# ---------------------------------------------------------------------------------------
# the networks, rule and cascades of part D
rule_file = joinpath(OUT, "step7_rule.csv")
isfile(rule_file) || error("results/step7_rule.csv is missing: run scripts/step7.jl (or its quick mode) once first")
saved = [split(l, ",") for l in readlines(rule_file)[2:end] if !isempty(strip(l))]
rule_jobs = [(parse(Int, r[1]), parse(Int, r[2])) for r in saved]
rule_thr = [parse(Float64, r[3]) for r in saved]
at(L, w) = rule_thr[findfirst(==((L, w)), rule_jobs)]
rule20 = rule_from_table([25, 50, 100, 200, 400, 800] .* um, [at(L, 20) for L in [25, 50, 100, 200, 400, 800]])
threshold = rule_with_width(rule20, [8, 10, 14, 20, 28, 40] .* um, [at(350, w) / at(350, 20) for w in [8, 10, 14, 20, 28, 40]])
mutable struct Lcg; state::UInt64; end
function uniform!(g::Lcg)
    g.state = g.state * 0x5851f42d4c957f2d + 0x14057b7ef767814f
    ((g.state >> 11) + 0.5) / 9007199254740992.0
end
normal!(g::Lcg) = sqrt(-2 * log(uniform!(g))) * cos(2pi * uniform!(g))
const SIDE4 = 150um
const RADIUS = 10um
hc = honeycomb_network(8, 14; side = SIDE4, diameter = 20um)
net0 = hc.net
ns = nsegments(net0)
mx = [(net0.x[net0.from[e]] + net0.x[net0.to[e]]) / 2 for e in 1:ns]
my = [(net0.y[net0.from[e]] + net0.y[net0.to[e]]) / 2 for e in 1:ns]
inner = let ep = 1e-6 * SIDE4
    BitVector([minimum(net0.x) + 2SIDE4 + ep < mx[e] < maximum(net0.x) - 2SIDE4 - ep && minimum(net0.y) + 1.5SIDE4 + ep < my[e] < maximum(net0.y) - 1.5SIDE4 - ep for e in 1:ns])
end
ndraw = quick ? 2 : 16
nets = let sigma = sqrt(log(1 + 0.3^2)), mu = -sigma^2 / 2, g = Lcg(UInt64(20261116))
    for _ in 1:20
        uniform!(g)
    end
    [with_diameters(net0, net0.diam .* [exp(mu + sigma * normal!(g)) for _ in 1:ns]) for _ in 1:ndraw]
end
dps = [pressure_for_mean_shear(x, 77.0; among = inner) for x in nets]
const FLOW1 = (upstream_share = 1.0, order = :one_by_one)
cascade(d, L, drive) = drive == :flow1 ? clot_cascade(nets[d], threshold; L = L * um, dp = dps[d], FLOW1...) :
                                         clot_cascade(nets[d], threshold; L = L * um, dp = dps[d])

# ---------------------------------------------------------------------------------------
# the slab: x and y as part D's slice (offsets x0, y0), z from -70 to 70 um, the network in the plane z = 0
const H = 20um
const h = 4um
const T = 140um
margin = 160um
x0 = minimum(mx) - margin; y0 = minimum(my) - margin
Lx = ceil((maximum(mx) - minimum(mx) + 2margin) / H) * H; Ly = ceil((maximum(my) - minimum(my) + 2margin) / H) * H
nx, ny, nz = round(Int, Lx / h), round(Int, Ly / h), round(Int, T / h)
Nx, Ny, Nz = round(Int, Lx / H), round(Int, Ly / H), round(Int, T / H)
isodd(nz) && isodd(Nz) || error("the slab needs an odd number of layers on both grids, so that the network plane runs through the middle of cells")
xc(i) = (i - 0.5) * h; yc(j) = (j - 0.5) * h; zc(k) = -T / 2 + (k - 0.5) * h
ax = [net0.x[net0.from[e]] - x0 for e in 1:ns]; ay = [net0.y[net0.from[e]] - y0 for e in 1:ns]
bx = [net0.x[net0.to[e]] - x0 for e in 1:ns]; by = [net0.y[net0.to[e]] - y0 for e in 1:ns]
function d2piece(e, px, py)
    ux, uy = bx[e] - ax[e], by[e] - ay[e]
    t = clamp(((px - ax[e]) * ux + (py - ay[e]) * uy) / (ux * ux + uy * uy), 0.0, 1.0)
    (px - ax[e] - t * ux)^2 + (py - ay[e] - t * uy)^2
end
# the in-plane distance from every column of cells to every segment's centre line: the nearest segment (for the
# scored tissue) and, per segment, the columns within the vessel radius (for the lumens)
near = zeros(Int, nx, ny)
Threads.@threads for j in 1:ny
    for i in 1:nx
        best = Inf
        for e in 1:ns
            d = d2piece(e, xc(i), yc(j))
            d < best && (best = d; near[i, j] = e)
        end
    end
end
# lumen cells of each segment (linear indices into the fine slab): within RADIUS of its centre line in 3-D
const LIN = LinearIndices((nx, ny, nz))
lumen = [Int[] for _ in 1:ns]
for e in 1:ns
    i1 = clamp(floor(Int, (min(ax[e], bx[e]) - RADIUS) / h) + 1, 1, nx); i2 = clamp(ceil(Int, (max(ax[e], bx[e]) + RADIUS) / h), 1, nx)
    j1 = clamp(floor(Int, (min(ay[e], by[e]) - RADIUS) / h) + 1, 1, ny); j2 = clamp(ceil(Int, (max(ay[e], by[e]) + RADIUS) / h), 1, ny)
    for k in 1:nz, j in j1:j2, i in i1:i2
        d2piece(e, xc(i), yc(j)) + zc(k)^2 <= RADIUS^2 && push!(lumen[e], LIN[i, j, k])
    end
    isempty(lumen[e]) && error("segment $e covers no cell")
end
anylumen = falses(nx, ny, nz)
for e in 1:ns
    anylumen[lumen[e]] .= true
end
scored = BitArray([inner[near[i, j]] for i in 1:nx, j in 1:ny, k in 1:nz]) .& .!anylumen
# the 20-um grid: a coarse cell is scored if the fine cell under its centre is
cfine(I) = floor(Int, (I - 0.5) * H / h) + 1
scoredC = BitArray([scored[cfine(I), cfine(J), cfine(K)] for I in 1:Nx, J in 1:Ny, K in 1:Nz])
zs = zeros(nnodes(net0))                                          # the network lies in the plane z = 0
say("Slab ", r1(Lx / um), " by ", r1(Ly / um), " by ", r1(T / um), " um: ", nx, " x ", ny, " x ", nz, " cells of 4 um (", round(Int, nx * ny * nz / 1e6), " million) and ",
    Nx, " x ", Ny, " x ", Nz, " cells of 20 um; ", ndraw, " width draws of the 8-by-14 honeycomb of part D (", count(inner), " inner segments), every segment a cylinder of radius ",
    r1(RADIUS / um), " um")
say("")

# ---------------------------------------------------------------------------------------
const SETS = [(name = "default", p = OxygenTissue(), label = "default values (60 mmHg at the wall, 7.0 mmHg/s)"),
              (name = "measured", p = OxygenTissue(P_blood = 26.0, M0 = 10.7 * 1.06e-3), label = "values measured in a rat carcinoma (26 mmHg, 10.7 mmHg/s)")]
sets = quick ? SETS[1:1] : SETS
say("Part 1. One number for each fast rule, set on one straight vessel of radius 10 um (as in part D)")
CAL = Dict{String,Any}()
for set in sets
    R = calibrate_reach(set.p; h = 4um, from = :centre, placements = 4)
    rc = calibrate_coarse_3d(set.p; h = H, ring = true)
    CAL[set.name] = (R = R, Pe = rc.P_eff, Pe_top = rc.hi - 1e-6)
    say("  ", set.label, ": reach ", r1(R / um), " um; 20-um grid ", r2(rc.P_eff), " mmHg (the same ring of cells up to ", r2(rc.hi), ")")
end
say("")

function fine_case(set, perf; P_start = nothing)
    fixed = falses(nx, ny, nz)
    for e in 1:ns
        perf[e] && (fixed[lumen[e]] .= true)
    end
    f = oxygen_field_3d(set.p, fixed; h = h, tol = 1e-6, P_start = P_start)
    t = f.tissue .& scored
    (share = 100 * count(t .& (f.P .< set.p.P_necrosis)) / count(t), converged = f.converged, iterations = f.iterations, P = f.P, map = t .& (f.P .< set.p.P_necrosis), t = t)
end
function coarse_case(set, perf, Pe)
    cells = segment_cells(net0, zs, perf; h = H, origin = (x0, y0, -T / 2), dims = (Nx, Ny, Nz))     # network coordinates
    q = OxygenTissue(D = set.p.D, alpha = set.p.alpha, M0 = set.p.M0, Pm = set.p.Pm, P_blood = Pe, P_hypoxia = set.p.P_hypoxia, P_necrosis = set.p.P_necrosis)
    f = oxygen_field_3d(q, cells; h = H, tol = 1e-7)
    t = f.tissue .& scoredC
    (share = 100 * count(t .& (f.P .< set.p.P_necrosis)) / count(t), converged = f.converged, P = f.P, t = t)
end
# the in-plane distance of every column to the nearest perfused segment's centre line; in 3-D add z
function distance_case(set, perf, R)
    dmin = fill(Inf, nx, ny)
    Threads.@threads for j in 1:ny
        for i in 1:nx
            best = Inf
            for e in 1:ns
                perf[e] || continue
                d = d2piece(e, xc(i), yc(j))
                d < best && (best = d)
            end
            dmin[i, j] = best
        end
    end
    far = BitArray([dmin[i, j] + zc(k)^2 > R^2 for i in 1:nx, j in 1:ny, k in 1:nz])
    t = scored
    (share = 100 * count(t .& far) / count(t), map = t .& far)
end
dice(a, b) = (s = count(a) + count(b); s == 0 ? 1.0 : 2 * count(a .& b) / s)
# a start for the fine solver: the coarse field, cell by cell
function start_from(Pc)
    S = zeros(nx, ny, nz)
    for k in 1:nz, j in 1:ny, i in 1:nx
        v = Pc[clamp(floor(Int, xc(i) / H) + 1, 1, Nx), clamp(floor(Int, yc(j) / H) + 1, 1, Ny), clamp(floor(Int, (zc(k) + T / 2) / H) + 1, 1, Nz)]
        S[i, j, k] = isnan(v) ? 0.0 : v
    end
    S
end

say("Part 2. Every case (fine 3-D reference on cells of 4 um; anoxic = below 0.7 mmHg; % of the scored tissue)")
conds = [(0.0, :open), (100.0, :pressure), (150.0, :flow1)]
res = Any[]
t0 = time()
for set in sets, d in 1:ndraw, (L, dr) in conds
    c = dr == :open ? nothing : cascade(d, L, dr)
    perf = dr == :open ? trues(ns) : .!c.blocked
    cal = CAL[set.name]
    co = coarse_case(set, perf, cal.Pe)
    cot = coarse_case(set, perf, cal.Pe_top)
    t1 = time()
    fi = fine_case(set, perf; P_start = start_from(co.P))
    di = distance_case(set, perf, cal.R)
    lost = dr == :open ? 0.0 : 100 * count(c.blocked .& inner) / count(inner)
    push!(res, (set = set.name, draw = d, tf = L, drive = dr, lost = lost, full = fi.share, coarse = co.share, coarse_top = cot.share, dist = di.share,
                dice_dist = dice(fi.map, di.map), converged = fi.converged && co.converged && cot.converged, iterations = fi.iterations, seconds = time() - t1))
    say("  ", set.name, ", draw ", d, ", ", dr == :open ? "every segment open" : string(dr == :flow1 ? "fixed flow" : "fixed pressure", ", TF ", round(Int, L), " um"),
        ": segments lost ", r1(lost), "%; anoxic: 3-D reference ", r2(fi.share), "%, 20-um grid ", r2(co.share), "% (top of ring ", r2(cot.share), "%), distance rule ", r2(di.share),
        "% (", fi.iterations, " sweeps, ", round(Int, time() - t1), " s)")
end
say("  (", length(res), " cases in ", round(Int, time() - t0), " s)")
open(joinpath(OUT, "aps_slab3d$(suffix).csv"), "w") do io
    println(io, "set,draw,tf_length_um,drive,segments_lost_pct,full3d_pct,coarse3d_pct,coarse3d_top_pct,distance3d_pct,dice_distance,converged,sweeps,seconds")
    for r in res
        println(io, join((r.set, r.draw, r.tf, r.drive, r.lost, r.full, r.coarse, r.coarse_top, r.dist, r.dice_dist, r.converged, r.iterations, r.seconds), ","))
    end
end
say("")

# ---------------------------------------------------------------------------------------
function agreement(fast, full, draw; seed = 1)
    dd = fast .- full
    ds = describe(dd)
    ids = sort(unique(draw))
    per_draw = [avg(dd[draw .== k]) for k in ids]
    ci = length(ids) >= 2 && ds.sd > 0 ? bootstrap_ci(per_draw; seed = seed) : (ds.mean, ds.mean)
    (bias = ds.mean, ci = ci, lo = ds.mean - 1.96 * ds.sd, hi = ds.mean + 1.96 * ds.sd, within5 = 100 * count(x -> abs(x) <= 5, dd) / length(dd), n = length(dd), draws = length(ids))
end
agree_line(a) = string("bias ", r2(a.bias), " points [", r2(a.ci[1]), ", ", r2(a.ci[2]), "], limits of agreement ", r2(a.lo), " to ", r2(a.hi), "; ",
                       r1(a.within5), "% of ", a.n, " cases within 5 points (", a.draws, " draws)")
met(a) = abs(a.bias) <= 2 && a.lo >= -5 && a.hi <= 5
say("Part 3. The fast rules against the 3-D reference (the networks after the cascade; part D's tolerances: bias within 2 points, limits of agreement within 5)")
for set in sets
    after = [r for r in res if r.set == set.name && r.drive != :open]
    dr = [r.draw for r in after]
    ac = agreement([r.coarse for r in after], [r.full for r in after], dr; seed = 91)
    act = agreement([r.coarse_top for r in after], [r.full for r in after], dr; seed = 92)
    ad = agreement([r.dist for r in after], [r.full for r in after], dr; seed = 93)
    say("  ", set.label, ":")
    say("    20-um grid:            ", agree_line(ac), met(ac) ? "  -> within the tolerances" : "  -> outside the tolerances")
    say("    at the top of its ring: ", agree_line(act), met(act) ? "  -> within the tolerances" : "  -> outside the tolerances")
    say("    distance rule:         ", agree_line(ad), met(ad) ? "  -> within the tolerances" : "  -> outside the tolerances")
    op = [r for r in res if r.set == set.name && r.drive == :open]
    say("    every segment open: 3-D reference ", r2(avg([r.full for r in op])), "%, 20-um grid ", r2(avg([r.coarse for r in op])), "%, distance rule ", r2(avg([r.dist for r in op])), "%")
end
say("")
# the 3-D reference against part D's 2-D discs, same draws and cases (different geometry and scored tissue: a comparison, not a test)
for set in sets
    f = joinpath(OUT, set.name == "default" ? "aps_necrosis.csv" : "aps_necrosis_measured.csv")
    isfile(f) || continue
    rows = [split(l, ",") for l in readlines(f)[2:end] if startswith(l, "networks,")]
    look(kind, tf, d, drive) = (k = findfirst(r -> r[2] == kind && parse(Float64, r[4]) == tf && parse(Int, r[5]) == d && r[12] == drive, rows); k === nothing ? NaN : parse(Float64, rows[k][7]))
    for (L, dr) in conds
        rs = [r for r in res if r.set == set.name && r.drive == dr]
        two = [look(dr == :open ? "open" : "network", L, r.draw, dr == :open ? "none" : string(dr)) for r in rs]
        say("  ", set.name, ", ", dr == :open ? "every segment open" : string(dr == :flow1 ? "fixed flow, TF 150 um" : "fixed pressure, TF 100 um"), ": 3-D slab ", r1(avg([r.full for r in rs])),
            "% against part D's 2-D discs ", r1(avg(two)), "% on the same ", length(rs), " draws")
    end
end
say("")
say("Checks")
check("every 3-D solution converged (4-um reference to 1e-6 mmHg a sweep; 20-um grid to 1e-7)", all(r.converged for r in res))
say("")
say(count(RESULTS), " of ", length(RESULTS), " checks passed")
open(joinpath(OUT, "aps_slab3d$(suffix).txt"), "w") do io
    foreach(l -> println(io, l), LINES)
end
