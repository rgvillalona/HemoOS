# APS 2027, part D: does necrosis follow? Fast rules for the tissue that loses its oxygen, tested
# against the full oxygen model, against the cells of step 5, and against tumour histology.
#
#   julia --project=. -t auto scripts/aps_necrosis.jl          (about an hour on 4 cores)
#   julia --project=. -t auto scripts/aps_necrosis.jl quick    (a few cases of each kind; a few minutes)
#   julia --project=. -t auto scripts/aps_necrosis.jl measured (parts 1, 2 and 4, with the oxygen values measured in a
#                                                              tumour, 26 mmHg and 10.7 mmHg/s, instead of the defaults; about 45 minutes)
#
# A twin of a whole tumour cannot solve the oxygen of step 3 on cells of 2 um. It needs a shortcut
# from "which vessels still carry blood" to "which tissue has no oxygen". Two are tested here, each
# with one number set on a single vessel (src/necrosis.jl):
#
#   distance rule   tissue farther than R from the centre of every perfused vessel has no oxygen
#                   (R: the radius at which one vessel's tissue falls below 0.7 mmHg)
#   coarse grid     the oxygen equations on cells of 20 um, each perfused vessel one cell held at an
#                   effective pressure set so that one vessel's oxygenated area is the ring of coarse
#                   cells nearest that of the radial solver (also run at the top of that ring: one
#                   vessel's map is the same there, the overlapping fields of several are not)
#
# against the full model (oxygen on cells of 2 or 4 um, the "label" of step 3: below 0.7 mmHg), in
#
#   Part 2  the vessel arrays of the January abstract (the same 16 draws of the shear rates, vessels
#           140-240 um apart, 250-500 um of TF on every vessel, each vessel alone deciding to clot)
#   Part 3  the cells of step 5 on two of those arrays after 10 days (the results step 5 saved), with
#           R set on one vessel from the cells' own dead radius, with and without their fivefold cut
#           in oxygen use when short of oxygen
#   Part 4  the networks of part A after the cascade: every segment of the honeycomb drawn as a vessel
#           crossing the tissue at its midpoint, perfused if it still carries blood; and, on the same
#           draws, the January count (every segment below its threshold at first clots, the others
#           keep supplying). The design's test set: the cascades at fixed pressure with TF 75, 100 and
#           125 um and at fixed flow, clots one by one, with TF 150 um. The full model here is on cells of
#           4 um (the design named cells of 2 um); 16 of the cases are also run on cells of 2 um as a check.
#
# and, in Part 5, both forms against two measurements of tumour histology: the living tissue around
# one perfused vessel (Tannock 1968) and the cords of tumour cells fed from stroma (Thomlinson and Gray
# 1955), whose oxygenated rim is narrower than the cord radius at which necrosis starts.
#
# Agreement is reported per case as the difference fast minus full, in points of the scored tissue,
# summarised by its mean (bias) with a 95% bootstrap CI and by the 95% limits of agreement
# (bias +/- 1.96 SD), and, where the full model has at least 5% anoxic tissue, by the Dice overlap
# of the two maps.
#
# Writes results/aps_necrosis.txt and results/aps_necrosis.csv (aps_necrosis_measured.* in the measured mode).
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
avg(v) = sum(v) / length(v)
quick = "quick" in ARGS
measured = "measured" in ARGS                    # parts 1, 2 and 4 with the oxygen values measured in a tumour
suffix = (measured ? "_measured" : "") * (quick ? "_quick" : "")
const H = 20um                                   # the coarse grid
const p_measured = OxygenTissue(P_blood = 26.0, M0 = 10.7 * 1.06e-3)   # Dewhirst 1992 and 1994 (refs/aps_notes.md, section 4)
const p = measured ? p_measured : OxygenTissue()

say("HemoOS, APS part D: does necrosis follow? Fast rules for the anoxic tissue against the full model")
println("(running on ", Threads.nthreads(), " threads)")
say("")

rule_file = joinpath(OUT, "step7_rule.csv")
isfile(rule_file) || error("results/step7_rule.csv is missing: run scripts/step7.jl (or its quick mode) once first")
saved = [split(l, ",") for l in readlines(rule_file)[2:end] if !isempty(strip(l))]
rule_jobs = [(parse(Int, r[1]), parse(Int, r[2])) for r in saved]
rule_thr = [parse(Float64, r[3]) for r in saved]
at(L, w) = rule_thr[findfirst(==((L, w)), rule_jobs)]
rule20 = rule_from_table([25, 50, 100, 200, 400, 800] .* um, [at(L, 20) for L in [25, 50, 100, 200, 400, 800]])
threshold = rule_with_width(rule20, [8, 10, 14, 20, 28, 40] .* um, [at(350, w) / at(350, 20) for w in [8, 10, 14, 20, 28, 40]])

# Agreement of a fast rule with the full model. The cases of one draw (the same shear rates or vessel
# widths at several spacings, TF lengths or ways of counting) are not independent, so the confidence
# interval of the bias resamples whole draws (a cluster bootstrap with the package's generator, through
# bootstrap_ci on the per-draw means: every draw has the same number of cases, so their mean is the
# bias). The limits of agreement (bias +/- 1.96 SD) describe single cases.
function agreement(fast, full, draw; seed = 1)
    d = fast .- full
    ds = describe(d)
    ids = sort(unique(draw))
    per_draw = [avg(d[draw .== k]) for k in ids]
    length(unique(count.(==(k), Ref(draw)) for k in ids)) == 1 || error("agreement: the draws must have the same number of cases")
    ci = length(ids) >= 2 && ds.sd > 0 ? bootstrap_ci(per_draw; seed = seed) : (ds.mean, ds.mean)
    (bias = ds.mean, ci = ci, lo = ds.mean - 1.96 * ds.sd, hi = ds.mean + 1.96 * ds.sd, within5 = 100 * count(x -> abs(x) <= 5, d) / length(d), n = length(d), draws = length(ids))
end
agree_line(a) = string("bias ", r2(a.bias), " points [", r2(a.ci[1]), ", ", r2(a.ci[2]), "], limits of agreement ", r2(a.lo), " to ", r2(a.hi), "; ",
                       r1(a.within5), "% of ", a.n, " cases within 5 points (", a.draws, " draws)")
dice(a, b) = (s = count(a) + count(b); s == 0 ? 1.0 : 2 * count(a .& b) / s)
# the result file, written again after every part with what has been computed so far
function write_results()
  open(joinpath(OUT, "aps_necrosis$(suffix).csv"), "w") do io
    println(io, "part,case,spacing_um,tf_length_um,draw,segments_lost_pct,full_pct,distance_rule_pct,coarse_grid_pct,dice_distance,dice_coarse,drive,coarse_grid_top_pct,dice_coarse_top")
    for r in (@isdefined(res2) ? res2 : [])
        println(io, "arrays,", "array", ",", r.spacing, ",", r.tf, ",", r.draw, ",", r.blocked, ",", r.full, ",", r.dist, ",", r.coarse, ",", r.dice_dist, ",", r.dice_coarse, ",,", r.coarse_top, ",", r.dice_coarse_top)
    end
    for r in (@isdefined(res4) ? res4 : [])
        println(io, "networks,", r.kind, ",", 150, ",", r.tf, ",", r.draw, ",", r.lost, ",", r.full, ",", r.dist, ",", r.coarse, ",", r.dice_dist, ",", r.dice_coarse, ",", r.drive, ",",
                r.coarse_top, ",", r.dice_coarse_top)
    end
    for r in (@isdefined(res4h) ? res4h : [])        # the check of the grid: the full model on cells of 2 um and of 4 um for the same case (dice_distance: the overlap of the two maps)
        println(io, "grid_2um,", r.kind, ",", 150, ",", r.tf, ",", r.draw, ",", r.lost, ",", r.full2, ",,,", r.dice, ",,", r.drive, ",,")
        println(io, "grid_4um,", r.kind, ",", 150, ",", r.tf, ",", r.draw, ",", r.lost, ",", r.full4, ",,,", r.dice, ",,", r.drive, ",,")
    end
    for r in (@isdefined(res3) ? res3 : [])
        println(io, "cells_label,", "array", ",", r.spacing, ",350,", r.draw, ",,", r.label, ",", r.dist_label, ",,,,,,")
        println(io, "cells_full_use,", "array", ",", r.spacing, ",350,", r.draw, ",,", r.C, ",", r.dist_C, ",,,,,,")
        println(io, "cells_fivefold_cut,", "array", ",", r.spacing, ",350,", r.draw, ",,", r.A, ",", r.dist_A, ",,,,,,")
    end
end
end

# ---------------------------------------------------------------------------------------
say("Part 1. One number for each fast rule, set on one vessel of radius 10 um")
R2 = calibrate_reach(p; h = 2um, from = :centre, placements = 4)     # the mean over 16 placements of the vessel within a cell
R4 = calibrate_reach(p; h = 4um, from = :centre, placements = 4)
ringC = calibrate_coarse(p; H = H, ring = true)    # the ring of coarse cells nearest one vessel's oxygenated area in the radial solver
Pe = ringC.P_eff
Pe_top = ringC.hi - 1e-6                         # the top of the same ring: one vessel's coarse map is the same, the overlapping fields of several are not
radial_R = (rp = radial_profile(p; Rc = 10um, Rt = 600um, n = 6000); rp[1][findfirst(<(p.P_necrosis), rp[2])])
measured && say("  (oxygen values measured in a tumour: ", p.P_blood, " mmHg at the vessel wall, consumption ", r2(p.M0 / p.alpha), " mmHg/s; parts 1, 2 and 4; a test set added after the design)")
say("  distance rule, label: R = ", r1(R2 / um), " um on cells of 2 um, ", r1(R4 / um), " um on cells of 4 um (mean over 16 placements of the vessel within a cell; the one-dimensional radial solver: ", r1(radial_R / um), " um)")
R_C = R_A = NaN
if !measured && !isfile(joinpath(OUT, "step5_vessel.csv"))
    say("  (results/step5_vessel.csv is missing: run scripts/step5.jl once to include the cells of step 5; part 3 is left out)")
elseif !measured                                 # the cells of step 5 were run with the default oxygen values
    cellrows = [split(l, ",") for l in readlines(joinpath(OUT, "step5_vessel.csv"))[2:end] if !isempty(strip(l))]
    global R_C = parse(Float64, cellrows[findfirst(r -> startswith(r[1], "full oxygen use; no movement; no growth") && r[2] == "600.0", cellrows)][5]) * um
    global R_A = parse(Float64, cellrows[findfirst(r -> startswith(r[1], "low-oxygen cells use 0.2") && r[2] == "600.0", cellrows)][5]) * um
    say("  distance rule, cells of step 5 after 10 days (results/step5_vessel.csv, a 600 um disc): R = ", r1(R_C / um), " um with full oxygen use (no movement, no growth), ",
        r1(R_A / um), " um with the fivefold cut (the full model)")
end
say("  coarse grid (", r1(H / um), " um cells): effective vessel pressure ", r2(Pe), " mmHg (blood ", p.P_blood, " mmHg): the ring of coarse cells nearest the oxygenated area of one vessel",
    " in the radial solver (", round(Int, ringC.cells), " cells against ", r2(ringC.target_cells), "); the same ring up to ", r2(ringC.hi), " mmHg, where the coarse grid is also run")
check("the distance rule's R agrees with the radial solver within 4 um on both grids", abs(R2 - radial_R) < 4um && abs(R4 - radial_R) < 4um)
say("")

# ---------------------------------------------------------------------------------------
# the arrays: the shear rates and geometry of scripts/cells_in_array.jl
mutable struct Lcg; state::UInt64; end
function uniform!(g::Lcg)
    g.state = g.state * 0x5851f42d4c957f2d + 0x14057b7ef767814f
    ((g.state >> 11) + 0.5) / 9007199254740992.0
end
normal!(g::Lcg) = sqrt(-2 * log(uniform!(g))) * cos(2pi * uniform!(g))
const shear_draws = let sigma = sqrt(log(1 + 0.7^2)), mu = log(77.0) - sigma^2 / 2, g = Lcg(UInt64(20261115))
    for _ in 1:20
        uniform!(g)
    end
    [[exp(mu + sigma * normal!(g)) for _ in 1:61] for _ in 1:16]
end
function array_geometry(spacing_um, h)
    rings = spacing_um < 160 ? 4 : 3
    geom = hex_vessels(spacing_um * um; rings = rings, radius = 10um, h = h)
    centre = geom.vessels[1]
    inner = [hypot(v.x - centre.x, v.y - centre.y) <= 2.05 * spacing_um * um for v in geom.vessels]
    xs = xcenters(geom.slice); ys = ycenters(geom.slice)
    scored = falses(geom.slice.nx, geom.slice.ny)
    for j in eachindex(ys), i in eachindex(xs)
        geom.domain[i, j] || continue
        best = Inf; who = 0
        for (k, v) in enumerate(geom.vessels)
            d2 = (xs[i] - v.x)^2 + (ys[j] - v.y)^2
            d2 < best && (best = d2; who = k)
        end
        scored[i, j] = inner[who]
    end
    lumen = falses(geom.slice.nx, geom.slice.ny)
    for v in geom.vessels
        lumen .|= vessel_cells(geom.slice, v)
    end
    (geom = geom, nv = length(geom.vessels), inner = inner, scored = scored, tissue = geom.domain .& .!lumen)
end
# the coarse cells of a fine slice: a coarse cell is inside (and scored) if the fine cell under its centre is
function coarse_masks(s::TissueSlice, domain, scored)
    nxc = ceil(Int, s.Lx / H); nyc = ceil(Int, s.Ly / H)
    dom = falses(nxc, nyc); sc = falses(nxc, nyc)
    for J in 1:nyc, I in 1:nxc
        i = floor(Int, (I - 0.5) * H / s.h) + 1; j = floor(Int, (J - 0.5) * H / s.h) + 1
        (1 <= i <= s.nx && 1 <= j <= s.ny) || continue
        dom[I, J] = domain[i, j]; sc[I, J] = scored[i, j]
    end
    (Lx = nxc * H, Ly = nyc * H, domain = dom, scored = sc)
end
function coarse_share(s, masks, centres; P_eff = Pe)
    c = coarse_field(p, masks.Lx, masks.Ly, H, centres; P_eff = P_eff, domain = masks.domain)
    st = tissue_state(p, c.slice, c.field)
    t = c.field.tissue .& masks.scored
    (share = 100 * count(st.necrotic .& t) / max(count(t), 1), necrotic = st.necrotic, field = c)
end
# one coarse label per fine cell, for the Dice overlap
function fine_from_coarse(s::TissueSlice, coarse::AbstractMatrix{Bool})
    BitMatrix([coarse[min(size(coarse, 1), floor(Int, (i - 0.5) * s.h / H) + 1), min(size(coarse, 2), floor(Int, (j - 0.5) * s.h / H) + 1)] for i in 1:s.nx, j in 1:s.ny])
end

say("Part 2. The vessel arrays of the January abstract (the full model on cells of 2 um; % of the scored tissue below 0.7 mmHg)")
spacings = quick ? [140.0, 220.0] : [140.0, 180.0, 220.0, 240.0]
tfs = quick ? [350.0] : [250.0, 350.0, 500.0]
ndr = quick ? 4 : 16
geoms = Dict(s => array_geometry(s, 2um) for s in spacings)
jobs = [(s, L, d) for s in spacings for L in tfs for d in 1:ndr]
res2 = Vector{Any}(undef, length(jobs))
t0 = time()
Threads.@threads for q in eachindex(jobs)
    s, L, d = jobs[q]
    G = geoms[s]
    blocked = shear_draws[d][1:G.nv] .< threshold(L * um, 20um)
    vs = [blocked[k] ? with_open(v, false) : v for (k, v) in enumerate(G.geom.vessels)]
    f = oxygen_field(p, G.geom.slice, vs; domain = G.geom.domain, tol = 1e-6)
    st = tissue_state(p, G.geom.slice, f)
    t = f.tissue .& G.scored
    full_map = st.necrotic .& t
    centres = Tuple{Float64,Float64}[(v.x, v.y) for v in vs if v.open]
    dist_map = beyond_reach(G.geom.slice, centres, t; reach = R2)
    masks = coarse_masks(G.geom.slice, G.geom.domain, G.scored)
    cs = coarse_share(G.geom.slice, masks, centres)
    cst = coarse_share(G.geom.slice, masks, centres; P_eff = Pe_top)       # the top of the calibration's ring
    coarse_map = fine_from_coarse(G.geom.slice, cs.necrotic) .& t
    res2[q] = (spacing = s, tf = L, draw = d, blocked = 100 * count(blocked .& G.inner) / 19, full = 100 * count(full_map) / count(t),
               dist = 100 * count(dist_map) / count(t), coarse = cs.share, dice_dist = dice(full_map, dist_map), dice_coarse = dice(full_map, coarse_map),
               coarse_top = cst.share, dice_coarse_top = dice(full_map, fine_from_coarse(G.geom.slice, cst.necrotic) .& t))
end
println("(", length(jobs), " array cases in ", round(Int, time() - t0), " s)")
for s in spacings
    rs = [r for r in res2 if r.spacing == s]
    say("  vessels ", round(Int, s), " um apart: full model ", r1(avg([r.full for r in rs])), "% on average; distance rule ", r1(avg([r.dist for r in rs])),
        "%; coarse grid ", r1(avg([r.coarse for r in rs])), "% (", length(rs), " cases: ", length(tfs), " TF lengths x ", ndr, " draws)")
end
a2d = agreement([r.dist for r in res2], [r.full for r in res2], [r.draw for r in res2]; seed = 21)
a2c = agreement([r.coarse for r in res2], [r.full for r in res2], [r.draw for r in res2]; seed = 22)
say("  distance rule minus full model: ", agree_line(a2d))
say("  coarse grid minus full model:   ", agree_line(a2c))
say("    at the top of its ring (", r2(Pe_top), " mmHg): ", agree_line(agreement([r.coarse_top for r in res2], [r.full for r in res2], [r.draw for r in res2]; seed = 22)))
big2 = [r for r in res2 if r.full >= 5]
if !isempty(big2)
    say("  Dice overlap of the maps where the full model has 5% or more (", length(big2), " cases): distance rule ", r3(avg([r.dice_dist for r in big2])),
        ", coarse grid ", r3(avg([r.dice_coarse for r in big2])))
end
write_results()
say("")

# ---------------------------------------------------------------------------------------
# Part 3 uses the cells of step 5, which were run with the default oxygen values: not in the measured mode
measured || say("Part 3. The cells of step 5 after 10 days, on the arrays it saved (cells of 4 um; TF 350 um; 16 draws)")
cell_files = [(240.0, joinpath(OUT, "step5_array.csv")), (140.0, joinpath(OUT, "step5_array_140_tf350_d10_h4.0.csv"))]
res3 = []
for (s, file) in cell_files
    (measured || isnan(R_C)) && break            # no single-vessel cell results to set the reach from
    isfile(file) || (say("  (", relpath(file, joinpath(OUT, "..")), " is missing: run scripts/cells_in_array.jl first; this case is left out)"); continue)
    hdr = split(readline(file), ",")
    col(name) = findfirst(==(name), hdr)
    rows = [split(l, ",") for l in readlines(file)[2:end] if !isempty(strip(l))]
    G = array_geometry(s, 4um)
    for r in rows
        d = parse(Int, r[col("draw")])
        blocked = shear_draws[d][1:G.nv] .< threshold(350um, 20um)
        t = G.tissue .& G.scored
        centres = Tuple{Float64,Float64}[(v.x, v.y) for (k, v) in enumerate(G.geom.vessels) if !blocked[k]]
        share(R) = 100 * count(beyond_reach(G.geom.slice, centres, t; reach = R)) / count(t)
        push!(res3, (spacing = s, draw = d, label = parse(Float64, r[col("label_below_0p7_pct")]), dist_label = share(R4),
                     C = parse(Float64, r[col("mostly_dead_C_end")]), dist_C = share(R_C), A = parse(Float64, r[col("mostly_dead_A_end")]), dist_A = share(R_A)))
    end
end
if !isempty(res3)
    for s in unique([r.spacing for r in res3])
        rs = [r for r in res3 if r.spacing == s]
        say("  ", round(Int, s), " um: label ", r1(avg([r.label for r in rs])), "% (distance rule ", r1(avg([r.dist_label for r in rs])), "%); mostly dead with full use ",
            r1(avg([r.C for r in rs])), "% (rule ", r1(avg([r.dist_C for r in rs])), "%); with the fivefold cut ", r1(avg([r.A for r in rs])), "% (rule ", r1(avg([r.dist_A for r in rs])), "%)")
    end
    say("  distance rule minus label (4 um):          ", agree_line(agreement([r.dist_label for r in res3], [r.label for r in res3], [r.draw for r in res3]; seed = 31)))
    say("  distance rule minus cells, full use:       ", agree_line(agreement([r.dist_C for r in res3], [r.C for r in res3], [r.draw for r in res3]; seed = 32)))
    say("  distance rule minus cells, fivefold cut:   ", agree_line(agreement([r.dist_A for r in res3], [r.A for r in res3], [r.draw for r in res3]; seed = 33)))
end
measured || (write_results(); say(""))

# ---------------------------------------------------------------------------------------
say("Part 4. The networks of part A after the cascade, each segment a vessel crossing the tissue at its midpoint (cells of 4 um)")
const SIDE4 = 150um
hc = honeycomb_network(8, 14; side = SIDE4, diameter = 20um)
net0 = hc.net
ns = nsegments(net0)
mx = [(net0.x[net0.from[e]] + net0.x[net0.to[e]]) / 2 for e in 1:ns]
my = [(net0.y[net0.from[e]] + net0.y[net0.to[e]]) / 2 for e in 1:ns]
inner = let ep = 1e-6 * SIDE4
    BitVector([minimum(net0.x) + 2SIDE4 + ep < mx[e] < maximum(net0.x) - 2SIDE4 - ep && minimum(net0.y) + 1.5SIDE4 + ep < my[e] < maximum(net0.y) - 1.5SIDE4 - ep for e in 1:ns])
end
nnet = quick ? 8 : 64
nets = let sigma = sqrt(log(1 + 0.3^2)), mu = -sigma^2 / 2, g = Lcg(UInt64(20261116))
    for _ in 1:20
        uniform!(g)
    end
    [with_diameters(net0, net0.diam .* [exp(mu + sigma * normal!(g)) for _ in 1:ns]) for _ in 1:nnet]
end
dps = [pressure_for_mean_shear(x, 77.0; among = inner) for x in nets]
margin = 160um
x0 = minimum(mx) - margin; y0 = minimum(my) - margin
Lx = ceil((maximum(mx) - minimum(mx) + 2margin) / H) * H; Ly = ceil((maximum(my) - minimum(my) + 2margin) / H) * H
# the tissue on cells of h: every cell scored if its nearest segment midpoint is an inner segment's
function net_geometry(h)
    sl = TissueSlice(Lx, Ly; h = h)
    xs = xcenters(sl); ys = ycenters(sl)
    near = zeros(Int, sl.nx, sl.ny)
    for j in 1:sl.ny, i in 1:sl.nx
        best = Inf
        for e in 1:ns
            d2 = (xs[i] - disc[e][1])^2 + (ys[j] - disc[e][2])^2
            d2 < best && (best = d2; near[i, j] = e)
        end
    end
    sc = BitMatrix([inner[near[i, j]] for i in 1:sl.nx, j in 1:sl.ny])
    (slice = sl, scored = sc, masks = coarse_masks(sl, trues(sl.nx, sl.ny), sc))
end
disc = [(mx[e] - x0, my[e] - y0) for e in 1:ns]
G4 = net_geometry(4um)
s4 = G4.slice; scored4 = G4.scored; masks4 = G4.masks
full_model(G, perfused) = (f = oxygen_field(p, G.slice, [MicroVessel(x = disc[e][1], y = disc[e][2], radius = 10um, open = perfused[e]) for e in 1:ns]; tol = 1e-6);
                           t = f.tissue .& G.scored; (map = tissue_state(p, G.slice, f).necrotic .& t, tissue = t))
function net_case(perfused)
    fm = full_model(G4, perfused)
    t = fm.tissue
    full_map = fm.map
    centres = Tuple{Float64,Float64}[disc[e] for e in 1:ns if perfused[e]]     # typed: a cascade can leave no segment perfused
    dist_map = beyond_reach(s4, centres, t; reach = R4)
    cs = coarse_share(s4, masks4, centres)
    cst = coarse_share(s4, masks4, centres; P_eff = Pe_top)                 # the top of the calibration's ring
    coarse_map = fine_from_coarse(s4, cs.necrotic) .& t
    (full = 100 * count(full_map) / count(t), dist = 100 * count(dist_map) / count(t), coarse = cs.share,
     dice_dist = dice(full_map, dist_map), dice_coarse = dice(full_map, coarse_map), coarse_top = cst.share,
     dice_coarse_top = dice(full_map, fine_from_coarse(s4, cst.necrotic) .& t))
end
const FLOW1 = (upstream_share = 1.0, order = :one_by_one)       # fixed total flow, clots one by one (part A's flow1)
cascade4(d, L, drive) = drive == :flow1 ? clot_cascade(nets[d], threshold; L = L * um, dp = dps[d], FLOW1...) :
                                          clot_cascade(nets[d], threshold; L = L * um, dp = dps[d])     # fixed pressure, clots together
tf4 = quick ? [100.0] : [75.0, 100.0, 125.0]
tf4_flow = [150.0]
jobs4 = [(d, L, kind, :pressure) for d in 1:nnet for L in tf4 for kind in (:network, :january)]
prepend!(jobs4, [(d, 0.0, :open, :none) for d in 1:nnet])
append!(jobs4, [(d, L, kind, :flow1) for d in 1:nnet for L in tf4_flow for kind in (:network, :january)])
res4 = Vector{Any}(undef, length(jobs4))
t0 = time()
Threads.@threads for q in eachindex(jobs4)
    d, L, kind, drive = jobs4[q]
    if kind == :open
        perf = trues(ns); lost = 0.0
    else
        c = cascade4(d, L, drive)
        set = kind == :network ? c.blocked : c.first_blocked
        perf = .!set; lost = 100 * count(set .& inner) / count(inner)
    end
    r = net_case(perf)
    res4[q] = (draw = d, tf = L, kind = kind, drive = drive, lost = lost, full = r.full, dist = r.dist, coarse = r.coarse, dice_dist = r.dice_dist, dice_coarse = r.dice_coarse,
               coarse_top = r.coarse_top, dice_coarse_top = r.dice_coarse_top)
end
println("(", length(jobs4), " network cases in ", round(Int, time() - t0), " s)")
drive_name(dr) = dr == :flow1 ? "fixed flow, clots one by one" : "fixed pressure, clots together"
open4 = [r for r in res4 if r.kind == :open]
say("  every segment open: the full model leaves ", r2(avg([r.full for r in open4])), "% of the scored tissue below 0.7 mmHg (largest ", r2(maximum(r.full for r in open4)),
    "%); distance rule ", r2(avg([r.dist for r in open4])), "%, coarse grid ", r2(avg([r.coarse for r in open4])), "%")
measured || check("with every segment open the full model leaves under 0.5% of the scored tissue anoxic in every draw", maximum(r.full for r in open4) < 0.5)
measured && say("  (with the measured oxygen values a single vessel's reach, ", r1(R4 / um), " um, is shorter than the ", r1(SIDE4 * sqrt(3) / 2 / um),
                " um from the centre of a hexagon to its sides: the distance rule calls that tissue anoxic; in the full model the vessels around it add their oxygen)")
conds4 = vcat([(L, :pressure) for L in tf4], [(L, :flow1) for L in tf4_flow])
for (L, dr) in conds4, kind in (:network, :january)
    rs = [r for r in res4 if r.tf == L && r.kind == kind && r.drive == dr]
    say("  TF ", round(Int, L), " um, ", kind == :network ? string("after the cascade (", drive_name(dr), ")") : "January count", ": segments lost ", r1(avg([r.lost for r in rs])),
        "%; anoxic tissue: full model ", r1(avg([r.full for r in rs])), "%, distance rule ", r1(avg([r.dist for r in rs])), "%, coarse grid ", r1(avg([r.coarse for r in rs])), "%")
end
for (L, dr) in conds4
    a = [r.full for r in res4 if r.tf == L && r.kind == :network && r.drive == dr]; b = [r.full for r in res4 if r.tf == L && r.kind == :january && r.drive == dr]
    pc = paired_comparison(a, b; seed = round(Int, L))
    say("  TF ", round(Int, L), " um, ", drive_name(dr), ": anoxic tissue (full model), cascade minus January count on the same draws: ", r1(pc.mean_diff), " points [", r1(pc.ci[1]), ", ",
        r1(pc.ci[2]), "]; higher in ", pc.higher, ", lower in ", pc.lower, ", equal in ", pc.equal, " of ", pc.n)
end
after4 = [r for r in res4 if r.kind == :network]                     # the design's test set: the networks after the cascade
clotted4 = [r for r in res4 if r.kind != :open]                     # with the January count's cases added (secondary)
a4d = agreement([r.dist for r in after4], [r.full for r in after4], [r.draw for r in after4]; seed = 43)
a4c = agreement([r.coarse for r in after4], [r.full for r in after4], [r.draw for r in after4]; seed = 44)
say("  after the cascade (", length(after4), " cases, the design's test set): distance rule minus full model: ", agree_line(a4d))
say("                                              coarse grid minus full model:   ", agree_line(a4c))
say("                                              at the top of its ring (", r2(Pe_top), " mmHg): ", agree_line(agreement([r.coarse_top for r in after4], [r.full for r in after4], [r.draw for r in after4]; seed = 44)))
big4 = [r for r in after4 if r.full >= 5]
if !isempty(big4)
    say("  mean Dice overlap where the full model has 5% or more (", length(big4), " cases): distance rule ", r3(avg([r.dice_dist for r in big4])), ", coarse grid ", r3(avg([r.dice_coarse for r in big4])))
end
p4d = agreement([r.dist for r in clotted4], [r.full for r in clotted4], [r.draw for r in clotted4]; seed = 41)
p4c = agreement([r.coarse for r in clotted4], [r.full for r in clotted4], [r.draw for r in clotted4]; seed = 42)
say("  with the January count's cases added (", length(clotted4), " cases, secondary): distance rule ", agree_line(p4d))
say("                                                   coarse grid ", agree_line(p4c))
write_results()

# the check of the grid: the full model on cells of 2 um against cells of 4 um, on the same perfused sets
nh = quick ? 2 : 16
G2 = net_geometry(2um)
jobs4h = [(d, 100.0, :network, :pressure) for d in 1:nh]
res4h = Vector{Any}(undef, length(jobs4h))
t0 = time()
Threads.@threads for q in eachindex(jobs4h)
    d, L, kind, drive = jobs4h[q]
    c = cascade4(d, L, drive)
    perf = .!c.blocked
    f2 = full_model(G2, perf); f4 = full_model(G4, perf)
    # Dice on the 4-um map against the 2-um map taken onto the 4-um cells (a 4-um cell is anoxic on 2 um if most of its four 2-um cells are)
    up = falses(size(f4.map))
    for j in 1:size(up, 2), i in 1:size(up, 1)
        up[i, j] = count(f2.map[2i-1:2i, 2j-1:2j]) >= 3
    end
    res4h[q] = (draw = d, tf = L, kind = kind, drive = drive, lost = 100 * count(c.blocked .& inner) / count(inner),
                full2 = 100 * count(f2.map) / count(f2.tissue), full4 = 100 * count(f4.map) / count(f4.tissue), dice = dice(f4.map, up .& f4.tissue))
end
println("(", length(jobs4h), " cases on cells of 2 um in ", round(Int, time() - t0), " s)")
d24 = [r.full4 - r.full2 for r in res4h]
dd = describe(d24)
say("  the grid of the full model: cells of 4 um minus cells of 2 um on the same ", nh, " networks (TF 100 um, fixed pressure, after the cascade): ", r2(dd.mean), " points",
    nh >= 2 && dd.sd > 0 ? string(" [", r2(bootstrap_ci(d24; seed = 45)[1]), ", ", r2(bootstrap_ci(d24; seed = 45)[2]), "]") : "",
    ", largest difference ", r2(maximum(abs.(d24))), " points (anoxic share on 2 um ", r1(avg([r.full2 for r in res4h])), "% on average); mean Dice ", r3(avg([r.dice for r in res4h])))
check("the full model on cells of 4 um is within 1 point of cells of 2 um in every one of these networks", maximum(abs.(d24)) <= 1)
write_results()
say("")
if measured                                      # part 5 sets the default and the measured values side by side: once, in the default mode
    say(count(RESULTS), " of ", length(RESULTS), " checks passed")
    open(io -> foreach(l -> println(io, l), LINES), joinpath(OUT, "aps_necrosis$(suffix).txt"), "w")
    exit(all(RESULTS) ? 0 : 1)
end

# ---------------------------------------------------------------------------------------
say("Part 5. Against tumour histology (oxygen label of step 3, one-dimensional solvers; no fitting)")
label_r(pp) = (rr = radial_profile(pp; Rc = 9.5um, Rt = 600um, n = 6000); rr[1][findfirst(<(pp.P_necrosis), rr[2])])
for (name, pp) in (("default (60 mmHg, 7.0 mmHg/s)", p), ("measured in tumours (26 mmHg, 10.7 mmHg/s)", p_measured))
    say("  one perfused vessel of radius 9.5 um, ", name, ": tissue above 0.7 mmHg out to ", r1(label_r(pp) / um), " um from its axis",
        " (living cord around single vessels in a mouse mammary carcinoma: 85-90 um, most cords 60-120 um; Tannock 1968)")
end
say("  cords fed from their surface at stroma pO2 P0 (critical cord radius at which the axis falls below 0.7 mmHg; oxygenated rim of a cord 600 um in radius; their ratio):")
cords = []
for (name, pp) in (("default", p), ("measured", p_measured)), P0 in (20.0, 26.0, 40.0)
    c = cord_rim(pp; P0 = P0)
    push!(cords, (params = name, P0 = P0, Rcrit = c.Rcrit, rim = c.rim, ratio = c.ratio))
    say("    ", rpad(name, 9), " P0 ", rpad(round(Int, P0), 3), " mmHg: critical radius ", lpad(r1(c.Rcrit / um), 6), " um, rim ", lpad(r1(c.rim / um), 6), " um, ratio ", r3(c.ratio))
end
say("    distance rule: rim = critical radius = R, ratio 1 whatever R")
say("    human bronchial carcinoma cords (Thomlinson and Gray 1955): no necrosis below 160 um radius, always above 200 um (critical radii 140-190 um);",
    " viable sheath never wider than 180 um, about 100 um around large necroses: ratio about 0.6")
check("the full model's rim is narrower than its critical radius in every cord (ratio below 0.8)", all(c.ratio < 0.8 for c in cords))
say("")

write_results()
say(count(RESULTS), " of ", length(RESULTS), " checks passed")
open(io -> foreach(l -> println(io, l), LINES), joinpath(OUT, "aps_necrosis$(suffix).txt"), "w")
exit(all(RESULTS) ? 0 : 1)
