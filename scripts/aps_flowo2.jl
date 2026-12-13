# APS 2027, part E: oxygen carried by the blood. In part D every perfused segment held one oxygen
# pressure at its wall, whatever its flow, so tissue lost oxygen only where segments clotted or lost
# their flow. Here the blood brings the oxygen (src/o2transport.jl): it enters through the inlets
# at an inflow pressure, carries oxygen on haemoglobin and in plasma, and gives it to the tissue
# along every segment, so segments far downstream, or slowed by the clots around them, hold less.
#
#   julia --project=. -t auto scripts/aps_flowo2.jl            (64 networks; about an hour on 4 threads)
#   julia --project=. -t auto scripts/aps_flowo2.jl quick      (4 networks)
#
# The networks, their width draws, the driving pressures, the clot rule, the cascades and the tissue
# (each segment a disc of radius 10 um where it crosses the slice at its midpoint, cells of 4 um,
# the scored tissue that of the inner segments) are those of part D (scripts/aps_necrosis.jl, part 4).
#
#   Part 1  the blood (none of it fitted): the default tissue values with human blood entering at 60 mmHg,
#           part D's wall pressure.
#   Part 2  every network (64 draws): every segment open; after the cascade at fixed pressure (TF 100 um,
#           clots together); after the cascade at fixed total flow (TF 150 um, clots one by one). The
#           anoxic share of the scored tissue (below 0.7 mmHg) with blood-borne oxygen, against fixed
#           walls on the same perfused segments and against the January count (each segment deciding
#           alone; fixed walls), on the same draws.
#   Part 3  the fast rules of part D against blood-borne oxygen: the 20-um grid run with the same blood
#           (each perfused segment one cell held at the calibrated factor times its wall pressure, at
#           both ends of the calibration's ring) and the distance rule (which cannot see the blood).
#   Part 4  how much the answers move with the blood (16 draws each): haematocrit 0.20; blood entering at the
#           arterial 95 mmHg (an upper bound); and the values measured in a rat carcinoma (10.7 mmHg/s) with rat
#           blood entering at 35 and 50 mmHg, within the perivascular pO2 measured next to arterioles in rat window
#           chambers (29-49 mmHg, tumour and normal arterioles pooled; tumour arterioles over 32 mmHg), with the
#           fast rules against them too.
#   Checks  the fixed-wall shares are those of part D (results/aps_necrosis*.csv) for the same cases; the
#           20-um twin with a very fast flow gives part D's 20-um grid; every coupled solution converged;
#           the oxygen entering minus leaving equals what the segments gave the tissue.
#
# Writes results/aps_flowo2.txt and results/aps_flowo2.csv.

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
suffix = quick ? "_quick" : ""
const TWIN_SLOPE = 0.4                            # the slope share of the 20-um twin (one cell per vessel); 0.1 for the discs of the full model

say("HemoOS, APS part E: oxygen carried by the blood (flow-dependent delivery) on the networks of part D")
println("(running on ", Threads.nthreads(), " threads)")
say("")

# ---------------------------------------------------------------------------------------
# the oxygen value sets: tissue (step 3; Dewhirst 1992 and 1994) and blood (refs/aps_notes.md, part E)
const HUMAN = BloodO2(hct = 0.45, C0 = 20.7, P50 = 26.8, n = 2.7, alpha = 1.37e-3)
const RAT = BloodO2(hct = 0.40, C0 = 20.7, P50 = 36.0, n = 2.7, alpha = 1.37e-3)
const DEFAULT = (name = "default", p = OxygenTissue(), blood = HUMAN, wall = 60.0, P_in = 60.0,
                 label = "default tissue values (7.0 mmHg/s), human blood (haematocrit 0.45, P50 26.8 mmHg, n 2.7) entering at 60 mmHg")
const MEASURED = (name = "measured", p = OxygenTissue(P_blood = 26.0, M0 = 10.7 * 1.06e-3), blood = RAT, wall = 26.0, P_in = 35.0,
                  label = "values measured in a rat carcinoma (10.7 mmHg/s), rat blood (haematocrit 0.40, P50 36 mmHg, n 2.7) entering at 35 mmHg")
const SETS = [DEFAULT]

# ---------------------------------------------------------------------------------------
# the networks, rule and tissue of part D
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

const H = 20um
const SIDE4 = 150um
hc = honeycomb_network(8, 14; side = SIDE4, diameter = 20um)
net0 = hc.net
ns = nsegments(net0)
mx = [(net0.x[net0.from[e]] + net0.x[net0.to[e]]) / 2 for e in 1:ns]
my = [(net0.y[net0.from[e]] + net0.y[net0.to[e]]) / 2 for e in 1:ns]
inner = let ep = 1e-6 * SIDE4
    BitVector([minimum(net0.x) + 2SIDE4 + ep < mx[e] < maximum(net0.x) - 2SIDE4 - ep && minimum(net0.y) + 1.5SIDE4 + ep < my[e] < maximum(net0.y) - 1.5SIDE4 - ep for e in 1:ns])
end
nnet = quick ? 4 : 64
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
disc = [(mx[e] - x0, my[e] - y0) for e in 1:ns]
const sl = TissueSlice(Lx, Ly; h = 4um)
scored = let xs = xcenters(sl), ys = ycenters(sl)
    near = zeros(Int, sl.nx, sl.ny)
    for j in 1:sl.ny, i in 1:sl.nx
        best = Inf
        for e in 1:ns
            d2 = (xs[i] - disc[e][1])^2 + (ys[j] - disc[e][2])^2
            d2 < best && (best = d2; near[i, j] = e)
        end
    end
    BitMatrix([inner[near[i, j]] for i in 1:sl.nx, j in 1:sl.ny])
end
vessels(perf) = [MicroVessel(x = disc[e][1], y = disc[e][2], radius = 10um, open = perf[e]) for e in 1:ns]
anoxic_share(p, P, tissue) = (t = tissue .& scored; 100 * count(t .& (P .< p.P_necrosis)) / count(t))
# the 20-um grid of part D: a coarse cell is scored if the fine cell under its centre is; a perfused segment is
# the one coarse cell that holds its disc's centre (a disc of a quarter cell's radius about that cell's centre)
const coarse = let nxc = ceil(Int, sl.Lx / H), nyc = ceil(Int, sl.Ly / H)
    sc = falses(nxc, nyc)
    for J in 1:nyc, I in 1:nxc
        i = floor(Int, (I - 0.5) * H / sl.h) + 1; j = floor(Int, (J - 0.5) * H / sl.h) + 1
        (1 <= i <= sl.nx && 1 <= j <= sl.ny) && (sc[I, J] = scored[i, j])
    end
    (slice = TissueSlice(nxc * H, nyc * H; h = H), scored = sc)
end
# (a clotted segment is left out, as on part D's 20-um grid, where its cell is tissue: it is put off the grid)
coarse_vessels(perf) = [perf[e] ? MicroVessel(x = (clamp(floor(Int, disc[e][1] / H) + 1, 1, coarse.slice.nx) - 0.5) * H,
                                              y = (clamp(floor(Int, disc[e][2] / H) + 1, 1, coarse.slice.ny) - 0.5) * H, radius = 0.25H) :
                                  MicroVessel(x = -1.0, y = -1.0, radius = 0.25H, open = false) for e in 1:ns]
coarse_share(p, P, tissue) = (t = tissue .& coarse.scored; 100 * count(t .& (P .< p.P_necrosis)) / count(t))
const FLOW1 = (upstream_share = 1.0, order = :one_by_one)
cascade(d, L, drive) = drive == :flow1 ? clot_cascade(nets[d], threshold; L = L * um, dp = dps[d], FLOW1...) :
                                         clot_cascade(nets[d], threshold; L = L * um, dp = dps[d])
say("Networks of part D: ", nnet, " width draws of the 8-by-14 honeycomb (", ns, " segments, ", count(inner), " inner), mean wall shear rate 77 1/s over the inner segments;",
    " tissue ", r1(Lx / um), " by ", r1(Ly / um), " um on cells of 4 um, each segment a disc of radius 10 um at its midpoint")
say("")

function coupled(set, d, perf, drop, Pin)
    fl = network_flow(nets[d]; open = perf, dp = drop)
    flow_oxygen(set.p, set.blood, sl, vessels(perf), nets[d], fl.flow, fl.pressure; P_in = Pin)
end
function twin(set, d, perf, drop, Pin, scale; speed = 1.0)
    fl = network_flow(nets[d]; open = perf, dp = drop)
    # a vessel here is one cell: its flux answers its wall pressure more strongly, relative to the held-neighbour slope, than a
    # disc of many cells does (about 2 pi / ln(R / r) against 8 for one cell's four faces), hence the larger slope share
    r = flow_oxygen(set.p, set.blood, coarse.slice, coarse_vessels(perf), nets[d], fl.flow .* speed, fl.pressure .* speed; P_in = Pin, wall_scale = scale,
                    slope_share = TWIN_SLOPE)
    (share = coarse_share(set.p, r.P, r.tissue), converged = r.converged)
end
mean_inner_wall(r) = avg(r.Pwall[inner .& .!isnan.(r.Pwall)])
# summaries that survive a cascade leaving no inner segment perfused, or no blood at all
safe(f, v) = isempty(v) ? NaN : f(v)
ratio(a, b) = b == 0 ? (a == 0 ? 0.0 : Inf) : a / b
favg(v) = (u = filter(isfinite, v); isempty(u) ? NaN : avg(u))

# ---------------------------------------------------------------------------------------
say("Part 1. The blood (none of it fitted)")
P_in = Dict(set.name => set.P_in for set in SETS)
for set in SETS
    b = set.blood
    say("  ", set.label, ": oxygen content ", r2(o2_content(b, set.P_in)), " mol/m^3 at the inflow (saturation ", r1(100 * o2_saturation(b, set.P_in)), "%)")
end
say("  (the walls of part D held ", DEFAULT.wall, " mmHg (", MEASURED.wall, " with the measured values); the pressures measured next to flowing vessels of a rat carcinoma were 12 to 26 mmHg)")
say("")

# the 20-um grid's factor: part D's effective pressure over the wall pressure, at both ends of the ring
ringof(set) = (rc = calibrate_coarse(set.p; H = H, ring = true); (lo = rc.P_eff / set.wall, hi = (rc.hi - 1e-6) / set.wall, Pe = rc.P_eff, Pe_top = rc.hi - 1e-6))
const RING = [ringof(set) for set in SETS]
const RING_MEASURED = ringof(MEASURED)

# ---------------------------------------------------------------------------------------
const NFIXED = quick ? nnet : 4          # the draws whose fixed-wall shares are computed here and checked against part D's file
function read_partD(name)
    f = joinpath(OUT, name == "default" ? "aps_necrosis.csv" : "aps_necrosis_measured.csv")
    dct = Dict{Tuple{String,Float64,Int,String},NamedTuple}()
    isfile(f) || return dct
    for l in readlines(f)[2:end]
        startswith(l, "networks,") || continue
        r = split(l, ",")
        # case, TF, draw, drive -> the full model, the distance rule and the 20-um grid at both ends of its ring
        dct[(String(r[2]), parse(Float64, r[4]), parse(Int, r[5]), String(r[12]))] =
            (full = parse(Float64, r[7]), dist = parse(Float64, r[8]), coarse = parse(Float64, r[9]), coarse_top = parse(Float64, r[13]))
    end
    dct
end
const PARTD = [read_partD(set.name) for set in SETS]
const PARTD_MEASURED = read_partD("measured")
keyD(dr, L, d) = (dr == :open ? "open" : "network", L, d, dr == :open ? "none" : string(dr))

say("Part 2. Every network: anoxic tissue (scored, below 0.7 mmHg) with blood-borne oxygen against fixed walls and the January count")
conds = [(0.0, :open), (100.0, :pressure), (150.0, :flow1)]
jobs = [(si, d, L, dr) for si in eachindex(SETS) for d in 1:nnet for (L, dr) in conds]
res = Vector{Any}(undef, length(jobs))
t0 = time()
Threads.@threads for q in eachindex(jobs)
    si, d, L, dr = jobs[q]
    set = SETS[si]
    if dr == :open
        perf = trues(ns); drop = dps[d]; lost = 0.0; jan = trues(ns)
    else
        c = cascade(d, L, dr)
        perf = .!c.blocked; lost = 100 * count(c.blocked .& inner) / count(inner)
        drop = isfinite(c.drop) ? c.drop : dps[d]          # no way left at fixed flow: nothing flows, whatever the pressure
        jan = .!c.first_blocked
    end
    # the fixed walls of part D: computed here for the first draws (to check them against part D's file) and
    # otherwise read from it, as they are the same calculation
    k = keyD(dr, L, d)
    if d <= NFIXED || !haskey(PARTD[si], k)
        fixed = oxygen_field(set.p, sl, vessels(perf); tol = 1e-6)
        fixed_jan = dr == :open ? fixed : oxygen_field(set.p, sl, vessels(jan); tol = 1e-6)
        sh_fixed = anoxic_share(set.p, fixed.P, fixed.tissue); sh_jan = anoxic_share(set.p, fixed_jan.P, fixed_jan.tissue); computed = true
    else
        sh_fixed = PARTD[si][k].full
        sh_jan = dr == :open ? sh_fixed : PARTD[si][("january", L, d, string(dr))].full
        computed = false
    end
    dist = haskey(PARTD[si], k) ? PARTD[si][k].dist : NaN
    r = coupled(set, d, perf, drop, P_in[set.name])
    tw = twin(set, d, perf, drop, P_in[set.name], RING[si].lo)
    twt = twin(set, d, perf, drop, P_in[set.name], RING[si].hi)
    # the twin's geometry: with a very fast flow and the wall pressure of part D at the inflow it is part D's 20-um grid
    chk = d == 1 ? twin(set, d, perf, drop, set.wall, RING[si].lo; speed = 1e6).share : NaN
    w = r.Pwall[inner .& perf]
    res[q] = (set = set.name, draw = d, tf = L, drive = dr, lost = lost, inner_perfused = length(w),
              january_lost = dr == :open ? 0.0 : 100 * count(.!jan .& inner) / count(inner),
              fixed = sh_fixed, january = sh_jan, computed = computed, dist = dist,
              flow = anoxic_share(set.p, r.P, r.tissue), coarse = tw.share, coarse_top = twt.share, coarse_check = chk,
              wall_mean = safe(avg, w), wall_min = safe(minimum, w), wall_max = safe(maximum, w),
              outflow_share = r.blood.entering > 0 ? r.blood.leaving / r.blood.entering : NaN,
              converged = r.converged && tw.converged && twt.converged, outer = r.outer, sweeps = r.sweeps,
              balance = ratio(abs(r.blood.entering - r.blood.leaving - sum(r.loss) + r.unsupplied), r.blood.entering), mismatch = r.mismatch,
              unsupplied = ratio(r.unsupplied, sum(r.loss)),
              use_balance = ratio(abs(r.supply - r.demand), r.demand))
end
say("  (", length(jobs), " cases in ", round(Int, time() - t0), " s)")

open(joinpath(OUT, "aps_flowo2$(suffix).csv"), "w") do io
    println(io, "set,draw,tf_length_um,drive,segments_lost_pct,january_lost_pct,anoxic_fixed_pct,anoxic_january_pct,fixed_computed_here,anoxic_flow_pct,",
            "coarse_grid_flow_pct,coarse_grid_flow_top_pct,distance_rule_pct,wall_mean_mmHg,wall_min_mmHg,wall_max_mmHg,outflow_share,converged,rounds,sweeps,balance,mismatch_mmHg,use_balance")
    for r in res
        println(io, join((r.set, r.draw, r.tf, r.drive, r.lost, r.january_lost, r.fixed, r.january, r.computed, r.flow, r.coarse, r.coarse_top, r.dist,
                          r.wall_mean, r.wall_min, r.wall_max, r.outflow_share, r.converged, r.outer, r.sweeps, r.balance, r.mismatch, r.use_balance), ","))
    end
end

drive_name(dr) = dr == :open ? "every segment open" : dr == :flow1 ? "after the cascade at fixed flow (TF 150 um, clots one by one)" :
                 "after the cascade at fixed pressure (TF 100 um, clots together)"
sd(v) = (m = avg(v); sqrt(sum((v .- m) .^ 2) / max(length(v) - 1, 1)))
for set in SETS
    say("  ", set.label, "; inflow ", r2(P_in[set.name]), " mmHg:")
    for (L, dr) in conds
        rs = [r for r in res if r.set == set.name && r.drive == dr]
        fl = [r.flow for r in rs]; fx = [r.fixed for r in rs]; jn = [r.january for r in rs]
        say("    ", drive_name(dr), ": segments lost ", r1(avg([r.lost for r in rs])), "%; anoxic tissue with blood-borne oxygen ", r1(avg(fl)), " +/- ", r1(sd(fl)),
            "% (median ", r1(sample_quantile(fl, 0.5)), "), with fixed walls ", r1(avg(fx)), " +/- ", r1(sd(fx)), "%",
            dr == :open ? "" : string(", January count (fixed walls) ", r1(avg(jn)), "%"),
            "; inner wall pressures ", r1(favg([r.wall_min for r in rs])), " to ", r1(favg([r.wall_max for r in rs])), " mmHg (mean of the draws' lowest and highest), mean ",
            r1(favg([r.wall_mean for r in rs])), " (", count(r -> r.inner_perfused == 0, rs), " draws with no inner segment perfused); the blood leaves with ",
            r1(100 * favg([r.outflow_share for r in rs])), "% of the oxygen it brought")
        pc = paired_comparison(fl, fx; seed = round(Int, 1000 + L))
        say("      blood-borne minus fixed walls (same perfused segments): ", r1(pc.mean_diff), " points [", r1(pc.ci[1]), ", ", r1(pc.ci[2]), "]; higher in ", pc.higher,
            ", lower in ", pc.lower, ", equal in ", pc.equal, " of ", pc.n)
        if dr != :open
            pj = paired_comparison(fl, jn; seed = round(Int, 2000 + L))
            say("      blood-borne after the cascade minus the January count: ", r1(pj.mean_diff), " points [", r1(pj.ci[1]), ", ", r1(pj.ci[2]), "]; higher in ", pj.higher,
                ", lower in ", pj.lower, ", equal in ", pj.equal, " of ", pj.n)
        end
    end
end
say("")

# ---------------------------------------------------------------------------------------
# agreement of a fast rule with the blood-borne model, as in part D: the bias with a cluster bootstrap over draws
# (each draw has the same number of cases), limits of agreement for single cases
function agreement(fast, full, draw; seed = 1)
    d = fast .- full
    ds = describe(d)
    ids = sort(unique(draw))
    per_draw = [avg(d[draw .== k]) for k in ids]
    ci = length(ids) >= 2 && ds.sd > 0 ? bootstrap_ci(per_draw; seed = seed) : (ds.mean, ds.mean)
    (bias = ds.mean, ci = ci, lo = ds.mean - 1.96 * ds.sd, hi = ds.mean + 1.96 * ds.sd, within5 = 100 * count(x -> abs(x) <= 5, d) / length(d), n = length(d), draws = length(ids))
end
agree_line(a) = string("bias ", r2(a.bias), " points [", r2(a.ci[1]), ", ", r2(a.ci[2]), "], limits of agreement ", r2(a.lo), " to ", r2(a.hi), "; ",
                       r1(a.within5), "% of ", a.n, " cases within 5 points (", a.draws, " draws)")
met(a) = abs(a.bias) <= 2 && a.lo >= -5 && a.hi <= 5
say("Part 3. The fast rules against blood-borne oxygen (the networks after the cascade: TF 100 um at fixed pressure and TF 150 um at fixed flow; tolerances of part D: bias within 2 points, limits within 5)")
for (si, set) in enumerate(SETS)
    after = [r for r in res if r.set == set.name && r.drive != :open]
    dr = [r.draw for r in after]
    ac = agreement([r.coarse for r in after], [r.flow for r in after], dr; seed = 51)
    act = agreement([r.coarse_top for r in after], [r.flow for r in after], dr; seed = 52)
    say("  ", set.name, ": 20-um grid with the same blood (factor ", r2(RING[si].lo), ", effective ", r2(RING[si].Pe), " mmHg at a wall of ", set.wall, "): ", agree_line(ac),
        met(ac) ? "  -> within the tolerances" : "  -> outside the tolerances")
    say("  ", repeat(" ", length(set.name)), "  at the top of its ring (factor ", r2(RING[si].hi), "): ", agree_line(act), met(act) ? "  -> within the tolerances" : "  -> outside the tolerances")
    if all(r -> isfinite(r.dist), after)
        ad = agreement([r.dist for r in after], [r.flow for r in after], dr; seed = 53)
        say("  ", repeat(" ", length(set.name)), "  distance rule (part D's maps; it cannot see the blood): ", agree_line(ad), met(ad) ? "  -> within the tolerances" : "  -> outside the tolerances")
    end
    op = [r for r in res if r.set == set.name && r.drive == :open]
    say("  ", repeat(" ", length(set.name)), "  every segment open: blood-borne ", r2(avg([r.flow for r in op])), "%, 20-um grid ", r2(avg([r.coarse for r in op])), "% (top ",
        r2(avg([r.coarse_top for r in op])), "%), distance rule ", r2(avg([r.dist for r in op])), "%")
end
say("")

# ---------------------------------------------------------------------------------------
nsens = min(16, nnet)
say("Part 4. How much the answers move with the blood (the first ", nsens, " draws; the fixed walls and the January count do not depend on the blood)")
const SENS = [
    (name = "default tissue, haematocrit 0.20 (the median measured in rat-tumour microvessels)", set = DEFAULT,
     blood = BloodO2(hct = 0.20, C0 = 20.7, P50 = 26.8, n = 2.7, alpha = 1.37e-3), P_in = 60.0, partd = 1, fast = false),
    (name = "default tissue, blood entering at 95 mmHg (arterial)", set = DEFAULT, blood = HUMAN, P_in = 95.0, partd = 1, fast = false),
    (name = "values measured in a rat carcinoma (10.7 mmHg/s), rat blood entering at 35 mmHg", set = MEASURED, blood = RAT, P_in = 35.0, partd = 2, fast = true),
    (name = "values measured in a rat carcinoma (10.7 mmHg/s), rat blood entering at 50 mmHg", set = MEASURED, blood = RAT, P_in = 50.0, partd = 2, fast = true),
]
jobs4 = [(k, d, L, dr) for k in eachindex(SENS) for d in 1:nsens for (L, dr) in conds]
res4 = Vector{Any}(undef, length(jobs4))
t0 = time()
Threads.@threads for q in eachindex(jobs4)
    k, d, L, dr = jobs4[q]
    sv = SENS[k]
    set = merge(sv.set, (blood = sv.blood,))
    if dr == :open
        perf = trues(ns); drop = dps[d]
    else
        c = cascade(d, L, dr); perf = .!c.blocked; drop = isfinite(c.drop) ? c.drop : dps[d]
    end
    r = coupled(set, d, perf, drop, sv.P_in)
    D = sv.partd == 1 ? PARTD[1] : PARTD_MEASURED
    kD = keyD(dr, L, d)
    fixed = haskey(D, kD) ? D[kD].full : NaN
    jan = dr == :open ? fixed : (haskey(D, ("january", L, d, string(dr))) ? D[("january", L, d, string(dr))].full : NaN)
    main = sv.partd == 1 ? only([x for x in res if x.set == "default" && x.draw == d && x.drive == dr]).flow : NaN
    ring = sv.partd == 1 ? RING[1] : RING_MEASURED
    tw = sv.fast ? twin(set, d, perf, drop, sv.P_in, ring.lo) : (share = NaN, converged = true)
    twt = sv.fast ? twin(set, d, perf, drop, sv.P_in, ring.hi) : (share = NaN, converged = true)
    res4[q] = (k = k, draw = d, drive = dr, flow = anoxic_share(set.p, r.P, r.tissue), fixed = fixed, january = jan, main = main,
               dist = haskey(D, kD) ? D[kD].dist : NaN, coarse = tw.share, coarse_top = twt.share,
               wall_mean = safe(avg, r.Pwall[inner .& perf]), converged = r.converged && tw.converged && twt.converged, unsupplied = ratio(r.unsupplied, sum(r.loss)),
               mismatch = r.mismatch)
end
say("  (", length(jobs4), " cases in ", round(Int, time() - t0), " s)")
for (k, sv) in enumerate(SENS)
    say("  ", sv.name, ":")
    for (L, dr) in conds
        rs = [r for r in res4 if r.k == k && r.drive == dr]
        fl = [r.flow for r in rs]
        say("    ", drive_name(dr), ": anoxic with blood-borne oxygen ", r1(avg(fl)), " +/- ", r1(sd(fl)), "%",
            sv.partd == 1 ? string(" (the main set on the same draws ", r1(avg([r.main for r in rs])), "%)") : "",
            ", fixed walls ", r1(avg([r.fixed for r in rs])), "%", dr == :open ? "" : string(", January count ", r1(avg([r.january for r in rs])), "%"),
            "; mean inner wall ", r1(favg([r.wall_mean for r in rs])), " mmHg")
    end
    if sv.fast
        after = [r for r in res4 if r.k == k && r.drive != :open]
        drw = [r.draw for r in after]
        ac = agreement([r.coarse for r in after], [r.flow for r in after], drw; seed = 60 + k)
        act = agreement([r.coarse_top for r in after], [r.flow for r in after], drw; seed = 70 + k)
        ad = agreement([r.dist for r in after], [r.flow for r in after], drw; seed = 80 + k)
        say("    fast rules after the cascade: 20-um grid with the same blood ", agree_line(ac), met(ac) ? "  -> within the tolerances" : "  -> outside the tolerances")
        say("                                  at the top of its ring ", agree_line(act), met(act) ? "  -> within the tolerances" : "  -> outside the tolerances")
        say("                                  distance rule ", agree_line(ad), met(ad) ? "  -> within the tolerances" : "  -> outside the tolerances")
    end
end
open(joinpath(OUT, "aps_flowo2_sensitivity$(suffix).csv"), "w") do io
    println(io, "variant,draw,drive,anoxic_flow_pct,anoxic_flow_main_pct,anoxic_fixed_pct,anoxic_january_pct,coarse_grid_flow_pct,coarse_grid_flow_top_pct,distance_rule_pct,wall_mean_mmHg,converged,unsupplied_share,mismatch_mmHg")
    for r in res4
        println(io, join((replace(SENS[r.k].name, "," => ";"), r.draw, r.drive, r.flow, r.main, r.fixed, r.january, r.coarse, r.coarse_top, r.dist, r.wall_mean, r.converged, r.unsupplied, r.mismatch), ","))
    end
end
say("")

# ---------------------------------------------------------------------------------------
say("Checks")
check("every coupled solution of part 4 converged, with every wall within 0.05 mmHg of what its blood gives it", all(r.converged for r in res4) && maximum(r.mismatch for r in res4) < 0.05)
check("every coupled solution converged, full model and 20-um grid (tissue to 1e-6 mmHg a sweep, walls to 0.01 mmHg)", all(r.converged for r in res))
check("in every case the oxygen entering minus leaving equals what the segments gave, to 1e-9 of the inflow", maximum(r.balance for r in res) < 1e-9)
check(string("in every case the tissue took from the segments no more than their blood brought, to 0.1% of its use (largest ",
             r3(100 * maximum(r.unsupplied for r in res)), "%)"), maximum(r.unsupplied for r in res) < 1e-3)
check("in every case what the segments gave equals what the tissue used, to 1e-4", maximum(r.use_balance for r in res) < 1e-4)
check("in every case every wall pressure is within 0.05 mmHg of what its blood gives it", maximum(r.mismatch for r in res) < 0.05)
for (si, set) in enumerate(SETS)
    file = set.name == "default" ? "aps_necrosis.csv" : "aps_necrosis_measured.csv"
    if isempty(PARTD[si])
        say("  (results/", file, " is missing: the fixed-wall shares were all computed here and are not compared with part D)")
        continue
    end
    diffs = Float64[]
    for r in res
        (r.set == set.name && r.computed) || continue
        push!(diffs, abs(r.fixed - get(PARTD[si], keyD(r.drive, r.tf, r.draw), (full = NaN,)).full))
        r.drive == :open || push!(diffs, abs(r.january - get(PARTD[si], ("january", r.tf, r.draw, string(r.drive)), (full = NaN,)).full))
    end
    nread = count(r -> r.set == set.name && !r.computed, res)
    check(string("the fixed-wall shares computed here (", set.name, ", ", length(diffs), " cases) are those of part D in results/", file, " (largest difference ",
                 isempty(diffs) ? "none" : string(maximum(diffs)), " points); the other ", nread, " cases read from it"),
          !isempty(diffs) && all(isfinite, diffs) && maximum(diffs) < 1e-9)
    cd = [abs(r.coarse_check - PARTD[si][keyD(r.drive, r.tf, r.draw)].coarse) for r in res if r.set == set.name && r.draw == 1]
    check(string("the 20-um twin with a very fast flow and part D's wall pressure at the inflow gives part D's 20-um grid (", set.name, ", draw 1, ", length(cd),
                 " cases; largest difference ", r2(maximum(cd)), " points)"), maximum(cd) < 0.05)
end
say("")
say(count(RESULTS), " of ", length(RESULTS), " checks passed")
open(joinpath(OUT, "aps_flowo2$(suffix).txt"), "w") do io
    foreach(l -> println(io, l), LINES)
end
all(RESULTS) || exit(1)
