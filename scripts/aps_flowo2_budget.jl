# APS 2027, part E (continued): the oxygen budget behind part E. With oxygen carried by the blood, how
# much tissue goes anoxic depends on how much oxygen the blood brings against what the tissue would use,
# and in the 2-D disc construct that rests on two choices no measurement fixes: the blood flow of the
# networks (set by part D's mean wall shear rate of 77 1/s and the honeycomb's long serial paths) and the
# depth of tissue each segment feeds (its length, 150 um: the slice stands for a slab one segment thick).
# This script states both and shows how much part E's answers move with them (the physics review of part E).
#
#   julia --project=. -t auto scripts/aps_flowo2_budget.jl            (64 networks; parts 3 and 4 on the first 16; about 30 minutes on 4 threads)
#   julia --project=. -t auto scripts/aps_flowo2_budget.jl quick      (2 networks)
#
#   Part 1  the geometry the disc construct implies: tissue per inner segment, vessel length per volume of
#           tissue, vascular volume fraction.
#   Part 2  every case of part E (64 draws; every segment open, after the cascade at fixed pressure, after the
#           cascade at fixed flow): the total blood flow, the perfusion of the slab, and the oxygen the blood
#           brings over what the tissue would use at its full rate; how the anoxic share of part E follows it.
#   Part 3  the slab the slice stands for: blood-borne oxygen with each segment feeding 100 or 200 um of tissue
#           depth instead of 150 (the first 16 draws).
#   Part 4  the level against the fall: fixed walls at each case's mean inner wall pressure with blood-borne
#           oxygen, against blood-borne oxygen and against fixed walls at 60 mmHg (the first 16 draws).
#   Part 5  the perfusion: every case again with each draw's flows raised until its open network is perfused
#           as PET measured in viable glioma (36.3 mL/100 mL/min), the cascades' clots kept as they were (64 draws);
#           and part D's distance rule against the blood-borne model there and at the networks' own flow.
#
# The depth of tissue a segment feeds enters the coupling only through depth / flow, so part 3 is the same as
# scaling every flow by 150 um / depth (x1.5 and x0.75); part 5 goes as far as glioma's blood flow.
#
# Reads results/aps_flowo2.csv (part E, scripts/aps_flowo2.jl). Writes results/aps_flowo2_budget.txt and .csv.

using HemoOS

const OUT = joinpath(@__DIR__, "..", "results")
const LINES = String[]
const RESULTS = Bool[]
say(s...) = (line = string(s...); println(line); push!(LINES, line); flush(stdout))
check(label, ok) = (push!(RESULTS, ok); say((ok ? "PASS  " : "FAIL  ") * label))
const um = 1e-6
r1(x) = round(x, digits = 1)
r2(x) = round(x, digits = 2)
avg(v) = sum(v) / length(v)
sd(v) = (m = avg(v); sqrt(sum((v .- m) .^ 2) / max(length(v) - 1, 1)))
favg(v) = (u = filter(isfinite, v); isempty(u) ? NaN : avg(u))
# agreement of a fast rule with the blood-borne model, as in aps_flowo2.jl (cluster bootstrap over draws for the bias)
function agreement(fast, full, draw; seed = 1)
    d = fast .- full
    ds = describe(d)
    ids = sort(unique(draw))
    per_draw = [avg(d[draw .== k]) for k in ids]
    ci = length(ids) >= 2 && ds.sd > 0 ? bootstrap_ci(per_draw; seed = seed) : (ds.mean, ds.mean)
    (bias = ds.mean, ci = ci, lo = ds.mean - 1.96 * ds.sd, hi = ds.mean + 1.96 * ds.sd, within5 = 100 * count(x -> abs(x) <= 5, d) / length(d), n = length(d), draws = length(ids))
end
quick = "quick" in ARGS
suffix = quick ? "_quick" : ""

say("HemoOS, APS part E (continued): the oxygen budget behind part E, and the slab the slice stands for")
println("(running on ", Threads.nthreads(), " threads)")
say("")

const HUMAN = BloodO2(hct = 0.45, C0 = 20.7, P50 = 26.8, n = 2.7, alpha = 1.37e-3)
const PDEF = OxygenTissue()
const P_IN = 60.0

# ---------------------------------------------------------------------------------------
# the networks, rule and tissue of part D (as in scripts/aps_flowo2.jl)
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
nnet = quick ? 2 : 64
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
const nearest = let xs = xcenters(sl), ys = ycenters(sl)
    near = zeros(Int, sl.nx, sl.ny)
    for j in 1:sl.ny, i in 1:sl.nx
        best = Inf
        for e in 1:ns
            d2 = (xs[i] - disc[e][1])^2 + (ys[j] - disc[e][2])^2
            d2 < best && (best = d2; near[i, j] = e)
        end
    end
    near
end
scored = BitMatrix([inner[nearest[i, j]] for i in 1:sl.nx, j in 1:sl.ny])
vessels(perf) = [MicroVessel(x = disc[e][1], y = disc[e][2], radius = 10um, open = perf[e]) for e in 1:ns]
anoxic_share(p, P, tissue) = (t = tissue .& scored; 100 * count(t .& (P .< p.P_necrosis)) / count(t))
const FLOW1 = (upstream_share = 1.0, order = :one_by_one)
cascade(d, L, drive) = drive == :flow1 ? clot_cascade(nets[d], threshold; L = L * um, dp = dps[d], FLOW1...) :
                                         clot_cascade(nets[d], threshold; L = L * um, dp = dps[d])
conds = [(0.0, :open), (100.0, :pressure), (150.0, :flow1)]
function case(d, L, dr)
    dr == :open && return (perf = trues(ns), drop = dps[d])
    c = cascade(d, L, dr)
    (perf = .!c.blocked, drop = isfinite(c.drop) ? c.drop : dps[d])
end
drive_name(dr) = dr == :open ? "every segment open" : dr == :flow1 ? "after the cascade at fixed flow (TF 150 um)" : "after the cascade at fixed pressure (TF 100 um)"

# part E's answers, case by case
const PARTE = let f = joinpath(OUT, "aps_flowo2$(suffix).csv")
    quick && !isfile(f) && (f = joinpath(OUT, "aps_flowo2.csv"))      # its first draws are the quick run's
    isfile(f) || error("results/aps_flowo2$(suffix).csv is missing: run scripts/aps_flowo2.jl", quick ? " quick" : "", " first")
    hdr = split(readline(f), ",")
    col(n) = findfirst(==(n), hdr)
    dct = Dict{Tuple{Int,String},NamedTuple}()
    for l in readlines(f)[2:end]
        r = split(l, ",")
        r[col("set")] == "default" || continue
        dct[(parse(Int, r[col("draw")]), String(r[col("drive")]))] =
            (flow = parse(Float64, r[col("anoxic_flow_pct")]), fixed = parse(Float64, r[col("anoxic_fixed_pct")]),
             wall_mean = parse(Float64, r[col("wall_mean_mmHg")]), dist = parse(Float64, r[col("distance_rule_pct")]))
    end
    dct
end

# ---------------------------------------------------------------------------------------
say("Part 1. The geometry the disc construct implies (each segment's disc stands for the segment's whole length, 150 um)")
g_open = HemoOS._wall_setup(sl, vessels(trues(ns)), nothing)
area_seg = [count(g_open.tissue .& (nearest .== e)) * sl.h^2 for e in 1:ns]
A_in = avg(area_seg[inner])
tissue_area = count(g_open.tissue) * sl.h^2
say("  tissue nearest an inner segment's disc: ", round(Int, A_in / um^2), " um^2, so each inner segment feeds ", r2(A_in * SIDE4 * 1e12), " nL of tissue (",
    r1(A_in * SIDE4 / um^3 / 1e3), " thousand um^3)")
say("  vessel length per volume of tissue ", r1(1 / A_in / 1e6), " mm/mm^3; vascular volume fraction ", r2(100 * pi * (10um)^2 / (A_in + pi * (10um)^2)),
    "%; Krogh-equivalent tissue radius ", r1(sqrt((A_in + pi * (10um)^2) / pi) / um), " um")
inl = [e for e in 1:ns if net0.from[e] in net0.inlets]
say("  the slice: ", r1(Lx / um), " by ", r1(Ly / um), " um with margins of 160 um; the inlet stems feed ", r2(avg(area_seg[inl]) / A_in), " times an inner segment's tissue")
say("")

# ---------------------------------------------------------------------------------------
say("Part 2. The oxygen budget of every case of part E (default values: 7.0 mmHg/s; human blood, haematocrit 0.45, entering at ", P_IN, " mmHg, ",
    r2(o2_content(HUMAN, P_IN)), " mol/m^3)")
say("  perfusion = total blood flow / tissue of the slab (the slice's tissue times 150 um); delivery / use = the oxygen the blood brings / what the tissue would use at its full rate")
function rank(v)                           # ranks, ties sharing their mean rank
    p = sortperm(v); r = zeros(length(v)); i = 1
    while i <= length(v)
        j = i
        while j < length(v) && v[p[j + 1]] == v[p[i]]
            j += 1
        end
        r[p[i:j]] .= (i + j) / 2; i = j + 1
    end
    r
end
spearman(a, b) = (ra = rank(a); rb = rank(b); ma = avg(ra); mb = avg(rb); sum((ra .- ma) .* (rb .- mb)) / sqrt(sum((ra .- ma) .^ 2) * sum((rb .- mb) .^ 2)))
budget = Vector{Any}(undef, nnet * length(conds))
Threads.@threads for q in eachindex(budget)
    d = (q - 1) ÷ length(conds) + 1; L, dr = conds[(q - 1) % length(conds) + 1]
    c = case(d, L, dr)
    fl = network_flow(nets[d]; open = c.perf, dp = c.drop)
    g = HemoOS._wall_setup(sl, vessels(c.perf), nothing)
    V = count(g.tissue) * sl.h^2 * SIDE4
    Q = fl.total
    budget[q] = (draw = d, drive = dr, Q = Q, perfusion = Q / V * 60 * 100, ratio = Q * o2_content(HUMAN, P_IN) / (PDEF.M0 * V))
end
for (L, dr) in conds
    rs = [b for b in budget if b.drive == dr]
    fl = [PARTE[(b.draw, string(dr))].flow for b in rs]
    say("  ", drive_name(dr), ": total blood flow ", r1(avg([b.Q for b in rs]) * 1e12 * 60), " nL/min; perfusion ", r2(avg([b.perfusion for b in rs])), " +/- ",
        r2(sd([b.perfusion for b in rs])), " mL/100 mL/min (", r2(minimum(b.perfusion for b in rs)), " to ", r2(maximum(b.perfusion for b in rs)), "); delivery / use ",
        r2(avg([b.ratio for b in rs])), " (", r2(minimum(b.ratio for b in rs)), " to ", r2(maximum(b.ratio for b in rs)), "); anoxic share of part E against delivery / use: Spearman ",
        r2(spearman([b.ratio for b in rs], fl)))
end
say("  (for comparison: blood flow measured by PET in the viable part of 8 untreated malignant gliomas 36.3 +/- 13.0 mL/100 mL/min, Sasajima 1989, PMID 2594150)")
say("")

# ---------------------------------------------------------------------------------------
nsens = min(16, nnet)
say("Part 3. The slab the slice stands for: each segment feeding 100, 150 (part E) or 200 um of tissue depth (the first ", nsens, " draws; the fixed walls do not depend on it)")
depths = [100.0, 200.0]
jobs3 = [(d, L, dr, z) for d in 1:nsens for (L, dr) in conds for z in depths]
res3 = Vector{Any}(undef, length(jobs3))
t0 = time()
Threads.@threads for q in eachindex(jobs3)
    d, L, dr, z = jobs3[q]
    c = case(d, L, dr)
    fl = network_flow(nets[d]; open = c.perf, dp = c.drop)
    r = flow_oxygen(PDEF, HUMAN, sl, vessels(c.perf), nets[d], fl.flow, fl.pressure; P_in = P_IN, seg_length = fill(z * um, ns))
    w = r.Pwall[inner .& c.perf]
    res3[q] = (draw = d, drive = dr, depth = z, flow = anoxic_share(PDEF, r.P, r.tissue), wall_mean = isempty(w) ? NaN : avg(w), converged = r.converged, mismatch = r.mismatch)
end
say("  (", length(jobs3), " cases in ", round(Int, time() - t0), " s)")
for (L, dr) in conds
    main = [PARTE[(d, string(dr))].flow for d in 1:nsens]
    fx = [PARTE[(d, string(dr))].fixed for d in 1:nsens]
    parts = String[]
    for z in [100.0, 150.0, 200.0]
        v = z == 150.0 ? main : [only([r for r in res3 if r.draw == d && r.drive == dr && r.depth == z]).flow for d in 1:nsens]
        push!(parts, string(round(Int, z), " um ", r1(avg(v)), " +/- ", r1(sd(v)), "%"))
    end
    say("  ", drive_name(dr), ": anoxic with blood-borne oxygen ", join(parts, "; "), " (fixed walls at 60 mmHg ", r1(avg(fx)), "%)")
end
say("")

# ---------------------------------------------------------------------------------------
say("Part 4. The level against the fall: fixed walls at each case's mean inner wall pressure with blood-borne oxygen (the first ", nsens, " draws)")
jobs4 = [(d, L, dr) for d in 1:nsens for (L, dr) in conds]
res4 = Vector{Any}(undef, length(jobs4))
t0 = time()
Threads.@threads for q in eachindex(jobs4)
    d, L, dr = jobs4[q]
    e = PARTE[(d, string(dr))]
    if !isfinite(e.wall_mean)                  # no inner segment perfused: every scored cell is anoxic with any wall pressure
        res4[q] = (draw = d, drive = dr, level = 100.0, flow = e.flow, fixed = e.fixed, wall_mean = NaN); continue
    end
    c = case(d, L, dr)
    f = oxygen_field(OxygenTissue(P_blood = e.wall_mean), sl, vessels(c.perf); tol = 1e-6)
    res4[q] = (draw = d, drive = dr, level = anoxic_share(PDEF, f.P, f.tissue), flow = e.flow, fixed = e.fixed, wall_mean = e.wall_mean)
end
say("  (", length(jobs4), " cases in ", round(Int, time() - t0), " s)")
for (L, dr) in conds
    rs = [r for r in res4 if r.drive == dr]
    lv = [r.level for r in rs]; fl = [r.flow for r in rs]; fx = [r.fixed for r in rs]
    excess = avg(fl) - avg(fx)
    pc = paired_comparison(fl, lv; seed = round(Int, 3000 + L))
    say("  ", drive_name(dr), ": blood-borne ", r1(avg(fl)), "%; fixed walls at the mean inner wall (", r1(avg(filter(isfinite, [r.wall_mean for r in rs]))), " mmHg on average) ",
        r1(avg(lv)), "%; fixed walls at 60 mmHg ", r1(avg(fx)), "%",
        excess > 0.05 ? string("; the level gives ", round(Int, 100 * (avg(lv) - avg(fx)) / excess), "% of the excess over fixed walls at 60 mmHg") : "",
        "; blood-borne minus fixed at the mean ", r1(pc.mean_diff), " points [", r1(pc.ci[1]), ", ", r1(pc.ci[2]), "], higher in ", pc.higher, ", lower in ", pc.lower, ", equal in ", pc.equal)
end
say("")

# ---------------------------------------------------------------------------------------
const PET = 36.3           # mL/100 mL/min: PET in the viable part of 8 untreated malignant gliomas (Sasajima 1989, PMID 2594150)
say("Part 5. The perfusion: each draw's flows raised until its open network is perfused at ", PET, " mL/100 mL/min (PET in viable glioma), the clots of the cascades kept (", nnet, " draws)")
jobs5 = [(d, L, dr) for d in 1:nnet for (L, dr) in conds]
res5 = Vector{Any}(undef, length(jobs5))
t0 = time()
Threads.@threads for q in eachindex(jobs5)
    d, L, dr = jobs5[q]
    k = PET / only([b for b in budget if b.draw == d && b.drive == :open]).perfusion
    c = case(d, L, dr)
    fl = network_flow(nets[d]; open = c.perf, dp = c.drop)
    r = flow_oxygen(PDEF, HUMAN, sl, vessels(c.perf), nets[d], fl.flow .* k, fl.pressure .* k; P_in = P_IN)
    w = r.Pwall[inner .& c.perf]
    res5[q] = (draw = d, drive = dr, factor = k, flow = anoxic_share(PDEF, r.P, r.tissue), wall_mean = isempty(w) ? NaN : avg(w),
               outflow_share = r.blood.entering > 0 ? r.blood.leaving / r.blood.entering : NaN, converged = r.converged, mismatch = r.mismatch)
end
say("  (", length(jobs5), " cases in ", round(Int, time() - t0), " s; flows raised ", r1(minimum(r.factor for r in res5)), " to ", r1(maximum(r.factor for r in res5)), " times)")
for (L, dr) in conds
    rs = [r for r in res5 if r.drive == dr]
    fl = [r.flow for r in rs]
    fx = [PARTE[(r.draw, string(dr))].fixed for r in rs]
    main = [PARTE[(r.draw, string(dr))].flow for r in rs]
    pm = paired_comparison(main, fx; seed = round(Int, 4000 + L))
    pg = paired_comparison(fl, fx; seed = round(Int, 5000 + L))
    say("  ", drive_name(dr), ": anoxic with blood-borne oxygen ", r1(avg(fl)), " +/- ", r1(sd(fl)), "% at glioma's flow, against ", r1(avg(main)), "% at the networks' own; fixed walls at 60 mmHg ",
        r1(avg(fx)), "%; blood-borne minus fixed walls ", r1(pg.mean_diff), " points [", r1(pg.ci[1]), ", ", r1(pg.ci[2]), "] at glioma's flow (higher in ", pg.higher, ", lower in ", pg.lower,
        ", equal in ", pg.equal, "), ", r1(pm.mean_diff), " [", r1(pm.ci[1]), ", ", r1(pm.ci[2]), "] at the networks' own; mean inner wall ", r1(favg([r.wall_mean for r in rs])),
        " mmHg; the blood leaves with ", r1(100 * favg([r.outflow_share for r in rs])), "% of its oxygen")
end
let after = [r for r in res5 if r.drive != :open]
    drw = [r.draw for r in after]
    dist = [PARTE[(r.draw, string(r.drive))].dist for r in after]
    ag = agreement(dist, [r.flow for r in after], drw; seed = 53)
    am = agreement(dist, [PARTE[(r.draw, string(r.drive))].flow for r in after], drw; seed = 53)
    say("  the distance rule (part D's maps, its reach set for walls at 60 mmHg) against blood-borne oxygen after the cascade: bias ", r2(ag.bias), " points [",
        r2(ag.ci[1]), ", ", r2(ag.ci[2]), "] at glioma's flow (limits ", r2(ag.lo), " to ", r2(ag.hi), "; higher in ", count(>(0), dist .- [r.flow for r in after]), " of ", ag.n,
        "), against ", r2(am.bias), " [", r2(am.ci[1]), ", ", r2(am.ci[2]), "] at the networks' own (part E)")
end
say("")

open(joinpath(OUT, "aps_flowo2_budget$(suffix).csv"), "w") do io
    println(io, "part,draw,drive,depth_um,total_flow_nL_min,perfusion_mL_100mL_min,delivery_over_use,anoxic_flow_pct,anoxic_fixed_mean_wall_pct,anoxic_fixed_60_pct,wall_mean_mmHg,converged,mismatch_mmHg")
    for b in budget
        println(io, join(("budget", b.draw, b.drive, 150, b.Q * 1e12 * 60, b.perfusion, b.ratio, PARTE[(b.draw, string(b.drive))].flow, "", PARTE[(b.draw, string(b.drive))].fixed,
                          PARTE[(b.draw, string(b.drive))].wall_mean, "", ""), ","))
    end
    for r in res3
        println(io, join(("depth", r.draw, r.drive, r.depth, "", "", "", r.flow, "", PARTE[(r.draw, string(r.drive))].fixed, r.wall_mean, r.converged, r.mismatch), ","))
    end
    for r in res4
        println(io, join(("level", r.draw, r.drive, 150, "", "", "", r.flow, r.level, r.fixed, r.wall_mean, "", ""), ","))
    end
    for r in res5
        b = only([x for x in budget if x.draw == r.draw && x.drive == r.drive])
        println(io, join(("perfusion", r.draw, r.drive, 150, b.Q * r.factor * 1e12 * 60, b.perfusion * r.factor, b.ratio * r.factor, r.flow, "", PARTE[(r.draw, string(r.drive))].fixed,
                          r.wall_mean, r.converged, r.mismatch), ","))
    end
end

say("Checks")
check("every coupled solution of parts 3 and 5 converged, every wall within 0.05 mmHg of what its blood gives it",
      all(r.converged for r in res3) && maximum(r.mismatch for r in res3) < 0.05 && all(r.converged for r in res5) && maximum(r.mismatch for r in res5) < 0.05)
check("at fixed flow the total blood flow after the cascade is that of the open network (to 1e-6), where any way is left",
      all(abs(b.Q / only([x for x in budget if x.draw == b.draw && x.drive == :open]).Q - 1) < 1e-6 for b in budget if b.drive == :flow1 && b.Q > 0))
say("")
say(count(RESULTS), " of ", length(RESULTS), " checks passed")
open(joinpath(OUT, "aps_flowo2_budget$(suffix).txt"), "w") do io
    foreach(l -> println(io, l), LINES)
end
all(RESULTS) || exit(1)
