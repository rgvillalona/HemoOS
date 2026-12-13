# APS 2027, part B: does the clot cascade depend on the plane? Networks in three dimensions.
#
#   julia --project=. -t auto scripts/aps_net3d.jl          (about 5-10 minutes on 4 cores)
#   julia --project=. -t auto scripts/aps_net3d.jl quick    (50 draws and fewer TF lengths)
#
# Step 7 and part A use a honeycomb in a plane. A honeycomb loses its last way through when about a
# third of its segments are out at random, and that is a property of the plane. Here the same rule
# and the same cascade run on networks of nearly the same size (592-612 segments):
#
#   2-D, degree 3     a honeycomb, periodic across the flow (chain_lattice_network with turn = false)
#   3-D, degree 3     three segments at every junction, joined in three dimensions (turn = true)
#   3-D, degree 4     the diamond lattice
#
# with the widths drawn as in part A (log-normal, CV 0.3) and, for the diamond, also with widths that
# vary more, so that its wall shear rates vary as much as those of the honeycomb (in a network with
# more ways round, the same spread of widths gives a smaller spread of shear rates). The mean wall
# shear rate of the scored segments is 77 1/s in every case. 200 draws per network.
#
# The random cuts are also run on diamonds of 612 to 23,200 segments, against the bond-percolation
# point of an endless diamond lattice (0.388, so 61.2% of the bonds cut; recalled, not re-read), as a
# check that the lattice is built right.
#
# Writes results/aps_net3d.txt and results/aps_net3d.csv.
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
const ND = quick ? 50 : 200
const TF = quick ? [100.0, 150.0, 250.0] : [75.0, 100.0, 125.0, 150.0, 200.0, 250.0, 350.0]
const SIDE = 200um
const STEM = 20um
const MEAN_SHEAR = 77.0
const SEED = 20261116

say("HemoOS, APS part B: the clot cascade in networks of two and three dimensions (", ND, " draws per network)")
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

mutable struct Lcg; state::UInt64; end
function uniform!(g::Lcg)
    g.state = g.state * 0x5851f42d4c957f2d + 0x14057b7ef767814f
    ((g.state >> 11) + 0.5) / 9007199254740992.0
end
normal!(g::Lcg) = sqrt(-2 * log(uniform!(g))) * cos(2pi * uniform!(g))
function width_draws(net0, cv, n; seed = SEED)
    sigma = sqrt(log(1 + cv^2)); mu = -sigma^2 / 2
    g = Lcg(UInt64(seed))
    for _ in 1:20
        uniform!(g)
    end
    [with_diameters(net0, net0.diam .* [exp(mu + sigma * normal!(g)) for _ in 1:nsegments(net0)]) for _ in 1:n]
end
cv_of(v) = sqrt(sum((v .- avg(v)) .^ 2) / (length(v) - 1)) / avg(v)
function case(name, net0, inner, cv)
    nets = width_draws(net0, cv, ND)
    dps = [pressure_for_mean_shear(x, MEAN_SHEAR; among = inner) for x in nets]
    shear_cv = avg([cv_of(network_flow(nets[p]; dp = dps[p]).shear[inner]) for p in 1:ND])
    imbalance = maximum(network_flow(nets[p]; dp = dps[p]).imbalance for p in 1:ND)
    (name = name, net0 = net0, inner = inner, ninner = count(inner), nets = nets, dps = dps, cv = cv, shear_cv = shear_cv, imbalance = imbalance)
end
const MODES = [(:alone, (redistribute = false,)), (:pressure, (upstream_share = 0.0,)), (:flow1, (upstream_share = 1.0, order = :one_by_one))]
const MODE_NAMES = Dict(:alone => "vessels alone", :pressure => "fixed pressure, together", :flow1 => "fixed flow, one by one")
function run_case(C, L)
    out = Dict{Symbol,Vector{Tuple{Float64,Bool}}}()
    for (m, kw) in MODES
        res = Vector{Tuple{Float64,Bool}}(undef, ND)
        Threads.@threads for p in 1:ND
            c = clot_cascade(C.nets[p], threshold; L = L * um, dp = C.dps[p], kw...)
            res[p] = (100 * count(c.blocked[C.inner]) / C.ninner, c.connected)
        end
        out[m] = res
    end
    out
end

# --- the networks
hc = honeycomb_network(8, 14; side = SIDE, diameter = STEM)
hc_inner = let n0 = hc.net, ns = nsegments(n0), ep = 1e-6 * SIDE
    mx = [(n0.x[n0.from[e]] + n0.x[n0.to[e]]) / 2 for e in 1:ns]; my = [(n0.y[n0.from[e]] + n0.y[n0.to[e]]) / 2 for e in 1:ns]
    BitVector([minimum(n0.x) + 2SIDE + ep < mx[e] < maximum(n0.x) - 2SIDE - ep && minimum(n0.y) + 1.5SIDE + ep < my[e] < maximum(n0.y) - 1.5SIDE - ep for e in 1:ns])
end
flat = chain_lattice_network(12, 32, 1; side = SIDE, diameter = STEM, turn = false)
cube = chain_lattice_network(12, 8, 8; side = SIDE, diameter = STEM, turn = true)
dia = diamond_network(3, 3, 17; side = SIDE, diameter = STEM)

# the widths that give the diamond the shear spread of the 2-D honeycomb: scanned on the first 50 draws
target = case("probe", flat.net, flat.inner, 0.3).shear_cv
dia_cv = let best = 0.3, gap = Inf
    for cv in 0.30:0.02:0.56
        nets = width_draws(dia.net, cv, 50)
        dps = [pressure_for_mean_shear(x, MEAN_SHEAR; among = dia.inner) for x in nets]
        s = avg([cv_of(network_flow(nets[p]; dp = dps[p]).shear[dia.inner]) for p in 1:50])
        abs(s - target) < gap && (gap = abs(s - target); best = cv)
    end
    best
end

cases = [case("2-D honeycomb of step 7 (sides open)", hc.net, hc_inner, 0.3),
         case("2-D, degree 3: honeycomb periodic across", flat.net, flat.inner, 0.3),
         case("3-D, degree 3", cube.net, cube.inner, 0.3),
         case("3-D, degree 4: diamond", dia.net, dia.inner, 0.3),
         case("3-D, degree 4: diamond, matched shear spread", dia.net, dia.inner, dia_cv)]

say("the networks (widths log-normal; mean wall shear rate of the scored segments ", MEAN_SHEAR, " 1/s):")
say("    network                                          segments  scored  width CV  shear CV  random cut takes the way through at, % (200 orders)")
let g = Lcg(UInt64(20261130))
    for _ in 1:20
        uniform!(g)
    end
    u() = uniform!(g)
    for C in cases
        cuts = [random_cut_share(C.net0, u) for _ in 1:200]
        d = describe(cuts)
        say("    ", rpad(C.name, 48), " ", rpad(nsegments(C.net0), 9), " ", rpad(C.ninner, 7), " ", rpad(r2(C.cv), 9), " ", rpad(r2(C.shear_cv), 9), " ", r1(d.mean), " +/- ", r1(d.sd))
    end
end
let g = Lcg(UInt64(20261131))
    for _ in 1:20
        uniform!(g)
    end
    u() = uniform!(g)
    norders = quick ? 200 : 1000
    say("  random cuts on diamonds of growing size (", norders, " orders each; the bond-percolation point of an endless diamond lattice is 61.2% cut, recalled):")
    shares = Float64[]
    for (a, b, l) in (quick ? [(3, 3, 17), (6, 6, 34)] : [(3, 3, 17), (4, 4, 24), (6, 6, 34), (8, 8, 46), (10, 10, 58)])
        D = diamond_network(a, b, l; side = SIDE, diameter = STEM)
        cuts = [random_cut_share(D.net, u) for _ in 1:norders]
        d = describe(cuts)
        push!(shares, d.mean)
        say("    ", lpad(nsegments(D.net), 6), " segments: ", r1(d.mean), " +/- ", r1(d.sd), " (standard error ", r2(d.sem), ")")
    end
    say("  the design's criterion (within 2 points of the bond-percolation point at the largest size): ", abs(shares[end] - 61.2) <= 2 ? "met" : "not met",
        " (", r1(shares[end]), "% against 61.2%; these finite blocks, fed on one face and drained on the other, lose their way through sooner, by less as they grow)")
end
check("in every draw of every network what flows into every inner node flows out of it (to 9 digits)", all(C.imbalance < 1e-9 for C in cases))
check("the widths found for the diamond give a shear spread within 0.03 of the periodic honeycomb's", abs(cases[5].shear_cv - target) < 0.03)
say("")

say("Segments lost in the end, % of the scored segments: mean +/- SD [95% bootstrap CI of the mean]; (draws that keep a way through, %)")
results = Dict{Tuple{Int,Float64},Dict{Symbol,Vector{Tuple{Float64,Bool}}}}()
for (k, C) in enumerate(cases), L in TF
    results[(k, L)] = run_case(C, L)
end
for (k, C) in enumerate(cases)
    say("  ", C.name, " (width CV ", r2(C.cv), "):")
    for L in TF
        parts = String[]
        for (m, _) in MODES
            v = [r[1] for r in results[(k, L)][m]]
            d = describe(v)
            ci = d.sd > 0 ? bootstrap_ci(v; seed = round(Int, L) + k) : (d.mean, d.mean)
            way = 100 * count(r -> r[2], results[(k, L)][m]) / ND
            push!(parts, string(MODE_NAMES[m], " ", r1(d.mean), " +/- ", r1(d.sd), " [", r1(ci[1]), ", ", r1(ci[2]), "] (", r1(way), ")"))
        end
        say("    TF ", rpad(round(Int, L), 4), " um: ", join(parts, "; "))
    end
end
say("")
say("Network minus vessels alone, fixed pressure, together, on the same draws: mean difference [95% CI], and the ratio of the means")
for (k, C) in enumerate(cases)
    parts = String[]
    for L in TF
        a = [r[1] for r in results[(k, L)][:alone]]; p = [r[1] for r in results[(k, L)][:pressure]]
        pc = paired_comparison(p, a; seed = round(Int, L) + 10k)
        push!(parts, string(round(Int, L), " um: ", r1(pc.mean_diff), " [", r1(pc.ci[1]), ", ", r1(pc.ci[2]), "], x", r2(avg(p) / max(avg(a), 1e-9))))
    end
    say("  ", rpad(C.name, 48), join(parts, "; "))
end
let a = [r[1] for r in results[(1, 100.0)][:alone]], p = [r[1] for r in results[(1, 100.0)][:pressure]]
    if !quick
        check("the step 7 honeycomb here gives part A's first set of 200 draws at 100 um of TF (12.2% alone, 44.2% network)", r1(avg(a)) == 12.2 && r1(avg(p)) == 44.2)
    end
end
say("")

open(joinpath(OUT, "aps_net3d$(suffix).csv"), "w") do io
    println(io, "network,width_cv,tf_length_um,mode,draw,blocked_pct,way_through")
    for (k, C) in enumerate(cases), L in TF, (m, _) in MODES, p in 1:ND
        r = results[(k, L)][m][p]
        println(io, "\"", C.name, "\",", C.cv, ",", round(Int, L), ",", m, ",", p, ",", r[1], ",", r[2] ? 1 : 0)
    end
end
say(count(RESULTS), " of ", length(RESULTS), " checks passed")
open(io -> foreach(l -> println(io, l), LINES), joinpath(OUT, "aps_net3d$(suffix).txt"), "w")
exit(all(RESULTS) ? 0 : 1)
