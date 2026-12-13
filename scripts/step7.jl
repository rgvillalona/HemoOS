# Research step 7: a network of vessels, in which the blood finds other ways when a vessel clots.
#
#   julia --project=. -t auto scripts/step7.jl        (about 20 minutes on 4 cores; "-t auto" uses every processor core)
#   julia --project=. -t auto scripts/step7.jl quick  (parts 1 to 5, without the oxygen maps; a few minutes the first time, seconds once the rule is saved)
#   julia --project=. -t auto scripts/step7.jl rule   (only checks the rule of Step 2 for other vessel widths; about 8 minutes)
#
# In steps 3 to 6 every vessel has a wall shear rate of its own, drawn once, and keeps it whatever
# its neighbours do. Here the vessels are the segments of a honeycomb network (src/vesselnet.jl).
# Blood is driven through it from one side to the other, every segment carries what Poiseuille's
# law gives it, and the wall shear rate of a segment follows from its flow. When a segment clots
# its flow stops, the blood finds other ways, some segments gain flow and some lose it, and the
# rule of Step 2 is asked again until no segment clots.
#
# The question: is the share of vessels that clot still the share whose shear rate is below the
# threshold, as steps 3 to 6 and the abstract assume?
#
# Part 1 checks the flow solver. Part 2 gives the rule of Step 2 for vessels of other widths.
# Part 3 looks at the network before any clot. Part 4 is the main table: clots against the
# length of wall that exposes tissue factor (TF), for vessels that do not know of each other and
# for a network, with three ways of driving the flow. Part 5 changes one thing at a time.
# Part 6 lays the network on the tissue of step 3 and asks how much of it loses its oxygen.
# Part 7 adds the way back of step 6 (low oxygen raises TF). Part 8 draws one case.
#
# Writes results/step7.txt, step7_rule.csv, step7_clots.csv, step7_oxygen.csv and figures/step7_*.svg.
using HemoOS

const OUT = joinpath(@__DIR__, "..", "results")
const FIG = joinpath(@__DIR__, "..", "figures")
mkpath(OUT); mkpath(FIG)
const LINES = String[]
const RESULTS = Bool[]
say(s...) = (line = string(s...); println(line); push!(LINES, line); flush(stdout))
check(label, ok) = (push!(RESULTS, ok); say((ok ? "PASS  " : "FAIL  ") * label))
const um = 1e-6
r1(x) = round(x, digits = 1)
r2(x) = round(x, digits = 2)
r3(x) = round(x, digits = 3)
avg(v) = sum(v) / length(v)
spread(v) = sqrt(sum((v .- avg(v)) .^ 2) / (length(v) - 1)) / avg(v)          # coefficient of variation
quick = "quick" in ARGS
rule_only = "rule" in ARGS
suffix = quick ? "_quick" : rule_only ? "_rule" : ""

clot = SurfaceClotting()
tissue = OxygenTissue()
const COLUMNS = 8
const ROWS = 14
const SIDE = 200um
const STEM = 20um
const CV_WIDTH = 0.3
const MEAN_SHEAR = 77.0
const NDRAWS = 16
const GRID = 4um
const L_ABSTRACT = 350um

say("HemoOS Step 7: a network of vessels in which the blood finds other ways when a vessel clots (model: src/vesselnet.jl)")
println("(running on ", Threads.nthreads(), Threads.nthreads() == 1 ? " thread; start Julia with -t auto to use every processor core)" : " threads)")
say("")

# --- the rule of Step 2: for a 20 um vessel at six TF lengths, and for six widths at 350 um of TF
threshold_of(L_um, w_um; dy = 1e-6) = switch_shear(clot, L_um * um; lo = 2.0, hi = 2000.0, tol = 0.002, H = w_um * um, dy = dy).gamma_crit
rule_lengths = [25, 50, 100, 200, 400, 800]
rule_widths = [8, 10, 14, 20, 28, 40]
rule_jobs = vcat([(L, 20) for L in rule_lengths], [(350, w) for w in rule_widths])
rule_thr = zeros(length(rule_jobs))
rule_file = joinpath(OUT, "step7_rule.csv")
saved = isfile(rule_file) ? [split(l, ",") for l in readlines(rule_file)[2:end] if !isempty(strip(l))] : Vector{SubString{String}}[]
if length(saved) == length(rule_jobs) && all((parse(Int, saved[k][1]), parse(Int, saved[k][2])) == rule_jobs[k] for k in eachindex(rule_jobs))
    println("(the rule of Step 2 is read from results/step7_rule.csv, where an earlier run saved it; delete that file to compute it again)")
    rule_thr .= [parse(Float64, r[3]) for r in saved]
else
    println("(computing the rule of Step 2 for ", length(rule_jobs), " cases: a few minutes)")
    Threads.@threads for k in eachindex(rule_jobs)
        rule_thr[k] = threshold_of(rule_jobs[k]...)
    end
end
at(L, w) = rule_thr[findfirst(==((L, w)), rule_jobs)]
rule20 = rule_from_table(rule_lengths .* um, [at(L, 20) for L in rule_lengths])
factors = [at(350, w) / at(350, 20) for w in rule_widths]
threshold = rule_with_width(rule20, rule_widths .* um, factors)
no_width = (L, d) -> rule20(L)
open(rule_file, "w") do io
    println(io, "tf_length_um,width_um,threshold_per_s")
    foreach(k -> println(io, rule_jobs[k][1], ",", rule_jobs[k][2], ",", rule_thr[k]), eachindex(rule_jobs))
end

if rule_only
    say("the rule of Step 2 for other vessel widths: is the factor for the width the same at every TF length, and does the grid matter?")
    extra = [(150, 10), (150, 20), (150, 40), (700, 10), (700, 20), (700, 40)]
    ex = zeros(length(extra)); fine10 = Ref(0.0); coarse40 = Ref(0.0)
    Threads.@threads for k in 1:length(extra) + 2
        k <= length(extra) ? (ex[k] = threshold_of(extra[k]...)) : k == length(extra) + 1 ? (fine10[] = threshold_of(350, 10; dy = 0.5e-6)) : (coarse40[] = threshold_of(350, 40; dy = 2e-6))
    end
    ext(L, w) = ex[findfirst(==((L, w)), extra)]
    worst = 0.0
    for w in (10, 40)
        f350 = at(350, w) / at(350, 20); f150 = ext(150, w) / ext(150, 20); f700 = ext(700, w) / ext(700, 20)
        global worst = max(worst, abs(f150 / f350 - 1), abs(f700 / f350 - 1))
        say("  width ", w, " um: threshold as a multiple of the 20 um one: ", r3(f150), " at 150 um of TF, ", r3(f350), " at 350 um, ", r3(f700), " at 700 um")
    end
    say("  rows of cells of 0.5 um instead of 1 um (width 10 um, 350 um of TF): ", r1(fine10[]), " against ", r1(at(350, 10)), " 1/s; rows of 2 um (width 40 um): ", r1(coarse40[]), " against ", r1(at(350, 40)), " 1/s")
    check("the factor for the width changes by less than 2% between 150 and 700 um of TF", worst < 0.02)
    check("halving or doubling the rows of cells moves the threshold by less than 2%", abs(fine10[] / at(350, 10) - 1) < 0.02 && abs(coarse40[] / at(350, 40) - 1) < 0.02)
    say("")
    say(count(RESULTS), " of ", length(RESULTS), " checks passed")
    open(io -> foreach(l -> println(io, l), LINES), joinpath(OUT, "step7$(suffix).txt"), "w")
    exit(all(RESULTS) ? 0 : 1)
end

# --- the widths of the segments: log-normal around their nominal width, the same draws every time
mutable struct Lcg; state::UInt64; end
function uniform!(g::Lcg)
    g.state = g.state * 0x5851f42d4c957f2d + 0x14057b7ef767814f
    ((g.state >> 11) + 0.5) / 9007199254740992.0
end
normal!(g::Lcg) = sqrt(-2 * log(uniform!(g))) * cos(2pi * uniform!(g))
function width_draws(net0, cv; seed = 20261116)
    sigma = sqrt(log(1 + cv^2))
    mu = -sigma^2 / 2
    g = Lcg(UInt64(seed))
    for _ in 1:20
        uniform!(g)
    end
    [with_diameters(net0, net0.diam .* [exp(mu + sigma * normal!(g)) for _ in 1:nsegments(net0)]) for _ in 1:NDRAWS]
end

# --- one honeycomb with its 16 draws of widths; the pressure difference gives the wanted mean shear rate in the inner segments
function honeycomb_case(columns, rows; murray = true, cv = CV_WIDTH, mean_shear = MEAN_SHEAR, side = SIDE, seed = 20261116)
    hc = honeycomb_network(columns, rows; side = side, diameter = STEM, murray = murray)
    net0 = hc.net
    ns = nsegments(net0)
    mx = [(net0.x[net0.from[e]] + net0.x[net0.to[e]]) / 2 for e in 1:ns]
    my = [(net0.y[net0.from[e]] + net0.y[net0.to[e]]) / 2 for e in 1:ns]
    eps = 1e-6 * side                                        # mid points that lie exactly on a limit are left out, whatever the rounding
    inner = BitVector([minimum(net0.x) + 2 * side + eps < mx[e] < maximum(net0.x) - 2 * side - eps &&
                       minimum(net0.y) + 1.5 * side + eps < my[e] < maximum(net0.y) - 1.5 * side - eps for e in 1:ns])
    nets = width_draws(net0, cv; seed = seed)
    dps = [pressure_for_mean_shear(n, mean_shear; among = inner) for n in nets]
    (net0 = net0, stem = hc.stem, ns = ns, inner = inner, ninner = count(inner), nets = nets, dps = dps)
end
const MODES = [(:alone, (redistribute = false,)), (:pressure, (upstream_share = 0.0,)), (:pressure1, (upstream_share = 0.0, order = :one_by_one)),
               (:half, (upstream_share = 0.5,)), (:flow, (upstream_share = 1.0,)), (:flow1, (upstream_share = 1.0, order = :one_by_one))]
# every mode for every draw at one TF length
function clots(C, L; thr = threshold, modes = MODES)
    out = Dict{Symbol,Vector{Any}}()
    for (name, kw) in modes
        res = Vector{Any}(undef, NDRAWS)
        Threads.@threads for p in 1:NDRAWS
            c = clot_cascade(C.nets[p], thr; L = L, dp = C.dps[p], kw...)
            res[p] = (blocked = 100 * count(c.blocked[C.inner]) / C.ninner, first = 100 * count(c.first_blocked[C.inner]) / C.ninner, flow = 100 * c.flow / c.flow_first,
                      rise = c.drop / C.dps[p], connected = c.connected, set = c.blocked, first_set = c.first_blocked, rounds = c.rounds, clot_round = c.clot_round,
                      later = 100 * count(c.blocked[C.inner] .& .!c.first_blocked[C.inner] .& .!c.no_flow[C.inner]) / C.ninner,
                      stagnant = 100 * count(c.no_flow[C.inner]) / C.ninner)
        end
        out[name] = res
    end
    out
end
mean_of(rs, f) = avg([getfield(r, f) for r in rs])

# ---------------------------------------------------------------------------------------
say("Part 1. The flow solver")
let g(d, l) = pi * d^4 / (128 * l)
    xs = [0.0, 100um, 100um, 200um]; ys = [0.0, 100um, -100um, 0.0]
    bridge = VesselNetwork(xs, ys, [1, 1, 2, 3, 2], [2, 3, 4, 4, 3], [20um, 12um, 14um, 20um, 16um]; inlets = [1], outlets = [4])
    f = network_flow(bridge)
    G = [g(bridge.diam[e], bridge.len[e]) for e in 1:5]
    by_hand = [G[1] + G[3] + G[5] -G[5]; -G[5] G[2] + G[4] + G[5]] \ [G[1], G[2]]
    check("a bridge of five unequal segments: the two inner pressures agree with the two equations solved by hand to 12 digits",
          isapprox(f.pressure[2], by_hand[1]; rtol = 1e-12) && isapprox(f.pressure[3], by_hand[2]; rtol = 1e-12))
    one = VesselNetwork([0.0, 250um], [0.0, 0.0], [1], [2], [16um]; inlets = [1], outlets = [2])
    check("one tube: the wall shear rate is d dp / (4 mu l)", isapprox(network_flow(one; dp = 5.0, viscosity = 3e-3).shear[1], 16um * 5.0 / (4 * 3e-3 * 250um); rtol = 1e-12))
    endless = honeycomb_network(COLUMNS, ROWS; side = SIDE, diameter = STEM, wrap = true)
    fe = network_flow(endless.net)
    check("a honeycomb without edges, branches narrower than stems by the cube root of 2: every segment has the same wall shear rate",
          maximum(fe.shear) / minimum(fe.shear) - 1 < 1e-10)
end
base = honeycomb_case(COLUMNS, ROWS)
say("  the network: a honeycomb of ", base.ns, " segments, each ", r1(SIDE / um), " um long (", count(base.stem), " stems ", r1(STEM / um), " um wide, ", base.ns - count(base.stem),
    " branches ", r1(STEM / cbrt(2) / um), " um wide), ", length(base.net0.inlets), " inlets and ", length(base.net0.outlets), " outlets; the ", base.ninner, " inner segments are scored")
let worst = 0.0, balance = 0.0
    for p in 1:NDRAWS
        f = network_flow(base.nets[p]; dp = base.dps[p])
        worst = max(worst, f.imbalance); balance = max(balance, abs(f.total / f.outflow - 1))
    end
    check("in all $(NDRAWS) draws what flows into every inner node flows out of it, and what enters the network leaves it (to 9 digits)", worst < 1e-9 && balance < 1e-9)
end
let small = honeycomb_case(COLUMNS, ROWS; side = SIDE / 2)
    same = all(isapprox(network_flow(base.nets[p]; dp = base.dps[p]).shear, network_flow(small.nets[p]; dp = small.dps[p]).shear; rtol = 1e-9) for p in 1:NDRAWS)
    check("a honeycomb of half the mesh size has the same shear rates: the size matters only for the oxygen", same)
end
let mu = 3e-3, long = (maximum(base.net0.x) - minimum(base.net0.x))
    drop = avg(base.dps) * mu                                  # the pressures were computed for a viscosity of 1 Pa s; they scale with it
    say("  for a mean wall shear rate of ", r1(MEAN_SHEAR), " 1/s and a blood viscosity of 3 mPa s (assumed) the pressure difference across the ", round(Int, long / um), " um of network is ",
        round(Int, drop), " Pa (", r2(drop / 133.322), " mmHg): ", r2(drop / 133.322 / (long / 1e-3)), " mmHg per mm")
end
# segments taken out at random, one after another: when does the last way through go?
function way_through(net, open)
    nn = nnodes(net)
    nbrs = [Int[] for _ in 1:nn]
    for e in 1:nsegments(net)
        open[e] && (push!(nbrs[net.from[e]], net.to[e]); push!(nbrs[net.to[e]], net.from[e]))
    end
    seen = falses(nn); seen[net.inlets] .= true
    stack = copy(net.inlets)
    while !isempty(stack)
        k = pop!(stack)
        for m in nbrs[k]
            seen[m] || (seen[m] = true; push!(stack, m))
        end
    end
    any(seen[net.outlets])
end
function cut_share(net, g)                                     # the share of segments out when the last way through goes
    ns = nsegments(net)
    order = collect(1:ns)
    for i in 1:ns - 1
        j = i + floor(Int, uniform!(g) * (ns - i + 1))
        order[i], order[j] = order[j], order[i]
    end
    lo, hi = 0, ns                                             # a way through with `lo` segments out, none with `hi`
    while hi - lo > 1
        mid = (lo + hi) ÷ 2
        open = trues(ns); open[order[1:mid]] .= false
        way_through(net, open) ? (lo = mid) : (hi = mid)
    end
    100 * hi / ns
end
random_cut = Dict{Int,Vector{Float64}}()
let g = Lcg(UInt64(20261117))
    for _ in 1:20
        uniform!(g)
    end
    say("  segments taken out at random, one after another: the last way through the honeycomb goes when this share of them is out, mean (range of 200 orders):")
    for (columns, rows) in ((COLUMNS, ROWS), (16, 28), (32, 56))
        net = honeycomb_network(columns, rows; side = SIDE, diameter = STEM).net
        shares = [cut_share(net, g) for _ in 1:200]
        random_cut[nsegments(net)] = shares
        say("    ", nsegments(net), " segments: ", r1(avg(shares)), "% (", r1(minimum(shares)), "-", r1(maximum(shares)), ")")
    end
    say("    (for an endless honeycomb the textbook value is 34.7%)")
end
check("a honeycomb is cut through when about a third of its segments are out at random: 30 to 40% on average, at each of the three sizes",
      all(30 < avg(v) < 40 for v in values(random_cut)))
say("")

# ---------------------------------------------------------------------------------------
say("Part 2. The rule of Step 2 and the width of the vessel")
say("  a 20 um vessel: coagulation starts below ", join([string(r1(at(L, 20)), " 1/s at ", L, " um") for L in rule_lengths], ", "), " of TF")
say("  with 350 um of TF: ", join([string(r1(at(350, w)), " 1/s in a vessel ", w, " um wide") for w in rule_widths], ", "))
say("  as a multiple of the 20 um threshold: ", join([string(r3(f), " (", w, " um)") for (w, f) in zip(rule_widths, factors)], ", "))
say("  the rule used here: the 20 um threshold for the TF length (straight lines between the six lengths) times the factor for the width")
check("a narrower vessel clots at a higher shear rate", issorted(factors; rev = true))
say("")

# ---------------------------------------------------------------------------------------
say("Part 3. The network before any clot (mean wall shear rate of the inner segments ", r1(MEAN_SHEAR), " 1/s)")
cv_cases = Dict(cv => (cv == CV_WIDTH ? base : honeycomb_case(COLUMNS, ROWS; cv = cv)) for cv in (0.1, 0.2, 0.3, 0.4))
say("    spread of the widths (CV)   spread of the shear rates (CV), mean (range over ", NDRAWS, " draws)   below the threshold for ", r1(L_ABSTRACT / um), " um of TF, %")
shear_cv = Dict{Float64,Vector{Float64}}()
for cv in (0.1, 0.2, 0.3, 0.4)
    C = cv_cases[cv]
    cvs = Float64[]; below = Float64[]
    for p in 1:NDRAWS
        f = network_flow(C.nets[p]; dp = C.dps[p])
        push!(cvs, spread(f.shear[C.inner]))
        push!(below, 100 * count(e -> C.inner[e] && f.shear[e] < threshold(L_ABSTRACT, C.nets[p].diam[e]), 1:C.ns) / C.ninner)
    end
    shear_cv[cv] = cvs
    say("    ", rpad(cv, 27), " ", rpad(string(r2(avg(cvs)), " (", r2(minimum(cvs)), "-", r2(maximum(cvs)), ")"), 58), " ", r1(avg(below)))
end
check("widths that vary by 30% give shear rates that vary by about 70%, the spread assumed in steps 3 to 6", 0.6 < avg(shear_cv[0.3]) < 0.8)
let widths = reduce(vcat, [n.diam for n in base.nets]), factor_all = Float64[], factor_slow = Float64[]
    for p in 1:NDRAWS
        f = network_flow(base.nets[p]; dp = base.dps[p])
        for e in 1:base.ns
            base.inner[e] || continue
            push!(factor_all, base.nets[p].diam[e] / base.net0.diam[e])
            f.shear[e] < threshold(100um, base.nets[p].diam[e]) && push!(factor_slow, base.nets[p].diam[e] / base.net0.diam[e])
        end
    end
    say("  the widths drawn (30%, all 16 draws) run from ", r1(minimum(widths) / um), " to ", r1(maximum(widths) / um), " um; ", count(<(8um), widths), " of ", length(widths),
        " are below 8 um and ", count(>(40um), widths), " above 40 um, where the rule keeps its end values")
    say("  the slow segments are the wide ones: the inner segments below their threshold for 100 um of TF are ", r2(avg(factor_slow)), " times their nominal width on average (all inner segments: ",
        r2(avg(factor_all)), ")")
end
say("")

# ---------------------------------------------------------------------------------------
say("Part 4. Clots in the network against the length of wall that exposes TF (", NDRAWS, " draws; % of the ", base.ninner, " inner segments, mean)")
tf_lengths = [25.0, 50.0, 75.0, 100.0, 125.0, 150.0, 200.0, 250.0, 350.0]
part4 = Dict(L => clots(base, L * um) for L in tf_lengths)
say("  blocked in the end:")
say("    TF, um   vessels alone*   fixed pressure   (one by one)   half upstream   fixed flow   (one by one)")
for L in tf_lengths
    r = part4[L]
    say("    ", rpad(L, 8), " ", rpad(r1(mean_of(r[:alone], :blocked)), 16), " ", rpad(r1(mean_of(r[:pressure], :blocked)), 16), " ", rpad(r1(mean_of(r[:pressure1], :blocked)), 14), " ",
        rpad(r1(mean_of(r[:half], :blocked)), 15), " ", rpad(r1(mean_of(r[:flow], :blocked)), 12), " ", r1(mean_of(r[:flow1], :blocked)))
end
say("    * vessels that do not know of each other: every segment below its threshold before any clot, as in steps 3 to 6")
say("  the flow that still passes, % of the flow before any clot (in brackets: draws of ", NDRAWS, " in which no way through is left):")
say("    TF, um   vessels alone**   fixed pressure   half upstream   fixed flow")
cut(rs) = count(r -> !r.connected, rs)
for L in tf_lengths
    r = part4[L]
    say("    ", rpad(L, 8), " ", rpad(string(r1(mean_of(r[:alone], :flow)), " (", cut(r[:alone]), ")"), 17), " ", rpad(string(r1(mean_of(r[:pressure], :flow)), " (", cut(r[:pressure]), ")"), 16), " ",
        rpad(string(r1(mean_of(r[:half], :flow)), " (", cut(r[:half]), ")"), 15), " ", string(r1(mean_of(r[:flow], :flow)), " (", cut(r[:flow]), ")"))
end
say("    ** the same clots, with the flow computed through what is left at the pressure difference of the start")
say("  fixed flow, clots one by one: the pressure difference across the network in the end, as a multiple of the start, mean (largest):")
say("    ", join([string(round(Int, L), " um: ", r1(mean_of(part4[L][:flow1], :rise)), " (", r1(maximum(r.rise for r in part4[L][:flow1])), ")") for L in tf_lengths], ", "))
saved_share(L, m) = 100 * avg([count(r.first_set .& .!r.set .& base.inner) / max(count(r.first_set .& base.inner), 1) for r in part4[L][m]])
say("  clots one by one: of the inner segments below their threshold at first, the share that never clots because the flow has changed by the time their turn comes, %:")
say("    fixed pressure: ", join([string(round(Int, L), " um: ", r1(saved_share(L, :pressure1))) for L in tf_lengths], ", "))
say("    fixed flow:     ", join([string(round(Int, L), " um: ", r1(saved_share(L, :flow1))) for L in tf_lengths], ", "))
# where do the clots of the second round lie? next to those of the first, if a clot slows the segments joined to it
function beside_first(net, clot_round)
    at_first = Set{Int}()                                    # the nodes of the segments that clotted in round 0
    for e in 1:nsegments(net)
        clot_round[e] == 0 && (push!(at_first, net.from[e]); push!(at_first, net.to[e]))
    end
    joined(e) = net.from[e] in at_first || net.to[e] in at_first
    second = [e for e in 1:nsegments(net) if clot_round[e] == 1]
    still_open = [e for e in 1:nsegments(net) if clot_round[e] != 0]
    (count(joined, second), length(second), count(joined, still_open), length(still_open))
end
beside = Dict{Float64,Tuple{Float64,Float64}}()
say("  fixed pressure, clots together: of the segments that clot in the second round, the share joined at a node to a clot of the first round")
say("    (in brackets: the same share among all segments still open after the first round):")
for L in (75.0, 100.0, 125.0, 150.0)
    sums = [0, 0, 0, 0]
    for p in 1:NDRAWS
        sums .+= beside_first(base.nets[p], part4[L][:pressure][p].clot_round)
    end
    beside[L] = (100 * sums[1] / max(sums[2], 1), 100 * sums[3] / max(sums[4], 1))
    say("    ", round(Int, L), " um of TF: ", r1(beside[L][1]), "% of ", sums[2], " second-round clots (", r1(beside[L][2]), "%)")
end
check("the clots of the second round lie next to those of the first more often than the open segments do in general", all(v[1] > v[2] for v in values(beside)))
say("  fixed pressure, clots together: how the blocked segments were lost, % of the inner segments (below the threshold at first / fell below it later while blood")
say("    still flowed / carried no blood at all when they were counted):")
say("    ", join([string(round(Int, L), " um: ", r1(mean_of(part4[L][:pressure], :first)), " / ", r1(mean_of(part4[L][:pressure], :later)), " / ", r1(mean_of(part4[L][:pressure], :stagnant))) for L in tf_lengths], "; "))
fewer = count(r.blocked < r.first for L in tf_lengths for m in (:pressure1, :flow1) for r in part4[L][m])
say("  clots one by one: in ", fewer, " of the ", 2 * NDRAWS * length(tf_lengths), " single runs the network ends with fewer inner segments blocked than were below their threshold at first")
check("clots one by one: on average the network still ends with more segments blocked than the count of vessels alone, in every row",
      all(mean_of(part4[L][m], :blocked) > mean_of(part4[L][:alone], :blocked) for L in tf_lengths for m in (:pressure1, :flow1)))
check("on average a fixed flow leaves no more segments blocked than half the pressure drop upstream, and that no more than a fixed pressure difference",
      all(mean_of(part4[L][:flow], :blocked) <= mean_of(part4[L][:half], :blocked) + 1e-9 && mean_of(part4[L][:half], :blocked) <= mean_of(part4[L][:pressure], :blocked) + 1e-9 for L in tf_lengths))
check("a fixed pressure difference: between 50 and 150 um of TF the blocked share goes from under 15% to over 75%, while the share below the threshold at first stays under 25%",
      mean_of(part4[50.0][:pressure], :blocked) < 15 && mean_of(part4[150.0][:pressure], :blocked) > 75 && mean_of(part4[150.0][:alone], :blocked) < 25)
check("with the TF length of the abstract (350 um) and a fixed pressure difference every draw ends with every inner segment blocked",
      all(r.blocked == 100 for r in part4[350.0][:pressure]))
check("vessels alone with 350 um of TF: about half the segments are below their threshold, and in no draw is a way through the network left",
      40 < mean_of(part4[350.0][:alone], :blocked) < 60 && cut(part4[350.0][:alone]) == NDRAWS)
open(joinpath(OUT, "step7_clots$(suffix).csv"), "w") do io
    println(io, "tf_length_um,mode,draw,below_threshold_first_pct,blocked_end_pct,flow_left_pct,pressure_rise,way_through_left,rounds")
    for L in tf_lengths, (m, _) in MODES, p in 1:NDRAWS
        r = part4[L][m][p]
        println(io, L, ",", m, ",", p, ",", r.first, ",", r.blocked, ",", r.flow, ",", r.rise, ",", r.connected, ",", r.rounds)
    end
end
say("")

# ---------------------------------------------------------------------------------------
say("Part 5. One thing changed at a time (fixed pressure difference; % of the inner segments, mean over ", NDRAWS, " draws)")
say("    change                                             below the threshold at first      blocked in the end")
say("                                                       100 um of TF   150 um             100 um   150 um")
function row5(name, C; thr = threshold)
    a = clots(C, 100um; thr = thr, modes = MODES[1:2]); b = clots(C, 150um; thr = thr, modes = MODES[1:2])
    say("    ", rpad(name, 50), " ", rpad(r1(mean_of(a[:alone], :blocked)), 14), " ", rpad(r1(mean_of(b[:alone], :blocked)), 18), " ", rpad(r1(mean_of(a[:pressure], :blocked)), 8), " ",
        r1(mean_of(b[:pressure], :blocked)))
    (first100 = mean_of(a[:alone], :blocked), first150 = mean_of(b[:alone], :blocked), end100 = mean_of(a[:pressure], :blocked), end150 = mean_of(b[:pressure], :blocked))
end
p5 = Dict{String,Any}()
p5["none"] = row5("none", base)
p5["cv02"] = row5("widths vary by 20% instead of 30%", cv_cases[0.2])
p5["cv04"] = row5("widths vary by 40%", cv_cases[0.4])
p5["nowidth"] = row5("the 20 um rule for every width", base; thr = no_width)
p5["nomurray"] = row5("branches as wide as stems", honeycomb_case(COLUMNS, ROWS; murray = false))
p5["shear100"] = row5("mean shear rate 100 1/s instead of 77", honeycomb_case(COLUMNS, ROWS; mean_shear = 100.0))
p5["shear150"] = row5("mean shear rate 150 1/s", honeycomb_case(COLUMNS, ROWS; mean_shear = 150.0))
p5["draws"] = row5("16 other draws of the widths", honeycomb_case(COLUMNS, ROWS; seed = 20261118))
p5["small"] = row5("a smaller honeycomb (6 chains of 10 nodes)", honeycomb_case(6, 10))
p5["large"] = row5("a larger honeycomb (12 chains of 20 nodes)", honeycomb_case(12, 20))
check("faster flow leaves fewer segments blocked, at first and in the end",
      p5["shear150"].first150 < p5["shear100"].first150 < p5["none"].first150 && p5["shear150"].end150 < p5["shear100"].end150 < p5["none"].end150)
let sd(L) = (x = [r.blocked for r in part4[L][:pressure]]; sqrt(sum((x .- avg(x)) .^ 2) / (length(x) - 1)))
    say("  the draws differ: in the first row the blocked share in the end has a standard deviation between draws of ", r1(sd(100.0)), " points (100 um) and ", r1(sd(150.0)),
        " points (150 um), so a mean of ", NDRAWS, " draws is known to about ", r1(sd(100.0) / sqrt(NDRAWS)), " and ", r1(sd(150.0) / sqrt(NDRAWS)), " points")
end
say("")

if !quick
    # -----------------------------------------------------------------------------------
    say("Part 6. The network laid on the tissue of step 3 (in the plane of the slice; grid cells of ", r1(GRID / um), " um)")
    layouts = Vector{Any}(undef, NDRAWS)
    Threads.@threads for p in 1:NDRAWS
        layouts[p] = network_layout(base.nets[p]; h = GRID, margin = SIDE / 2)
    end
    scored = [reduce(vcat, layouts[p].territory[base.inner]) for p in 1:NDRAWS]
    below(P, cells, level) = 100 * count(i -> P[i] < level, cells) / length(cells)
    open_fields = Vector{Matrix{Float64}}(undef, NDRAWS)
    Threads.@threads for p in 1:NDRAWS
        o = network_oxygen(tissue, layouts[p], trues(base.ns))
        o.converged || error("the oxygen field did not settle")
        open_fields[p] = o.P
    end
    lowest = [minimum(open_fields[p][scored[p]]) for p in 1:NDRAWS]
    say("  the slice: ", layouts[1].slice.nx, " by ", layouts[1].slice.ny, " cells; with every segment open the lowest oxygen in the scored tissue is ", r1(minimum(lowest)), " mmHg (lowest of the ", NDRAWS, " draws)")
    check("with every segment open no scored tissue is below the hypoxia level", all(below(open_fields[p], scored[p], tissue.P_hypoxia) == 0 for p in 1:NDRAWS))
    # one vessel far from any other: lying in the slice it supplies like a wall, crossing the slice (steps 3 to 6) like a tube
    let one = VesselNetwork([0.0, 2000um], [0.0, 0.0], [1], [2], [STEM]; inlets = [1], outlets = [2])
        lay1 = network_layout(one; h = GRID, margin = 402um)             # the centre line falls on a row of cell centres
        o1 = network_oxygen(tissue, lay1, [true])
        o1.converged || error("the oxygen field did not settle")
        i = lay1.slice.nx ÷ 2
        beyond = o1.P[i, maximum(findall(lay1.vessel[i, :])) + 1:end]    # from the wall outwards, at mid-length
        wall_reach = (findfirst(<(tissue.P_necrosis), beyond) - 0.5) * GRID
        r, P = radial_profile(tissue; Rc = STEM / 2, Rt = 600um, n = 5900)   # rings of 0.1 um
        tube_reach = r[findfirst(<(tissue.P_necrosis), P)] - STEM / 2
        say("  one vessel ", r1(STEM / um), " um wide, far from any other: lying in the slice, the oxygen falls below ", tissue.P_necrosis, " mmHg ", round(Int, wall_reach / um),
            " um from its wall; crossing the slice, as in steps 3 to 6, ", round(Int, tube_reach / um), " um from it")
        check("a vessel lying in the slice supplies tissue further from its wall than one crossing it", wall_reach > tube_reach + 20um)
    end
    # the same number of clots as the network ends with, scattered at random over all segments
    function scattered(p, L, k)
        g = Lcg(UInt64(977 * p + round(Int, L)))
        for _ in 1:20
            uniform!(g)
        end
        order = collect(1:base.ns)
        for i in 1:k                                               # the first k places of a random order
            j = i + floor(Int, uniform!(g) * (base.ns - i + 1))
            order[i], order[j] = order[j], order[i]
        end
        blocked = falses(base.ns); blocked[order[1:k]] .= true
        blocked
    end
    ox_lengths = [75.0, 100.0, 125.0, 150.0]
    ox_modes = [:alone, :pressure, :scattered, :flow1]
    ox_jobs = [(L, m, p) for L in ox_lengths for m in ox_modes for p in 1:NDRAWS]
    ox_res = Vector{Any}(undef, length(ox_jobs))
    Threads.@threads for q in eachindex(ox_jobs)
        L, m, p = ox_jobs[q]
        blocked = m == :scattered ? scattered(p, L, count(part4[L][:pressure][p].set)) : part4[L][m][p].set
        o = network_oxygen(tissue, layouts[p], .!blocked; P_start = open_fields[p], tol = 1e-5)
        o.converged || error("the oxygen field did not settle")
        ox_res[q] = (blocked = 100 * count(blocked[base.inner]) / base.ninner, anoxic = below(o.P, scored[p], tissue.P_necrosis), hypoxic = below(o.P, scored[p], tissue.P_hypoxia))
    end
    part6 = Dict((L, m, p) => ox_res[q] for (q, (L, m, p)) in enumerate(ox_jobs))
    ox(L, m, f) = avg([getfield(part6[(L, m, p)], f) for p in 1:NDRAWS])
    say("  scored tissue below ", tissue.P_necrosis, " mmHg (in brackets: below ", tissue.P_hypoxia, " mmHg), %, mean over ", NDRAWS, " draws:")
    say("    TF, um   vessels alone    network, fixed pressure   as many clots, scattered***   network, fixed flow, one by one")
    for L in ox_lengths
        say("    ", rpad(L, 8), " ", rpad(string(r1(ox(L, :alone, :anoxic)), " (", r1(ox(L, :alone, :hypoxic)), ")"), 16), " ", rpad(string(r1(ox(L, :pressure, :anoxic)), " (", r1(ox(L, :pressure, :hypoxic)), ")"), 25), " ",
            rpad(string(r1(ox(L, :scattered, :anoxic)), " (", r1(ox(L, :scattered, :hypoxic)), ")"), 29), " ", string(r1(ox(L, :flow1, :anoxic)), " (", r1(ox(L, :flow1, :hypoxic)), ")"))
    end
    say("    *** as many clots as the network with a fixed pressure difference ends with, placed at random over all segments")
    say("    blocked inner segments in these columns at ", join([string(round(Int, L), " um: ", r1(ox(L, :alone, :blocked)), " / ", r1(ox(L, :pressure, :blocked)), " / ", r1(ox(L, :scattered, :blocked)), " / ", r1(ox(L, :flow1, :blocked)), "%") for L in ox_lengths], "; "))
    through = [count(way_through(base.nets[p], .!scattered(p, L, count(part4[L][:pressure][p].set))) for p in 1:NDRAWS) for L in ox_lengths]
    say("    the scattered column compares the pattern only: every open segment supplies oxygen whether blood reaches it or not. A way through is left in ",
        join(through, ", ", " and "), " of the ", NDRAWS, " scattered patterns (", join(round.(Int, ox_lengths), ", ", " and "), " um)")
    # the grid: draws 1 to 4 again with cells of 2 um, at two TF lengths
    let which = 1:4, Ls = (100.0, 125.0)
        lay2 = Vector{Any}(undef, length(which))
        Threads.@threads for p in which
            lay2[p] = network_layout(base.nets[p]; h = GRID / 2, margin = SIDE / 2)
        end
        jobs2 = [(L, p) for L in Ls for p in which]
        fine = zeros(length(jobs2))
        Threads.@threads for q in eachindex(jobs2)
            L, p = jobs2[q]
            o2 = network_oxygen(tissue, lay2[p], .!part4[L][:pressure][p].set; tol = 1e-5)
            o2.converged || error("the oxygen field did not settle")
            fine[q] = below(o2.P, reduce(vcat, lay2[p].territory[base.inner]), tissue.P_necrosis)
        end
        worst = 0.0
        for L in Ls
            a2 = avg([fine[q] for (q, (LL, p)) in enumerate(jobs2) if LL == L]); a4 = avg([part6[(L, :pressure, p)].anoxic for p in which])
            worst = max(worst, abs(a2 - a4))
            say("  grid cells of ", r1(GRID / 2 / um), " um instead of ", r1(GRID / um), " um (draws 1 to 4, ", r1(L), " um of TF, fixed pressure): tissue below ", tissue.P_necrosis, " mmHg ", r1(a2), "% against ", r1(a4), "%")
        end
        check("halving the grid cells moves that share by less than 2 percentage points at both TF lengths", worst < 2)
    end
    open(joinpath(OUT, "step7_oxygen.csv"), "w") do io
        println(io, "tf_length_um,case,draw,blocked_inner_pct,below_0p7_pct,below_7_pct")
        for (L, m, p) in ox_jobs
            r = part6[(L, m, p)]
            println(io, L, ",", m, ",", p, ",", r.blocked, ",", r.anoxic, ",", r.hypoxic)
        end
    end
    say("")

    # -----------------------------------------------------------------------------------
    say("Part 7. The way back of step 6 on the network: low oxygen raises TF (fixed pressure difference, clots together)")
    say("  only the scored tissue counts for the way back: at the ends and sides of the layout the tissue is short of oxygen before any clot")
    let outer_low = [count(e -> !base.inner[e] && any(i -> open_fields[p][i] < tissue.P_hypoxia, layouts[p].territory[e]), 1:base.ns) for p in 1:NDRAWS]
        say("    (with every segment open, ", minimum(outer_low), " to ", maximum(outer_low), " of the ", base.ns - base.ninner, " outer segments have tissue below ", tissue.P_hypoxia, " mmHg in their territory)")
    end
    loop_lengths = [50.0, 75.0]
    loop_gains = [2.0, 4.0]
    loop_reaches = [nothing, 200.0]
    reach_name(reach) = reach === nothing ? "its own territory" : string("the scored tissue within ", round(Int, reach), " um")
    loop_jobs = [(L, reach, g, p) for L in loop_lengths for reach in loop_reaches for g in loop_gains for p in 1:NDRAWS]
    loop_res = Vector{Any}(undef, length(loop_jobs))
    Threads.@threads for q in eachindex(loop_jobs)
        L, reach, g, p = loop_jobs[q]
        inside = falses(layouts[p].slice.nx, layouts[p].slice.ny); inside[scored[p]] .= true
        zones = network_zones(base.nets[p], layouts[p]; reach = reach === nothing ? nothing : reach * um, within = inside)
        r = network_loop(tissue, base.nets[p], layouts[p], threshold; L0 = L * um, dp = base.dps[p], gain = g, zones = zones, P_start = open_fields[p], tol = 1e-5)
        h_first = hypoxic_share(r.P_first, zones, tissue.P_hypoxia)
        working = [e for e in 1:base.ns if !r.cascade_blocked[e] && !isempty(zones[e])]
        loop_res[q] = (blocked = 100 * count(r.blocked[base.inner]) / base.ninner, cascade = 100 * count(r.cascade_blocked[base.inner]) / base.ninner,
                       anoxic = below(r.P, scored[p], tissue.P_necrosis), anoxic_first = below(r.P_first, scored[p], tissue.P_necrosis), rounds = r.rounds,
                       h_mean = isempty(working) ? 0.0 : 100 * avg(h_first[working]), h_max = isempty(working) ? 0.0 : 100 * maximum(h_first[working]))
    end
    part7 = Dict((L, reach, g, p) => loop_res[q] for (q, (L, reach, g, p)) in enumerate(loop_jobs))
    lp(L, reach, g, f) = avg([getfield(part7[(L, reach, g, p)], f) for p in 1:NDRAWS])
    for reach in loop_reaches
        say("  a segment sees ", reach_name(reach), ":")
        say("    TF at the start, um   blocked without the way back, %   with a gain of 2   of 4      tissue below ", tissue.P_necrosis, " mmHg, %: without, gain 2, gain 4")
        for L in loop_lengths
            say("    ", rpad(L, 21), " ", rpad(r1(lp(L, reach, 2.0, :cascade)), 33), " ", rpad(r1(lp(L, reach, 2.0, :blocked)), 18), " ", rpad(r1(lp(L, reach, 4.0, :blocked)), 9), " ",
                r1(lp(L, reach, 2.0, :anoxic_first)), ", ", r1(lp(L, reach, 2.0, :anoxic)), ", ", r1(lp(L, reach, 4.0, :anoxic)))
        end
        say("    after the first cascade, the share of a working segment's zone that is below ", tissue.P_hypoxia, " mmHg: mean ",
            join([string(r2(lp(L, reach, 2.0, :h_mean)), "% (", round(Int, L), " um)") for L in loop_lengths], " and "), "; the largest in any draw ",
            join([string(r1(maximum(part7[(L, reach, 2.0, p)].h_max for p in 1:NDRAWS)), "% (", round(Int, L), " um)") for L in loop_lengths], " and "))
    end
    check("on average a gain of 4 blocks at least as many segments as a gain of 2, for both zones and both TF lengths",
          all(lp(L, reach, 4.0, :blocked) >= lp(L, reach, 2.0, :blocked) for L in loop_lengths for reach in loop_reaches))
    say("")

    # -----------------------------------------------------------------------------------
    say("Part 8. Pictures")
    let L = 125.0
        ends = [part4[L][:pressure][p].blocked for p in 1:NDRAWS]
        pick = argmin(abs.(ends .- avg(ends)))
        lay = layouts[pick]; net = base.nets[pick]
        xs = xcenters(lay.slice); ys = ycenters(lay.slice)
        seg(e) = ((net.x[net.from[e]] - lay.x0) / um, (net.y[net.from[e]] - lay.y0) / um, (net.x[net.to[e]] - lay.x0) / um, (net.y[net.to[e]] - lay.y0) / um, net.diam[e] / um)
        shown = falses(lay.slice.nx, lay.slice.ny); shown[scored[pick]] .= true          # the scored tissue, and the lumens that lie in it
        for e in 1:base.ns
            base.inner[e] && (shown[lay.lumen[e]] .= true)
        end
        function map_of(path, P, blocked, title)
            Z = [shown[i, j] ? P[i, j] : NaN for i in axes(P, 1), j in axes(P, 2)]
            svg_field(path, xs ./ um, ys ./ um, Z; zmax = tissue.P_blood, title = title, xlabel = "µm", ylabel = "µm", zlabel = "oxygen (mmHg)",
                      grey = shown .& (P .< tissue.P_necrosis) .& .!lay.vessel, grey_label = "below $(tissue.P_necrosis) mmHg",
                      contours = [(tissue.P_hypoxia, string(round(Int, tissue.P_hypoxia), " mmHg"), "")],
                      open_segments = [seg(e) for e in 1:base.ns if !blocked[e]], closed_segments = [seg(e) for e in 1:base.ns if blocked[e]], width = 640, height = 470)
        end
        a = part6[(L, :alone, pick)]; n = part6[(L, :pressure, pick)]
        field(blocked) = network_oxygen(tissue, lay, .!blocked; P_start = open_fields[pick], tol = 1e-5).P
        map_of(joinpath(FIG, "step7_map_alone.svg"), field(part4[L][:alone][pick].set), part4[L][:alone][pick].set, "Vessels that do not know of each other")
        map_of(joinpath(FIG, "step7_map_network.svg"), field(part4[L][:pressure][pick].set), part4[L][:pressure][pick].set, "A network: the blood finds other ways")
        say("  draw ", pick, ", ", r1(L), " um of TF: vessels alone ", r1(a.blocked), "% of the inner segments blocked, tissue below ", tissue.P_necrosis, " mmHg ", r1(a.anoxic), "%;")
        say("    as a network with a fixed pressure difference ", r1(n.blocked), "% and ", r1(n.anoxic), "%")
    end
    curves = [(:alone, "vessels alone", "#888888"), (:pressure, "fixed pressure", "#eb6834"), (:half, "half upstream", "#9c3a12"),
              (:flow, "fixed flow", "#2a78d6"), (:flow1, "fixed flow, one by one", "#1c5cab")]
    svg_lines(joinpath(FIG, "step7_blocked.svg"),
              [(x = tf_lengths, y = [mean_of(part4[L][m], :blocked) for L in tf_lengths], label = label, color = c) for (m, label, c) in curves];
              xlabel = "length of wall that exposes TF (um)", ylabel = "segments blocked in the end (%)", title = "Clots in a honeycomb network",
              width = 640, height = 420, xlim = (0.0, 450.0), ylim = (0.0, 100.0), legend = :bottomright)
    svg_lines(joinpath(FIG, "step7_flow.svg"),
              [(x = tf_lengths, y = [mean_of(part4[L][m], :flow) for L in tf_lengths], label = label, color = c) for (m, label, c) in curves[1:3]];
              xlabel = "length of wall that exposes TF (um)", ylabel = "flow that still passes (% of the start)", title = "What is left of the flow",
              width = 640, height = 420, xlim = (0.0, 350.0), ylim = (0.0, 100.0), legend = :topright)
    say("  wrote figures/step7_map_alone.svg, step7_map_network.svg, step7_blocked.svg, step7_flow.svg")
    say("")
end

say(count(RESULTS), " of ", length(RESULTS), " checks passed")
open(joinpath(OUT, "step7$(suffix).txt"), "w") do io
    foreach(l -> println(io, l), LINES)
end
all(RESULTS) || exit(1)
