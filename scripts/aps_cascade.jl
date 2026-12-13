# APS 2027, part A: clots in a vessel network, with enough draws for confidence intervals.
#
#   julia --project=. -t auto scripts/aps_cascade.jl          (a few minutes on 4 cores)
#   julia --project=. -t auto scripts/aps_cascade.jl quick    (one set of 200 draws and fewer cases; under a minute)
#
# The January abstract applied the rule of Step 2 to vessels that do not share flow: a vessel clots
# when its wall shear rate is below the threshold for its length of wall that exposes tissue factor
# (TF). Step 7 joined the vessels into a network, in which a clot sends the blood other ways and
# changes the shear rate of the others, and found that far more vessels are then lost (16 draws of
# the vessel widths). This script repeats that comparison with 600 draws (three independent sets of
# 200), so that every condition has a mean, a standard deviation between draws and a 95% confidence
# interval for its mean, and every comparison between conditions is made on the same draws (paired).
#
# The unit of replication is one draw: one network whose 167 segment widths are drawn at random. The
# segments of one draw are not independent, so the statistics are over draws, never over segments.
#
# Part 1 checks that the first 16 draws give the table of Step 7. Part 2 is the main table. Part 3
# compares conditions on the same draws. Part 4 checks that the three sets of draws agree. Part 5
# repeats the main comparison for four sizes of network, and Part 6 asks when a network loses its
# last way through if segments are taken out at random. Part 7 is the lower bracket of step 4 for
# "clotting starts, so the vessel is lost": a segment is lost only once its shear rate is below half
# its threshold. Part 8 runs TF lengths 1 um apart from 50 to 100 um for the calibration against
# histology in scripts/aps_summary.jl.
#
# Writes results/aps_cascade.txt and results/aps_cascade.csv (one row per draw, condition and TF length; the
# conditions of Part 7 carry the suffix _half), and results/aps_cascade_fine.csv (Part 8).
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

const COLUMNS = 8
const ROWS = 14
const SIDE = 200um
const STEM = 20um
const CV_WIDTH = 0.3
const MEAN_SHEAR = 77.0
const SEEDS = quick ? [20261116] : [20261116, 20261118, 20261201]
const NPER = 200                                     # draws per set
const NDRAWS = NPER * length(SEEDS)
const TF = quick ? [50.0, 100.0, 150.0, 350.0] : [25.0, 50.0, 75.0, 100.0, 125.0, 150.0, 200.0, 250.0, 350.0]
const MODES = [(:alone, (redistribute = false,)), (:pressure, (upstream_share = 0.0,)), (:pressure1, (upstream_share = 0.0, order = :one_by_one)),
               (:half, (upstream_share = 0.5,)), (:flow, (upstream_share = 1.0,)), (:flow1, (upstream_share = 1.0, order = :one_by_one))]
const MODE_NAMES = Dict(:alone => "vessels alone", :pressure => "fixed pressure, together", :pressure1 => "fixed pressure, one by one",
                        :half => "half upstream, together", :flow => "fixed flow, together", :flow1 => "fixed flow, one by one")

say("HemoOS, APS part A: clots in a vessel network, ", NDRAWS, " draws of the vessel widths (", length(SEEDS), " sets of ", NPER, ")")
println("(running on ", Threads.nthreads(), Threads.nthreads() == 1 ? " thread; start Julia with -t auto to use every processor core)" : " threads)")
say("")

# --- the rule of Step 2, as scripts/step7.jl saved it (run that script first if the file is missing)
rule_file = joinpath(OUT, "step7_rule.csv")
isfile(rule_file) || error("results/step7_rule.csv is missing: run scripts/step7.jl (or its quick mode) once first; it computes and saves the rule of Step 2")
saved = [split(l, ",") for l in readlines(rule_file)[2:end] if !isempty(strip(l))]
rule_jobs = [(parse(Int, r[1]), parse(Int, r[2])) for r in saved]
rule_thr = [parse(Float64, r[3]) for r in saved]
at(L, w) = rule_thr[findfirst(==((L, w)), rule_jobs)]
const rule_lengths = [25, 50, 100, 200, 400, 800]
const rule_widths = [8, 10, 14, 20, 28, 40]
rule20 = rule_from_table(rule_lengths .* um, [at(L, 20) for L in rule_lengths])
threshold = rule_with_width(rule20, rule_widths .* um, [at(350, w) / at(350, 20) for w in rule_widths])
say("the rule of Step 2 (read from results/step7_rule.csv): a 20 um vessel starts to clot below ",
    join([string(r1(at(L, 20)), " 1/s at ", L, " um") for L in rule_lengths], ", "), " of TF; narrower vessels at higher shear rates")

# --- the widths of the segments: log-normal around their nominal width (the generator of scripts/step7.jl)
mutable struct Lcg; state::UInt64; end
function uniform!(g::Lcg)
    g.state = g.state * 0x5851f42d4c957f2d + 0x14057b7ef767814f
    ((g.state >> 11) + 0.5) / 9007199254740992.0
end
normal!(g::Lcg) = sqrt(-2 * log(uniform!(g))) * cos(2pi * uniform!(g))
function width_draws(net0, cv, n; seed)
    sigma = sqrt(log(1 + cv^2)); mu = -sigma^2 / 2
    g = Lcg(UInt64(seed))
    for _ in 1:20
        uniform!(g)
    end
    [with_diameters(net0, net0.diam .* [exp(mu + sigma * normal!(g)) for _ in 1:nsegments(net0)]) for _ in 1:n]
end
# one honeycomb with its draws; the pressure difference of each draw gives the wanted mean shear rate in the inner segments
function honeycomb_case(columns, rows, seeds; n = NPER, cv = CV_WIDTH, mean_shear = MEAN_SHEAR, side = SIDE)
    hc = honeycomb_network(columns, rows; side = side, diameter = STEM, murray = true)
    net0 = hc.net
    ns = nsegments(net0)
    mx = [(net0.x[net0.from[e]] + net0.x[net0.to[e]]) / 2 for e in 1:ns]
    my = [(net0.y[net0.from[e]] + net0.y[net0.to[e]]) / 2 for e in 1:ns]
    eps = 1e-6 * side
    inner = BitVector([minimum(net0.x) + 2 * side + eps < mx[e] < maximum(net0.x) - 2 * side - eps &&
                       minimum(net0.y) + 1.5 * side + eps < my[e] < maximum(net0.y) - 1.5 * side - eps for e in 1:ns])
    nets = reduce(vcat, [width_draws(net0, cv, n; seed = s) for s in seeds])
    dps = [pressure_for_mean_shear(x, mean_shear; among = inner) for x in nets]
    (net0 = net0, ns = ns, inner = inner, ninner = count(inner), nets = nets, dps = dps)
end
# every mode for every draw at one TF length; one NamedTuple per draw
function clots(C, L; modes = MODES, rule = threshold)
    out = Dict{Symbol,Vector{Any}}()
    for (name, kw) in modes
        res = Vector{Any}(undef, length(C.nets))
        Threads.@threads for p in eachindex(C.nets)
            c = clot_cascade(C.nets[p], rule; L = L, dp = C.dps[p], kw...)
            later = count(c.blocked[C.inner] .& .!c.first_blocked[C.inner] .& .!c.no_flow[C.inner])
            res[p] = (blocked = 100 * count(c.blocked[C.inner]) / C.ninner, first = 100 * count(c.first_blocked[C.inner]) / C.ninner,
                      later = 100 * later / C.ninner, stagnant = 100 * count(c.no_flow[C.inner]) / C.ninner,
                      flow = 100 * c.flow / c.flow_first, rise = c.drop / C.dps[p], connected = c.connected, rounds = c.rounds)
        end
        out[name] = res
    end
    out
end
values_of(rs, f) = Float64[getfield(r, f) for r in rs]
function summary_line(v; seed = 1)
    d = describe(v)
    ci = d.sd > 0 ? bootstrap_ci(v; seed = seed) : (d.mean, d.mean)
    string(r1(d.mean), " +/- ", r1(d.sd), " [", r1(ci[1]), ", ", r1(ci[2]), "]")
end

base = honeycomb_case(COLUMNS, ROWS, SEEDS)
say("the network: a honeycomb of ", base.ns, " segments (stems ", r1(STEM / um), " um wide, branches narrower by the cube root of 2, every segment ", r1(SIDE / um),
    " um long), widths drawn log-normal with a CV of ", CV_WIDTH, ", mean wall shear rate of the ", base.ninner, " scored inner segments ", r1(MEAN_SHEAR), " 1/s")
say("")

# ---------------------------------------------------------------------------------------
say("Part 1. The first 16 draws are the 16 draws of Step 7")
let first16 = (nets = base.nets[1:16], dps = base.dps[1:16], inner = base.inner, ninner = base.ninner)
    step7 = Dict((100.0, :alone) => 12.8, (100.0, :pressure) => 42.5, (100.0, :flow1) => 24.8,
                 (150.0, :alone) => 20.9, (150.0, :pressure) => 84.8, (150.0, :flow1) => 39.2, (350.0, :flow1) => 67.2)
    worst = 0.0
    for L in (100.0, 150.0, 350.0)
        r = clots(first16, L * um; modes = [m for m in MODES if m[1] in (:alone, :pressure, :flow1)])
        for m in (:alone, :pressure, :flow1)
            haskey(step7, (L, m)) || continue
            got = r1(avg(values_of(r[m], :blocked)))
            worst = max(worst, abs(got - step7[(L, m)]))
            say("  ", rpad(string(round(Int, L), " um, ", MODE_NAMES[m], ":"), 42), got, "% (Step 7: ", step7[(L, m)], "%)")
        end
    end
    check("the first 16 draws reproduce the seven Step 7 means quoted above to the printed digit", worst < 0.05)
end
say("")

# ---------------------------------------------------------------------------------------
say("Part 2. Segments lost in the end, % of the ", base.ninner, " inner segments: mean +/- SD between draws [95% bootstrap confidence interval of the mean], ", NDRAWS, " draws")
say("  (lost: clotted, or left without any flow and counted as clotted. Vessels alone: every segment below its threshold before any clot, as in the January abstract.)")
table = Dict{Float64,Dict{Symbol,Vector{Any}}}()
t0 = time()
for L in TF
    table[L] = clots(base, L * um)
end
println("(", length(TF) * length(MODES) * NDRAWS, " cascades in ", round(Int, time() - t0), " s)")
for L in TF
    say("  TF ", round(Int, L), " um:")
    for (m, _) in MODES
        v = values_of(table[L][m], :blocked)
        d = describe(v)
        say("    ", rpad(MODE_NAMES[m], 28), rpad(summary_line(v; seed = round(Int, L)), 30), " median ", r1(d.median), " [IQR ", r1(d.q1), "-", r1(d.q3), "]")
    end
end
say("")
say("  draws that keep a way through from the inlets to the outlets, % [95% Wilson interval]:")
for m in (:alone, :pressure, :flow1)
    parts = String[]
    for L in TF
        k = count(r -> r.connected, table[L][m])
        lo, hi = wilson_ci(k, NDRAWS)
        push!(parts, string(round(Int, L), " um: ", r1(100 * k / NDRAWS), " [", r1(100lo), ", ", r1(100hi), "]"))
    end
    say("    ", rpad(MODE_NAMES[m], 28), join(parts, "; "))
end
say("  fixed pressure, together: what the lost segments are, mean % of inner segments (below the threshold at first / clotted later while blood still flowed / left without flow):")
for L in TF
    r = table[L][:pressure]
    say("    TF ", rpad(round(Int, L), 4), " um: ", r1(avg(values_of(r, :first))), " / ", r1(avg(values_of(r, :later))), " / ", r1(avg(values_of(r, :stagnant))))
end
say("  fixed flow, one by one: the pressure difference across the network in the end, as a multiple of the start, mean (median; largest) over the draws that keep a way through",
    " [draws without one, where no pressure can hold the flow]:")
let parts = String[]
    for L in TF
        rise = values_of(table[L][:flow1], :rise)
        fin = filter(isfinite, rise)
        push!(parts, isempty(fin) ? string(round(Int, L), " um: none [", length(rise), "]") :
              string(round(Int, L), " um: ", r2(avg(fin)), " (", r2(describe(fin).median), "; ", r1(maximum(fin)), ") [", length(rise) - length(fin), "]"))
    end
    say("    ", join(parts, ", "))
end
let L = 100.0, a = values_of(table[100.0][:alone], :blocked), p = values_of(table[100.0][:pressure], :blocked)
    check("with 100 um of TF the network with a fixed pressure difference loses more than twice the share of the vessels alone, as a mean over $(NDRAWS) draws",
          avg(p) > 2 * avg(a))
end
say("")

# ---------------------------------------------------------------------------------------
say("Part 3. Conditions compared on the same draws (paired): mean difference in percentage points [95% bootstrap CI]; draws higher / lower / equal; two-sided sign-flip p (and Holm-adjusted over the p values of this part)")
say("  (With clots together the network cannot end with fewer losses than vessels alone, because the first clots are part of every final set: for that pair only the size of the difference is reported.)")
pairs = [(:pressure, :alone), (:flow1, :alone), (:pressure, :flow1), (:pressure, :pressure1)]
ptext(p) = p < 1e-4 ? "< 0.0001" : string("= ", round(p, sigdigits = 2))
pcs3 = Dict((a, b, L) => paired_comparison(values_of(table[L][a], :blocked), values_of(table[L][b], :blocked); reps = 100_000, seed = round(Int, L))
            for (a, b) in pairs for L in TF)
tested3 = [(a, b, L) for (a, b) in pairs for L in TF if (a, b) != (:pressure, :alone)]
holm3 = Dict(zip(tested3, holm_adjust([pcs3[k].p for k in tested3])))
for (a, b) in pairs
    say("  ", MODE_NAMES[a], " minus ", MODE_NAMES[b], ":")
    for L in TF
        pc = pcs3[(a, b, L)]
        ptxt = (a, b) == (:pressure, :alone) ? "" : string("; p ", ptext(pc.p), " (Holm ", ptext(holm3[(a, b, L)]), ")")
        say("    TF ", rpad(round(Int, L), 4), " um: ", r1(pc.mean_diff), " [", r1(pc.ci[1]), ", ", r1(pc.ci[2]), "]; ", pc.higher, " / ", pc.lower, " / ", pc.equal, ptxt)
    end
end
say("  (Holm's adjustment here is over the ", length(tested3), " p values of this part, as one family)")
let x = values_of(table[100.0][:flow1], :blocked), y = values_of(table[100.0][:alone], :blocked)
    pc = paired_comparison(x, y; reps = 100_000, seed = 100)
    check("with a fixed total flow and clots one by one the network still loses more than the vessels alone at 100 um of TF (paired CI above zero)", pc.ci[1] > 0)
end
say("")

# ---------------------------------------------------------------------------------------
if length(SEEDS) > 1
    say("Part 4. Do the three sets of ", NPER, " draws agree? Mean % lost per set, and the largest difference between sets in units of its standard error")
    local worst_z = 0.0
    local worst_gap = 0.0
    local worst_at = ""
    for L in (100.0, 150.0, 250.0), m in (:alone, :pressure, :flow1)
        v = values_of(table[L][m], :blocked)
        sets = [v[(k - 1) * NPER + 1:k * NPER] for k in eachindex(SEEDS)]
        means = avg.(sets)
        sems = [describe(s).sem for s in sets]
        z = 0.0
        for i in eachindex(sets), j in i + 1:length(sets)
            se = sqrt(sems[i]^2 + sems[j]^2)
            se > 0 && (z = max(z, abs(means[i] - means[j]) / se))
        end
        worst_z = max(worst_z, z)
        gap = maximum(means) - minimum(means)
        gap > worst_gap && (worst_gap = gap; worst_at = string("TF ", round(Int, L), " um, ", MODE_NAMES[m]))
        say("  TF ", rpad(round(Int, L), 4), " um, ", rpad(MODE_NAMES[m], 28), join(r1.(means), " / "), "   largest difference ", r2(gap), " points, ", r2(z), " standard errors")
    end
    check("the three sets agree: no two set means differ by more than 3.5 standard errors (expected from chance alone for 27 comparisons of this kind)", worst_z < 3.5)
    say("  the design's wording (the set means within 2 points of each other): ", worst_gap <= 2 ? "met" : "not met", "; the largest difference is ", r2(worst_gap),
        " points (", worst_at, "). The check above, in standard errors, is the one this script applies: with 200 draws a set mean has a standard error of up to about 1.5 points.")
    say("")
end

# ---------------------------------------------------------------------------------------
say("Part 5. The size of the network (fixed pressure, together, against vessels alone; ", NPER, " draws of the first set per size)")
sizes = quick ? [(6, 10), (COLUMNS, ROWS)] : [(6, 10), (COLUMNS, ROWS), (12, 20), (16, 28)]
size_rows = Dict{Int,Dict{Float64,Tuple{Float64,Float64}}}()
for (c, rws) in sizes
    C = (c, rws) == (COLUMNS, ROWS) ? (nets = base.nets[1:NPER], dps = base.dps[1:NPER], inner = base.inner, ninner = base.ninner, ns = base.ns) :
        honeycomb_case(c, rws, SEEDS[1:1])
    row = Dict{Float64,Tuple{Float64,Float64}}()
    parts = String[]
    for L in (100.0, 150.0)
        r = clots(C, L * um; modes = [m for m in MODES if m[1] in (:alone, :pressure)])
        p = values_of(r[:pressure], :blocked); a = values_of(r[:alone], :blocked)
        row[L] = (avg(a), avg(p))
        push!(parts, string(round(Int, L), " um: alone ", r1(avg(a)), ", network ", summary_line(p; seed = round(Int, L) + c)))
    end
    size_rows[C.ns] = row
    say("  ", lpad(C.ns, 4), " segments (", C.ninner, " inner): ", join(parts, "; "))
end
let ks = sort(collect(keys(size_rows)))
    check("the network's losses at 150 um of TF grow with the size of the network, while the vessels alone stay within 2 points",
          issorted([size_rows[k][150.0][2] for k in ks]) && maximum(size_rows[k][150.0][1] for k in ks) - minimum(size_rows[k][150.0][1] for k in ks) < 2)
end
say("")

# ---------------------------------------------------------------------------------------
say("Part 6. Segments taken out at random, one after another: the share out when the last way through goes (", quick ? 200 : 1000, " random orders per size)")
function way_through_net(net, open)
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
function cut_share(net, g)
    ns = nsegments(net)
    order = collect(1:ns)
    for i in 1:ns - 1
        j = i + min(ns - i, floor(Int, uniform!(g) * (ns - i + 1)))       # min: the generator can return exactly 1.0
        order[i], order[j] = order[j], order[i]
    end
    lo, hi = 0, ns
    while hi - lo > 1
        mid = (lo + hi) ÷ 2
        open = trues(ns); open[order[1:mid]] .= false
        way_through_net(net, open) ? (lo = mid) : (hi = mid)
    end
    100 * hi / ns
end
let g = Lcg(UInt64(20261129))
    for _ in 1:20
        uniform!(g)
    end
    shares_all = Float64[]
    for (c, rws) in (quick ? [(COLUMNS, ROWS)] : [(COLUMNS, ROWS), (16, 28), (32, 56)])
        net = honeycomb_network(c, rws; side = SIDE, diameter = STEM).net
        shares = [cut_share(net, g) for _ in 1:(quick ? 200 : 1000)]
        append!(shares_all, avg(shares))
        say("  ", lpad(nsegments(net), 5), " segments: ", summary_line(shares; seed = c))
    end
    say("  (for an endless honeycomb the textbook bond-percolation value is 34.7%; at a cascade's end the lost segments are not a random set)")
    check("a honeycomb loses its last way through when about a third of its segments are out at random (30-40%, every size)", all(30 .< shares_all .< 40))
end
say("")

# ---------------------------------------------------------------------------------------
say("Part 7. The lower bracket of step 4: a segment is lost only once its shear rate is below half its threshold (the same ", NDRAWS, " draws)")
say("  (step 4: with the whole patch on, a vessel closes within seconds of clotting starting, but not every vessel that starts to clot closes)")
threshold_half(L, d) = 0.5 * threshold(L, d)
const HALF_MODES = [m for m in MODES if m[1] in (:alone, :pressure, :flow1)]
half_table = Dict{Float64,Dict{Symbol,Vector{Any}}}()
for L in (100.0, 150.0)
    half_table[L] = clots(base, L * um; modes = HALF_MODES, rule = threshold_half)
end
pcs7 = Dict((m, L) => paired_comparison(values_of(half_table[L][m], :blocked), values_of(half_table[L][:alone], :blocked); reps = 100_000, seed = round(Int, L) + 7)
            for m in (:pressure, :flow1) for L in (100.0, 150.0))
tested7 = [(:flow1, L) for L in (100.0, 150.0)]
holm7 = Dict(zip(tested7, holm_adjust([pcs7[k].p for k in tested7])))
for L in (100.0, 150.0)
    say("  TF ", round(Int, L), " um:")
    for (m, _) in HALF_MODES
        say("    ", rpad(MODE_NAMES[m], 28), summary_line(values_of(half_table[L][m], :blocked); seed = round(Int, L) + 7))
    end
    for m in (:pressure, :flow1)
        pc = pcs7[(m, L)]
        ptxt = m == :pressure ? "" : string("; p ", ptext(pc.p), " (Holm over the ", length(tested7), " p values of this part ", ptext(holm7[(m, L)]), ")")
        say("    ", rpad(string(MODE_NAMES[m], " minus vessels alone:"), 50), r1(pc.mean_diff), " [", r1(pc.ci[1]), ", ", r1(pc.ci[2]), "]; ", pc.higher, " / ", pc.lower, " / ", pc.equal, ptxt)
    end
end
say("")

# ---------------------------------------------------------------------------------------
say("Part 8. TF lengths 1 um apart from 50 to 100 um, for the calibration against glioblastoma histology (scripts/aps_summary.jl, F): vessels alone, fixed pressure together, fixed flow one by one")
say("  (between the lengths of part 2 the mean shares are not straight lines, so the length at which a share is 10.7% is read on this finer grid; written to results/aps_cascade_fine", suffix, ".csv)")
const TF_FINE = quick ? collect(50.0:5.0:100.0) : collect(50.0:1.0:100.0)
const FINE_MODES = [m for m in MODES if m[1] in (:alone, :pressure, :flow1)]
fine_table = Dict{Float64,Dict{Symbol,Vector{Any}}}()
t8 = time()
for L in TF_FINE
    fine_table[L] = clots(base, L * um; modes = FINE_MODES)
end
println("(", length(TF_FINE), " TF lengths in ", round(Int, time() - t8), " s)")
for (m, _) in FINE_MODES
    lost = [avg(values_of(fine_table[L][m], :blocked)) for L in TF_FINE]
    clot = [avg(values_of(fine_table[L][m], :blocked) .- values_of(fine_table[L][m], :stagnant)) for L in TF_FINE]
    pick5 = [k for (k, L) in enumerate(TF_FINE) if mod(L, 10) == 0]
    say("  ", rpad(MODE_NAMES[m], 28), "mean % lost (clotted while blood flowed) at ", join([string(round(Int, TF_FINE[k]), " um ", r1(lost[k]), " (", r1(clot[k]), ")") for k in pick5], ", "))
end
check("the finer grid gives part 2's cascades again at 50, 75 and 100 um, draw by draw",
      all(L -> !(L in TF_FINE) || all(m -> values_of(fine_table[L][m], :blocked) == values_of(table[L][m], :blocked) &&
                                          values_of(fine_table[L][m], :stagnant) == values_of(table[L][m], :stagnant), first.(FINE_MODES)), intersect(TF, [50.0, 75.0, 100.0])))
open(joinpath(OUT, "aps_cascade_fine$(suffix).csv"), "w") do io
    println(io, "tf_length_um,mode,draw,blocked_pct,no_flow_pct")
    for L in TF_FINE, (m, _) in FINE_MODES, p in 1:NDRAWS
        r = fine_table[L][m][p]
        println(io, round(Int, L), ",", m, ",", p, ",", r.blocked, ",", r.stagnant)
    end
end
say("")

# ---------------------------------------------------------------------------------------
open(joinpath(OUT, "aps_cascade$(suffix).csv"), "w") do io
    println(io, "tf_length_um,mode,set,draw,blocked_pct,first_pct,later_pct,no_flow_pct,flow_left_pct,pressure_rise,way_through,rounds")
    for L in TF, (m, _) in MODES, p in 1:NDRAWS
        r = table[L][m][p]
        println(io, round(Int, L), ",", m, ",", (p - 1) ÷ NPER + 1, ",", p, ",", r.blocked, ",", r.first, ",", r.later, ",", r.stagnant, ",", r.flow, ",",
                isfinite(r.rise) ? r.rise : -1, ",", r.connected ? 1 : 0, ",", r.rounds)
    end
    for L in sort(collect(keys(half_table))), (m, _) in HALF_MODES, p in 1:NDRAWS              # Part 7: lost only below half the threshold
        r = half_table[L][m][p]
        println(io, round(Int, L), ",", m, "_half,", (p - 1) ÷ NPER + 1, ",", p, ",", r.blocked, ",", r.first, ",", r.later, ",", r.stagnant, ",", r.flow, ",",
                isfinite(r.rise) ? r.rise : -1, ",", r.connected ? 1 : 0, ",", r.rounds)
    end
end
say(count(RESULTS), " of ", length(RESULTS), " checks passed")
open(io -> foreach(l -> println(io, l), LINES), joinpath(OUT, "aps_cascade$(suffix).txt"), "w")
exit(all(RESULTS) ? 0 : 1)
