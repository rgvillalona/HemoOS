# Research step 6: low oxygen raises tissue factor, and the loop closes.
#
#   julia --project=. -t auto scripts/step6.jl     (about 40 minutes on 4 cores; "-t auto" uses every processor core)
#   julia --project=. scripts/step6.jl quick       (parts 1 and 2 for vessels 220 um apart only; a few minutes)
#   julia --project=. scripts/step6.jl rule        (only checks the rule of Step 2 beyond its table; about 5 minutes)
#
# Steps 2 to 5 run one way: tissue factor (TF) starts clotting, a clotted vessel is counted as
# blocked, the tissue behind it loses oxygen, and cells without oxygen may die. Tumour cells
# short of oxygen also make more TF. That closes a loop: more TF, more clots, less oxygen, more
# TF. The model is in src/loop.jl. A working vessel exposes TF over a length
#
#     L = L0 (1 + gain h)
#
# where h is the share of the tissue in the vessel's "zone" that is below the hypoxia level. The
# zone is the vessel's own territory, or all tissue within a given distance of the vessel. The
# gain and the reach of the zone are not known: they are the axes of every table here.
#
# Part 1 checks the pieces. Part 2 runs the loop on the vessel arrays of step 3 with the TF
# length of the abstract. Part 3 scans the starting TF length and asks whether there is a
# tipping point. Part 4 changes one thing at a time. Part 5 puts the cells of step 5 into the
# loop: they change state, may cut their oxygen use and move while TF rises. Part 6 draws one case.
#
# Writes results/step6.txt, step6_rule.csv, step6_arrays.csv, step6_tipping.csv and
# figures/step6_*.svg.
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
avg(v) = sum(v) / length(v)
quick = "quick" in ARGS
rule_only = "rule" in ARGS
suffix = quick ? "_quick" : rule_only ? "_rule" : ""

clot = SurfaceClotting()
tissue = OxygenTissue()
const RADIUS = 10um
const MEAN_SHEAR = 77.0
const CV_SHEAR = 0.7
const NDRAWS = 16
const GRID = 4um
const L_ABSTRACT = 350um

say("HemoOS Step 6: low oxygen raises tissue factor (model: src/loop.jl)")
say("a working vessel exposes TF over a length L0 (1 + gain h); h is the share of its zone below ", tissue.P_hypoxia, " mmHg")
println("(running on ", Threads.nthreads(), Threads.nthreads() == 1 ? " thread; start Julia with -t auto to use every processor core)" : " threads)")
say("")

# --- the rule of Step 2 for a 20 um vessel, exactly as in scripts/rule_in_array.jl
rule_lengths = [100, 200, 400, 800]
rule_thr = zeros(length(rule_lengths))
Threads.@threads for k in eachindex(rule_lengths)
    rule_thr[k] = switch_shear(clot, rule_lengths[k] * um; lo = 2.0, hi = 2000.0, tol = 0.002, H = 2 * RADIUS, dy = min(2e-6, RADIUS / 10)).gamma_crit
end
rule = rule_from_table(rule_lengths .* um, rule_thr)
say("the rule of Step 2 (20 um vessel): coagulation starts below ", join([string(r1(t), " 1/s at ", L, " um") for (L, t) in zip(rule_lengths, rule_thr)], ", "), " of TF;")
say("  between and beyond these lengths the threshold is read off straight lines (", r1(rule(L_ABSTRACT)), " 1/s at ", r1(L_ABSTRACT / um), " um)")
open(joinpath(OUT, "step6_rule.csv"), "w") do io
    println(io, "tf_length_um,threshold_per_s")
    foreach(k -> println(io, rule_lengths[k], ",", rule_thr[k]), eachindex(rule_lengths))
end
if rule_only
    say("")
    say("the rule beyond its table: computed thresholds against the straight line continued from 400 and 800 um")
    worst = 0.0
    for L in (1200, 1600)
        t = switch_shear(clot, L * um; lo = 2.0, hi = 4000.0, tol = 0.002, H = 2 * RADIUS, dy = min(2e-6, RADIUS / 10)).gamma_crit
        global worst = max(worst, abs(rule(L * um) / t - 1))
        say("  ", L, " um of TF: computed ", r1(t), " 1/s, straight line ", r1(rule(L * um)), " 1/s")
    end
    check("the straight line stays within 1% of the computed threshold up to 1600 um", worst < 0.01)
    say("")
    say(count(RESULTS), " of ", length(RESULTS), " checks passed")
    open(io -> foreach(l -> println(io, l), LINES), joinpath(OUT, "step6$(suffix).txt"), "w")
    exit(all(RESULTS) ? 0 : 1)
end
say("")

# --- the shear rates: the same generator and the same 16 draws as scripts/rule_in_array.jl
mutable struct Lcg; state::UInt64; end
function uniform!(g::Lcg)
    g.state = g.state * 0x5851f42d4c957f2d + 0x14057b7ef767814f
    ((g.state >> 11) + 0.5) / 9007199254740992.0
end
normal!(g::Lcg) = sqrt(-2 * log(uniform!(g))) * cos(2pi * uniform!(g))
function shear_draws(nv; mean_shear = MEAN_SHEAR)
    sigma = sqrt(log(1 + CV_SHEAR^2))
    mu = log(mean_shear) - sigma^2 / 2
    g = Lcg(UInt64(20261115))
    for _ in 1:20
        uniform!(g)
    end
    [[exp(mu + sigma * normal!(g)) for _ in 1:61][1:nv] for p in 1:NDRAWS]
end

# --- one array of vessels: geometry, the scored tissue, territories
function vessel_array(spacing_um; h = GRID)
    rings = spacing_um < 160 ? 4 : 3
    geom = hex_vessels(spacing_um * um; rings = rings, radius = RADIUS, h = h)
    centre = geom.vessels[1]
    inner = [hypot(v.x - centre.x, v.y - centre.y) <= 2.05 * spacing_um * um for v in geom.vessels]
    count(inner) == 19 || error("expected 19 inner vessels, found $(count(inner))")
    territory = vessel_zones(geom.slice, geom.vessels; domain = geom.domain)
    scored = reduce(vcat, territory[inner])                   # the tissue cells of the inner 19 territories
    (spacing = spacing_um, geom = geom, nv = length(geom.vessels), inner = inner, territory = territory, scored = scored)
end
zone_name(reach) = reach === nothing ? "own territory" : string("within ", round(Int, reach), " um")
zones_of(A, reach) = reach === nothing ? A.territory : vessel_zones(A.geom.slice, A.geom.vessels; domain = A.geom.domain, reach = reach * um)
with_shear(A, shear) = [MicroVessel(x = v.x, y = v.y, radius = v.radius, shear = shear[k]) for (k, v) in enumerate(A.geom.vessels)]
share_below(P, cells, level) = 100 * count(i -> P[i] < level, cells) / length(cells)

# one run of the loop, reduced to what the tables need
function loop_case(A, shear, zones; L0, gain, level = tissue.P_hypoxia, P_start = nothing, p = tissue)
    o = tf_loop(p, A.geom.slice, with_shear(A, shear), rule; L0 = L0, gain = gain, domain = A.geom.domain, zones = zones,
                level = level, tol = 1e-5, P_start = P_start)
    (first = 100 * count(o.first_blocked .& A.inner) / 19, last = 100 * count(o.blocked .& A.inner) / 19, rounds = o.rounds,
     label_first = share_below(o.P_first, A.scored, p.P_necrosis), label_last = share_below(o.P, A.scored, p.P_necrosis),
     hypoxic_first = share_below(o.P_first, A.scored, level), blocked = o.blocked, first_blocked = o.first_blocked, P_first = o.P_first, P = o.P, history = o.history,
     h_working = all(o.blocked) ? 0.0 : maximum(o.hypoxic[.!o.blocked]))
end

# ---------------------------------------------------------------------------------------
say("Part 1. The pieces")
spacings = quick ? [220.0] : [140.0, 180.0, 220.0, 240.0]
arrays = Dict(s => vessel_array(s) for s in spacings)
draws = Dict(s => shear_draws(arrays[s].nv) for s in spacings)
# 1a. territories
let ok = true
    for s in spacings
        A = arrays[s]
        tissue_cells_count = count(A.geom.domain) - sum(count(vessel_cells(A.geom.slice, v)) for v in A.geom.vessels)
        sizes = [length(A.territory[k]) for k in 1:A.nv if A.inner[k]]
        ok &= sum(length, A.territory) == tissue_cells_count && (maximum(sizes) - minimum(sizes)) <= 0.03 * avg(sizes)
    end
    check("every tissue cell belongs to one territory, and the 19 scored territories have the same size (within 3%)", ok)
end
# 1b. every vessel open: how far is the tissue from the hypoxia level before any clot?
open_field = Dict{Float64,Matrix{Float64}}()
say("  with every vessel open (grid cells of ", r1(GRID / um), " um):")
for s in spacings
    A = arrays[s]
    f = oxygen_field(tissue, A.geom.slice, A.geom.vessels; domain = A.geom.domain, tol = 1e-6)
    P = copy(f.P); P[isnan.(P)] .= 0.0
    open_field[s] = P
    say("    vessels ", r1(s), " um apart: lowest oxygen in the scored tissue ", r1(minimum(P[A.scored])), " mmHg; below ", tissue.P_hypoxia, " mmHg: ",
        r1(share_below(P, A.scored, tissue.P_hypoxia)), "% of it")
end
if !quick
    check("with every vessel open no scored tissue is below the hypoxia level when vessels are 140, 180 or 220 um apart",
          all(share_below(open_field[s], arrays[s].scored, tissue.P_hypoxia) == 0 for s in (140.0, 180.0, 220.0)))
    let A = vessel_array(240.0; h = 2um), A4um = arrays[240.0]
        f = oxygen_field(tissue, A.geom.slice, A.geom.vessels; domain = A.geom.domain, tol = 1e-6)
        P = copy(f.P); P[isnan.(P)] .= 0.0
        say("    at 240 um the tissue is at the edge of that level: on a grid twice as fine the lowest oxygen is ", r1(minimum(P[A.scored])), " mmHg and ",
            r1(share_below(P, A.scored, tissue.P_hypoxia)), "% is below ", tissue.P_hypoxia, " mmHg")
        own = [share_below(open_field[240.0], A4um.territory[k], tissue.P_hypoxia) for k in 1:A4um.nv if A4um.inner[k]]
        say("    so on the ", r1(GRID / um), " um grid every vessel 240 um apart starts with ", r1(minimum(own)), " to ", r1(maximum(own)), "% of its own territory below that level: the 240 um rows of part 2 carry this")
    end
end
# 1c. without gain the loop is Step 3: the same vessels blocked, the same label
first_cases = Dict{Tuple{Float64,Int},Any}()
let ok = true
    for s in spacings
        A = arrays[s]
        res = Vector{Any}(undef, NDRAWS)
        Threads.@threads for p in 1:NDRAWS
            res[p] = loop_case(A, draws[s][p], A.territory; L0 = L_ABSTRACT, gain = 0.0, P_start = open_field[s])
        end
        for p in 1:NDRAWS
            first_cases[(s, p)] = res[p]
        end
        # the same blocked vessels given to the solver of step 3 (draw 1): the tissue below 0.7 mmHg must agree
        f3 = oxygen_field(tissue, A.geom.slice, [res[1].blocked[k] ? with_open(v, false) : v for (k, v) in enumerate(A.geom.vessels)]; domain = A.geom.domain, tol = 1e-6)
        P3 = copy(f3.P); P3[isnan.(P3)] .= 0.0
        ok &= abs(share_below(P3, A.scored, tissue.P_necrosis) - res[1].label_first) < 0.05 && maximum(abs.(P3[A.scored] .- res[1].P_first[A.scored])) < 0.01
        say("  vessels ", r1(s), " um apart, ", r1(L_ABSTRACT / um), " um of TF, no gain: blocked ", r1(avg([r.first for r in res])), "% of the inner 19 (",
            r1(minimum([r.first for r in res])), "-", r1(maximum([r.first for r in res])), "); tissue below ", tissue.P_necrosis, " mmHg ",
            r1(avg([r.label_first for r in res])), "%; below ", tissue.P_hypoxia, " mmHg ", r1(avg([r.hypoxic_first for r in res])), "%")
    end
    check("without gain the oxygen map of the loop is the one that the solver of step 3 gives for the same blocked vessels (draw 1 at every spacing, within 0.01 mmHg)", ok)
end
say("")

# ---------------------------------------------------------------------------------------
say("Part 2. The loop on the vessel arrays of step 3 (", r1(L_ABSTRACT / um), " um of TF at the start, ", NDRAWS, " draws)")
reaches = quick ? [nothing, 200.0] : [nothing, 100.0, 200.0, 300.0]
gains = [0.5, 1.0, 2.0, 4.0]
part2 = Dict{Tuple{Float64,Any,Float64,Int},Any}()
for s in spacings
    A = arrays[s]
    for reach in reaches
        zones = zones_of(A, reach)
        jobs = [(g, p) for g in gains for p in 1:NDRAWS]
        res = Vector{Any}(undef, length(jobs))
        Threads.@threads for q in eachindex(jobs)
            g, p = jobs[q]
            res[q] = loop_case(A, draws[s][p], zones; L0 = L_ABSTRACT, gain = g, P_start = first_cases[(s, p)].P_first)
        end
        for (q, (g, p)) in enumerate(jobs)
            part2[(s, reach, g, p)] = res[q]
        end
    end
end
col(x) = rpad(string(r1(avg(x)), " (", r1(minimum(x)), "-", r1(maximum(x)), ")"), 20)
for s in spacings
    first = [first_cases[(s, p)].first for p in 1:NDRAWS]
    label0 = [first_cases[(s, p)].label_first for p in 1:NDRAWS]
    say("  vessels ", r1(s), " um apart: blocked at first ", r1(avg(first)), "% of the inner 19; tissue below ", tissue.P_necrosis, " mmHg then ", r1(avg(label0)), "%")
    say("    zone             gain   blocked in the end, %   below ", tissue.P_necrosis, " mmHg in the end, %   rounds, mean (most)")
    for reach in reaches, g in gains
        rs = [part2[(s, reach, g, p)] for p in 1:NDRAWS]
        say("    ", rpad(zone_name(reach), 16), " ", rpad(g, 6), " ", col([r.last for r in rs]), "    ", col([r.label_last for r in rs]), "           ",
            r1(avg([r.rounds for r in rs])), " (", maximum([r.rounds for r in rs]), ")")
    end
end
check("more gain never leaves fewer vessels blocked, in any draw, zone or spacing",
      all(all(part2[(s, reach, gains[k], p)].blocked .<= part2[(s, reach, gains[k + 1], p)].blocked) for s in spacings for reach in reaches for k in 1:length(gains) - 1 for p in 1:NDRAWS))
if !quick
    check("vessels 140 um apart: in no draw does a working vessel have any of its own territory below the hypoxia level, so with that zone no gain adds a clot",
          all(part2[(140.0, nothing, g, p)].rounds == 0 && part2[(140.0, nothing, g, p)].h_working == 0 for g in gains for p in 1:NDRAWS))
    check("vessels 220 um apart, own territory: a gain of 1 adds clots in most draws, and a gain of 4 leaves more than 80% of the vessels blocked on average",
          count(part2[(220.0, nothing, 1.0, p)].rounds > 0 for p in 1:NDRAWS) > NDRAWS / 2 && avg([part2[(220.0, nothing, 4.0, p)].last for p in 1:NDRAWS]) > 80)
end
open(joinpath(OUT, "step6_arrays$(suffix).csv"), "w") do io
    println(io, "spacing_um,zone,gain,draw,blocked_first_pct,blocked_end_pct,below_0p7_first_pct,below_0p7_end_pct,rounds")
    for s in spacings, reach in reaches, g in gains, p in 1:NDRAWS
        r = part2[(s, reach, g, p)]
        println(io, s, ",", zone_name(reach), ",", g, ",", p, ",", r.first, ",", r.last, ",", r.label_first, ",", r.label_last, ",", r.rounds)
    end
end
say("")

if !quick
    # -----------------------------------------------------------------------------------
    say("Part 3. Is there a tipping point? The TF length at the start is varied (vessels 220 um apart, well supplied before any clot)")
    tip_spacing = 220.0
    A3 = arrays[tip_spacing]
    L0s = [100.0, 150.0, 200.0, 250.0, 300.0, 350.0, 400.0, 500.0]
    tip_gains = [0.0, 1.0, 2.0, 4.0, 8.0]
    tip_zones = [nothing, 200.0]
    part3 = Dict{Tuple{Any,Float64,Float64,Int},Any}()
    let zone_lists = [zones_of(A3, reach) for reach in tip_zones]
        jobs = [(L, p) for L in L0s for p in 1:NDRAWS]
        res = Vector{Any}(undef, length(jobs))
        Threads.@threads for q in eachindex(jobs)                 # one job per TF length and draw: its first oxygen map serves every gain and zone
            L, p = jobs[q]
            r0 = loop_case(A3, draws[tip_spacing][p], A3.territory; L0 = L * um, gain = 0.0, P_start = open_field[tip_spacing])
            out = Dict{Tuple{Any,Float64},Any}()
            for (z, reach) in enumerate(tip_zones), g in tip_gains
                r = g == 0 ? r0 : loop_case(A3, draws[tip_spacing][p], zone_lists[z]; L0 = L * um, gain = g, P_start = r0.P_first)
                out[(reach, g)] = (first = r.first, last = r.last, rounds = r.rounds)
            end
            res[q] = out
        end
        for (q, (L, p)) in enumerate(jobs), reach in tip_zones, g in tip_gains
            part3[(reach, L, g, p)] = res[q][(reach, g)]
        end
    end
    for reach in tip_zones
        say("  zone: ", zone_name(reach), "; vessels blocked in the end, % of the inner 19, mean over the draws")
        say("    TF length at the start, um   at first   ", join([rpad(string("gain ", g), 10) for g in tip_gains]))
        for L in L0s
            say("    ", rpad(L, 28), " ", rpad(r1(avg([part3[(reach, L, 0.0, p)].first for p in 1:NDRAWS])), 9), "  ",
                join([rpad(r1(avg([part3[(reach, L, g, p)].last for p in 1:NDRAWS])), 10) for g in tip_gains]))
        end
    end
    # how sharp is the change? the steepest rise between neighbouring TF lengths, and how the draws split
    steepest(reach, g) = maximum(avg([part3[(reach, L0s[k + 1], g, p)].last for p in 1:NDRAWS]) - avg([part3[(reach, L0s[k], g, p)].last for p in 1:NDRAWS]) for k in 1:length(L0s) - 1 if L0s[k + 1] - L0s[k] == 50)
    say("  largest rise of the mean when the TF length at the start grows by 50 um (between 100 and 400 um), in percentage points:")
    for reach in tip_zones
        say("    ", rpad(zone_name(reach), 16), " ", join([string("gain ", g, ": ", r1(steepest(reach, g))) for g in tip_gains], "; "))
    end
    split_at(reach, L, g) = (x = [part3[(reach, L, g, p)].last for p in 1:NDRAWS]; (count(<(25), x), count(v -> 25 <= v <= 75, x), count(>(75), x)))
    say("  how the 16 draws end at gain ", tip_gains[end], ", zone ", zone_name(tip_zones[end]), " (draws below 25% blocked / between / above 75%):")
    say("    ", join([string(round(Int, L), " um: ", join(split_at(tip_zones[end], L, tip_gains[end]), " / ")) for L in L0s], "; "))
    let L = L0s[1]                                                # draw by draw at the shortest TF length: the first clots and the end
        firsts = [count(draws[tip_spacing][p] .< rule(L * um)) for p in 1:NDRAWS]
        ends = [round(Int, part3[(tip_zones[end], L, tip_gains[end], p)].last * 19 / 100) for p in 1:NDRAWS]
        say("  the same case with ", r1(L), " um of TF, draw by draw: first clots among all ", A3.nv, " vessels: ", join(firsts, " "))
        say("                                                 blocked in the end, of the inner 19: ", join(ends, " "))
    end
    check("with any gain the blocked share rises at least as steeply with the TF length as without it, in both zones",
          all(steepest(reach, g) >= steepest(reach, 0.0) for reach in tip_zones for g in tip_gains[2:end]))
    check("more gain never lowers the mean blocked share at any TF length",
          all(avg([part3[(reach, L, tip_gains[k], p)].last for p in 1:NDRAWS]) <= avg([part3[(reach, L, tip_gains[k + 1], p)].last for p in 1:NDRAWS]) + 1e-9
              for reach in tip_zones for L in L0s for k in 1:length(tip_gains) - 1))
    open(joinpath(OUT, "step6_tipping.csv"), "w") do io
        println(io, "zone,tf_length_start_um,gain,draw,blocked_first_pct,blocked_end_pct,rounds")
        for reach in tip_zones, L in L0s, g in tip_gains, p in 1:NDRAWS
            r = part3[(reach, L, g, p)]
            println(io, zone_name(reach), ",", L, ",", g, ",", p, ",", r.first, ",", r.last, ",", r.rounds)
        end
    end
    colors = ["#888888", "#2a78d6", "#1c5cab", "#eb6834", "#a23b10"]
    for (reach, name) in zip(tip_zones, ("own", "reach200"))
        svg_lines(joinpath(FIG, "step6_tipping_$(name).svg"),
                  [(x = L0s, y = [avg([part3[(reach, L, g, p)].last for p in 1:NDRAWS]) for L in L0s], label = g == 0 ? "no feedback" : "gain $(g)", color = colors[k]) for (k, g) in enumerate(tip_gains)];
                  xlabel = "TF length at the start (um)", ylabel = "vessels blocked in the end (%)", title = "Vessels 220 um apart, zone: $(zone_name(reach))",
                  width = 640, height = 420, xlim = (100.0, 500.0), ylim = (0.0, 100.0), legend = :bottomright)
    end
    say("")

    # -----------------------------------------------------------------------------------
    say("Part 4. One thing changed at a time (vessels 220 um apart, ", r1(L_ABSTRACT / um), " um of TF, own territory, gain 2)")
    A4 = arrays[220.0]
    d4 = draws[220.0]
    base = [part2[(220.0, nothing, 2.0, p)].last for p in 1:NDRAWS]
    say("  as in part 2: blocked in the end ", r1(avg(base)), "%")
    function run_all(f)
        res = Vector{Any}(undef, NDRAWS)
        Threads.@threads for p in 1:NDRAWS
            res[p] = f(p)
        end
        res
    end
    lev = Dict(level => run_all(p -> loop_case(A4, d4[p], A4.territory; L0 = L_ABSTRACT, gain = 2.0, level = level, P_start = first_cases[(220.0, p)].P_first)) for level in (3.5, 14.0))
    say("  TF rises below 3.5 mmHg instead of 7: ", r1(avg([r.last for r in lev[3.5]])), "%; below 14 mmHg: ", r1(avg([r.last for r in lev[14.0]])), "%")
    flow = Dict(m => (d = shear_draws(A4.nv; mean_shear = m); run_all(p -> loop_case(A4, d[p], A4.territory; L0 = L_ABSTRACT, gain = 2.0, P_start = open_field[220.0]))) for m in (100.0, 150.0))
    say("  faster flow, mean shear rate 100 1/s instead of 77: blocked at first ", r1(avg([r.first for r in flow[100.0]])), "%, in the end ", r1(avg([r.last for r in flow[100.0]])),
        "%; 150 1/s: ", r1(avg([r.first for r in flow[150.0]])), "% and ", r1(avg([r.last for r in flow[150.0]])), "%")
    more = let p2 = OxygenTissue(M0 = 2 * tissue.M0)
        run_all(p -> loop_case(A4, d4[p], A4.territory; L0 = L_ABSTRACT, gain = 2.0, p = p2))
    end
    say("  the tissue uses twice the oxygen: ", r1(avg([r.last for r in more])), "% (tissue below ", tissue.P_hypoxia, " mmHg at first ", r1(avg([r.hypoxic_first for r in more])), "%)")
    # the grid: the base case, and the case with the fewest first clots, again on cells of 2 um
    fine = let A = vessel_array(220.0; h = 2um), d = shear_draws(A.nv), dfast = shear_draws(A.nv; mean_shear = 150.0)
        (base = run_all(p -> loop_case(A, d[p], A.territory; L0 = L_ABSTRACT, gain = 2.0)), fast = run_all(p -> loop_case(A, dfast[p], A.territory; L0 = L_ABSTRACT, gain = 2.0)))
    end
    say("  grid cells of 2 um instead of 4 um: ", r1(avg([r.last for r in fine.base])), "% against ", r1(avg(base)), "%; with a mean shear rate of 150 1/s: ", r1(avg([r.last for r in fine.fast])),
        "% against ", r1(avg([r.last for r in flow[150.0]])), "%")
    check("a lower oxygen level for the rise in TF blocks fewer vessels and a higher one more",
          avg([r.last for r in lev[3.5]]) <= avg(base) <= avg([r.last for r in lev[14.0]]))
    check("vessels 220 um apart: halving the grid cells moves the blocked share in the end by less than 3 percentage points, in the base case and with fast flow",
          abs(avg([r.last for r in fine.base]) - avg(base)) < 3 && abs(avg([r.last for r in fine.fast]) - avg([r.last for r in flow[150.0]])) < 3)
    check("faster flow leaves fewer vessels blocked, at first and in the end",
          avg([r.first for r in flow[150.0]]) < avg([r.first for r in flow[100.0]]) < avg([first_cases[(220.0, p)].first for p in 1:NDRAWS]) &&
          avg([r.last for r in flow[150.0]]) < avg([r.last for r in flow[100.0]]) < avg(base))
    # the cells of step 5: 8 hours after a cluster of vessels has clotted, where is the oxygen still low, and where are the cells in the low-oxygen state?
    let geom = hex_vessels(220um; rings = 2, h = GRID)
        centre = geom.vessels[1]
        order = sortperm([hypot(v.x - centre.x, v.y - centre.y) for v in geom.vessels])
        vessels = [k in order[1:7] ? with_open(v, false) : v for (k, v) in enumerate(geom.vessels)]
        zones = vessel_zones(geom.slice, vessels; domain = geom.domain)
        G = cell_grid(geom.slice, vessels; domain = geom.domain)
        st = tissue_cells(G)
        model = CellModel()
        settle_oxygen!(st, model, tissue, G; cold = true, tol = 1e-6)
        working = [k for k in eachindex(vessels) if vessels[k].open]
        clotted = [k for k in eachindex(vessels) if !vessels[k].open]
        h_first = hypoxic_share(st.P, zones, tissue.P_hypoxia)
        advance!(st, model, tissue, G, 8 * 3600.0; dt = 300.0, oxygen_tol = 1e-4)
        h_later = hypoxic_share(st.P, zones, tissue.P_hypoxia)
        g_later = [avg(st.g[z]) for z in zones]
        say("  with the cells of step 5 (a cluster of 7 blocked vessels among 19, 220 um apart): in the territories of the 12 working vessels, ", r1(100 * avg(h_first[working])),
            "% of the tissue is below ", tissue.P_hypoxia, " mmHg at first;")
        say("    8 hours later ", r1(100 * avg(h_later[working])), "% is, and the cells in the low-oxygen state there are ", r1(100 * avg(g_later[working])), "% of the starting cells;")
        say("    in the territories of the 7 blocked vessels ", r1(100 * avg(h_later[clotted])), "% is still below ", tissue.P_hypoxia, " mmHg then")
    end
    say("")

    # -----------------------------------------------------------------------------------
    say("Part 5. The loop with the cells of step 5 in it (vessels 220 um apart, ", r1(L_ABSTRACT / um), " um of TF; rounds of 8 hours for 2 days)")
    say("  TF is set anew every 8 hours: from the cells in the low-oxygen state in a vessel's zone, or from the oxygen there at that moment")
    A5 = arrays[220.0]
    still = CellModel(use_h = 1.0, D_n = 0.0, D_h = 0.0)
    full_use = CellModel(use_h = 1.0)
    cut = CellModel()
    cases5 = [("cells keep the full oxygen use and do not move", still, :state, nothing, 2.0),
              ("cells keep the full oxygen use", full_use, :state, nothing, 2.0),
              ("cells cut their oxygen use to a fifth (step 5)", cut, :state, nothing, 2.0),
              ("the same", cut, :state, nothing, 4.0),
              ("the same", cut, :oxygen, nothing, 4.0),
              ("the same", cut, :state, 200.0, 2.0),
              ("the same", cut, :oxygen, 200.0, 2.0)]
    part5 = Dict{Tuple{Int,Int},Any}()
    let zone_lists = Dict(reach => zones_of(A5, reach) for reach in (nothing, 200.0))
        jobs = [(c, p) for c in eachindex(cases5) for p in 1:NDRAWS]
        res = Vector{Any}(undef, length(jobs))
        Threads.@threads for q in eachindex(jobs)
            c, p = jobs[q]
            _, m, measure, reach, g = cases5[c]
            o = tf_loop_cells(tissue, m, A5.geom.slice, with_shear(A5, draws[220.0][p]), rule; L0 = L_ABSTRACT, gain = g, domain = A5.geom.domain,
                              zones = zone_lists[reach], measure = measure, rounds = 6)
            res[q] = (first = 100 * count(o.first_blocked .& A5.inner) / 19, last = 100 * count(o.blocked .& A5.inner) / 19, blocked = o.blocked,
                      first_blocked = o.first_blocked, last_added = something(findlast(k -> o.history[k].blocked > o.history[k - 1].blocked, 2:length(o.history)), 0))
        end
        for (q, (c, p)) in enumerate(jobs)
            part5[(c, p)] = res[q]
        end
    end
    mean5(c) = avg([part5[(c, p)].last for p in 1:NDRAWS])
    static5(reach, g) = avg([part2[(220.0, reach, g, p)].last for p in 1:NDRAWS])
    say("    cells                                            TF follows       zone            gain   blocked in the end, %   without cells (part 2)   last clot in round")
    for (c, (name, _, measure, reach, g)) in enumerate(cases5)
        say("    ", rpad(name, 48), " ", rpad(measure == :state ? "the cell state" : "the oxygen", 16), " ", rpad(zone_name(reach), 15), " ", rpad(g, 6), " ",
            col([part5[(c, p)].last for p in 1:NDRAWS]), "    ", rpad(r1(static5(reach, g)), 24), " ", maximum(part5[(c, p)].last_added for p in 1:NDRAWS))
    end
    say("  blocked at first: ", r1(avg([part5[(1, p)].first for p in 1:NDRAWS])), "%; \"last clot in round\" is the latest round, of 6, in which any of the ", NDRAWS, " draws added a clot")
    check("cells that keep the full oxygen use and do not move give the loop of part 2 within 2 percentage points", abs(mean5(1) - static5(nothing, 2.0)) < 2)
    check("cells that move end with at least as many vessels blocked as cells that do not (full oxygen use, gain 2)", mean5(2) >= mean5(1))
    check("the cut in oxygen use leaves fewer vessels blocked (TF follows the cell state, gain 2)", mean5(3) < mean5(2))
    check("with the cut, TF that follows the oxygen of the moment blocks fewer vessels than TF that follows the cell state (gain 4)", mean5(5) < mean5(4))
    say("")

    # -----------------------------------------------------------------------------------
    say("Part 6. Pictures")
    # the draw whose final blocked share is closest to the mean (220 um, own territory, gain 2)
    pick = argmin(abs.(base .- avg(base)))
    r = part2[(220.0, nothing, 2.0, pick)]
    xs = xcenters(A4.geom.slice); ys = ycenters(A4.geom.slice)
    shown = falses(A4.geom.slice.nx, A4.geom.slice.ny); shown[A4.scored] .= true
    for (k, v) in enumerate(A4.geom.vessels)                   # the vessel cells of the scored territories belong to the picture
        A4.inner[k] && (shown .|= vessel_cells(A4.geom.slice, v))
    end
    function map_of(path, P, blocked, title)
        Z = [shown[i, j] ? P[i, j] : NaN for i in axes(P, 1), j in axes(P, 2)]
        svg_field(path, xs ./ um, ys ./ um, Z; zmax = tissue.P_blood, title = title, xlabel = "µm", ylabel = "µm", zlabel = "oxygen (mmHg)",
                  grey = shown .& (P .< tissue.P_necrosis) .& A4.geom.domain, grey_label = "below $(tissue.P_necrosis) mmHg",
                  contours = [(tissue.P_hypoxia, string(round(Int, tissue.P_hypoxia), " mmHg"), "")],
                  open_vessels = [(v.x / um, v.y / um, v.radius / um) for (k, v) in enumerate(A4.geom.vessels) if !blocked[k]],
                  closed_vessels = [(v.x / um, v.y / um, v.radius / um) for (k, v) in enumerate(A4.geom.vessels) if blocked[k]])
    end
    map_of(joinpath(FIG, "step6_map_first.svg"), r.P_first, r.first_blocked, "The first clots (no feedback yet)")
    map_of(joinpath(FIG, "step6_map_end.svg"), r.P, r.blocked, "After the loop has run (gain 2)")
    say("  draw ", pick, ", vessels 220 um apart, own territory, gain 2: blocked ", r1(r.first), "% at first and ", r1(r.last), "% in the end after ", r.rounds, r.rounds == 1 ? " round;" : " rounds;")
    say("    tissue below ", tissue.P_necrosis, " mmHg ", r1(r.label_first), "% at first and ", r1(r.label_last), "% in the end")
    svg_lines(joinpath(FIG, "step6_gain.svg"),
              [(x = vcat(0.0, gains), y = vcat(avg([first_cases[(s, p)].first for p in 1:NDRAWS]), [avg([part2[(s, nothing, g, p)].last for p in 1:NDRAWS]) for g in gains]),
                label = "$(round(Int, s)) um apart", color = c) for (s, c) in zip(spacings, ("#888888", "#2a78d6", "#1c5cab", "#eb6834"))];
              xlabel = "gain (how strongly low oxygen raises TF)", ylabel = "vessels blocked in the end (%)", title = "The loop, zone: own territory",
              width = 640, height = 420, xlim = (0.0, 4.0), ylim = (0.0, 100.0), legend = :bottomright)
    svg_lines(joinpath(FIG, "step6_gain_reach200.svg"),
              [(x = vcat(0.0, gains), y = vcat(avg([first_cases[(s, p)].first for p in 1:NDRAWS]), [avg([part2[(s, 200.0, g, p)].last for p in 1:NDRAWS]) for g in gains]),
                label = "$(round(Int, s)) um apart", color = c) for (s, c) in zip(spacings, ("#888888", "#2a78d6", "#1c5cab", "#eb6834"))];
              xlabel = "gain (how strongly low oxygen raises TF)", ylabel = "vessels blocked in the end (%)", title = "The loop, zone: within 200 um",
              width = 640, height = 420, xlim = (0.0, 4.0), ylim = (0.0, 100.0), legend = :bottomright)
    say("  wrote figures/step6_map_first.svg, step6_map_end.svg, step6_gain.svg, step6_gain_reach200.svg, step6_tipping_own.svg, step6_tipping_reach200.svg")
    say("")
end

say(count(RESULTS), " of ", length(RESULTS), " checks passed")
open(joinpath(OUT, "step6$(suffix).txt"), "w") do io
    foreach(l -> println(io, l), LINES)
end
all(RESULTS) || exit(1)
