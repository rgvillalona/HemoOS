# Step 5 in the array of Step 3: the same blocked vessels, but now the cells live, change and die.
#
#   julia --project=. -t auto scripts/cells_in_array.jl              (vessels 240 um apart, 350 um of TF)
#   julia --project=. -t auto scripts/cells_in_array.jl 140          (another spacing, in um)
#   julia --project=. -t auto scripts/cells_in_array.jl 240 350 10 4 (spacing, TF length, days, grid in um)
#
# "-t auto" lets Julia use every processor core; without it the script still runs, more slowly.
#
# The array, the shear rates and the rule are those of scripts/rule_in_array.jl: the same 16 draws,
# the same vessels blocked. Step 3 then called tissue "necrotic" wherever oxygen fell below 0.7 mmHg.
# Here every blocked set is run forward in time with the cell model of src/cells.jl, three ways:
#
#   A  the full model: low-oxygen cells switch state, use a fifth of the oxygen, move, and die in anoxia
#   B  the same, but low-oxygen cells keep using oxygen at the full rate
#   C  as B, with no movement and no growth: the cells that are short of oxygen simply die
#
# C is the closest thing to the Step 3 label with a clock added. The difference between A and B is
# the fivefold cut in oxygen use by low-oxygen cells (Martinez-Gonzalez et al. 2012, Table 1).
#
# Writes results/step5_array<tag>.txt and step5_array<tag>.csv.
using HemoOS

const OUT = joinpath(@__DIR__, "..", "results")
mkpath(OUT)
const LINES = String[]
const RESULTS = Bool[]
say(s...) = (line = string(s...); println(line); push!(LINES, line); flush(stdout))
check(label, ok) = (push!(RESULTS, ok); say((ok ? "PASS  " : "FAIL  ") * label))
const um = 1e-6
const day = 86400.0
r1(x) = round(x, digits = 1)
avg(v) = sum(v) / length(v)

spacing_um = length(ARGS) >= 1 ? parse(Float64, ARGS[1]) : 240.0
tf_um = length(ARGS) >= 2 ? parse(Float64, ARGS[2]) : 350.0
ndays = length(ARGS) >= 3 ? parse(Float64, ARGS[3]) : 10.0
h_um = length(ARGS) >= 4 ? parse(Float64, ARGS[4]) : 4.0
tag = (spacing_um == 240.0 && tf_um == 350.0 && ndays == 10.0 && h_um == 4.0) ? "" :
      string("_", round(Int, spacing_um), "_tf", round(Int, tf_um), "_d", round(Int, ndays), "_h", h_um)
cv_shear = 0.7
clot = SurfaceClotting()
tissue = OxygenTissue()
radius = 10um
mean_shear = 77.0
ndraws = 16
rings = spacing_um < 160 ? 4 : 3
nv = 1 + 3 * rings * (rings + 1)
report_days = vcat([d for d in (1.0, 2.0, 4.0, 7.0, 10.0, 14.0, 21.0) if d < ndays - 1e-9], ndays)     # the last one is the end of the run

say("HemoOS Step 5: the blocked vessels of the Step 3 array, with cells that live and die")
say("array: ", nv, " vessels of radius ", r1(radius / um), " um, ", r1(spacing_um), " um apart; the inner 19 are scored; grid ", h_um, " um")
say("TF length ", r1(tf_um), " um on every vessel; ", ndraws, " draws of the shear rates; ", r1(ndays), " days after the vessels block")
println("(running on ", Threads.nthreads(), Threads.nthreads() == 1 ? " thread; start Julia with -t auto to use every processor core)" : " threads)")
say("")

# --- the rule and the shear rates, exactly as in scripts/rule_in_array.jl
rule_lengths = (100, 200, 400, 800)
rule_thr = [switch_shear(clot, L * um; lo = 2.0, hi = 2000.0, tol = 0.002, H = 2 * radius, dy = min(2e-6, radius / 10)).gamma_crit for L in rule_lengths]
function threshold(L)
    k = clamp(searchsortedlast(collect(rule_lengths), L), 1, length(rule_lengths) - 1)
    rule_thr[k] + (rule_thr[k + 1] - rule_thr[k]) * (L - rule_lengths[k]) / (rule_lengths[k + 1] - rule_lengths[k])
end
thr = threshold(tf_um)
say("the rule: coagulation starts below ", r1(thr), " 1/s for ", r1(tf_um), " um of TF (20 um vessel)")
mutable struct Lcg; state::UInt64; end
function uniform!(g::Lcg)
    g.state = g.state * 0x5851f42d4c957f2d + 0x14057b7ef767814f
    ((g.state >> 11) + 0.5) / 9007199254740992.0
end
normal!(g::Lcg) = sqrt(-2 * log(uniform!(g))) * cos(2pi * uniform!(g))
sigma = sqrt(log(1 + cv_shear^2))
mu = log(mean_shear) - sigma^2 / 2
draw_shear!(g::Lcg) = exp(mu + sigma * normal!(g))
generator = Lcg(UInt64(20261115))
for _ in 1:20
    uniform!(generator)
end
shear_draws = [[draw_shear!(generator) for _ in 1:61][1:nv] for p in 1:ndraws]

# --- geometry
geom = hex_vessels(spacing_um * um; rings = rings, radius = radius, h = h_um * um)
length(geom.vessels) == nv || error("expected $nv vessels, found $(length(geom.vessels))")
centre = geom.vessels[1]
inner = [hypot(v.x - centre.x, v.y - centre.y) <= 2.05 * spacing_um * um for v in geom.vessels]
count(inner) == 19 || error("expected 19 inner vessels, found $(count(inner))")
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

# --- one blocked set, run forward with one variant of the cell model
variants = (("A", "full model (low-oxygen cells use a fifth of the oxygen)", CellModel()),
            ("B", "low-oxygen cells keep the full oxygen use", CellModel(use_h = 1.0)),
            ("C", "as B, no movement, no growth", CellModel(use_h = 1.0, D_n = 0.0, D_h = 0.0, tau_n = Inf, tau_h = Inf)))
function run_set(blocked::BitVector, m::CellModel)
    vs = [blocked[k] ? with_open(v, false) : v for (k, v) in enumerate(geom.vessels)]
    G = cell_grid(geom.slice, vs; domain = geom.domain)
    st = tissue_cells(G)
    settle_oxygen!(st, m, tissue, G; cold = true, tol = 1e-6)
    start = cell_summary(st, tissue, G; mask = scored)
    out = advance!(st, m, tissue, G, ndays * day; dt = 300.0, oxygen_tol = 1e-4, record_every = day / 8, mask = scored)
    at(d) = out.history[findfirst(r -> r[1] >= d * day - 1, out.history)]
    finish = cell_summary(st, tissue, G; mask = scored)           # the end state (the last row of the history is the same)
    (label = 100 * start.anoxic, low0 = 100 * start.low_oxygen,
     dead = [100 * at(d)[4] for d in report_days], dead_end = 100 * finish.dead, area_end = 100 * finish.dead_area,
     material_end = 100 * finish.dead_material, living_end = 100 * finish.living,
     hyp_end = 100 * finish.hypoxic_cells, anoxic_end = 100 * finish.anoxic,
     times = [r[1] / day for r in out.history], series = [100 * r[4] for r in out.history])
end

blocked_sets = [BitVector(shear_draws[p] .< thr) for p in 1:ndraws]
blocked_pct = [100 * count(b .& inner) / 19 for b in blocked_sets]
say("vessels blocked, % of the inner 19: mean ", r1(avg(blocked_pct)), " (", r1(minimum(blocked_pct)), "-", r1(maximum(blocked_pct)), ")")
say("")
jobs = [(p, v) for p in 1:ndraws for v in 1:length(variants)]
res = Vector{Any}(undef, length(jobs))
t0 = time()
Threads.@threads for q in eachindex(jobs)
    p, v = jobs[q]
    res[q] = run_set(blocked_sets[p], variants[v][3])
end
println("(ran ", length(jobs), " cases in ", round(Int, time() - t0), " s)")
get(p, v) = res[findfirst(==((p, v)), jobs)]

labels = [get(p, 1).label for p in 1:ndraws]
say("Step 3 label on this grid: tissue below ", tissue.P_necrosis, " mmHg at the moment the vessels block: mean ", r1(avg(labels)), "% of scored tissue (", r1(minimum(labels)), "-", r1(maximum(labels)), ")")
say("")
say("dead tissue, % of scored tissue, mean over the ", ndraws, " draws (range in brackets)")
say("  model", " " ^ 58, join([rpad(string("day ", d == round(d) ? round(Int, d) : d), 22) for d in report_days]))
means = Dict{String,Vector{Float64}}()
for (v, (key, name, _)) in enumerate(variants)
    cols = String[]
    means[key] = Float64[]
    for k in eachindex(report_days)
        x = [get(p, v).dead[k] for p in 1:ndraws]
        push!(means[key], avg(x))
        push!(cols, rpad(string(r1(avg(x)), " (", r1(minimum(x)), "-", r1(maximum(x)), ")"), 22))
    end
    say("  ", rpad(string(key, "  ", name), 63), join(cols))
end
say("")
endA = [get(p, 1).dead_end for p in 1:ndraws]; endB = [get(p, 2).dead_end for p in 1:ndraws]; endC = [get(p, 3).dead_end for p in 1:ndraws]
areaA = [get(p, 1).area_end for p in 1:ndraws]; areaB = [get(p, 2).area_end for p in 1:ndraws]; areaC = [get(p, 3).area_end for p in 1:ndraws]
matB = [get(p, 2).material_end for p in 1:ndraws]
say("after ", r1(ndays), " days: tissue where most of what is there is dead: model A ", r1(avg(areaA)), "%, model B ", r1(avg(areaB)), "%, model C ", r1(avg(areaC)), "%; the Step 3 label was ", r1(avg(labels)), "%")
say("\"dead tissue\" counts dead material up to the tissue's capacity at every point; without that limit model B holds ", r1(avg(matB)), "% (cells keep moving into the dead zone and dying there)")
say("model A at the end: the cells in the low-oxygen state are ", r1(avg([get(p, 1).hyp_end for p in 1:ndraws])), "% of the cells the scored tissue started with; tissue still below ", tissue.P_necrosis, " mmHg ", r1(avg([get(p, 1).anoxic_end for p in 1:ndraws])), "%")
# When is half of the dead tissue there? Taken on the dead tissue of all draws together, so
# that a draw with only a trace of death does not count as much as the others.
let times = get(1, 3).times
    pooled = [avg([get(p, 3).series[k] for p in 1:ndraws]) for k in eachindex(times)]
    if pooled[end] > 0
        k = findfirst(>=(pooled[end] / 2), pooled)
        t_half = k == 1 ? times[1] : times[k - 1] + (times[k] - times[k - 1]) * (pooled[end] / 2 - pooled[k - 1]) / (pooled[k] - pooled[k - 1])
        say("model C: half of the dead tissue of the ", ndraws, " draws together is there after ", round(t_half, digits = 2), " days")
    end
end
say("ratio of dead tissue, model A to the Step 3 label: ", avg(labels) > 0 ? round(avg(endA) / avg(labels), digits = 2) : NaN)


check("without movement and growth no cell is created or lost: living cells and dead material add up to 100% in every draw of model C (to 1e-7)",
      all(abs(get(p, 3).living_end + get(p, 3).material_end - 100) < 1e-7 for p in 1:ndraws))
check("without the cut in oxygen use, no movement and no growth, the dead tissue stays below the Step 3 label in every draw (to 0.01 percentage points)",
      all(endC[p] <= labels[p] + 0.01 for p in 1:ndraws))
if ndays >= 7
    check("and the tissue that is mostly dead then comes within a quarter of the label, or one percentage point, on average",
          abs(avg(areaC) - avg(labels)) <= max(0.25 * avg(labels), 1.0))
else
    say("(a run shorter than 7 days: the mostly-dead tissue is not compared with the label, dying is not over)")
end
check("with the fivefold cut in oxygen use, less tissue dies than without it, in every draw", all(endA[p] <= endB[p] + 1e-9 for p in 1:ndraws))

open(joinpath(OUT, "step5_array$(tag).csv"), "w") do io
    println(io, "draw,blocked_pct_of_inner_19,label_below_0p7_pct,", join(["dead_A_day$(d == round(d) ? round(Int, d) : d)" for d in report_days], ","), ",dead_B_end,dead_C_end,mostly_dead_A_end,mostly_dead_B_end,mostly_dead_C_end,dead_material_B_end")
    for p in 1:ndraws
        println(io, p, ",", blocked_pct[p], ",", labels[p], ",", join(get(p, 1).dead, ","), ",", endB[p], ",", endC[p], ",", areaA[p], ",", areaB[p], ",", areaC[p], ",", matB[p])
    end
end
say("wrote results/step5_array$(tag).txt and step5_array$(tag).csv")
say("")
say(count(RESULTS), " of ", length(RESULTS), " checks passed")
open(joinpath(OUT, "step5_array$(tag).txt"), "w") do io
    foreach(l -> println(io, l), LINES)
end
all(RESULTS) || exit(1)
