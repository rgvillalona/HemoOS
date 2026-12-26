# The rule in use: an array of vessels, each with its own wall shear rate.
#
#   julia --project=. scripts/rule_in_array.jl              (vessels 180 um apart)
#   julia --project=. scripts/rule_in_array.jl 220          (another spacing, in um)
#   julia --project=. scripts/rule_in_array.jl 180 1.0      (another spread of the shear rates)
#   julia --project=. scripts/rule_in_array.jl 140 0.7 160  (more draws of the shear rates)
#   julia --project=. scripts/rule_in_array.jl 240 0.7 16 measured   (oxygen values measured in a rat tumor)
#
# The draws come from a fixed seed, 61 values each, one draw after another, so asking for more draws
# EXTENDS the sample: draws 1 to 16 of a 160-draw run are the same draws as a 16-draw run.
#
# For a given length of vessel wall exposing tissue factor (TF), the Step 2 rule decides vessel by
# vessel whether coagulation starts: it starts where the vessel's wall shear rate is below the
# threshold for that TF length. A vessel in which it starts is treated as blocked. THIS IS AN
# ASSUMPTION: nothing here grows a clot. The oxygen model of Step 3 then gives the tissue that is left.
#
# What is assumed, and where it comes from (details in refs/step3_notes.md, section 5.5):
#   - 37 vessels on a regular lattice (61 when they are closer than 160 um); only the inner 19 are
#     scored, the outer ring (two rings below 160 um) is a buffer against the edge of the tissue.
#   - Every vessel in the array carries flow. (About half of human tumor vessels carried none in
#     Fisher et al. 2016; a vessel without flow supplies no oxygen, so it is not part of the array.)
#   - Wall shear rates are drawn from a log-normal distribution with mean 77 1/s (Fisher et al. 2016)
#     and coefficient of variation 0.7 (estimated here from their Table 1; an assumption).
#   - Every vessel exposes the same length of TF. That length is the quantity varied.
#   - Shear rates do not change when a neighbour blocks: there is no flow network here.
#
# Writes results/step3_array.txt, step3_array.csv, step3_array_patterns.csv and
# figures/step3_array_curve.svg, step3_array_share.svg, step3_array_neighbours.svg, step3_array_map.svg.
# With arguments other than the defaults the file names carry them, e.g. step3_array_220_cv0.7.txt.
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
avg(v) = sum(v) / length(v)

spacing_um = length(ARGS) >= 1 ? parse(Float64, ARGS[1]) : 180.0
cv_shear = length(ARGS) >= 2 ? parse(Float64, ARGS[2]) : 0.7     # spread between vessels (assumed)
ndraws = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 16            # independent draws of the shear rates
oxygen = length(ARGS) >= 4 ? ARGS[4] : "default"                 # which oxygen values: "default" or "measured"
ndraws >= 1 || error("the third argument (draws) must be 1 or more, not ", ndraws)
oxygen in ("default", "measured") ||
    error("the fourth argument must be \"default\" or \"measured\", not \"", oxygen, "\"")
tag = string((spacing_um == 180.0 && cv_shear == 0.7) ? "" : string("_", round(Int, spacing_um), "_cv", cv_shear),
             ndraws == 16 ? "" : string("_n", ndraws),
             oxygen == "default" ? "" : string("_", oxygen))
clot = SurfaceClotting()
# "measured": oxygen values measured in a rat carcinoma (Dewhirst 1992, 1994), as the APS scripts use
# them (refs/aps_notes.md, section 4). The default is 60 mmHg at the wall and 7.0 mmHg/s.
tissue = oxygen == "measured" ? OxygenTissue(P_blood = 26.0, M0 = 10.7 * 1.06e-3) : OxygenTissue()
radius = 10um
mean_shear = 77.0             # 1/s, mean wall shear rate in human tumor vessels (Fisher et al. 2016)
tf_lengths = (100, 200, 250, 300, 350, 400, 500, 600)    # um of wall exposing TF
rings = spacing_um < 160 ? 4 : 3          # close vessels reach farther than one ring: use two buffer rings
nv = 1 + 3 * rings * (rings + 1)          # 37 vessels with three rings, 61 with four

say("HemoOS: the clotting rule applied to every vessel of an array")
say("array: ", nv, " vessels of radius ", r1(radius / um), " um, ", r1(spacing_um), " um apart; the inner 19 are scored")
say("wall shear rates: log-normal, mean ", mean_shear, " 1/s, coefficient of variation ", cv_shear, "; ", ndraws, " independent draws")
oxygen == "measured" &&
    say("oxygen: values measured in a rat carcinoma, ", tissue.P_blood, " mmHg at the wall of an open vessel, ",
        round(tissue.M0 / tissue.alpha, digits = 1), " mmHg/s consumed (Dewhirst 1992, 1994)")
say("")

# --- 1. the rule: threshold shear rate against TF length, from the Step 2 model in a channel as tall as the vessel is wide
rule_lengths = (100, 200, 400, 800)
say("the rule (Step 2 surface model, channel ", r1(2 * radius / um), " um tall): coagulation starts below")
rule_thr = Float64[]
for L in rule_lengths
    t = switch_shear(clot, L * um; lo = 2.0, hi = 2000.0, tol = 0.002, H = 2 * radius, dy = min(2e-6, radius / 10))
    push!(rule_thr, t.gamma_crit)
    say("  TF length ", rpad(L, 4), " um: ", r1(t.gamma_crit), " 1/s")
end
# straight lines between the computed points
function threshold(L)
    k = clamp(searchsortedlast(collect(rule_lengths), L), 1, length(rule_lengths) - 1)
    rule_thr[k] + (rule_thr[k + 1] - rule_thr[k]) * (L - rule_lengths[k]) / (rule_lengths[k + 1] - rule_lengths[k])
end
check("the threshold is found at every TF length and rises with it", all(isfinite, rule_thr) && all(diff(rule_thr) .> 0))

# --- 2. shear rates: a small generator written out here, so that every machine draws the same numbers.
# One generator is started once and all the draws are taken from its single stream, so that the draws
# are independent of one another.
mutable struct Lcg; state::UInt64; end
function uniform!(g::Lcg)
    g.state = g.state * 0x5851f42d4c957f2d + 0x14057b7ef767814f
    ((g.state >> 11) + 0.5) / 9007199254740992.0           # in (0, 1)
end
normal!(g::Lcg) = sqrt(-2 * log(uniform!(g))) * cos(2pi * uniform!(g))
sigma = sqrt(log(1 + cv_shear^2))
mu = log(mean_shear) - sigma^2 / 2
draw_shear!(g::Lcg) = exp(mu + sigma * normal!(g))
# share of a log-normal population below a shear rate (normal distribution function, Abramowitz and
# Stegun 26.2.17, error below 1e-7)
function normal_cdf(z)
    t = 1 / (1 + 0.2316419 * abs(z))
    tail = exp(-z^2 / 2) / sqrt(2pi) * t * (0.319381530 + t * (-0.356563782 + t * (1.781477937 + t * (-1.821255978 + t * 1.330274429))))
    z >= 0 ? 1 - tail : tail
end
share_below(shear) = normal_cdf((log(shear) - mu) / sigma)

# 61 values per draw whatever the array, so that a vessel keeps its shear rate when the spacing changes
generator = Lcg(UInt64(20261115))
for _ in 1:20
    uniform!(generator)                   # discard the first few values after the seed
end
shear_draws = [[draw_shear!(generator) for _ in 1:61][1:nv] for p in 1:ndraws]
# the TF length at which half of the population is below the threshold (the median shear rate is exp(mu))
half_length = let lo = 100.0, hi = 1600.0
    for _ in 1:60
        mid = (lo + hi) / 2
        threshold(mid) < exp(mu) ? (lo = mid) : (hi = mid)
    end
    (lo + hi) / 2
end
let all_shear = reduce(vcat, shear_draws)
    m = avg(all_shear); sd = sqrt(sum((all_shear .- m) .^ 2) / (length(all_shear) - 1))
    say("")
    say("the ", length(all_shear), " shear rates drawn: mean ", r1(m), " 1/s, coefficient of variation ", round(sd / m, digits = 2),
        ", range ", r1(minimum(all_shear)), " to ", r1(maximum(all_shear)), " 1/s")
    say("half of such a population is below ", r1(exp(mu)), " 1/s, the threshold for a TF length of ", round(Int, half_length), " um")
end

# --- 3. geometry: which tissue belongs to which vessel
geom = hex_vessels(spacing_um * um; rings = rings, radius = radius)
length(geom.vessels) == nv || error("expected $nv vessels, found $(length(geom.vessels))")
centre = geom.vessels[1]
inner = [hypot(v.x - centre.x, v.y - centre.y) <= 2.05 * spacing_um * um for v in geom.vessels]     # the centre and two rings
count(inner) == 19 || error("expected 19 inner vessels, found $(count(inner))")
xs = xcenters(geom.slice); ys = ycenters(geom.slice)
owner = zeros(Int, geom.slice.nx, geom.slice.ny)                          # nearest vessel to each cell ("territory")
for j in eachindex(ys), i in eachindex(xs)
    geom.domain[i, j] || continue
    best = Inf
    for (k, v) in enumerate(geom.vessels)
        d2 = (xs[i] - v.x)^2 + (ys[j] - v.y)^2
        d2 < best && (best = d2; owner[i, j] = k)
    end
end
scored = [k != 0 && inner[k] for k in owner]
neighbours = [[k for k in 1:nv if k != m && hypot(geom.vessels[k].x - geom.vessels[m].x, geom.vessels[k].y - geom.vessels[m].y) < 1.2 * spacing_um * um] for m in 1:nv]
all(length(neighbours[m]) == 6 for m in 1:nv if inner[m]) || error("an inner vessel does not have six neighbours")

# --- 4. oxygen for a set of blocked vessels (solved once per distinct set)
vessels_for(blocked) = [blocked[k] ? with_open(v, false) : v for (k, v) in enumerate(geom.vessels)]
solved = NamedTuple[]
index_of = Dict{BitVector,Int}()
function oxygen_for(blocked::BitVector)
    haskey(index_of, blocked) && return solved[index_of[blocked]]
    f = oxygen_field(tissue, geom.slice, vessels_for(blocked); domain = geom.domain, tol = 1e-7)
    st = tissue_state(tissue, geom.slice, f)
    nt = zeros(Int, nv); nn = zeros(Int, nv); nh = zeros(Int, nv)          # tissue, necrotic and hypoxic cells per territory
    for j in axes(owner, 2), i in axes(owner, 1)
        k = owner[i, j]
        (k == 0 || !f.tissue[i, j]) && continue
        nt[k] += 1
        st.necrotic[i, j] && (nn[k] += 1)
        st.hypoxic[i, j] && (nh[k] += 1)
    end
    res = (blocked = copy(blocked), necrotic = sum(nn[inner]) / sum(nt[inner]), hypoxic = sum(nh[inner]) / sum(nt[inner]),
           territory = nn ./ nt, stray = sum(nn[.!blocked]), converged = f.converged)
    push!(solved, res)
    index_of[copy(blocked)] = length(solved)
    res
end

open_case = oxygen_for(falses(nv))
# With the DEFAULT oxygen values all of the tissue is supplied while every vessel is open, so any
# necrosis is the work of a blocked vessel: that is claimed, and checked. The measured values
# (26 mmHg, 10.7 mmHg/s) do not reach across the wider spacings even with every vessel open, so there
# the claim does not hold and is not checked. The share that is necrotic before anything clots is
# reported instead; the table below gives the total, which contains it.
if oxygen == "default"
    check("with no vessel blocked there is no necrosis", open_case.necrotic == 0)
else
    say("with no vessel blocked, ", r1(100 * open_case.necrotic), "% of the scored tissue is necrotic already (below ", tissue.P_necrosis, " mmHg)")
end
say("with every vessel open, ", r1(100 * open_case.hypoxic), "% of the tissue is hypoxic (below ", tissue.P_hypoxia, " mmHg)")

# --- 5. the scan over TF length
say("")
say("for each TF length: mean over the ", ndraws, " draws (range in brackets)")
say("  TF length  threshold  expected share   vessels blocked        tissue necrotic        tissue hypoxic  draws with")
say("  um         1/s        below it, %      % of the inner 19      % of scored tissue     %, mean         any necrosis")
rows = Vector{Vector{Float64}}()
blocked_pct = zeros(ndraws, length(tf_lengths))
necrotic_pct = zeros(ndraws, length(tf_lengths))
pattern = zeros(Int, ndraws, length(tf_lengths))               # which solved set each (draw, TF length) used
for (c, L) in enumerate(tf_lengths)
    thr = threshold(L)
    hyp = Float64[]
    for p in 1:ndraws
        o = oxygen_for(BitVector(shear_draws[p] .< thr))
        pattern[p, c] = index_of[o.blocked]
        blocked_pct[p, c] = 100 * count(o.blocked .& inner) / count(inner)
        necrotic_pct[p, c] = 100 * o.necrotic
        push!(hyp, 100 * o.hypoxic)
    end
    b = blocked_pct[:, c]; n = necrotic_pct[:, c]
    say("  ", rpad(L, 10), " ", rpad(r1(thr), 10), " ", rpad(r1(100 * share_below(thr)), 16), " ",
        rpad(string(r1(avg(b)), " (", r1(minimum(b)), "-", r1(maximum(b)), ")"), 22), " ",
        rpad(string(r1(avg(n)), " (", r1(minimum(n)), "-", r1(maximum(n)), ")"), 22), " ", rpad(r1(avg(hyp)), 15), " ", count(>(0), n), " of ", ndraws)
    push!(rows, [L, thr, 100 * share_below(thr), avg(b), minimum(b), maximum(b), avg(n), minimum(n), maximum(n), avg(hyp), count(>(0), n)])
end
used = sort(unique(vec(pattern)))                              # the distinct sets of blocked vessels the rule produced
say("distinct sets of blocked vessels produced by the rule: ", length(used))
check("every oxygen solve converged", all(r.converged for r in solved))
check("blocking more vessels never reduces necrosis",
      all(necrotic_pct[p, c] >= necrotic_pct[p, c - 1] - 1e-9 for p in 1:ndraws, c in 2:length(tf_lengths)))
# Claimed, and checked, for the default oxygen values only (see the open case above). With the measured
# values an open vessel may not reach the whole of its own territory; the line says how often.
if oxygen == "default"
    check("necrosis appears only in the territory of a blocked vessel, never in that of an open one", all(solved[k].stray == 0 for k in used))
else
    say("necrosis in the territory of an open vessel: in ", count(solved[k].stray > 0 for k in used), " of the ", length(used), " distinct sets")
end
# the share of the scored vessels that clotted against the exact share of the distribution: within three
# standard errors of a sample of 19 * ndraws independent vessels, at every TF length
check("the clotted share of the scored vessels agrees with the distribution at every TF length",
      all(abs(r[4] - r[3]) <= 300 * sqrt(max(r[3] / 100 * (1 - r[3] / 100), 1e-4) / (19 * ndraws)) for r in rows))

# --- 6. the same results against the share of vessels blocked: this does not depend on the TF length scale
say("")
say("necrosis against the share of vessels blocked (each distinct set counted once)")
say("  vessels blocked, % of 19   sets   tissue necrotic, % (mean and range)")
edges = (0.0, 10.0, 20.0, 30.0, 40.0, 50.0, 60.0, 80.0, 100.0)
share_x = [100 * count(solved[k].blocked .& inner) / count(inner) for k in used]
share_y = [100 * solved[k].necrotic for k in used]
for b in 1:length(edges) - 1
    sel = [i for i in eachindex(share_x) if (b == 1 ? share_x[i] >= edges[b] : share_x[i] > edges[b]) && share_x[i] <= edges[b + 1]]
    isempty(sel) && continue
    y = share_y[sel]
    say("  ", rpad(string(round(Int, edges[b]), " to ", round(Int, edges[b + 1])), 26), " ", rpad(length(sel), 6), " ",
        r1(avg(y)), " (", r1(minimum(y)), "-", r1(maximum(y)), ")")
end
# sets with 9 or 10 of the 19 scored vessels blocked: "half of the vessels clotted"
let sel = [i for i in eachindex(share_x) if 47 < share_x[i] < 53]
    if isempty(sel)
        say("no set has 9 or 10 of the 19 scored vessels blocked")
    else
        y = share_y[sel]
        say("with 9 or 10 of the 19 scored vessels blocked (", length(sel), " sets): tissue necrotic ", r1(avg(y)), "% (", r1(minimum(y)), "-", r1(maximum(y)), ")")
    end
end

# --- 7. why: a blocked vessel's own territory, against how many of its six neighbours are blocked too
say("")
say("a blocked vessel's own territory, by the number of its six neighbours that are blocked too")
say("  blocked neighbours   cases   territory necrotic, % (mean and range)   cases with any necrosis")
by_k = [Float64[] for _ in 0:6]
for k in used, m in 1:nv
    (inner[m] && solved[k].blocked[m]) || continue
    push!(by_k[count(solved[k].blocked[neighbours[m]]) + 1], 100 * solved[k].territory[m])
end
for q in 0:6
    v = by_k[q + 1]
    isempty(v) && (say("  ", rpad(q, 20), " none"); continue)
    say("  ", rpad(q, 20), " ", rpad(length(v), 7), " ", rpad(string(r1(avg(v)), " (", r1(minimum(v)), "-", r1(maximum(v)), ")"), 40), " ", count(>(0), v))
end
# Expected only where vessels are close: from about 220 um apart, blocked vessels farther away matter
# too. The 200 um limit assumes the DEFAULT oxygen values, under which an open vessel reaches across
# the gap to its blocked neighbour. The measured values (26 mmHg, 10.7 mmHg/s) shorten that reach to
# less than any spacing used here, so the claim does not hold and is not checked; the line below
# reports what happened either way.
if oxygen == "default" && spacing_um <= 200 && !isempty(by_k[1])
    check("a blocked vessel whose six neighbours are all open never causes necrosis at this spacing", maximum(by_k[1]) == 0)
end
let q = 0
    while q <= 6 && (isempty(by_k[q + 1]) || maximum(by_k[q + 1]) == 0)
        q += 1
    end
    say(q == 0 ? "at this spacing even a blocked vessel with six open neighbours loses tissue" :
        string("no necrosis in any case with fewer than ", q, " blocked neighbours"))
end

open(joinpath(OUT, "step3_array$(tag).csv"), "w") do io
    println(io, "tf_length_um,threshold_per_s,expected_share_below_pct,blocked_mean_pct,blocked_min_pct,blocked_max_pct,necrotic_mean_pct,necrotic_min_pct,necrotic_max_pct,hypoxic_mean_pct,draws_with_necrosis")
    foreach(r -> println(io, join(r, ",")), rows)
end
open(joinpath(OUT, "step3_array_patterns$(tag).csv"), "w") do io
    println(io, "draw,tf_length_um,blocked_pct_of_inner_19,necrotic_pct_of_scored_tissue")
    for p in 1:ndraws, (c, L) in enumerate(tf_lengths)
        println(io, p, ",", L, ",", blocked_pct[p, c], ",", necrotic_pct[p, c])
    end
end

# --- 8. figures
svg_lines(joinpath(FIG, "step3_array_curve$(tag).svg"),
          [(x = [r[1] for r in rows], y = [r[4] for r in rows], label = "vessels clotted (%)", color = "#2a78d6", marker = true),
           (x = [r[1] for r in rows], y = [r[7] for r in rows], label = "tissue necrotic (%)", color = "#eb6834", marker = true)];
          xlabel = "length of vessel wall exposing tissue factor (µm)", ylabel = "% (mean of $(ndraws) draws)",
          title = "The rule applied to every vessel", width = 520, height = 380, xlim = (0.0, 650.0), ylim = (0.0, 105.0), legend = :topleft)
svg_lines(joinpath(FIG, "step3_array_share$(tag).svg"),
          [(x = [0.0, 100.0], y = [0.0, 100.0], label = "necrosis = share clotted", color = "#888888", dash = "6,4"),
           (x = share_x, y = share_y, label = "one set of clotted vessels", color = "#eb6834", marker = true, line = false, fill = "none")];
          xlabel = "vessels clotted (% of 19)", ylabel = "tissue necrotic (%)",
          title = "Necrosis lags clotting", width = 520, height = 380, xlim = (0.0, 102.0), ylim = (0.0, 102.0), legend = :topleft)
let q = [k for k in 0:6 if !isempty(by_k[k + 1])]
    svg_lines(joinpath(FIG, "step3_array_neighbours$(tag).svg"),
              [(x = Float64.(q), y = [maximum(by_k[k + 1]) for k in q], label = "largest", color = "#888888", dash = "6,4"),
               (x = Float64.(q), y = [minimum(by_k[k + 1]) for k in q], label = "smallest", color = "#888888", dash = "2,4"),
               (x = Float64.(q), y = [avg(by_k[k + 1]) for k in q], label = "mean", color = "#eb6834", marker = true)];
              xlabel = "clotted neighbours of a clotted vessel (of 6)", ylabel = "its territory necrotic (%)",
              title = "Neighbours rescue a clotted vessel's tissue", width = 520, height = 380, xlim = (-0.3, 6.3), ylim = (0.0, 105.0), legend = :topleft)
end

# map: the draw closest to the mean necrosis at one TF length; only the scored tissue is shown
let L = 350
    c = findfirst(==(L), tf_lengths)
    p = argmin(abs.(necrotic_pct[:, c] .- avg(necrotic_pct[:, c])))
    blocked = solved[pattern[p, c]].blocked
    vs = vessels_for(blocked)
    f = oxygen_field(tissue, geom.slice, vs; domain = geom.domain, tol = 1e-7)
    st = tissue_state(tissue, geom.slice, f)
    P = [scored[i, j] ? f.P[i, j] : NaN for i in axes(owner, 1), j in axes(owner, 2)]
    svg_field(joinpath(FIG, "step3_array_map$(tag).svg"), xs ./ um, ys ./ um, P; zmax = tissue.P_blood,
              title = "Clotted where shear rate is below $(round(Int, threshold(L))) s⁻¹", xlabel = "µm", ylabel = "µm", zlabel = "oxygen (mmHg)",
              grey = st.necrotic .& scored, grey_label = "necrotic",
              contours = [(tissue.P_hypoxia, string(round(Int, tissue.P_hypoxia), " mmHg"), "")],
              open_vessels = [(v.x / um, v.y / um, v.radius / um) for v in vs if v.open],
              closed_vessels = [(v.x / um, v.y / um, v.radius / um) for v in vs if !v.open])
    say("")
    say("map: draw ", p, " at a TF length of ", L, " um (threshold ", r1(threshold(L)), " 1/s): ", count(blocked .& inner), " of the inner 19 vessels blocked, ",
        r1(necrotic_pct[p, c]), "% of the scored tissue necrotic; the vessels drawn outside the coloured tissue are the buffer ring")
end
say("wrote results/step3_array$(tag).txt, step3_array$(tag).csv, step3_array_patterns$(tag).csv")
say("wrote figures/step3_array_curve$(tag).svg, step3_array_share$(tag).svg, step3_array_neighbours$(tag).svg, step3_array_map$(tag).svg")
say("")
say(count(RESULTS), " of ", length(RESULTS), " checks passed")
open(joinpath(OUT, "step3_array$(tag).txt"), "w") do io
    foreach(l -> println(io, l), LINES)
end
all(RESULTS) || exit(1)
