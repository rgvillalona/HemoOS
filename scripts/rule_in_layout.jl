# The rule in use on vessel layouts that have the distances measured in glioblastoma tissue.
#
#   julia --project=. -t 4 scripts/rule_in_layout.jl                (12 layouts, default oxygen values)
#   julia --project=. -t 4 scripts/rule_in_layout.jl measured       (oxygen values measured in a rat tumor)
#   julia --project=. -t 4 scripts/rule_in_layout.jl default 24     (more layouts)
#   julia --project=. scripts/rule_in_layout.jl default 2 quick     (a trial: other layouts, cells of 4 um)
#   julia --project=. scripts/rule_in_layout.jl default 12 layouts  (the layouts and their distances only; no oxygen)
#
# The layouts come from a fixed seed, one after another, so asking for more layouts EXTENDS the sample:
# layouts 1 to 12 of a 24-layout run are the layouts of a 12-layout run. "quick" uses another seed, so a
# trial shows nothing of the layouts of the run. Without -t the answer is the same, only slower.
#
# The arrays of scripts/rule_in_array.jl are regular: every vessel has six neighbours at one distance.
# Tissue is not. In sections of 11 glioblastomas, Mayer et al. (Int J Oncol 2012; 41: 1260) measured
# the distance between vessels and the share of the tumor area farther than 80 and 120 um from the
# nearest vessel (their figure 5; read in refs/tissue_geometry_result.md): 123.4 um, 22.3% and 12.3%.
# No regular array has all three. The layouts built here have them, on average over the layouts: the
# vessels are placed at random outside a few vessel-free discs. The settings below were chosen so that
# the three distances come out, before any oxygen was computed on a layout (refs/layout_prediction.md).
#
# What is assumed, and where it comes from:
#   - Every vessel runs straight through the slice, as in the arrays. A section of tissue shows only the
#     vessels that cross it; a vessel just above or below it supplies tissue that looks far from any
#     vessel. The layout has no such vessel, so it is the reading "what the section shows is all there is".
#   - The shape of the gaps (discs) and their number are a choice. Nothing here was measured on a
#     glioblastoma except the three distances the layouts are made to have.
#   - Every vessel is a disc of radius 10 um. Mayer et al. also report the spread of the distance between
#     vessels inside a tumor (133.8 um); layouts of thin vessels cannot have it together with the other
#     three, and these do not (refs/layout_prediction.md, section 5).
#   - Wall shear rates, the rule and the oxygen model are those of scripts/rule_in_array.jl: log-normal
#     shear rates with mean 77 1/s and coefficient of variation 0.7, one per vessel; a vessel in which
#     coagulation starts is treated as blocked (AN ASSUMPTION: nothing here grows a clot); every vessel
#     exposes the same length of TF, which is the quantity varied; no flow network.
#
# Writes results/step3_layout.txt, step3_layout.csv, step3_layout_cases.csv, step3_layout_vessels.csv and
# figures/step3_layout_share.svg, step3_layout_curve.svg, step3_layout_map_open.svg, step3_layout_map_150.svg,
# step3_layout_map_350.svg. With arguments other than the defaults the file names carry them.
using HemoOS

const OUT = joinpath(@__DIR__, "..", "results")
const FIG = joinpath(@__DIR__, "..", "figures")
mkpath(OUT); mkpath(FIG)
const LINES = String[]
const RESULTS = Bool[]
say(s...) = (line = String(rstrip(string(s...))); println(line); push!(LINES, line); flush(stdout))    # no blanks at the end of a line
check(label, ok) = (push!(RESULTS, ok); say((ok ? "PASS  " : "FAIL  ") * label))
const um = 1e-6
r1(x) = round(x, digits = 1)
avg(v) = sum(v) / length(v)
spread(v) = string(r1(avg(v)), " (", r1(minimum(v)), "-", r1(maximum(v)), ")")

length(ARGS) <= 3 || error("at most three arguments: the oxygen values, the number of layouts, \"quick\" or \"layouts\"")
const oxygen = length(ARGS) >= 1 ? ARGS[1] : "default"          # which oxygen values: "default" or "measured"
const nlayouts = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 12
const mode = length(ARGS) >= 3 ? ARGS[3] : ""
const quick = mode == "quick"
oxygen in ("default", "measured") || error("the first argument must be \"default\" or \"measured\", not \"", oxygen, "\"")
nlayouts >= 1 || error("the second argument (layouts) must be 1 or more, not ", nlayouts)
mode in ("", "quick", "layouts") || error("the third argument can only be \"quick\" or \"layouts\", not \"", mode, "\"")
const tag = string(oxygen == "default" ? "" : string("_", oxygen), nlayouts == 12 ? "" : string("_n", nlayouts), quick ? "_quick" : "")

# --- what a layout is. Whole numbers, in um. refs/layout_working/layout.py builds the same layouts
# from the same numbers, so the two programs must agree vessel for vessel.
const SEED = quick ? UInt64(1) : UInt64(20261230)
const SIDE = 2000              # side of the slice of tissue
const STEP = 4                 # centres of vessels and of vessel-free discs lie at 4 k + 2
const MARGIN = 200             # tissue this close to the edge of the slice is a buffer and is not scored
const RADIUS = 10              # vessel radius
const CORE = 40                # no two vessel centres closer than this
const DISCS = 5                # vessel-free discs in a slice
const DISC_RADIUS = 260
const DISC_GAP = 40            # least distance between the edges of two discs
const DRAWS = 400              # vessel centres drawn, 100 per mm^2 of slice; those inside a disc are dropped
const TRIES = 200_000
const CELL = quick ? 4 : 2     # side of a grid cell
const N = SIDE ÷ CELL
const WIN = (MARGIN ÷ CELL + 1):((SIDE - MARGIN) ÷ CELL)        # the cells that are scored, each way
centre(i) = CELL * (i - 1) + CELL ÷ 2                           # 1, 3, 5, ... um for cells of 2 um
const NEAR2 = (80 + RADIUS)^2  # squared distance from a vessel centre: 80 um from its wall
const FAR2 = (120 + RADIUS)^2

const clot = SurfaceClotting()
# "measured": oxygen values measured in a rat carcinoma (Dewhirst 1992, 1994), as the APS scripts use
# them (refs/aps_notes.md, section 4). The default is 60 mmHg at the wall and 7.0 mmHg/s.
const tissue = oxygen == "measured" ? OxygenTissue(P_blood = 26.0, M0 = 10.7 * 1.06e-3) : OxygenTissue()
const slice = TissueSlice(SIDE * um, SIDE * um; h = CELL * um)
const mean_shear = 77.0        # 1/s, mean wall shear rate in human tumor vessels (Fisher et al. 2016)
const cv_shear = 0.7           # spread between vessels (assumed, as in the arrays)
const tf_lengths = (100, 150, 200, 250, 300, 350, 400, 500, 600)   # um of wall exposing TF
const ncases = length(tf_lengths)

say("HemoOS: the clotting rule on vessel layouts with the distances measured in glioblastoma tissue")
say("slice: ", SIDE, " um square on cells of ", CELL, " um; the tissue within ", MARGIN, " um of its edge is a buffer and is not scored")
say("layouts: ", nlayouts, quick ? " (a trial: these are not the layouts of the run)" : "", "; in each, ", DISCS, " vessel-free discs of radius ", DISC_RADIUS,
    " um and ", DRAWS, " vessel draws; vessels of radius ", RADIUS, " um, no two closer than ", CORE, " um")
say("wall shear rates: log-normal, mean ", mean_shear, " 1/s, coefficient of variation ", cv_shear, ", one per vessel")
oxygen == "measured" &&
    say("oxygen: values measured in a rat carcinoma, ", tissue.P_blood, " mmHg at the wall of an open vessel, ",
        round(tissue.M0 / tissue.alpha, digits = 1), " mmHg/s consumed (Dewhirst 1992, 1994)")
println("(running on ", Threads.nthreads(), " threads)")
say("")

# --- 1. the generator of scripts/rule_in_array.jl, written out so that every machine draws the same numbers
mutable struct Lcg; state::UInt64; end
function uniform!(g::Lcg)
    g.state = g.state * 0x5851f42d4c957f2d + 0x14057b7ef767814f
    ((g.state >> 11) + 0.5) / 9007199254740992.0           # in (0, 1)
end
below!(g::Lcg, n::Integer) = floor(Int, uniform!(g) * n)   # a whole number from 0 to n - 1
normal!(g::Lcg) = sqrt(-2 * log(uniform!(g))) * cos(2pi * uniform!(g))
const sigma = sqrt(log(1 + cv_shear^2))
const mu = log(mean_shear) - sigma^2 / 2
draw_shear!(g::Lcg) = exp(mu + sigma * normal!(g))
function normal_cdf(z)                                     # Abramowitz and Stegun 26.2.17, error below 1e-7
    t = 1 / (1 + 0.2316419 * abs(z))
    tail = exp(-z^2 / 2) / sqrt(2pi) * t * (0.319381530 + t * (-0.356563782 + t * (1.781477937 + t * (-1.821255978 + t * 1.330274429))))
    z >= 0 ? 1 - tail : tail
end
share_below(shear) = normal_cdf((log(shear) - mu) / sigma)

# --- 2. a layout: the discs, then the vessels, then one shear rate per vessel, all from the one stream
struct Layout
    discs::Vector{Tuple{Int,Int}}
    vessels::Vector{Tuple{Int,Int}}
    shear::Vector{Float64}
end
function build!(g::Lcg)
    n = SIDE ÷ STEP
    lo = 3                                                 # a vessel lies whole inside the slice
    span = n - 2 * lo
    discs = Tuple{Int,Int}[]
    apart2 = (2 * DISC_RADIUS + DISC_GAP)^2
    tries = 0
    while length(discs) < DISCS
        (tries += 1) > TRIES && error("the vessel-free discs could not be placed")
        x = STEP * below!(g, n) + 2
        y = STEP * below!(g, n) + 2
        all((x - a)^2 + (y - b)^2 >= apart2 for (a, b) in discs) && push!(discs, (x, y))
    end
    vessels = Tuple{Int,Int}[]
    made = 0
    tries = 0
    while made < DRAWS
        (tries += 1) > TRIES && error("the vessels could not be placed")
        x = STEP * (lo + below!(g, span)) + 2
        y = STEP * (lo + below!(g, span)) + 2
        any((x - a)^2 + (y - b)^2 < CORE^2 for (a, b) in vessels) && continue        # too close: drawn again, not counted
        made += 1
        any((x - a)^2 + (y - b)^2 <= DISC_RADIUS^2 for (a, b) in discs) && continue  # inside a disc: dropped
        push!(vessels, (x, y))
    end
    Layout(discs, vessels, [draw_shear!(g) for _ in vessels])
end
scored_vessel(v) = MARGIN < v[1] < SIDE - MARGIN && MARGIN < v[2] < SIDE - MARGIN

# squared distance (um^2, whole numbers) from every cell centre to the nearest of `points`, and which
# point that is (the first one, where two are equally near)
function nearest(points::Vector{Tuple{Int,Int}})
    d2 = fill(typemax(Int32), N, N)
    owner = zeros(Int32, N, N)
    @inbounds for (k, (vx, vy)) in enumerate(points)
        for j in 1:N
            dy2 = (centre(j) - vy)^2
            for i in 1:N
                d = (centre(i) - vx)^2 + dy2
                if d < d2[i, j]
                    d2[i, j] = d
                    owner[i, j] = k
                end
            end
        end
    end
    (d2, owner)
end
# the scored cells farther than 80 um and than 120 um from the wall of the nearest of `points`
function beyond(d2::Matrix{Int32})
    b80 = 0; b120 = 0
    @inbounds for j in WIN, i in WIN
        d2[i, j] > NEAR2 && (b80 += 1)
        d2[i, j] > FAR2 && (b120 += 1)
    end
    (b80, b120)
end
# the distances of Mayer et al. on one layout
function distances(lay::Layout)
    d2, owner = nearest(lay.vessels)
    b80, b120 = beyond(d2)
    territory = zeros(Int, length(lay.vessels)); lumen = zeros(Int, length(lay.vessels))
    @inbounds for j in 1:N, i in 1:N
        territory[owner[i, j]] += 1
        d2[i, j] <= RADIUS^2 && (lumen[owner[i, j]] += 1)
    end
    # distance between vessels: the diameter of the circle with the area of the tissue nearest to the vessel
    icd = [2 * sqrt((territory[k] - lumen[k]) * CELL^2 / pi) for k in eachindex(lay.vessels) if scored_vessel(lay.vessels[k])]
    m = avg(icd)
    cls = zeros(UInt8, N, N)          # 0 not scored; 1 within 80 um of a vessel wall; 2 from 80 to 120 um; 3 beyond 120 um
    @inbounds for j in WIN, i in WIN
        cls[i, j] = d2[i, j] > FAR2 ? 3 : d2[i, j] > NEAR2 ? 2 : 1
    end
    (cls = cls, beyond80 = b80, beyond120 = b120, icd_mean = m, icd_sd = sqrt(sum((icd .- m) .^ 2) / (length(icd) - 1)),
     scored = count(scored_vessel, lay.vessels), lumen = extrema(lumen))
end

# --- 3. the layouts of the run and their distances
const generator = Lcg(SEED)
for _ in 1:20
    uniform!(generator)               # discard the first few values after the seed
end
const layouts = [build!(generator) for _ in 1:nlayouts]
const geo = [distances(lay) for lay in layouts]
const wincells = length(WIN)^2

say("Part 1. The layouts, and the same distances measured in tissue")
say("  layout  vessels  scored  per mm2  area beyond 80 um   area beyond 120 um   distance between vessels, um")
say("                                    of a vessel, %      of a vessel, %       mean      SD")
dens = [1e6 * q.scored / (SIDE - 2 * MARGIN)^2 for q in geo]
dlf80 = [100 * q.beyond80 / wincells for q in geo]
dlf120 = [100 * q.beyond120 / wincells for q in geo]
for (p, (lay, q)) in enumerate(zip(layouts, geo))
    say("  ", rpad(p, 7), " ", rpad(length(lay.vessels), 8), " ", rpad(q.scored, 7), " ", rpad(r1(dens[p]), 8), " ", rpad(r1(dlf80[p]), 19), " ",
        rpad(r1(dlf120[p]), 20), " ", rpad(r1(q.icd_mean), 9), " ", r1(q.icd_sd))
end
say("  mean                     ", rpad(r1(avg(dens)), 8), " ", rpad(r1(avg(dlf80)), 19), " ", rpad(r1(avg(dlf120)), 20), " ",
    rpad(r1(avg([q.icd_mean for q in geo])), 9), " ", r1(avg([q.icd_sd for q in geo])))
say("  lowest                   ", rpad(r1(minimum(dens)), 8), " ", rpad(r1(minimum(dlf80)), 19), " ", rpad(r1(minimum(dlf120)), 20), " ",
    rpad(r1(minimum(q.icd_mean for q in geo)), 9), " ", r1(minimum(q.icd_sd for q in geo)))
say("  highest                  ", rpad(r1(maximum(dens)), 8), " ", rpad(r1(maximum(dlf80)), 19), " ", rpad(r1(maximum(dlf120)), 20), " ",
    rpad(r1(maximum(q.icd_mean for q in geo)), 9), " ", r1(maximum(q.icd_sd for q in geo)))
say("  tissue                            22.3                12.3                 123.4     133.8")
say("  (tissue: the line of the box in figure 5 of Mayer et al. 2012, 11 glioblastomas; boxes 16.2 to 34.2, 7.2 to 18.1, 109.5 to 153.3)")
check("every vessel is the same set of grid cells", all(q.lumen[1] == q.lumen[2] for q in geo) && length(unique(q.lumen for q in geo)) == 1)
check("no two vessels are closer than $(CORE) um and none lies in a vessel-free disc",
      all(all((a[1] - b[1])^2 + (a[2] - b[2])^2 >= CORE^2 for (i, a) in enumerate(lay.vessels) for b in lay.vessels[i + 1:end]) &&
          all((v[1] - d[1])^2 + (v[2] - d[2])^2 > DISC_RADIUS^2 for v in lay.vessels for d in lay.discs) for lay in layouts))
let all_shear = reduce(vcat, [lay.shear for lay in layouts])
    m = avg(all_shear); sd = sqrt(sum((all_shear .- m) .^ 2) / (length(all_shear) - 1))
    say("the ", length(all_shear), " shear rates drawn: mean ", r1(m), " 1/s, coefficient of variation ", round(sd / m, digits = 2),
        ", range ", r1(minimum(all_shear)), " to ", r1(maximum(all_shear)), " 1/s; ", sum(q.scored for q in geo), " of the vessels are scored")
end

if mode == "layouts"
    say("")
    say("layouts only: nothing was solved and nothing was written")
    exit(0)
end

# --- 4. the rule: threshold shear rate against TF length, exactly as in scripts/rule_in_array.jl
say("")
const rule_lengths = (100, 200, 400, 800)
say("the rule (Step 2 surface model, channel ", r1(2.0 * RADIUS), " um tall): coagulation starts below")
const rule_thr = Float64[]
for L in rule_lengths
    t = switch_shear(clot, L * um; lo = 2.0, hi = 2000.0, tol = 0.002, H = 2 * RADIUS * um, dy = min(2e-6, RADIUS * um / 10))
    push!(rule_thr, t.gamma_crit)
    say("  TF length ", rpad(L, 4), " um: ", r1(t.gamma_crit), " 1/s")
end
# straight lines between the computed points
function threshold(L)
    k = clamp(searchsortedlast(collect(rule_lengths), L), 1, length(rule_lengths) - 1)
    rule_thr[k] + (rule_thr[k + 1] - rule_thr[k]) * (L - rule_lengths[k]) / (rule_lengths[k + 1] - rule_lengths[k])
end
check("the threshold is found at every TF length and rises with it", all(isfinite, rule_thr) && all(diff(rule_thr) .> 0))

# --- 5. oxygen for one layout with a given set of blocked vessels
# counts over the scored tissue, by distance class (1, 2, 3 as in `cls`); `base` is the necrotic tissue
# with every vessel open, so that what clotting adds can be counted
function tally(tis::BitMatrix, nec::BitMatrix, hyp::BitMatrix, cls::Matrix{UInt8}, base::Union{BitMatrix,Nothing})
    nt = zeros(Int, 3); nn = zeros(Int, 3); nh = zeros(Int, 3); na = zeros(Int, 3)
    @inbounds for j in WIN, i in WIN
        tis[i, j] || continue
        c = cls[i, j]
        nt[c] += 1
        if nec[i, j]
            nn[c] += 1
            (base !== nothing && !base[i, j]) && (na[c] += 1)
        end
        hyp[i, j] && (nh[c] += 1)
    end
    (nt, nn, nh, na)
end
vessels_of(lay::Layout, blocked) = [MicroVessel(x = v[1] * um, y = v[2] * um, radius = RADIUS * um, open = !blocked[k], shear = lay.shear[k])
                                    for (k, v) in enumerate(lay.vessels)]
function solve_case(lay::Layout, cls::Matrix{UInt8}, blocked::BitVector, base::Union{BitMatrix,Nothing})
    f = oxygen_field(tissue, slice, vessels_of(lay, blocked); tol = 1e-7)
    st = tissue_state(tissue, slice, f)
    nt, nn, nh, na = tally(f.tissue, st.necrotic, st.hypoxic, cls, base)
    b80, b120 = beyond(nearest(lay.vessels[.!blocked])[1])      # distances to the nearest OPEN vessel
    (tissue = nt, necrotic = nn, hypoxic = nh, added = na, beyond80 = b80, beyond120 = b120, converged = f.converged,
     balance = f.supply / f.demand - 1, sources = count(f.source), mask = base === nothing ? st.necrotic : nothing,
     blocked = count(blocked), blocked_scored = count(k -> blocked[k] && scored_vessel(lay.vessels[k]), eachindex(blocked)))
end

say("")
say("Part 2. Every vessel open")
const open_case = Vector{Any}(undef, nlayouts)
Threads.@threads for p in 1:nlayouts
    open_case[p] = solve_case(layouts[p], geo[p].cls, falses(length(layouts[p].vessels)), nothing)
end
pct(a, b) = 100 * sum(a) / sum(b)
say("  layout  tissue necrotic  tissue hypoxic   necrotic, % of the tissue that lies               hypoxic, % of the same")
say("          %                %                within 80 um   80 to 120 um   beyond 120 um       within 80 um   80 to 120 um   beyond 120 um")
say("                                            of a vessel")
for (p, o) in enumerate(open_case)
    say("  ", rpad(p, 7), " ", rpad(r1(pct(o.necrotic, o.tissue)), 16), " ", rpad(r1(pct(o.hypoxic, o.tissue)), 16), " ",
        rpad(r1(pct(o.necrotic[1], o.tissue[1])), 14), " ", rpad(r1(pct(o.necrotic[2], max(o.tissue[2], 1))), 14), " ", rpad(r1(pct(o.necrotic[3], max(o.tissue[3], 1))), 19), " ",
        rpad(r1(pct(o.hypoxic[1], o.tissue[1])), 14), " ", rpad(r1(pct(o.hypoxic[2], max(o.tissue[2], 1))), 14), " ", r1(pct(o.hypoxic[3], max(o.tissue[3], 1))))
end
open_nec = [pct(o.necrotic, o.tissue) for o in open_case]
open_hyp = [pct(o.hypoxic, o.tissue) for o in open_case]
pooled(field, c) = pct([getfield(o, field)[c] for o in open_case], [o.tissue[c] for o in open_case])
say("  all     ", rpad(spread(open_nec), 16), " ", rpad(spread(open_hyp), 16))
say("  the layouts taken together:               ", rpad(r1(pooled(:necrotic, 1)), 14), " ", rpad(r1(pooled(:necrotic, 2)), 14), " ", rpad(r1(pooled(:necrotic, 3)), 19), " ",
    rpad(r1(pooled(:hypoxic, 1)), 14), " ", rpad(r1(pooled(:hypoxic, 2)), 14), " ", r1(pooled(:hypoxic, 3)))
say("with every vessel open, ", r1(avg(open_nec)), "% of the scored tissue is necrotic (below ", tissue.P_necrosis, " mmHg) and ", r1(avg(open_hyp)),
    "% hypoxic (from ", tissue.P_necrosis, " to ", tissue.P_hypoxia, " mmHg), on average over the layouts")
println("  (every vessel open: done)")

# --- 6. the scan over TF length
const cases = Matrix{Any}(undef, nlayouts, ncases)
for p in 1:nlayouts
    lay = layouts[p]
    Threads.@threads for c in 1:ncases
        cases[p, c] = solve_case(lay, geo[p].cls, BitVector(lay.shear .< threshold(tf_lengths[c])), open_case[p].mask)
    end
    println("  (layout ", p, " of ", nlayouts, ": done)")
end
blocked_pct = [100 * cases[p, c].blocked_scored / geo[p].scored for p in 1:nlayouts, c in 1:ncases]
necrotic_pct = [pct(cases[p, c].necrotic, cases[p, c].tissue) for p in 1:nlayouts, c in 1:ncases]
hypoxic_pct = [pct(cases[p, c].hypoxic, cases[p, c].tissue) for p in 1:nlayouts, c in 1:ncases]
added_pct = [pct(cases[p, c].added, cases[p, c].tissue) for p in 1:nlayouts, c in 1:ncases]
open80_pct = [100 * cases[p, c].beyond80 / wincells for p in 1:nlayouts, c in 1:ncases]
open120_pct = [100 * cases[p, c].beyond120 / wincells for p in 1:nlayouts, c in 1:ncases]

say("")
say("Part 3. The rule applied to every vessel: mean over the ", nlayouts, " layouts (lowest-highest)")
say("  TF length  threshold  expected share   vessels blocked        tissue necrotic        of it, added           tissue hypoxic")
say("  um         1/s        below it, %      % of those scored      % of scored tissue     by clotting            %")
rows = Vector{Vector{Float64}}()
for (c, L) in enumerate(tf_lengths)
    thr = threshold(L)
    b = blocked_pct[:, c]; n = necrotic_pct[:, c]; a = added_pct[:, c]; hy = hypoxic_pct[:, c]
    say("  ", rpad(L, 10), " ", rpad(r1(thr), 10), " ", rpad(r1(100 * share_below(thr)), 16), " ", rpad(spread(b), 22), " ", rpad(spread(n), 22), " ",
        rpad(spread(a), 22), " ", spread(hy))
    push!(rows, [L, thr, 100 * share_below(thr), avg(b), minimum(b), maximum(b), avg(n), minimum(n), maximum(n), avg(a), minimum(a), maximum(a),
                 avg(hy), avg(open80_pct[:, c]), avg(open120_pct[:, c])])
end
say("  (with every vessel open: tissue necrotic ", spread(open_nec), ", tissue hypoxic ", spread(open_hyp), ")")

say("")
say("layout by layout: vessels blocked, % of those scored")
say("  layout  ", join([rpad(L, 6) for L in tf_lengths], " "))
for p in 1:nlayouts
    say("  ", rpad(p, 7), " ", join([rpad(r1(blocked_pct[p, c]), 6) for c in 1:ncases], " "))
end
say("layout by layout: tissue necrotic, % of the scored tissue")
say("  layout  open   ", join([rpad(L, 6) for L in tf_lengths], " "))
for p in 1:nlayouts
    say("  ", rpad(p, 7), " ", rpad(r1(open_nec[p]), 6), " ", join([rpad(r1(necrotic_pct[p, c]), 6) for c in 1:ncases], " "))
end

say("")
say("Part 4. What a section cannot show, and where clotting kills")
say("A section shows every vessel, clotted or not. The area farther than 80 um and than 120 um from a vessel that is OPEN:")
say("  TF length  vessels blocked   area beyond 80 um of      area beyond 120 um of     of the tissue killed by clotting, the share that lay")
say("  um         %                 an open vessel, %         an open vessel, %         within 80 um   80 to 120 um   beyond 120 um   of a vessel, %")
say("  none       0.0               ", rpad(spread(dlf80), 25), " ", spread(dlf120))
for (c, L) in enumerate(tf_lengths)
    tot = sum(sum(cases[p, c].added) for p in 1:nlayouts)
    part(k) = tot == 0 ? "-" : string(r1(100 * sum(cases[p, c].added[k] for p in 1:nlayouts) / tot))
    say("  ", rpad(L, 10), " ", rpad(r1(avg(blocked_pct[:, c])), 17), " ", rpad(spread(open80_pct[:, c]), 25), " ", rpad(spread(open120_pct[:, c]), 25), " ",
        rpad(part(1), 14), " ", rpad(part(2), 14), " ", part(3))
end

# --- 7. checks
everything = vcat(open_case, vec(cases))
check("every oxygen solve converged", all(r.converged for r in everything))
check("the oxygen leaving the vessels is the oxygen consumed, to one part in a million", all(abs(r.balance) < 1e-6 for r in everything))
check("every open vessel supplies from the same number of grid cells",
      all(open_case[p].sources == geo[p].lumen[1] * length(layouts[p].vessels) for p in 1:nlayouts) &&
      all(cases[p, c].sources == geo[p].lumen[1] * (length(layouts[p].vessels) - cases[p, c].blocked) for p in 1:nlayouts, c in 1:ncases))
check("a longer TF patch never blocks fewer vessels", all(cases[p, c].blocked >= cases[p, c - 1].blocked for p in 1:nlayouts, c in 2:ncases))
check("blocking more vessels never reduces necrosis",
      all(sum(cases[p, 1].necrotic) >= sum(open_case[p].necrotic) for p in 1:nlayouts) &&
      all(sum(cases[p, c].necrotic) >= sum(cases[p, c - 1].necrotic) for p in 1:nlayouts, c in 2:ncases))
check("with every vessel open the area beyond 80 and 120 um of an open vessel is the area of Part 1",
      all(open_case[p].beyond80 == geo[p].beyond80 && open_case[p].beyond120 == geo[p].beyond120 for p in 1:nlayouts))
# the share of the scored vessels that clotted against the exact share of the distribution: within three
# standard errors of a sample of that many independent vessels, at every TF length
let nscored = sum(q.scored for q in geo)
    got(c) = 100 * sum(cases[p, c].blocked_scored for p in 1:nlayouts) / nscored
    check("the clotted share of the scored vessels agrees with the distribution at every TF length",
          all(abs(got(c) - rows[c][3]) <= 300 * sqrt(max(rows[c][3] / 100 * (1 - rows[c][3] / 100), 1e-4) / nscored) for c in 1:ncases))
end

# --- 8. tables
open(joinpath(OUT, "step3_layout$(tag).csv"), "w") do io
    println(io, "tf_length_um,threshold_per_s,expected_share_below_pct,blocked_mean_pct,blocked_min_pct,blocked_max_pct,necrotic_mean_pct,necrotic_min_pct,necrotic_max_pct,",
            "added_mean_pct,added_min_pct,added_max_pct,hypoxic_mean_pct,beyond80_of_open_mean_pct,beyond120_of_open_mean_pct")
    foreach(r -> println(io, join(r, ",")), rows)
end
open(joinpath(OUT, "step3_layout_cases$(tag).csv"), "w") do io
    println(io, "layout,tf_length_um,vessels,scored_vessels,blocked,blocked_scored,scored_cells,beyond80_of_open_cells,beyond120_of_open_cells,",
            "tissue_within80,tissue_80to120,tissue_beyond120,necrotic_within80,necrotic_80to120,necrotic_beyond120,",
            "hypoxic_within80,hypoxic_80to120,hypoxic_beyond120,added_within80,added_80to120,added_beyond120")
    for p in 1:nlayouts, c in 0:ncases
        r = c == 0 ? open_case[p] : cases[p, c]
        println(io, join(vcat([p, c == 0 ? 0 : tf_lengths[c], length(layouts[p].vessels), geo[p].scored, r.blocked, r.blocked_scored, wincells, r.beyond80, r.beyond120],
                              r.tissue, r.necrotic, r.hypoxic, r.added), ","))
    end
end
open(joinpath(OUT, "step3_layout_vessels$(tag).csv"), "w") do io
    println(io, "layout,kind,x_um,y_um,scored,shear_per_s")
    for (p, lay) in enumerate(layouts)
        foreach(d -> println(io, p, ",disc,", d[1], ",", d[2], ",,"), lay.discs)
        foreach(k -> println(io, p, ",vessel,", lay.vessels[k][1], ",", lay.vessels[k][2], ",", scored_vessel(lay.vessels[k]) ? 1 : 0, ",", lay.shear[k]), eachindex(lay.vessels))
    end
end

# --- 9. figures
svg_lines(joinpath(FIG, "step3_layout_curve$(tag).svg"),
          [(x = [r[1] for r in rows], y = [r[4] for r in rows], label = "vessels clotted (%)", color = "#2a78d6", marker = true),
           (x = [r[1] for r in rows], y = [r[7] for r in rows], label = "tissue necrotic (%)", color = "#eb6834", marker = true)];
          xlabel = "length of vessel wall exposing tissue factor (µm)", ylabel = "% (mean of $(nlayouts) layouts)",
          title = "The rule on layouts with the distances of glioblastoma", width = 520, height = 380, xlim = (0.0, 650.0), ylim = (0.0, 105.0), legend = :topleft)
svg_lines(joinpath(FIG, "step3_layout_share$(tag).svg"),
          [(x = [0.0, 100.0], y = [0.0, 100.0], label = "necrosis = share clotted", color = "#888888", dash = "6,4"),
           (x = vcat(zeros(nlayouts), vec(blocked_pct)), y = vcat(open_nec, vec(necrotic_pct)), label = "one layout at one TF length", color = "#eb6834", marker = true, line = false, fill = "none"),
           (x = vcat(0.0, [r[4] for r in rows]), y = vcat(avg(open_nec), [r[7] for r in rows]), label = "mean of the layouts", color = "#2a78d6", marker = true)];
          xlabel = "vessels clotted (% of those scored)", ylabel = "tissue necrotic (%)",
          title = "Necrosis against the share of vessels clotted", width = 520, height = 380, xlim = (0.0, 102.0), ylim = (0.0, 102.0), legend = :topleft)

# maps of the layout whose necrosis at a TF length of 350 um is nearest the mean; only the scored tissue is shown
let c350 = findfirst(==(350), tf_lengths), c150 = findfirst(==(150), tf_lengths)
    p = argmin(abs.(necrotic_pct[:, c350] .- avg(necrotic_pct[:, c350])))
    lay = layouts[p]
    b = CELL == 2 ? 2 : 1                                       # drawn on cells of 4 um
    m = length(WIN) ÷ b
    xs = [centre(first(WIN) + b * (i - 1)) + (b - 1) * CELL / 2 for i in 1:m]
    sets = [("open", falses(length(lay.vessels)), "Every vessel open"),
            ("150", BitVector(lay.shear .< threshold(150)), "Clotted where shear rate is below $(round(Int, threshold(150))) s⁻¹"),
            ("350", BitVector(lay.shear .< threshold(350)), "Clotted where shear rate is below $(round(Int, threshold(350))) s⁻¹")]
    fields = Vector{Any}(undef, length(sets))
    Threads.@threads for q in eachindex(sets)
        fields[q] = oxygen_field(tissue, slice, vessels_of(lay, sets[q][2]); tol = 1e-7).P
    end
    for (q, (name, blocked, title)) in enumerate(sets)
        P = fields[q]
        Z = [sum(P[first(WIN) + b * (i - 1) + di, first(WIN) + b * (j - 1) + dj] for di in 0:b - 1, dj in 0:b - 1) / b^2 for i in 1:m, j in 1:m]
        svg_field(joinpath(FIG, "step3_layout_map_$(name)$(tag).svg"), xs, xs, Z; zmax = tissue.P_blood, title = title, xlabel = "µm", ylabel = "µm",
                  zlabel = "oxygen (mmHg)", grey = Z .< tissue.P_necrosis, grey_label = "necrotic",
                  contours = [(tissue.P_hypoxia, string(round(Int, tissue.P_hypoxia), " mmHg"), "")],
                  open_vessels = [(v[1], v[2], RADIUS) for (k, v) in enumerate(lay.vessels) if scored_vessel(v) && !blocked[k]],
                  closed_vessels = [(v[1], v[2], RADIUS) for (k, v) in enumerate(lay.vessels) if scored_vessel(v) && blocked[k]],
                  width = 900, height = 760)
    end
    say("")
    say("maps: layout ", p, ", with every vessel open (", r1(open_nec[p]), "% of the scored tissue necrotic), at a TF length of 150 um (",
        cases[p, c150].blocked_scored, " of the ", geo[p].scored, " scored vessels blocked, ", r1(necrotic_pct[p, c150]), "%) and of 350 um (",
        cases[p, c350].blocked_scored, " blocked, ", r1(necrotic_pct[p, c350]), "%)")
end
say("wrote results/step3_layout$(tag).txt, step3_layout$(tag).csv, step3_layout_cases$(tag).csv, step3_layout_vessels$(tag).csv")
say("wrote figures/step3_layout_curve$(tag).svg, step3_layout_share$(tag).svg, step3_layout_map_open$(tag).svg, step3_layout_map_150$(tag).svg, step3_layout_map_350$(tag).svg")
say("")
say(count(RESULTS), " of ", length(RESULTS), " checks passed")
open(joinpath(OUT, "step3_layout$(tag).txt"), "w") do io
    foreach(l -> println(io, l), LINES)
end
all(RESULTS) || exit(1)
