# What scripts/rule_in_array.jl will print at 100 and 120 um apart (both sets of oxygen values, 160
# draws) and at 78 um apart with the rat-tumour oxygen values and 160 draws, worked out WITHOUT an
# oxygen solve, from the saved outputs in expected/ and from the script's own draws.
#
#     julia refs/array_fill_working/estimate.jl
#
# 1. Rebuilds the sets of blocked vessels of a run as the script forms them: the same seeded
#    generator, the same thresholds (refs/array_measured_more_draws_working/thresholds.txt, written
#    there with the script's own call) and the same array.
# 2. Checks the rebuilt sets against the saved outputs in what needs no oxygen solve.
# 3. Puts one length in place of the oxygen solve: a cell of scored tissue is counted necrotic when it
#    lies farther than R from every open vessel. For each saved output and each row of its table, R
#    is the length that reproduces the saved mean.
# 4. Tests the procedure where the answer is known: the rows at 140 um from the lengths at 78 and
#    180 um.
# 5. Estimates the rows of the five runs that have not been made, from the lengths at 78 and 140 um.
# It does not load HemoOS and takes a few seconds.
using Printf

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const EXPECTED = joinpath(ROOT, "expected")
const RULE_L = (100, 200, 400, 800)
const RULE_THR = [parse(Float64, split(l)[2]) for l in readlines(joinpath(ROOT, "refs", "array_measured_more_draws_working", "thresholds.txt"))]
const TF = (100, 200, 250, 300, 350, 400, 500, 600)
r1(x) = round(x, digits = 1)
say(a...) = println(a...)

function threshold(L)
    k = clamp(searchsortedlast(collect(RULE_L), L), 1, length(RULE_L) - 1)
    RULE_THR[k] + (RULE_THR[k + 1] - RULE_THR[k]) * (L - RULE_L[k]) / (RULE_L[k + 1] - RULE_L[k])
end

# --- the draws, as the script makes them
mutable struct Lcg; state::UInt64; end
function uniform!(g::Lcg)
    g.state = g.state * 0x5851f42d4c957f2d + 0x14057b7ef767814f
    ((g.state >> 11) + 0.5) / 9007199254740992.0
end
normal!(g::Lcg) = sqrt(-2 * log(uniform!(g))) * cos(2pi * uniform!(g))
const SIGMA = sqrt(log(1 + 0.7^2))
const MU = log(77.0) - SIGMA^2 / 2
draw_shear!(g::Lcg) = exp(MU + SIGMA * normal!(g))
function draws(n)
    g = Lcg(UInt64(20261115))
    for _ in 1:20
        uniform!(g)
    end
    [[draw_shear!(g) for _ in 1:61] for p in 1:n]
end

# --- the array in the order of hex_vessels, and the cells of scored tissue
hexdist(a, b) = max(abs(a), abs(b), abs(a + b))
function geometry(s, rings; h = 2.0)
    pos(a, b) = (s * (a + b / 2), s * b * sqrt(3) / 2)
    sites = Tuple{Int,Int}[]
    for d in 0:rings, a in -rings:rings, b in -rings:rings
        hexdist(a, b) == d && push!(sites, (a, b))
    end
    xy = [pos(a, b) for (a, b) in sites]
    inner = [hypot(x, y) <= 2.05 * s for (x, y) in xy]
    half = ceil((2 * s + s / sqrt(3) + 2 * h) / h) * h
    cells = Tuple{Float64,Float64}[]
    n = round(Int, 2 * half / h)
    for j in 1:n, i in 1:n
        x = (i - 0.5) * h - half; y = (j - 0.5) * h - half
        best = Inf; k = 0
        for (m, (px, py)) in enumerate(xy)
            d2 = (x - px)^2 + (y - py)^2
            d2 < best && (best = d2; k = m)
        end
        inner[k] && sqrt(best) > 10.0 && push!(cells, (x, y))    # tissue of a scored vessel, outside its lumen
    end
    (xy = xy, inner = inner, dist = [hypot(x - px, y - py) for (x, y) in cells, (px, py) in xy])
end

"A run without its oxygen solves: the sets, which set each draw has at each TF length, and for every set how many scored cells lie at each whole um from the nearest open vessel."
function run_of(s, n; top = 1500)
    rings = s < 160 ? 4 : 3
    nv = 1 + 3 * rings * (rings + 1)
    D = draws(n)
    sets = BitVector[]; index = Dict{BitVector,Int}()
    which = zeros(Int, n, length(TF))
    for (c, L) in enumerate(TF), p in 1:n
        b = BitVector(D[p][1:nv] .< threshold(L))
        haskey(index, b) || (push!(sets, b); index[b] = length(sets))
        which[p, c] = index[b]
    end
    geo = geometry(s, rings)
    nc = size(geo.dist, 1)
    H = zeros(Int, length(sets), top + 1)
    for (q, blocked) in enumerate(sets)
        open_ = findall(!, blocked)
        for c in 1:nc
            d = Inf
            @inbounds for k in open_
                v = geo.dist[c, k]
                v < d && (d = v)
            end
            H[q, d >= top ? top + 1 : floor(Int, d) + 1] += 1
        end
    end
    blocked_pct = [100 * count(sets[which[p, c]][geo.inner]) / 19 for p in 1:n, c in eachindex(TF)]
    (s = s, n = n, which = which, sets = sets, H = H, nc = nc, blocked_pct = blocked_pct)
end

"Necrotic share (%) of every set when each cell farther than R um from every open vessel is necrotic."
function necrotic(T, R)
    k = floor(Int, R); frac = R - k
    [100 * (sum(@view T.H[q, k + 2:end]) + (1 - frac) * T.H[q, k + 1]) / T.nc for q in axes(T.H, 1)]
end
function row(T, c, R)
    nec = necrotic(T, R)
    v = [nec[T.which[p, c]] for p in 1:T.n]
    (mean = sum(v) / T.n, any = count(>(0), v), largest = maximum(v), smallest = minimum(v))
end
"The length at which the estimated mean of row c equals `value`."
function length_for(T, c, value)
    lo, hi = 20.0, 700.0
    for _ in 1:60
        mid = (lo + hi) / 2
        row(T, c, mid).mean > value ? (lo = mid) : (hi = mid)
    end
    (lo + hi) / 2
end

# --- the saved outputs
function saved(name)
    lines = readlines(joinpath(EXPECTED, name))
    rows = NamedTuple[]
    for l in lines
        m = match(r"^\s+(\d+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+) \(([\d.]+)-([\d.]+)\)\s+([\d.]+) \(([\d.]+)-([\d.]+)\)\s+([\d.]+)\s+(\d+) of (\d+)\s*$", l)
        m === nothing && continue
        f(i) = parse(Float64, m[i])
        push!(rows, (tf = parse(Int, m[1]), blocked = f(4), mean = f(7), lo = f(8), hi = f(9), hypoxic = f(10), any = parse(Int, m[11]), n = parse(Int, m[12])))
    end
    length(rows) == 8 || error(name, ": ", length(rows), " rows read, 8 expected")
    sets = parse(Int, match(r"distinct sets of blocked vessels produced by the rule: (\d+)", join(lines, "\n"))[1])
    (rows = rows, sets = sets, name = name)
end
const FILES = Dict(
    ("default", 78, 160) => "step3_array_78_cv0.7_n160.txt", ("default", 140, 160) => "step3_array_140_cv0.7_n160.txt",
    ("default", 180, 88) => "step3_array_n88.txt",
    ("rat", 78, 16) => "step3_array_78_cv0.7_measured.txt", ("rat", 140, 160) => "step3_array_140_cv0.7_n160_measured.txt",
    ("rat", 140, 16) => "step3_array_140_cv0.7_measured.txt", ("rat", 180, 88) => "step3_array_n88_measured.txt")
const S = Dict(k => saved(v) for (k, v) in FILES)
const T = Dict((s, n) => run_of(s, n) for (s, n) in ((78, 160), (78, 16), (100, 160), (120, 160), (140, 160), (140, 16), (180, 88)))

say("1. The rebuilt sets against the saved outputs (no oxygen solve is needed for these)")
let bad = 0
    for ((kind, s, n), sv) in sort(collect(S); by = x -> (x[1][1], x[1][2], x[1][3]))
        t = T[(s, n)]
        blocked = [r1(sum(t.blocked_pct[:, c]) / n) for c in eachindex(TF)]
        ok = length(t.sets) == sv.sets && blocked == [r.blocked for r in sv.rows]
        ok || (bad += 1)
        say("   ", ok ? "same " : "DIFFERENT ", rpad(sv.name, 42), " distinct sets ", length(t.sets), ", vessels blocked ", join(blocked, ", "))
    end
    bad == 0 || error("the rebuilt sets differ from a saved output")
end

say()
say("2. The length that reproduces each saved row, um (a dash where the saved mean prints 0.0)")
const LEN = Dict{Tuple{String,Int,Int},Vector{Float64}}()
for key in sort(collect(keys(S)); by = x -> (x[1], x[2], x[3]))
    kind, s, n = key
    LEN[key] = [S[key].rows[c].mean >= 0.1 ? length_for(T[(s, n)], c, S[key].rows[c].mean) : NaN for c in eachindex(TF)]
    say("   ", rpad(string(kind, " values, ", s, " um, ", n, " draws"), 34), join((isnan(x) ? "     -" : lpad(r1(x), 6) for x in LEN[key]), " "))
end
say("   a length fitted on 16 draws against the same row with 160 draws (rat values, 140 um), um: ",
    join((isnan(a) || isnan(b) ? "-" : string(r1(a - b)) for (a, b) in zip(LEN[("rat", 140, 16)], LEN[("rat", 140, 160)])), ", "))

"Length of row c at spacing s, on the straight line through the lengths at two other spacings; rows with no length at the closer spacing take the mean step of the rows that have both."
function between(kind, c, s, near, far)
    a = LEN[near][c]; b = LEN[far][c]
    both = [k for k in eachindex(TF) if !isnan(LEN[near][k]) && !isnan(LEN[far][k])]
    step = sum(LEN[near][k] - LEN[far][k] for k in both) / length(both)
    isnan(b) && return (NaN, NaN, NaN)
    own = isnan(a) ? step : a - b
    w = (far[2] - s) / (far[2] - near[2])
    (b, b + w * own, b + own)                 # the far spacing's length, the line, the near spacing's length
end

say()
say("3. The procedure where the answer is known: the rows at 140 um from the lengths at 78 and 180 um")
const MISS = Float64[]
for kind in ("default", "rat")
    near = (kind, 78, kind == "default" ? 160 : 16); far = (kind, 180, 88)
    sv = S[(kind, 140, 160)]
    for (c, L) in enumerate(TF)
        e = between(kind, c, 140, near, far)
        if isnan(e[1])
            say("   ", rpad(kind, 8), " TF ", L, ": no length at 180 um")
            continue
        end
        v = [row(T[(140, 160)], c, R).mean for R in e]
        push!(MISS, v[2] - sv.rows[c].mean)
        say("   ", rpad(kind, 8), " TF ", rpad(L, 4), " saved ", lpad(sv.rows[c].mean, 5), "   estimate ", lpad(r1(v[2]), 5), "   (", r1(v[3]), " to ", r1(v[1]), ")   estimate minus saved ", r1(v[2] - sv.rows[c].mean),
            v[3] - 0.05 <= sv.rows[c].mean <= v[1] + 0.05 ? "" : "   OUTSIDE THE RANGE")
    end
end
say("   largest difference ", r1(maximum(abs, MISS)), ", mean of the absolute differences ", r1(sum(abs, MISS) / length(MISS)))

say()
say("4. The five runs: tissue necrotic, %, mean over 160 draws: estimate (range) [largest draw]")
const EST = Dict{Tuple{String,Int},Vector{NTuple{4,Float64}}}()
for (run, kind, s) in (("A", "default", 100), ("B", "default", 120), ("C", "rat", 100), ("D", "rat", 120))
    near = (kind, 78, kind == "default" ? 160 : 16); far = (kind, 140, 160)
    out = NTuple{4,Float64}[]
    for (c, L) in enumerate(TF)
        e = between(kind, c, s, near, far)
        if isnan(e[1])                       # no length at 140 um: the saved mean there prints 0.0, and a closer array cannot have more
            push!(out, (0.0, 0.0, 0.0, 0.0)); continue
        end
        v = [row(T[(s, 160)], c, R) for R in e]
        push!(out, (v[2].mean, v[3].mean, v[1].mean, v[2].largest))
    end
    EST[(run, s)] = out
    say("   RUN ", run, " (", kind, " values, ", s, " um): ", join((string(r1(o[1]), " (", r1(o[2]), "-", r1(o[3]), ") [", r1(o[4]), "]") for o in out), "   "))
end
# RUN E: the lengths fitted on the saved 16 draws at 78 um; rows with none take the 140 um length plus the mean step
let kind = "rat", near = ("rat", 78, 16), far = ("rat", 140, 160)
    both = [k for k in eachindex(TF) if !isnan(LEN[near][k]) && !isnan(LEN[far][k])]
    step = sum(LEN[near][k] - LEN[far][k] for k in both) / length(both)
    # four times the largest change seen at 140 um between a fit on 16 draws and a fit on 160: at 78 um
    # one or two draws carry most of each 16-draw mean, so the lengths are less sure than at 140 um
    spread = 4 * round(maximum(abs(a - b) for (a, b) in zip(LEN[("rat", 140, 16)], LEN[("rat", 140, 160)]) if !isnan(a) && !isnan(b)), digits = 1)
    out = NTuple{4,Float64}[]
    for (c, L) in enumerate(TF)
        R = isnan(LEN[near][c]) ? LEN[far][c] + step : LEN[near][c]
        v = [row(T[(78, 160)], c, x) for x in (R - spread, R, R + spread)]
        push!(out, (v[2].mean, v[3].mean, v[1].mean, v[2].largest))
    end
    EST[("E", 78)] = out
    say("   RUN E (rat values, 78 um; lengths of the 16 draws, plus and minus ", r1(spread), " um): ", join((string(r1(o[1]), " (", r1(o[2]), "-", r1(o[3]), ") [", r1(o[4]), "]") for o in out), "   "))
end

say()
say("5. The tables of the note")
cell(o) = string(r1(o[1]), " (", r1(o[2]), " to ", r1(o[3]), ")")
say("| TF length, um | saved at 78 um: necrotic, draws | RUN A, 100 um: expected | RUN B, 120 um: expected | saved at 140 um: necrotic, draws |")
say("|---|---|---|---|---|")
for (c, L) in enumerate(TF)
    a = S[("default", 78, 160)].rows[c]; b = S[("default", 140, 160)].rows[c]
    say("| ", L, " | ", a.mean, " (", a.lo, "-", a.hi, "), ", a.any, " of ", a.n, " | ", cell(EST[("A", 100)][c]), " | ", cell(EST[("B", 120)][c]), " | ", b.mean, " (", b.lo, "-", b.hi, "), ", b.any, " of ", b.n, " |")
end
say()
say("| TF length, um | saved at 78 um, 16 draws: necrotic, draws | RUN E, 78 um: expected | RUN C, 100 um: expected | RUN D, 120 um: expected | saved at 140 um: necrotic, draws |")
say("|---|---|---|---|---|---|")
for (c, L) in enumerate(TF)
    a = S[("rat", 78, 16)].rows[c]; b = S[("rat", 140, 160)].rows[c]
    say("| ", L, " | ", a.mean, " (", a.lo, "-", a.hi, "), ", a.any, " of ", a.n, " | ", cell(EST[("E", 78)][c]), " | ", cell(EST[("C", 100)][c]), " | ", cell(EST[("D", 120)][c]), " | ", b.mean, " (", b.lo, "-", b.hi, "), ", b.any, " of ", b.n, " |")
end
