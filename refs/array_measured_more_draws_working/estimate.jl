# What scripts/rule_in_array.jl will print for the rat-carcinoma oxygen values with more draws, worked out
# WITHOUT an oxygen solve, from the saved outputs in expected/ and from the script's own draws.
#
#     julia --project=. refs/array_measured_more_draws_working/estimate.jl
#
# 1. Rebuilds the sets of blocked vessels of a run as the script forms them: the same seeded generator,
#    the same thresholds (thresholds.txt, written by thresholds.jl with the script's own call) and the
#    same array.
# 2. Checks the rebuilt sets against all twelve saved outputs in everything that needs no oxygen solve.
# 3. Estimates the necrosis of a set as the mean, over the 19 scored territories, of
#        T(k) for a blocked vessel,   U(k) for an open one,   k = how many of its six neighbours are blocked.
#    T is read from the neighbour table of the saved 16-draw run. U is U(0) + a k + b k^2, with U(0) the
#    saved share that is necrotic before anything clots and a, b fitted to the eight row means of that run.
# 4. The first 16 draws of a longer run are the saved 16-draw run (one generator, 61 values per draw), so
#    their rows are taken from the saved output and only the later draws are estimated.
# 5. Tests the whole procedure where the answer is known: the default oxygen values, 16 draws -> 160 or 88.
# 6. Prints the estimate for the four runs that have not been made.
using HemoOS
using Printf

const um = 1e-6
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const EXPECTED = joinpath(ROOT, "expected")
const RULE_L = (100, 200, 400, 800)
const RULE_THR = [parse(Float64, split(l)[2]) for l in readlines(joinpath(@__DIR__, "thresholds.txt"))]
const TF = (100, 200, 250, 300, 350, 400, 500, 600)
const EDGES = (0.0, 10.0, 20.0, 30.0, 40.0, 50.0, 60.0, 80.0, 100.0)
r1(x) = round(x, digits = 1)
avg(v) = sum(v) / length(v)

# ---- the script's rule, generator and array (scripts/rule_in_array.jl, sections 1 to 3)
function threshold(L)
    k = clamp(searchsortedlast(collect(RULE_L), L), 1, length(RULE_L) - 1)
    RULE_THR[k] + (RULE_THR[k + 1] - RULE_THR[k]) * (L - RULE_L[k]) / (RULE_L[k + 1] - RULE_L[k])
end
mutable struct Lcg; state::UInt64; end
function uniform!(g::Lcg)
    g.state = g.state * 0x5851f42d4c957f2d + 0x14057b7ef767814f
    ((g.state >> 11) + 0.5) / 9007199254740992.0
end
normal!(g::Lcg) = sqrt(-2 * log(uniform!(g))) * cos(2pi * uniform!(g))

"The sets of blocked vessels of one run, as the script forms them."
function structure(spacing_um, ndraws; cv_shear = 0.7, mean_shear = 77.0)
    radius = 10um
    rings = spacing_um < 160 ? 4 : 3
    nv = 1 + 3 * rings * (rings + 1)
    sigma = sqrt(log(1 + cv_shear^2)); mu = log(mean_shear) - sigma^2 / 2
    g = Lcg(UInt64(20261115))
    for _ in 1:20; uniform!(g); end
    shear = [[exp(mu + sigma * normal!(g)) for _ in 1:61][1:nv] for p in 1:ndraws]
    geom = hex_vessels(spacing_um * um; rings = rings, radius = radius)
    length(geom.vessels) == nv || error("expected $nv vessels")
    c = geom.vessels[1]
    inner = [hypot(v.x - c.x, v.y - c.y) <= 2.05 * spacing_um * um for v in geom.vessels]
    count(inner) == 19 || error("expected 19 inner vessels")
    nb = [[k for k in 1:nv if k != m && hypot(geom.vessels[k].x - geom.vessels[m].x, geom.vessels[k].y - geom.vessels[m].y) < 1.2 * spacing_um * um] for m in 1:nv]
    all(length(nb[m]) == 6 for m in 1:nv if inner[m]) || error("an inner vessel does not have six neighbours")
    sets = BitVector[]; index = Dict{BitVector,Int}()
    pattern = zeros(Int, ndraws, length(TF)); blocked_pct = zeros(ndraws, length(TF))
    for (ci, L) in enumerate(TF), p in 1:ndraws
        b = BitVector(shear[p] .< threshold(L))
        haskey(index, b) || (push!(sets, b); index[b] = length(sets))
        pattern[p, ci] = index[b]
        blocked_pct[p, ci] = 100 * count(b .& inner) / 19
    end
    all_shear = reduce(vcat, shear)
    m = avg(all_shear); sd = sqrt(sum((all_shear .- m) .^ 2) / (length(all_shear) - 1))
    drawn = string("the ", length(all_shear), " shear rates drawn: mean ", r1(m), " 1/s, coefficient of variation ", round(sd / m, digits = 2),
                   ", range ", r1(minimum(all_shear)), " to ", r1(maximum(all_shear)), " 1/s")
    (; spacing_um, ndraws, nv, inner, nb, sets, index, pattern, blocked_pct, drawn)
end

share(s, b) = 100 * count(b .& s.inner) / 19
function bin_of(x)
    for b in 1:length(EDGES) - 1
        ((b == 1 ? x >= EDGES[b] : x > EDGES[b]) && x <= EDGES[b + 1]) && return b
    end
    error("no bin for $x")
end
half(s, b) = 47 < share(s, b) < 53                      # 9 or 10 of the 19 scored vessels blocked
"Cases per number of blocked neighbours: every scored blocked vessel of every distinct set."
function cases(s, sets = s.sets)
    n = zeros(Int, 7)
    for b in sets, m in 1:s.nv
        (s.inner[m] && b[m]) || continue
        n[count(b[s.nb[m]]) + 1] += 1
    end
    n
end

# ---- a saved output
function read_saved(name)
    lines = readlines(joinpath(EXPECTED, name * ".txt"))
    rows = Vector{Vector{Float64}}(); bins = Vector{Vector{Float64}}(); neigh = Vector{Vector{Float64}}()
    nsets = 0; baseline = 0.0; drawn = ""; halfline = Float64[]; nhalf = 0
    for l in lines
        m = match(r"^\s+(\d+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+) \(([\d.]+)-([\d.]+)\)\s+([\d.]+) \(([\d.]+)-([\d.]+)\)\s+([\d.]+)\s+(\d+) of (\d+)\s*$", l)
        m !== nothing && (push!(rows, parse.(Float64, m.captures)); continue)
        m = match(r"^\s+(\d+) to (\d+)\s+(\d+)\s+([\d.]+) \(([\d.]+)-([\d.]+)\)\s*$", l)
        m !== nothing && (push!(bins, parse.(Float64, m.captures)); continue)
        m = match(r"^\s+([0-6])\s+(\d+)\s+([\d.]+) \(([\d.]+)-([\d.]+)\)\s+(\d+)\s*$", l)
        m !== nothing && (push!(neigh, parse.(Float64, m.captures)); continue)
        m = match(r"^distinct sets of blocked vessels produced by the rule: (\d+)", l)
        m !== nothing && (nsets = parse(Int, m.captures[1]); continue)
        m = match(r"^with no vessel blocked, ([\d.]+)% of the scored tissue is necrotic already", l)
        m !== nothing && (baseline = parse(Float64, m.captures[1]); continue)
        m = match(r"^with 9 or 10 of the 19 scored vessels blocked \((\d+) sets\): tissue necrotic ([\d.]+)% \(([\d.]+)-([\d.]+)\)", l)
        m !== nothing && (nhalf = parse(Int, m.captures[1]); halfline = parse.(Float64, m.captures[2:4]); continue)
        startswith(l, "the ") && occursin("shear rates drawn", l) && (drawn = l)
    end
    length(rows) == 8 && length(bins) == 8 && length(neigh) == 7 || error(name, ": not the tables expected")
    (; name, rows, bins, neigh, nsets, baseline, drawn, half = halfline, nhalf)
end

"Do the rebuilt sets agree with a saved output in everything that needs no oxygen solve?"
function agrees(s, f)
    ok = true
    note(label, good) = (good || (ok = false; println("      DIFFERS: ", label)))
    note("the line about the shear rates drawn", s.drawn == f.drawn)
    note("number of distinct sets", length(s.sets) == f.nsets)
    for (ci, row) in enumerate(f.rows)
        b = s.blocked_pct[:, ci]
        note("blocked column at $(TF[ci]) um", (r1(avg(b)), r1(minimum(b)), r1(maximum(b))) == (row[4], row[5], row[6]))
    end
    counts = zeros(Int, 8); for b in s.sets; counts[bin_of(share(s, b))] += 1; end
    note("sets per share bin", counts == [Int(b[3]) for b in f.bins])
    note("cases per number of blocked neighbours", cases(s) == [Int(n[2]) for n in f.neigh])
    note("sets with 9 or 10 blocked", count(b -> half(s, b), s.sets) == f.nhalf)
    ok
end

# ---- the estimate
"T from the saved neighbour table; U(k) = U(0) + a k + b k^2 with a, b fitted to the saved row means."
function calibrate(s, f; fit_open)
    T = [n[3] / 100 for n in f.neigh]
    u0 = f.baseline / 100
    a = 0.0; bq = 0.0
    if fit_open
        A = zeros(length(TF)); S1 = zeros(length(TF)); S2 = zeros(length(TF))
        for ci in eachindex(TF), p in 1:s.ndraws
            b = s.sets[s.pattern[p, ci]]
            for m in 1:s.nv
                s.inner[m] || continue
                k = count(b[s.nb[m]])
                if b[m]
                    A[ci] += T[k + 1] / 19 / s.ndraws
                else
                    A[ci] += u0 / 19 / s.ndraws; S1[ci] += k / 19 / s.ndraws; S2[ci] += k^2 / 19 / s.ndraws
                end
            end
        end
        y = [row[7] / 100 for row in f.rows] .- A
        M = [sum(S1 .* S1) sum(S1 .* S2); sum(S1 .* S2) sum(S2 .* S2)]
        a, bq = M \ [sum(S1 .* y), sum(S2 .* y)]
    end
    U = [clamp(u0 + a * k + bq * k^2, 0.0, 1.0) for k in 0:6]
    (; T, U, a, b = bq, u0)
end
necrosis(s, model, b) = 100 * sum(b[m] ? model.T[count(b[s.nb[m]]) + 1] : model.U[count(b[s.nb[m]]) + 1] for m in 1:s.nv if s.inner[m]) / 19

"The estimate alone, for every draw of a run (used to test it on the run it was taken from)."
function plain(s, model)
    per_set = [necrosis(s, model, b) for b in s.sets]
    [(avg(per_set[s.pattern[:, ci]]), minimum(per_set[s.pattern[:, ci]]), maximum(per_set[s.pattern[:, ci]])) for ci in eachindex(TF)]
end

"The longer run: draws 1 to 16 from the saved 16-draw output, the later draws from the estimate."
function longer(s16, f16, s, model)
    n = s.ndraws
    for p in 1:16, ci in eachindex(TF)                    # the first 16 draws are the saved run, set for set
        s.sets[s.pattern[p, ci]] == s16.sets[s16.pattern[p, ci]] || error("draw $p is not the saved draw")
    end
    per_set = [necrosis(s, model, b) for b in s.sets]
    rows = map(eachindex(TF)) do ci
        later = per_set[s.pattern[17:n, ci]]
        ((16 * f16.rows[ci][7] + sum(later)) / n, min(f16.rows[ci][8], minimum(later)), max(f16.rows[ci][9], maximum(later)))
    end
    new = [i for (i, b) in enumerate(s.sets) if !haskey(s16.index, b)]            # sets the saved run did not solve
    length(new) == length(s.sets) - length(s16.sets) || error("the saved sets are not all among the sets of the longer run")
    bins = map(1:8) do bi
        e = [per_set[i] for i in new if bin_of(share(s, s.sets[i])) == bi]
        n16 = Int(f16.bins[bi][3])
        (n16 + length(e), (n16 * f16.bins[bi][4] + sum(e; init = 0.0)) / (n16 + length(e)),
         min(f16.bins[bi][5], minimum(e; init = Inf)), max(f16.bins[bi][6], maximum(e; init = -Inf)))
    end
    e = [per_set[i] for i in new if half(s, s.sets[i])]
    halfline = (f16.nhalf + length(e), (f16.nhalf * f16.half[1] + sum(e; init = 0.0)) / (f16.nhalf + length(e)),
                min(f16.half[2], minimum(e; init = Inf)), max(f16.half[3], maximum(e; init = -Inf)))
    (; rows, bins, half = halfline)
end

function compare(label, est, f)
    println("  ", label)
    println("    TF um   estimate mean (range)        saved mean (range)          difference of the means")
    worst = 0.0; worst_end = 0.0
    for (ci, row) in enumerate(f.rows)
        d = est[ci][1] - row[7]; worst = max(worst, abs(d))
        worst_end = max(worst_end, abs(est[ci][2] - row[8]), abs(est[ci][3] - row[9]))
        @printf("    %-7d %5.1f (%5.1f-%5.1f)          %5.1f (%5.1f-%5.1f)         %+5.1f\n", TF[ci], est[ci][1], est[ci][2], est[ci][3], row[7], row[8], row[9], d)
    end
    @printf("    largest difference: %.1f in a mean, %.1f in an end of a range\n", worst, worst_end)
end

# ---------------------------------------------------------------- 1 and 2: rebuild and check
println("1. The rebuilt sets against every saved output (no oxygen solve is involved)")
runs = [("step3_array_140_cv0.7", 140, 16), ("step3_array", 180, 16), ("step3_array_220_cv0.7", 220, 16), ("step3_array_240_cv0.7", 240, 16),
        ("step3_array_140_cv0.7_n160", 140, 160), ("step3_array_n88", 180, 88), ("step3_array_220_cv0.7_n88", 220, 88), ("step3_array_240_cv0.7_n88", 240, 88),
        ("step3_array_140_cv0.7_measured", 140, 16), ("step3_array_measured", 180, 16), ("step3_array_220_cv0.7_measured", 220, 16), ("step3_array_240_cv0.7_measured", 240, 16)]
S = Dict{Tuple{Int,Int},Any}(); F = Dict{String,Any}()
allok = true
for (name, sp, n) in runs
    haskey(S, (sp, n)) || (S[(sp, n)] = structure(sp, n))
    F[name] = read_saved(name)
    ok = agrees(S[(sp, n)], F[name]); global allok &= ok
    println("   ", rpad(name, 34), ok ? "agrees: shear rates line, blocked column, sets, sets per bin, cases per neighbour count" : "DOES NOT AGREE")
end
println(allok ? "   all twelve agree" : "   NOT all agree")

# ---------------------------------------------------------------- 3 to 5: the procedure tested where the answer is known
println()
println("2. The procedure tested where the answer is known: default oxygen values, 16 draws -> 160 or 88 draws")
println("   (T from the 16-draw run; U = 0, since the saved default runs check that an open vessel's territory has no necrosis)")
for (small, big, sp, n) in [("step3_array_140_cv0.7", "step3_array_140_cv0.7_n160", 140, 160), ("step3_array", "step3_array_n88", 180, 88),
                            ("step3_array_220_cv0.7", "step3_array_220_cv0.7_n88", 220, 88), ("step3_array_240_cv0.7", "step3_array_240_cv0.7_n88", 240, 88)]
    model = calibrate(S[(sp, 16)], F[small]; fit_open = false)
    compare(string(sp, " um: the estimate alone, on the 16 draws it was taken from"), plain(S[(sp, 16)], model), F[small])
    L = longer(S[(sp, 16)], F[small], S[(sp, n)], model)
    compare(string(sp, " um: ", n, " draws, against the saved ", n, "-draw run"), L.rows, F[big])
    worstbin = maximum(abs(L.bins[bi][2] - F[big].bins[bi][4]) for bi in 1:8)
    @printf("    share bins: largest difference of a mean %.1f; 9 or 10 blocked: estimate %.1f (%.1f-%.1f), saved %.1f (%.1f-%.1f)\n",
            worstbin, L.half[2], L.half[3], L.half[4], F[big].half[1], F[big].half[2], F[big].half[3])
end

# ---------------------------------------------------------------- 6: the four runs not yet made
println()
println("3. Oxygen values measured in a rat carcinoma: the four runs not yet made")
todo = [("step3_array_140_cv0.7_measured", 140, 160, false), ("step3_array_measured", 180, 88, true),
        ("step3_array_220_cv0.7_measured", 220, 88, true), ("step3_array_240_cv0.7_measured", 240, 88, true)]
for (small, sp, n, fit_open) in todo
    s16 = S[(sp, 16)]; f16 = F[small]; s = S[(sp, n)]
    model = calibrate(s16, f16; fit_open = fit_open)
    println()
    println("  ", sp, " um: T = ", [r1(100 * t) for t in model.T], "   U = ", [round(100 * u, digits = 2) for u in model.U],
            fit_open ? @sprintf("   (U = %.1f + %.3f k + %.3f k^2)", 100 * model.u0, 100 * model.a, 100 * model.b) :
                       "   (the saved run found no necrosis in the territory of an open vessel)")
    compare(string(sp, " um: the estimate alone, on the 16 draws it was taken from"), plain(s16, model), f16)
    L = longer(s16, f16, s, model)
    println("  ", sp, " um, ", n, " draws, measured values: THE ESTIMATE")
    println("    ", s.drawn)
    println("    distinct sets: ", length(s.sets), ", of which ", length(s16.sets), " are the saved run's")
    println("    TF um   vessels blocked          tissue necrotic: mean (range)     saved with 16 draws")
    for ci in eachindex(TF)
        b = s.blocked_pct[:, ci]
        @printf("    %-7d %4.1f (%4.1f-%5.1f)        %5.1f (%5.1f-%5.1f)                 %5.1f (%5.1f-%5.1f)\n", TF[ci], avg(b), minimum(b), maximum(b),
                L.rows[ci][1], L.rows[ci][2], L.rows[ci][3], f16.rows[ci][7], f16.rows[ci][8], f16.rows[ci][9])
    end
    println("    share bin   sets   mean (range)")
    for bi in 1:8
        @printf("    %3d to %-3d  %-5d  %5.1f (%5.1f-%5.1f)\n", EDGES[bi], EDGES[bi + 1], L.bins[bi][1], L.bins[bi][2], L.bins[bi][3], L.bins[bi][4])
    end
    @printf("    with 9 or 10 of the 19 scored vessels blocked (%d sets): %.1f (%.1f-%.1f)\n", L.half[1], L.half[2], L.half[3], L.half[4])
    println("    cases per number of blocked neighbours: ", cases(s))
    println("    sets with no vessel blocked: ", count(b -> !any(b), s.sets), "; sets with every vessel blocked: ", count(all, s.sets))
end

# ---------------------------------------------------------------- what the sets alone say about "draws with any necrosis"
println()
println("4. Draws with any necrosis: counts that follow from the sets alone")
println("   scored   = draws with at least one of the 19 scored vessels blocked")
println("   adjacent = draws in which a scored blocked vessel has at least one blocked neighbour")
println("   any      = draws with any vessel of the array blocked")
function draw_counts(s)
    out = NTuple{3,Int}[]
    for ci in eachindex(TF)
        nscored = 0; nadj = 0; nany = 0
        for p in 1:s.ndraws
            b = s.sets[s.pattern[p, ci]]
            bi = [m for m in 1:s.nv if b[m] && s.inner[m]]
            isempty(bi) || (nscored += 1)
            any(count(b[s.nb[m]]) >= 1 for m in bi) && (nadj += 1)
            any(b) && (nany += 1)
        end
        push!(out, (nscored, nadj, nany))
    end
    out
end
for (name, sp, n) in [("step3_array_140_cv0.7_measured", 140, 16), ("step3_array_measured", 180, 16), ("", 140, 160), ("", 180, 88)]
    c = draw_counts(S[(sp, n)])
    println("  ", sp, " um, ", n, " draws", name == "" ? " (not yet run)" : string(": the saved column reads ", [Int(r[11]) for r in F[name].rows]))
    println("      scored   ", [x[1] for x in c]); println("      adjacent ", [x[2] for x in c]); println("      any      ", [x[3] for x in c])
end
let s = S[(180, 16)]
    println("  in the 37-vessel array every vessel is scored or is a neighbour of a scored vessel: ",
            all(s.inner[m] || any(s.inner[k] for k in s.nb[m]) for m in 1:s.nv))
end
# Bounds on the column for the longer runs. Draws 1 to 16 are known from the saved run. Of the later draws,
# at 140 um one with an adjacent pair surely has necrosis (every such case of the saved run had) and one with
# no scored vessel blocked surely has none; at 180 um one with a scored vessel blocked surely has necrosis.
for (name, sp, n, sure, possible) in [("step3_array_140_cv0.7_measured", 140, 160, 2, 1), ("step3_array_measured", 180, 88, 1, 3)]
    c16 = draw_counts(S[(sp, 16)]); c = draw_counts(S[(sp, n)]); known = [Int(r[11]) for r in F[name].rows]
    println("  ", sp, " um, ", n, " draws: at least ", [known[i] + c[i][sure] - c16[i][sure] for i in eachindex(TF)],
            ", at most ", [known[i] + c[i][possible] - c16[i][possible] for i in eachindex(TF)])
end

println()
println("5. Were the extreme cases already among the sets of the saved 16-draw runs?")
for (sp, n) in [(140, 16), (180, 16), (140, 160), (180, 88)]
    s = S[(sp, n)]
    alone = count(b -> count(b) == 1 && any(b .& s.inner), s.sets)
    lone_open = count(b -> any(!b[m] && s.inner[m] && count(b[s.nb[m]]) == 6 for m in 1:s.nv), s.sets)
    println("  ", sp, " um, ", n, " draws: sets in which one scored vessel is blocked and every other vessel is open: ", alone,
            "; sets with a scored open vessel whose six neighbours are all blocked: ", lone_open)
end

println()
println("6. An open vessel whose six neighbours are blocked: the share of its own territory beyond its reach")
println("   One vessel alone supplies 87.9 um by the radial solver and 88.8 um on the 2 um grid (refs/aps_notes.md:714).")
for (small, sp, n, fit_open) in todo
    model = calibrate(S[(sp, 16)], F[small]; fit_open = fit_open)
    territory = 2 * sqrt(3) * (sp / 2)^2 - pi * 10^2
    beyond(reach) = r1(100 * (1 - pi * (reach^2 - 10^2) / territory))
    print("  ", sp, " um: the territory's corners are ", r1(sp / sqrt(3)), " um away, its edges ", r1(sp / 2), " um; ")
    if sp / sqrt(3) <= 87.9
        println("all of it is within reach: 0%; fitted U(6) ", round(100 * model.U[7], digits = 1), "%")
    else
        println("beyond reach ", beyond(88.8), " to ", beyond(87.9), "%; fitted U(6) ", round(100 * model.U[7], digits = 1), "%")
    end
end
