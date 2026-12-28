# Validation of my solver against facts printed in saved outputs at 140 um spacing (61 vessels).
# Nothing of HemoOS is executed. The one thing re-typed from scripts/rule_in_array.jl is the small
# random-number generator (its lines 90-113), used here ONLY to rebuild draw 1 at 140 um so that the
# single-draw outputs results/step3_array_140_cv0.7_n1*.txt can be compared set by set.
include(joinpath(@__DIR__, "o2solver.jl"))
BLAS.set_num_threads(1)
const T0 = time()
const NSOLVE = Ref(0)
const TSOLVE = Ref(0.0)
r1(x) = round(x, digits = 1)
avg(v) = sum(v) / length(v)

mutable struct Lcg; state::UInt64; end
function uniform!(g::Lcg)
    g.state = g.state * 0x5851f42d4c957f2d + 0x14057b7ef767814f
    ((g.state >> 11) + 0.5) / 9007199254740992.0
end
normal!(g::Lcg) = sqrt(-2 * log(uniform!(g))) * cos(2pi * uniform!(g))

g = build_geom(140um)
nv = length(g.vx)
@printf("geometry 140 um: half %.1f um, %d x %d cells, %d in the domain, %d vessels, %d inner (%.1f s)\n",
        g.half / um, g.nx, g.ny, count(g.domain), nv, count(g.inner), time() - T0)
c = 1
nb(a, b) = vessel_at(g, a, b)

function run(t, bl; P0 = nothing)
    s = solve(t, g, bl; P0 = P0)
    NSOLVE[] += 1; TSOLVE[] += s.seconds
    s
end
line(label, s, target) = @printf("  %-58s centre %6.2f%%  scored nec %6.2f%% hyp %6.2f%%  Pmin %7.3f  [%d steps, balance %.0e, %.1f s]  target: %s\n",
                                 label, 100 * s.territory[1], 100 * s.necrotic, 100 * s.hypoxic, s.pmin_scored, s.iterations, s.balance, s.seconds, target)

# thresholds at full precision, from results/step3_array_140_cv0.7_n1.csv (column threshold_per_s)
const TF = (100, 200, 250, 300, 350, 400, 500, 600)
const THR = (19.37474745751947, 36.96184389330775, 45.64953113896649, 54.33721838462522,
             63.02490563028395, 71.71259287594269, 88.80370092600398, 105.89480897606529)

# draw 1
gen = Lcg(UInt64(20261115))
for _ in 1:20
    uniform!(gen)
end
sigma = sqrt(log(1 + 0.7^2)); mu = log(77.0) - sigma^2 / 2
shear1 = [exp(mu + sigma * normal!(gen)) for _ in 1:61]
let m = avg(shear1), sd = sqrt(sum((shear1 .- m) .^ 2) / 60)
    @printf("draw 1 rebuilt: mean %.1f, cv %.2f, range %.1f to %.1f   (saved n1 output: mean 63.3, cv 0.67, range 12.7 to 177.7)\n",
            m, sd / m, minimum(shear1), maximum(shear1))
end

function n1_check(t, name, target_nec, target_hyp, target_blocked)
    println(name, ", draw 1 at 140 um, the eight sets of the single-draw output:")
    sols = Vector{Any}(undef, 8)
    prev = nothing
    for c in 8:-1:1                       # most blocked first; each solution starts the next
        bl = BitVector(shear1 .< THR[c])
        sols[c] = run(t, bl; P0 = prev === nothing ? nothing : prev.P)
        prev = sols[c]
    end
    for c in 1:8
        bl = BitVector(shear1 .< THR[c]); s = sols[c]
        @printf("  TF %3d: blocked %5.1f%% (saved %5.1f)  necrotic %9.5f%% (saved %9.5f)  hypoxic %9.5f%% (saved %9.5f)  stray %d  [%d steps, %.1f s]\n",
                TF[c], 100 * count(bl .& g.inner) / 19, target_blocked[c], 100 * s.necrotic, target_nec[c], 100 * s.hypoxic, target_hyp[c], s.stray, s.iterations, s.seconds)
    end
    # the neighbour table over the distinct sets
    by_k = [Float64[] for _ in 0:6]
    seen = Set{BitVector}()
    for c in 1:8
        bl = BitVector(shear1 .< THR[c])
        bl in seen && continue
        push!(seen, bl)
        for m in 1:nv
            (g.inner[m] && bl[m]) || continue
            push!(by_k[count(bl[g.nbrs[m]]) + 1], 100 * sols[c].territory[m])
        end
    end
    println("  neighbour table from my solver (", length(seen), " distinct sets):")
    for q in 0:6
        v = by_k[q + 1]
        isempty(v) && (println("    ", q, " none"); continue)
        println("    ", rpad(q, 4), rpad(length(v), 6), rpad(string(r1(avg(v)), " (", r1(minimum(v)), "-", r1(maximum(v)), ")"), 26), count(>(0), v))
    end
end

# ------------------------------------------------------------------ default set
t = default_set()
println("DEFAULT oxygen set, 140 um")
s = run(t, falses(nv)); line("every vessel open", s, "0.0% necrotic, 0.0% hypoxic")
s = run(t, blockset(g, [c])); line("centre blocked alone (0 blocked neighbours)", s, "0.0 (0.0-0.0)")
s = run(t, blockset(g, [c; g.nbrs[c]])); line("centre + 6 neighbours blocked, all else open", s, "<= 13.5 (lowest of the 906 cases)")
bl = trues(nv); bl[nb(1, 0)] = false
s = run(t, bl); line("only one neighbour of the centre open (5 blocked nbrs)", s, ">= 51.8, about equal (highest of 2047 cases)")
bl = trues(nv); bl[nb(1, 0)] = false; bl[nb(0, 1)] = false
s = run(t, bl); line("only two adjacent neighbours open (4 blocked nbrs)", s, ">= 14.5, about equal (highest of 2427 cases)")
n1_check(t, "DEFAULT",
         (0.0, 0.0, 0.0, 1.3981593851132685, 11.850222491909385, 44.90164846278317, 46.122825647249186, 63.67693163430421),
         (0.0, 0.0, 0.2553600323624595, 13.449383090614885, 40.20403519417476, 29.45236650485437, 28.43598300970874, 22.475475323624593),
         (10.5, 21.1, 31.6, 52.6, 68.4, 84.2, 84.2, 89.5))
println("  saved n1 neighbour table: 0: 4 0.0; 1: 5 0.0; 2: 3 0.0; 3: 11 0.0; 4: 18 2.0 (0.0-8.1) 8; 5: 17 38.7 (8.3-51.8) 17; 6: 26 96.1 (26.6-100.0) 26")

# ------------------------------------------------------------------ measured set
t = measured_set()
println("MEASURED oxygen set, 140 um")
s = run(t, falses(nv)); line("every vessel open", s, "0.0% necrotic, 9.3% hypoxic")
s = run(t, blockset(g, [c])); line("centre blocked alone (0 blocked neighbours)", s, "within 0.0-3.5 (lowest expected)")
s = run(t, blockset(g, [c, nb(1, 0)])); line("centre + 1 neighbour blocked, all else open", s, "about 24.2 (lowest of 79), within 24.2-31.6")
bl = blockset(g, [c; g.nbrs[c]]); bl[nb(1, 0)] = false
s = run(t, bl); line("centre + 5 neighbours blocked, all else open", s, "within 91.3-92.7")
s = run(t, blockset(g, [c; g.nbrs[c]])); line("centre + 6 neighbours blocked, all else open", s, "100.0")
n1_check(t, "MEASURED",
         (0.0, 2.901243932038835, 14.8070894012945, 37.446905339805824, 58.0640675566343, 77.68507281553399, 77.71162014563106, 85.4470064724919),
         (46.154429611650485, 63.32675970873787, 59.63668082524271, 46.74226334951456, 32.67976334951456, 17.972542475728158, 17.94599514563107, 11.731391585760518),
         (10.5, 21.1, 31.6, 52.6, 68.4, 84.2, 84.2, 89.5))
println("  saved n1 neighbour table: 0: 4 0.6 (0.0-1.4) 2; 1: 5 28.3 (25.7-31.0) 5; 2: 3 52.4 (50.0-54.3) 3; 3: 11 68.7 (62.2-74.2) 11; 4: 18 83.3 (78.5-84.6) 18; 5: 17 92.4 (91.8-92.7) 17; 6: 26 100.0 26")
@printf("validation: %d solves, %.1f s in the solver, %.1f s in all\n", NSOLVE[], TSOLVE[], time() - T0)
