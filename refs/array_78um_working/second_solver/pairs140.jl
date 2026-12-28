# The same blocked sets under two conditions: 140 um spacing with the default oxygen set (the condition of the
# saved outputs) and 78 um with the measured set (already solved, read from the csv files). Used to place the
# draws whose 140 um necrosis is printed in the saved outputs. My own solver only; no HemoOS code.
include(joinpath(@__DIR__, "fast.jl"))
using Printf
const T0 = time()
rows = Tuple{String,Int,Int,Float64,Float64,String}[]       # label, tf, inner blocked, necrotic and hypoxic at 78 um measured, pattern
for line in readlines(joinpath(@__DIR__, "cond_measured_sets.csv"))[2:end]
    f = split(line, ',')
    tf = parse(Int, f[1]); s = parse(Int, f[2]); rep = parse(Int, f[3])
    ((tf, s) in ((350, 16), (400, 16)) || ((tf, s) == (300, 14) && rep != 3)) || continue
    push!(rows, (string("cond-", tf, "-", s, "-", rep), tf, s, parse(Float64, f[7]), parse(Float64, f[8]), String(f[end])))
end
got13 = false
for line in readlines(joinpath(@__DIR__, "mc_measured_sets.csv"))[2:end]
    f = split(line, ',')
    draw = parse(Int, f[1]); tf = parse(Int, f[2]); s = parse(Int, f[4])
    take = (draw == 13 && tf == 350) || (tf == 350 && s == 13 && !got13)
    take || continue
    (tf == 350 && s == 13) && (global got13 = true)
    push!(rows, (string("mc-", draw, "-", tf), tf, s, parse(Float64, f[7]), parse(Float64, f[8]), String(f[end])))
end
g = build_geom(140um); w = Work(g); t = default_set()
io = open(joinpath(@__DIR__, "pairs140.csv"), "w")
println(io, "label,tf,inner_blocked,blocked61,necrotic_78_measured,hypoxic_78_measured,necrotic_140_default,hypoxic_140_default,seconds")
for (label, tf, s, n78, h78, pat) in rows
    bl = [c == '1' for c in pat]
    r = solve!(w, t, bl)
    @printf(io, "%s,%d,%d,%d,%.6f,%.6f,%.6f,%.6f,%.2f\n", label, tf, s, count(bl), n78, h78, 100 * r.necrotic, 100 * r.hypoxic, r.seconds)
    flush(io)
end
close(io)
@printf("pairs: %d solves at 140 um, %.1f s in the solver, %.1f s in all\n", w.nsolve, w.tsolve, time() - T0)
