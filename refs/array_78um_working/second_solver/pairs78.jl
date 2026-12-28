# The twelve sets of cond_default_sets.csv that were also solved at 140 um with the default oxygen set:
# solve them at 78 um with the measured set, to extend the pairing of pairs140.jl to heavy sets.
include(joinpath(@__DIR__, "fast.jl"))
using Printf
const T0 = time()
g = build_geom(78um); w = Work(g); t = measured_set()
io = open(joinpath(@__DIR__, "pairs78.csv"), "w")
println(io, "label,tf,inner_blocked,blocked61,necrotic_78_measured,hypoxic_78_measured,necrotic_140_default,hypoxic_140_default,necrotic_78_default,seconds")
for line in readlines(joinpath(@__DIR__, "cond_default_sets.csv"))[2:end]
    f = split(line, ',')
    f[12] == "NaN" && continue
    bl = [c == '1' for c in f[end]]
    r = solve!(w, t, bl)
    @printf(io, "cond-%s-%s-%s,%s,%s,%d,%.6f,%.6f,%s,%s,%s,%.2f\n", f[1], f[2], f[3], f[1], f[2], count(bl), 100 * r.necrotic, 100 * r.hypoxic, f[12], f[13], f[7], r.seconds)
end
close(io)
@printf("pairs78: %d solves at 78 um, %.1f s in the solver, %.1f s in all\n", w.nsolve, w.tsolve, time() - T0)
