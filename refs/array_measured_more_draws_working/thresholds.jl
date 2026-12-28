# The four thresholds of the clotting rule, computed with the call that scripts/rule_in_array.jl makes
# (its section 1), and written to thresholds.txt beside this file. No oxygen solve. About a minute.
#
#     julia --project=. refs/array_measured_more_draws_working/thresholds.jl
using HemoOS
const um = 1e-6
radius = 10um
clot = SurfaceClotting()
open(joinpath(@__DIR__, "thresholds.txt"), "w") do io
    for L in (100, 200, 400, 800)
        t = switch_shear(clot, L * um; lo = 2.0, hi = 2000.0, tol = 0.002, H = 2 * radius, dy = min(2e-6, radius / 10))
        println(io, L, " ", repr(t.gamma_crit))
        println("TF length ", L, " um: ", t.gamma_crit, " 1/s")
    end
end
