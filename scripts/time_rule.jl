# What one clotting decision costs: the Step 2 simulation against the rule.
#
#   julia --project=. scripts/time_rule.jl
#
# Times the Step 2 surface model deciding whether coagulation starts in one vessel: first the two
# cases next to Shen's experiment (a channel 200 um tall), then a vessel 20 um across. Then it times
# the rule making the same kind of decision (one comparison) for a million vessels.
# The seconds depend on the machine; the ratio between the two is the point.
# Writes results/time_rule.txt.
using HemoOS

const OUT = joinpath(@__DIR__, "..", "results")
mkpath(OUT)
const LINES = String[]
say(s...) = (line = string(s...); println(line); push!(LINES, line); flush(stdout))

p = SurfaceClotting()
switches_on(p, 100e-6, 5.0; H = 2e-5, dy = 1e-6)          # the first call compiles the code; not timed

say("HemoOS: the cost of one clotting decision")
say("")
say("simulated with the Step 2 surface model (does coagulation start?):")
cases = (("200 um patch, 40 1/s, channel 200 um tall", 200e-6, 40.0, 2e-4, 2e-6),
         ("400 um patch, 40 1/s, channel 200 um tall", 400e-6, 40.0, 2e-4, 2e-6),
         ("400 um patch, 77 1/s, vessel 20 um across ", 400e-6, 77.0, 2e-5, 1e-6),
         ("800 um patch, 77 1/s, vessel 20 um across ", 800e-6, 77.0, 2e-5, 1e-6))
times = Float64[]
for (label, L, shear, H, dy) in cases
    t0 = time()
    on = switches_on(p, L, shear; H = H, dy = dy)
    dt = time() - t0
    push!(times, dt)
    say("  ", label, ": ", on ? "starts" : "no    ", "   ", round(dt, digits = 2), " s")
end

# the rule: coagulation starts where shear rate < coefficient * TF length
n = 1_000_000
shear = [10.0 + 290.0 * ((i * 7919) % n) / n for i in 1:n]              # 10 to 300 1/s
tf_len = [50.0 + 1550.0 * ((i * 104729) % n) / n for i in 1:n]         # 50 to 1600 um
rule(shear, tf_len, c) = count(i -> shear[i] < c * tf_len[i], eachindex(shear))
rule(shear, tf_len, 0.18)                                               # compile; not timed
t0 = time()
started = rule(shear, tf_len, 0.18)
dt = time() - t0
per = dt / n
say("")
say("with the rule (shear rate below 0.18 1/s per um of TF, the value for a 20 um vessel):")
say("  ", n, " vessels decided in ", round(1000 * dt, digits = 2), " ms (", started, " start); about ", round(1e9 * per, digits = 1), " ns each")
say("")
say("one simulated decision costs between ", round(minimum(times), digits = 2), " and ", round(maximum(times), digits = 2),
    " s here, the rule about ", round(1e9 * per, digits = 1), " ns: a factor of about 1e", floor(Int, log10(minimum(times) / per)), " or more")
open(joinpath(OUT, "time_rule.txt"), "w") do io
    foreach(l -> println(io, l), LINES)
end
