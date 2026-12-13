# Cross-check of how the rule's threshold depends on patch length, against published numbers.
#
#   julia --project=. scripts/cross_check.jl          (about 5 to 15 minutes)
#
# Computes the model's threshold shear rate for patches of 100, 200 and 300 um in the 200 um channel
# of Step 2 (the 200 um patch is the fitted point) and sets the results beside
#   - the thresholds of an independent published model of the same experiment (Bouchnita and
#     co-workers: 12, 27.5 and 42.5 1/s for tissue factor patches of 0.1, 0.2 and 0.3 mm), and
#   - the two numbers reported for the experiment itself (Shen et al. 2008: a threshold of about
#     25 1/s for the 200 um patch, and a threshold patch of about 400 um at 40 1/s).
#
# THE PUBLISHED NUMBERS WERE SEEN ONLY IN SEARCH-ENGINE EXCERPTS OF THE PAPERS, NOT IN THE PAPERS
# THEMSELVES (grade B; refs/step2_targets.md, T5 and T12, and refs/step3_notes.md, section 5.6).
# Read them in the papers before quoting them. Which of the two papers by Bouchnita and co-workers
# carries the three model thresholds (PLoS ONE 2020;15:e0235392 or Axioms 2023;12:873) is not settled.
#
# Writes results/step2_cross_check.txt and results/step2_cross_check.csv.
using HemoOS

const OUT = joinpath(@__DIR__, "..", "results")
mkpath(OUT)
const LINES = String[]
say(s...) = (line = string(s...); println(line); push!(LINES, line); flush(stdout))
pct(a, b) = string(a >= b ? "+" : "-", round(Int, 100 * abs(a - b) / b), "%")

p = SurfaceClotting()
published = Dict(100 => 12.0, 200 => 27.5, 300 => 42.5)          # 1/s, published model (grade B)
say("HemoOS: the rule's threshold against patch length, beside published numbers")
say("")
say("model threshold shear rate in the 200 um channel (bisection to 1%):")
thr = Dict{Int,Float64}()
for L in (100, 200, 300)
    t = switch_shear(p, L * 1e-6)
    thr[L] = t.gamma_crit
    say("  patch ", L, " um: ", round(t.gamma_crit, digits = 1), " 1/s", L == 200 ? "   (the fitted point)" : "")
end
say("")
say("beside an independent published model of the same experiment (numbers seen in excerpts only):")
say("  patch um   this model   published model   difference")
for L in (100, 200, 300)
    say("  ", rpad(L, 10), " ", rpad(round(thr[L], digits = 1), 12), " ", rpad(published[L], 17), " ", pct(thr[L], published[L]))
end
say("")
say("beside the experiment (Shen et al. 2008; numbers seen in excerpts only):")
say("  200 um patch: reported threshold about 25 1/s; the model was fitted to switch at ", round(thr[200], digits = 1), " 1/s (", pct(thr[200], 25.0), ")")
patch40 = 200 + (40 - thr[200]) / (thr[300] - thr[200]) * 100      # straight line between the 200 and 300 um thresholds
say("  at 40 1/s: reported threshold patch about 400 um; the model's is about ", round(Int, patch40), " um (", pct(patch40, 400.0), ")")
say("")
say("Both models rise nearly in proportion to patch length; the experiment's two numbers suggest a weaker rise.")
open(joinpath(OUT, "step2_cross_check.csv"), "w") do io
    println(io, "patch_um,model_threshold_per_s,published_model_per_s")
    for L in (100, 200, 300)
        println(io, L, ",", thr[L], ",", published[L])
    end
end
open(joinpath(OUT, "step2_cross_check.txt"), "w") do io
    foreach(l -> println(io, l), LINES)
end
say("wrote results/step2_cross_check.txt and results/step2_cross_check.csv")
