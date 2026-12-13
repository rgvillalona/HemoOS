# Calibrate the Step 2 surface-switch model (src/surface.jl) to Shen et al. (2008).
#
# Targets (refs/step2_targets.md):
#   T3 (grade A): a 200 um patch initiates at 5 s^-1 and does not at 40 s^-1; Shen gives its
#                 threshold as about 25 s^-1 (Fig 2C, grade B until the figure is read)
#   T5 (grade B): at 40 s^-1 the threshold patch is about 400 um
# The switch shear grows nearly in proportion to patch length (exponent about 0.95 in this
# model), so a 400 um threshold at 40 s^-1 corresponds to a 200 um switch near 21 s^-1. The
# default target, 28 s^-1, was chosen before Shen's 25 s^-1 was found; it lies above both
# estimates (12% above 25). Pass another target to refit, e.g. 25. The script only prints the
# new J_tf: copy it into the default J_tf in src/surface.jl before re-running anything, and
# move the 25/32 s^-1 checks (refs/step2_notes.md, section 4). Everything else (J_amp, K, n,
# the antithrombin rate, the diffusivity) is held fixed.
#
#   julia --project=. scripts/calibrate_step2.jl [target_shear]
using HemoOS

function main(args)
    target = isempty(args) ? 28.0 : parse(Float64, args[1])
    model(J) = SurfaceClotting(J_tf = J)
    lo, hi = 1e-8, 1e-5
    switches_on(model(hi), 200e-6, target) || error("J_tf = $hi does not switch on at $target")
    switches_on(model(lo), 200e-6, target) && error("J_tf = $lo already switches on at $target")
    while hi / lo > 1.002
        mid = sqrt(lo * hi)
        switches_on(model(mid), 200e-6, target) ? (hi = mid) : (lo = mid)
    end
    println("calibrated J_tf = ", hi, " nM*m/s  (switch of a 200 um patch at ", target, " s^-1)")
    g = switch_shear(model(hi), 200e-6; lo = 5.0, hi = 120.0, tol = 0.005)
    println("check: switch shear of a 200 um patch = ", round(g.gamma_crit, digits = 2), " s^-1")
end

main(ARGS)
