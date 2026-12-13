# Comparison model (src/reduced.jl): the clotting switch DISSOLVED in the flowing plasma.
# For a reaction rate krate and a patch source J, sweep the wall shear rate from clean plasma
# and from an active start (an active layer along the whole wall), and run each case to steady
# state. A fold like the surface model's would show as hysteresis: the two starts ending in
# different states at the same shear rate. Steepness alone does not show a fold: a steep but
# continuous decline has no hysteresis. Compare scripts/step2.jl for the surface model, and
# refs/step2_notes.md, section 7, for what the runs show.
#
#   julia --project=. scripts/compare_dissolved_switch.jl                  krate 0.5, 2, 5, 15 at J = 2e-4
#   julia --project=. scripts/compare_dissolved_switch.jl 15:2.25e-4 15:4e-4   krate:J pairs
#   julia --project=. scripts/compare_dissolved_switch.jl 15:2.25e-4 S10,11,12,13,14
#                                                                           the same at chosen shear rates
#   julia --project=. scripts/compare_dissolved_switch.jl ignite 15 1 5 20 40
#       the source J at which clean plasma first reaches A0/2 (krate 15, 200 um patch), with the
#       peak at both ends of each bracket, so a jump can be told from a smooth crossing;
#       add L100 for a 100 um patch
using HemoOS

const SHEARS = [0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 7.0, 10.0, 14.0, 20.0, 28.0, 40.0]

function scan(k, J = 2e-4; shears = SHEARS, t_end = 900.0)
    p = ReducedClotting(krate = k, tf_flux = J)
    println("krate = ", k, " s^-1 (reaction length ", fmt_fixed(reaction_length(p) * 1e6, 1),
            " um), patch source J = ", p.tf_flux, " nM*m/s, 200 um patch")
    println("  shear   peak: clean  active (nM)   total: clean  active (nM*um^2)   difference")
    worst = 0.0
    unsteady = 0
    peaks = Float64[]
    for g in shears
        ch, a, b = patch_vessel(p, 200e-6, g)
        rc = run_patch(p, ch; x0 = a, x1 = b, t_end = t_end)
        A_on = zeros(ch.nx, ch.ny)
        A_on[:, 1:max(1, ceil(Int, 3 * reaction_length(p) / ch.dy))] .= p.A0
        ro = run_patch(p, ch; x0 = a, x1 = b, t_end = t_end, A_init = A_on)
        d = abs(ro.total - rc.total) / max(ro.total, rc.total, eps())
        worst = max(worst, d)
        unsteady += !rc.steady + !ro.steady
        push!(peaks, rc.Apeak)
        println("  ", lpad(fmt_fixed(g, 2), 6), "  ", lpad(fmt_fixed(rc.Apeak, 1), 10), lpad(fmt_fixed(ro.Apeak, 1), 8),
                "   ", lpad(fmt_sci(rc.total, 3), 13), lpad(fmt_sci(ro.total, 3), 11),
                "   ", lpad(fmt_fixed(100d, 2), 7), " %", rc.steady && ro.steady ? "" : "   (not steady by $(t_end) s)")
        flush(stdout)
    end
    if length(peaks) > 1 && maximum(peaks) > 0
        step = maximum(peaks[i] / max(peaks[i + 1], eps()) for i in 1:(length(peaks) - 1))
        println("  largest drop in clean-start peak between neighbouring shear rates: x", fmt_fixed(step, 2))
    end
    println("  largest clean/active difference in total amount: ", fmt_fixed(100worst, 2), " %",
            unsteady == 0 ? "   (all runs steady)" : "   ($(unsteady) runs not steady)")
    flush(stdout)
end

# Bisect the patch source J at which the clean-start peak first exceeds A0/2. With fast
# kinetics and low shear the peak jumps across that level (all or nothing); elsewhere it can
# rise smoothly through it, and the bisection then finds a contour, not a threshold. The
# peaks printed at both bracket ends tell which.
function ignition_source(k, g; patch = 200e-6, lo = 1e-5, hi = 1e-2, t_end = 900.0)
    peak(J) = begin
        p = ReducedClotting(krate = k, tf_flux = J)
        ch, a, b = patch_vessel(p, patch, g)
        r = run_patch(p, ch; x0 = a, x1 = b, t_end = t_end)
        r.steady || @warn "not steady by $(t_end) s" k g J
        r.Apeak
    end
    A0 = ReducedClotting().A0
    (peak(hi) > A0 / 2 && !(peak(lo) > A0 / 2)) || error("ignition source not bracketed by [$lo, $hi]")
    while hi / lo > 1.02
        mid = sqrt(lo * hi)
        peak(mid) > A0 / 2 ? (hi = mid) : (lo = mid)
    end
    println("krate ", k, " s^-1, shear ", g, " s^-1, ", round(Int, patch * 1e6), " um patch: the clean-start peak passes ",
            fmt_fixed(A0 / 2, 0), " nM for J between ", fmt_sci(lo, 3), " and ", fmt_sci(hi, 3), " nM*m/s (peak ",
            fmt_fixed(peak(lo), 1), " and ", fmt_fixed(peak(hi), 1), " nM)")
    flush(stdout)
end

if !isempty(ARGS) && ARGS[1] == "ignite"
    k = parse(Float64, ARGS[2])
    rest = ARGS[3:end]
    Ltok = filter(t -> startswith(t, "L"), rest)
    patch = isempty(Ltok) ? 200e-6 : parse(Float64, Ltok[end][2:end]) * 1e-6
    for g in parse.(Float64, filter(t -> !startswith(t, "L"), rest))
        ignition_source(k, g; patch = patch)
    end
else
    Stok = filter(t -> startswith(t, "S"), ARGS)
    shears = isempty(Stok) ? SHEARS : parse.(Float64, split(Stok[end][2:end], ','))
    cases = filter(t -> !startswith(t, "S"), ARGS)
    isempty(cases) && (cases = ["0.5", "2", "5", "15"])
    for c in cases
        v = parse.(Float64, split(c, ':'))
        scan(v...; shears = shears)
    end
end
