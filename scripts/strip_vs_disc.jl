# Step 2's vessel is 2-D, so its patch is a strip across the wall. Kastrup's no-flow patches
# are circular (Kastrup et al., PNAS 2006, give patch size as the diameter of a circular
# patch). Without flow, how wide must a disc be to give the same steady wall concentration
# at its centre as a strip of width w? Same uniform flux J on the patch, diffusion D, and
# antithrombin clearance with inhibition length lam = sqrt(D/kinh) (about 52 um).
#   strip (2-D):  A = (J / (pi D)) * integral over the strip of K0(|x| / lam) dx
#   disc  (3-D):  A = (J lam / D) * (1 - exp(-a / lam)),  a = disc radius
# This compares the basal (linear) response only; it is an estimate of the geometry factor,
# not a run of the switch model.
#   julia --project=. scripts/strip_vs_disc.jl
using HemoOS

"K0(z) from its integral form, K0(z) = integral_0^Inf exp(-z cosh t) dt (trapezoid rule)."
function besselk0(z; n = 4000, T = 12.0)
    h = T / n
    s = 0.5 * (exp(-z) + exp(-z * cosh(T)))
    for i in 1:(n - 1)
        s += exp(-z * cosh(i * h))
    end
    s * h
end

"Centre concentration of a strip of half-width b, in units of J/D (a length)."
function strip_centre(b, lam; n = 400)
    # 2 lam/pi * integral_0^{b/lam} K0(u) du, with u = v^2 to remove the log singularity at 0
    h = sqrt(b / lam) / n
    s = 0.0
    for i in 1:n
        v = (i - 0.5) * h
        s += besselk0(v^2) * 2v
    end
    2lam * s * h / pi
end

"Centre concentration of a disc of radius a, in units of J/D."
disc_centre(a, lam) = lam * (1 - exp(-a / lam))

p = SurfaceClotting()
lam = inhibition_length(p) * 1e6                       # um
println("inhibition length sqrt(D/kinh) = ", fmt_fixed(lam, 1), " um")
for w in (5.0, 6.0, 7.0, 8.0, 10.0)
    target = strip_centre(w / 2, lam)
    lo, hi = 0.01, 500.0
    for _ in 1:80
        mid = (lo + hi) / 2
        disc_centre(mid, lam) < target ? (lo = mid) : (hi = mid)
    end
    println("strip ", fmt_fixed(w, 0), " um wide ~ disc ", fmt_fixed(2lo, 1), " um across  (x", fmt_fixed(2lo / w, 2), ")")
end
