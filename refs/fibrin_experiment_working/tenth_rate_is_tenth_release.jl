# A made-up small channel (the one of the script's self-test), NOT the experiment.
# Question: is the model with kcat/10 at a release J the same computation as the model with
# kcat at J/10?  (Thrombin is linear in the release when nothing inactivates it, and the
# fibrin rate depends on kcat * [thrombin] only.)
using HemoOS
const um = 1e-6
function case(kcat, flux; shear = 5.0)
    m = FibrinModel(F0 = 9.0, kcat = kcat)
    p = SurfaceClotting(kinh = 0.0)
    ch = clot_channel(20um, shear; H = 10um, up = 100um, down = 40um, dy = 1e-6)
    Lext = 0.1e-3 * (100.0 * 10.0^3) / (50.0 * 5.0^3)
    r = run_clot(m, p, ch; mode = :pressure, L_ext = Lext, t_end = 20.0, flux = flux)
    (r = r, ch = ch)
end
for (shear, J) in ((5.0, 1e-10 * 1e9), (5.0, 1e-11 * 1e9), (50.0, 1e-10 * 1e9), (50.0, 1e-12 * 1e9))
    a = case(84.0, J / 10; shear = shear)        # the literature's rate at a tenth of the release
    b = case(8.4, J; shear = shear)              # a tenth of the rate at the whole release
    sa, sb = a.r.state, b.r.state
    dP = maximum(abs.(sa.P .- sb.P)); dF = maximum(abs.(sa.F .- sb.F))
    dA = maximum(abs.(10 .* sa.A .- sb.A)) / max(maximum(sb.A), 1e-300)
    println("shear ", shear, ", release ", J, " nM*m/s: gel cells the same: ", sa.kb == sb.kb && sa.kt == sb.kt,
            "; first gel ", a.r.t_gel, " and ", b.r.t_gel, " s; blocked ", a.r.t_stop_flow, " and ", b.r.t_stop_flow,
            " s; largest difference in fibrin ", dP, " uM, in fibrinogen ", dF, " uM; thrombin x10 differs by ", dA, " of its largest;",
            " gel at the end (cells) ", maximum(sa.kb), "; run ended ", a.r.t, " and ", b.r.t, " s")
end
