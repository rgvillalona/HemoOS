# Validation battery for the Step 2 surface-switch model at its calibrated defaults.
#   julia --project=. scripts/validate_step2.jl <a|b|c|d|e|f|g|h|i|j>
# a: switch shear vs patch length, threshold patch at 40 s^-1, the jump at the switch
# b: shear rate vs flow rate (vessels 100 and 400 um tall; 200 um is part a)
# c: Shen spot checks over the full 800 s window and time to steady, hysteresis, no-flow bracket at dy = 2 and 1 um
# d: grid convergence, dx and dy refined separately (patch face-aligned, so its length is exact)
# e: one TF source for Kastrup's no-flow threshold, the flow switch it gives, and time to K without flow
# f: sensitivity of the 40 s^-1 "off" result to a still start, a ramp of the shear, and a uniform push
# g: scaling of the switch shear with J_tf, J_amp and K
# h: the same checks at J_amp = 4e-4 (with J_tf/4) on a finer grid
# i: the washout shear, above which even a patch that is already on shuts off
# j: control with n = 1 (no cooperativity): one steady state, no jump
using HemoOS

on(p, Lp, g; kw...) = switches_on(p, Lp, g; kw...)
fmt(x) = string(round(x, digits = 2))

function part_a(p)
    for Lp in (100e-6, 200e-6, 400e-6)
        g = switch_shear(p, Lp; lo = 2.0, hi = 200.0, tol = 0.01)
        println("A patch ", Int(round(Lp * 1e6)), " um: switch shear ", fmt(g.gamma_crit), " s^-1 ", g.note); flush(stdout)
    end
    # the threshold patch at 40 s^-1 (Shen: about 400 um), by bisection on patch length
    lo, hi = 200e-6, 400e-6
    (on(p, hi, 40.0) && !on(p, lo, 40.0)) || error("part a: 200-400 um does not bracket the 40 s^-1 threshold")
    while hi / lo > 1.01
        mid = sqrt(lo * hi)
        on(p, mid, 40.0) ? (hi = mid) : (lo = mid)
    end
    println("A threshold patch at 40 s^-1: between ", round(Int, lo * 1e6), " and ", round(Int, hi * 1e6), " um"); flush(stdout)
    # the jump at the switch itself: clean plasma just below and just above the 200 um switch
    g2 = switch_shear(p, 200e-6; lo = 20.0, hi = 40.0, tol = 0.002)
    ron = (q = surface_vessel(p, 200e-6, g2.lo); run_surface(p, q[1]; x0 = q[2], x1 = q[3]))
    roff = (q = surface_vessel(p, 200e-6, g2.hi); run_surface(p, q[1]; x0 = q[2], x1 = q[3]))
    println("A at the 200 um switch: on at ", round(g2.lo, digits = 3), " s^-1 (wall ", round(ron.Awall, digits = 3),
            " nM, reached K at ", round(ron.t_on, digits = 1), " s), off at ", round(g2.hi, digits = 3), " s^-1 (wall ",
            round(roff.Awall, digits = 3), " nM): jump x", round(ron.Awall / roff.Awall, digits = 1),
            "  (steady: ", ron.steady && roff.steady, ")"); flush(stdout)
end

function part_b(p)
    for H in (100e-6, 400e-6)
        g = switch_shear(p, 200e-6; lo = 2.0, hi = 200.0, tol = 0.01, H = H)
        println("B vessel ", Int(round(H * 1e6)), " um tall, 200 um patch: switch shear ", fmt(g.gamma_crit), " s^-1 ", g.note); flush(stdout)
    end
    # same volumetric flow rate (Q ~ shear * H^2 in a plane channel), different wall shear
    r1 = on(p, 200e-6, 10.0; H = 200e-6)
    r2 = on(p, 200e-6, 40.0; H = 100e-6)
    println("B same flow rate: H=200 um at 10 s^-1 -> on=", r1, ";  H=100 um at 40 s^-1 -> on=", r2); flush(stdout)
end

function part_c(p)
    # Shen 2008 spot checks over the whole 800 s window (no early stop), and when each run
    # settles: a run that stops early has changed by <= 1e-7 over its last 30 s, so it was
    # steady by t_stop - 30 s
    for (Lp, g) in ((200e-6, 5.0), (200e-6, 25.0), (200e-6, 40.0), (400e-6, 40.0))
        ch, a, b = surface_vessel(p, Lp, g)
        r = run_surface(p, ch; x0 = a, x1 = b, t_end = 800.0, stop_when_steady = false)
        rs = run_surface(p, ch; x0 = a, x1 = b)
        println("C full window: patch ", Int(round(Lp * 1e6)), " um at ", g, " s^-1: on=", r.on,
                "  wall thrombin ", round(r.Awall, digits = 3), " nM at ", round(r.t_stop), " s, steady=", r.steady,
                ", reached K at ", isnan(r.t_on) ? "never" : string(round(r.t_on, digits = 1), " s"),
                "; steady by ", round(rs.t_stop - 30), " s"); flush(stdout)
    end
    # hysteresis: a patch already switched on stays on at 40 s^-1
    ch, a, b = surface_vessel(p, 200e-6, 40.0)
    A_on = zeros(ch.nx, ch.ny); A_on[:, 1:3] .= 3 * p.K
    r = run_surface(p, ch; x0 = a, x1 = b, A_init = A_on)
    println("C hysteresis: 200 um at 40 s^-1 starting switched on: on=", r.on, "  wall ", round(r.Awall, digits = 2), " nM"); flush(stdout)
    # no flow: the switch length is a few micrometres, so bracket it on a 1 um grid, at two dy
    for dyv in (2e-6, 1e-6), Lp_um in (5, 6, 7, 8, 10)
        ch, a, b = surface_vessel(p, Lp_um * 1e-6, 0.0; dx = 1e-6, dy = dyv)
        r = run_surface(p, ch; x0 = a, x1 = b, t_end = 2000.0)
        println("C no flow, dy=", dyv * 1e6, " um: patch ", Lp_um, " um on=", r.on, "  wall ", round(r.Awall, digits = 3),
                " nM, reached K at ", isnan(r.t_on) ? "never" : string(round(r.t_on, digits = 1), " s"),
                "  (", r.reason, " at ", round(r.t_stop), " s)"); flush(stdout)
    end
end

function part_d(p)
    # dx refined at dy = 2 um, then dy refined at dx = 5 um; the patch is exactly 200 um on each grid
    for (dx, dy) in ((10e-6, 2e-6), (5e-6, 2e-6), (2.5e-6, 2e-6), (5e-6, 3e-6), (5e-6, 1e-6))
        t = @elapsed g = switch_shear(p, 200e-6; lo = 10.0, hi = 80.0, tol = 0.003, dx = dx, dy = dy)
        println("D grid dx=", dx * 1e6, " um dy=", dy * 1e6, " um: switch shear ", fmt(g.gamma_crit),
                " s^-1  (", round(t), " s)"); flush(stdout)
    end
end

# One TF density cannot give both Kastrup's no-flow threshold (90-165 um) and Shen's flow
# thresholds. Set J_tf so a 128 um patch is at its no-flow switch, then see where the flow
# switch of a 200 um patch lands.
function part_e(p0)
    model(J) = SurfaceClotting(J_tf = J)
    T = 6000.0                                # long enough for these slow no-flow runs to settle
    lo, hi = 1e-9, 1e-6
    f(J) = switches_on(model(J), 128e-6, 0.0; t_end = T)
    f(hi) || error("J=$hi does not switch a 128 um patch on without flow")
    f(lo) && error("J=$lo already switches a 128 um patch on without flow")
    while hi / lo > 1.01
        mid = sqrt(lo * hi)
        f(mid) ? (hi = mid) : (lo = mid)
    end
    pk = model(hi)
    println("E J_tf for a 128 um no-flow threshold = ", hi, " (off at ", lo, ")  (", round(p0.J_tf / hi, digits = 1), "x below the Shen calibration)")
    for Lp in (200e-6, 400e-6)
        g = switch_shear(pk, Lp; lo = 0.01, hi = 100.0, tol = 0.02, t_end = T)
        println("E   then a ", Int(round(Lp * 1e6)), " um patch switches at ", round(g.gamma_crit, digits = 3), " s^-1 ", g.note)
        flush(stdout)
    end
    # how long initiation takes without flow, with this J_tf (the 128 um patch sits at threshold)
    for Lp in (128e-6, 160e-6, 200e-6)
        ch, a, b = surface_vessel(pk, Lp, 0.0)
        r = run_surface(pk, ch; x0 = a, x1 = b, t_end = T)
        println("E   no flow, ", Int(round(Lp * 1e6)), " um patch: on=", r.on, ", reached K at ",
                isnan(r.t_on) ? "never" : string(round(r.t_on, digits = 1), " s"), "  (steady=", r.steady, ")")
        flush(stdout)
    end
end

# The 40 s^-1 "off" result assumes steady flow at full shear from t = 0. Hold the plasma still
# over the patch for a short time first, then start the flow at 40 s^-1.
# patch cells whose reconstructed wall value is at or above K, out of all patch cells
function cells_on(p, ch, A, x0, x1)
    idx = findall(patch_mask(ch, x0, x1))
    string(count(i -> wall_value(p, A[i, 1], ch.dy, p.J_tf)[1] >= p.K, idx), " of ", length(idx), " patch cells on")
end

function part_f(p)
    for ts in (0.5, 1.0, 1.5, 2.0, 5.0)
        ch0, a, b = surface_vessel(p, 200e-6, 0.0)
        r0 = run_surface(p, ch0; x0 = a, x1 = b, t_end = ts, stop_when_steady = false, save = true)
        ch, a2, b2 = surface_vessel(p, 200e-6, 40.0)
        (ch.nx == ch0.nx && ch.ny == ch0.ny) || error("grids differ")
        r = run_surface(p, ch; x0 = a2, x1 = b2, A_init = r0.A, save = true)
        println("F still for ", ts, " s, then 40 s^-1: on=", r.on, "  wall ", round(r.Awall, digits = 3),
                " nM, steady=", r.steady, ", ", cells_on(p, ch, r.A, a2, b2),
                "  (wall after the still period ", round(r0.Awall, digits = 3), " nM)"); flush(stdout)
    end
    # the shear ramped up from 0 to 40 s^-1 over Tr seconds (a staircase of 0.1 s steps), then held
    for Tr in (2.0, 5.0)
        ch0, a, b = surface_vessel(p, 200e-6, 0.0)
        A = zeros(ch0.nx, ch0.ny)
        nseg = round(Int, Tr / 0.1)
        for k in 1:nseg
            chk, ak, bk = surface_vessel(p, 200e-6, 40.0 * (k - 0.5) / nseg)
            A = run_surface(p, chk; x0 = ak, x1 = bk, A_init = A, t_end = Tr / nseg, stop_when_steady = false, save = true).A
        end
        ch, a2, b2 = surface_vessel(p, 200e-6, 40.0)
        r = run_surface(p, ch; x0 = a2, x1 = b2, A_init = A, save = true)
        println("F shear ramped from 0 to 40 s^-1 over ", Tr, " s, then held: on=", r.on, "  wall ", round(r.Awall, digits = 3),
                " nM, steady=", r.steady, ", ", cells_on(p, ch, r.A, a2, b2)); flush(stdout)
    end
    # how big a push does the off state at 40 s^-1 survive? Scale the whole steady off field.
    ch, a, b = surface_vessel(p, 200e-6, 40.0)
    roff = run_surface(p, ch; x0 = a, x1 = b, save = true)
    for s in (1.5, 1.7, 2.0, 2.5)
        r = run_surface(p, ch; x0 = a, x1 = b, A_init = s .* roff.A, save = true)
        println("F off state at 40 s^-1 (wall ", round(roff.Awall, digits = 3), " nM) scaled by ", s, ": on=", r.on,
                "  wall ", round(r.Awall, digits = 3), " nM, steady=", r.steady, ", ", cells_on(p, ch, r.A, a, b)); flush(stdout)
    end
    # for comparison: an active start (the hysteresis check)
    A_on = zeros(ch.nx, ch.ny); A_on[:, 1:3] .= 3 * p.K
    r = run_surface(p, ch; x0 = a, x1 = b, A_init = A_on, save = true)
    println("F active start at 40 s^-1: on=", r.on, "  wall ", round(r.Awall, digits = 3), " nM, steady=", r.steady, ", ",
            cells_on(p, ch, r.A, a, b)); flush(stdout)
end

# Scaling: the fold argument says the switch shear depends on J_tf*J_amp/K^2 (to the 3/2 power)
function part_g(p)
    base = switch_shear(p, 200e-6; lo = 1.0, hi = 300.0, tol = 0.005).gamma_crit
    println("G base: switch shear ", fmt(base), " s^-1"); flush(stdout)
    cases = [("J_tf/4", SurfaceClotting(J_tf = p.J_tf / 4), 1 / 4), ("J_tf/2", SurfaceClotting(J_tf = p.J_tf / 2), 1 / 2),
             ("J_tf*2", SurfaceClotting(J_tf = p.J_tf * 2), 2.0), ("J_amp/2", SurfaceClotting(J_amp = p.J_amp / 2), 1 / 2),
             ("K*sqrt2", SurfaceClotting(K = p.K * sqrt(2)), 1 / 2)]
    for (name, q, prod) in cases
        g = switch_shear(q, 200e-6; lo = 0.5, hi = 300.0, tol = 0.005).gamma_crit
        println("G ", rpad(name, 8), ": switch shear ", rpad(fmt(g), 7), " s^-1   ratio to base ", fmt(g / base),
                "   (J_tf*J_amp/K^2)^(3/2) predicts ", fmt(prod^1.5)); flush(stdout)
    end
end

# Robustness: four times the amplification (J_amp = 4e-4) with J_tf/4 keeps J_tf*J_amp fixed, so
# the switch shear should barely move. dy = 0.8 um keeps the wall reconstruction well posed.
function part_h(p)
    q = SurfaceClotting(J_tf = p.J_tf / 4, J_amp = 4 * p.J_amp)
    kw = (dx = 4e-6, dy = 0.8e-6)
    g = switch_shear(q, 200e-6; lo = 5.0, hi = 120.0, tol = 0.01, kw...)
    println("H J_amp=4e-4, J_tf/4 (dx = 4 um, dy = 0.8 um): switch shear of a 200 um patch ", fmt(g.gamma_crit), " s^-1"); flush(stdout)
    ch, a, b = surface_vessel(q, 200e-6, 1.3 * g.gamma_crit; kw...)
    rc = run_surface(q, ch; x0 = a, x1 = b)
    A_on = zeros(ch.nx, ch.ny); A_on[:, 1:8] .= 3q.K
    ro = run_surface(q, ch; x0 = a, x1 = b, A_init = A_on)
    println("H at 1.3x the switch: clean on=", rc.on, " (", round(rc.Awall, digits = 3), " nM), active start on=", ro.on,
            " (", round(ro.Awall, digits = 2), " nM)"); flush(stdout)
    gH = switch_shear(q, 200e-6; lo = 5.0, hi = 120.0, tol = 0.01, H = 1e-4, kw...)
    println("H vessel 100 um tall: switch shear ", fmt(gH.gamma_crit), " s^-1"); flush(stdout)
end

# The upper end of the bistable window. Take the steady "on" state of a 200 um patch at
# 40 s^-1, step the shear up, and bisect for the shear at which it shuts off.
function part_i(p)
    ch, a, b = surface_vessel(p, 200e-6, 40.0)
    A_on = zeros(ch.nx, ch.ny); A_on[:, 1:3] .= 3 * p.K
    r40 = run_surface(p, ch; x0 = a, x1 = b, A_init = A_on, save = true)
    r40.on || error("part i: the active start did not stay on at 40 s^-1")
    function step_to(g)
        chg, ag, bg = surface_vessel(p, 200e-6, g)
        (chg.nx == ch.nx && chg.ny == ch.ny) || error("grids differ")
        run_surface(p, chg; x0 = ag, x1 = bg, A_init = r40.A, t_end = 2000.0)
    end
    lo, hi = 40.0, 160.0
    rhi = step_to(hi)
    rhi.on && error("part i: still on at $(hi) s^-1")
    rlo = r40
    while hi / lo > 1.01
        mid = sqrt(lo * hi)
        r = step_to(mid)
        r.on ? (lo = mid; rlo = r) : (hi = mid; rhi = r)
    end
    println("I washout: a 200 um patch on at 40 s^-1 (wall ", round(r40.Awall, digits = 2), " nM), stepped up in shear,",
            " stays on at ", fmt(lo), " s^-1 (", round(rlo.Awall, digits = 2), " nM, steady=", rlo.steady,
            ") and shuts off at ", fmt(hi), " s^-1 (", round(rhi.Awall, digits = 3), " nM, steady=", rhi.steady, ")"); flush(stdout)
end

# The fold needs the assumed cooperativity n = 2 (and the chosen strong amplification). With
# n = 1 (all else the same), clean plasma and an active start should end in one state at
# every shear rate, with no jump.
function part_j(p)
    p1 = SurfaceClotting(n = 1.0)
    for g in (5.0, 10.0, 25.0, 40.0, 80.0)
        ch, a, b = surface_vessel(p1, 200e-6, g)
        rc = run_surface(p1, ch; x0 = a, x1 = b)
        A_on = zeros(ch.nx, ch.ny); A_on[:, 1:3] .= 3 * p1.K
        ro = run_surface(p1, ch; x0 = a, x1 = b, A_init = A_on)
        println("J n=1, 200 um patch at ", g, " s^-1: wall ", round(rc.Awall, digits = 2), " nM from clean plasma, ",
                round(ro.Awall, digits = 2), " nM from an active start (steady: ", rc.steady && ro.steady, ")"); flush(stdout)
    end
end

p = SurfaceClotting()
part = ARGS[1]
Dict("a" => part_a, "b" => part_b, "c" => part_c, "d" => part_d, "e" => part_e,
     "f" => part_f, "g" => part_g, "h" => part_h, "i" => part_i, "j" => part_j)[part](p)
