# Step 2 of the HemoOS plan: a tissue-factor patch on the wall of a flowing vessel.
# Checks the model against Shen et al. (2008) and draws the two Step 2 figures.
#
#   julia --project=. scripts/step2.jl          checks + figures (about 15-20 minutes)
#   julia --project=. scripts/step2.jl quick    checks only (about 1-2 minutes)
#
# Model: src/surface.jl. Notes and evidence: refs/step2_notes.md.
using HemoOS

const OUT = joinpath(@__DIR__, "..", "results")
const FIG = joinpath(@__DIR__, "..", "figures")

function run_one(p, Lp, g; start_on = false, kw...)
    ch, a, b = surface_vessel(p, Lp, g; kw...)
    if start_on
        A = zeros(ch.nx, ch.ny)
        A[:, 1:3] .= 3p.K
        return run_surface(p, ch; x0 = a, x1 = b, A_init = A)
    end
    run_surface(p, ch; x0 = a, x1 = b)
end

um(x) = fmt_g(round(x * 1e6))

function main(args)
    quick = !isempty(args) && args[1] == "quick"
    mkpath(OUT); mkpath(FIG)
    p = SurfaceClotting()
    lines = String[]
    results = Bool[]
    say(s) = (println(s); push!(lines, s); flush(stdout))
    check(label, ok) = (push!(results, ok); say((ok ? "PASS  " : "FAIL  ") * label))

    say("HemoOS Step 2: tissue-factor patch under flow (model: src/surface.jl)")
    say("parameters: J_tf = $(p.J_tf), J_amp = $(p.J_amp) nM*m/s, K = $(p.K) nM, n = $(p.n), " *
        "antithrombin rate = $(fmt_g(p.kinh)) 1/s (k41*[ATIII] from Step 1), D = $(p.D) m^2/s")
    say("a patch is ON (initiated) when the thrombin at the wall reaches K = $(p.K) nM, starting from clean plasma")
    say("")

    say("Shen et al. 2008, 200 um patch (grade A; inside the calibration bracket, so built in):")
    r5 = run_one(p, 200e-6, 5.0)
    check("on at 5 s^-1           (wall thrombin $(fmt_fixed(r5.Awall, 2)) nM)", r5.on)
    r40 = run_one(p, 200e-6, 40.0)
    check("off at 40 s^-1         (wall thrombin $(fmt_fixed(r40.Awall, 3)) nM)", !r40.on)
    say("Shen et al. 2008, at 40 s^-1 a patch of about 400 um is at threshold (grade B; built in by the calibration):")
    r400 = run_one(p, 400e-6, 40.0)
    check("400 um patch on at 40 s^-1 (wall thrombin $(fmt_fixed(r400.Awall, 2)) nM)", r400.on)
    say("Within the model (cooperativity n = 2 assumed), the threshold is a switch, not a gradual decline:")
    a = run_one(p, 200e-6, 25.0)
    b = run_one(p, 200e-6, 32.0)
    check("on at 25 s^-1, off at 32 s^-1, wall thrombin drops x$(fmt_g(round(a.Awall / b.Awall)))", a.on && !b.on && a.Awall / b.Awall > 10)
    h = run_one(p, 200e-6, 40.0; start_on = true)
    check("hysteresis: a patch already on stays on at 40 s^-1 ($(fmt_fixed(h.Awall, 2)) nM)", h.on)
    say("Shear rate sets the threshold, not flow rate (Shen 2008's main finding; this check is partly built in):")
    q1 = run_one(p, 200e-6, 10.0; H = 200e-6)
    q2 = run_one(p, 200e-6, 40.0; H = 100e-6)
    check("same flow rate, two vessels: 200 um tall at 10 s^-1 on, 100 um tall at 40 s^-1 off", q1.on && !q2.on)

    if !quick
        say("")
        say("Figure 1: wall thrombin against shear rate, 200 um patch (from clean plasma, and from a patch already on)")
        gammas = [2.0, 3, 5, 7, 10, 14, 20, 24, 28, 32, 40, 56, 60, 64, 80]   # 60 and 64 bracket the washout
        clean = Float64[]; fromon = Float64[]
        for g in gammas
            push!(clean, run_one(p, 200e-6, g).Awall)
            push!(fromon, run_one(p, 200e-6, g; start_on = true).Awall)
            say("  shear $(lpad(fmt_g(g), 3)) s^-1: clean $(lpad(fmt_fixed(clean[end], 3), 8)) nM   already on $(lpad(fmt_fixed(fromon[end], 3), 8)) nM")
        end
        open(joinpath(OUT, "step2_switch_curve.csv"), "w") do f
            println(f, "shear_per_s,wall_thrombin_clean_nM,wall_thrombin_from_on_nM")
            for i in eachindex(gammas)
                println(f, fmt_g(gammas[i]), ",", fmt_sci(clean[i], 6), ",", fmt_sci(fromon[i], 6))
            end
        end
        svg_lines(joinpath(FIG, "step2_switch_curve.svg"),
                  [(x = gammas, y = clean, label = "from clean plasma", color = "#2a78d6", marker = true),
                   (x = gammas, y = fromon, label = "patch already on", color = "#eb6834", marker = true, dash = "6,4")];
                  xlog = true, ylog = true, xlabel = "wall shear rate (1/s)", ylabel = "thrombin at the wall (nM)",
                  title = "200 um TF patch: an on/off switch with hysteresis",
                  hlines = [(p.K, "K = $(fmt_g(p.K)) nM")], vlines = [(5.0, "Shen: on"), (40.0, "Shen: off")],
                  legend = :bottomleft)

        say("")
        say("Figure 2: switch shear against patch length; vessel-height check")
        Ls = [100e-6, 200e-6, 400e-6]
        gc = Float64[]
        for Lp in Ls
            g = switch_shear(p, Lp; lo = 2.0, hi = 200.0, tol = 0.01)
            push!(gc, g.gamma_crit)
            say("  patch $(lpad(um(Lp), 3)) um: switches at $(fmt_fixed(g.gamma_crit, 2)) s^-1 $(g.note)")
        end
        Hs = [100e-6, 400e-6]
        gH = Float64[]
        for H in Hs
            g = switch_shear(p, 200e-6; lo = 2.0, hi = 200.0, tol = 0.01, H = H)
            push!(gH, g.gamma_crit)
            say("  vessel $(lpad(um(H), 3)) um tall, 200 um patch: switches at $(fmt_fixed(g.gamma_crit, 2)) s^-1")
        end
        g200 = gc[2]
        spread = (maximum([gH; g200]) - minimum([gH; g200])) / g200
        check("switch shear rises with patch length", issorted(gc))
        check("vessel height changes the switch shear by under 10% (spread $(fmt_fixed(100 * spread, 1))%)", spread < 0.10)
        Lstar = Ls[2] + (40 - gc[2]) * (Ls[3] - Ls[2]) / (gc[3] - gc[2])
        check("threshold patch at 40 s^-1 = $(um(Lstar)) um, inside 200-400 um (Shen: about 400 um)", 200e-6 < Lstar < 400e-6)
        open(joinpath(OUT, "step2_switch_shear.csv"), "w") do f
            println(f, "patch_um,vessel_height_um,switch_shear_per_s")
            for i in eachindex(Ls); println(f, um(Ls[i]), ",200,", fmt_fixed(gc[i], 3)); end
            for i in eachindex(Hs); println(f, "200,", um(Hs[i]), ",", fmt_fixed(gH[i], 3)); end
        end
        svg_lines(joinpath(FIG, "step2_switch_shear.svg"),
                  [(x = Ls .* 1e6, y = gc, label = "model: switch shear", color = "#2a78d6", marker = true),
                   (x = [200.0], y = [5.0], label = "Shen 2008: initiates", color = "#1baf7a", marker = true, line = false),
                   (x = [200.0], y = [40.0], label = "Shen 2008: no initiation", color = "#c0392b", fill = "white", marker = true, line = false)];
                  xlabel = "patch length (um)", ylabel = "wall shear rate (1/s)",
                  title = "From clean plasma, a patch initiates below the line; above it, flow keeps it off",
                  xlim = (0.0, 450.0), ylim = (0.0, 65.0))
        say("wrote results/step2_switch_curve.csv, results/step2_switch_shear.csv, figures/step2_switch_curve.svg, figures/step2_switch_shear.svg")
    end

    say("")
    say("$(count(results)) of $(length(results)) checks passed")
    open(joinpath(OUT, quick ? "step2_checks_quick.txt" : "step2_checks.txt"), "w") do f
        foreach(l -> println(f, l), lines)
    end
    all(results) || exit(1)
end

main(ARGS)
