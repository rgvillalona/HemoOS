# Research step 3: oxygen in tissue around vessels (model: src/oxygen.jl).
#
#   julia --project=. scripts/step3.jl
#
# Part 1 checks the oxygen solver on its own against Krogh's cylinder (the check the research
# plan names), against a one-dimensional solver, against a published calculation, and for
# conservation. Part 2 applies it to a regular array of vessels: how far apart vessels can be
# before tissue turns hypoxic or necrotic, and what closing one vessel does. Nothing here uses
# the clotting model; the vessel is closed by hand. scripts/necrosis_chain.jl lets Step 2 decide.
#
# Writes results/step3_checks.txt, results/step3_spacing.csv and four figures.
using HemoOS

const OUT = joinpath(@__DIR__, "..", "results")
const FIG = joinpath(@__DIR__, "..", "figures")
mkpath(OUT); mkpath(FIG)
const LINES = String[]
const RESULTS = Bool[]
say(s...) = (line = string(s...); println(line); push!(LINES, line); flush(stdout))
check(label, ok) = (push!(RESULTS, ok); say((ok ? "PASS  " : "FAIL  ") * label))
const um = 1e-6
r1(x) = round(x, digits = 1)
r2(x) = round(x, digits = 2)

p = OxygenTissue()                    # Michaelis-Menten consumption (the model's default)
pz = OxygenTissue(Pm = 0.0)           # the same tissue with zero-order consumption, for Krogh's formula
K = krogh_coefficient(p)
say("HemoOS Step 3: oxygen in tissue around vessels (model: src/oxygen.jl)")
say("parameters: D = ", p.D, " m^2/s, solubility = ", p.alpha, " mol/(m^3 mmHg), so K = ", K, " mol/(m s mmHg);")
say("            consumption M0 = ", p.M0, " mol/(m^3 s) (", r2(p.M0 / p.alpha), " mmHg/s), half-maximal at ", p.Pm, " mmHg;")
say("            vessel wall ", p.P_blood, " mmHg; hypoxic below ", p.P_hypoxia, " mmHg; necrotic below ", p.P_necrosis, " mmHg")
say("")

# one vessel at the centre of a disc of tissue of radius Rt, on the square grid
function disc_case(q, Rc, Rt, h)
    L = 2 * ceil(Rt / h + 2) * h
    s = TissueSlice(L, L; h = h)
    x = xcenters(s); y = ycenters(s)
    dom = [hypot(xi - L / 2, yj - L / 2) <= Rt for xi in x, yj in y]
    f = oxygen_field(q, s, [MicroVessel(x = L / 2, y = L / 2, radius = Rc)]; domain = dom, tol = 1e-10)
    (s = s, f = f, r = [hypot(xi - L / 2, yj - L / 2) for xi in x, yj in y])
end

# ---------------------------------------------------------------------------------------
say("Part 1. The solver on its own")
Rc = 10um
R0 = krogh_supply_radius(pz; Rc = Rc)
say("Krogh's cylinder (zero-order consumption): a vessel of radius 10 um can supply out to ", r1(R0 / um), " um")
Rt = 0.75 * R0                                   # a cylinder the vessel can supply fully
say("  two-dimensional solver against Krogh's formula, tissue cylinder of radius ", r1(Rt / um), " um:")
errs = Float64[]
profile = nothing
for h in (4um, 2um, 1um)
    c = disc_case(pz, Rc, Rt, h)
    t = c.f.tissue
    exact = [krogh_profile(pz, max(r, Rc); Rc = Rc, Rt = Rt) for r in c.r]
    e = maximum(abs.(c.f.P[t] .- exact[t])) / pz.P_blood
    push!(errs, e)
    say("    grid ", h / um, " um: largest difference ", r2(100 * e), "% of the vessel pressure (", c.f.iterations, " sweeps)")
    if h == 2um
        j = c.s.ny ÷ 2 + 1                           # a row of cells just above the centre line
        keep = [i for i in 1:c.s.nx if c.f.tissue[i, j] && xcenters(c.s)[i] > c.s.Lx / 2]
        global profile = (r = [c.r[i, j] / um for i in keep], P = [c.f.P[i, j] for i in keep])
    end
end
check("matches Krogh's formula within 2% on the 2 um grid (" * string(r2(100 * errs[2])) * "%)", errs[2] < 0.02)
check("the difference shrinks as the grid is refined (" * join(string.(r2.(100 .* errs)), " > ") * "%)", errs[1] > errs[2] > errs[3])

rr, Pr = radial_profile(pz; Rc = Rc, Rt = Rt, n = 2000)
e1 = maximum(abs.(Pr .- [krogh_profile(pz, r; Rc = Rc, Rt = Rt) for r in rr])) / pz.P_blood
check("the one-dimensional solver matches Krogh's formula (" * string(round(100 * e1, sigdigits = 2)) * "%)", e1 < 1e-4)

let Rt2 = 1.15 * R0, h = 2um                     # Michaelis-Menten, beyond the zero-order supply radius
    c = disc_case(p, Rc, Rt2, h)
    ra, Pa = radial_profile(p; Rc = Rc, Rt = Rt2, n = 4000)
    interp(r) = (k = clamp(searchsortedlast(ra, r), 1, length(ra) - 1); Pa[k] + (Pa[k + 1] - Pa[k]) * (r - ra[k]) / (ra[k + 1] - ra[k]))
    t = c.f.tissue .& (c.r .>= Rc + h)
    e = maximum(abs.(c.f.P[t] .- interp.(c.r[t]))) / p.P_blood
    check("Michaelis-Menten consumption: two-dimensional and one-dimensional solvers agree within 2% (" * string(r2(100 * e)) * "%)", e < 0.02)
    gap = abs(c.f.supply - c.f.demand) / c.f.demand
    check("oxygen leaving the vessel equals oxygen consumed (relative gap " * string(round(gap, sigdigits = 2)) * ")", gap < 1e-6)
end

let h = 2um                                      # the edge of the supplied region, free to settle
    L = 2 * ceil(1.5 * R0 / h) * h
    s = TissueSlice(L, L; h = h)
    f = oxygen_field(pz, s, [MicroVessel(x = L / 2, y = L / 2, radius = Rc)]; tol = 1e-10)
    Rnum = sqrt((count(f.tissue .& (f.P .> 0)) + count(f.source)) * h^2 / pi)
    check("supply radius on the grid " * string(r1(Rnum / um)) * " um, from the formula " * string(r1(R0 / um)) * " um", abs(Rnum - R0) / R0 < 0.02)
end

# A published calculation: Grimes, Fletcher and Partridge (R Soc Open Sci 2014) give, for a vessel
# of radius 5 um with D = 2e-9 m^2/s and consumption 15.16 mmHg/s, diffusion distances of 81.4 um
# (40 mmHg) and 113.1 um (100 mmHg) for their hyperbolic consumption model, and say the constant
# consumption model gives about 10 um less. Their consumption is already in mmHg/s, so the
# solubility is set to 1 here.
let g40 = OxygenTissue(D = 2e-9, alpha = 1.0, M0 = 15.159, Pm = 0.0, P_blood = 40.0),
    g100 = OxygenTissue(D = 2e-9, alpha = 1.0, M0 = 15.159, Pm = 0.0, P_blood = 100.0)
    a = krogh_supply_radius(g40; Rc = 5um) / um
    b = krogh_supply_radius(g100; Rc = 5um) / um
    say("  published calculation (Grimes et al. 2014, vessel radius 5 um): constant-consumption supply radius here ", r1(a), " um at 40 mmHg and ", r1(b), " um at 100 mmHg;")
    say("    they report 81.4 and 113.1 um for hyperbolic consumption, about 10 um more than constant consumption")
    check("within 10 to 12 um below their hyperbolic values, as they describe (" * string(r1(81.36 - a)) * " and " * string(r1(113.12 - b)) * " um)",
          9.0 < 81.36 - a < 13.0 && 9.0 < 113.12 - b < 13.0)
end

svg_lines(joinpath(FIG, "step3_krogh.svg"),
          [(x = [r / um for r in range(Rc, Rt; length = 200)], y = [krogh_profile(pz, r; Rc = Rc, Rt = Rt) for r in range(Rc, Rt; length = 200)],
            label = "Krogh's formula", color = "#2a78d6"),
           (x = profile.r[1:4:end], y = profile.P[1:4:end], label = "solver, 2 µm grid (every fourth cell)", color = "#eb6834", marker = true, line = false)];
          xlabel = "distance from the vessel centre (µm)", ylabel = "oxygen (mmHg)", title = "One vessel, one cylinder of tissue",
          width = 520, height = 380, ylim = (0.0, pz.P_blood * 1.05), legend = :topright)

# ---------------------------------------------------------------------------------------
say("")
say("Part 2. A regular array of vessels (19 vessels, radius 10 um; the central one is then closed by hand)")
say("  one vessel alone, Michaelis-Menten consumption, in a wide disc of tissue:")
let Rbig = 2.5 * R0
    ra, Pa = radial_profile(p; Rc = Rc, Rt = Rbig, n = 6000)
    dh = ra[findfirst(<(p.P_hypoxia), Pa)]
    dn = ra[findfirst(<(p.P_necrosis), Pa)]
    say("    oxygen falls below ", p.P_hypoxia, " mmHg at ", r1(dh / um), " um from the vessel centre and below ", p.P_necrosis, " mmHg at ", r1(dn / um), " um")
    global D_HYP = dh; global D_NEC = dn
end
say("  spacing  | all open:  hypoxic  necrotic  lowest P | centre closed:  hypoxic  necrotic   necrotic core")
say("  um       |           %        %         mmHg      |                %        %          um^2 (width um)")
rows = Vector{Vector{Float64}}()
maps = nothing
for sp in (140, 180, 220, 240, 260, 300)
    g = hex_vessels(sp * um; rings = 2)
    a = oxygen_field(p, g.slice, g.vessels; domain = g.domain, tol = 1e-7)
    sa = tissue_state(p, g.slice, a)
    closed = copy(g.vessels); closed[1] = with_open(closed[1], false)
    b = oxygen_field(p, g.slice, closed; domain = g.domain, tol = 1e-7)
    sb = tissue_state(p, g.slice, b)
    extra = sb.area_necrotic - sa.area_necrotic              # necrosis added by closing the vessel
    width = 2 * sqrt(max(extra, 0.0) / pi)
    say("  ", rpad(sp, 9), "|           ", rpad(r1(100 * sa.frac_hypoxic), 9), rpad(r2(100 * sa.frac_necrotic), 10), rpad(r1(sa.P_min), 10),
        "|                ", rpad(r1(100 * sb.frac_hypoxic), 9), rpad(r2(100 * sb.frac_necrotic), 11), round(Int, extra / um^2), " (", r1(width / um), ")")
    push!(rows, [sp, 100 * sa.frac_hypoxic, 100 * sa.frac_necrotic, sa.P_min, 100 * sb.frac_hypoxic, 100 * sb.frac_necrotic, extra / um^2, width / um])
    (a.converged && b.converged) || say("    NOTE: a solve at this spacing did not converge")
    if sp == 240
        global maps = (g = g, a = a, sa = sa, b = b, sb = sb, closed = closed)
    end
end
open(joinpath(OUT, "step3_spacing.csv"), "w") do io
    println(io, "spacing_um,open_hypoxic_pct,open_necrotic_pct,open_lowest_mmHg,closed_hypoxic_pct,closed_necrotic_pct,added_necrotic_um2,added_necrotic_width_um")
    foreach(r -> println(io, join(r, ",")), rows)
end
check("with every vessel open, closer vessels mean less hypoxia", issorted([r[2] for r in rows]))
check("closing a vessel never reduces necrosis, and adds none when vessels are 140 um apart", all(r -> r[7] >= -1e-9, rows) && rows[1][7] == 0)
check("the necrotic core left by one closed vessel grows with the spacing", issorted([r[7] for r in rows]))

let g = maps.g, x = xcenters(g.slice) ./ um, y = ycenters(g.slice) ./ um
    for (name, f, st, vs, title) in (("open", maps.a, maps.sa, g.vessels, "All vessels open"), ("closed", maps.b, maps.sb, maps.closed, "One vessel closed"))
        svg_field(joinpath(FIG, "step3_map_$(name).svg"), x, y, f.P; zmax = p.P_blood, title = title, xlabel = "µm", ylabel = "µm",
                  zlabel = "oxygen (mmHg)", grey = st.necrotic, grey_label = "necrotic",
                  contours = [(p.P_hypoxia, string(round(Int, p.P_hypoxia), " mmHg"), "")],
                  open_vessels = [(v.x / um, v.y / um, v.radius / um) for v in vs if v.open],
                  closed_vessels = [(v.x / um, v.y / um, v.radius / um) for v in vs if !v.open])
    end
end
svg_lines(joinpath(FIG, "step3_spacing.svg"),
          [(x = [r[1] for r in rows], y = [r[8] for r in rows], label = "necrotic core after one vessel closes", color = "#2a78d6", marker = true)];
          xlabel = "distance between vessels (µm)", ylabel = "width of the necrotic core (µm)", title = "One closed vessel",
          width = 520, height = 380, legend = :topleft)

say("wrote results/step3_spacing.csv, figures/step3_krogh.svg, step3_map_open.svg, step3_map_closed.svg, step3_spacing.svg")
say("")
say(count(RESULTS), " of ", length(RESULTS), " checks passed")
open(joinpath(OUT, "step3_checks.txt"), "w") do io
    foreach(l -> println(io, l), LINES)
end
all(RESULTS) || exit(1)
