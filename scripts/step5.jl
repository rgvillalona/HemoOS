# Research step 5: cells that live, change, move and die on the oxygen map.
#
#   julia --project=. -t auto scripts/step5.jl    (about 10 to 25 minutes; "-t auto" uses every processor core)
#   julia --project=. scripts/step5.jl quick      (parts 1 and 2 only, about 2 minutes)
#
# Step 3 put the label "necrotic" on tissue whose oxygen was below 0.7 mmHg. Nothing died and no
# time passed. Here the tissue holds cells (src/cells.jl, the model of Martinez-Gonzalez et al.
# 2012): they switch to a low-oxygen state, use less oxygen in it, move, grow, and die when they
# stay without oxygen. The questions: how long does necrosis take, and how much of the labelled
# tissue really dies?
#
# Part 1 checks the solver against exact answers. Part 2 runs the line between two vessels that
# the paper reports. Part 3 takes one working vessel alone and asks how far from it cells survive.
# Part 4 blocks a cluster of vessels in the Step 3 array and follows the tissue for ten days, with
# and without the cut in oxygen use by low-oxygen cells. Part 5 changes one assumption at a time.
#
# Writes results/step5.txt, step5_line.csv, step5_vessel.csv, step5_cluster.csv,
# step5_sensitivity.csv and figures/step5_*.svg, step5_cells.html.
# The 16 draws of the Step 3 array are in scripts/cells_in_array.jl (longer).
using HemoOS

const OUT = joinpath(@__DIR__, "..", "results")
const FIG = joinpath(@__DIR__, "..", "figures")
mkpath(OUT); mkpath(FIG)
const LINES = String[]
const RESULTS = Bool[]
say(s...) = (line = string(s...); println(line); push!(LINES, line); flush(stdout))
check(label, ok) = (push!(RESULTS, ok); say((ok ? "PASS  " : "FAIL  ") * label))
const um = 1e-6
const hour = 3600.0
const day = 86400.0
r1(x) = round(x, digits = 1)
r2(x) = round(x, digits = 2)
quick = "quick" in ARGS
suffix = quick ? "_quick" : ""
# time (s) at which column `col` of a history first reaches `level` (by default half of its last value),
# read between two records along a straight line
function time_to_reach(hist; col = 4, level = hist[end][col] / 2)
    k = findfirst(r -> r[col] >= level, hist)
    (k === nothing || level <= 0) && return NaN
    k == 1 && return hist[1][1]
    a, b = hist[k - 1], hist[k]
    a[1] + (b[1] - a[1]) * (level - a[col]) / (b[col] - a[col])
end

tissue = OxygenTissue()
model = CellModel()
say("HemoOS Step 5: cells on the oxygen map (model: src/cells.jl)")
say("cell model of Martinez-Gonzalez et al. (2012): cells switch to a low-oxygen state below ", tissue.P_hypoxia, " mmHg in about ",
    r1(model.tau_nh / hour), " h and back in ", r1(model.tau_hn / hour), " h;")
say("  in that state they use ", model.use_h, " of the oxygen, move ", r1(model.D_h / model.D_n), " times faster and grow in ", r1(model.tau_h / hour),
    " h instead of ", r1(model.tau_n / hour), " h; below ", tissue.P_necrosis, " mmHg they die with a mean time of ", r1(model.tau_hd / hour), " h")
say("")

# ---------------------------------------------------------------------------------------
say("Part 1. The solver on its own")
# 1a. every cell present: the Step 3 field
let geom = hex_vessels(180um; rings = 2, h = 4um)
    vs = [k == 1 ? with_open(v, false) : v for (k, v) in enumerate(geom.vessels)]
    f = oxygen_field(tissue, geom.slice, vs; domain = geom.domain, tol = 1e-8)
    G = cell_grid(geom.slice, vs; domain = geom.domain)
    st = tissue_cells(G)
    settle_oxygen!(st, model, tissue, G; cold = true, tol = 1e-8)
    Pf = copy(f.P); Pf[isnan.(Pf)] .= 0.0
    check("with every cell present the oxygen field is the Step 3 field, digit for digit (largest difference $(maximum(abs.(Pf .- st.P))) mmHg)", Pf == st.P)
end
# 1b. a dead shell around a vessel: Krogh's formula inside, flat outside
let pz = OxygenTissue(Pm = 0.0), Rc = 10um, Rd = 70um, h = 2um, half = 110um
    s = TissueSlice(2half, 2half; h = h)
    xs = xcenters(s)
    dist = [hypot(x - half, y - half) for x in xs, y in xs]
    G = cell_grid(s, [MicroVessel(x = half, y = half, radius = Rc)]; domain = dist .<= 100um)
    st = tissue_cells(G; n0 = Float64.(dist .<= Rd))
    settle_oxygen!(st, model, pz, G; cold = true, tol = 1e-10)
    edge = krogh_profile(pz, Rd; Rc = Rc, Rt = Rd)
    shell = [st.P[i, j] for i in eachindex(xs), j in eachindex(xs) if G.tissue[i, j] && dist[i, j] > Rd + 2h]
    worst = maximum(abs(st.P[i, j] - krogh_profile(pz, dist[i, j]; Rc = Rc, Rt = Rd)) for i in eachindex(xs), j in eachindex(xs) if G.tissue[i, j] && Rc + 2h < dist[i, j] < Rd - 2h)
    say("  living cells out to ", r1(Rd / um), " um around a vessel, dead beyond: the formula gives ", r2(edge), " mmHg at the edge of the living cells;")
    say("    the dead shell holds ", r2(minimum(shell)), " to ", r2(maximum(shell)), " mmHg; largest difference from the formula among the living cells ", r2(100 * worst / pz.P_blood), "% of the vessel pressure")
    check("dead tissue uses no oxygen: flat pressure in the dead shell, Krogh's formula inside it (within 2%)",
          maximum(shell) - minimum(shell) < 0.01 * pz.P_blood && abs(sum(shell) / length(shell) - edge) < 0.02 * pz.P_blood && worst < 0.02 * pz.P_blood)
end
# 1c. movement keeps every cell and spreads at 2 D t
let h = 2um, D = 5e-15, T = 20hour
    mm = CellModel(D_n = D, D_h = D / 2, tau_n = Inf, tau_h = Inf, tau_nh = Inf, tau_hn = Inf, tau_hd = Inf)
    s = TissueSlice(400um, 3h; h = h)
    G = cell_grid(s, MicroVessel[])
    x = xcenters(s)
    bump = [0.5 * exp(-((xi - 200um) / 12um)^2 / 2) for xi in x, j in 1:3]
    st = tissue_cells(G; n0 = bump, g0 = bump)
    var(f) = (w = f[:, 2]; mu = sum(w .* x) / sum(w); sum(w .* (x .- mu) .^ 2) / sum(w))
    n0, v0 = sum(st.n), var(st.n)
    for _ in 1:40
        step_cells!(st, mm, tissue, G, T / 40)
    end
    lost = abs(sum(st.n) - n0) / n0
    spread = (var(st.n) - v0) / (2 * D * T)
    # the loss is rounding error of the order of 1e-16; its digits differ between machines, so it is not printed in full
    say("  movement alone for ", r1(T / hour), " h: share of the cells lost or gained ", lost < 1e-12 ? "below 1e-12" : string(lost), "; growth of the variance over 2 D t = ", round(spread, digits = 4))
    check("movement keeps every cell (to 1e-10) and spreads at the stated rate (within 1%)", lost < 1e-10 && abs(spread - 1) < 0.01)
end
# 1d. no oxygen at all: normoxic -> low-oxygen state -> dead, two exponentials
let G = cell_grid(TissueSlice(24um, 24um; h = 4um), MicroVessel[])
    chain = CellModel(D_n = 0.0, D_h = 0.0, tau_n = Inf, tau_h = Inf, dP = 0.0)
    st = tissue_cells(G); settle_oxygen!(st, chain, tissue, G; cold = true)
    out = advance!(st, chain, tissue, G, 3day; dt = 300.0, record_every = hour)
    k1, k2 = 1 / chain.tau_nh, 1 / chain.tau_hd
    exact = 1 - exp(-k1 * 3day) - k1 / (k2 - k1) * (exp(-k1 * 3day) - exp(-k2 * 3day))
    half = time_to_reach(out.history; level = 0.5) / hour
    half_exact = chain.tau_hd * log(2 * chain.tau_hd / (chain.tau_hd - chain.tau_nh)) / hour      # from the same two exponentials, the fast one having died out
    say("  tissue with no oxygen at all: dead after 3 days ", round(st.d[3, 3], digits = 5), ", exact ", round(exact, digits = 5), "; half of the cells are dead after ", r1(half), " h (exact ", r1(half_exact), " h)")
    check("death without oxygen follows the exact curve (within 2e-4), and half the cells are dead at the exact time (within 0.1 h)", abs(st.d[3, 3] - exact) < 2e-4 && abs(half - half_exact) < 0.1)
end
# 1e. an invading front: Fisher's speed, reached slowly from below
function front_speeds(h)
    nx = round(Int, 800um / h) + 2
    p = OxygenTissue(M0 = 7.4e-6)                       # almost no oxygen use: the tissue stays well supplied
    s = TissueSlice(nx * h, 3h; h = h)
    fixed = falses(nx, 3); fixed[1, :] .= true; fixed[nx, :] .= true
    G = cell_grid(s, MicroVessel[]; fixed = fixed)
    x = [(i - 1.5) * h for i in 1:nx]
    st = tissue_cells(G; n0 = [0 < x[i] <= 100um ? 1.0 : 0.0 for i in 1:nx, j in 1:3])
    settle_oxygen!(st, model, p, G; cold = true)
    front() = (i = findlast(k -> st.n[k, 2] >= 0.5, 2:nx - 1) + 1; x[i] + h * (st.n[i, 2] - 0.5) / (st.n[i, 2] - st.n[i + 1, 2]))
    advance!(st, model, p, G, 6day); a = front()
    advance!(st, model, p, G, 14day); b = front()
    advance!(st, model, p, G, 30day); c = front()
    (early = (b - a) / (8day), late = (c - b) / (16day))
end
fisher = front_speeds(2um)
fisher_fine = front_speeds(1um)
cstar = fisher_speed(model.D_n, model.tau_n)
# A front that starts from a block of cells lags behind Fisher's speed c. For long times its
# position is c t - (3/2) sqrt(D tau) ln t (Bramson 1983), so its mean speed between t1 and t2 is
# about the value below. At the days measured here the law is not yet exact (the next term of
# the series is not small), so the check allows 3%.
lagged(t1, t2) = cstar - 1.5 * sqrt(model.D_n * model.tau_n) * log(t2 / t1) / (t2 - t1)
say("  a front of well-supplied cells moves at ", r2(fisher.early / um * day), " um/day between days 6 and 14 and at ", r2(fisher.late / um * day), " um/day between days 14 and 30;")
say("    Fisher's speed 2 sqrt(D/tau) is ", r2(cstar / um * day), " um/day and is reached slowly from below: the long-time law for such a front gives ", r2(lagged(6day, 14day) / um * day), " and ",
    r2(lagged(14day, 30day) / um * day), " um/day for those days")
say("    on a grid twice as fine (1 um instead of 2 um) the front moves at ", r2(fisher_fine.early / um * day), " and ", r2(fisher_fine.late / um * day),
    " um/day (Fisher's speed for cells in the low-oxygen state is ", r2(fisher_speed(model.D_h, model.tau_h) / um * day), " um/day)")
check("the front stays below Fisher's speed, within 3% of the long-time law, and a finer grid changes it by less than 1%",
      fisher.early < fisher.late < cstar && abs(fisher.early / lagged(6day, 14day) - 1) < 0.03 && abs(fisher.late / lagged(14day, 30day) - 1) < 0.03 &&
      abs(fisher_fine.early / fisher.early - 1) < 0.01 && abs(fisher_fine.late / fisher.late - 1) < 0.01)
say("")

# ---------------------------------------------------------------------------------------
say("Part 2. The line between two vessels of Martinez-Gonzalez et al. (2012)")
say("  cells fill the half of the line next to one vessel; that vessel is blocked at time 0, or stays open")
# the line: tissue from x = 0 to L, a working vessel at x = L, the other vessel at x = 0
function line_run(m::CellModel, p::OxygenTissue; L, both, h = 2um, days = 16.0, dt = 300.0, tol = 1e-5)
    nx = round(Int, L / h) + 2
    s = TissueSlice(nx * h, 3h; h = h)
    fixed = falses(nx, 3); fixed[nx, :] .= true
    both && (fixed[1, :] .= true)
    dom = trues(nx, 3); both || (dom[1, :] .= false)
    G = cell_grid(s, MicroVessel[]; domain = dom, fixed = fixed)
    x = [(i - 1.5) * h for i in 1:nx]
    st = tissue_cells(G; n0 = [0 < x[i] <= L / 2 ? 1.0 : 0.0 for i in 1:nx, j in 1:3])
    settle_oxygen!(st, m, p, G; cold = true, tol = 1e-6)
    start = cell_summary(st, p, G)
    t_hit = NaN
    hist = NTuple{8,Float64}[]
    while st.t < days * day - 1
        advance!(st, m, p, G, st.t + hour; dt = dt, oxygen_tol = tol, record_every = hour, history = hist)
        isnan(t_hit) && st.n[nx - 1, 2] + st.g[nx - 1, 2] >= 0.45 && (t_hit = st.t / day)
    end
    core = count(i -> st.d[i, 2] > st.n[i, 2] + st.g[i, 2], 2:nx - 1) * h
    (t_hit = t_hit, core = core, dead = sum(st.d[2:nx - 1, 2]) * h, start = start, st = st, x = x, hist = hist)
end
line_rows = Vector{Vector{Any}}()
for L in (300um, 400um)
    b = line_run(model, tissue; L = L, both = false)
    o = line_run(model, tissue; L = L, both = true)
    f = line_run(CellModel(use_h = 1.0), tissue; L = L, both = false)
    push!(line_rows, Any[L / um, b.t_hit, o.t_hit, b.core / um, f.core / um, 100 * b.start.anoxic, b.dead / um, f.dead / um])
    say("  vessels ", r1(L / um), " um apart: the far vessel is reached (cell density 0.45 next to it) after ", r2(b.t_hit), " days with the block and ", r2(o.t_hit), " days without;")
    say("    mostly-dead core after 16 days ", r1(b.core / um), " um (", r1(f.core / um), " um if low-oxygen cells keep the full oxygen use); at time 0, ",
        r1(100 * b.start.anoxic), "% of the line is below ", tissue.P_necrosis, " mmHg")
end
say("  the paper reports 8 days with the block and 13.5 days without (300 um), and dead cores of about 30 um (300 um) and 60 um (400 um);")
say("    its 400 um case starts with a few cells already at the far vessel, which is not done here")
check("with a blocked vessel the far vessel is reached sooner than without, at both distances", all(r[2] < r[3] - 1 for r in line_rows))
check("300 um apart: within 2 days of the paper's 8 and 13.5 days", abs(line_rows[1][2] - 8) <= 2 && abs(line_rows[1][3] - 13.5) <= 2)
# how much oxygen use would give the paper's dead core?
say("  the same blocked line (300 um) with the tissue's oxygen use scaled (the paper's own oxygen supply cannot be recovered from its text):")
core_scan = Tuple{Float64,Float64,Float64}[]
for f in (1.0, 2.0, 4.0, 8.0)
    r = line_run(model, OxygenTissue(M0 = f * tissue.M0); L = 300um, both = false)
    push!(core_scan, (f, r.core / um, r.t_hit))
    say("    oxygen use x ", r1(f), ": mostly-dead core ", r1(r.core / um), " um, far vessel reached after ", r2(r.t_hit), " days")
end
check("more oxygen use never shrinks the dead core", all(core_scan[k][2] >= core_scan[k - 1][2] for k in 2:length(core_scan)))
twice = [line_run(model, OxygenTissue(M0 = 2 * tissue.M0); L = L, both = false) for L in (300um, 400um)]
twice_open = line_run(model, OxygenTissue(M0 = 2 * tissue.M0); L = 300um, both = true)
say("  with twice the oxygen use: dead cores ", r1(twice[1].core / um), " um (300 um apart) and ", r1(twice[2].core / um), " um (400 um apart), against the paper's about 30 and 60 um;")
say("    300 um apart the far vessel is reached after ", r2(twice[1].t_hit), " days with the block and ", r2(twice_open.t_hit), " days without (paper: 8 and 13.5)")
# time step and oxygen tolerance, on a line where cells die (300 um apart, twice the oxygen use)
let a = twice[1]
    b = line_run(model, OxygenTissue(M0 = 2 * tissue.M0); L = 300um, both = false, dt = 150.0)
    c = line_run(model, OxygenTissue(M0 = 2 * tissue.M0); L = 300um, both = false, tol = 1e-7)
    say("  on that line, halving the time step moves the arrival time from ", r2(a.t_hit), " to ", r2(b.t_hit), " days and the dead material from ", round(a.dead / um, digits = 3), " to ",
        round(b.dead / um, digits = 3), " um; an oxygen tolerance 100 times tighter gives ", r2(c.t_hit), " days and ", round(c.dead / um, digits = 3), " um")
    check("halving the time step or tightening the oxygen tolerance changes the arrival time by less than 2% and the dead material by less than 0.5%",
          abs(b.t_hit - a.t_hit) <= 0.02 * a.t_hit + 1 / 24 && abs(c.t_hit - a.t_hit) <= 0.02 * a.t_hit + 1 / 24 &&
          abs(b.dead / a.dead - 1) < 0.005 && abs(c.dead / a.dead - 1) < 0.005)
end
open(joinpath(OUT, "step5_line$(suffix).csv"), "w") do io
    println(io, "vessel_distance_um,days_to_far_vessel_blocked,days_to_far_vessel_open,dead_core_um,dead_core_um_full_use,line_below_0p7_at_start_pct,dead_material_um,dead_material_um_full_use")
    foreach(r -> println(io, join(r, ",")), line_rows)
    println(io, "oxygen_use_factor,dead_core_um,days_to_far_vessel")
    foreach(r -> println(io, join(r, ",")), core_scan)
    println(io, "twice_the_oxygen_use_distance_um,dead_core_um,days_to_far_vessel_blocked")
    println(io, "300,", twice[1].core / um, ",", twice[1].t_hit)
    println(io, "400,", twice[2].core / um, ",", twice[2].t_hit)
end
say("")

# ---------------------------------------------------------------------------------------
if !quick
    say("Part 3. One working vessel alone: how far from it do cells survive?")
    # distance from the centre at which at least half of the tissue cells of a ring one grid cell wide satisfy `pred`
    function ring_edge(dist, G, h, pred)
        nb = ceil(Int, maximum(dist[G.tissue]) / h) + 1
        tot = zeros(Int, nb); hit = zeros(Int, nb)
        for j in axes(dist, 2), i in axes(dist, 1)
            G.tissue[i, j] || continue
            k = floor(Int, dist[i, j] / h) + 1
            tot[k] += 1
            pred(i, j) && (hit[k] += 1)
        end
        k = findfirst(q -> tot[q] > 0 && 2 * hit[q] >= tot[q], 1:nb)
        k === nothing ? Inf : (k - 0.5) * h
    end
    # one open vessel in the middle of a disc of tissue of radius R, every cell alive at the start.
    # The vessel centre is put on the centre of a grid cell, so that the vessel covers the same
    # grid cells whatever the size of the disc (21 cells of 4 um: the area of a circle of radius 10.3 um).
    function vessel_alone(m::CellModel; R = 600um, h = 4um)
        half = (ceil(Int, (R + 2h) / h) + 0.5) * h
        s = TissueSlice(2half, 2half; h = h)
        xs = xcenters(s)
        dist = [hypot(x - half, y - half) for x in xs, y in xs]
        G = cell_grid(s, [MicroVessel(x = half, y = half, radius = 10um)]; domain = dist .<= R)
        st = tissue_cells(G)
        settle_oxygen!(st, m, tissue, G; cold = true, tol = 1e-6)
        label = ring_edge(dist, G, h, (i, j) -> st.P[i, j] < tissue.P_necrosis)
        mostly_dead(i, j) = st.d[i, j] > st.n[i, j] + st.g[i, j]
        advance!(st, m, tissue, G, 5day; dt = 300.0, oxygen_tol = 1e-4, record_every = day)
        e5 = ring_edge(dist, G, h, mostly_dead)
        advance!(st, m, tissue, G, 10day; dt = 300.0, oxygen_tol = 1e-4, record_every = day)
        (label = label / um, day5 = e5 / um, day10 = ring_edge(dist, G, h, mostly_dead) / um)
    end
    still = CellModel(use_h = 1.0, D_n = 0.0, D_h = 0.0, tau_n = Inf, tau_h = Inf)
    alone = [("low-oxygen cells use 0.2 of the oxygen (the full model)", CellModel(), 600um),
             ("low-oxygen cells use 0.35 of the oxygen", CellModel(use_h = 0.35), 600um),
             ("low-oxygen cells use 0.5 of the oxygen", CellModel(use_h = 0.5), 600um),
             ("low-oxygen cells use 0.75 of the oxygen", CellModel(use_h = 0.75), 600um),
             ("full oxygen use, no movement, no growth", still, 600um),
             ("the full model in a disc of 800 um", CellModel(), 800um),
             ("the full model in a disc of 350 um", CellModel(), 350um),
             ("full use, no movement, no growth, in a disc of 350 um", still, 350um)]
    alone_out = Vector{Any}(undef, length(alone))
    Threads.@threads for q in eachindex(alone)
        alone_out[q] = vessel_alone(alone[q][2]; R = alone[q][3])
    end
    say("  a vessel of radius 10 um in the middle of a disc of tissue 600 um in radius, every cell alive at the start;")
    say("  distance from the vessel centre beyond which the tissue is mostly dead (after 5 days; after 10 days), in um:")
    for (q, (name, _, _)) in enumerate(alone)
        say("    ", rpad(name, 58), " ", rpad(r1(alone_out[q].day5), 7), " ", r1(alone_out[q].day10))
    end
    say("  at the start the oxygen is below ", tissue.P_necrosis, " mmHg beyond ", r1(alone_out[1].label), " um (", r1(alone_out[7].label),
        " um in the disc of 350 um): that is where the Step 3 label \"necrotic\" begins")
    say("  the distances are larger in the small disc: with less tissue beyond, fewer cells draw oxygen while they die")
    check("without the cut in oxygen use the dead tissue begins within 12 um of where the Step 3 label begins, in both discs",
          abs(alone_out[5].day10 - alone_out[5].label) <= 12 && abs(alone_out[8].day10 - alone_out[8].label) <= 12)
    check("the less oxygen the low-oxygen cells use, the farther from the vessel cells survive",
          alone_out[5].day10 < alone_out[4].day10 < alone_out[3].day10 < alone_out[2].day10 < alone_out[1].day10)
    check("the distance moves by no more than 4 um between days 5 and 10, and a disc of 800 um gives the same as one of 600 um (within 4 um)",
          all(abs(alone_out[q].day10 - alone_out[q].day5) <= 4 for q in eachindex(alone)) && abs(alone_out[6].day10 - alone_out[1].day10) <= 4)
    open(joinpath(OUT, "step5_vessel.csv"), "w") do io
        println(io, "case,disc_radius_um,below_0p7_mmHg_from_um,mostly_dead_from_um_day5,mostly_dead_from_um_day10")
        for (q, (name, _, R)) in enumerate(alone)
            println(io, replace(name, "," => ";"), ",", R / um, ",", alone_out[q].label, ",", alone_out[q].day5, ",", alone_out[q].day10)
        end
    end
    say("")

    say("Part 4. A cluster of blocked vessels in the Step 3 array (19 vessels 240 um apart, the central 7 blocked)")
    geom = hex_vessels(240um; rings = 2, h = 4um)
    centre = geom.vessels[1]
    order = sortperm([hypot(v.x - centre.x, v.y - centre.y) for v in geom.vessels])
    vessels = [k in order[1:7] ? with_open(v, false) : v for (k, v) in enumerate(geom.vessels)]
    G = cell_grid(geom.slice, vessels; domain = geom.domain)
    variants = (("A", "full model", CellModel()),
                ("B", "low-oxygen cells keep the full oxygen use", CellModel(use_h = 1.0)),
                ("C", "as B, no movement, no growth", CellModel(use_h = 1.0, D_n = 0.0, D_h = 0.0, tau_n = Inf, tau_h = Inf)))
    runs = Dict{String,Any}()
    for (key, name, m) in variants
        st = tissue_cells(G)
        settle_oxygen!(st, m, tissue, G; cold = true, tol = 1e-6)
        start = cell_summary(st, tissue, G)
        out = advance!(st, m, tissue, G, 10day; dt = 300.0, oxygen_tol = 1e-4, record_every = day / 8, snapshot_every = key == "A" ? day / 6 : 0.0)
        runs[key] = (start = start, out = out, st = st, finish = cell_summary(st, tissue, G))
    end
    label = 100 * runs["A"].start.anoxic
    say("  at the moment the vessels block, ", r1(label), "% of the tissue is below ", tissue.P_necrosis, " mmHg: that is the Step 3 \"necrotic\" label")
    say("  dead tissue, % of all tissue (dead material counted up to the tissue's capacity at every point):")
    say("    day    A full model    B full oxygen use    C full use, no movement, no growth")
    at(key, d) = runs[key].out.history[findfirst(r -> r[1] >= d * day - 1, runs[key].out.history)]
    cluster_rows = Vector{Vector{Float64}}()
    for d in (0.25, 0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0)
        a, b, c = 100 * at("A", d)[4], 100 * at("B", d)[4], 100 * at("C", d)[4]
        push!(cluster_rows, [d, a, b, c, 100 * at("A", d)[3], 100 * at("A", d)[7]])
        say("    ", rpad(d, 6), " ", rpad(r1(a), 15), " ", rpad(r1(b), 20), " ", r1(c))
    end
    endA, endB, endC = 100 * runs["A"].finish.dead, 100 * runs["B"].finish.dead, 100 * runs["C"].finish.dead
    areaA, areaB, areaC = 100 * runs["A"].finish.dead_area, 100 * runs["B"].finish.dead_area, 100 * runs["C"].finish.dead_area
    halfC = time_to_reach(runs["C"].out.history) / day
    say("  after 10 days: tissue that is mostly dead ", r1(areaA), "% (A), ", r1(areaB), "% (B) and ", r1(areaC), "% (C); the label was ", r1(label), "%")
    say("  dead material without that limit: ", r1(100 * runs["A"].finish.dead_material), "% (A), ", r1(100 * runs["B"].finish.dead_material), "% (B), ",
        r1(100 * runs["C"].finish.dead_material), "% (C) of what the tissue can hold; in B it is still rising, because cells keep moving into the dead zone and dying there")
    say("  model C reaches half of its dead tissue after ", r2(halfC), " days")
    say("  model A: within 6 hours the cells in the low-oxygen state are ", r1(100 * at("A", 0.25)[3]), "% of the cells the tissue started with, and the share of tissue below ",
        tissue.P_necrosis, " mmHg has fallen from ", r1(label), "% to ", r1(100 * at("A", 0.25)[7]), "%")
    check("without the cut in oxygen use, movement or growth, the dead tissue ends within a quarter of the Step 3 label and below it", endC <= label && abs(endC - label) <= 0.25 * label)
    check("the cut in oxygen use by low-oxygen cells leaves less than a third of that tissue dead", endA < endC / 3)
    check("without movement and growth no cell is created or lost: living cells and dead material add up to 100% (model C, to 1e-9)",
          abs(runs["C"].finish.living + runs["C"].finish.dead_material - 1) < 1e-9)
    # numerics, with the settings the results use: a tighter oxygen tolerance, half the time step, and a grid half as coarse
    let m = CellModel()
        function again(; tol = 1e-4, dt = 300.0, days = 2.0)
            st = tissue_cells(G); settle_oxygen!(st, m, tissue, G; cold = true, tol = 1e-6)
            100 * advance!(st, m, tissue, G, days * day; dt = dt, oxygen_tol = tol, record_every = day).history[end][4]
        end
        tasks = [Threads.@spawn(again(tol = 1e-6)), Threads.@spawn(again(dt = 150.0))]
        tight, halfstep = fetch(tasks[1]), fetch(tasks[2])
        base = 100 * at("A", 2.0)[4]
        say("  numerics (model A, dead tissue after 2 days): ", round(base, digits = 3), "%; with an oxygen tolerance 100 times tighter ", round(tight, digits = 3),
            "%; with half the time step ", round(halfstep, digits = 3), "%")
        check("a tighter oxygen tolerance or half the time step changes the dead tissue of the cluster by less than 1% of its value",
              abs(tight / base - 1) < 0.01 && abs(halfstep / base - 1) < 0.01)
        fine = hex_vessels(240um; rings = 2, h = 2um)
        vf = [k in order[1:7] ? with_open(v, false) : v for (k, v) in enumerate(fine.vessels)]
        Gf = cell_grid(fine.slice, vf; domain = fine.domain)
        stf = tissue_cells(Gf); settle_oxygen!(stf, m, tissue, Gf; cold = true, tol = 1e-6)
        lab_f = 100 * cell_summary(stf, tissue, Gf).anoxic
        outf = advance!(stf, m, tissue, Gf, 4day; dt = 300.0, oxygen_tol = 1e-4, record_every = day)
        dead_f, dead_c = 100 * outf.history[end][4], 100 * at("A", 4.0)[4]
        say("  grid: with cells of 2 um instead of 4 um the label is ", r1(lab_f), "% (", r1(label), "%) and the dead tissue of model A after 4 days ",
            r2(dead_f), "% (", r2(dead_c), "%), ", r1(100 * abs(dead_f / dead_c - 1)), "% of its value apart")
        check("halving the grid cells moves the label by less than one percentage point and the dead tissue of model A after 4 days by less than 10% of its value",
              abs(lab_f - label) < 1.0 && abs(dead_f / dead_c - 1) < 0.10)
    end
    # Part 5: which assumptions the answer hangs on
    say("")
    say("Part 5. The same cluster with one assumption changed at a time (dead tissue after 10 days, % of all tissue; the full model gives ", r2(endA), ")")
    scan = [("low-oxygen cells use 0.35 of the oxygen", CellModel(use_h = 0.35), tissue),
            ("low-oxygen cells use 0.5 of the oxygen", CellModel(use_h = 0.5), tissue),
            ("low-oxygen cells use 0.75 of the oxygen", CellModel(use_h = 0.75), tissue),
            ("death in anoxia takes 24 h instead of 48 h", CellModel(tau_hd = 24hour), tissue),
            ("death in anoxia takes 96 h instead of 48 h", CellModel(tau_hd = 96hour), tissue),
            ("the switch to the low-oxygen state takes 6 h instead of 1 h", CellModel(tau_nh = 6hour), tissue),
            ("no movement", CellModel(D_n = 0.0, D_h = 0.0), tissue),
            ("no growth", CellModel(tau_n = Inf, tau_h = Inf), tissue),
            ("sharp oxygen switches", CellModel(dP = 0.0), tissue),
            ("the tissue uses twice the oxygen", CellModel(), OxygenTissue(M0 = 2 * tissue.M0)),
            ("anoxia kills cells in either state (switch 1 h)", CellModel(death_needs_switch = false), tissue),
            ("anoxia kills cells in either state, switch 6 h", CellModel(death_needs_switch = false, tau_nh = 6hour), tissue),
            ("anoxia kills cells in either state, switch 24 h", CellModel(death_needs_switch = false, tau_nh = 24hour), tissue),
            ("anoxia kills cells in either state, switch 48 h", CellModel(death_needs_switch = false, tau_nh = 48hour), tissue)]
    scan_out = Vector{Any}(undef, length(scan))
    Threads.@threads for q in eachindex(scan)
        st = tissue_cells(G)
        settle_oxygen!(st, scan[q][2], scan[q][3], G; cold = true, tol = 1e-6)
        lab = 100 * cell_summary(st, scan[q][3], G).anoxic
        out = advance!(st, scan[q][2], scan[q][3], G, 10day; dt = 300.0, oxygen_tol = 1e-4, record_every = day)
        scan_out[q] = (label = lab, dead = 100 * out.history[end][4], day2 = 100 * out.history[3][4], area = 100 * out.history[end][5])
    end
    for (q, (name, _, _)) in enumerate(scan)
        say("    ", rpad(name, 62), " ", rpad(r2(scan_out[q].dead), 7), "(", r2(scan_out[q].day2), " after 2 days; mostly dead ", r2(scan_out[q].area), "; label ", r1(scan_out[q].label), ")")
    end
    check("the more oxygen low-oxygen cells use, the more tissue dies", endA < scan_out[1].dead < scan_out[2].dead < scan_out[3].dead < endB)
    check("the time death takes changes when tissue dies, not how much by more than a third", abs(scan_out[4].dead - endA) < endA / 3 && abs(scan_out[5].dead - endA) < endA / 3)
    check("when anoxia kills cells in either state, the longer the switch takes the more tissue dies, and never more than without the cut in oxygen use",
          scan_out[11].dead < scan_out[12].dead < scan_out[13].dead < scan_out[14].dead <= endB)
    open(joinpath(OUT, "step5_sensitivity.csv"), "w") do io
        println(io, "change,label_below_0p7_pct,dead_pct_day2,dead_pct_day10,mostly_dead_pct_day10")
        println(io, "none (full model),", label, ",", 100 * at("A", 2.0)[4], ",", endA, ",", areaA)
        for (q, (name, _, _)) in enumerate(scan)
            println(io, replace(name, "," => ";"), ",", scan_out[q].label, ",", scan_out[q].day2, ",", scan_out[q].dead, ",", scan_out[q].area)
        end
    end
    open(joinpath(OUT, "step5_cluster.csv"), "w") do io
        println(io, "day,dead_A_pct,dead_B_pct,dead_C_pct,low_oxygen_state_A_pct,below_0p7_A_pct")
        foreach(r -> println(io, join(r, ",")), cluster_rows)
    end
    # figures
    hA, hB, hC = runs["A"].out.history, runs["B"].out.history, runs["C"].out.history
    svg_lines(joinpath(FIG, "step5_dead.svg"),
              [(x = [0.0, 10.0], y = [label, label], label = "Step 3 label (below 0.7 mmHg at the start)", color = "#888888", dash = "6,4"),
               (x = [r[1] / day for r in hC], y = [100 * r[4] for r in hC], label = "C: full oxygen use, no movement, no growth", color = "#eb6834"),
               (x = [r[1] / day for r in hB], y = [100 * r[4] for r in hB], label = "B: full oxygen use", color = "#52514e", dash = "2,3"),
               (x = [r[1] / day for r in hA], y = [100 * r[4] for r in hA], label = "A: full model (low-oxygen cells use a fifth)", color = "#2a78d6")];
              xlabel = "days after the vessels block", ylabel = "dead tissue (%)", title = "How much dies, and how fast",
              width = 640, height = 420, xlim = (0.0, 10.0), ylim = (0.0, 5 * ceil(label / 5) + 20), legend = :topleft)
    snaps = runs["A"].out.snapshots
    svg_cells(joinpath(FIG, "step5_cells_start.svg"), G, snaps[1], tissue; vessels = vessels, title = "Living cells when the vessels block")
    svg_cells(joinpath(FIG, "step5_cells_day10.svg"), G, snaps[end], tissue; vessels = vessels, title = "Living cells after 10 days (full model)")
    svg_cells(joinpath(FIG, "step5_lowoxygen_day1.svg"), G, snaps[findfirst(s -> s.t >= day - 1, snaps)], tissue; vessels = vessels, what = :hypoxic, title = "Cells in the low-oxygen state after 1 day")
    svg_cells(joinpath(FIG, "step5_cells_day10_C.svg"), G, cell_snapshot(runs["C"].st), tissue; vessels = vessels, title = "After 10 days if oxygen use is not cut (C)")
    cells_movie(joinpath(FIG, "step5_cells.html"), snaps, G, tissue; vessels = vessels, history = hA,
                title = "Tissue after 7 of 19 vessels block",
                subtitle = "Vessels 240 µm apart; the central seven are blocked at time 0. Cell model of Martinez-Gonzalez et al. (2012) on the HemoOS oxygen map.",
                notes = "A model run, not a measurement. The grey area is tissue where more than half of what is there is dead.")
    say("  wrote results/step5_vessel.csv, step5_cluster.csv, step5_sensitivity.csv, figures/step5_dead.svg, step5_cells_start.svg, step5_cells_day10.svg, step5_lowoxygen_day1.svg, step5_cells_day10_C.svg, step5_cells.html")
    say("")
end

say(count(RESULTS), " of ", length(RESULTS), " checks passed")
open(joinpath(OUT, "step5$(suffix).txt"), "w") do io
    foreach(l -> println(io, l), LINES)
end
all(RESULTS) || exit(1)
