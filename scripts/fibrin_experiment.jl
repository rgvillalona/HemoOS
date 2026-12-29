# The fibrin part of Step 4 against a published flow experiment, with nothing fitted.
#
#   julia --project=. -t 4 scripts/fibrin_experiment.jl
#   julia --project=. -t 4 scripts/fibrin_experiment.jl slower=10
#   julia --project=. scripts/fibrin_experiment.jl selftest
#
# The experiment. Neeves, Illing and Diamond (Biophys J 2010;98:1344-1352,
# doi:10.1016/j.bpj.2009.12.4275, open access as PMC2849060) let thrombin through a membrane into
# flowing fibrinogen at three rates of release and four wall shear rates, for five minutes each,
# and recorded what was left on the membrane: a thin film, a mat of fibres or a
# three-dimensional gel (their Table 1). At the highest release the gel blocked the channel at
# three of the four shear rates.
#
# The model. `run_clot` with the thrombin release set by hand (the keyword `flux`): the kinetics
# of fibrin formation and the gel rule of src/fibrin.jl, and nothing of the Step 2 switch. The
# flow is driven as in the experiment, by a fixed pressure head with two narrow resistors in
# series (`mode = :pressure`, `L_ext`), so it stays nearly fixed while the channel narrows and
# falls when the channel is nearly shut. No constant was chosen with this experiment in view.
#
# What is compared, and what counts as agreement, was written down before the first run:
# refs/fibrin_experiment_prediction.md. This script applies that rule and prints the counts.
# It ends with the counts whatever they are; a model that disagrees with the experiment is a
# result, not an error.
#
# `selftest` runs four made-up cases in a small channel, in a few seconds, and then prints the
# tables and counts once more on figures made up by hand, so that every branch of the script is
# exercised. It is not the experiment.
#
# `slower=N` was added after the first run (refs/fibrin_experiment_results.md). It runs the same
# twelve conditions with thrombin making fibrin N times more slowly: kcat divided by N and
# nothing else changed. That is a calibration and no longer a test; what is known of it
# beforehand and what may be said of it is in refs/fibrin_slower_prediction.md, written before
# its run. Without `slower` the script does what it did in the first run.
#
# Writes results/fibrin_experiment.txt and results/fibrin_experiment.csv (with `selftest`:
# fibrin_experiment_selftest.txt and .csv; with `slower=10`: fibrin_experiment_slower10.txt and
# .csv).
using HemoOS

const OUT = joinpath(@__DIR__, "..", "results")
mkpath(OUT)
const LINES = String[]
say(s...) = (line = string(s...); println(line); push!(LINES, line); flush(stdout))
const um = 1e-6
r1(x) = isnan(x) ? "-" : string(round(x, digits = 1))
pad(s, n) = rpad(string(s), n)
flux_text(f) = replace(string(f), "1.0e" => "1e")

# The experiment as read from the paper (refs/fibrin_experiment_prediction.md gives the sentences).
const EXPERIMENT = (
    name = "fibrin_experiment",
    H_um = 50.0,            # height of the channel that carries the fibrinogen
    W_um = 250.0,           # its width
    res_H_um = 15.0,        # the resistors on each side of it: height,
    res_W_um = 100.0,       # width,
    res_mm = 2.0,           # and length of the two together, which the paper does not give (assumed)
    L_um = 250.0,           # length of wall through which thrombin enters
    after_um = 500.0,       # channel computed after that stretch; the real length is not given
    fib_uM = 9.0,           # fibrinogen
    t_end = 300.0,          # each run of the experiment lasted five minutes
    t_thr = 30.0,           # thrombin alone is steady well before this
    shears = [10.0, 25.0, 50.0, 100.0],                 # 1/s
    fluxes = [1e-13, 1e-12, 1e-11],                     # nmol/um^2/s
    # their Table 1, "Measured morphology"
    seen = Dict((10.0, 1e-13) => "Film", (10.0, 1e-12) => "Gel", (10.0, 1e-11) => "Gel",
                (25.0, 1e-13) => "Film", (25.0, 1e-12) => "Mat", (25.0, 1e-11) => "Gel",
                (50.0, 1e-13) => "Film", (50.0, 1e-12) => "Mat", (50.0, 1e-11) => "Gel",
                (100.0, 1e-13) => "Film", (100.0, 1e-12) => "Mat", (100.0, 1e-11) => "Mat"),
    # their text, at the highest release: "an occlusive fibrin gel was observed at all wall
    # shear rates except 100 s-1"
    blocked = Dict(10.0 => true, 25.0 => true, 50.0 => true, 100.0 => false),
    blocked_time = (25.0, 120.0, 180.0),                # at 25 1/s "within 2-3 min"
    paper_thrombin = (25.0, 45.0),                      # nM at the lowest release, their simulation
)

# Made-up cases, to exercise the script. Not an experiment.
const SELFTEST = (
    name = "fibrin_experiment_selftest",
    H_um = 10.0, W_um = 100.0, res_H_um = 5.0, res_W_um = 50.0, res_mm = 0.1,
    L_um = 20.0, after_um = 40.0, fib_uM = 9.0, t_end = 20.0, t_thr = 5.0,
    shears = [5.0, 50.0],
    fluxes = [1e-14, 1e-10],
    seen = Dict((5.0, 1e-14) => "Film", (5.0, 1e-10) => "Gel", (50.0, 1e-14) => "Film", (50.0, 1e-10) => "Mat"),
    blocked = Dict(5.0 => true, 50.0 => false),
    blocked_time = (5.0, 1.0, 10.0),
    paper_thrombin = nothing,
)

const THICK_UM = 2.0        # a gel thicker than this on the releasing wall is read as three-dimensional
const THICK_ALSO_UM = 5.0   # the same counts are printed with this mark beside it
const SLOWER = Ref(1.0)     # with `slower=N`: thrombin makes fibrin N times more slowly (kcat divided by N)

"The fibrin model of a run: the constants of src/fibrin.jl, or with `slower=N` its kcat divided by N."
fibrin_model(c) = SLOWER[] == 1 ? FibrinModel(F0 = c.fib_uM) : FibrinModel(F0 = c.fib_uM, kcat = FibrinModel().kcat / SLOWER[])
"N of `slower=N` as text: 10, or 2.5."
slower_text() = isinteger(SLOWER[]) ? string(Int(SLOWER[])) : string(SLOWER[])
"What `slower=N` adds to the names of the files written: nothing without it, `_slower10` with slower=10."
slower_tag() = SLOWER[] == 1 ? "" : string("_slower", replace(slower_text(), "." => "p"))

"The resistors as a length of open channel in series (m): what `L_ext` takes."
series_length(c) = c.res_mm * 1e-3 * (c.W_um * c.H_um^3) / (c.res_W_um * c.res_H_um^3)

"One condition: thrombin alone first (no gel), then the run with the gel."
function one(c, shear::Float64, flux_lit::Float64)
    flux = flux_lit * 1e9                                  # nM*m/s: 1 nM*m/s is 1e-9 nmol/um^2/s
    m = fibrin_model(c)
    p = SurfaceClotting(kinh = 0.0)                        # purified fibrinogen: nothing inactivates thrombin
    dy = max(1e-6, c.H_um * um / 50)
    ch = clot_channel(c.L_um * um, shear; H = c.H_um * um, up = 100 * um, down = c.after_um * um, dy = dy)
    i0, i1 = first(ch.ipatch), last(ch.ipatch)
    i2 = i1 + length(ch.ipatch)                            # as much channel again after the stretch
    i2 <= ch.nx || error("the computed channel is shorter than the stretch and as much again after it")
    t0 = time()
    half = flux * ch.dy / (2 * p.D)                        # the step the release makes across half a cell
    a = run_clot(m, p, ch; mode = :pressure, L_ext = series_length(c), gel = false, t_end = c.t_thr, flux = flux)
    thr = max(maximum(a.state.A[i, 1] for i in ch.ipatch) + half, maximum(view(a.state.A, :, 1)))
    r = run_clot(m, p, ch; mode = :pressure, L_ext = series_length(c), t_end = c.t_end, flux = flux)   # ends when the flow is blocked
    st = r.state
    # a field that is not a number would be read as "no gel" below; stop instead
    (isfinite(thr) && all(isfinite, st.A) && all(isfinite, st.F) && all(isfinite, st.P)) ||
        error("the computed thrombin, fibrinogen or fibrin is not a finite number everywhere")
    gel_um(v, lo, hi) = maximum(view(v, lo:hi)) * ch.dy / um
    # where the flow path is narrowest, measured from the start of the release stretch
    narrow, at = Inf, 0.0
    for i in 1:ch.nx
        g = (ch.ny - st.kb[i] - st.kt[i]) * ch.dy
        g < narrow && ((narrow, at) = (g, (i - i0 + 0.5) * ch.dx / um))
    end
    for i in 1:(ch.nx - 1)
        g = (ch.ny - max(st.kb[i], st.kb[i + 1]) - max(st.kt[i], st.kt[i + 1])) * ch.dy
        g < narrow && ((narrow, at) = (g, (i - i0 + 1) * ch.dx / um))
    end
    theta_F = m.theta * m.F0
    reaches_end = st.kb[ch.nx] + st.kt[ch.nx] > 0 || maximum(view(st.P, ch.nx, :)) >= theta_F
    rising_at_end = isnan(r.t_gel) && argmax(view(st.P, :, 1)) == ch.nx && maximum(view(st.P, :, 1)) > 0
    (shear = shear, flux = flux_lit, thr = thr, t = r.t, t_gel = r.t_gel, t_close = r.t_stop_flow, flow = 100 * r.Q,
     g_stretch = gel_um(st.kb, i0, i1), g_near = gel_um(st.kb, i0, i2), g_all = gel_um(st.kb, 1, ch.nx),
     top_near = gel_um(st.kt, i0, i2), top_all = gel_um(st.kt, 1, ch.nx),
     narrow_um = max(narrow, 0.0) / um, narrow_at = narrow < ch.ny * ch.dy ? at : NaN, ends = reaches_end || rising_at_end,
     wall_share = 100 * maximum(view(st.P, :, 1)) / m.F0, nx = ch.nx, ny = ch.ny, dx_um = ch.dx / um,
     dy_um = ch.dy / um, secs = time() - t0)
end

"Was the flow blocked (below 1% of its starting value) before the end of the run?"
closed(r) = !isnan(r.t_close)
"Is the model's gel read as three-dimensional? `g` is the gel on the releasing wall in the chosen window."
thick(r, g, mark) = closed(r) || g > mark
reads_as(r) = closed(r) ? "blocked" : r.g_near > THICK_UM ? "thick gel" : r.g_near > 0 ? "thin gel" : "no gel"
"For the trend: a blocked channel has more gel than any open one, and one that was blocked sooner has more."
amount(r) = closed(r) ? 1e9 - r.t_close : r.g_near

"The figures of each run, as computed."
function write_csv(path, c, res)
    open(path, "w") do io
        println(io, "shear_per_s,release_nmol_per_um2_s,experiment,first_gel_s,gel_release_wall_stretch_um,gel_release_wall_stretch_and_after_um,",
                "gel_release_wall_anywhere_um,gel_opposite_wall_stretch_and_after_um,gel_opposite_wall_anywhere_um,flow_blocked_s,flow_at_end_percent_of_start,",
                "narrowest_opening_um,narrowest_at_um,run_ended_s,wall_fibrin_percent_of_fibrinogen,thrombin_at_wall_no_gel_nM,reaches_end_of_computed_channel,model_reads_as")
        for s in c.shears, f in c.fluxes
            haskey(res, (s, f)) || continue
            r = res[(s, f)]
            println(io, join((s, flux_text(f), c.seen[(s, f)], r.t_gel, r.g_stretch, r.g_near, r.g_all, r.top_near, r.top_all, r.t_close, r.flow,
                              r.narrow_um, r.narrow_at, r.t, r.wall_share, r.thr, r.ends, reads_as(r)), ","))
        end
    end
end

"""
The table and the counts, by the rule of refs/fibrin_experiment_prediction.md. `say` takes the
lines; `res` maps (shear, release) to what `one` returns.
"""
function report(say, c, res)
    jobs = [(s, f) for f in c.fluxes for s in c.shears]
    first_r = res[jobs[1]]
    all(r -> (r.nx, r.ny) == (first_r.nx, first_r.ny), values(res)) || error("the conditions were not run on one grid")
    say("grid ", first_r.nx, " by ", first_r.ny, " cells of ", round(first_r.dx_um, digits = 2), " by ", round(first_r.dy_um, digits = 2), " um")
    say("")
    say("Table. What the experiment recorded and what the model gives (gel thickness in um)")
    say("  shear  release    experiment   first    gel on the releasing wall     opposite  flow        flow at the   narrowest      model")
    say("  1/s    nmol/um2s  (Table 1)    gel, s   stretch   stretch and after   wall      blocked, s  end, % start  opening, um    reads as")
    for s in c.shears, f in c.fluxes
        r = res[(s, f)]
        say("  ", pad(s, 7), pad(flux_text(f), 11), pad(c.seen[(s, f)], 13), pad(r1(r.t_gel), 9), pad(r1(r.g_stretch), 10),
            pad(r1(r.g_near), 20), pad(r1(r.top_near), 10), pad(r1(r.t_close), 12), pad(r1(r.flow), 14),
            pad(string(r1(r.narrow_um), isnan(r.narrow_at) ? "" : string(" at ", round(Int, r.narrow_at))), 15), reads_as(r))
    end
    say("  (\"at\": um from the start of the release stretch. A run that was blocked is shown as it stood then.)")
    say("")

    # Question 1
    gels = [k for k in jobs if c.seen[k] == "Gel"]
    others = [k for k in jobs if c.seen[k] != "Gel"]
    count1(g, mark) = (count(k -> thick(res[k], g(res[k]), mark), gels), count(k -> !thick(res[k], g(res[k]), mark), others))
    a, b = count1(r -> r.g_near, THICK_UM)
    verdict = (a >= 0.75 * length(gels) && b >= 0.875 * length(others)) ? "AGREES" :
              (a >= 0.5 * length(gels) && b >= 0.625 * length(others)) ? "AGREES IN PART" : "DOES NOT AGREE"
    say("Question 1. Where did a three-dimensional gel form?")
    say("  the experiment has a gel at ", length(gels), " conditions; the model has a thick gel or a blocked channel at ", a, " of those ", length(gels))
    say("  the experiment has a film or a mat at ", length(others), " conditions; the model has no gel or a thin one at ", b, " of those ", length(others))
    say("  by the marks written down before the run (at least 3 of 4 and 7 of 8 agrees; at least 2 of 4 and 5 of 8 agrees in part): ", verdict)
    say("  misses: ", length(others) - b, " where the model has a thick gel and the experiment a film or a mat (the model gels too easily), ",
        length(gels) - a, " where the experiment has a gel and the model none or a thin one (too hard)")
    a2, b2 = count1(r -> r.g_stretch, THICK_UM)
    a3, b3 = count1(r -> r.g_near, THICK_ALSO_UM)
    say("  the same two counts with the gel read over the release stretch alone: ", a2, " of ", length(gels), " and ", b2, " of ", length(others),
        "; with ", THICK_ALSO_UM, " um in place of ", THICK_UM, " um: ", a3, " of ", length(gels), " and ", b3, " of ", length(others))
    edge = [k for k in jobs if !closed(res[k]) && abs(res[k].g_near - THICK_UM) <= res[k].dy_um + 1e-9]
    say("  open runs whose gel is within one cell of the ", THICK_UM, " um mark, so that the grid could decide how they are read: ", length(edge),
        isempty(edge) ? "" : string(" (", join((string("shear ", k[1], ", ", flux_text(k[2]), ": ", r1(res[k].g_near), " um") for k in edge), "; "), ")"))
    say("")

    # Question 2
    top = maximum(c.fluxes)
    hits = count(s -> closed(res[(s, top)]) == c.blocked[s], c.shears)
    say("Question 2. Did the channel block at the highest release (", flux_text(top), ")?")
    for s in c.shears
        r = res[(s, top)]
        say("  ", pad(s, 6), " 1/s: the experiment ", c.blocked[s] ? "blocked    " : "stayed open", "; the model ",
            closed(r) ? string("blocked at ", r1(r.t_close), " s") : string("stayed open (flow at the end ", r1(r.flow), "% of the start)"),
            closed(r) == c.blocked[s] ? "" : "   <- differs")
    end
    say("  the same at ", hits, " of ", length(c.shears), ": ",
        hits == length(c.shears) ? "HOLDS" : hits == length(c.shears) - 1 ? "HOLDS IN PART" : "DOES NOT HOLD")
    sb, lo, hi = c.blocked_time
    rb = res[(sb, top)]
    say("  at ", sb, " 1/s the experiment blocked within ", round(Int, lo), " to ", round(Int, hi), " s; the model ",
        closed(rb) ? string("blocked at ", r1(rb.t_close), " s (", lo / 2 <= rb.t_close <= min(2 * hi, c.t_end) ? "within" : "not within",
                            " a factor of two)") : "was not blocked")
    lower = [k for k in jobs if k[2] != top && closed(res[k])]
    say("  at the lower releases, where the paper reports no blocked channel, the model was blocked at ", length(lower), " of ",
        count(k -> k[2] != top, jobs), " conditions",
        isempty(lower) ? "" : string(": ", join((string("shear ", k[1], ", ", flux_text(k[2]), " at ", r1(res[k].t_close), " s") for k in lower), "; ")))
    say("")

    # Question 3
    up = [((s, c.fluxes[j]), (s, c.fluxes[j + 1])) for s in c.shears for j in 1:(length(c.fluxes) - 1)]
    down = [((c.shears[i], f), (c.shears[i + 1], f)) for f in c.fluxes for i in 1:(length(c.shears) - 1)]
    ok_up = count(pr -> amount(res[pr[2]]) >= amount(res[pr[1]]), up)
    ok_down = count(pr -> amount(res[pr[2]]) <= amount(res[pr[1]]), down)
    say("Question 3. Does the model's gel follow the experiment's trend?")
    say("  not less gel with more thrombin at one shear rate: ", ok_up, " of ", length(up), " neighbouring pairs")
    say("  not more gel with more flow at one release: ", ok_down, " of ", length(down), " neighbouring pairs")
    say("  together ", ok_up + ok_down, " of ", length(up) + length(down))
    say("")

    # The transport alone
    low = minimum(c.fluxes)
    say("Thrombin alone (no gel), the largest at the wall after ", round(Int, c.t_thr), " s, nM, at the lowest release (", flux_text(low), "):")
    say("  ", join((string("shear ", s, ": ", r1(res[(s, low)].thr)) for s in c.shears), "   "))
    # the thrombin field is linear in the release; how far the figures are from that
    off = maximum(abs(res[(s, f)].thr / f / (res[(s, low)].thr / low) - 1) for f in c.fluxes for s in c.shears)
    say("  at the other releases it is in proportion to the release: ", off <= 1e-6 ? "yes (checked)" : string("NO, off by up to ", round(100 * off, sigdigits = 2), "%"))
    if c.paper_thrombin !== nothing
        plo, phi = c.paper_thrombin
        mlo, mhi = extrema(res[(s, low)].thr for s in c.shears)
        say("  the paper's own simulation: between ", plo, " and ", phi, " nM, depending on wall shear rate; the model ", r1(mlo), " to ", r1(mhi), " nM")
        say("  ratios paper to model at the two ends: ", round(plo / mlo, digits = 2), " and ", round(phi / mhi, digits = 2), "; within a factor of two: ",
            (0.5 <= plo / mlo <= 2 && 0.5 <= phi / mhi <= 2) ? "yes" : "NO")
    end
    say("")
    ends = [k for k in jobs if res[k].ends]
    say("Runs in which gel, or fibrin past the gel point or still rising, reaches the end of the computed channel: ", length(ends), " of ", length(jobs))
    isempty(ends) || say("  ", join((string("shear ", k[1], ", ", flux_text(k[2])) for k in ends), "; "))
    isempty(ends) || say("  With no inactivation the fibrin goes on rising downstream, so whether such a run is blocked can depend on the length computed.")

end

"Figures made up by hand in the layout of the experiment, to exercise every branch of `report`. Not results."
function made_up()
    c = EXPERIMENT
    base = Dict(10.0 => 30.0, 25.0 => 21.0, 50.0 => 17.0, 100.0 => 13.0)        # thrombin at the lowest release, nM
    #            (shear, release) => (first gel s, gel on stretch, gel on stretch and after, blocked s, flow %, opening, at, reaches end)
    rows = Dict((10.0, 1e-13) => (40.0, 1.0, 1.0, NaN, 100.0, 49.0, 240.0, false),
                (25.0, 1e-13) => (NaN, 0.0, 0.0, NaN, 100.0, 50.0, NaN, false),
                (50.0, 1e-13) => (NaN, 0.0, 0.0, NaN, 100.0, 50.0, NaN, true),
                (100.0, 1e-13) => (NaN, 0.0, 0.0, NaN, 100.0, 50.0, NaN, false),
                (10.0, 1e-12) => (5.0, 30.0, 44.0, 200.0, 0.5, 0.0, 260.0, false),
                (25.0, 1e-12) => (6.0, 9.0, 12.0, NaN, 80.0, 38.0, 255.0, false),
                (50.0, 1e-12) => (8.0, 2.0, 3.0, NaN, 99.0, 47.0, 300.0, false),
                (100.0, 1e-12) => (12.0, 2.0, 2.0, NaN, 100.0, 48.0, 250.0, false),
                (10.0, 1e-11) => (0.5, 45.0, 45.0, 20.0, 0.2, 0.0, 200.0, false),
                (25.0, 1e-11) => (0.6, 40.0, 46.0, 150.0, 0.9, 0.0, 250.0, false),
                (50.0, 1e-11) => (0.8, 22.0, 30.0, NaN, 60.0, 20.0, 270.0, true),
                (100.0, 1e-11) => (1.0, 35.0, 41.0, 250.0, 0.8, 0.0, 310.0, false))
    Dict(k => (shear = k[1], flux = k[2], thr = base[k[1]] * k[2] / minimum(c.fluxes), t = isnan(v[4]) ? c.t_end : v[4], t_gel = v[1],
               t_close = v[4], flow = v[5], g_stretch = v[2], g_near = v[3], g_all = v[3], top_near = 0.0, top_all = 0.0,
               narrow_um = v[6], narrow_at = v[7], ends = v[8], wall_share = 50.0, nx = 170, ny = 50, dx_um = 5.0, dy_um = 1.0, secs = 0.0)
         for (k, v) in rows)
end

"The lines at the top of a report: what is run and how it is read."
function head(say, c, self)
    say("HemoOS: the fibrin model against a published flow experiment", self ? "   *** SELF-TEST: made-up cases, not the experiment ***" : "")
    say(self ? "Made-up cases that exercise the script." :
        "Neeves, Illing and Diamond, Biophys J 2010;98:1344-1352: thrombin through a membrane into flowing fibrinogen.")
    say("channel ", c.H_um, " um tall; thrombin enters over ", c.L_um, " um of one wall; ", c.after_um, " um computed after that stretch")
    say("fibrinogen ", c.fib_uM, " uM; no inactivation of thrombin; each run ", round(Int, c.t_end), " s, or until the flow is blocked")
    say("flow driven by a fixed pressure head, with resistors in series that count as ", round(series_length(c) * 1e3, digits = 1),
        " mm of open channel (", c.res_mm, " mm of resistor assumed);")
    say("blocked: the flow has fallen below 1% of its starting value")
    say("the gel is read on the wall that releases thrombin, over the release stretch and the ", c.L_um, " um after it;")
    say("more than ", THICK_UM, " um there, or a blocked channel, is read as a three-dimensional gel")
    SLOWER[] == 1 || say("*** slower=", slower_text(), ": thrombin makes fibrin ", slower_text(), " times more slowly than in the model (kcat ",
                         fibrin_model(c).kcat, " 1/s in place of ", FibrinModel().kcat, " 1/s). A calibration, not a test. ***")
    say("")
end

"The lines at the end of a report made with `slower=N`; nothing without it."
function tail(say)
    SLOWER[] == 1 && return
    say("")
    say("*** slower=", slower_text(), ": the counts above are for a model with one constant changed, set against an experiment already seen. ***")
    say("*** They are a calibration, not a test. What was known of them before this run: refs/fibrin_slower_prediction.md ***")
end

function main()
    usage = "usage: julia --project=. -t 4 scripts/fibrin_experiment.jl [selftest] [slower=N]"
    self = "selftest" in ARGS
    for a in ARGS
        a == "selftest" && continue
        startswith(a, "slower=") || error(usage)
        n = tryparse(Float64, a[8:end])
        (n !== nothing && isfinite(n) && n >= 1) || error(usage * "   (N is a number, 1 or more)")
        SLOWER[] = n
    end
    (count(==("selftest"), ARGS) <= 1 && count(a -> startswith(a, "slower="), ARGS) <= 1) || error(usage)
    c = self ? SELFTEST : EXPERIMENT
    name = c.name * slower_tag()
    println("(running on ", Threads.nthreads(), Threads.nthreads() == 1 ? " thread; start Julia with -t 4 to use four processor cores)" : " threads)")
    head(say, c, self)
    jobs = [(s, f) for f in c.fluxes for s in c.shears]
    tasks = map(jobs) do (s, f)
        Threads.@spawn try
            r = one(c, s, f)
            # one string, written once: pieces printed from several tasks at a time can run into each other
            print(string("  done: shear ", s, " 1/s, release ", flux_text(f), "  (", round(Int, r.secs), " s of computing)\n"))
            flush(stdout)
            r
        catch err
            print(string("  FAILED: shear ", s, " 1/s, release ", flux_text(f), ": ", sprint(showerror, err), "\n"))
            flush(stdout)
            nothing
        end
    end
    got = fetch.(tasks)
    res = Dict(k => r for (k, r) in zip(jobs, got) if r !== nothing)
    write_csv(joinpath(OUT, name * ".csv"), c, res)         # first, so that the figures are kept whatever follows
    length(res) == length(jobs) ||
        error(string(length(jobs) - length(res), " of ", length(jobs), " conditions could not be computed (the lines marked FAILED above). ",
                     "The figures of the others are in results/", name, ".csv. Nothing is counted until all are computed."))
    say("")
    report(say, c, res)
    tail(say)
    open(joinpath(OUT, name * ".txt"), "w") do io
        foreach(l -> println(io, l), LINES)
    end
    println("wrote results/", name, ".txt and results/", name, ".csv")
    if self
        println()
        println("The same tables and counts once more, on figures made up by hand in the layout of the experiment.")
        println("They exercise every branch of the script. They are NOT results of any run:")
        report((s...) -> println("  made-up | ", s...), EXPERIMENT, made_up())
    end
end

# A file that sets FIBRIN_EXPERIMENT_NO_RUN before it includes this one gets the functions above
# and runs nothing (refs/fibrin_experiment_working/slower10_expected.jl does that).
(@isdefined FIBRIN_EXPERIMENT_NO_RUN) || main()
