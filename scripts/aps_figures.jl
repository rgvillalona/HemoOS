# APS 2027: the figures, drawn from the result files of scripts/aps_cascade.jl, aps_scale.jl,
# aps_necrosis.jl, aps_flowo2.jl (part E) and aps_slab3d.jl (part F).
#
#   julia --project=. scripts/aps_figures.jl          (seconds; reads results/aps_*.csv)
#   julia --project=. scripts/aps_figures.jl quick    (from the quick versions of the result files, where they exist)
#
# Writes figures/aps_figure.svg (the abstract's figure: panels A, B and C side by side) and each panel
# on its own (figures/aps_panel_a.svg, _b, _c), with two more for the poster (aps_panel_d.svg, what the
# calculation costs; aps_panel_e.svg, the anoxic tissue counted per vessel, with fixed walls and with
# blood-borne oxygen). Every mean is drawn with its 95% bootstrap confidence interval (a shaded band);
# in panels B and C every network or case is a point. Colours: grey for the count of each vessel alone
# (the control), one colour per condition otherwise, named in a key and next to the curve; text is
# never coloured.
using HemoOS

const RES = joinpath(@__DIR__, "..", "results")
const FIG = joinpath(@__DIR__, "..", "figures")
mkpath(FIG)
quick = "quick" in ARGS
pick(name) = (q = joinpath(RES, replace(name, ".csv" => "_quick.csv")); quick && isfile(q) ? q : joinpath(RES, name))
# a plain comma-separated file; a first field in double quotes may hold commas
function read_csv(path)
    lines = readlines(path)
    hdr = split(lines[1], ",")
    split_line(l) = (m = match(r"^\"([^\"]*)\",(.*)$", l); m === nothing ? split(l, ",") : vcat([m.captures[1]], split(m.captures[2], ",")))
    [Dict(zip(hdr, split_line(l))) for l in lines[2:end] if !isempty(strip(l))]
end
num(r, k) = parse(Float64, r[k])
avg(v) = sum(v) / length(v)

# colours (validated with the dataviz palette checker: blue with orange, and blue with green, as adjacent pairs of a line
# chart; aqua and violet for all pairs of a scatter; grey is the de-emphasised control, not a categorical hue). Each colour
# is one condition across the figure: orange is the fixed flow with clots one by one (panel A), green the fixed flow
# with clots together (panel B, where one by one would take a flow solve per clot).
const INK = "#191919"; const INK2 = "#555555"; const GRID = "#e8e8e8"
const GREY = "#7a7a7a"; const BLUE = "#257de0"; const ORANGE = "#f47230"; const AQUA = "#00b894"; const VIOLET = "#6a4ce2"; const GREEN = "#008a17"
esc(s) = replace(string(s), "&" => "&amp;", "<" => "&lt;", ">" => "&gt;")
fmt_thousands(n::Integer) = reverse(join(Iterators.partition(reverse(string(n)), 3) .|> join, ","))
f(x) = string(round(x, digits = 2))

# --- a panel: axes, ticks and grid in a box at (ox, oy) of size (w, h); returns the mapping to pixels
struct Panel
    io::IOBuffer
    ox::Float64; oy::Float64; w::Float64; h::Float64
    x0::Float64; x1::Float64; y0::Float64; y1::Float64
    xlog::Bool; ylog::Bool
end
px(P::Panel, x) = P.ox + ((P.xlog ? log10(x) : x) - P.x0) / (P.x1 - P.x0) * P.w
py(P::Panel, y) = P.oy + P.h - ((P.ylog ? log10(y) : y) - P.y0) / (P.y1 - P.y0) * P.h
function nice_ticks(lo, hi, n = 5)
    raw = (hi - lo) / n; mag = 10.0^floor(log10(raw)); s = raw / mag
    step = (s < 1.5 ? 1.0 : s < 3.5 ? 2.0 : s < 7.5 ? 5.0 : 10.0) * mag
    collect(ceil(lo / step) * step:step:floor(hi / step) * step)
end
const SUP = Dict('-' => '⁻', '0' => '⁰', '1' => '¹', '2' => '²', '3' => '³', '4' => '⁴', '5' => '⁵', '6' => '⁶', '7' => '⁷', '8' => '⁸', '9' => '⁹')
pow10(v) = string("10", map(ch -> SUP[ch], string(round(Int, log10(v)))))
fmt_tick(v, logaxis) = logaxis ? pow10(v) : v == round(v) ? string(round(Int, v)) : string(v)
function panel(io, ox, oy, w, h; xlim, ylim, xlog = false, ylog = false, xticks = nothing, yticks = nothing, xlabel = "", ylabel = "", letter = "", title = "")
    P = Panel(io, ox, oy, w, h, (xlog ? log10.(xlim) : xlim)..., (ylog ? log10.(ylim) : ylim)..., xlog, ylog)
    xt = xticks === nothing ? nice_ticks(xlim...) : xticks
    yt = yticks === nothing ? nice_ticks(ylim...) : yticks
    for t in yt
        y = py(P, t)
        println(io, "<line x1=\"$(f(ox))\" y1=\"$(f(y))\" x2=\"$(f(ox + w))\" y2=\"$(f(y))\" stroke=\"$GRID\" stroke-width=\"1\"/>")
        println(io, "<text x=\"$(f(ox - 8))\" y=\"$(f(y + 5))\" text-anchor=\"end\" fill=\"$INK2\">$(fmt_tick(t, ylog))</text>")
    end
    for t in xt
        x = px(P, t)
        println(io, "<line x1=\"$(f(x))\" y1=\"$(f(oy + h))\" x2=\"$(f(x))\" y2=\"$(f(oy + h + 5))\" stroke=\"$INK2\"/>")
        println(io, "<text x=\"$(f(x))\" y=\"$(f(oy + h + 24))\" text-anchor=\"middle\" fill=\"$INK2\">$(fmt_tick(t, xlog))</text>")
    end
    println(io, "<line x1=\"$(f(ox))\" y1=\"$(f(oy + h))\" x2=\"$(f(ox + w))\" y2=\"$(f(oy + h))\" stroke=\"$INK2\"/>")
    println(io, "<text x=\"$(f(ox + w / 2))\" y=\"$(f(oy + h + 52))\" text-anchor=\"middle\" fill=\"$INK\">$(esc(xlabel))</text>")
    println(io, "<text transform=\"translate($(f(ox - 58)),$(f(oy + h / 2))) rotate(-90)\" text-anchor=\"middle\" fill=\"$INK\">$(esc(ylabel))</text>")
    println(io, "<text x=\"$(f(ox - 66))\" y=\"$(f(oy - 30))\" font-weight=\"bold\" font-size=\"26\" fill=\"$INK\">$(esc(letter))</text>")
    println(io, "<text x=\"$(f(ox - 36))\" y=\"$(f(oy - 30))\" font-weight=\"bold\" font-size=\"18\" fill=\"$INK\">$(esc(title))</text>")
    P
end
function band(P, xs, lo, hi, colour)
    pts = vcat([(px(P, x), py(P, y)) for (x, y) in zip(xs, hi)], reverse([(px(P, x), py(P, y)) for (x, y) in zip(xs, lo)]))
    println(P.io, "<polygon points=\"", join([string(f(a), ",", f(b)) for (a, b) in pts], " "), "\" fill=\"$colour\" fill-opacity=\"0.25\" stroke=\"none\"/>")
end
function line(P, xs, ys, colour; dash = "", width = 2)
    d = join([string(k == 1 ? "M" : "L", f(px(P, x)), ",", f(py(P, y))) for (k, (x, y)) in enumerate(zip(xs, ys))], " ")
    println(P.io, "<path d=\"$d\" fill=\"none\" stroke=\"$colour\" stroke-width=\"$width\" stroke-linejoin=\"round\"", isempty(dash) ? "" : " stroke-dasharray=\"$dash\"", "/>")
end
function marker(P, x, y, colour; shape = :circle, r = 4.0, opacity = 1.0)
    X = px(P, x); Y = py(P, y)
    if shape == :circle
        println(P.io, "<circle cx=\"$(f(X))\" cy=\"$(f(Y))\" r=\"$r\" fill=\"$colour\" fill-opacity=\"$opacity\" stroke=\"white\" stroke-width=\"1\"/>")
    elseif shape == :ring                                    # a hollow circle
        println(P.io, "<circle cx=\"$(f(X))\" cy=\"$(f(Y))\" r=\"$r\" fill=\"white\" stroke=\"$colour\" stroke-width=\"2.5\"/>")
    elseif shape == :square
        a = 0.9r
        println(P.io, "<rect x=\"$(f(X - a))\" y=\"$(f(Y - a))\" width=\"$(f(2a))\" height=\"$(f(2a))\" fill=\"$colour\" fill-opacity=\"$opacity\" stroke=\"white\" stroke-width=\"1\"/>")
    elseif shape == :diamond
        a = 1.3r
        println(P.io, "<polygon points=\"$(f(X)),$(f(Y - a)) $(f(X - a)),$(f(Y)) $(f(X)),$(f(Y + a)) $(f(X + a)),$(f(Y))\" fill=\"$colour\" fill-opacity=\"$opacity\" stroke=\"white\" stroke-width=\"1\"/>")
    else                                                     # a triangle
        a = 1.25r
        println(P.io, "<polygon points=\"$(f(X)),$(f(Y - a)) $(f(X - a)),$(f(Y + 0.75a)) $(f(X + a)),$(f(Y + 0.75a))\" fill=\"$colour\" fill-opacity=\"$opacity\" stroke=\"white\" stroke-width=\"1\"/>")
    end
end
text(P, x, y, s; anchor = "start", colour = INK, size = 16, weight = "normal") =
    println(P.io, "<text x=\"$(f(x))\" y=\"$(f(y))\" text-anchor=\"$anchor\" fill=\"$colour\" font-size=\"$size\" font-weight=\"$weight\">$(esc(s))</text>")
# a key: one row per entry, a swatch (line, or marker) and its name in text ink
function key(P, x, y, entries; dy = 23)
    for (k, e) in enumerate(entries)
        Y = y + (k - 1) * dy
        if get(e, :kind, :line) == :line
            println(P.io, "<line x1=\"$(f(x))\" y1=\"$(f(Y - 5))\" x2=\"$(f(x + 22))\" y2=\"$(f(Y - 5))\" stroke=\"$(e.colour)\" stroke-width=\"3\"/>")
        else
            X = x + 11; R = 4.5
            if e.kind == :circle
                println(P.io, "<circle cx=\"$(f(X))\" cy=\"$(f(Y - 5))\" r=\"$R\" fill=\"$(e.colour)\"/>")
            elseif e.kind == :ring
                println(P.io, "<circle cx=\"$(f(X))\" cy=\"$(f(Y - 5))\" r=\"$R\" fill=\"white\" stroke=\"$(e.colour)\" stroke-width=\"2.5\"/>")
            elseif e.kind == :square
                a = 0.9R
                println(P.io, "<rect x=\"$(f(X - a))\" y=\"$(f(Y - 5 - a))\" width=\"$(f(2a))\" height=\"$(f(2a))\" fill=\"$(e.colour)\"/>")
            elseif e.kind == :diamond
                a = 1.3R
                println(P.io, "<polygon points=\"$(f(X)),$(f(Y - 5 - a)) $(f(X - a)),$(f(Y - 5)) $(f(X)),$(f(Y - 5 + a)) $(f(X + a)),$(f(Y - 5))\" fill=\"$(e.colour)\"/>")
            else
                a = 1.25R
                println(P.io, "<polygon points=\"$(f(X)),$(f(Y - 5 - a)) $(f(X - a)),$(f(Y - 5 + 0.75a)) $(f(X + a)),$(f(Y - 5 + 0.75a))\" fill=\"$(e.colour)\"/>")
            end
        end
        text(P, x + 30, Y, e.label; colour = INK)
    end
end

# --- the data
have(name) = isfile(pick(name))
for (name, script) in (("aps_cascade.csv", "aps_cascade.jl"), ("aps_scale.csv", "aps_scale.jl"), ("aps_necrosis.csv", "aps_necrosis.jl"))
    have(name) || println("results/", name, " is missing: run scripts/", script, " first; the panels that need it are left out")
end
c = have("aps_cascade.csv") ? read_csv(pick("aps_cascade.csv")) : Dict{String,String}[]
L = sort(unique([num(r, "tf_length_um") for r in c if !endswith(r["mode"], "_half")]))
function mean_ci(mode, l)
    v = [num(r, "blocked_pct") for r in c if r["mode"] == mode && num(r, "tf_length_um") == l]
    ci = bootstrap_ci(v; seed = round(Int, l))
    (avg(v), ci[1], ci[2], length(v))
end
sc = have("aps_scale.csv") ? read_csv(pick("aps_scale.csv")) : Dict{String,String}[]
nec = isfile(pick("aps_necrosis.csv")) ? read_csv(pick("aps_necrosis.csv")) : Dict{String,String}[]
flo = isfile(pick("aps_flowo2.csv")) ? read_csv(pick("aps_flowo2.csv")) : Dict{String,String}[]       # part E (optional)
slab = isfile(pick("aps_slab3d.csv")) ? read_csv(pick("aps_slab3d.csv")) : Dict{String,String}[]     # part F (optional)
budget = isfile(pick("aps_flowo2_budget.csv")) ? read_csv(pick("aps_flowo2_budget.csv")) : Dict{String,String}[]   # part E's oxygen budget (optional)

const PW = 470.0; const PH = 400.0           # one panel's plot area
h_key(rows) = PH - 30 - 23 * rows             # the top of a key that ends just above the bottom of the plot
const LEFT = 100.0; const TOP = 70.0; const GAP = 160.0
function draw_a(io, ox, oy)
    P = panel(io, ox, oy, PW, PH; xlim = (0.0, 470.0), ylim = (0.0, 100.0), xticks = [0, 50, 100, 150, 200, 250, 300, 350], yticks = 0:20:100,
              xlabel = "length of vessel wall exposing tissue factor (µm)", ylabel = "vessels lost (% of scored segments)", letter = "A",
              title = "Clots spread when vessels share flow")
    n = 0
    for (mode, colour) in (("alone", GREY), ("flow1", ORANGE), ("pressure", BLUE))
        st = [mean_ci(mode, l) for l in L]; n = st[1][4]
        band(P, L, [s[2] for s in st], [s[3] for s in st], colour)
        line(P, L, [s[1] for s in st], colour)
        for (l, s) in zip(L, st)
            marker(P, l, s[1], colour)
        end
    end
    key(P, px(P, 190), oy + h_key(3) + 12, [(colour = BLUE, label = "network, fixed pressure"), (colour = ORANGE, label = "network, fixed flow, one by one"),
                                           (colour = GREY, label = "each vessel counted alone")])
    text(P, px(P, 190), oy + PH - 6, string(n, " networks; line: mean; band: 95% CI"); colour = INK2, size = 14)
    ends = Dict(mode => mean_ci(mode, L[end])[1] for mode in ("alone", "flow1", "pressure"))      # direct labels at the end of each curve
    for (mode, l1, l2) in (("pressure", "fixed", "pressure"), ("flow1", "fixed flow,", "one by one"), ("alone", "each vessel", "alone"))
        text(P, px(P, L[end]) + 10, py(P, ends[mode]) + 5, l1; colour = INK, size = 15)
        text(P, px(P, L[end]) + 10, py(P, ends[mode]) + 23, l2; colour = INK, size = 15)
    end
    P
end
function draw_b(io, ox, oy)
    P = panel(io, ox, oy, PW, PH; xlim = (1e3, 1.5e6), ylim = (0.0, 100.0), xlog = true, xticks = [1e3, 1e4, 1e5, 1e6], yticks = 0:20:100,
              xlabel = "segments in a 3-D network (3 per junction)", ylabel = "vessels lost at 100 µm of TF (%)", letter = "B",
              title = "Network size, 10³ to 10⁶ segments")
    N = sort(unique(num.(sc, "segments")))
    for (k, colour) in (("lost_january_pct", GREY), ("lost_fixed_flow_pct", GREEN), ("lost_network_pct", BLUE))
        haskey(sc[1], k) || continue
        line(P, N, [avg([num(r, k) for r in sc if num(r, "segments") == n]) for n in N], colour)
        for r in sc
            marker(P, num(r, "segments"), num(r, k), colour)
        end
    end
    big = [r for r in sc if num(r, "segments") == maximum(N)][1]
    text(P, px(P, maximum(N)), py(P, 5), string("clot spread on ", fmt_thousands(round(Int, maximum(N))), " segments, one core: ", round(num(big, "t_fixed_flow_s") / 60, digits = 1),
         " min (fixed flow), ", round(num(big, "t_cascade_s") / 60, digits = 1), " min (fixed pressure)"); anchor = "end", colour = INK2, size = 13)
    key(P, ox + 14, oy + 22, [(colour = BLUE, label = "network, fixed pressure"), (colour = GREEN, label = "network, fixed flow, clots together"), (colour = GREY, label = "each vessel counted alone")])
    text(P, ox + 14, oy + 98, "line: mean; one point per network"; colour = INK2, size = 14)
    text(P, px(P, 3e5), py(P, 72), "fixed pressure"; anchor = "end", colour = INK)
    text(P, px(P, 3e5), py(P, 31) - 10, "fixed flow, together"; anchor = "middle", colour = INK)
    text(P, px(P, 3e5), py(P, 12) - 10, "each vessel alone"; anchor = "middle", colour = INK)
    P
end
function draw_c(io, ox, oy)
    P = panel(io, ox, oy, PW, PH; xlim = (0.0, 100.0), ylim = (0.0, 100.0), xticks = 0:20:100, yticks = 0:20:100,
              xlabel = "anoxic tissue, detailed model (%)", ylabel = "anoxic tissue, fast rule (%)", letter = "C",
              title = "Fast anoxia rules against the detailed model")
    line(P, [0.0, 100.0], [0.0, 100.0], GREY; dash = "5,4", width = 1.5)
    counts = Dict{String,Int}()
    for (part, shape) in (("networks", :triangle), ("arrays", :circle))
        rows = [r for r in nec if r["part"] == part && get(r, "case", "") in ("array", "network") && !isempty(r["full_pct"])]   # the test sets: arrays, networks after the cascade
        counts[part] = length(rows)
        for (col, colour) in (("distance_rule_pct", VIOLET), ("coarse_grid_pct", AQUA)), r in rows
            marker(P, num(r, "full_pct"), num(r, col), colour; shape = shape, r = 3.5, opacity = 0.8)
        end
    end
    # part E: the networks after clot spread with blood-borne oxygen (the 20-um grid run with the same blood)
    fe = [r for r in flo if r["drive"] != "open"]
    for r in fe
        marker(P, num(r, "anoxic_flow_pct"), num(r, "distance_rule_pct"), VIOLET; shape = :square, r = 3.5, opacity = 0.8)
        marker(P, num(r, "anoxic_flow_pct"), num(r, "coarse_grid_flow_pct"), AQUA; shape = :square, r = 3.5, opacity = 0.8)
    end
    # part F: the networks after clot spread in a 3-D slab (fixed walls; the default oxygen values, as the rest of the panel)
    ff = [r for r in slab if r["drive"] != "open" && get(r, "set", "default") == "default"]
    for r in ff
        marker(P, num(r, "full3d_pct"), num(r, "distance3d_pct"), VIOLET; shape = :diamond, r = 3.5, opacity = 0.8)
        marker(P, num(r, "full3d_pct"), num(r, "coarse3d_pct"), AQUA; shape = :diamond, r = 3.5, opacity = 0.8)
    end
    key(P, ox + 14, oy + 22, [(colour = VIOLET, label = "distance to nearest perfused vessel", kind = :circle), (colour = AQUA, label = "oxygen on 20-µm cells", kind = :circle)])
    rows = [(colour = INK2, label = string("vessel arrays (", get(counts, "arrays", 0), " cases)"), kind = :circle),
            (colour = INK2, label = string("networks after clot spread (", get(counts, "networks", 0), ")"), kind = :triangle)]
    isempty(fe) || push!(rows, (colour = INK2, label = string("the same, blood-borne oxygen (", length(fe), ")"), kind = :square))
    isempty(ff) || push!(rows, (colour = INK2, label = string("the same, 3-D slab (", length(ff), ")"), kind = :diamond))
    key(P, ox + 14, oy + 22 + 2 * 23 + 12, rows)                 # under the colour key, where the plot is empty
    text(P, px(P, 98), py(P, 4), "dashed line: agreement"; anchor = "end", colour = INK2, size = 14)
    P
end
function draw_d(io, ox, oy)
    P = panel(io, ox, oy, PW, PH; xlim = (1e3, 1.5e6), ylim = (1e-3, 1e3), xlog = true, ylog = true, xticks = [1e3, 1e4, 1e5, 1e6], yticks = [1e-3, 1e-2, 1e-1, 1e0, 1e1, 1e2, 1e3],
              xlabel = "segments in a 3-D network", ylabel = "seconds on one processor core", letter = "D", title = "What the calculation costs")
    N = sort(unique(num.(sc, "segments")))
    for (k, colour, name) in (("t_cascade_s", BLUE, "clot spread, fixed pressure"), ("t_fixed_flow_s", GREEN, "clot spread, fixed flow"), ("t_flow_s", ORANGE, "one flow solve"))
        ys = [avg([num(r, k) for r in sc if num(r, "segments") == n]) for n in N]
        line(P, N, ys, colour)
        for (n, y) in zip(N, ys)
            marker(P, n, y, colour)
        end
    end
    key(P, ox + 14, oy + 22, [(colour = BLUE, label = "clot spread, fixed pressure"), (colour = GREEN, label = "clot spread, fixed flow"), (colour = ORANGE, label = "one flow solve (conjugate gradients)")])
    text(P, ox + 14, oy + 98, "clots together; mean over draws;"; colour = INK2, size = 14)
    text(P, ox + 14, oy + 116, "the smallest size includes compiling"; colour = INK2, size = 14)
    P
end
# panel E (poster): anoxic tissue after clot spread counted per vessel, with fixed walls and with blood-borne oxygen
function draw_e(io, ox, oy)
    P = panel(io, ox, oy, PW, PH; xlim = (0.0, 7.0), ylim = (0.0, 60.0), xticks = Float64[], yticks = 0:10:60,
              xlabel = "", ylabel = "anoxic tissue (%)", letter = "E", title = "Blood-borne oxygen after clot spread")
    for (k, (drive, colour, name)) in enumerate((("pressure", BLUE, "fixed pressure, TF 100 µm"), ("flow1", ORANGE, "fixed flow, TF 150 µm")))
        rows = [r for r in flo if r["drive"] == drive]
        isempty(rows) && continue
        x0 = 3.5 * (k - 1)
        for (j, (col, shape, c)) in enumerate((("anoxic_january_pct", :circle, GREY), ("anoxic_fixed_pct", :ring, colour), ("anoxic_flow_pct", :circle, colour)))
            v = [num(r, col) for r in rows]
            m = avg(v); ci = length(unique(v)) > 1 ? bootstrap_ci(v; seed = 7 + j) : (m, m)
            x = x0 + 0.8 + j * 0.65
            line(P, [x, x], [ci[1], ci[2]], c; width = 2)
            marker(P, x, m, c; shape = shape, r = 6.0)
            text(P, px(P, x) + 10, py(P, m) + (m < 1.5 ? -8 : 5), string(round(m, digits = 1)); anchor = "start", colour = INK, size = 14)   # a zero label sits above the axis
        end
        text(P, px(P, x0 + 2.1), py(P, 0) + 24, name; anchor = "middle", colour = INK, size = 14)
    end
    key(P, ox + 14, oy + 22, [(colour = GREY, label = "each vessel alone, fixed walls", kind = :circle), (colour = INK2, label = "after clot spread, fixed walls (60 mmHg)", kind = :ring),
                              (colour = INK2, label = "after clot spread, blood-borne oxygen", kind = :circle)])
    text(P, ox + 14, oy + 98, string("mean and 95% bootstrap CI over ", count(r -> r["drive"] == "pressure", flo), " networks"); colour = INK2, size = 14)
    # the condition the blood-borne shares hold under (refs/aps_notes.md, section 6.6): the networks' perfusion, from the budget script
    if !isempty(budget)
        perf = avg([num(r, "perfusion_mL_100mL_min") for r in budget if r["part"] == "budget" && r["drive"] == "open"])
        text(P, ox + 14, oy + 116, string("blood entering at 60 mmHg (assumed); perfusion ", round(perf, digits = 1), " mL/100 mL/min"); colour = INK2, size = 14)
    end
    P
end
function write_svg(path, w, h, draws)
    io = IOBuffer()
    println(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"$(round(Int, w))\" height=\"$(round(Int, h))\" viewBox=\"0 0 $(round(Int, w)) $(round(Int, h))\" font-family=\"Helvetica, Arial, sans-serif\" font-size=\"16\">")
    println(io, "<rect width=\"100%\" height=\"100%\" fill=\"white\"/>")
    for (k, d) in enumerate(draws)
        d(io, LEFT + (k - 1) * (PW + GAP), TOP)
    end
    println(io, "</svg>")
    open(p -> write(p, take!(io)), path, "w")
end
H = TOP + PH + 75
ready = Dict("a" => !isempty(c), "b" => !isempty(sc), "c" => !isempty(nec), "d" => !isempty(sc), "e" => !isempty(flo))
all(values(ready)) && write_svg(joinpath(FIG, "aps_figure.svg"), LEFT + 3PW + 2GAP + 30, H, [draw_a, draw_b, draw_c])
for (name, d) in (("a", draw_a), ("b", draw_b), ("c", draw_c), ("d", draw_d), ("e", draw_e))
    ready[name] && write_svg(joinpath(FIG, "aps_panel_$(name).svg"), LEFT + PW + 30, H, [d])
end
println("figures written to ", FIG)
