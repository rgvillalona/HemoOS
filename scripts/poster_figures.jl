# Figures for the CMBE poster, drawn from results that are already saved. Nothing is computed here.
#
#   julia --project=. scripts/poster_figures.jl            (the figures)
#   julia --project=. scripts/poster_figures.jl forecast   (a look ahead: the layout line from the forecast, marked as one)
#
# Reads the reports of scripts/rule_in_array.jl that are kept in expected/ and the tables of cases of
# the two runs of scripts/rule_in_layout.jl that are saved in refs/layout_working/runs/. Where such a
# table is missing the line of the layouts is left out. "forecast" draws that line from the second
# solver's forecast instead (refs/layout_working/forecast/), dashed and named as a forecast, whether
# or not a run is saved: the look that was taken before the runs at where the line would lie. Those
# files are written with "_forecast" in the name and are not for the poster.
#
# Writes figures/poster_necrosis.svg (default oxygen values), poster_necrosis_rat.svg (the values
# measured in a rat carcinoma) and poster_necrosis_both.svg (the two side by side), and prints every
# number drawn with the file it was read from.
#
# A second figure, figures/poster_distances.svg, sets three distances between tissue and its nearest
# vessel side by side: as measured in sections of 11 glioblastomas (the reading of the published
# figure in refs/tissue_side_by_side_working/), in the regular arrays of the runs (the same folder),
# and in random layouts of vessels without and with vessel-free gaps (refs/layout_working/). It needs
# no run of scripts/rule_in_layout.jl: the layouts are fixed by that script's seed, and the tables
# read here were made before any run. It is not written with "forecast".
#
# A third figure, figures/poster_lookup.svg, sets the same saved runs out as a table that a digital
# twin could look up for one pixel of a perfusion scan: blood volume across, the share of vessels
# clotted down, and in each cell the share of the tissue that is necrotic. Blood volume is worked
# out from how far apart the vessels are; nothing else is new. It is not written with "forecast".
#
# The drawing follows a few fixed choices: one hue from light to dark as the vessels get farther
# apart (the spacings are an ordered scale), a second hue for the layouts, every line named at its
# end, names and numbers in text ink and never in the colour of a line, a hairline grid. The colours
# were checked for readers with colour-vision deficiency.

const ROOT = normpath(joinpath(@__DIR__, ".."))
const EXPECTED = joinpath(ROOT, "expected")
const LAYOUT = joinpath(ROOT, "refs", "layout_working")
const FIG = joinpath(ROOT, "figures")
mkpath(FIG)

length(ARGS) <= 1 || error("at most one argument: \"forecast\"")
const forecast = length(ARGS) == 1 && ARGS[1] == "forecast"
(isempty(ARGS) || forecast) || error("the argument can only be \"forecast\", not \"", ARGS[1], "\"")

# ---------------------------------------------------------------- what is drawn, and from which file
struct Curve
    name::String               # at the end of the line; " | " starts a second line of it
    x::Vector{Float64}         # vessels clotted, % (means); the first point is "no vessel blocked"
    y::Vector{Float64}         # tissue necrotic, % (means)
    tf::Vector{Int}            # TF length of each point, um (0 for the first)
    colour::String
    layout::Bool               # the line of the layouts, not of an array
    dashed::Bool
    source::String
    draws::Int                 # random draws (arrays) or layouts behind each point
end

"One line of the figure from a saved report of scripts/rule_in_array.jl."
function array_curve(file, colour)
    L = readlines(joinpath(EXPECTED, file))
    spacing = round(Int, parse(Float64, match(r"radius [\d.]+ um, ([\d.]+) um apart", L[2])[1]))
    draws = parse(Int, match(r"; (\d+) independent draws", L[3])[1])
    base = nothing                                          # tissue necrotic with no vessel blocked
    for l in L
        if l == "PASS  with no vessel blocked there is no necrosis"
            base = 0.0
        else
            m = match(r"^with no vessel blocked, ([\d.]+)% of the scored tissue is necrotic already", l)
            m === nothing || (base = parse(Float64, m[1]))
        end
    end
    base === nothing && error(file, ": no line says what is necrotic with no vessel blocked")
    first_row = findfirst(l -> startswith(l, "for each TF length"), L) + 3
    last_row = findfirst(l -> startswith(l, "distinct sets"), L) - 1
    x = [0.0]; y = [base]; tf = [0]
    for l in L[first_row:last_row]
        m = match(r"^\s+(\d+)\s+[\d.]+\s+[\d.]+\s+([\d.]+) \([\d.]+-[\d.]+\)\s+([\d.]+) \([\d.]+-[\d.]+\)", l)
        m === nothing && error(file, ": a row of the table could not be read: ", l)
        push!(tf, parse(Int, m[1])); push!(x, parse(Float64, m[2])); push!(y, parse(Float64, m[3]))
    end
    length(x) == 9 || error(file, ": expected 8 TF lengths, found ", length(x) - 1)
    Curve(string(spacing, " µm"), x, y, tf, colour, false, false, joinpath("expected", file), draws)
end

"The line of the layouts from tables of cases (counts of cells), or nothing when there are none."
function layout_curve(files, colour, name, dashed)
    all(isfile, files) || return nothing
    rows = Dict{Int,Vector{Tuple{Float64,Float64}}}()       # TF length => (blocked %, necrotic %) of each layout
    for f in files
        head = String[]
        for (i, line) in enumerate(eachline(f))
            isempty(strip(line)) && continue
            if i == 1
                head = split(line, ',')
                continue
            end
            v = Dict(zip(head, split(line, ',')))
            n(k) = parse(Float64, v[k])
            tissue = n("tissue_within80") + n("tissue_80to120") + n("tissue_beyond120")
            dead = n("necrotic_within80") + n("necrotic_80to120") + n("necrotic_beyond120")
            push!(get!(rows, round(Int, n("tf_length_um")), Tuple{Float64,Float64}[]),
                  (100 * n("blocked_scored") / n("scored_vessels"), 100 * dead / tissue))
        end
    end
    tf = sort(collect(keys(rows)))
    counts = unique(length(rows[t]) for t in tf)
    length(counts) == 1 || error("the layouts do not all have the same TF lengths")
    mean(v) = sum(v) / length(v)
    Curve(name, [mean(first.(rows[t])) for t in tf], [mean(last.(rows[t])) for t in tf], tf, colour, true, dashed,
          join((relpath(f, ROOT) for f in files), ", "), counts[1])
end

# one hue, light to dark as the vessels get farther apart; a second hue for the layouts
const BLUES = ("#84b9f3", "#519ced", "#257de0", "#1b64be", "#0e3d7e")
const ORANGE = "#f47230"
const INK = "#191919"          # names, numbers, titles
const INK2 = "#666666"         # axes, notes
const GRID = "#e7e7e7"
const AXIS = "#c2c2c2"

const default_files = ("step3_array_78_cv0.7_n160.txt", "step3_array_140_cv0.7_n160.txt", "step3_array_n88.txt",
                       "step3_array_220_cv0.7_n88.txt", "step3_array_240_cv0.7_n88.txt")
const rat_files = ("step3_array_78_cv0.7_measured.txt", "step3_array_140_cv0.7_n160_measured.txt", "step3_array_n88_measured.txt",
                   "step3_array_220_cv0.7_n88_measured.txt", "step3_array_240_cv0.7_n88_measured.txt")

function layouts_for(tag)
    if forecast                # the forecast is drawn as a forecast even when a run is saved
        kind = tag == "" ? "default" : "measured"
        files = [joinpath(LAYOUT, "forecast", string(kind, "_", r, ".csv")) for r in ("1_3", "4_6", "7_9", "10_12")]
        return layout_curve(files, ORANGE, "layouts (a forecast, | not a run)", true)
    end
    run = joinpath(LAYOUT, "runs", string("step3_layout_cases", tag, ".csv"))
    isfile(run) ? layout_curve([run], ORANGE, "glioblastoma-like | layouts", false) : nothing
end

const sets = (
    (title = "Default oxygen values: 60 mmHg at the vessel wall, 7.0 mmHg/s consumed", short = "default values",
     curves = Curve[array_curve(f, c) for (f, c) in zip(default_files, BLUES)], layouts = layouts_for("")),
    (title = "Rat-tumour oxygen values: 26 mmHg at the vessel wall, 10.7 mmHg/s consumed", short = "rat values",
     curves = Curve[array_curve(f, c) for (f, c) in zip(rat_files, BLUES)], layouts = layouts_for("_measured")),
)
drawn(s) = s.layouts === nothing ? s.curves : vcat(s.curves, [s.layouts])

println("tissue necrotic (%) against vessels clotted (%): the means that are drawn")
for s in sets
    println(s.title)
    for c in drawn(s)
        println("  ", rpad(replace(c.name, " | " => " "), 32), join((string(a, " -> ", b) for (a, b) in zip(round.(c.x, digits = 1), round.(c.y, digits = 1))), ", "))
        println("  ", " "^32, "(", c.draws, c.layout ? " layouts; " : " draws; ", c.source, ")")
    end
    s.layouts === nothing && println("  glioblastoma-like layouts: no saved run yet (refs/layout_working/runs/); the line is left out")
end

# ---------------------------------------------------------------- drawing
# The share of vessels with a thrombus counted in resected glioblastomas (Prayson et al. 2009, in
# the 66 of 96 tumours that had any): refs/tissue_side_by_side.md.
const CLOT_LOW, CLOT_MEAN, CLOT_HIGH = 1.1, 10.7, 42.9
const XMAX = 82.0

esc(s) = replace(replace(replace(String(s), "&" => "&amp;"), "<" => "&lt;"), ">" => "&gt;")
p1(v) = string(round(v, digits = 1))
p2(v) = string(round(v, digits = 2))

# The width of a text in Arial, near enough to keep names and numbers clear of the lines (em per character).
const EM = Dict('i' => 0.22, 'j' => 0.22, 'l' => 0.22, 'f' => 0.28, 't' => 0.28, 'r' => 0.33, 'm' => 0.83, 'w' => 0.72,
                'c' => 0.5, 'k' => 0.5, 's' => 0.5, 'v' => 0.5, 'x' => 0.5, 'y' => 0.5, 'z' => 0.5,
                ' ' => 0.28, '.' => 0.28, ',' => 0.28, ':' => 0.28, ';' => 0.28, '/' => 0.28, '\'' => 0.19, '(' => 0.33, ')' => 0.33,
                '-' => 0.33, '%' => 0.89, 'I' => 0.28, 'M' => 0.83, 'W' => 0.94)
em(ch) = haskey(EM, ch) ? EM[ch] : isuppercase(ch) ? 0.69 : 0.556
width(s, size; bold = false) = (bold ? 1.06 : 1.0) * size * sum(em(ch) for ch in s; init = 0.0)

function text!(io, x, y, s; size = 16, anchor = "start", fill = INK2, weight = "normal", rotate = nothing)
    tr = rotate === nothing ? "" : string(" transform=\"rotate(", p1(rotate), " ", p1(x), " ", p1(y), ")\"")
    println(io, "<text x=\"", p1(x), "\" y=\"", p1(y), "\" font-size=\"", size, "\" text-anchor=\"", anchor, "\" font-weight=\"", weight, "\"", tr,
            " fill=\"", fill, "\">", esc(s), "</text>")
end

"A text broken into lines no wider than `room`."
function wrap(s, size, room)
    lines = String[]; line = ""
    for word in split(s, ' ')
        trial = line == "" ? String(word) : string(line, " ", word)
        if width(trial, size) > room && line != ""
            push!(lines, line); line = String(word)
        else
            line = trial
        end
    end
    line == "" || push!(lines, line)
    lines
end

"Middles for names that must not touch: each as near its wanted place as its neighbours allow."
function spread(want, heights, lo, hi)
    order = sortperm(want)
    y = Float64[want[k] for k in order]
    h = Float64[heights[k] for k in order]
    n = length(y)
    for _ in 1:400
        for k in 1:(n - 1)
            short = (h[k] + h[k + 1]) / 2 + 4 - (y[k + 1] - y[k])
            if short > 0
                y[k] -= short / 2; y[k + 1] += short / 2
            end
        end
        y[1] = max(y[1], lo + h[1] / 2); y[n] = min(y[n], hi - h[n] / 2)
    end
    placed = similar(y)
    placed[order] = y
    placed
end

"Points 1.5 px apart along a line through `pts`."
function along(pts)
    out = Tuple{Float64,Float64}[]
    for k in 1:(length(pts) - 1)
        (a, b), (c, d) = pts[k], pts[k + 1]
        n = max(1, ceil(Int, hypot(c - a, d - b) / 1.5))
        append!(out, [(a + (c - a) * i / n, b + (d - b) * i / n) for i in 0:n])
    end
    out
end
outline(box) = along([(box[1], box[2]), (box[3], box[2]), (box[3], box[4]), (box[1], box[4]), (box[1], box[2])])

"""
One panel: tissue necrotic against vessels clotted. `ox, oy` is the top left corner of the plot
area and `pw, ph` its size. The point of every line at the TF length `mark` (half the vessels
clotted) is ringed, and its value stands beside the name of the line.
"""
function panel!(io, ox, oy, pw, ph, curves, layouts; ymax = 100.0, heading = "", mark = 350)
    sx(x) = ox + x / XMAX * pw
    sy(y) = oy + ph - y / ymax * ph
    all_curves = layouts === nothing ? curves : vcat(curves, [layouts])
    # the share of vessels with a clot counted in glioblastoma: a band and its mean
    println(io, "<rect x=\"", p1(sx(CLOT_LOW)), "\" y=\"", p1(oy), "\" width=\"", p1(sx(CLOT_HIGH) - sx(CLOT_LOW)), "\" height=\"", p1(ph),
            "\" fill=\"", INK, "\" fill-opacity=\"0.05\"/>")
    for t in 0:20:Int(ymax)
        println(io, "<line x1=\"", p1(ox), "\" y1=\"", p1(sy(t)), "\" x2=\"", p1(ox + pw), "\" y2=\"", p1(sy(t)), "\" stroke=\"", t == 0 ? AXIS : GRID, "\" stroke-width=\"1\"/>")
        text!(io, ox - 10, sy(t) + 5.5, string(t); anchor = "end")
    end
    for t in 0:20:80
        println(io, "<line x1=\"", p1(sx(t)), "\" y1=\"", p1(oy + ph), "\" x2=\"", p1(sx(t)), "\" y2=\"", p1(oy + ph + 6), "\" stroke=\"", AXIS, "\" stroke-width=\"1\"/>")
        text!(io, sx(t), oy + ph + 25, string(t); anchor = "middle")
    end
    text!(io, ox + pw / 2, oy + ph + 54, "vessels clotted by the rule (%)"; anchor = "middle", size = 17)
    text!(io, ox - 52, oy + ph / 2, "tissue necrotic (%)"; anchor = "middle", size = 17, rotate = -90)
    heading == "" || text!(io, ox, oy - 16, heading; size = 17, fill = INK, weight = "bold")

    # what the name of the dashed diagonal has to keep clear of, in pixels: the lines, their points,
    # the dashed line of the clot counts and the words beside it
    lines = [[(sx(a), sy(b)) for (a, b) in zip(c.x, c.y)] for c in all_curves]
    obstacles = vcat((along(l) for l in lines)...)
    for l in lines, (a, b) in l, t in 0:45:315
        push!(obstacles, (a + 6.5 * cosd(t), b + 6.5 * sind(t)))
    end
    append!(obstacles, along([(sx(CLOT_MEAN), oy), (sx(CLOT_MEAN), oy + ph)]))
    note = (sx(CLOT_MEAN) + 8, oy + 6, sx(CLOT_MEAN) + 8 + width("glioblastoma: mean 10.7%", 15), oy + 64)
    append!(obstacles, outline(note))

    # the line on which every clotted vessel costs the whole of its own territory and nothing more
    d = min(XMAX, ymax)
    diagonal = [(sx(0.0), sy(0.0)), (sx(d), sy(d))]
    println(io, "<line x1=\"", p1(diagonal[1][1]), "\" y1=\"", p1(diagonal[1][2]), "\" x2=\"", p1(diagonal[2][1]), "\" y2=\"", p1(diagonal[2][2]),
            "\" stroke=\"", INK2, "\" stroke-width=\"1.5\" stroke-dasharray=\"6 4\"/>")
    words = "one territory lost per clotted vessel"
    ux, uy = pw / XMAX, -ph / ymax                          # along the diagonal, in pixels; (-uy, ux) points below it
    len = hypot(ux, uy); ux /= len; uy /= len
    long = width(words, 14)
    # right of the band first, above the line and then below it; after that anywhere along the line
    tries = vcat([(side, start) for start in (46.0, 48.0, 50.0) for side in (-1, 1)],
                 [(side, start) for side in (-1, 1) for start in 14.0:2.0:44.0])
    best = nothing
    for (side, start) in tries
        off = side == -1 ? -7.0 : 18.0                      # from the line to the baseline of the words
        x0 = sx(start) - uy * off; y0 = sy(start) + ux * off
        middle = along([(x0 + uy * 3.5, y0 - ux * 3.5), (x0 + uy * 3.5 + ux * long, y0 - ux * 3.5 + uy * long)])   # through the middle of the letters
        all(ox <= a <= ox + pw && oy + 8 <= b <= oy + ph for (a, b) in middle) || continue
        room = minimum(hypot(a - c, b - e) for (a, b) in middle, (c, e) in obstacles)
        (best === nothing || room > best[1]) && (best = (room, x0, y0))
        room >= 13.0 && break                               # clear of everything: take it
    end
    text!(io, best[2], best[3], words; size = 14, rotate = -atand(ph / ymax, pw / XMAX))

    println(io, "<line x1=\"", p1(sx(CLOT_MEAN)), "\" y1=\"", p1(oy), "\" x2=\"", p1(sx(CLOT_MEAN)), "\" y2=\"", p1(oy + ph), "\" stroke=\"", INK2,
            "\" stroke-width=\"1.5\" stroke-dasharray=\"6 4\"/>")
    text!(io, note[1], oy + 20, "Vessels with a clot, counted"; size = 15, fill = INK)
    text!(io, note[1], oy + 39, "in glioblastoma: mean 10.7%"; size = 15, fill = INK)
    text!(io, note[1], oy + 58, "(range 1.1 to 42.9%)"; size = 15)

    # the lines, the lightest first and the layouts last and heavier
    for (c, l) in zip(all_curves, lines)
        dash = c.dashed ? " stroke-dasharray=\"7 5\"" : ""
        println(io, "<polyline points=\"", join((string(p1(a), ",", p1(b)) for (a, b) in l), " "), "\" fill=\"none\" stroke=\"", c.colour,
                "\" stroke-width=\"", c.layout ? 3 : 2, "\" stroke-linejoin=\"round\" stroke-linecap=\"round\"", dash, "/>")
        for (a, b) in l
            println(io, "<circle cx=\"", p1(a), "\" cy=\"", p1(b), "\" r=\"", c.layout ? 5 : 4.5, "\" fill=\"", c.colour, "\" stroke=\"#ffffff\" stroke-width=\"2\"/>")
        end
    end
    for (c, l) in zip(all_curves, lines)                    # the ring: half the vessels clotted
        a, b = l[findfirst(==(mark), c.tf)]
        println(io, "<circle cx=\"", p1(a), "\" cy=\"", p1(b), "\" r=\"8\" fill=\"none\" stroke=\"", INK, "\" stroke-width=\"1.25\"/>")
    end

    # beside the plot: a name at the end of every line and, in a column, its value at the ringed point.
    # Names are moved apart where two would touch, with a thin line to the end of their curve.
    want = [l[end][2] for l in lines]
    top = argmin(want)                                      # the highest line: its name says what the lengths are
    names = [c.layout ? split(c.name, " | ") : [k == top ? string(c.name, " apart") : c.name] for (k, c) in enumerate(all_curves)]
    heights = [19.0 * length(n) for n in names]
    place = spread(want, heights, oy + 40.0, oy + ph + 12.0)
    xl = ox + pw + 16
    xv = xl + 190                                           # the right edge of the column of values
    text!(io, xv, oy + 8, "necrotic with half"; size = 13, anchor = "end")
    text!(io, xv, oy + 24, "the vessels clotted"; size = 13, anchor = "end")
    println(io, "<circle cx=\"", p1(xv - width("necrotic with half", 13) - 11), "\" cy=\"", p1(oy + 3.5), "\" r=\"6\" fill=\"none\" stroke=\"", INK, "\" stroke-width=\"1.25\"/>")
    for (k, c) in enumerate(all_curves)
        if abs(place[k] - want[k]) > 2.5
            println(io, "<line x1=\"", p1(lines[k][end][1] + 7), "\" y1=\"", p1(lines[k][end][2]), "\" x2=\"", p1(xl - 4), "\" y2=\"", p1(place[k]),
                    "\" stroke=\"", INK2, "\" stroke-width=\"1\"/>")
        end
        for (i, words) in enumerate(names[k])
            text!(io, xl, place[k] + 5.5 + 19.0 * (i - 1) - 9.5 * (length(names[k]) - 1), words; fill = INK)
        end
        text!(io, xv, place[k] + 5.5, string(p1(c.y[findfirst(==(mark), c.tf)]), "%"); fill = INK, weight = "bold", anchor = "end")
    end
end

"How many random draws are behind the points of each line, in words."
function draws_words(curves)
    list(v) = length(v) == 1 ? v[1] : string(join(v[1:end-1], ", "), " and ", v[end])
    counts = sort(unique(c.draws for c in curves); rev = true)
    join((string(n, " at ", list([replace(c.name, " µm" => "") for c in curves if c.draws == n]), " µm apart") for n in counts), ", ")
end

function figure(path, which)
    shown = which == 0 ? collect(sets) : [sets[which]]
    pw, ph = 560.0, 430.0
    left, right, gap = 82.0, 234.0, 316.0
    W = left + length(shown) * pw + (length(shown) - 1) * gap + right
    with_layouts = any(s.layouts !== nothing for s in shown)

    if which == 0
        under = string("Tissue necrotic against the share of vessels the rule clots, in regular arrays of vessels 78 to 240 µm apart",
                       with_layouts ? " and in layouts with the vessel distances of glioblastoma tissue." : ".")
    else
        s = sets[which]
        half(name) = (c = s.curves[findfirst(c -> c.name == name, s.curves)]; p1(c.y[findfirst(==(350), c.tf)]))
        under = string("With half the vessels clotted (ringed), ", half("140 µm"), "% of the tissue is necrotic where vessels are 140 µm apart and ", half("240 µm"), "% at 240 µm.")
    end
    under = wrap(under, 16, W - 48)
    top = 110.0 + 22 * length(under)

    notes = String["Regular arrays of vessels in a 2D slice of tissue. Along each line the TF-exposing length rises from 100 to 600 µm; the first point is no clotting."]
    d = unique(draws_words(s.curves) for s in shown)
    push!(notes, length(d) == 1 ? string("Each point is a mean over random draws of wall shear rate: ", d[1], ".") :
                 string("Each point is a mean over random draws of wall shear rate. ", join((string(uppercasefirst(s.short), ": ", draws_words(s.curves), ".") for s in shown), " ")))
    if with_layouts
        l = first(s.layouts for s in shown if s.layouts !== nothing)
        push!(notes, l.dashed ? "Layouts: a FORECAST made before the run, on cells of 4 µm, for 12 random layouts with the vessel distances of glioblastoma tissue. Not a result." :
                     string("Glioblastoma-like layouts: means over ", l.draws, " random layouts of vessels with the distances measured in glioblastoma sections (Mayer et al. 2012)."))
    end
    push!(notes, "Band and dashed vertical line: vessels with a thrombus, counted outside necrotic areas in the 66 of 96 resected glioblastomas that had any (Prayson et al. 2009).")
    any(s -> s === sets[2], shown) && push!(notes, "Rat-tumour oxygen values: Dewhirst et al. 1992, 1994.")
    foot = wrap(join(notes, " "), 13, W - 48)
    H = top + ph + 78 + 18 * length(foot) + 10

    io = IOBuffer()
    println(io, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>")
    println(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"", p1(W), "\" height=\"", p1(H), "\" viewBox=\"0 0 ", p1(W), " ", p1(H),
            "\" font-family=\"Arial, Helvetica, sans-serif\">")
    println(io, "<rect width=\"", p1(W), "\" height=\"", p1(H), "\" fill=\"#ffffff\"/>")
    text!(io, 24, 40, "How much tissue dies depends on how far apart the vessels are"; size = 25, fill = INK, weight = "bold")
    for (k, line) in enumerate(under)
        text!(io, 24, 46 + 22 * k, line; size = 16)
    end
    for (k, s) in enumerate(shown)
        panel!(io, left + (k - 1) * (pw + gap), top, pw, ph, s.curves, s.layouts; heading = s.title)
    end
    for (k, line) in enumerate(foot)
        text!(io, 24, top + ph + 78 + 18 * k, line; size = 13)
    end
    println(io, "</svg>")
    write(path, take!(io))
    println("wrote ", relpath(path, ROOT))
end

const suffix = forecast ? "_forecast" : ""
figure(joinpath(FIG, string("poster_necrosis", suffix, ".svg")), 1)
figure(joinpath(FIG, string("poster_necrosis_rat", suffix, ".svg")), 2)
figure(joinpath(FIG, string("poster_necrosis_both", suffix, ".svg")), 0)

# ================================================================ the second figure: three distances
# How far tissue lies from its vessels, by the three measures of Mayer et al. (Int J Oncol 2012,
# figure 5; sections of 11 glioblastomas), beside the same three in the regular arrays of the runs
# and in two kinds of random layout: vessels at random, and vessels at random outside a few
# vessel-free discs (the layouts of scripts/rule_in_layout.jl). Every number is read from a file
# that was saved when it was worked out:
#   refs/tissue_side_by_side_working/read_figure5.txt     the box plot of the tumours, read off the figure
#   refs/tissue_side_by_side_working/array_geometry.txt   the regular arrays
#   refs/tissue_side_by_side_working/figure5_match.txt    the regular array that has each value of the tumours
#   refs/layout_working/layouts_julia.txt                 the 12 layouts of the run, as rule_in_layout.jl builds them
#   refs/layout_working/no_discs.txt                      the same without the vessel-free discs (second program)
# Writes figures/poster_distances.svg. A third hue names the layouts without gaps; every row is named
# at its left, so no colour has to be told from another.
const TISSUE = joinpath(ROOT, "refs", "tissue_side_by_side_working")
const AQUA = "#00b894"
const BOXGREY = "#b3b3b3"

struct Measure
    key::String                # as the saved files call it
    heading::String            # above its plot
    under::String              # under the heading: what the numbers are
    unit::String               # after a number
    box::Vector{Float64}       # the 11 tumours: lowest drawn, lower end of the box, its line, upper end, highest drawn
    top::Float64               # the right end of the axis
    step::Int                  # between tick marks
    spacing::Vector{Float64}   # for each of the five values: how far apart the vessels of the regular array are that has it
end

struct Row
    label::Vector{String}      # one or two lines at the left
    colour::String
    value::Vector{Float64}     # by measure: an array's own value, or the mean of the layouts
    low::Vector{Float64}       # the lowest and the highest of the layouts; the value itself for an array
    high::Vector{Float64}
    each::Vector{Vector{Float64}}   # every layout, by measure; empty for an array
    source::String
end

bars(l) = String[strip(c) for c in split(l, '|') if !isempty(strip(c))]

function tumour_box(name)
    L = readlines(joinpath(TISSUE, "read_figure5.txt"))
    k = findfirst(l -> startswith(l, string("| ", name, " |")), L)
    k === nothing && error("read_figure5.txt has no row for ", name)
    v = parse.(Float64, bars(L[k])[2:6])
    issorted(v) || error("read_figure5.txt, ", name, ": the five values are not in order")
    v
end

function matching_spacing(key, value)
    for l in eachline(joinpath(TISSUE, "figure5_match.txt"))
        m = match(r"^(\w+) ([\d.]+)(?: um|%): a regular array ([\d.]+) um apart$", l)
        m !== nothing && m[1] == key && parse(Float64, m[2]) == value && return parse(Float64, m[3])
    end
    error("figure5_match.txt has no line for ", key, " ", value)
end

const measures = let icd = tumour_box("ICD-M (um)"), f80 = tumour_box("DLF80 (%)"), f120 = tumour_box("DLF120 (%)")
    (Measure("ICD", "Distance between vessels", "mean, µm", " µm", icd, 260.0, 50, [matching_spacing("ICD", v) for v in icd]),
     Measure("DLF80", "Farther than 80 µm from a vessel", "% of the area", "%", f80, 50.0, 10, [matching_spacing("DLF80", v) for v in f80]),
     Measure("DLF120", "Farther than 120 µm from a vessel", "% of the area", "%", f120, 50.0, 10, [matching_spacing("DLF120", v) for v in f120]))
end
# No regular array lies between the whiskers in the first measure and in the third: the widest array
# that has the tumours' distance between vessels is closer-set than the closest that has their
# tissue beyond 120 um. The title of the figure says so, and this line holds it to that.
measures[1].spacing[5] < measures[3].spacing[1] || error("a regular array could now lie between the whiskers in the first and the third measure: the figure's title no longer holds")
const tumour_spread = tumour_box("ICD-SD (um)")[3]         # the spread of the distance inside a tumour: not matched by any layout here

function array_rows()
    file = joinpath(TISSUE, "array_geometry.txt")
    L = readlines(file)
    startswith(L[1], "| Spacing (um) | ICD (um) | DLF80 (%) | DLF120 (%) |") || error("array_geometry.txt does not start with the table of the five arrays")
    rows = Row[]
    for (k, l) in enumerate(L[3:7])
        v = parse.(Float64, bars(l)[1:4])
        v[1] == (78, 140, 180, 220, 240)[k] || error("array_geometry.txt: the arrays are not 78, 140, 180, 220 and 240 um apart")
        push!(rows, Row([string(round(Int, v[1]), k == 1 ? " µm apart" : " µm")], BLUES[k], v[2:4], v[2:4], v[2:4], Vector{Float64}[], relpath(file, ROOT)))
    end
    rows
end

"""
The layouts of one table: for each, the distance between vessels (um) and the area farther than 80
and than 120 um from a vessel (%), with the means as the table prints them, the mean spread of the
distance and the mean number of vessels per mm2. `ncols` numbers stand in a row of a layout, the
area beyond 80 um at place `at` and the vessels per mm2 just before it.
"""
function layout_table(lines, ncols, at)
    each = Vector{Float64}[]; means = Float64[]; sd = NaN; density = NaN; densities = Float64[]
    for l in lines
        t = split(l)
        isempty(t) && continue
        if length(t) == ncols && all(x -> tryparse(Float64, x) !== nothing, t)
            v = parse.(Float64, t)
            v[1] == length(each) + 1 || error("the rows of the layouts are not in order: ", l)
            push!(each, [v[at + 2], v[at], v[at + 1]])
            push!(densities, v[at - 1])
        elseif t[1] == "mean" && length(t) == 6
            v = parse.(Float64, t[2:6])
            means = [v[4], v[2], v[3]]; sd = v[5]; density = v[1]
        end
    end
    (length(each) == 12 && length(means) == 3) || error("expected 12 layouts and a row of means, found ", length(each), " layouts")
    for k in 1:3                                            # the row of means is the mean of the rows, to the last digit printed
        abs(sum(e[k] for e in each) / 12 - means[k]) <= 0.051 || error("the row of means is not the mean of the 12 rows")
    end
    abs(sum(densities) / 12 - density) <= 0.051 || error("the mean number of vessels per mm2 is not the mean of the 12 rows")
    (each = each, means = means, sd = sd, density = density)
end

function random_rows()
    # without discs: of the numbers of vessels tried, the one whose distance between vessels is nearest the tumours'
    file = joinpath(LAYOUT, "no_discs.txt")
    blocks = Vector{String}[]
    for l in eachline(file)
        startswith(l, "no vessel-free discs,") && push!(blocks, String[])
        isempty(blocks) || push!(blocks[end], l)
    end
    tables = [layout_table(b, 10, 6) for b in blocks]
    pick = argmin([abs(t.means[1] - measures[1].box[3]) for t in tables])
    plain = tables[pick]
    said = match(r"^no vessel-free discs, (\d+) vessel draws", blocks[pick][1])[1]
    file2 = joinpath(LAYOUT, "layouts_julia.txt")
    L = readlines(file2)
    from = findfirst(l -> startswith(l, "Part 1."), L)
    from === nothing && error("layouts_julia.txt has no Part 1")
    gaps = layout_table(L[from:end], 8, 5)
    span(t, f) = [f(e[k] for e in t.each) for k in 1:3]
    (rows = [Row(["without gaps"], AQUA, plain.means, span(plain, minimum), span(plain, maximum), plain.each,
                 string(relpath(file, ROOT), ", the table for ", said, " vessel draws")),
             Row(["with vessel-free gaps", "the glioblastoma-like layouts"], ORANGE, gaps.means, span(gaps, minimum), span(gaps, maximum), gaps.each,
                 relpath(file2, ROOT))],
     spread = gaps.sd, density = (plain.density, gaps.density))        # vessels per mm2 of scored tissue: without gaps, with gaps
end

const array_part = array_rows()
const random_part = random_rows()
inside(v, m::Measure) = m.box[1] <= v <= m.box[5]         # between the ends of the whiskers: "inside the range drawn"
within(r::Row) = count(inside(r.value[k], measures[k]) for k in 1:3)
const every_gap_layout_inside = all(inside(e[k], measures[k]) for e in random_part.rows[2].each, k in 1:3)

println()
println("three distances: the 11 tumours, the regular arrays, the random layouts")
for m in measures
    println("  ", rpad(m.key, 7), "tumours: lowest ", m.box[1], ", box ", m.box[2], " to ", m.box[4], ", line ", m.box[3], ", highest ", m.box[5],
            "; regular arrays with these values have vessels ", join(m.spacing, ", "), " um apart")
end
println("  (", relpath(joinpath(TISSUE, "read_figure5.txt"), ROOT), ", ", relpath(joinpath(TISSUE, "figure5_match.txt"), ROOT), ")")
for r in vcat(array_part, random_part.rows)
    println("  ", rpad(replace(join(r.label, ": "), "µm" => "um"), 54), join((string(r.value[k], isempty(r.each) ? "" : string(" (", r.low[k], "-", r.high[k], ")")) for k in 1:3), ", "),
            "; inside the range drawn for the tumours in ", within(r), " of 3")
    println("  ", " "^54, "(", r.source, ")")
end
println("  every one of the 12 layouts with gaps lies inside the range drawn in all three measures: ", every_gap_layout_inside ? "yes" : "no")
println("  the spread of the distance between vessels: ", tumour_spread, " um at the line of the tumours' box, ", random_part.spread, " um in the layouts with gaps")

function distances_figure(path)
    W = 1752.0
    pw, gap, left, pad, pitch = 390.0, 40.0, 316.0, 14.0, 38.0
    under = wrap(string("Three measures of how far tissue lies from its nearest vessel, from sections of 11 glioblastomas (Mayer et al. 2012), in the regular arrays of the model and in random layouts. ",
                        "By their distance between vessels the tumours are like regular arrays ", measures[1].spacing[1], " to ", measures[1].spacing[5],
                        " µm apart, by their tissue beyond 120 µm like arrays ", measures[3].spacing[1], " to ", measures[3].spacing[5],
                        " µm apart: no regular array is both. The layouts with gaps were built to have all three distances."), 16, W - 48)
    top = 46.0 + 22 * length(under) + 84
    y(s) = top + 40 + pitch * s                             # the lines of the plot, from the top: 0 the tumours, 2 to 6 the arrays, 8 and 9 the layouts
    bottom = y(9) + 30
    slots = vcat([(k + 1, r) for (k, r) in enumerate(array_part)], [(k + 7, r) for (k, r) in enumerate(random_part.rows)])

    notes = String["Tumours: the box plot of figure 5 of Mayer et al. 2012, measured on whole sections with gross necrosis left out and read here off the published figure: the box, its line, and whiskers to the lowest and the highest value drawn (the range drawn). The bands carry the box and the whiskers down the plot.",
                   "Distance between vessels: the diameter of the circle with the area of the tissue nearest to one vessel, as in that paper.",
                   "Regular arrays: the hexagonal arrays of the runs, vessels of radius 10 µm.",
                   "Random layouts: squares of tissue 2 mm on a side, vessels of radius 10 µm with centres at least 40 µm apart; the dot is the mean of 12 layouts and the line runs from the lowest to the highest of them.",
                   string("Without gaps: ", p1(random_part.density[1]), " vessels per mm² on average, of the numbers of vessels tried the one that brings the distance between vessels nearest the tumours'."),
                   string("With gaps: ", p1(random_part.density[2]), " vessels per mm² on average and five vessel-free discs of radius 260 µm in each layout; the number and the size of the discs were chosen so that the three distances come out.")]
    every_gap_layout_inside && push!(notes, "Each of the 12 lies inside the range drawn in all three.")
    push!(notes, string("Not matched: the spread of the distance between vessels inside a tumour (its standard deviation), ", tumour_spread, " µm at the line of the box in the same figure and ", random_part.spread, " µm in the layouts with gaps."))
    push!(notes, "A section shows only the vessels that cross it, so tissue can look farther from a vessel than it is.")
    foot = wrap(join(notes, " "), 13, W - 48)
    H = bottom + 62 + 18 * length(foot) + 10

    io = IOBuffer()
    println(io, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>")
    println(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"", p1(W), "\" height=\"", p1(H), "\" viewBox=\"0 0 ", p1(W), " ", p1(H),
            "\" font-family=\"Arial, Helvetica, sans-serif\">")
    println(io, "<rect width=\"", p1(W), "\" height=\"", p1(H), "\" fill=\"#ffffff\"/>")
    text!(io, 24, 40, "Regular arrays cannot have the three vessel distances measured in glioblastoma tissue; layouts with vessel-free gaps can"; size = 25, fill = INK, weight = "bold")
    for (k, line) in enumerate(under)
        text!(io, 24, 46 + 22 * k, line; size = 16)
    end

    # at the left: what each line of the plot is
    text!(io, 24, y(0) - 2, "Glioblastoma tissue"; fill = INK, weight = "bold")
    text!(io, 24, y(0) + 15, "sections of 11 tumours"; size = 13)
    text!(io, 24, y(1) + 5.5, "Regular arrays"; fill = INK, weight = "bold")
    text!(io, 24, y(7) + 5.5, "Random layouts"; fill = INK, weight = "bold")
    text!(io, 24 + width("Random layouts", 16; bold = true) + 10, y(7) + 5.5, "mean and range of 12"; size = 13)
    for (s, r) in slots
        if length(r.label) == 1
            text!(io, 40, y(s) + 5.5, r.label[1]; fill = INK)
        else
            text!(io, 40, y(s) - 2, r.label[1]; fill = INK)
            text!(io, 40, y(s) + 15, r.label[2]; size = 13)
        end
    end
    # at the right: in how many of the three measures a row lies inside the range drawn for the tumours
    text!(io, W - 24, y(0) - 2, "inside the range drawn"; size = 13, anchor = "end")
    text!(io, W - 24, y(0) + 14, "for the tumours, in"; size = 13, anchor = "end")
    for (s, r) in slots
        text!(io, W - 24, y(s) + 6, string(within(r), " of 3"); size = 17, fill = INK, weight = "bold", anchor = "end")
    end

    for (k, m) in enumerate(measures)
        ox = left + (k - 1) * (pw + gap)
        sx(v) = ox + pad + v / m.top * (pw - 2 * pad)
        text!(io, ox, top - 30, m.heading; size = 17, fill = INK, weight = "bold")
        text!(io, ox, top - 10, m.under; size = 14)
        # the tumours, carried down the plot: from whisker to whisker, and the box
        println(io, "<rect x=\"", p2(sx(m.box[1])), "\" y=\"", p2(top), "\" width=\"", p2(sx(m.box[5]) - sx(m.box[1])), "\" height=\"", p2(bottom - top),
                "\" fill=\"", INK, "\" fill-opacity=\"0.04\"/>")
        println(io, "<rect x=\"", p2(sx(m.box[2])), "\" y=\"", p2(top), "\" width=\"", p2(sx(m.box[4]) - sx(m.box[2])), "\" height=\"", p2(bottom - top),
                "\" fill=\"", INK, "\" fill-opacity=\"0.07\"/>")
        for (s, _) in slots                                 # a hairline for every row of dots
            println(io, "<line x1=\"", p2(ox), "\" y1=\"", p2(y(s)), "\" x2=\"", p2(ox + pw), "\" y2=\"", p2(y(s)), "\" stroke=\"", GRID, "\" stroke-width=\"1\"/>")
        end
        println(io, "<line x1=\"", p2(ox), "\" y1=\"", p2(bottom), "\" x2=\"", p2(ox + pw), "\" y2=\"", p2(bottom), "\" stroke=\"", AXIS, "\" stroke-width=\"1\"/>")
        for t in 0:m.step:floor(Int, m.top)
            println(io, "<line x1=\"", p2(sx(t)), "\" y1=\"", p2(bottom), "\" x2=\"", p2(sx(t)), "\" y2=\"", p2(bottom + 6), "\" stroke=\"", AXIS, "\" stroke-width=\"1\"/>")
            text!(io, sx(t), bottom + 25, string(t); anchor = "middle")
        end
        println(io, "<line x1=\"", p2(sx(m.box[3])), "\" y1=\"", p2(y(0) + 13), "\" x2=\"", p2(sx(m.box[3])), "\" y2=\"", p2(bottom), "\" stroke=\"", INK2,
                "\" stroke-width=\"1.5\" stroke-dasharray=\"6 4\"/>")
        # the box plot itself, in the first line
        println(io, "<line x1=\"", p2(sx(m.box[1])), "\" y1=\"", p2(y(0)), "\" x2=\"", p2(sx(m.box[5])), "\" y2=\"", p2(y(0)), "\" stroke=\"", INK2, "\" stroke-width=\"1.5\"/>")
        for v in (m.box[1], m.box[5])
            println(io, "<line x1=\"", p2(sx(v)), "\" y1=\"", p2(y(0) - 6), "\" x2=\"", p2(sx(v)), "\" y2=\"", p2(y(0) + 6), "\" stroke=\"", INK2, "\" stroke-width=\"1.5\"/>")
        end
        println(io, "<rect x=\"", p2(sx(m.box[2])), "\" y=\"", p2(y(0) - 10), "\" width=\"", p2(sx(m.box[4]) - sx(m.box[2])), "\" height=\"20\" fill=\"", BOXGREY, "\"/>")
        println(io, "<line x1=\"", p2(sx(m.box[3])), "\" y1=\"", p2(y(0) - 13), "\" x2=\"", p2(sx(m.box[3])), "\" y2=\"", p2(y(0) + 13), "\" stroke=\"", INK, "\" stroke-width=\"2.5\"/>")
        text!(io, sx(m.box[3]), y(0) - 20, string(p1(m.box[3]), m.unit); size = 15, fill = INK, weight = "bold", anchor = "middle")
        # the rows: a dot for an array; for 12 layouts a line from the lowest to the highest and a dot at the mean, with its number
        for (s, r) in slots
            if !isempty(r.each)
                println(io, "<line x1=\"", p2(sx(r.low[k])), "\" y1=\"", p2(y(s)), "\" x2=\"", p2(sx(r.high[k])), "\" y2=\"", p2(y(s)), "\" stroke=\"", r.colour,
                        "\" stroke-width=\"3\" stroke-linecap=\"round\"/>")
            end
            println(io, "<circle cx=\"", p2(sx(r.value[k])), "\" cy=\"", p2(y(s)), "\" r=\"6\" fill=\"", r.colour, "\" stroke=\"#ffffff\" stroke-width=\"2\"/>")
            isempty(r.each) || text!(io, max(sx(r.high[k]) + 5, sx(r.value[k]) + 9) + 5, y(s) + 5.5, string(p1(r.value[k]), m.unit); size = 15, fill = INK, weight = "bold")
        end
    end
    for (k, line) in enumerate(foot)
        text!(io, 24, bottom + 62 + 18 * k, line; size = 13)
    end
    println(io, "</svg>")
    write(path, take!(io))
    println("wrote ", relpath(path, ROOT))
end

forecast || distances_figure(joinpath(FIG, "poster_distances.svg"))

# ================================================================ the third figure: a lookup table
# What a digital twin would look up for one pixel of a perfusion scan: the blood volume of the
# tissue before any clot picks the column, the share of its vessels the rule clots picks the row,
# and the cell is the share of the tissue that is necrotic in the saved runs. Nothing is computed.
# (A scan shows only the vessels that carry blood, so it shows less where vessels have clotted;
# the figure says so in its notes.) The columns are the five regular arrays of the first figure
# and the layouts with vessel-free gaps, the rows are the TF lengths the arrays were run at, and
# every cell is a mean those runs printed. The blood volume of a column is plain geometry: the
# area of the vessels as a share of the slice, for vessels that run straight through it. Read from:
#   expected/step3_array_*.txt                              the cells of the regular arrays, and the rows
#   refs/layout_working/runs/step3_layout_cases*.csv         the cells of the layouts
#   refs/layout_working/layouts_julia.txt                    how many vessels per mm2 the layouts have
#   refs/tissue_side_by_side_working/array_geometry.txt      a second way to the blood volume of an array
# Writes figures/poster_lookup.svg. One hue from light to dark for the necrotic share, and the
# number is written in every cell, so no value has to be read from a colour. No patient scan has
# been put through the table, and the figure says so. Not written with "forecast".
const RAMP = ("#cce3fd", "#b6d5f8", "#9dc8f7", "#84b9f3", "#6aabf1", "#519ced", "#338ced", "#257de0", "#2370cd", "#1b64be", "#1757ac", "#0f4a96", "#0e3d7e")
channels(hex) = [parse(Int, hex[k:k+1]; base = 16) for k in (2, 4, 6)]

"The colour for a necrotic share of 0 to 100%: along the ramp, from its lightest step to its darkest."
function shade(v)
    t = clamp(v, 0.0, 100.0) / 100 * (length(RAMP) - 1)
    k = min(floor(Int, t), length(RAMP) - 2)
    a, b = channels(RAMP[k + 1]), channels(RAMP[k + 2])
    string("#", join(string(round(Int, a[i] + (b[i] - a[i]) * (t - k)); base = 16, pad = 2) for i in 1:3))
end

"How light a colour is for the measure of contrast below (APCA 0.0.98G)."
function lightness(hex)
    c = [(x / 255)^2.4 for x in channels(hex)]
    y = 0.2126729 * c[1] + 0.7151522 * c[2] + 0.072175 * c[3]
    y >= 0.022 ? y : y + (0.022 - y)^1.414
end

"The contrast of a text on a background by APCA 0.0.98G (Lc); negative for light text on a dark background."
function text_contrast(text, background)
    t, b = lightness(text), lightness(background)
    abs(b - t) < 0.0005 && return 0.0
    c = 1.14 * (b > t ? b^0.56 - t^0.57 : b^0.65 - t^0.62)
    abs(c) < 0.1 ? 0.0 : (c - sign(c) * 0.027) * 100
end
"Dark or white numbers, whichever stands out more against the colour of the cell."
number_on(cell) = abs(text_contrast(INK, cell)) >= abs(text_contrast("#ffffff", cell)) ? INK : "#ffffff"

struct Column
    head::String               # the blood volume, as written over the column
    sub::String                # under it
    volume::Float64            # blood volume, % of the slice
    necrotic::Vector{Float64}  # by row: tissue necrotic, % (means, to the decimal the cell shows)
    clotted::Vector{Float64}   # by row: vessels clotted in the runs, % (means)
    spacing::Float64           # how far apart the vessels of a regular array are, um; 0 for the layouts
    source::String
end

"From a saved report of scripts/rule_in_array.jl: the radius of the vessels, how far apart they are, the TF lengths and the share of vessels expected below the threshold of each."
function array_frame(file)
    L = readlines(joinpath(EXPECTED, file))
    m = match(r"vessels of radius ([\d.]+) um, ([\d.]+) um apart", L[2])
    m === nothing && error(file, ": the second line does not give the radius and the spacing")
    first_row = findfirst(l -> startswith(l, "for each TF length"), L) + 3
    last_row = findfirst(l -> startswith(l, "distinct sets"), L) - 1
    tf = Int[0]; share = Float64[0.0]                       # the first row: no clotting
    for l in L[first_row:last_row]
        r = match(r"^\s+(\d+)\s+[\d.]+\s+([\d.]+)\s+[\d.]+ \(", l)
        r === nothing && error(file, ": a row of the table could not be read: ", l)
        push!(tf, parse(Int, r[1])); push!(share, parse(Float64, r[2]))
    end
    (radius = parse(Float64, m[1]), spacing = parse(Float64, m[2]), tf = tf, share = share)
end

"Blood volume of a regular array, % of the slice: the area of one vessel over the area that one vessel has to itself."
blood_volume(radius, spacing) = 100 * pi * radius^2 / (sqrt(3) / 2 * spacing^2)
volume_words(v) = string(v < 1 ? round(v, digits = 2) : round(v, digits = 1), "%")

"The columns of one table, by blood volume from low to high with the layouts last, and its rows."
function lookup_table(s, files)
    frames = [array_frame(f) for f in files]
    all(f -> f.tf == frames[1].tf && f.share == frames[1].share, frames) || error("the reports do not all have the same TF lengths and expected shares")
    all(f -> f.radius == frames[1].radius, frames) || error("the reports do not all have vessels of the same radius")
    cols = Column[]
    for (k, (c, f)) in enumerate(zip(s.curves, frames))
        c.tf == f.tf || error(files[k], ": the TF lengths were read in two ways and do not agree")
        v = blood_volume(f.radius, f.spacing)
        # a second way to the same number: the distance between vessels in the table of the arrays, which
        # is the diameter of the circle with the area of the tissue one vessel has to itself
        icd = array_part[k].value[1]
        abs(v - 100 * (2 * f.radius)^2 / (icd^2 + (2 * f.radius)^2)) < 0.01 || error(files[k], ": the blood volume does not agree with array_geometry.txt")
        push!(cols, Column(volume_words(v), string(round(Int, f.spacing), " µm"), v, round.(c.y, digits = 1), c.x, f.spacing, c.source))
    end
    sort!(cols; by = c -> c.volume)
    if s.layouts !== nothing
        l = s.layouts
        text = read(joinpath(LAYOUT, "layouts_julia.txt"), String)
        m = match(r"vessels of radius ([\d.]+) um", text)
        m === nothing && error("layouts_julia.txt does not give the radius of the vessels")
        parse(Float64, m[1]) == frames[1].radius || error("the vessels of the layouts do not have the radius of the vessels of the arrays")
        v = random_part.density[2] * pi * parse(Float64, m[1])^2 / 1e4        # vessels per mm2 times the area of one, in %
        pick = [findfirst(==(t), l.tf) for t in frames[1].tf]
        any(isnothing, pick) && error("the layouts were not run at every TF length of the arrays")
        push!(cols, Column(volume_words(v), string("mean of ", l.draws), v, round.(l.y[pick], digits = 1), l.x[pick], 0.0, l.source))
    end
    (cols = cols, tf = frames[1].tf, share = frames[1].share, radius = frames[1].radius)
end

const LOOKUP_EXAMPLE = (tf = 200, spacing = 180.0)          # the cell that the sentence under the title reads out

function lookup_figure(path)
    tables = [lookup_table(s, f) for (s, f) in zip(sets, (default_files, rat_files))]
    tf, share = tables[1].tf, tables[1].share
    all(t -> t.tf == tf && t.share == share, tables) || error("the two sets of runs do not have the same rows")
    all(t -> t.radius == tables[1].radius, tables) || error("the two sets of runs do not have vessels of the same radius")
    wide = round(Int, 2 * tables[1].radius)                  # how wide a vessel is, um
    nrow = length(tf)
    arrays(t) = [c for c in t.cols if c.spacing > 0]
    gaps(t) = [c for c in t.cols if c.spacing == 0]
    # the title is held to the numbers: in the regular arrays necrosis never rises with blood volume, and
    # with half the vessels clotted the array with the least blood has far more of it than the one with the most
    half = findfirst(==(350), tf)
    for t in tables
        for r in 1:nrow
            issorted([c.necrotic[r] for c in arrays(t)]; rev = true) || error("necrosis rises with blood volume at a TF length of ", tf[r], " um: the title no longer holds")
        end
        arrays(t)[1].necrotic[half] - arrays(t)[end].necrotic[half] >= 30 || error("with half the vessels clotted the arrays differ by less than 30 points: the title no longer holds")
    end
    # how far the shares drawn in the runs lie from the share each row is named by
    apart = maximum(abs(c.clotted[r] - share[r]) for t in tables for c in t.cols for r in 1:nrow)
    ex_row = findfirst(==(LOOKUP_EXAMPLE.tf), tf)
    ex(t) = arrays(t)[findfirst(c -> c.spacing == LOOKUP_EXAMPLE.spacing, arrays(t))]
    counted = findall(s -> CLOT_LOW <= s <= CLOT_HIGH, share)  # the rows inside the range counted in glioblastoma
    counted == collect(first(counted):last(counted)) || error("the rows inside the counted range are not next to each other")

    println()
    println("the lookup table: tissue necrotic (%) by blood volume and by the share of vessels clotted")
    println("  rows, vessels clotted (%): ", join((string(round(Int, s), " (TF ", t, " um)") for (s, t) in zip(share, tf)), ", "))
    println("  the shares drawn in the runs lie within ", p1(apart), " points of these; rows ", first(counted), " to ", last(counted), " are inside the range counted in glioblastoma")
    for (s, t) in zip(sets, tables)
        println("  ", s.title)
        for c in t.cols
            println("    ", rpad(string(c.head, " blood volume, ", c.spacing > 0 ? string(round(Int, c.spacing), " um apart") : "layouts with gaps"), 42), join(c.necrotic, ", "))
            println("    ", " "^42, "(", c.source, ")")
        end
    end

    W = 1752.0
    cw, ch, sp = 96.0, 38.0, 2.0                            # a cell, and the gap between cells
    lw, between = 110.0, 26.0                               # the column of the layouts, and its distance from the arrays
    xb = 168.0                                              # the bracket for the counted range
    origins = (322.0, 1054.0)                               # the left edge of the cells of each table
    labels = (214.0, 1042.0)                                # the right edge of the share that names a row
    heads = (182.0, 1000.0)                                 # where the heading of each table starts
    e1, e2 = ex(tables[1]), ex(tables[2])
    under = wrap(string("For one pixel of a perfusion scan: its blood volume before any clot picks the column, the share of its vessels the rule clots picks the row, and the cell is the ",
                        "share of its tissue the model predicts to be necrotic. Example (outlined): ", e1.head, " blood volume with ", round(Int, share[ex_row]), "% of vessels clotted gives ", e1.necrotic[ex_row],
                        "% necrotic with the default oxygen values and ", e2.necrotic[ex_row], "% with the rat-tumour values. Every number is from a saved run; no patient scan has been put through the table."),
                 16, W - 48)
    top = 46.0 + 22 * length(under) + 132
    y(r) = top + (r - 1) * (ch + sp)
    bottom = y(nrow) + ch

    d = unique(draws_words(s.curves) for s in sets)
    notes = String[string("Each cell: the share of the scored tissue below 0.7 mmHg of oxygen, a mean over random draws of wall shear rate (log-normal, mean 77 1/s, coefficient of variation 0.7)",
                          length(d) == 1 ? string(": ", d[1], ".") : string(". ", join((string(uppercasefirst(s.short), ": ", draws_words(s.curves), ".") for s in sets), " "))),
                   string("Blood volume: the area of the vessels as a share of the slice, for vessels ", wide, " µm wide that run straight through it. With wider vessels the same blood volume means fewer vessels, farther apart."),
                   "Perfusion MRI maps blood volume pixel by pixel, often relative to normal brain; the table needs it as an absolute share. A scan shows only the vessels that carry blood, so where vessels have clotted it shows less than the blood volume of the column.",
                   string("Rows: the share of vessels whose wall shear rate lies below the threshold of the rule for the TF-exposing length named; the shares drawn in the runs lie within ", p1(apart), " points of it."),
                   "Bracket: vessels with a thrombus, counted outside necrotic areas in the 66 of 96 resected glioblastomas that had any (Prayson et al. 2009)."]
    any(t -> !isempty(gaps(t)), tables) &&
        push!(notes, string("Glioblastoma-like layouts: means over ", sets[1].layouts.draws, " random layouts with the vessel distances measured in glioblastoma sections (Mayer et al. 2012), ",
                            p1(random_part.density[2]), " vessels per mm²."))
    push!(notes, "Not in the table: what a clot does to the flow in other vessels, platelets, and vessels of other widths.")
    push!(notes, "Rat-tumour oxygen values: Dewhirst et al. 1992, 1994.")
    foot = wrap(join(notes, " "), 13, W - 48)
    H = bottom + 84 + 18 * length(foot) + 10

    io = IOBuffer()
    println(io, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>")
    println(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"", p1(W), "\" height=\"", p1(H), "\" viewBox=\"0 0 ", p1(W), " ", p1(H),
            "\" font-family=\"Arial, Helvetica, sans-serif\">")
    println(io, "<rect width=\"", p1(W), "\" height=\"", p1(H), "\" fill=\"#ffffff\"/>")
    text!(io, 24, 40, "A lookup table for a digital twin: the same clots kill far more tissue where blood volume is low"; size = 25, fill = INK, weight = "bold")
    for (k, line) in enumerate(under)
        text!(io, 24, 46 + 22 * k, line; size = 16)
    end

    # at the far left: which rows lie inside the range of clotted vessels counted in glioblastoma
    ya, yb = y(first(counted)) + 2, y(last(counted)) + ch - 2
    println(io, "<line x1=\"", p1(xb), "\" y1=\"", p1(ya), "\" x2=\"", p1(xb), "\" y2=\"", p1(yb), "\" stroke=\"", INK2, "\" stroke-width=\"1.5\"/>")
    for yy in (ya, yb)
        println(io, "<line x1=\"", p1(xb), "\" y1=\"", p1(yy), "\" x2=\"", p1(xb + 6), "\" y2=\"", p1(yy), "\" stroke=\"", INK2, "\" stroke-width=\"1.5\"/>")
    end
    said = ["Clotted vessels", "counted in", "glioblastoma:", string(CLOT_LOW, " to ", CLOT_HIGH, "%,"), string("mean ", CLOT_MEAN, "%")]
    for (k, words) in enumerate(said)
        text!(io, xb - 10, (ya + yb) / 2 + 4.5 + 17 * (k - (length(said) + 1) / 2), words; size = 13, anchor = "end", fill = k > 3 ? INK : INK2)
    end

    for (k, (s, t)) in enumerate(zip(sets, tables))
        x0 = origins[k]
        text!(io, heads[k], top - 92, s.title; size = 17, fill = INK, weight = "bold")
        text!(io, x0, top - 58, "Blood volume of the tissue before any clot"; size = 15, fill = INK, weight = "bold")
        text!(io, x0, top - 41, "regular arrays of vessels; under each, how far apart they are"; size = 13)
        if k == 1
            text!(io, heads[k], top - 21, "Vessels clotted"; size = 15, fill = INK, weight = "bold")
            text!(io, heads[k], top - 6, "by the rule"; size = 13)
        else
            text!(io, labels[k], top - 21, "vessels"; size = 13, anchor = "end")
            text!(io, labels[k], top - 6, "clotted"; size = 13, anchor = "end")
        end
        for r in 1:nrow
            text!(io, labels[k], y(r) + ch / 2 + 5.5, string(round(Int, share[r]), "%"); fill = INK, weight = "bold", anchor = "end")
            k == 1 && text!(io, labels[k] + 10, y(r) + ch / 2 + 4.5, tf[r] == 0 ? "no clotting" : string("TF ", tf[r], " µm"); size = 13)
        end
        for (j, c) in enumerate(t.cols)
            layout = c.spacing == 0
            x = layout ? x0 + length(arrays(t)) * (cw + sp) + between : x0 + (j - 1) * (cw + sp)
            w = layout ? lw : cw
            if layout
                text!(io, x + w / 2, top - 58, "Glioblastoma-like"; size = 15, fill = INK, weight = "bold", anchor = "middle")
                text!(io, x + w / 2, top - 41, "layouts with gaps"; size = 13, anchor = "middle")
            end
            text!(io, x + w / 2, top - 21, c.head; fill = INK, weight = "bold", anchor = "middle")
            text!(io, x + w / 2, top - 6, c.sub; size = 13, anchor = "middle")
            for r in 1:nrow
                colour = shade(c.necrotic[r])
                println(io, "<rect x=\"", p1(x), "\" y=\"", p1(y(r)), "\" width=\"", p1(w), "\" height=\"", p1(ch), "\" rx=\"3\" fill=\"", colour, "\"/>")
                text!(io, x + w / 2, y(r) + ch / 2 + 5.5, string(c.necrotic[r]); fill = number_on(colour), anchor = "middle")
                if r == ex_row && c.spacing == LOOKUP_EXAMPLE.spacing
                    println(io, "<rect x=\"", p1(x + 1), "\" y=\"", p1(y(r) + 1), "\" width=\"", p1(w - 2), "\" height=\"", p1(ch - 2), "\" rx=\"3\" fill=\"none\" stroke=\"", INK,
                            "\" stroke-width=\"2\"/>")
                end
            end
        end
    end

    # under the first table: what the colour of a cell stands for, and what the outline marks
    lx, ly, ll = origins[1] + 170, bottom + 24, 300.0
    text!(io, origins[1], ly + 12, "Tissue necrotic (%)"; size = 15, fill = INK, weight = "bold")
    for i in 0:59
        println(io, "<rect x=\"", p2(lx + ll * i / 60), "\" y=\"", p1(ly), "\" width=\"", p2(ll / 60 + (i < 59 ? 0.5 : 0.0)), "\" height=\"14\" fill=\"", shade(100 * (i + 0.5) / 60), "\"/>")
    end
    for v in 0:25:100
        text!(io, lx + ll * v / 100, ly + 31, string(v); size = 13, anchor = "middle")
    end
    println(io, "<rect x=\"", p1(lx + ll + 46), "\" y=\"", p1(ly - 1), "\" width=\"16\" height=\"16\" rx=\"3\" fill=\"none\" stroke=\"", INK, "\" stroke-width=\"2\"/>")
    text!(io, lx + ll + 70, ly + 12, "the example in the text above"; size = 13)

    for (k, line) in enumerate(foot)
        text!(io, 24, bottom + 84 + 18 * k, line; size = 13)
    end
    println(io, "</svg>")
    write(path, take!(io))
    println("wrote ", relpath(path, ROOT))
end

forecast || lookup_figure(joinpath(FIG, "poster_lookup.svg"))
