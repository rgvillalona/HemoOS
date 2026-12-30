# Figures for the CMBE poster, drawn from results that are already saved. Nothing is computed here.
#
#   julia --project=. scripts/poster_figures.jl            (the figures)
#   julia --project=. scripts/poster_figures.jl forecast   (a look ahead: the layout line from the forecast, marked as one)
#
# Reads the reports of scripts/rule_in_array.jl that are kept in expected/ and, once the two runs of
# scripts/rule_in_layout.jl have been saved in refs/layout_working/runs/, their tables of cases. Until
# then the line of the layouts is left out. "forecast" draws it from the second solver's forecast
# (refs/layout_working/forecast/), dashed and named as a forecast, to see where it will lie; those
# files are written with "_forecast" in the name and are not for the poster.
#
# Writes figures/poster_necrosis.svg (default oxygen values), poster_necrosis_rat.svg (the values
# measured in a rat carcinoma) and poster_necrosis_both.svg (the two side by side), and prints every
# number drawn with the file it was read from.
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
    run = joinpath(LAYOUT, "runs", string("step3_layout_cases", tag, ".csv"))
    isfile(run) && return layout_curve([run], ORANGE, "glioblastoma-like | layouts", false)
    forecast || return nothing
    kind = tag == "" ? "default" : "measured"
    files = [joinpath(LAYOUT, "forecast", string(kind, "_", r, ".csv")) for r in ("1_3", "4_6", "7_9", "10_12")]
    layout_curve(files, ORANGE, "layouts (a forecast, | not a run)", true)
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
