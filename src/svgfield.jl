# A map of a quantity on a rectangular grid, written directly as SVG (no plotting package).
# One hue, light to dark, for the magnitude; an optional flat grey region; threshold lines;
# and markers for vessels. Used for the oxygen maps of Step 3.

# one-hue ramp, light (low) to dark (high)
const FIELD_RAMP = ["#cde2fb", "#b7d3f6", "#9ec5f4", "#86b6ef", "#6da7ec", "#5598e7", "#3987e5",
                    "#2a78d6", "#256abf", "#1c5cab", "#184f95", "#104281", "#0d366b"]

_fesc(s) = replace(string(s), "&" => "&amp;", "<" => "&lt;", ">" => "&gt;")
_fnum(v) = string(round(v, digits = 1))

"""
    svg_field(path, x, y, Z; zmax, title = "", xlabel = "", ylabel = "", zlabel = "",
              grey = nothing, grey_label = "", contours = (), open_vessels = (),
              closed_vessels = (), open_segments = (), closed_segments = (),
              width = 580, height = 440)

Write the map of `Z[i, j]` at cell centres `x[i]`, `y[j]` (uniform spacing, any length unit) to
`path`. Values run from 0 (lightest) to `zmax` (darkest) in 13 steps; NaN cells are left blank.
`grey` is a Bool matrix of cells drawn flat grey instead (labelled `grey_label` in the key).
`contours` is a list of `(level, label, dash)`: a line is drawn where Z crosses `level`.
`open_vessels` and `closed_vessels` are lists of `(x, y, radius)` in the units of `x` and `y`:
vessels that cross the map. `open_segments` and `closed_segments` are lists of
`(x1, y1, x2, y2, width)`: vessels that lie in the map (step 7).
"""
function svg_field(path::AbstractString, x::AbstractVector, y::AbstractVector, Z::AbstractMatrix;
                   zmax::Real, title::AbstractString = "", xlabel::AbstractString = "",
                   ylabel::AbstractString = "", zlabel::AbstractString = "",
                   grey::Union{AbstractMatrix{Bool},Nothing} = nothing, grey_label::AbstractString = "",
                   contours = (), open_vessels = (), closed_vessels = (),
                   open_segments = (), closed_segments = (),
                   width::Integer = 580, height::Integer = 440)
    nx, ny = length(x), length(y)
    size(Z) == (nx, ny) || throw(ArgumentError("svg_field: Z must be length(x) by length(y)"))
    (nx >= 2 && ny >= 2) || throw(ArgumentError("svg_field: the grid needs at least 2 cells each way"))
    zmax > 0 || throw(ArgumentError("svg_field: zmax must be positive"))
    dx = x[2] - x[1]
    dy = y[2] - y[1]
    xa, xb = x[1] - dx / 2, x[end] + dx / 2          # edges of the map in data units
    ya, yb = y[1] - dy / 2, y[end] + dy / 2
    ml, mt, mb, mr = 62, 46, 54, 168                 # margins; the key sits in the right margin
    side = min(width - ml - mr, height - mt - mb)    # square plot area when the map is square
    sc = min(side / (xb - xa), side / (yb - ya))
    pw, ph = (xb - xa) * sc, (yb - ya) * sc
    X(v) = ml + (v - xa) * sc
    Y(v) = mt + ph - (v - ya) * sc                   # y upward
    nb = length(FIELD_RAMP)
    band(z) = clamp(floor(Int, z / zmax * nb) + 1, 1, nb)
    GREY = "#a3a29c"
    INK = "#0b0b0b"
    key(i, j) = (grey !== nothing && grey[i, j]) ? 0 : (isnan(Z[i, j]) ? -1 : band(Z[i, j]))

    open(path, "w") do io
        println(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"$width\" height=\"$height\" viewBox=\"0 0 $width $height\" font-family=\"Helvetica, Arial, sans-serif\" font-size=\"14\">")
        println(io, "<rect width=\"$width\" height=\"$height\" fill=\"white\"/>")
        # the field, row by row, merging neighbours of the same colour into one rectangle
        println(io, "<g shape-rendering=\"crispEdges\">")
        for j in 1:ny
            i = 1
            while i <= nx
                k = key(i, j)
                i2 = i
                while i2 < nx && key(i2 + 1, j) == k
                    i2 += 1
                end
                if k >= 0
                    fill = k == 0 ? GREY : FIELD_RAMP[k]
                    x0 = X(x[i] - dx / 2); x1 = X(x[i2] + dx / 2)
                    y1 = Y(y[j] - dy / 2); y0 = Y(y[j] + dy / 2)
                    println(io, "<rect x=\"", _fnum(x0), "\" y=\"", _fnum(y0), "\" width=\"", _fnum(x1 - x0 + 0.3),
                            "\" height=\"", _fnum(y1 - y0 + 0.3), "\" fill=\"", fill, "\"/>")
                end
                i = i2 + 1
            end
        end
        println(io, "</g>")
        # threshold lines: the cell edges where Z crosses the level
        for c in contours
            level, dash = c[1], length(c) >= 3 ? c[3] : ""
            below(i, j) = !isnan(Z[i, j]) && Z[i, j] < level
            d = IOBuffer()
            for j in 1:ny, i in 1:nx - 1                     # vertical edges
                (isnan(Z[i, j]) || isnan(Z[i + 1, j])) && continue
                if below(i, j) != below(i + 1, j)
                    xe = X(x[i] + dx / 2)
                    print(d, "M", _fnum(xe), " ", _fnum(Y(y[j] - dy / 2)), "L", _fnum(xe), " ", _fnum(Y(y[j] + dy / 2)))
                end
            end
            for j in 1:ny - 1, i in 1:nx                     # horizontal edges
                (isnan(Z[i, j]) || isnan(Z[i, j + 1])) && continue
                if below(i, j) != below(i, j + 1)
                    ye = Y(y[j] + dy / 2)
                    print(d, "M", _fnum(X(x[i] - dx / 2)), " ", _fnum(ye), "L", _fnum(X(x[i] + dx / 2)), " ", _fnum(ye))
                end
            end
            ds = isempty(dash) ? "" : " stroke-dasharray=\"$dash\""
            println(io, "<path d=\"", String(take!(d)), "\" fill=\"none\" stroke=\"", INK, "\" stroke-width=\"1.2\" stroke-linecap=\"square\"", ds, "/>")
        end
        # vessels that lie in the map: clotted ones first, so that open ones stay whole where they meet
        for v in closed_segments
            w = max(v[5] * sc, 2.6)
            println(io, "<line x1=\"", _fnum(X(v[1])), "\" y1=\"", _fnum(Y(v[2])), "\" x2=\"", _fnum(X(v[3])), "\" y2=\"", _fnum(Y(v[4])), "\" stroke=\"", INK, "\" stroke-width=\"", _fnum(w), "\" stroke-linecap=\"round\"/>")
        end
        for v in open_segments
            w = max(v[5] * sc, 2.6)
            println(io, "<line x1=\"", _fnum(X(v[1])), "\" y1=\"", _fnum(Y(v[2])), "\" x2=\"", _fnum(X(v[3])), "\" y2=\"", _fnum(Y(v[4])), "\" stroke=\"#eb6834\" stroke-width=\"", _fnum(w), "\" stroke-linecap=\"round\"/>")
        end
        # vessels
        for v in open_vessels
            r = max(v[3] * sc, 4.0)
            println(io, "<circle cx=\"", _fnum(X(v[1])), "\" cy=\"", _fnum(Y(v[2])), "\" r=\"", _fnum(r), "\" fill=\"#eb6834\" stroke=\"white\" stroke-width=\"2\"/>")
        end
        for v in closed_vessels
            r = max(v[3] * sc, 4.0)
            cx, cy = X(v[1]), Y(v[2])
            println(io, "<circle cx=\"", _fnum(cx), "\" cy=\"", _fnum(cy), "\" r=\"", _fnum(r), "\" fill=\"white\" stroke=\"", INK, "\" stroke-width=\"2\"/>")
            println(io, "<path d=\"M", _fnum(cx - r), " ", _fnum(cy - r), "L", _fnum(cx + r), " ", _fnum(cy + r), "M", _fnum(cx - r), " ", _fnum(cy + r), "L", _fnum(cx + r), " ", _fnum(cy - r), "\" stroke=\"", INK, "\" stroke-width=\"2\"/>")
        end
        # frame, ticks and labels
        println(io, "<rect x=\"$ml\" y=\"$mt\" width=\"", _fnum(pw), "\" height=\"", _fnum(ph), "\" fill=\"none\" stroke=\"black\"/>")
        span = max(xb - xa, yb - ya)
        step = span <= 250 ? 50.0 : span <= 600 ? 100.0 : span <= 1500 ? 250.0 : 500.0
        for t in 0:step:(xb - xa)
            xt = X(xa + t)
            println(io, "<line x1=\"", _fnum(xt), "\" y1=\"", _fnum(mt + ph), "\" x2=\"", _fnum(xt), "\" y2=\"", _fnum(mt + ph + 6), "\" stroke=\"black\"/>")
            println(io, "<text x=\"", _fnum(xt), "\" y=\"", _fnum(mt + ph + 22), "\" text-anchor=\"middle\">", round(Int, t), "</text>")
        end
        for t in 0:step:(yb - ya)
            yt = Y(ya + t)
            println(io, "<line x1=\"", ml - 6, "\" y1=\"", _fnum(yt), "\" x2=\"", ml, "\" y2=\"", _fnum(yt), "\" stroke=\"black\"/>")
            println(io, "<text x=\"", ml - 10, "\" y=\"", _fnum(yt + 5), "\" text-anchor=\"end\">", round(Int, t), "</text>")
        end
        println(io, "<text x=\"", _fnum(ml + pw / 2), "\" y=\"", _fnum(mt + ph + 44), "\" text-anchor=\"middle\">", _fesc(xlabel), "</text>")
        println(io, "<text transform=\"translate(18,", _fnum(mt + ph / 2), ") rotate(-90)\" text-anchor=\"middle\">", _fesc(ylabel), "</text>")
        println(io, "<text x=\"", _fnum(ml + pw / 2), "\" y=\"28\" text-anchor=\"middle\" font-size=\"17\" font-weight=\"bold\">", _fesc(title), "</text>")
        # key: colour bar, then the other marks
        kx = ml + pw + 22
        bh = 150.0
        println(io, "<text x=\"", _fnum(kx), "\" y=\"", mt + 12, "\">", _fesc(zlabel), "</text>")
        by = mt + 24
        for k in 1:nb
            println(io, "<rect x=\"", _fnum(kx), "\" y=\"", _fnum(by + bh - k * bh / nb), "\" width=\"16\" height=\"", _fnum(bh / nb + 0.3), "\" fill=\"", FIELD_RAMP[k], "\"/>")
        end
        println(io, "<rect x=\"", _fnum(kx), "\" y=\"", _fnum(by), "\" width=\"16\" height=\"", _fnum(bh), "\" fill=\"none\" stroke=\"black\" stroke-width=\"0.8\"/>")
        for f in (0.0, 0.25, 0.5, 0.75, 1.0)
            yt = by + bh - f * bh
            println(io, "<line x1=\"", _fnum(kx + 16), "\" y1=\"", _fnum(yt), "\" x2=\"", _fnum(kx + 21), "\" y2=\"", _fnum(yt), "\" stroke=\"black\"/>")
            v = f * zmax
            println(io, "<text x=\"", _fnum(kx + 26), "\" y=\"", _fnum(yt + 5), "\">", v == round(v) ? string(round(Int, v)) : string(round(v, digits = 1)), "</text>")
        end
        ky = by + bh + 30
        if grey !== nothing && any(grey)
            println(io, "<rect x=\"", _fnum(kx), "\" y=\"", _fnum(ky - 12), "\" width=\"16\" height=\"14\" fill=\"", GREY, "\"/>")
            println(io, "<text x=\"", _fnum(kx + 24), "\" y=\"", _fnum(ky), "\">", _fesc(grey_label), "</text>")
            ky += 22
        end
        for c in contours
            dash = length(c) >= 3 ? c[3] : ""
            ds = isempty(dash) ? "" : " stroke-dasharray=\"$dash\""
            println(io, "<line x1=\"", _fnum(kx), "\" y1=\"", _fnum(ky - 5), "\" x2=\"", _fnum(kx + 16), "\" y2=\"", _fnum(ky - 5), "\" stroke=\"", INK, "\" stroke-width=\"1.6\"", ds, "/>")
            println(io, "<text x=\"", _fnum(kx + 24), "\" y=\"", _fnum(ky), "\">", _fesc(c[2]), "</text>")
            ky += 22
        end
        if !isempty(open_vessels)
            println(io, "<circle cx=\"", _fnum(kx + 8), "\" cy=\"", _fnum(ky - 5), "\" r=\"5\" fill=\"#eb6834\" stroke=\"white\" stroke-width=\"2\"/>")
            println(io, "<text x=\"", _fnum(kx + 24), "\" y=\"", _fnum(ky), "\">open vessel</text>")
            ky += 22
        end
        if !isempty(closed_vessels)
            println(io, "<circle cx=\"", _fnum(kx + 8), "\" cy=\"", _fnum(ky - 5), "\" r=\"5\" fill=\"white\" stroke=\"", INK, "\" stroke-width=\"2\"/>")
            println(io, "<path d=\"M", _fnum(kx + 3), " ", _fnum(ky - 10), "L", _fnum(kx + 13), " ", _fnum(ky), "M", _fnum(kx + 3), " ", _fnum(ky), "L", _fnum(kx + 13), " ", _fnum(ky - 10), "\" stroke=\"", INK, "\" stroke-width=\"2\"/>")
            println(io, "<text x=\"", _fnum(kx + 24), "\" y=\"", _fnum(ky), "\">clotted vessel</text>")
            ky += 22
        end
        if !isempty(open_segments)
            println(io, "<line x1=\"", _fnum(kx), "\" y1=\"", _fnum(ky - 5), "\" x2=\"", _fnum(kx + 16), "\" y2=\"", _fnum(ky - 5), "\" stroke=\"#eb6834\" stroke-width=\"4\" stroke-linecap=\"round\"/>")
            println(io, "<text x=\"", _fnum(kx + 24), "\" y=\"", _fnum(ky), "\">open vessel</text>")
            ky += 22
        end
        if !isempty(closed_segments)
            println(io, "<line x1=\"", _fnum(kx), "\" y1=\"", _fnum(ky - 5), "\" x2=\"", _fnum(kx + 16), "\" y2=\"", _fnum(ky - 5), "\" stroke=\"", INK, "\" stroke-width=\"4\" stroke-linecap=\"round\"/>")
            println(io, "<text x=\"", _fnum(kx + 24), "\" y=\"", _fnum(ky), "\">clotted vessel</text>")
            ky += 22
        end
        println(io, "</svg>")
    end
    path
end
