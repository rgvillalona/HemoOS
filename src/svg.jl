# A small SVG line-plot writer, so that figures need no plotting package.

function _nice_ticks(lo, hi, n = 6)
    lo == hi && return [lo]
    raw = (hi - lo) / n
    mag = 10.0^floor(log10(raw))
    step = raw / mag
    step = step < 1.5 ? 1.0 : step < 3.5 ? 2.0 : step < 7.5 ? 5.0 : 10.0
    step *= mag
    collect(ceil(lo / step) * step:step:floor(hi / step) * step)
end

"Tick positions (in log10 units) for a log axis from lo to hi: decades, plus 2x and 5x when it spans under 3 decades."
function _log_ticks(lo, hi)
    t = Float64[]
    span = hi - lo
    for k in floor(Int, lo):ceil(Int, hi)
        for m in (span < 3 ? (1.0, 2.0, 5.0) : (1.0,))
            v = k + log10(m)
            lo - 1e-9 <= v <= hi + 1e-9 && push!(t, v)
        end
    end
    t
end

_fmt(x) = abs(x) >= 1e4 || (abs(x) < 1e-2 && x != 0) ? fmt_sci(x, 1) : (x == round(x) ? fmt_int(x) : fmt_g(x))
_esc(s) = replace(string(s), "&" => "&amp;", "<" => "&lt;", ">" => "&gt;")

"""
    svg_lines(path, series; xlabel, ylabel, title, width = 820, height = 480,
              xlim, ylim, hlines, vlines, notes, xlog = false, ylog = false)

Write a line plot. `series` is a vector of named tuples with `x`, `y`, `label`, `color`, and
optionally `marker = true` (draw points), `line = false` (no connecting line) and
`dash = "6,4"`. `hlines` / `vlines` are vectors of `(value, label)` reference lines. `notes` is
a vector of `(x, y, text)`, `(x, y, text, anchor)` or `(x, y, text, anchor, colour)`: text written
at that point of the plot (anchor "start", "middle" or "end"; colour "#333" unless given), for
naming a curve next to it. With
`xlog` / `ylog` an axis is logarithmic (non-positive values are dropped). `legend` places the
key: `:topleft` (default), `:topright`, `:bottomleft`, `:bottomright` or `:none`.
"""
function svg_lines(path::AbstractString, series; xlabel = "", ylabel = "", title = "",
                   width = 820, height = 480, xlim = nothing, ylim = nothing, hlines = [], vlines = [], notes = [],
                   xlog::Bool = false, ylog::Bool = false, legend::Symbol = :topleft)
    legend in (:topleft, :topright, :bottomleft, :bottomright, :none) ||
        throw(ArgumentError("svg_lines: legend must be :topleft, :topright, :bottomleft, :bottomright or :none"))
    ml, mr, mt, mb = 80, 30, 50, 60
    pw, ph = width - ml - mr, height - mt - mb
    tx(v) = xlog ? log10(v) : float(v)
    ty(v) = ylog ? log10(v) : float(v)
    okx(v) = isfinite(v) && (!xlog || v > 0)
    oky(v) = isfinite(v) && (!ylog || v > 0)
    xs = [tx(v) for s in series for v in s.x if okx(v)]
    ys = [ty(v) for s in series for v in s.y if oky(v)]
    isempty(xs) && error("svg_lines: no plottable x values")
    isempty(ys) && error("svg_lines: no plottable y values")
    x0, x1 = xlim === nothing ? (minimum(xs), maximum(xs)) : (tx(xlim[1]), tx(xlim[2]))
    if ylim === nothing
        y0, y1 = ylog ? (floor(minimum(ys)), ceil(maximum(ys))) : (min(0.0, minimum(ys)), maximum(ys) * 1.05 + eps())
    else
        y0, y1 = ty(ylim[1]), ty(ylim[2])
    end
    x1 == x0 && (x1 = x0 + 1)
    y1 == y0 && (y1 = y0 + 1)
    sx(x) = ml + (x - x0) / (x1 - x0) * pw
    sy(y) = mt + ph - (y - y0) / (y1 - y0) * ph
    io = IOBuffer()
    println(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"$width\" height=\"$height\" viewBox=\"0 0 $width $height\" font-family=\"Helvetica, Arial, sans-serif\" font-size=\"14\">")
    println(io, "<rect width=\"$width\" height=\"$height\" fill=\"white\"/>")
    xt = xlog ? _log_ticks(x0, x1) : _nice_ticks(x0, x1)
    for t in xt
        X = sx(t)
        println(io, "<line x1=\"$X\" y1=\"$(mt + ph)\" x2=\"$X\" y2=\"$(mt + ph + 6)\" stroke=\"black\"/>")
        println(io, "<text x=\"$X\" y=\"$(mt + ph + 22)\" text-anchor=\"middle\">$(_fmt(xlog ? 10.0^t : t))</text>")
    end
    yt = ylog ? _log_ticks(y0, y1) : _nice_ticks(y0, y1)
    for t in yt
        Yp = sy(t)
        println(io, "<line x1=\"$(ml - 6)\" y1=\"$Yp\" x2=\"$ml\" y2=\"$Yp\" stroke=\"black\"/>")
        println(io, "<line x1=\"$ml\" y1=\"$Yp\" x2=\"$(ml + pw)\" y2=\"$Yp\" stroke=\"#e6e6e6\"/>")
        println(io, "<text x=\"$(ml - 10)\" y=\"$(Yp + 5)\" text-anchor=\"end\">$(_fmt(ylog ? 10.0^t : t))</text>")
    end
    println(io, "<rect x=\"$ml\" y=\"$mt\" width=\"$pw\" height=\"$ph\" fill=\"none\" stroke=\"black\"/>")
    for (yh, lab) in hlines
        oky(yh) || continue
        Yp = sy(ty(yh))
        println(io, "<line x1=\"$ml\" y1=\"$Yp\" x2=\"$(ml + pw)\" y2=\"$Yp\" stroke=\"#888\" stroke-dasharray=\"6,4\"/>")
        println(io, "<text x=\"$(ml + 6)\" y=\"$(Yp - 4)\" fill=\"#555\" font-size=\"12\">$(_esc(lab))</text>")
    end
    for (xv, lab) in vlines
        okx(xv) || continue
        X = sx(tx(xv))
        println(io, "<line x1=\"$X\" y1=\"$mt\" x2=\"$X\" y2=\"$(mt + ph)\" stroke=\"#888\" stroke-dasharray=\"6,4\"/>")
        println(io, "<text x=\"$(X + 4)\" y=\"$(mt + 14)\" fill=\"#555\" font-size=\"12\">$(_esc(lab))</text>")
    end
    for s in series
        pts = [(sx(tx(x)), sy(clamp(ty(y), y0, y1))) for (x, y) in zip(s.x, s.y)
               if okx(x) && oky(y) && x0 <= tx(x) <= x1]
        if get(s, :line, true) && length(pts) > 1
            dash = haskey(s, :dash) ? " stroke-dasharray=\"$(s.dash)\"" : ""
            println(io, "<polyline fill=\"none\" stroke=\"$(s.color)\" stroke-width=\"2\"$dash points=\"",
                    join([fmt_fixed(a, 1) * "," * fmt_fixed(b, 1) for (a, b) in pts], ' '), "\"/>")
        end
        if get(s, :marker, false)
            for (a, b) in pts
                println(io, "<circle cx=\"$(fmt_fixed(a, 1))\" cy=\"$(fmt_fixed(b, 1))\" r=\"5\" fill=\"$(get(s, :fill, s.color))\" stroke=\"$(s.color)\" stroke-width=\"2\"/>")
            end
        end
    end
    for n in notes
        (okx(n[1]) && oky(n[2])) || continue
        anchor = length(n) >= 4 ? n[4] : "start"
        anchor in ("start", "middle", "end") || throw(ArgumentError("svg_lines: a note's anchor must be \"start\", \"middle\" or \"end\""))
        colour = length(n) >= 5 ? n[5] : "#333"
        println(io, "<text x=\"$(fmt_fixed(sx(tx(n[1])), 1))\" y=\"$(fmt_fixed(sy(ty(n[2])), 1))\" text-anchor=\"$anchor\" font-size=\"13\" fill=\"$colour\" ",
                "stroke=\"white\" stroke-width=\"3\" paint-order=\"stroke\">$(_esc(n[3]))</text>")
    end
    keyed = [s for s in series if !isempty(string(s.label))]               # a series with an empty label is left out of the key
    if legend != :none && !isempty(keyed)
        lw = 60 + 8 * maximum(length(string(s.label)) for s in keyed)      # rough text width
        lx = legend in (:topleft, :bottomleft) ? ml + 14 : ml + pw - lw
        ly = legend in (:topleft, :topright) ? mt + 18 : mt + ph - 20 * length(keyed) + 8
        println(io, "<rect x=\"$(lx - 8)\" y=\"$(ly - 16)\" width=\"$(lw + 4)\" height=\"$(20 * length(keyed) + 4)\" fill=\"white\" fill-opacity=\"0.85\"/>")
        for s in keyed
            if get(s, :line, true)
                dash = haskey(s, :dash) ? " stroke-dasharray=\"$(s.dash)\"" : ""
                println(io, "<line x1=\"$lx\" y1=\"$(ly - 5)\" x2=\"$(lx + 26)\" y2=\"$(ly - 5)\" stroke=\"$(s.color)\" stroke-width=\"3\"$dash/>")
            else
                println(io, "<circle cx=\"$(lx + 13)\" cy=\"$(ly - 5)\" r=\"5\" fill=\"$(get(s, :fill, s.color))\" stroke=\"$(s.color)\" stroke-width=\"2\"/>")
            end
            println(io, "<text x=\"$(lx + 32)\" y=\"$ly\">$(_esc(s.label))</text>")
            ly += 20
        end
    end
    println(io, "<text x=\"$(ml + pw / 2)\" y=\"$(height - 14)\" text-anchor=\"middle\">$(_esc(xlabel))</text>")
    println(io, "<text transform=\"translate(22,$(mt + ph / 2)) rotate(-90)\" text-anchor=\"middle\">$(_esc(ylabel))</text>")
    println(io, "<text x=\"$(ml + pw / 2)\" y=\"28\" text-anchor=\"middle\" font-size=\"17\" font-weight=\"bold\">$(_esc(title))</text>")
    println(io, "</svg>")
    open(path, "w") do f
        write(f, take!(io))
    end
    path
end
