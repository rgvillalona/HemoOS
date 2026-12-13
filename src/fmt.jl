# Number formatting with Base only (no Printf). Exact for the magnitudes this package
# prints; test/runtests.jl checks each helper against hand-written expected strings.

"""
    fmt_fixed(x, nd) -> String

`x` with exactly `nd` digits after the decimal point, e.g. `fmt_fixed(3.14159, 2) == "3.14"`.
Rounds half away from zero, as `round` does.
"""
function fmt_fixed(x::Real, nd::Integer)
    isfinite(x) || return string(x)
    nd >= 0 || throw(ArgumentError("fmt_fixed: nd must be >= 0"))
    neg = x < 0
    scaled = round(abs(float(x)) * 10.0^nd)
    scaled < typemax(Int128) || return fmt_sci(x, max(nd, 1))
    s = string(Int128(scaled))
    if nd > 0
        s = lpad(s, nd + 1, '0')
        s = s[1:(end - nd)] * "." * s[(end - nd + 1):end]
    end
    (neg && scaled != 0) ? "-" * s : s
end

"""
    fmt_sci(x, nd) -> String

Scientific notation with `nd` digits after the point, e.g. `fmt_sci(1234.0, 2) == "1.23e+03"`.
"""
function fmt_sci(x::Real, nd::Integer)
    isfinite(x) || return string(x)
    x == 0 && return fmt_fixed(0.0, nd) * "e+00"
    neg = x < 0
    a = abs(float(x))
    e = floor(Int, log10(a))
    m = a / 10.0^e
    if round(m; digits = Int(nd)) >= 10          # rounding pushed the mantissa over
        m /= 10
        e += 1
    elseif round(m; digits = Int(nd)) < 1        # or under
        m *= 10
        e -= 1
    end
    (neg ? "-" : "") * fmt_fixed(m, nd) * "e" * (e < 0 ? "-" : "+") * lpad(string(abs(e)), 2, '0')
end

"""
    fmt_g(x; sig = 6) -> String

Like `%g`: fixed notation for middling magnitudes, scientific outside them, with trailing
zeros removed. `fmt_g(0.5) == "0.5"`, `fmt_g(1.0e8) == "1e+08"`.
"""
function fmt_g(x::Real; sig::Integer = 6)
    isfinite(x) || return string(x)
    x == 0 && return "0"
    a = abs(float(x))
    e = floor(Int, log10(a))
    if e < -4 || e >= sig
        s = fmt_sci(x, max(sig - 1, 0))
        mant, ex = split(s, 'e')
        if occursin('.', mant)
            mant = rstrip(rstrip(mant, '0'), '.')
        end
        return mant * "e" * ex
    end
    s = fmt_fixed(x, max(sig - 1 - e, 0))
    occursin('.', s) ? rstrip(rstrip(s, '0'), '.') : s
end

"`x` as a plain integer string, rounded."
fmt_int(x::Real) = isfinite(x) ? string(round(Int, x)) : string(x)

"Right-align `s` in `w` columns (for console tables)."
col(s::AbstractString, w::Integer) = lpad(s, w)
col(x::Real, w::Integer, nd::Integer) = lpad(fmt_fixed(x, nd), w)
