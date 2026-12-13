# Fast rules for the tissue that loses its oxygen, for a twin too large for the oxygen solver of step 3.
#
# Step 3 solves the oxygen of a slice on cells of 2 um. A whole tumour has far too many of them, so a
# twin needs a shortcut from "which vessels still carry blood" to "which tissue has no oxygen". Two are
# offered here, each with one number set on a single vessel, and both are tested against the full
# solver in scripts/aps_necrosis.jl:
#
#   distance rule   tissue farther than `reach` from every perfused vessel has no oxygen. Its one
#                   number is the reach of a single vessel. Where perfused vessels surround tissue,
#                   their oxygen meets in it and reaches further than one vessel's would, so the rule
#                   should call too much tissue anoxic there.
#   coarse grid     the oxygen equations of step 3 on cells of 20 um, each perfused vessel a single
#                   cell held at an effective pressure, the one number, set so that a single vessel's
#                   anoxic region has the right size.
#
# The distances come from an exact Euclidean distance transform (Felzenszwalb and Huttenlocher,
# Theory of Computing 2012): the squared distance to the nearest source cell, one dimension at a time,
# in time proportional to the number of cells, in two or three dimensions.
#
# `cord_profile` solves the opposite geometry in one dimension: a cylinder of tissue fed from its
# surface (a cord of tumour cells in stroma, as in Thomlinson and Gray 1955). It gives the cord radius
# at which the centre first runs out of oxygen and the width of the oxygenated rim around a large
# anoxic core, whose ratio depends on how oxygen spreads and not on the distance alone.

# --- the exact distance transform

# one-dimensional squared distance transform of f (f = 0 at sources, Inf elsewhere), in place into d
function _edt1!(d::AbstractVector{Float64}, f::AbstractVector{Float64}, v::Vector{Int}, z::Vector{Float64})
    n = length(f)
    k = 0
    for q in 1:n
        isfinite(f[q]) || continue
        if k == 0
            k = 1; v[1] = q; z[1] = -Inf; z[2] = Inf
            continue
        end
        while true
            s = ((f[q] + q^2) - (f[v[k]] + v[k]^2)) / (2q - 2v[k])
            if s <= z[k]
                k -= 1
                if k == 0
                    k = 1; v[1] = q; z[1] = -Inf; z[2] = Inf
                    break
                end
            else
                k += 1; v[k] = q; z[k] = s; z[k + 1] = Inf
                break
            end
        end
    end
    if k == 0
        fill!(d, Inf)
        return d
    end
    j = 1
    for q in 1:n
        while z[j + 1] < q
            j += 1
        end
        d[q] = (q - v[j])^2 + f[v[j]]
    end
    d
end

"""
    distance_map(source; h) -> Array{Float64}

The Euclidean distance (m) from the centre of every cell to the centre of the nearest cell marked in
`source` (a Bool matrix or a three-dimensional Bool array of cells of side `h`); 0 on the sources and
Inf everywhere when there is none. Exact.
"""
function distance_map(source::AbstractArray{Bool}; h::Real)
    nd = ndims(source)
    (nd == 2 || nd == 3) || throw(ArgumentError("distance_map: a matrix or a three-dimensional array is needed"))
    h > 0 || throw(ArgumentError("distance_map: h must be positive"))
    D = [s ? 0.0 : Inf for s in source]
    nmax = maximum(size(D))
    f = zeros(nmax); d = zeros(nmax); v = zeros(Int, nmax); z = zeros(nmax + 1)
    for dim in 1:nd
        n = size(D, dim)
        others = [1:size(D, k) for k in 1:nd if k != dim]
        for idx in Iterators.product(others...)
            line = nd == 2 ? (dim == 1 ? view(D, :, idx[1]) : view(D, idx[1], :)) :
                   dim == 1 ? view(D, :, idx[1], idx[2]) : dim == 2 ? view(D, idx[1], :, idx[2]) : view(D, idx[1], idx[2], :)
            fv = view(f, 1:n); dv = view(d, 1:n)
            copyto!(fv, line)
            _edt1!(dv, fv, v, z)
            copyto!(line, dv)
        end
    end
    D .= sqrt.(D) .* h
    D
end

"""
    distance_rule(source, tissue; h, reach) -> BitArray

Tissue cells farther than `reach` (m) from the centre of every source cell: the tissue a twin would
call anoxic from the positions of the perfused vessels alone.
"""
distance_rule(source::AbstractArray{Bool}, tissue::AbstractArray{Bool}; h::Real, reach::Real) =
    BitArray(tissue .& (distance_map(source; h = h) .> reach))

"""
    beyond_reach(slice, centres, tissue; reach) -> BitMatrix

Tissue cells of `slice` whose centre lies farther than `reach` (m) from every point of `centres`
(the centres of the perfused vessels, `(x, y)` in m): the distance rule on vessel positions.
"""
function beyond_reach(s::TissueSlice, centres::AbstractVector{<:Tuple{Real,Real}}, tissue::AbstractMatrix{Bool}; reach::Real)
    size(tissue) == (s.nx, s.ny) || throw(ArgumentError("beyond_reach: tissue must be $(s.nx) by $(s.ny)"))
    out = falses(s.nx, s.ny)
    r2 = reach^2
    for j in 1:s.ny, i in 1:s.nx
        tissue[i, j] || continue
        x = (i - 0.5) * s.h; y = (j - 0.5) * s.h
        far = true
        for (cx, cy) in centres
            if (x - cx)^2 + (y - cy)^2 <= r2
                far = false
                break
            end
        end
        out[i, j] = far
    end
    out
end

"""
    calibrate_reach(p; radius = 10e-6, h = 2e-6, extent = nothing, from = :lumen, placements = 1) -> Float64

The reach of the distance rule that reproduces the full oxygen solver (step 3, cells of side `h`)
around one open vessel of `radius` in a disc of tissue: the distance halfway between the farthest
cell still above `p.P_necrosis` and the nearest cell below it. Distances are measured from the
centre of the nearest lumen cell (`from = :lumen`, for `distance_rule` on a map of lumen cells) or
from the vessel's centre (`from = :centre`, for a rule on vessel positions). The disc reaches 1.6
times the Krogh supply radius (or `extent`, m) so that its edge does not matter.

With `placements = 1` the vessel's centre sits on a grid node. On coarse cells that gives one
particular lumen (on cells of 4 um, the smallest a vessel of radius 10 um can have), so its reach is
not that of a vessel placed anywhere. `placements = k` places the vessel at k x k offsets within one
cell and returns the mean reach: the reach of a typical vessel.
"""
function calibrate_reach(p::OxygenTissue; radius::Real = 10e-6, h::Real = 2e-6, extent::Union{Real,Nothing} = nothing, from::Symbol = :lumen,
                         placements::Integer = 1)
    from in (:lumen, :centre) || throw(ArgumentError("calibrate_reach: from must be :lumen or :centre"))
    placements >= 1 || throw(ArgumentError("calibrate_reach: placements must be at least 1"))
    zp = OxygenTissue(D = p.D, alpha = p.alpha, M0 = p.M0, Pm = 0.0, P_blood = p.P_blood, P_hypoxia = p.P_hypoxia, P_necrosis = p.P_necrosis)
    R = extent === nothing ? 1.6 * krogh_supply_radius(zp; Rc = radius) + 4h : Float64(extent)
    half = ceil(R / h) * h + (placements > 1 ? h : 0.0)        # one more cell, so that a shifted disc still fits
    s = TissueSlice(2half, 2half; h = h)
    total = 0.0
    for a in 0:placements - 1, b in 0:placements - 1
        cx = half + a * h / placements; cy = half + b * h / placements
        domain = BitMatrix([((i - 0.5) * h - cx)^2 + ((j - 0.5) * h - cy)^2 <= R^2 for i in 1:s.nx, j in 1:s.ny])
        f = oxygen_field(p, s, [MicroVessel(x = cx, y = cy, radius = radius)]; domain = domain, tol = 1e-8)
        st = tissue_state(p, s, f)
        any(st.necrotic) || throw(ArgumentError("calibrate_reach: no anoxic tissue within the disc; give a larger extent"))
        dist = from == :lumen ? distance_map(f.source; h = h) :
               [hypot((i - 0.5) * h - cx, (j - 0.5) * h - cy) for i in 1:s.nx, j in 1:s.ny]
        total += (maximum(dist[f.tissue .& .!st.necrotic]) + minimum(dist[st.necrotic])) / 2
    end
    total / placements^2
end

"""
    coarse_field(p, Lx, Ly, H, centres; P_eff, domain = nothing, tol = 1e-7) -> NamedTuple

The oxygen of step 3 on cells of side `H` (m) over a slice `Lx` by `Ly`, with every perfused vessel
(its centre `(x, y)` in `centres`, m) a single cell held at `P_eff` (mmHg) instead of its lumen.
`domain` is a Bool matrix on the coarse cells (nothing: the whole slice). Returns the slice and what
`oxygen_field` returns.
"""
function coarse_field(p::OxygenTissue, Lx::Real, Ly::Real, H::Real, centres::AbstractVector{<:Tuple{Real,Real}}; P_eff::Real,
                      domain::Union{AbstractMatrix{Bool},Nothing} = nothing, tol::Real = 1e-7)
    s = TissueSlice(Lx, Ly; h = H)
    fixed = falses(s.nx, s.ny)
    for (x, y) in centres
        i = clamp(floor(Int, x / H) + 1, 1, s.nx); j = clamp(floor(Int, y / H) + 1, 1, s.ny)
        fixed[i, j] = true
    end
    pe = OxygenTissue(D = p.D, alpha = p.alpha, M0 = p.M0, Pm = p.Pm, P_blood = P_eff, P_hypoxia = p.P_hypoxia, P_necrosis = p.P_necrosis)
    (slice = s, field = oxygen_field(pe, s, MicroVessel[]; domain = domain, fixed = fixed, tol = tol))
end

# The oxygenated area of a coarse map grows in whole rings of cells as the effective pressure rises.
# Given `area(Pe)` (non-decreasing; `cell` is the area of one cell), the ring whose area is nearest
# `target`, and the pressures that give it: `lo` the smallest, `hi` the one at which the next ring is added.
function _nearest_ring(area, target::Real, cell::Real, Pmax::Real; iters::Integer = 40)
    function first_at(a)                                  # the pressures just below and at the first one whose area reaches a
        lo, hi = 0.0, Float64(Pmax)
        for _ in 1:iters
            mid = (lo + hi) / 2
            area(mid) < a ? (lo = mid) : (hi = mid)
        end
        (lo, hi)
    end
    area(Pmax) >= target || throw(ErrorException("calibrate: no effective pressure up to $(Pmax) mmHg is enough"))
    b, u = first_at(target)
    a_up = area(u); a_below = area(b)
    if a_below > 0 && abs(a_below - target) < abs(a_up - target)          # the ring below the target is nearer
        return (lo = first_at(a_below)[2], hi = u, area = a_below)
    end
    (lo = u, hi = first_at(a_up + cell / 2)[2], area = a_up)
end

"""
    calibrate_coarse(p; H = 20e-6, radius = 10e-6, from = :radial, h = 2e-6, ring = false) -> Float64

The effective pressure (mmHg) at which one vessel on cells of side `H` keeps the area at or above
`p.P_necrosis` (its own cell included) nearest to that of one vessel of `radius` (its lumen
included): with `from = :radial` (the default) the area pi R^2 inside the radius R at which the
one-dimensional radial solver (`radial_profile`) falls below `p.P_necrosis`, the target that
`calibrate_coarse_3d` uses too; with `from = :fine`, the area the full solver keeps on cells of side
`h` around one vessel in a disc. The oxygenated area is compared, not the anoxic one, because the
discs of tissue drawn on two grids do not have exactly the same area. The vessel sits at a coarse
cell centre.

The coarse area grows in whole rings of cells, so the ring of cells nearest the target is taken and
the smallest pressure that gives it is returned. With `ring = true` the result is a NamedTuple:
`P_eff` (that pressure, also `lo`), `hi` (the pressure at which the next ring is added), `cells`
(the ring's area in cells) and `target_cells`. One vessel's coarse map is the same from `lo` up to
`hi`, but where the fields of several vessels overlap, maps and shares still move within that range
(for the vessel arrays of the APS work by about 0.2 points with the default parameters and by up to
about 3 points with the oxygen values measured in tumours), so results are best given at both ends.
"""
function calibrate_coarse(p::OxygenTissue; H::Real = 20e-6, radius::Real = 10e-6, from::Symbol = :radial, h::Real = 2e-6, ring::Bool = false)
    from in (:radial, :fine) || throw(ArgumentError("calibrate_coarse: from must be :radial or :fine"))
    zp = OxygenTissue(D = p.D, alpha = p.alpha, M0 = p.M0, Pm = 0.0, P_blood = p.P_blood, P_hypoxia = p.P_hypoxia, P_necrosis = p.P_necrosis)
    R = 1.6 * krogh_supply_radius(zp; Rc = radius) + 2H
    half = (floor(R / H) + 0.5) * H                       # the vessel at the centre of a coarse cell
    disc(sl, hh) = BitMatrix([((i - 0.5) * hh - half)^2 + ((j - 0.5) * hh - half)^2 <= R^2 for i in 1:sl.nx, j in 1:sl.ny])
    if from == :fine                                      # the full solver: what the disc keeps at or above P_necrosis
        s = TissueSlice(2half, 2half; h = h)
        df = disc(s, h)
        f = oxygen_field(p, s, [MicroVessel(x = half, y = half, radius = radius)]; domain = df, tol = 1e-8)
        anoxic = tissue_state(p, s, f).area_necrotic
        anoxic > 0 || throw(ArgumentError("calibrate_coarse: no anoxic tissue in the disc"))
        target = count(df) * h^2 - anoxic                 # lumen and tissue at or above P_necrosis
    else                                                  # the radial solver, as calibrate_coarse_3d
        rr, PP = radial_profile(p; Rc = radius, Rt = 800e-6, n = 8000)
        k = findfirst(<(p.P_necrosis), PP)
        k === nothing && throw(ArgumentError("calibrate_coarse: no anoxic tissue within 800 um of one vessel"))
        rr[k] < R - 2H || throw(ArgumentError("calibrate_coarse: the disc is too small for the radial target"))
        target = pi * rr[k]^2
    end
    sc = TissueSlice(2half, 2half; h = H)
    dc = disc(sc, H)
    kept(Pe) = (c = coarse_field(p, 2half, 2half, H, [(half, half)]; P_eff = Pe, domain = dc); count(dc) * H^2 - tissue_state(p, c.slice, c.field).area_necrotic)
    r = _nearest_ring(kept, target, H^2, 4.0 * p.P_blood)
    ring ? (P_eff = r.lo, lo = r.lo, hi = r.hi, cells = round(Int, r.area / H^2), target_cells = target / H^2) : r.lo
end

"""
    cord_profile(p; R, P0, n = 2000) -> (r, P)

Oxygen in a cylinder of tissue of radius `R` (m) fed from its surface, where the pressure is `P0`
(mmHg), with no source inside and symmetry on the axis: the geometry of a cord of tumour cells in
well-supplied stroma. One-dimensional finite volumes on `n` rings, Newton's method with tridiagonal
solves (as `radial_profile`). Zero-order consumption (`p.Pm == 0`) is taken as Michaelis-Menten with a
half-saturation pressure of 1e-6 P0, which switches consumption off as sharply as matters here.
"""
function cord_profile(p::OxygenTissue; R::Real, P0::Real, n::Integer = 2000)
    (R > 0 && P0 > 0 && n >= 10) || throw(ArgumentError("cord_profile: R and P0 must be positive and n at least 10"))
    dr = R / n
    r = [(i - 0.5) * dr for i in 1:n]
    rf = [i * dr for i in 0:n]
    q = p.M0 / krogh_coefficient(p)
    pm = p.Pm > 0 ? p.Pm : 1e-6 * P0                              # zero order: a switch-off this sharp, so that Newton's method stays smooth
    f(P) = P / (P + pm)
    df(P) = pm / (P + pm)^2
    P = fill(Float64(P0), n)
    for _ in 1:500
        dl = zeros(n - 1); d = zeros(n); du = zeros(n - 1); res = zeros(n)
        for i in 1:n
            win = i == 1 ? 0.0 : rf[i] / dr                        # no flux through the axis
            wout = i == n ? rf[n + 1] / (dr / 2) : rf[i + 1] / dr     # the surface is half a ring away
            Pin = i == 1 ? P[i] : P[i - 1]
            Pout = i == n ? Float64(P0) : P[i + 1]
            res[i] = wout * (Pout - P[i]) - win * (P[i] - Pin) - q * r[i] * dr * f(P[i])
            d[i] = -wout - win - q * r[i] * dr * df(P[i])
            i > 1 && (dl[i - 1] = win)
            i < n && (du[i] = wout)
        end
        step = Tridiagonal(dl, d, du) \ (-res)
        Pnew = max.(P .+ step, 0.0)
        moved = maximum(abs.(Pnew .- P))
        P = Pnew
        moved < 1e-12 * P0 && break
    end
    (r, P)
end

"""
    cord_rim(p; P0, Rbig = 600e-6, n = 3000) -> NamedTuple

From `cord_profile`: `Rcrit`, the cord radius at which the axis first falls below `p.P_necrosis`
(bisection), and `rim`, the width of tissue above `p.P_necrosis` at the surface of a cord of radius
`Rbig` whose core is anoxic, and their ratio `rim / Rcrit`.
"""
function cord_rim(p::OxygenTissue; P0::Real, Rbig::Real = 600e-6, n::Integer = 3000)
    axis_low(R) = cord_profile(p; R = R, P0 = P0, n = n)[2][1] < p.P_necrosis
    rb, Pb = cord_profile(p; R = Rbig, P0 = P0, n = n)
    Pb[1] < p.P_necrosis || throw(ArgumentError("cord_rim: the core of a cord of radius Rbig is not anoxic; give a larger Rbig"))
    k = findlast(<(p.P_necrosis), Pb)                          # the outermost anoxic ring
    rim = Rbig - (rb[k] + (Rbig / n) / 2)
    lo, hi = 1e-6, Float64(Rbig)
    for _ in 1:50
        mid = (lo + hi) / 2
        axis_low(mid) ? (hi = mid) : (lo = mid)
    end
    Rcrit = (lo + hi) / 2
    (Rcrit = Rcrit, rim = rim, ratio = rim / Rcrit)
end
