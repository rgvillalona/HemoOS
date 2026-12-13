# The coarse oxygen grid in three dimensions, for the tissue around a three-dimensional network.
#
# scripts/aps_necrosis.jl finds that the oxygen equations of step 3 on cells of 20 um, with every
# perfused vessel a cell held at an effective pressure (one number, set on a single vessel), give the
# anoxic tissue of the full model on cells of 2 um, while a rule on the distance to the nearest
# perfused vessel calls too much tissue anoxic where vessels surround it. This file carries the coarse
# grid into three dimensions: cubic cells, the six faces of each, every perfused segment the line of
# cells it passes through, held at the effective pressure. The solver is the one of `oxygen_field`
# (red-black successive over-relaxation, each cell's equation solved exactly so that P never goes
# negative), in three dimensions; the cells of one colour are updated layer by layer on all threads
# (the result does not depend on the number of threads).

"""
    oxygen_field_3d(p, fixed; h, domain = nothing, tol = 1e-6, maxiter = 100_000, omega = nothing,
                    P_start = nothing) -> NamedTuple

Steady oxygen in a box of cubic cells of side `h` (m), `size(fixed)` of them, with the cells marked in
`fixed` held at `p.P_blood` and no flux across the box's faces (or across the edge of `domain`, a
three-dimensional Bool array). Consumption as in step 3 (Michaelis-Menten, or zero order with
`p.Pm == 0`). `P_start` is a starting field. Returns `P` (mmHg; NaN outside `domain`), `iterations`,
`converged`, `change` and `tissue` (the consuming cells).
"""
function oxygen_field_3d(p::OxygenTissue, fixed::AbstractArray{Bool,3}; h::Real, domain::Union{AbstractArray{Bool,3},Nothing} = nothing,
                         tol::Real = 1e-6, maxiter::Integer = 100_000, omega::Union{Real,Nothing} = nothing,
                         P_start::Union{AbstractArray{<:Real,3},Nothing} = nothing)
    nx, ny, nz = size(fixed)
    indomain = domain === nothing ? trues(nx, ny, nz) : BitArray(domain)
    size(indomain) == (nx, ny, nz) || throw(ArgumentError("oxygen_field_3d: domain must have the size of fixed"))
    h > 0 || throw(ArgumentError("oxygen_field_3d: h must be positive"))
    source = BitArray(fixed) .& indomain
    tissue = indomain .& .!source
    K = krogh_coefficient(p)
    c = p.M0 / K * h^2
    w = omega === nothing ? min(1.97, 2 / (1 + sin(pi / max(nx, ny, nz)))) : Float64(omega)
    0 < w < 2 || throw(ArgumentError("oxygen_field_3d: omega must lie between 0 and 2"))
    P = zeros(nx, ny, nz)
    if P_start === nothing
        any(source) && (P[tissue] .= 0.5 * p.P_blood)     # with no supply the answer is P = 0 everywhere
    else
        size(P_start) == (nx, ny, nz) || throw(ArgumentError("oxygen_field_3d: P_start must have the size of fixed"))
        P .= max.(0.0, replace(Float64.(P_start), NaN => 0.0))
    end
    P[source] .= p.P_blood
    any(source) || fill!(P, 0.0)
    change = Inf; iterations = 0
    converged = !any(source)
    Pm = p.Pm
    while !converged && iterations < maxiter
        iterations += 1
        change = _sor_sweep_3d!(P, indomain, source, w, c, Pm)
        converged = change <= tol
    end
    P[.!indomain] .= NaN
    (P = P, iterations = iterations, converged = converged, change = change, tissue = tissue)
end

function _sor_sweep_3d!(P::Array{Float64,3}, indomain::BitArray{3}, source::BitArray{3}, w::Float64, c::Float64, Pm::Float64)
    nx, ny, nz = size(P)
    changes = zeros(nz)                              # the largest change in each layer; layers of one colour are independent
    for color in 0:1
        Threads.@threads for k in 1:nz
            ch = changes[k]
            @inbounds for j in 1:ny, i in 1:nx
                ((i + j + k) & 1) == color || continue
                (indomain[i, j, k] && !source[i, j, k]) || continue
                S = 0.0; n = 0.0
                if i > 1 && indomain[i - 1, j, k]
                    wt = source[i - 1, j, k] ? 2.0 : 1.0; S += wt * P[i - 1, j, k]; n += wt
                end
                if i < nx && indomain[i + 1, j, k]
                    wt = source[i + 1, j, k] ? 2.0 : 1.0; S += wt * P[i + 1, j, k]; n += wt
                end
                if j > 1 && indomain[i, j - 1, k]
                    wt = source[i, j - 1, k] ? 2.0 : 1.0; S += wt * P[i, j - 1, k]; n += wt
                end
                if j < ny && indomain[i, j + 1, k]
                    wt = source[i, j + 1, k] ? 2.0 : 1.0; S += wt * P[i, j + 1, k]; n += wt
                end
                if k > 1 && indomain[i, j, k - 1]
                    wt = source[i, j, k - 1] ? 2.0 : 1.0; S += wt * P[i, j, k - 1]; n += wt
                end
                if k < nz && indomain[i, j, k + 1]
                    wt = source[i, j, k + 1] ? 2.0 : 1.0; S += wt * P[i, j, k + 1]; n += wt
                end
                old = P[i, j, k]
                if n == 0
                    target = 0.0
                elseif Pm > 0
                    b = n * Pm + c - S
                    target = (-b + sqrt(b * b + 4 * n * S * Pm)) / (2 * n)
                else
                    target = max(0.0, (S - c) / n)
                end
                new = max(0.0, old + w * (target - old))
                P[i, j, k] = new
                d = abs(new - old)
                d > ch && (ch = d)
            end
            changes[k] = ch
        end
    end
    maximum(changes)
end

"""
    segment_cells(net, z, perfused; h, origin, dims, longest = Inf) -> BitArray{3}

The cubic cells (side `h`, m; `dims` = (nx, ny, nz) of them, the corner of the first at `origin` =
(x0, y0, z0)) that the perfused segments pass through: each segment from node to node, at
`(net.x, net.y, z)`, sampled every quarter of a cell. Segments longer than `longest` are left out
(see `anoxic_share_3d`). Meant for segments along the axes, as in `chain_lattice_network`: an
oblique segment can clip a cell between two samples and miss it, and `calibrate_coarse_3d` is set
on a segment along an axis. Put the origin so that nodes fall inside cells, not on their faces
(a point on a face goes to one side or the other by rounding).
"""
function segment_cells(net::VesselNetwork, z::AbstractVector{<:Real}, perfused::AbstractVector{Bool}; h::Real, origin, dims, longest::Real = Inf)
    nx, ny, nz = dims
    x0, y0, z0 = origin
    m = falses(nx, ny, nz)
    for e in 1:nsegments(net)
        perfused[e] || continue
        a, b = net.from[e], net.to[e]
        ax, ay, az = net.x[a], net.y[a], z[a]
        dx, dy, dz = net.x[b] - ax, net.y[b] - ay, z[b] - az
        L = sqrt(dx^2 + dy^2 + dz^2)
        L <= longest || continue
        steps = max(1, ceil(Int, 4 * L / h))
        for s in 0:steps
            t = s / steps
            i = floor(Int, (ax + t * dx - x0) / h) + 1; j = floor(Int, (ay + t * dy - y0) / h) + 1; k = floor(Int, (az + t * dz - z0) / h) + 1
            (1 <= i <= nx && 1 <= j <= ny && 1 <= k <= nz) && (m[i, j, k] = true)
        end
    end
    m
end

"""
    calibrate_coarse_3d(p; h = 20e-6, radius = 10e-6, ring = false) -> Float64

The effective pressure (mmHg) at which a straight line of cubic cells of side `h`, held at it, leaves
the cross-section of tissue at or above `p.P_necrosis` nearest in area to that of one vessel of
`radius` in the one-dimensional radial solver (`radial_profile`), for a long straight vessel; in a
box periodic along the vessel (no flux at its two ends, which is the same for a straight line of
cells). As for `calibrate_coarse`, the area changes in whole rings of cells: the ring nearest the
target is taken, the smallest pressure that gives it is returned, and `ring = true` returns the same
NamedTuple (`P_eff`, `lo`, `hi`, `cells`, `target_cells`). It is set for segments along the axes.
"""
function calibrate_coarse_3d(p::OxygenTissue; h::Real = 20e-6, radius::Real = 10e-6, ring::Bool = false)
    rr, PP = radial_profile(p; Rc = radius, Rt = 800e-6, n = 8000)
    k = findfirst(<(p.P_necrosis), PP)
    k === nothing && throw(ArgumentError("calibrate_coarse_3d: no anoxic tissue within 800 um of one vessel"))
    R = rr[k]
    half = ceil(Int, 1.6 * R / h)
    nside = 2half + 1                                # an odd number of cells, the vessel in the middle one
    target = pi * R^2                                # the anoxic area outside R is the box's cross-section less this
    function oxygenated_area(Pe)
        q = OxygenTissue(D = p.D, alpha = p.alpha, M0 = p.M0, Pm = p.Pm, P_blood = Pe, P_hypoxia = p.P_hypoxia, P_necrosis = p.P_necrosis)
        fixed = falses(nside, nside, 3); fixed[half + 1, half + 1, :] .= true
        f = oxygen_field_3d(q, fixed; h = h, tol = 1e-8)
        cut = f.P[:, :, 2]
        count(x -> x >= p.P_necrosis, cut) * h^2      # the vessel cell counts as oxygenated
    end
    r = _nearest_ring(oxygenated_area, target, h^2, 8.0 * p.P_blood)
    ring ? (P_eff = r.lo, lo = r.lo, hi = r.hi, cells = round(Int, r.area / h^2), target_cells = target / h^2) : r.lo
end
