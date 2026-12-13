# Step 3 model: oxygen in a slice of tissue around vessels, at steady state.
#
#   K * (P_xx + P_yy) = M(P)        in the tissue
#   P = P_blood                      inside every open vessel
#   no flux                          across the outer edge of the slice
#
# P is the oxygen partial pressure (mmHg). K = D * alpha is the Krogh diffusion coefficient
# (D the diffusivity, alpha the solubility), so K * grad(P) is an oxygen flux. M(P) is the
# consumption by the cells:
#
#   Michaelis-Menten   M = M0 * P / (P + Pm)      (Pm > 0)
#   zero order         M = M0 where P > 0          (Pm = 0); P is held at 0 where the supply runs
#                                                   out, which leaves an anoxic region
#
# The slice is cut across the vessels, so each vessel is a disc. Oxygen settles within seconds
# (distance^2 / D is about 5 s for 100 um), far faster than clotting or cell death, so only the
# steady state is computed. A vessel that is closed supplies nothing; its lumen is treated as
# inert (it neither supplies nor consumes).
#
# Tissue is called hypoxic below P_hypoxia and necrotic below P_necrosis. These are labels put on
# the oxygen field: the model has no cells, so nothing dies or moves here, and a low oxygen level
# is taken to mean eventual necrosis without any timing.
#
# The parameters and where they come from are in refs/step3_notes.md.

"Parameters of the oxygen model. Pressures in mmHg, lengths in m, time in s, amounts in mol."
Base.@kwdef struct OxygenTissue
    D::Float64 = 1.75e-9          # oxygen diffusivity in tumor tissue, m^2/s
    alpha::Float64 = 1.06e-3      # oxygen solubility, mol/(m^3 mmHg)
    M0::Float64 = 7.4e-3          # largest consumption rate, mol/(m^3 s)
    Pm::Float64 = 2.5             # pressure of half-maximal consumption, mmHg (0 = zero order)
    P_blood::Float64 = 60.0       # pressure at the wall of an open vessel, mmHg
    P_hypoxia::Float64 = 7.0      # tissue below this is called hypoxic, mmHg
    P_necrosis::Float64 = 0.7     # tissue below this is called necrotic, mmHg
end

"Krogh diffusion coefficient K = D * alpha, mol/(m s mmHg)."
krogh_coefficient(p::OxygenTissue) = p.D * p.alpha

"Oxygen consumption (mol/(m^3 s)) at pressure `P` (mmHg)."
consumption(p::OxygenTissue, P::Real) = p.Pm > 0 ? p.M0 * P / (P + p.Pm) : (P > 0 ? p.M0 : 0.0)

"""
A vessel where it crosses the tissue slice: centre `(x, y)` and `radius` in m. An `open` vessel
supplies oxygen. `shear` (wall shear rate, 1/s) and `tf_length` (length of wall that exposes
tissue factor, m; 0 for none) are what the clot rule of Step 2 needs.
"""
Base.@kwdef struct MicroVessel
    x::Float64
    y::Float64
    radius::Float64 = 10e-6
    open::Bool = true
    shear::Float64 = 77.0
    tf_length::Float64 = 0.0
end

"A copy of vessel `v` with `open` set as given."
with_open(v::MicroVessel, open::Bool) =
    MicroVessel(x = v.x, y = v.y, radius = v.radius, open = open, shear = v.shear, tf_length = v.tf_length)

"A rectangular slice of tissue, `Lx` by `Ly` (m), on square cells of side `h`."
struct TissueSlice
    Lx::Float64
    Ly::Float64
    h::Float64
    nx::Int
    ny::Int
end

function TissueSlice(Lx::Real, Ly::Real; h::Real = 2e-6)
    (Lx > 0 && Ly > 0 && h > 0) || throw(ArgumentError("TissueSlice: Lx, Ly and h must be positive"))
    nx = round(Int, Lx / h)
    ny = round(Int, Ly / h)
    (nx >= 3 && ny >= 3) || throw(ArgumentError("TissueSlice: the slice needs at least 3 cells each way"))
    (isapprox(nx * h, Lx; rtol = 1e-9) && isapprox(ny * h, Ly; rtol = 1e-9)) ||
        throw(ArgumentError("TissueSlice: Lx and Ly must be whole multiples of h"))
    TissueSlice(Float64(Lx), Float64(Ly), Float64(h), nx, ny)
end

"x coordinates of the cell centres (m)."
xcenters(s::TissueSlice) = [(i - 0.5) * s.h for i in 1:s.nx]
"y coordinates of the cell centres (m)."
ycenters(s::TissueSlice) = [(j - 0.5) * s.h for j in 1:s.ny]

"The cells whose centre lies inside vessel `v`."
function vessel_cells(s::TissueSlice, v::MicroVessel)
    m = falses(s.nx, s.ny)
    r2 = v.radius^2
    for j in 1:s.ny, i in 1:s.nx
        dx = (i - 0.5) * s.h - v.x
        dy = (j - 0.5) * s.h - v.y
        m[i, j] = dx * dx + dy * dy <= r2
    end
    m
end

"""
    oxygen_field(p, slice, vessels; domain = nothing, fixed = nothing, tol = 1e-9,
                 maxiter = 200_000, omega = nothing) -> NamedTuple

Steady oxygen pressure on the slice. Open vessels hold `p.P_blood`; closed vessels are inert.
`domain` (a Bool matrix) limits the tissue to part of the slice, with no flux across its edge;
`fixed` marks extra cells held at `p.P_blood` (used by the tests). The equations are solved by
red-black successive over-relaxation; each cell update solves that cell's equation exactly, so
P never goes negative. The scheme is a finite-volume one: a vessel is the set of cells whose
centres it covers, and its wall lies on the faces of those cells. Iteration stops when no cell changes by more than `tol` (mmHg) in a sweep.

Returns `(P, iterations, converged, change, supply, demand, source, inert, tissue)`:
`P` in mmHg (NaN outside `domain`), `supply` the oxygen leaving the vessels and `demand` the
oxygen consumed, both in mol/(m s) per unit depth of slice (equal once converged), and Bool
matrices for the supplying cells, the inert cells and the consuming tissue.
"""
function oxygen_field(p::OxygenTissue, s::TissueSlice, vessels::AbstractVector{MicroVessel};
                      domain::Union{AbstractMatrix{Bool},Nothing} = nothing,
                      fixed::Union{AbstractMatrix{Bool},Nothing} = nothing,
                      tol::Real = 1e-9, maxiter::Integer = 200_000,
                      omega::Union{Real,Nothing} = nothing)
    nx, ny, h = s.nx, s.ny, s.h
    indomain = domain === nothing ? trues(nx, ny) : BitMatrix(domain)
    size(indomain) == (nx, ny) || throw(ArgumentError("oxygen_field: domain must be $(nx) by $(ny)"))
    source = fixed === nothing ? falses(nx, ny) : BitMatrix(fixed)
    size(source) == (nx, ny) || throw(ArgumentError("oxygen_field: fixed must be $(nx) by $(ny)"))
    inert = falses(nx, ny)
    for v in vessels
        cells = vessel_cells(s, v)
        any(cells) || error("oxygen_field: a vessel of radius $(v.radius) m covers no grid cell; refine h")
        v.open ? (source .|= cells) : (inert .|= cells)
    end
    source .&= indomain
    inert .&= indomain .& .!source
    tissue = indomain .& .!source .& .!inert

    K = krogh_coefficient(p)
    c = p.M0 / K * h^2                      # consumption term of one cell, mmHg
    w = omega === nothing ? min(1.97, 2 / (1 + sin(pi / max(nx, ny)))) : Float64(omega)
    0 < w < 2 || throw(ArgumentError("oxygen_field: omega must lie between 0 and 2"))

    P = zeros(nx, ny)
    P[source] .= p.P_blood
    any(source) && (P[tissue .| inert] .= 0.5 * p.P_blood)     # starting guess

    change = Inf
    iterations = 0
    converged = !any(source)                # with no supply the answer is P = 0 everywhere
    while !converged && iterations < maxiter
        iterations += 1
        change = 0.0
        for color in 0:1
            @inbounds for j in 1:ny, i in 1:nx
                ((i + j) & 1) == color || continue
                (indomain[i, j] && !source[i, j]) || continue
                # each neighbour counts once; a supplying neighbour counts twice, because the
                # vessel wall is on the shared face, half a cell from this cell's centre
                S = 0.0
                n = 0.0
                if i > 1 && indomain[i - 1, j]
                    wt = source[i - 1, j] ? 2.0 : 1.0
                    S += wt * P[i - 1, j]; n += wt
                end
                if i < nx && indomain[i + 1, j]
                    wt = source[i + 1, j] ? 2.0 : 1.0
                    S += wt * P[i + 1, j]; n += wt
                end
                if j > 1 && indomain[i, j - 1]
                    wt = source[i, j - 1] ? 2.0 : 1.0
                    S += wt * P[i, j - 1]; n += wt
                end
                if j < ny && indomain[i, j + 1]
                    wt = source[i, j + 1] ? 2.0 : 1.0
                    S += wt * P[i, j + 1]; n += wt
                end
                old = P[i, j]
                if n == 0
                    target = 0.0
                elseif !tissue[i, j]
                    target = S / n                                   # inert: Laplace's equation
                elseif p.Pm > 0
                    # n*P + c*P/(P + Pm) = S, the positive root
                    b = n * p.Pm + c - S
                    target = (-b + sqrt(b * b + 4 * n * S * p.Pm)) / (2 * n)
                else
                    target = max(0.0, (S - c) / n)                    # zero order, held at 0
                end
                new = max(0.0, old + w * (target - old))
                P[i, j] = new
                d = abs(new - old)
                d > change && (change = d)
            end
        end
        converged = change <= tol
    end

    supply = 0.0
    demand = 0.0
    @inbounds for j in 1:ny, i in 1:nx
        if tissue[i, j]
            demand += consumption(p, P[i, j]) * h^2
        end
        if source[i, j]
            # flux through a wall face: K * (difference) / (h/2) * h = 2 K * (difference)
            i > 1 && indomain[i - 1, j] && !source[i - 1, j] && (supply += 2 * K * (P[i, j] - P[i - 1, j]))
            i < nx && indomain[i + 1, j] && !source[i + 1, j] && (supply += 2 * K * (P[i, j] - P[i + 1, j]))
            j > 1 && indomain[i, j - 1] && !source[i, j - 1] && (supply += 2 * K * (P[i, j] - P[i, j - 1]))
            j < ny && indomain[i, j + 1] && !source[i, j + 1] && (supply += 2 * K * (P[i, j] - P[i, j + 1]))
        end
    end
    P[.!indomain] .= NaN
    (P = P, iterations = iterations, converged = converged, change = change, supply = supply,
     demand = demand, source = source, inert = inert, tissue = tissue)
end

"""
    tissue_state(p, slice, field) -> NamedTuple

Label the tissue of an `oxygen_field` result: `necrotic` where P < p.P_necrosis, `hypoxic` where
p.P_necrosis <= P < p.P_hypoxia, `normoxic` elsewhere (Bool matrices), with the three areas (m^2),
the tissue area, the three fractions of the tissue, and the lowest tissue pressure. Vessel lumens
are not tissue.
"""
function tissue_state(p::OxygenTissue, s::TissueSlice, field)
    P = field.P
    tissue = field.tissue
    necrotic = tissue .& (P .< p.P_necrosis)
    hypoxic = tissue .& .!necrotic .& (P .< p.P_hypoxia)
    normoxic = tissue .& .!necrotic .& .!hypoxic
    a = s.h^2
    nt = count(tissue)
    (necrotic = necrotic, hypoxic = hypoxic, normoxic = normoxic,
     area_necrotic = count(necrotic) * a, area_hypoxic = count(hypoxic) * a, area_normoxic = count(normoxic) * a,
     area_tissue = nt * a,
     frac_necrotic = count(necrotic) / max(nt, 1), frac_hypoxic = count(hypoxic) / max(nt, 1),
     frac_normoxic = count(normoxic) / max(nt, 1),
     P_min = nt > 0 ? minimum(P[tissue]) : NaN)
end

# ---------------------------------------------------------------------------------------
# Analytical and one-dimensional references, used to check the solver
# ---------------------------------------------------------------------------------------

"""
    krogh_profile(p, r; Rc, Rt)

Krogh's cylinder with zero-order consumption: the pressure at radius `r` around a vessel of
radius `Rc` that supplies a tissue cylinder of radius `Rt` (no flux at `Rt`):

    P(r) = P_blood + (q/4) (r^2 - Rc^2) - (q Rt^2 / 2) ln(r / Rc),     q = M0 / K

It applies while P stays positive out to `Rt`, that is for `Rt <= krogh_supply_radius(p; Rc)`.
"""
function krogh_profile(p::OxygenTissue, r::Real; Rc::Real, Rt::Real)
    q = p.M0 / krogh_coefficient(p)
    p.P_blood + q / 4 * (r^2 - Rc^2) - q * Rt^2 / 2 * log(r / Rc)
end

"""
    krogh_supply_radius(p; Rc)

The largest radius a single vessel of radius `Rc` can keep supplied when consumption is zero
order: the radius R at which both P and its slope reach zero, the root of

    (R^2 / 2) ln(R / Rc) - (R^2 - Rc^2) / 4 = P_blood * K / M0
"""
function krogh_supply_radius(p::OxygenTissue; Rc::Real)
    target = p.P_blood * krogh_coefficient(p) / p.M0
    f(R) = R^2 / 2 * log(R / Rc) - (R^2 - Rc^2) / 4 - target
    lo = float(Rc)
    hi = 2 * float(Rc)
    while f(hi) < 0
        hi *= 2
        hi < 1.0 || error("krogh_supply_radius: no root below 1 m")
    end
    for _ in 1:200
        mid = (lo + hi) / 2
        f(mid) < 0 ? (lo = mid) : (hi = mid)
    end
    (lo + hi) / 2
end

"""
    radial_profile(p; Rc, Rt, n = 2000) -> (r, P)

The same cylinder solved in one dimension (radius only) on `n` rings, for either kind of
consumption: an independent check of the two-dimensional solver. Newton's method on a
finite-volume discretisation; the linear systems are tridiagonal. With zero-order consumption
the supply must reach `Rt` (see `krogh_supply_radius`).
"""
function radial_profile(p::OxygenTissue; Rc::Real, Rt::Real, n::Integer = 2000)
    Rt > Rc || throw(ArgumentError("radial_profile: Rt must exceed Rc"))
    dr = (Rt - Rc) / n
    r = [Rc + (i - 0.5) * dr for i in 1:n]
    rf = [Rc + i * dr for i in 0:n]              # ring faces; rf[1] = Rc, rf[end] = Rt
    q = p.M0 / krogh_coefficient(p)
    f(P) = p.Pm > 0 ? P / (P + p.Pm) : 1.0
    df(P) = p.Pm > 0 ? p.Pm / (P + p.Pm)^2 : 0.0
    P = fill(p.P_blood, n)
    for _ in 1:100
        dl = zeros(n - 1); d = zeros(n); du = zeros(n - 1); res = zeros(n)
        for i in 1:n
            win = i == 1 ? rf[1] / (dr / 2) : rf[i] / dr          # inner face (half a cell to the wall for i = 1)
            wout = i == n ? 0.0 : rf[i + 1] / dr                  # outer face (no flux at Rt)
            Pin = i == 1 ? p.P_blood : P[i - 1]
            Pout = i == n ? P[i] : P[i + 1]
            res[i] = wout * (Pout - P[i]) - win * (P[i] - Pin) - q * r[i] * dr * f(P[i])
            d[i] = -wout - win - q * r[i] * dr * df(P[i])
            i > 1 && (dl[i - 1] = win)
            i < n && (du[i] = wout)
        end
        step = Tridiagonal(dl, d, du) \ (-res)
        Pnew = max.(P .+ step, 0.0)                 # a pressure cannot be negative
        moved = maximum(abs.(Pnew .- P))
        P = Pnew
        moved < 1e-12 * p.P_blood && break
    end
    (r, P)
end

# ---------------------------------------------------------------------------------------
# A regular arrangement of vessels, for demonstrations
# ---------------------------------------------------------------------------------------

"""
    hex_vessels(spacing; rings = 2, radius = 10e-6, shear = 77.0, h = 2e-6)
        -> (slice, vessels, domain)

Vessels on a triangular lattice with nearest-neighbour distance `spacing`: one at the centre
(the first in the list) and `rings` rings around it (7 vessels for one ring, 19 for two). The
tissue `domain` is the union of the hexagonal territories of these vessels, so that with every
vessel open each one supplies exactly its own hexagon, as in an endless array.
"""
function hex_vessels(spacing::Real; rings::Integer = 2, radius::Real = 10e-6, shear::Real = 77.0, h::Real = 2e-6)
    rings >= 1 || throw(ArgumentError("hex_vessels: rings must be at least 1"))
    hexdist(a, b) = max(abs(a), abs(b), abs(a + b))
    pos(a, b) = (spacing * (a + b / 2), spacing * b * sqrt(3) / 2)
    half = ceil((rings * spacing + spacing / sqrt(3) + 2 * h) / h) * h
    s = TissueSlice(2 * half, 2 * half; h = h)
    inside = Tuple{Int,Int}[]
    for d in 0:rings, a in -rings:rings, b in -rings:rings          # centre first, then ring by ring
        hexdist(a, b) == d && push!(inside, (a, b))
    end
    vessels = [MicroVessel(x = half + pos(a, b)[1], y = half + pos(a, b)[2], radius = radius, shear = shear) for (a, b) in inside]
    near = [(a, b) for a in -(rings + 1):(rings + 1) for b in -(rings + 1):(rings + 1) if hexdist(a, b) <= rings + 1]
    domain = falses(s.nx, s.ny)
    for j in 1:s.ny, i in 1:s.nx
        x = (i - 0.5) * h - half
        y = (j - 0.5) * h - half
        best = Inf
        bestd = 0
        for (a, b) in near
            px, py = pos(a, b)
            d2 = (x - px)^2 + (y - py)^2
            if d2 < best
                best = d2
                bestd = hexdist(a, b)
            end
        end
        domain[i, j] = bestd <= rings
    end
    (slice = s, vessels = vessels, domain = domain)
end

# ---------------------------------------------------------------------------------------
# The chain from tissue factor to necrosis, in its crudest form
# ---------------------------------------------------------------------------------------

"""
    coagulation_starts(clot, v; kw...) -> Bool

Step 2's answer for vessel `v`: does a wall patch of length `v.tf_length` start coagulation at
the wall shear rate `v.shear`? The surface model is run in a plane channel as tall as the vessel
is wide, on at least 20 rows of cells. A vessel that exposes no tissue factor never starts.
Keywords go to `switches_on`.
"""
coagulation_starts(clot::SurfaceClotting, v::MicroVessel; kw...) =
    v.tf_length > 0 && switches_on(clot, v.tf_length, v.shear; H = 2 * v.radius, dy = min(2e-6, v.radius / 10), kw...)

"""
    apply_clot_rule(clot, vessels; kw...) -> (vessels, started)

Close every open vessel in which coagulation starts. Treating the start of coagulation as a
blocked vessel is an assumption: nothing in the model grows a clot or narrows a vessel.
"""
function apply_clot_rule(clot::SurfaceClotting, vessels::AbstractVector{MicroVessel}; kw...)
    started = [v.open && coagulation_starts(clot, v; kw...) for v in vessels]
    ([st ? with_open(v, false) : v for (v, st) in zip(vessels, started)], started)
end
