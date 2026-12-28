# An independent steady-state oxygen solver for a slice of tissue around vessels.
# Written for the 78 um prediction; uses only Julia's standard library and no file of HemoOS.
#
# Physics reproduced (taken down from the model description, not from its solver):
#   K * laplace(P) = M0 * P / (P + Pm)     in tissue             (Michaelis-Menten, Pm = 2.5 mmHg)
#   P = P_blood                             in an open vessel (disc of radius 10 um)
#   laplace(P) = 0                          in a blocked vessel's lumen (inert: no supply, no use)
#   no flux                                 across the outer edge of the tissue
#   tissue = union of the hexagonal territories of the vessels of a triangular lattice
#   necrotic: P < 0.7 mmHg; hypoxic: 0.7 <= P < 7 mmHg; lumens are not tissue;
#   scored tissue: the territories (nearest-vessel cells) of the centre vessel and two rings (19).
#
# Numerical method (mine): cell-centred finite volumes on square cells of side h, a vessel being the
# cells whose centres its disc covers, wall on the cell faces. The nonlinear system is solved by
# Newton's method started from P = 0 (a sub-solution, so the iterates rise monotonically and never
# go negative), each linear system by sparse Cholesky factorisation (CHOLMOD). No relaxation sweeps.

using SparseArrays, LinearAlgebra, Printf, Random

const um = 1e-6

struct Tissue
    K::Float64      # Krogh coefficient D*alpha, mol/(m s mmHg)
    M0::Float64     # mol/(m^3 s)
    Pm::Float64     # mmHg
    Pb::Float64     # mmHg at the wall of an open vessel
    Phyp::Float64
    Pnec::Float64
end
default_set() = Tissue(1.75e-9 * 1.06e-3, 7.4e-3, 2.5, 60.0, 7.0, 0.7)
measured_set() = Tissue(1.75e-9 * 1.06e-3, 10.7 * 1.06e-3, 2.5, 26.0, 7.0, 0.7)
tissue_named(s) = s == "measured" ? measured_set() : default_set()

hexdist(a, b) = max(abs(a), abs(b), abs(a + b))

struct Geom
    spacing::Float64
    rings::Int
    radius::Float64
    h::Float64
    half::Float64
    nx::Int
    ny::Int
    ab::Vector{Tuple{Int,Int}}
    vx::Vector{Float64}
    vy::Vector{Float64}
    ring::Vector{Int}
    domain::BitMatrix
    owner::Matrix{Int}
    lumen::Matrix{Int}              # index of the vessel whose disc covers the cell, 0 for none
    inner::BitVector
    nbrs::Vector{Vector{Int}}
end

"Triangular lattice: centre and `rings` rings; tissue = union of the vessels' hexagons."
function build_geom(spacing; rings = 4, radius = 10e-6, h = 2e-6)
    pos(a, b) = (spacing * (a + b / 2), spacing * b * sqrt(3) / 2)
    half = ceil((rings * spacing + spacing / sqrt(3) + 2 * h) / h) * h
    nx = round(Int, 2 * half / h); ny = nx
    ab = Tuple{Int,Int}[]
    for d in 0:rings, a in -rings:rings, b in -rings:rings
        hexdist(a, b) == d && push!(ab, (a, b))
    end
    nv = length(ab)
    vx = [half + pos(a, b)[1] for (a, b) in ab]
    vy = [half + pos(a, b)[2] for (a, b) in ab]
    ring = [hexdist(a, b) for (a, b) in ab]
    near = [(a, b) for a in -(rings + 1):(rings + 1) for b in -(rings + 1):(rings + 1) if hexdist(a, b) <= rings + 1]
    domain = falses(nx, ny)
    for j in 1:ny, i in 1:nx
        x = (i - 0.5) * h - half
        y = (j - 0.5) * h - half
        best = Inf; bestd = 0
        for (a, b) in near
            px, py = pos(a, b)
            d2 = (x - px)^2 + (y - py)^2
            if d2 < best
                best = d2; bestd = hexdist(a, b)
            end
        end
        domain[i, j] = bestd <= rings
    end
    owner = zeros(Int, nx, ny)
    lumen = zeros(Int, nx, ny)
    r2 = radius^2
    for j in 1:ny, i in 1:nx
        domain[i, j] || continue
        x = (i - 0.5) * h; y = (j - 0.5) * h
        best = Inf
        for k in 1:nv
            d2 = (x - vx[k])^2 + (y - vy[k])^2
            if d2 < best
                best = d2; owner[i, j] = k
            end
        end
    end
    for k in 1:nv, j in 1:ny, i in 1:nx
        dx = (i - 0.5) * h - vx[k]; dy = (j - 0.5) * h - vy[k]
        if dx * dx + dy * dy <= r2 && domain[i, j]
            lumen[i, j] = k
        end
    end
    inner = BitVector([hypot(vx[k] - vx[1], vy[k] - vy[1]) <= 2.05 * spacing for k in 1:nv])
    nbrs = [[k for k in 1:nv if k != m && hypot(vx[k] - vx[m], vy[k] - vy[m]) < 1.2 * spacing] for m in 1:nv]
    Geom(spacing, rings, radius, h, half, nx, ny, ab, vx, vy, ring, domain, owner, lumen, inner, nbrs)
end

struct Solution
    P::Matrix{Float64}          # mmHg, NaN outside the tissue domain
    iterations::Int
    residual::Float64           # largest last Newton step, mmHg
    balance::Float64            # largest cell imbalance of the final field (checks the linear solves), mmHg
    necrotic::Float64           # share of the scored tissue
    hypoxic::Float64
    below_hyp::Float64          # share of the scored tissue below P_hypoxia (necrotic + hypoxic)
    territory::Vector{Float64}  # necrotic share of each vessel's territory
    terr_hyp::Vector{Float64}
    stray::Int                  # necrotic cells in territories of open vessels
    pmin_scored::Float64
    pmin_all::Float64
    seconds::Float64
end

"""
Solve for the set `blocked` of closed vessels. `P0` (optional) is a starting field that must lie at or
below the solution (e.g. the solution for a superset of blocked vessels).
"""
function solve(t::Tissue, g::Geom, blocked::AbstractVector{Bool}; P0 = nothing, tol = 1e-10, maxit = 200)
    t0 = time()
    nx, ny, h = g.nx, g.ny, g.h
    nv = length(g.vx)
    isopen(k) = k != 0 && !blocked[k]
    # unknowns: every cell of the domain that is not inside an open vessel
    idx = zeros(Int, nx, ny)
    n = 0
    @inbounds for j in 1:ny, i in 1:nx
        if g.domain[i, j] && !isopen(g.lumen[i, j])
            n += 1; idx[i, j] = n
        end
    end
    Pfull = fill(NaN, nx, ny)
    anyopen = !all(blocked)
    c = t.M0 / t.K * h^2
    I = Int[]; J = Int[]; V = Float64[]
    sizehint!(I, 5n); sizehint!(J, 5n); sizehint!(V, 5n)
    b = zeros(n)
    tis = zeros(n)                       # 1 for consuming tissue, 0 for an inert lumen
    @inbounds for j in 1:ny, i in 1:nx
        p = idx[i, j]
        p == 0 && continue
        tis[p] = g.lumen[i, j] == 0 ? 1.0 : 0.0
        diag = 0.0
        for (di, dj) in ((-1, 0), (1, 0), (0, -1), (0, 1))
            ii = i + di; jj = j + dj
            (1 <= ii <= nx && 1 <= jj <= ny) || continue
            g.domain[ii, jj] || continue
            q = idx[ii, jj]
            if q == 0                    # an open vessel: its wall is on the shared face, h/2 away
                diag += 2.0; b[p] += 2.0 * t.Pb
            else
                diag += 1.0
                push!(I, p); push!(J, q); push!(V, -1.0)
            end
        end
        push!(I, p); push!(J, p); push!(V, diag)
    end
    A = sparse(I, J, V, n, n)
    P = zeros(n)
    if P0 !== nothing
        @inbounds for j in 1:ny, i in 1:nx
            p = idx[i, j]
            p == 0 && continue
            v = P0[i, j]
            P[p] = isnan(v) ? 0.0 : min(v, t.Pb)
        end
    end
    its = 0; last = Inf
    if anyopen
        F = nothing
        while its < maxit
            its += 1
            fP = P ./ (P .+ t.Pm)
            dfP = t.Pm ./ (P .+ t.Pm) .^ 2
            G = A * P .+ c .* tis .* fP .- b
            Jm = A + spdiagm(0 => c .* tis .* dfP)
            F = F === nothing ? cholesky(Symmetric(Jm)) : cholesky!(F, Symmetric(Jm))
            d = F \ G
            P .-= d
            last = maximum(abs, d)
            @inbounds for p in 1:n
                P[p] < 0 && (P[p] = 0.0)
            end
            last < tol && break
        end
    else
        last = 0.0
    end
    balance = maximum(abs, A * P .+ c .* tis .* (P ./ (P .+ t.Pm)) .- b)
    @inbounds for j in 1:ny, i in 1:nx
        p = idx[i, j]
        if p != 0
            Pfull[i, j] = P[p]
        elseif g.domain[i, j]
            Pfull[i, j] = t.Pb
        end
    end
    # scoring
    nt = zeros(Int, nv); nn = zeros(Int, nv); nh = zeros(Int, nv)
    pmin_s = Inf; pmin_a = Inf
    @inbounds for j in 1:ny, i in 1:nx
        (g.domain[i, j] && g.lumen[i, j] == 0) || continue
        k = g.owner[i, j]
        v = Pfull[i, j]
        nt[k] += 1
        if v < t.Pnec
            nn[k] += 1
        elseif v < t.Phyp
            nh[k] += 1
        end
        v < pmin_a && (pmin_a = v)
        g.inner[k] && v < pmin_s && (pmin_s = v)
    end
    sn = sum(nn[g.inner]); sh = sum(nh[g.inner]); st = sum(nt[g.inner])
    Solution(Pfull, its, last, balance, sn / st, sh / st, (sn + sh) / st, nn ./ nt, nh ./ nt,
             sum(nn[.!BitVector(blocked)]), pmin_s, pmin_a, time() - t0)
end

"Vessel indices by lattice coordinates."
function vessel_at(g::Geom, a, b)
    k = findfirst(==((a, b)), g.ab)
    k === nothing && error("no vessel at ($a, $b)")
    k
end

"A blocked set from a list of vessel indices."
function blockset(g::Geom, ks)
    bl = falses(length(g.vx))
    for k in ks
        bl[k] = true
    end
    bl
end

# the six neighbours of the centre, in order round the hexagon (60 degrees apart)
const RING1 = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))

"""
One-dimensional check: a single open vessel in an endless Michaelis-Menten tissue. Returns the radius
(m) at which P falls to `level`. Finite volumes on rings out to `Rmax`, Newton, tridiagonal solves.
"""
function solo_reach(t::Tissue; Rc = 10e-6, Rmax = 600e-6, n = 60000, level = t.Pnec)
    dr = (Rmax - Rc) / n
    r = [Rc + (i - 0.5) * dr for i in 1:n]
    rf = [Rc + i * dr for i in 0:n]
    q = t.M0 / t.K
    P = zeros(n)
    for _ in 1:200
        dl = zeros(n - 1); d = zeros(n); du = zeros(n - 1); res = zeros(n)
        for i in 1:n
            win = i == 1 ? rf[1] / (dr / 2) : rf[i] / dr
            wout = i == n ? 0.0 : rf[i + 1] / dr
            Pin = i == 1 ? t.Pb : P[i - 1]
            Pout = i == n ? P[i] : P[i + 1]
            res[i] = wout * (Pout - P[i]) - win * (P[i] - Pin) - q * r[i] * dr * P[i] / (P[i] + t.Pm)
            d[i] = -wout - win - q * r[i] * dr * t.Pm / (P[i] + t.Pm)^2
            i > 1 && (dl[i - 1] = win)
            i < n && (du[i] = wout)
        end
        step = Tridiagonal(dl, d, du) \ (-res)
        P .= max.(P .+ step, 0.0)
        maximum(abs, step) < 1e-12 && break
    end
    i = findfirst(<(level), P)
    i === nothing && return (Inf, r, P)
    i == 1 && return (Rc, r, P)
    # linear interpolation between ring centres
    rr = r[i - 1] + (r[i] - r[i - 1]) * (P[i - 1] - level) / (P[i - 1] - P[i])
    (rr, r, P)
end

"Zero-order Krogh supply radius (root of the textbook condition), for reference."
function krogh_radius(t::Tissue; Rc = 10e-6)
    target = t.Pb * t.K / t.M0
    f(R) = R^2 / 2 * log(R / Rc) - (R^2 - Rc^2) / 4 - target
    lo = Rc; hi = 2Rc
    while f(hi) < 0
        hi *= 2
    end
    for _ in 1:200
        mid = (lo + hi) / 2
        f(mid) < 0 ? (lo = mid) : (hi = mid)
    end
    (lo + hi) / 2
end
