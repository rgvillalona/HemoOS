# Large vessel networks: the flow solved iteratively, and the tissue left without oxygen counted by
# distance, so that the rule of step 2 and the cascade of step 7 can run on a network the size of a
# whole tumour.
#
# `network_flow` solves for the node pressures with a dense matrix, which is exact and fast for a few
# hundred nodes and impossible for a million. `network_flow_cg` solves the same equations (the flows
# into every inner node add up to zero) by the conjugate-gradient method with a diagonal
# preconditioner, storing only the segments. The matrix is the weighted graph Laplacian of the open
# network with the inlet and outlet pressures held, which is symmetric and positive definite on every
# part of the network joined to a held node, so the method converges. It returns what
# `network_flow` returns, plus the number of iterations and the final relative residual.
#
# `anoxic_share_3d` counts, among points spread through a box, those farther than a given distance
# from every vessel segment that still carries blood. For one straight vessel that is exact where the
# oxygen field is the Krogh cylinder's: tissue beyond the supply radius has no oxygen. Where vessels
# lie closer together than twice that radius their supplies overlap and the count overstates the
# anoxic tissue (scripts/aps_necrosis.jl tests the same rule against the oxygen solver of step 3 in two
# dimensions; scripts/aps_scale.jl sets it beside the coarse oxygen grid in three).

"""
    network_flow_cg(net; open = trues(nsegments(net)), dp = 1.0, viscosity = 1.0, tol = 1e-12,
                    p_start = nothing, maxiter = 100_000) -> NamedTuple

The flow through the open segments of the network, as `network_flow` (one viscosity, or one per
segment), solved by preconditioned
conjugate gradients instead of a dense factorisation. `p_start` (one pressure per node, Pa, for
example the pressures of an earlier solve; NaN entries are ignored) is the starting guess. The
iteration stops when the residual is below `tol` times the right-hand side (both in the 2-norm).

Returns `pressure`, `flow`, `shear`, `total`, `outflow`, `joined` and `imbalance` as
`network_flow` does, and `iterations` and `residual`: the final relative residual, computed afresh
from the pressures (not the one the iteration updates). It is at most `tol`, or a little above where
rounding stops the iteration; above 100 `tol` the function throws.
"""
function network_flow_cg(net::VesselNetwork; open::AbstractVector{Bool} = trues(nsegments(net)), dp::Real = 1.0,
                         viscosity::Union{Real,AbstractVector{<:Real}} = 1.0,
                         tol::Real = 1e-12, p_start::Union{AbstractVector{<:Real},Nothing} = nothing, maxiter::Integer = 100_000)
    nn = nnodes(net); ns = nsegments(net)
    length(open) == ns || throw(ArgumentError("network_flow_cg: one open flag per segment is needed"))
    mu = segment_viscosity(viscosity, ns, "network_flow_cg")
    p_start === nothing || length(p_start) == nn || throw(ArgumentError("network_flow_cg: p_start needs one pressure per node"))
    g = [open[e] ? pi * net.diam[e]^4 / (128 * mu[e] * net.len[e]) : 0.0 for e in 1:ns]
    # nodes joined to a held node through open segments (compressed adjacency of the open network)
    deg = zeros(Int, nn)
    for e in 1:ns
        open[e] || continue
        deg[net.from[e]] += 1; deg[net.to[e]] += 1
    end
    first = Vector{Int}(undef, nn + 1); first[1] = 1
    for k in 1:nn
        first[k + 1] = first[k] + deg[k]
    end
    nbr = Vector{Int}(undef, first[end] - 1); seg = similar(nbr); fill_at = copy(first)
    for e in 1:ns
        open[e] || continue
        a, b = net.from[e], net.to[e]
        nbr[fill_at[a]] = b; seg[fill_at[a]] = e; fill_at[a] += 1
        nbr[fill_at[b]] = a; seg[fill_at[b]] = e; fill_at[b] += 1
    end
    held = falses(nn); held[net.inlets] .= true; held[net.outlets] .= true
    joined = copy(held)
    stack = findall(held)
    while !isempty(stack)
        k = pop!(stack)
        for j in first[k]:first[k + 1] - 1
            m = nbr[j]
            joined[m] || (joined[m] = true; push!(stack, m))
        end
    end
    p = fill(NaN, nn)
    p[net.inlets] .= dp; p[net.outlets] .= 0.0
    inner = [k for k in 1:nn if joined[k] && !held[k]]
    iterations = 0; residual = 0.0
    if !isempty(inner)
        ni = length(inner)
        idx = zeros(Int, nn); idx[inner] .= 1:ni
        gmax = maximum(g)
        # the matrix on the inner nodes in compressed rows (off-diagonal entries only) and its diagonal
        rowptr = Vector{Int}(undef, ni + 1); rowptr[1] = 1
        for (ii, k) in enumerate(inner)
            c = 0
            for j in first[k]:first[k + 1] - 1
                idx[nbr[j]] > 0 && (c += 1)
            end
            rowptr[ii + 1] = rowptr[ii] + c
        end
        col = Vector{Int}(undef, rowptr[end] - 1); val = Vector{Float64}(undef, rowptr[end] - 1)
        diag = zeros(ni); rhs = zeros(ni)
        for (ii, k) in enumerate(inner)
            at = rowptr[ii]
            for j in first[k]:first[k + 1] - 1
                w = g[seg[j]] / gmax
                diag[ii] += w
                m = nbr[j]
                if idx[m] > 0
                    col[at] = idx[m]; val[at] = -w; at += 1
                else
                    rhs[ii] += w * p[m]                                   # a held neighbour: its pressure is known
                end
            end
        end
        x = zeros(ni)
        if p_start !== nothing
            for (ii, k) in enumerate(inner)
                v = p_start[k]
                x[ii] = isfinite(v) ? Float64(v) : 0.5 * dp
            end
        else
            fill!(x, 0.5 * dp)
        end
        iterations, residual = _pcg!(x, rowptr, col, val, diag, rhs, Float64(tol), Int(maxiter))
        residual <= 100 * tol || throw(ErrorException("network_flow_cg: no convergence after $(iterations) iterations (relative residual $(residual))"))
        p[inner] .= x
    end
    qf = zeros(ns)
    for e in 1:ns
        (open[e] && joined[net.from[e]]) && (qf[e] = g[e] * (p[net.from[e]] - p[net.to[e]]))
    end
    net_out = zeros(nn)                                                   # what leaves every node through its open segments
    for e in 1:ns
        open[e] || continue
        net_out[net.from[e]] += qf[e]; net_out[net.to[e]] -= qf[e]
    end
    total = sum(net_out[k] for k in net.inlets)
    outflow = -sum(net_out[k] for k in net.outlets)
    qmax = maximum(abs, qf)
    imbalance = (isempty(inner) || qmax == 0) ? 0.0 : maximum(abs(net_out[k]) for k in inner) / qmax
    shear = [32 * abs(qf[e]) / (pi * net.diam[e]^3) for e in 1:ns]
    (pressure = p, flow = qf, shear = shear, total = total, outflow = outflow, joined = joined, imbalance = imbalance,
     iterations = iterations, residual = residual)
end

# y = A x for the inner-node matrix (diagonal plus compressed off-diagonal rows)
function _matvec!(y::Vector{Float64}, rowptr::Vector{Int}, col::Vector{Int}, val::Vector{Float64}, diag::Vector{Float64}, x::Vector{Float64})
    @inbounds for i in eachindex(diag)
        s = diag[i] * x[i]
        for j in rowptr[i]:rowptr[i + 1] - 1
            s += val[j] * x[col[j]]
        end
        y[i] = s
    end
    y
end

# preconditioned conjugate gradients (diagonal preconditioner), in place on x; returns (iterations, relative residual)
# The residual that the iteration updates can drift from the true residual b - A x, most when the
# start is far from the solution. So after it stops, the true residual is computed (the first thing a
# new pass does) and the iteration restarts from x if it is above `tol`, at most three times. The
# residual returned is the true one, or that of the last pass.
function _pcg!(x::Vector{Float64}, rowptr::Vector{Int}, col::Vector{Int}, val::Vector{Float64}, diag::Vector{Float64}, rhs::Vector{Float64},
               tol::Float64, maxiter::Int)
    it, residual = _pcg_pass!(x, rowptr, col, val, diag, rhs, tol, maxiter)
    for _ in 1:3
        more, residual = _pcg_pass!(x, rowptr, col, val, diag, rhs, tol, maxiter - it)
        it += more
        more == 0 && break
    end
    (it, residual)
end
function _pcg_pass!(x::Vector{Float64}, rowptr::Vector{Int}, col::Vector{Int}, val::Vector{Float64}, diag::Vector{Float64}, rhs::Vector{Float64},
                    tol::Float64, maxiter::Int)
    n = length(x)
    r = similar(x); z = similar(x); d = similar(x); Ad = similar(x)
    _matvec!(Ad, rowptr, col, val, diag, x)
    bnorm2 = 0.0; rr = 0.0; rz = 0.0
    @inbounds for i in 1:n
        r[i] = rhs[i] - Ad[i]
        z[i] = r[i] / diag[i]
        d[i] = z[i]
        bnorm2 += rhs[i]^2; rr += r[i]^2; rz += r[i] * z[i]
    end
    bnorm = bnorm2 > 0 ? sqrt(bnorm2) : 1.0
    residual = sqrt(rr) / bnorm
    it = 0
    while residual > tol && it < maxiter
        _matvec!(Ad, rowptr, col, val, diag, d)
        dAd = 0.0
        @inbounds for i in 1:n
            dAd += d[i] * Ad[i]
        end
        alpha = rz / dAd
        rr = 0.0
        @inbounds for i in 1:n
            x[i] += alpha * d[i]; r[i] -= alpha * Ad[i]; rr += r[i]^2
        end
        it += 1
        residual = sqrt(rr) / bnorm
        residual <= tol && break
        rz_new = 0.0
        @inbounds for i in 1:n
            z[i] = r[i] / diag[i]; rz_new += r[i] * z[i]
        end
        beta = rz_new / rz
        rz = rz_new
        @inbounds for i in 1:n
            d[i] = z[i] + beta * d[i]
        end
    end
    (it, residual)
end

"""
    anoxic_share_3d(net, z, perfused; reach, box, npoints = 200_000, seed = 1, longest = Inf) -> NamedTuple

The share of the box farther than `reach` (m) from the axis of every perfused segment, estimated from
`npoints` points drawn uniformly in `box = ((x0, x1), (y0, y1), (z0, z1))` (m). It is a share of the
box's volume: points inside vessel lumens are counted too (in the lattices of scripts/aps_scale.jl the
lumens fill about 2% of the box). A segment is the
straight line between its two nodes, at `(net.x, net.y, z)`; `perfused` is a Bool per segment.
Segments longer than `longest` in these coordinates are left out (the segments that close a periodic
lattice across the flow are drawn across the whole lattice and are not where they lie). A uniform
grid of cells of side `reach` finds the segments near a point. Returns `share` (0 to 1), its binomial
standard error `se`, and the number of points `n`.
"""
function anoxic_share_3d(net::VesselNetwork, z::AbstractVector{<:Real}, perfused::AbstractVector{Bool}; reach::Real,
                         box, npoints::Integer = 200_000, seed::Integer = 1, longest::Real = Inf)
    length(z) == nnodes(net) || throw(ArgumentError("anoxic_share_3d: one z per node is needed"))
    length(perfused) == nsegments(net) || throw(ArgumentError("anoxic_share_3d: one perfused flag per segment is needed"))
    (reach > 0 && npoints >= 1) || throw(ArgumentError("anoxic_share_3d: reach and npoints must be positive"))
    (x0, x1), (y0, y1), (z0, z1) = box
    (x1 > x0 && y1 > y0 && z1 > z0) || throw(ArgumentError("anoxic_share_3d: the box is empty"))
    # the segments that count, binned by every grid cell their bounding box touches (cells of side reach)
    segs = [e for e in 1:nsegments(net) if perfused[e] &&
            sqrt((net.x[net.from[e]] - net.x[net.to[e]])^2 + (net.y[net.from[e]] - net.y[net.to[e]])^2 + (z[net.from[e]] - z[net.to[e]])^2) <= longest]
    c = Float64(reach)
    cellof(v, lo) = floor(Int, (v - lo) / c)
    bins = Dict{NTuple{3,Int},Vector{Int}}()
    for e in segs
        a, b = net.from[e], net.to[e]
        for i in cellof(min(net.x[a], net.x[b]), x0):cellof(max(net.x[a], net.x[b]), x0),
            j in cellof(min(net.y[a], net.y[b]), y0):cellof(max(net.y[a], net.y[b]), y0),
            k in cellof(min(z[a], z[b]), z0):cellof(max(z[a], z[b]), z0)
            push!(get!(bins, (i, j, k), Int[]), e)
        end
    end
    g = _StatGen(UInt64(seed))
    for _ in 1:20
        _uniform!(g)
    end
    r2 = c^2
    anoxic = 0
    for _ in 1:npoints
        px = x0 + (x1 - x0) * _uniform!(g); py = y0 + (y1 - y0) * _uniform!(g); pz = z0 + (z1 - z0) * _uniform!(g)
        ci, cj, ck = cellof(px, x0), cellof(py, y0), cellof(pz, z0)
        supplied = false
        for di in -1:1, dj in -1:1, dk in -1:1
            list = get(bins, (ci + di, cj + dj, ck + dk), nothing)
            list === nothing && continue
            for e in list
                a, b = net.from[e], net.to[e]
                ax, ay, az = net.x[a], net.y[a], z[a]
                dx, dy, dz = net.x[b] - ax, net.y[b] - ay, z[b] - az
                L2 = dx^2 + dy^2 + dz^2
                t = L2 > 0 ? clamp(((px - ax) * dx + (py - ay) * dy + (pz - az) * dz) / L2, 0.0, 1.0) : 0.0
                if (px - ax - t * dx)^2 + (py - ay - t * dy)^2 + (pz - az - t * dz)^2 <= r2
                    supplied = true
                    break
                end
            end
            supplied && break
        end
        supplied || (anoxic += 1)
    end
    share = anoxic / npoints
    (share = share, se = sqrt(share * (1 - share) / npoints), n = npoints)
end
