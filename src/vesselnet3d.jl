# Three-dimensional vessel networks, for the flow and the clot cascade only.
#
# Step 7 used a honeycomb in a plane. A honeycomb loses its last way through when about a third
# of its segments are taken out at random, and that number belongs to the plane: networks in
# three dimensions, and networks with more vessels at a junction, keep a way through for longer.
# The two networks here test whether the clot cascade of step 7 depends on that.
#
#   chain_lattice_network   three segments at every junction, as in the honeycomb, but joined in
#                           three dimensions (or, with turn = false, a stack of separate honeycombs
#                           built by the same code, as a control)
#   diamond_network         four segments at every junction (the diamond lattice)
#
# Both are periodic across the flow (no side edges) and are fed from one face and drained from
# the opposite one. `VesselNetwork` keeps only two coordinates; the flow and the cascade need only
# the segments, their widths and their lengths, which are passed explicitly, so the third
# coordinate is returned on its own. These networks cannot be laid on a tissue slice
# (`network_layout` needs a network drawn to scale in the plane).

"""
    chain_lattice_network(slabs, ny, nz; side = 200e-6, diameter = 20e-6, murray = true, turn = true)
        -> (net, stem, z, inner)

A network built on `slabs` slabs of nodes along the flow (x), each slab `ny` by `nz` nodes,
every segment `side` long (m). In each slab the "branch" segments join the nodes into rings:
along y in every slab with `turn = false`, along y and along z in alternate slabs with
`turn = true`. Every node also has one "stem" segment along x, to the next slab or from the one
before, so every node has three segments: two branches and one stem. Inlet nodes before the
first slab and outlet nodes after the last carry the stems that lead in and out.

Stems that alternate in direction along every ring leave only one pattern, and it splits the
lattice into separate networks that interleave without touching: two three-dimensional networks
with `turn = true`, `nz` two-dimensional honeycombs (periodic across the flow) with
`turn = false`. Only the network that holds the first node is returned, so the result is always
one connected network.

Stems are `diameter` wide; with `murray = true` branches are narrower by the cube root of 2, so
that when every segment carries its share of the flow all segments have the same wall shear
rate. `ny` must be even and at least 4; with `turn = true`, `nz` too (with `turn = false`, `nz`
may be 1).

Returns the network, `stem` (a Bool per segment), `z` (the third coordinate of every node, m)
and `inner`, the segments that are scored: those whose midpoints lie more than 2.5 segment lengths
from the inlet plane and the outlet plane (the branches of slabs 3 to `slabs` - 2 and the stems
between them).
"""
function chain_lattice_network(slabs::Integer, ny::Integer, nz::Integer; side::Real = 200e-6, diameter::Real = 20e-6, murray::Bool = true, turn::Bool = true)
    slabs >= 4 || throw(ArgumentError("chain_lattice_network: at least 4 slabs are needed"))
    (iseven(ny) && ny >= 4) || throw(ArgumentError("chain_lattice_network: ny must be even and at least 4"))
    (turn ? (iseven(nz) && nz >= 4) : nz >= 1) || throw(ArgumentError("chain_lattice_network: with turn = true nz must be even and at least 4"))
    (side > 0 && diameter > 0) || throw(ArgumentError("chain_lattice_network: side and diameter must be positive"))
    S = Int(slabs)
    node(s, i, k) = ((s - 1) * nz + (k - 1)) * ny + i
    N = S * ny * nz
    x = zeros(N); y = zeros(N); z = zeros(N)
    for s in 1:S, k in 1:nz, i in 1:ny
        n = node(s, i, k)
        x[n] = s * side; y[n] = (i - 1) * side; z[n] = (k - 1) * side
    end
    from = Int[]; to = Int[]; stem = Bool[]
    add(a, b, st) = (push!(from, a); push!(to, b); push!(stem, st))
    for s in 1:S
        if turn && iseven(s)
            for i in 1:ny, k in 1:nz
                add(node(s, i, k), node(s, i, k == nz ? 1 : k + 1), false)          # rings along z
            end
        else
            for k in 1:nz, i in 1:ny
                add(node(s, i, k), node(s, i == ny ? 1 : i + 1, k), false)          # rings along y
            end
        end
    end
    downstream(s, i, k) = iseven(i + k + s)                                          # the stem of this node leads to the next slab
    for s in 1:S - 1, k in 1:nz, i in 1:ny
        downstream(s, i, k) && add(node(s, i, k), node(s + 1, i, k), true)
    end
    inlets = Int[]; outlets = Int[]
    for k in 1:nz, i in 1:ny
        if !downstream(1, i, k)
            push!(x, 0.0); push!(y, (i - 1) * side); push!(z, (k - 1) * side)
            push!(inlets, length(x)); add(length(x), node(1, i, k), true)
        end
        if downstream(S, i, k)
            push!(x, (S + 1) * side); push!(y, (i - 1) * side); push!(z, (k - 1) * side)
            push!(outlets, length(x)); add(node(S, i, k), length(x), true)
        end
    end
    nn = length(x)                                   # keep the network that holds the first node (see the docstring)
    nbrs = [Int[] for _ in 1:nn]
    for e in eachindex(from)
        push!(nbrs[from[e]], to[e]); push!(nbrs[to[e]], from[e])
    end
    keep = falses(nn); keep[1] = true
    stack = [1]
    while !isempty(stack)
        k = pop!(stack)
        for m in nbrs[k]
            keep[m] || (keep[m] = true; push!(stack, m))
        end
    end
    newid = cumsum(keep)
    segs = [e for e in eachindex(from) if keep[from[e]]]
    kx = x[keep]; ky = y[keep]; kz = z[keep]
    kfrom = [newid[from[e]] for e in segs]; kto = [newid[to[e]] for e in segs]; kstem = stem[segs]
    kin = [newid[n] for n in inlets if keep[n]]; kout = [newid[n] for n in outlets if keep[n]]
    diam = [st || !murray ? Float64(diameter) : diameter / cbrt(2.0) for st in kstem]
    net = VesselNetwork(kx, ky, kfrom, kto, diam; len = fill(Float64(side), length(kfrom)), inlets = kin, outlets = kout)
    mid = [(kx[kfrom[e]] + kx[kto[e]]) / 2 for e in eachindex(kfrom)]
    tol = 1e-6 * side                                          # midpoints on the boundary are out, whatever the rounding
    inner = BitVector([2.5 * side + tol < m < (S - 1.5) * side - tol for m in mid])
    (net = net, stem = BitVector(kstem), z = kz, inner = inner)
end

"""
    diamond_network(nxc, nyc, layers; side = 200e-6, diameter = 20e-6) -> (net, z, inner)

The diamond lattice: four segments at every junction, each `side` long (m) and `diameter`
wide. The flow runs along z, across `layers` quarter-cells; the lattice is `nxc` by `nyc` cubic
cells across the flow and periodic there. The nodes of the first layer are the inlets and those
of the last the outlets. Every segment makes the same angle with the flow, so equal widths give
every segment the same wall shear rate.

Returns the network, `z` (the coordinate along the flow of every node, m) and `inner` (the
segments whose midpoints lie more than three and a half quarter-cells from either end).
"""
function diamond_network(nxc::Integer, nyc::Integer, layers::Integer; side::Real = 200e-6, diameter::Real = 20e-6)
    (nxc >= 2 && nyc >= 2) || throw(ArgumentError("diamond_network: at least 2 cells across the flow each way"))
    layers >= 8 || throw(ArgumentError("diamond_network: at least 8 layers are needed"))
    (side > 0 && diameter > 0) || throw(ArgumentError("diamond_network: side and diameter must be positive"))
    q = side / sqrt(3)                               # a quarter of the cubic cell: a segment spans (+-1, +-1, +-1) quarters
    Wx, Wy = 4nxc, 4nyc
    sites = NTuple{3,Int}[]
    for zq in 0:layers, yq in 0:Wy - 1, xq in 0:Wx - 1
        a = iseven(xq) && iseven(yq) && iseven(zq) && mod(xq + yq + zq, 4) == 0
        b = isodd(xq) && isodd(yq) && isodd(zq) && mod(xq + yq + zq - 3, 4) == 0
        (a || b) && push!(sites, (xq, yq, zq))
    end
    id = Dict(k => n for (n, k) in enumerate(sites))
    from = Int[]; to = Int[]
    for (n, (xq, yq, zq)) in enumerate(sites)
        iseven(xq) || continue                       # from every site of the first kind to its four neighbours of the second
        for (dx, dy, dz) in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
            k = (mod(xq + dx, Wx), mod(yq + dy, Wy), zq + dz)
            haskey(id, k) && (push!(from, n); push!(to, id[k]))
        end
    end
    xs = [k[1] * q for k in sites]; ys = [k[2] * q for k in sites]; zs = [k[3] * q for k in sites]
    inlets = [n for (n, k) in enumerate(sites) if k[3] == 0]
    outlets = [n for (n, k) in enumerate(sites) if k[3] == layers]
    net = VesselNetwork(xs, ys, from, to, fill(Float64(diameter), length(from)); len = fill(Float64(side), length(from)), inlets = inlets, outlets = outlets)
    midz = [(zs[from[e]] + zs[to[e]]) / 2 for e in eachindex(from)]
    tol = 1e-6 * q
    inner = BitVector([3.5 * q + tol < m < (layers - 3.5) * q - tol for m in midz])
    (net = net, z = zs, inner = inner)
end

"""
    has_way_through(net, open) -> Bool

Is there a path of open segments from an inlet to an outlet?
"""
function has_way_through(net::VesselNetwork, open::AbstractVector{Bool})
    length(open) == nsegments(net) || throw(ArgumentError("has_way_through: one open flag per segment is needed"))
    nn = nnodes(net)
    nbrs = [Int[] for _ in 1:nn]
    for e in 1:nsegments(net)
        open[e] && (push!(nbrs[net.from[e]], net.to[e]); push!(nbrs[net.to[e]], net.from[e]))
    end
    seen = falses(nn); seen[net.inlets] .= true
    stack = copy(net.inlets)
    while !isempty(stack)
        k = pop!(stack)
        for m in nbrs[k]
            seen[m] || (seen[m] = true; push!(stack, m))
        end
    end
    any(seen[net.outlets])
end

"""
    random_cut_share(net, uniform) -> Float64

Take the segments out one after another in a random order and return the share of them (%)
that is out when the last way from the inlets to the outlets goes. `uniform()` must return a
random number between 0 and 1; the order is a Fisher-Yates shuffle drawn from it, and the point
where the way goes is found by bisection.
"""
function random_cut_share(net::VesselNetwork, uniform)
    ns = nsegments(net)
    has_way_through(net, trues(ns)) || throw(ArgumentError("random_cut_share: the network has no way through to begin with"))
    order = collect(1:ns)
    for i in 1:ns - 1
        j = i + min(ns - i, floor(Int, uniform() * (ns - i + 1)))
        order[i], order[j] = order[j], order[i]
    end
    lo, hi = 0, ns                                   # a way through with lo segments out, none with hi
    while hi - lo > 1
        mid = (lo + hi) ÷ 2
        open = trues(ns); open[order[1:mid]] .= false
        has_way_through(net, open) ? (lo = mid) : (hi = mid)
    end
    100 * hi / ns
end
