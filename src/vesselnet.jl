# Step 7 model: a network of vessels in which the blood finds other ways when a vessel clots.
#
# In steps 3 to 6 every vessel has a wall shear rate of its own, drawn once, and keeps it
# whatever happens to its neighbours. Here the vessels are the segments of a network. Blood is
# driven through it from inlet nodes to outlet nodes; every segment carries what Poiseuille's
# law gives for its width and length; the wall shear rate of a segment follows from its flow.
#
#     flow in a segment          Q = pi d^4 (p_a - p_b) / (128 mu l)
#     wall shear rate            gamma = 32 |Q| / (pi d^3)
#     at every inner node        the flows add up to zero
#
# When a segment clots its flow stops and the rest of the network carries the blood another
# way: some segments gain flow and some lose it. The rule of Step 2 is then asked again, and so
# on until no segment clots (`clot_cascade`).
#
# The viscosity mu is one number for the whole network. For a given pattern of clots the flows
# go as 1/mu, so mu only sets the scale, and the scale is fixed here by the pressure difference
# across the network, which the scripts choose to give a wanted mean wall shear rate. What
# blood is made of is left out: red cells, their uneven split at a branch, and a viscosity
# that depends on the width of the vessel. (`network_flow` also takes one viscosity per segment,
# for such a law; the steps up to the APS work use one number.)
#
# What drives the flow decides how the network answers a clot. With a fixed pressure
# difference across the network a clot takes flow away and nothing gives it back. With a fixed
# total flow the blood that a clot turns away is pushed through the vessels that are left. A
# real network lies in between: the vessels that feed it take a share of the pressure drop.
# `upstream_share` is that share before any clot: 0 is a fixed pressure difference, 1 a fixed
# total flow.

"""
    VesselNetwork(x, y, from, to, diam; len = nothing, inlets, outlets)

A network of vessel segments. Node `k` lies at `(x[k], y[k])` (m). Segment `e` joins the nodes
`from[e]` and `to[e]`, is `diam[e]` wide and `len[e]` long (m; the distance between its two
nodes when `len` is not given). The nodes listed in `inlets` are held at the driving pressure
and those in `outlets` at zero.
"""
struct VesselNetwork
    x::Vector{Float64}
    y::Vector{Float64}
    from::Vector{Int}
    to::Vector{Int}
    diam::Vector{Float64}
    len::Vector{Float64}
    inlets::Vector{Int}
    outlets::Vector{Int}
    function VesselNetwork(x, y, from, to, diam; len = nothing, inlets, outlets)
        xs = Float64.(collect(x)); ys = Float64.(collect(y))
        a = Int.(collect(from)); b = Int.(collect(to)); d = Float64.(collect(diam))
        nn = length(xs)
        length(ys) == nn || throw(ArgumentError("VesselNetwork: as many y as x are needed"))
        (length(a) == length(b) == length(d) && !isempty(a)) ||
            throw(ArgumentError("VesselNetwork: from, to and diam must have the same length, and at least one segment is needed"))
        all(k -> 1 <= k <= nn, a) && all(k -> 1 <= k <= nn, b) || throw(ArgumentError("VesselNetwork: a segment names a node that does not exist"))
        any(a .== b) && throw(ArgumentError("VesselNetwork: a segment cannot join a node to itself"))
        all(>(0), d) || throw(ArgumentError("VesselNetwork: widths must be positive"))
        l = len === nothing ? [hypot(xs[a[e]] - xs[b[e]], ys[a[e]] - ys[b[e]]) for e in eachindex(a)] : Float64.(collect(len))
        length(l) == length(a) || throw(ArgumentError("VesselNetwork: one length per segment is needed"))
        all(>(0), l) || throw(ArgumentError("VesselNetwork: lengths must be positive"))
        ins = Int.(collect(inlets)); outs = Int.(collect(outlets))
        (!isempty(ins) && !isempty(outs)) || throw(ArgumentError("VesselNetwork: at least one inlet and one outlet are needed"))
        all(k -> 1 <= k <= nn, ins) && all(k -> 1 <= k <= nn, outs) || throw(ArgumentError("VesselNetwork: an inlet or outlet names a node that does not exist"))
        (allunique(ins) && allunique(outs) && isempty(intersect(ins, outs))) ||
            throw(ArgumentError("VesselNetwork: a node can be an inlet or an outlet once, and not both"))
        new(xs, ys, a, b, d, l, ins, outs)
    end
end

"Number of nodes of a vessel network."
nnodes(net::VesselNetwork) = length(net.x)
"Number of segments of a vessel network."
nsegments(net::VesselNetwork) = length(net.from)

"A copy of the network with other segment widths `diam` (m)."
with_diameters(net::VesselNetwork, diam) =
    VesselNetwork(net.x, net.y, net.from, net.to, diam; len = net.len, inlets = net.inlets, outlets = net.outlets)

# One viscosity per segment from one number or a vector (checked: positive, the right length).
function segment_viscosity(viscosity, ns::Integer, fname::AbstractString)
    mu = viscosity isa Real ? fill(Float64(viscosity), ns) : Float64.(collect(viscosity))
    length(mu) == ns || throw(ArgumentError("$fname: one viscosity per segment is needed"))
    all(>(0), mu) || throw(ArgumentError("$fname: the viscosity must be positive"))
    mu
end

"""
    network_flow(net; open = trues(nsegments(net)), dp = 1.0, viscosity = 1.0) -> NamedTuple

The flow through the open segments of the network for a pressure difference `dp` (Pa) between
the inlets and the outlets and a viscosity (Pa s; one number, or one per segment). Closed
segments carry nothing. The pressures
of the inner nodes follow from one linear system (the flows into every inner node add up to
zero), solved directly.

Returns `pressure` (Pa, one per node; NaN at a node that no open path joins to an inlet or an
outlet), `flow` (m^3/s, one per segment, counted from `from` to `to`), `shear` (wall shear
rate, 1/s), `total` (what enters through the inlets), `outflow` (what leaves through the
outlets; equal to `total` up to rounding), `joined` (the nodes with a pressure) and `imbalance`
(the largest sum of flows at an inner node, as a fraction of the largest flow in a segment).
"""
function network_flow(net::VesselNetwork; open::AbstractVector{Bool} = trues(nsegments(net)), dp::Real = 1.0,
                      viscosity::Union{Real,AbstractVector{<:Real}} = 1.0)
    nn = nnodes(net); ns = nsegments(net)
    length(open) == ns || throw(ArgumentError("network_flow: one open flag per segment is needed"))
    mu = segment_viscosity(viscosity, ns, "network_flow")
    g = [open[e] ? pi * net.diam[e]^4 / (128 * mu[e] * net.len[e]) : 0.0 for e in 1:ns]
    nbrs = [Tuple{Int,Int}[] for _ in 1:nn]                 # (the node at the other end, the segment)
    for e in 1:ns
        open[e] || continue
        push!(nbrs[net.from[e]], (net.to[e], e)); push!(nbrs[net.to[e]], (net.from[e], e))
    end
    held = falses(nn); held[net.inlets] .= true; held[net.outlets] .= true
    joined = copy(held)
    stack = findall(held)
    while !isempty(stack)
        k = pop!(stack)
        for (m, _) in nbrs[k]
            joined[m] || (joined[m] = true; push!(stack, m))
        end
    end
    p = fill(NaN, nn)
    p[net.inlets] .= dp; p[net.outlets] .= 0.0
    inner = [k for k in 1:nn if joined[k] && !held[k]]
    if !isempty(inner)
        idx = zeros(Int, nn); idx[inner] .= 1:length(inner)
        gmax = maximum(g)
        A = zeros(length(inner), length(inner)); rhs = zeros(length(inner))
        for e in 1:ns
            (open[e] && joined[net.from[e]]) || continue
            i, j = net.from[e], net.to[e]
            ii, jj = idx[i], idx[j]
            w = g[e] / gmax
            if ii > 0
                A[ii, ii] += w
                jj > 0 ? (A[ii, jj] -= w) : (rhs[ii] += w * p[j])
            end
            if jj > 0
                A[jj, jj] += w
                ii > 0 ? (A[jj, ii] -= w) : (rhs[jj] += w * p[i])
            end
        end
        p[inner] = cholesky(Symmetric(A)) \ rhs
    end
    q = [open[e] && joined[net.from[e]] ? g[e] * (p[net.from[e]] - p[net.to[e]]) : 0.0 for e in 1:ns]
    out_of(k) = sum((net.from[e] == k ? q[e] : -q[e]) for (_, e) in nbrs[k]; init = 0.0)
    total = sum(out_of(k) for k in net.inlets)
    outflow = -sum(out_of(k) for k in net.outlets)
    qmax = maximum(abs, q)
    imbalance = (isempty(inner) || qmax == 0) ? 0.0 : maximum(abs(out_of(k)) for k in inner) / qmax
    shear = [32 * abs(q[e]) / (pi * net.diam[e]^3) for e in 1:ns]
    (pressure = p, flow = q, shear = shear, total = total, outflow = outflow, joined = joined, imbalance = imbalance)
end

"""
    pressure_for_mean_shear(net, mean_shear; viscosity = 1.0, among = trues(nsegments(net)), solver = :direct) -> Float64

The pressure difference (Pa) across the network, every segment open, at which the wall shear
rate averaged over the segments marked in `among` is `mean_shear` (1/s). `solver = :cg` solves the
flow with `network_flow_cg` (for large networks).
"""
function pressure_for_mean_shear(net::VesselNetwork, mean_shear::Real; viscosity::Real = 1.0, among::AbstractVector{Bool} = trues(nsegments(net)),
                                 solver::Symbol = :direct)
    mean_shear > 0 || throw(ArgumentError("pressure_for_mean_shear: the mean shear rate must be positive"))
    any(among) || throw(ArgumentError("pressure_for_mean_shear: no segment to average over"))
    solver in (:direct, :cg) || throw(ArgumentError("pressure_for_mean_shear: solver must be :direct or :cg"))
    unit = solver == :direct ? network_flow(net; dp = 1.0, viscosity = viscosity) : network_flow_cg(net; dp = 1.0, viscosity = viscosity)
    m = sum(unit.shear[among]) / count(among)
    m > 0 || throw(ArgumentError("pressure_for_mean_shear: nothing flows through these segments"))
    mean_shear / m
end

"""
    clot_cascade(net, threshold; L, dp, upstream_share = 0.0, order = :together, redistribute = true,
                 blocked = nothing, viscosity = 1.0, solver = :direct) -> NamedTuple

Clot the network until nothing changes. `threshold(L, d)` is the wall shear rate below which
coagulation starts in a segment `d` wide that exposes tissue factor over a length `L` (the rule
of Step 2); `L` is one length for all segments or one per segment (m). `dp` is the pressure
difference across the network while every segment is open (Pa).

Every round computes the flow through the segments still open and clots those whose wall shear
rate is below their threshold: all of them with `order = :together`, or with
`order = :one_by_one` only the one furthest below its threshold (the smallest shear rate as a
fraction of the threshold), after which the flow is computed again. A segment that has lost its
flow altogether clots like any other whose shear rate is below its threshold. Clotted segments
stay clotted; `blocked` marks segments clotted on entry.

`upstream_share` (0 to 1) is the share of the driving pressure that the vessels feeding the
network take up while every segment is open. With 0 the pressure difference across the network
stays `dp` whatever clots. With 1 the total flow stays what it was, and the pressure difference
rises as segments clot. In between, the pressure difference across the network is
`dp / ((1 - s) + s C / C0)`, with `C` the flow the open network passes per unit of pressure
and `C0` that of the whole network.

With `redistribute = false` the clots are decided once: every segment keeps, for the rule, the
shear rate it has while all segments are open, which is the assumption of steps 3 to 6. The
`shear`, `flow`, `drop` and `connected` that are returned are still those of the flow through
what is left.

`solver = :cg` solves every flow with `network_flow_cg`, each starting from the pressures of the
one before (for networks too large for the dense solver); `:direct` (the default) is exact.

Returns `blocked`, `first_blocked` (the segments below their threshold before any clot),
`clot_round` (the round in which each segment clotted; -1 for never, 0 for clotted on entry or
in the first round), `no_flow` (the segments that carried no blood at all when they were
counted as clotted: cut off, a dead end, or left over when the last way through had gone),
`rounds` (rounds that added clots), `shear_first` and `shear` (1/s, while every segment is open
and in the end), `flow_first` and `flow` (m^3/s, total), `drop` (Pa, the pressure difference
across the network in the end; Inf when a fixed flow has no way left) and `connected` (is
there still an open way from the inlets to the outlets?).
"""
function clot_cascade(net::VesselNetwork, threshold; L, dp::Real, upstream_share::Real = 0.0, order::Symbol = :together,
                      redistribute::Bool = true, blocked::Union{AbstractVector{Bool},Nothing} = nothing, viscosity::Real = 1.0,
                      solver::Symbol = :direct)
    ns = nsegments(net)
    Ls = L isa Real ? fill(Float64(L), ns) : Float64.(collect(L))
    length(Ls) == ns || throw(ArgumentError("clot_cascade: one TF length, or one per segment, is needed"))
    all(>=(0), Ls) || throw(ArgumentError("clot_cascade: a TF length cannot be negative"))
    dp > 0 || throw(ArgumentError("clot_cascade: the pressure difference must be positive"))
    0 <= upstream_share <= 1 || throw(ArgumentError("clot_cascade: upstream_share must lie between 0 and 1"))
    order in (:together, :one_by_one) || throw(ArgumentError("clot_cascade: order must be :together or :one_by_one"))
    solver in (:direct, :cg) || throw(ArgumentError("clot_cascade: solver must be :direct or :cg"))
    last_p = Ref{Union{Vector{Float64},Nothing}}(nothing)    # with :cg, every solve starts from the pressures of the one before
    function flow_now(openset)
        solver == :direct && return network_flow(net; open = openset, dp = 1.0, viscosity = viscosity)
        u = network_flow_cg(net; open = openset, dp = 1.0, viscosity = viscosity, p_start = last_p[])
        last_p[] = u.pressure
        u
    end
    blk = blocked === nothing ? falses(ns) : BitVector(blocked)
    length(blk) == ns || throw(ArgumentError("clot_cascade: one blocked flag per segment is needed"))
    thr = [Ls[e] > 0 ? Float64(threshold(Ls[e], net.diam[e])) : 0.0 for e in 1:ns]
    s = Float64(upstream_share)
    whole = flow_now(trues(ns))
    C0 = whole.total
    (C0 > 0 && has_way_through(net, trues(ns))) || throw(ArgumentError("clot_cascade: the network has no way from its inlets to its outlets"))   # not rounding noise
    shear_first = whole.shear .* dp
    first_blocked = BitVector([!blk[e] && shear_first[e] < thr[e] for e in 1:ns])
    clot_round = fill(-1, ns)
    clot_round[blk] .= 0
    no_flow = falses(ns)
    still = 1e-9 * maximum(shear_first)                      # below this a segment carries no blood, up to rounding
    # (with solver = :cg on networks of about 10^5 segments or more, the solver's own error on a narrow stagnant segment can
    # exceed this level, so `no_flow` can miss a few such segments; the blocked set does not depend on it with clots together)
    function state()                                         # the flow through what is open now
        u = flow_now(.!blk)
        C = u.total
        if C <= 1e-9 * C0                                    # no way left: nothing flows, whatever the pressure
            return (shear = zeros(ns), total = 0.0, drop = s < 1 ? dp / (1 - s) : Inf, connected = false)
        end
        drop = dp / ((1 - s) + s * C / C0)
        (shear = u.shear .* drop, total = C * drop, drop = drop, connected = true)
    end
    rounds = 0
    if !redistribute
        clot_round[first_blocked] .= 0
        any(first_blocked) && (rounds = 1)
        blk .|= first_blocked
        st = state()
        return (blocked = blk, first_blocked = first_blocked, clot_round = clot_round, no_flow = no_flow, rounds = rounds, shear_first = shear_first,
                shear = st.shear, flow_first = C0 * dp, flow = st.total, drop = st.drop, connected = st.connected)
    end
    st = any(blk) ? state() : (shear = shear_first, total = C0 * dp, drop = Float64(dp), connected = true)
    while true
        below = [e for e in 1:ns if !blk[e] && st.shear[e] < thr[e]]
        isempty(below) && break
        # one by one: the segment furthest below its threshold; segments without flow (shear at rounding level) count as
        # exactly zero, so that ties among them go by index whatever the solver
        chosen = order == :together ? below : [below[argmin([(st.shear[e] <= still ? 0.0 : st.shear[e]) / thr[e] for e in below])]]
        blk[chosen] .= true
        clot_round[chosen] .= rounds
        for e in chosen
            no_flow[e] = st.shear[e] <= still
        end
        rounds += 1
        st = state()
    end
    (blocked = blk, first_blocked = first_blocked, clot_round = clot_round, no_flow = no_flow, rounds = rounds, shear_first = shear_first,
     shear = st.shear, flow_first = C0 * dp, flow = st.total, drop = st.drop, connected = st.connected)
end

"""
    honeycomb_network(columns, rows; side = 150e-6, diameter = 20e-6, murray = true, wrap = false)
        -> (net, stem)

A honeycomb of vessel segments, each `side` long (m), with the flow running along x. There are
`columns` zigzag chains of `rows` nodes each, one behind the other. A "stem" segment runs along
x from one chain to the next; at its end it divides into two "branch" segments of the chain,
each of which joins a branch of a neighbouring stem to form the next stem. Every node away from
the sides has three segments (the first and the last node of a chain have two). The first chain
is fed through stems from inlet nodes at x = 0 and the last one drains through stems into
outlet nodes.

Stems are `diameter` wide. With `murray = true` the branches are narrower by the cube root of
2, so that in a honeycomb without edges, where each branch carries half the flow of a stem,
every segment has the same wall shear rate. `wrap = true` joins the last node of every chain to
the first (needs an even number of rows): a honeycomb without edges, for tests; it cannot be
drawn to scale.

Returns the network and `stem`, a Bool per segment (true for stems, false for branches).
"""
function honeycomb_network(columns::Integer, rows::Integer; side::Real = 150e-6, diameter::Real = 20e-6, murray::Bool = true, wrap::Bool = false)
    (columns >= 1 && rows >= 2) || throw(ArgumentError("honeycomb_network: at least 1 column and 2 rows are needed"))
    (side > 0 && diameter > 0) || throw(ArgumentError("honeycomb_network: side and diameter must be positive"))
    (!wrap || iseven(rows)) || throw(ArgumentError("honeycomb_network: wrap needs an even number of rows"))
    a = Float64(side)
    node(i, j) = (j - 1) * rows + i
    high(i, j) = iseven(i + j)                               # a high node has its stem on the far side
    x = zeros(columns * rows); y = zeros(columns * rows)
    for j in 1:columns, i in 1:rows
        x[node(i, j)] = a + (j - 1) * 1.5 * a + (high(i, j) ? a / 2 : 0.0)
        y[node(i, j)] = (i - 1) * a * sqrt(3) / 2
    end
    from = Int[]; to = Int[]; len = Float64[]; stem = Bool[]
    for j in 1:columns
        for i in 1:rows - 1
            push!(from, node(i, j)); push!(to, node(i + 1, j)); push!(len, a); push!(stem, false)
        end
        if wrap
            push!(from, node(rows, j)); push!(to, node(1, j)); push!(len, a); push!(stem, false)
        end
    end
    for j in 1:columns - 1, i in 1:rows
        high(i, j) || continue
        push!(from, node(i, j)); push!(to, node(i, j + 1)); push!(len, a); push!(stem, true)
    end
    inlets = Int[]; outlets = Int[]
    for i in 1:rows
        if !high(i, 1)
            push!(x, 0.0); push!(y, y[node(i, 1)]); push!(inlets, length(x))
            push!(from, length(x)); push!(to, node(i, 1)); push!(len, a); push!(stem, true)
        end
        if high(i, columns)
            push!(x, x[node(i, columns)] + a); push!(y, y[node(i, columns)]); push!(outlets, length(x))
            push!(from, node(i, columns)); push!(to, length(x)); push!(len, a); push!(stem, true)
        end
    end
    diam = [st || !murray ? Float64(diameter) : diameter / cbrt(2.0) for st in stem]
    (net = VesselNetwork(x, y, from, to, diam; len = len, inlets = inlets, outlets = outlets), stem = BitVector(stem))
end

"""
    rule_with_width(rule, widths, factors) -> function

The rule of Step 2 for vessels of any width: `threshold(L, d) = rule(L) * f(d)`. `rule(L)` is
the rule for one width (see `rule_from_table`) and `f` is read from the table of `factors` at
the `widths` (m, increasing) by straight lines; beyond the table it keeps the end values.
"""
function rule_with_width(rule, widths, factors)
    ws = Float64.(collect(widths)); fs = Float64.(collect(factors))
    length(ws) == length(fs) >= 1 || throw(ArgumentError("rule_with_width: as many widths as factors, at least one"))
    issorted(ws; lt = <=) || throw(ArgumentError("rule_with_width: widths must increase"))
    function factor(d::Real)
        d <= ws[1] && return fs[1]
        d >= ws[end] && return fs[end]
        k = searchsortedlast(ws, d)
        fs[k] + (fs[k + 1] - fs[k]) * (d - ws[k]) / (ws[k + 1] - ws[k])
    end
    (L, d) -> rule(L) * factor(d)
end

# squared distance from the point (px, py) to the straight piece from (ax, ay) to (bx, by)
function _dist2_to_piece(ax, ay, bx, by, px, py)
    ux, uy = bx - ax, by - ay
    t = clamp(((px - ax) * ux + (py - ay) * uy) / (ux * ux + uy * uy), 0.0, 1.0)
    (px - ax - t * ux)^2 + (py - ay - t * uy)^2
end

"""
    network_layout(net; h = 4e-6, margin = 100e-6) -> NamedTuple

Lay the network on a tissue slice, in the plane of the slice. The slice reaches `margin` beyond
the outermost nodes. Returns `slice`, the offsets `x0` and `y0` (slice coordinates are network
coordinates minus the offset), `lumen` (for every segment the grid cells whose centre lies
within half its width of its centre line; cells near a node belong to several segments),
`vessel` (Bool matrix, the cells of any lumen) and `territory` (for every segment the tissue
cells nearer to its centre line than to that of any other segment). Cell lists are linear
indices into the slice. The network must be drawn to scale: every segment as long as the
distance between its nodes.
"""
function network_layout(net::VesselNetwork; h::Real = 4e-6, margin::Real = 100e-6)
    (h > 0 && margin >= 0) || throw(ArgumentError("network_layout: h must be positive and the margin not negative"))
    ns = nsegments(net)
    for e in 1:ns
        dist = hypot(net.x[net.from[e]] - net.x[net.to[e]], net.y[net.from[e]] - net.y[net.to[e]])
        isapprox(dist, net.len[e]; rtol = 1e-6) || throw(ArgumentError("network_layout: segment $e is not drawn to scale"))
    end
    x0 = minimum(net.x) - margin; y0 = minimum(net.y) - margin
    Lx = ceil((maximum(net.x) + margin - x0) / h - 1e-9) * h
    Ly = ceil((maximum(net.y) + margin - y0) / h - 1e-9) * h
    s = TissueSlice(Lx, Ly; h = h)
    lin = LinearIndices((s.nx, s.ny))
    ax = [net.x[net.from[e]] - x0 for e in 1:ns]; ay = [net.y[net.from[e]] - y0 for e in 1:ns]
    bx = [net.x[net.to[e]] - x0 for e in 1:ns]; by = [net.y[net.to[e]] - y0 for e in 1:ns]
    dist2(e, px, py) = _dist2_to_piece(ax[e], ay[e], bx[e], by[e], px, py)      # to the centre line of segment e
    lumen = [Int[] for _ in 1:ns]
    vessel = falses(s.nx, s.ny)
    for e in 1:ns
        r = net.diam[e] / 2
        i1 = clamp(floor(Int, (min(ax[e], bx[e]) - r) / h) + 1, 1, s.nx); i2 = clamp(ceil(Int, (max(ax[e], bx[e]) + r) / h), 1, s.nx)
        j1 = clamp(floor(Int, (min(ay[e], by[e]) - r) / h) + 1, 1, s.ny); j2 = clamp(ceil(Int, (max(ay[e], by[e]) + r) / h), 1, s.ny)
        for j in j1:j2, i in i1:i2
            if dist2(e, (i - 0.5) * h, (j - 0.5) * h) <= r * r
                push!(lumen[e], lin[i, j]); vessel[i, j] = true
            end
        end
        isempty(lumen[e]) && error("network_layout: segment $e covers no grid cell; refine h")
    end
    territory = [Int[] for _ in 1:ns]
    for j in 1:s.ny, i in 1:s.nx
        vessel[i, j] && continue
        px, py = (i - 0.5) * h, (j - 0.5) * h
        best = Inf; who = 0
        for e in 1:ns
            d2 = dist2(e, px, py)
            d2 < best && (best = d2; who = e)
        end
        push!(territory[who], lin[i, j])
    end
    (slice = s, x0 = x0, y0 = y0, lumen = lumen, vessel = vessel, territory = territory)
end

"""
    network_zones(net, layout; reach = nothing, within = nothing) -> Vector{Vector{Int}}

For every segment the tissue it "sees", as grid cells of the layout (linear indices). With
`reach = nothing` a segment sees its territory. With a number (m) it sees all tissue within
that distance of its centre line, whichever segment is nearest; zones then overlap. `within`
(a Bool matrix of the slice) keeps only the cells marked in it, so a segment whose tissue lies
outside sees nothing.
"""
function network_zones(net::VesselNetwork, layout; reach::Union{Real,Nothing} = nothing, within::Union{AbstractMatrix{Bool},Nothing} = nothing)
    s = layout.slice
    ns = nsegments(net)
    length(layout.territory) == ns || throw(ArgumentError("network_zones: the layout belongs to another network"))
    reach === nothing || reach > 0 || throw(ArgumentError("network_zones: reach must be positive"))
    within === nothing || size(within) == (s.nx, s.ny) || throw(ArgumentError("network_zones: within must be $(s.nx) by $(s.ny)"))
    keep(idx) = within === nothing || within[idx]
    reach === nothing && return [[idx for idx in layout.territory[e] if keep(idx)] for e in 1:ns]
    h = s.h
    lin = LinearIndices((s.nx, s.ny))
    zones = [Int[] for _ in 1:ns]
    for e in 1:ns
        ax, ay = net.x[net.from[e]] - layout.x0, net.y[net.from[e]] - layout.y0
        bx, by = net.x[net.to[e]] - layout.x0, net.y[net.to[e]] - layout.y0
        i1 = clamp(floor(Int, (min(ax, bx) - reach) / h) + 1, 1, s.nx); i2 = clamp(ceil(Int, (max(ax, bx) + reach) / h), 1, s.nx)
        j1 = clamp(floor(Int, (min(ay, by) - reach) / h) + 1, 1, s.ny); j2 = clamp(ceil(Int, (max(ay, by) + reach) / h), 1, s.ny)
        for j in j1:j2, i in i1:i2
            (layout.vessel[i, j] || !keep(lin[i, j])) && continue
            _dist2_to_piece(ax, ay, bx, by, (i - 0.5) * h, (j - 0.5) * h) <= reach^2 && push!(zones[e], lin[i, j])
        end
    end
    zones
end

"""
    network_grid(layout, open) -> CellGrid

The slice of `network_layout` with the lumens of the open segments supplying oxygen. A lumen
cell that belongs only to clotted segments is inert, as a closed vessel is in step 3.
"""
function network_grid(layout, open::AbstractVector{Bool})
    s = layout.slice
    length(open) == length(layout.lumen) || throw(ArgumentError("network_grid: one open flag per segment is needed"))
    source = falses(s.nx, s.ny)
    for (e, cells) in enumerate(layout.lumen)
        open[e] && (source[cells] .= true)
    end
    cell_grid(s, source, layout.vessel .& .!source)
end

"""
    network_oxygen(p, layout, open; P_start = nothing, tol = 1e-6) -> (P, grid, converged)

The steady oxygen field of step 3 around a network lying in the plane of the slice: the open
segments hold the blood pressure of oxygen, all tissue uses oxygen at the full rate.
"""
function network_oxygen(p::OxygenTissue, layout, open::AbstractVector{Bool}; P_start::Union{AbstractMatrix{<:Real},Nothing} = nothing, tol::Real = 1e-6)
    s = layout.slice
    G = network_grid(layout, open)
    P = P_start === nothing ? zeros(s.nx, s.ny) : Matrix{Float64}(P_start)
    size(P) == (s.nx, s.ny) || throw(ArgumentError("network_oxygen: P_start must be $(s.nx) by $(s.ny)"))
    P_start === nothing && any(G.source) && (P[G.tissue .| G.inert] .= 0.5 * p.P_blood)
    r = oxygen_with_cells!(P, p, G, ones(s.nx, s.ny); tol = tol)
    (P = P, grid = G, converged = r.converged)
end

"""
    network_loop(p, net, layout, threshold; L0, dp, gain = 0.0, upstream_share = 0.0, order = :together,
                 redistribute = true, level = p.P_hypoxia, zones = layout.territory, tol = 1e-6,
                 max_rounds = 200, viscosity = 1.0, P_start = nothing) -> NamedTuple

The whole chain on a network. First the clots that the rule of Step 2 gives for a TF length
`L0` on every segment, with the flow finding other ways (`clot_cascade`). Then the oxygen field
around the segments still open. With `gain > 0` low oxygen raises tissue factor as in step 6:
an open segment exposes TF over `L0 (1 + gain h)`, `h` being the share of its zone (by default
its territory) below `level`; the cascade runs again with these lengths, and so on until no
segment clots.

Returns `blocked`, `first_blocked` (the segments below their threshold before any clot),
`cascade_blocked` (after the first cascade, before any feedback), `rounds` (feedback rounds
that added clots), the oxygen fields `P_first` (after the first cascade) and `P`, `hypoxic`
and `L` (the last shares and TF lengths), `flow_first` and `flow` (total, before any clot and
in the end), `shear_first` and `shear`, and the last `grid`.
"""
function network_loop(p::OxygenTissue, net::VesselNetwork, layout, threshold; L0::Real, dp::Real, gain::Real = 0.0,
                      upstream_share::Real = 0.0, order::Symbol = :together, redistribute::Bool = true,
                      level::Real = p.P_hypoxia, zones = layout.territory, tol::Real = 1e-6, max_rounds::Integer = 200,
                      viscosity::Real = 1.0, P_start::Union{AbstractMatrix{<:Real},Nothing} = nothing)
    gain >= 0 || throw(ArgumentError("network_loop: the gain cannot be negative"))
    L0 >= 0 || throw(ArgumentError("network_loop: L0 cannot be negative"))
    ns = nsegments(net)
    length(zones) == ns || throw(ArgumentError("network_loop: one zone per segment is needed"))
    L = fill(Float64(L0), ns)
    c = clot_cascade(net, threshold; L = L, dp = dp, upstream_share = upstream_share, order = order, redistribute = redistribute, viscosity = viscosity)
    blocked = copy(c.blocked)
    first_blocked = copy(c.first_blocked)
    cascade_blocked = copy(c.blocked)
    o = network_oxygen(p, layout, .!blocked; P_start = P_start, tol = tol)
    o.converged || error("network_loop: the oxygen field did not settle")
    P_first = copy(o.P)
    h = hypoxic_share(o.P, zones, level)
    rounds = 0
    while gain > 0
        for e in 1:ns
            blocked[e] || (L[e] = L0 * (1 + gain * h[e]))
        end
        c2 = clot_cascade(net, threshold; L = L, dp = dp, upstream_share = upstream_share, order = order, redistribute = redistribute,
                          blocked = blocked, viscosity = viscosity)
        count(c2.blocked) > count(blocked) || break
        blocked = copy(c2.blocked)
        c = c2
        rounds += 1
        rounds <= max_rounds || error("network_loop: more than $max_rounds rounds")
        o = network_oxygen(p, layout, .!blocked; P_start = o.P, tol = tol)
        o.converged || error("network_loop: the oxygen field did not settle in round $rounds")
        h = hypoxic_share(o.P, zones, level)
    end
    (blocked = blocked, first_blocked = first_blocked, cascade_blocked = cascade_blocked, rounds = rounds, P_first = P_first, P = o.P,
     hypoxic = h, L = L, flow_first = c.flow_first, flow = c.flow, shear_first = c.shear_first, shear = c.shear, grid = o.grid)
end
