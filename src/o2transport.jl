# APS refinement: oxygen carried by the blood (flow-dependent delivery).
#
# Until now every perfused vessel held one oxygen pressure at its wall (`P_blood` of
# `OxygenTissue`), whatever blood it carried. Here the blood brings the oxygen. It enters the
# network through the inlets at an inflow pressure P_in, carries oxygen bound to haemoglobin (a
# Hill curve) and dissolved in the plasma, and gives oxygen to the tissue along every segment:
#
#   oxygen content of blood   C(P) = H C0 S(P) + a P,   S(P) = P^n / (P^n + P50^n)   (mol/m^3)
#   along a segment           |Q| dC/ds = -q                                         (q in mol/(m s))
#   at a node                 the blood flowing in mixes: C = sum(|Q| C) / sum(|Q|)
#
# H is the discharge haematocrit, C0 the oxygen bound by red cells at full saturation and a the
# solubility of oxygen in plasma. The resistance of the vessel wall and of the cell-free layer
# next to it is left out, so the pressure at the wall is that of the blood; red cells split at
# branches in proportion to the flow (no phase separation).
#
# In the 2-D tissue of APS part D every segment is a disc where it crosses the slice at its
# midpoint. That cross-section is taken to stand for the whole segment, as in Krogh's cylinder:
# the segment gives the tissue q L over its length L, q being the oxygen that leaves its disc per
# unit depth in the 2-D solution, and the pressure at its wall is that of its blood at the
# midpoint (the content falls linearly along the segment). The tissue and the blood are solved in
# turn until the wall pressures settle (`flow_oxygen`).

"""
Oxygen carried by blood. `hct` discharge haematocrit; `C0` oxygen bound by red cells at full
saturation (mol per m^3 of red cells: four times their haemoglobin concentration); `P50` (mmHg) and
`n` the Hill curve; `alpha` the solubility of oxygen in plasma (mol/(m^3 mmHg)). The defaults are
standard human blood (Dash and Bassingthwaighte 2010): haemoglobin 5.18 mM in red cells (C0 20.7
mol/m^3, about 0.46 mL O2 per mL at STP), P50 26.8 mmHg, n 2.7, alpha 1.37e-3 (3.1e-5 mL O2 per mL
per mmHg), haematocrit 0.45. Sources and the rat values are in refs/aps_notes.md, section 6.6.
"""
Base.@kwdef struct BloodO2
    hct::Float64 = 0.45
    C0::Float64 = 20.7
    P50::Float64 = 26.8
    n::Float64 = 2.7
    alpha::Float64 = 1.37e-3
end

"Haemoglobin saturation (0 to 1) at oxygen pressure `P` (mmHg), Hill curve."
o2_saturation(b::BloodO2, P::Real) = P <= 0 ? 0.0 : 1.0 / (1.0 + (b.P50 / P)^b.n)

"Oxygen content of blood (mol/m^3) at oxygen pressure `P` (mmHg): bound plus dissolved."
o2_content(b::BloodO2, P::Real) = b.hct * b.C0 * o2_saturation(b, P) + b.alpha * max(Float64(P), 0.0)

"""
    o2_pressure(b, C; tol = 1e-10) -> Float64

The oxygen pressure (mmHg) of blood whose oxygen content is `C` (mol/m^3); 0 for `C <= 0`. The
content rises with the pressure, so the pressure is found by bisection.
"""
function o2_pressure(b::BloodO2, C::Real; tol::Real = 1e-10)
    C <= 0 && return 0.0
    lo, hi = 0.0, 100.0
    while o2_content(b, hi) < C
        hi *= 2
        hi < 1e7 || error("o2_pressure: no pressure gives a content of $C mol/m^3")
    end
    for _ in 1:200
        mid = (lo + hi) / 2
        o2_content(b, mid) < C ? (lo = mid) : (hi = mid)
        hi - lo <= tol * max(1.0, hi) && break
    end
    (lo + hi) / 2
end

# The cells of a slice: which open vessel supplies each cell (owner > 0), the inert cells of closed
# vessels, and the consuming tissue. An open vessel's cells may not overlap another open vessel's.
function _wall_setup(s::TissueSlice, vessels::AbstractVector{MicroVessel}, domain)
    nx, ny = s.nx, s.ny
    indomain = domain === nothing ? trues(nx, ny) : BitMatrix(domain)
    size(indomain) == (nx, ny) || throw(ArgumentError("oxygen_field_walls: domain must be $(nx) by $(ny)"))
    owner = zeros(Int, nx, ny)
    inert = falses(nx, ny)
    for (k, v) in enumerate(vessels)
        cells = vessel_cells(s, v)
        if !any(cells)                             # a closed vessel off the grid is simply absent; an open one is an error
            v.open && error("oxygen_field_walls: a vessel of radius $(v.radius) m covers no grid cell; refine h")
            continue
        end
        if v.open
            for idx in findall(cells)
                owner[idx] == 0 || owner[idx] == k || error("oxygen_field_walls: open vessels $(owner[idx]) and $k overlap")
                owner[idx] = k
            end
        else
            inert .|= cells
        end
    end
    source = (owner .> 0) .& indomain
    owner[.!source] .= 0
    inert .&= indomain .& .!source
    tissue = indomain .& .!source .& .!inert
    (indomain = indomain, owner = owner, source = source, inert = inert, tissue = tissue)
end

# Red-black successive over-relaxation, the scheme of `oxygen_field`; cells of open vessel k are held
# at Pw[k]. Stops when no cell changes by more than `tol` in a sweep, or after `maxsweeps` sweeps.
function _sor_walls!(P::Matrix{Float64}, p::OxygenTissue, s::TissueSlice, g, Pw::AbstractVector{<:Real};
                     tol::Real, maxsweeps::Integer, omega::Real)
    nx, ny, h = s.nx, s.ny, s.h
    indomain, source, tissue, owner = g.indomain, g.source, g.tissue, g.owner
    @inbounds for j in 1:ny, i in 1:nx
        source[i, j] && (P[i, j] = Pw[owner[i, j]])
    end
    K = krogh_coefficient(p)
    c = p.M0 / K * h^2
    w = Float64(omega)
    change = Inf
    sweeps = 0
    while sweeps < maxsweeps
        sweeps += 1
        change = 0.0
        for color in 0:1
            @inbounds for j in 1:ny, i in 1:nx
                ((i + j) & 1) == color || continue
                (indomain[i, j] && !source[i, j]) || continue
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
                    target = S / n
                elseif p.Pm > 0
                    b = n * p.Pm + c - S
                    target = (-b + sqrt(b * b + 4 * n * S * p.Pm)) / (2 * n)
                else
                    target = max(0.0, (S - c) / n)
                end
                new = max(0.0, old + w * (target - old))
                P[i, j] = new
                d = abs(new - old)
                d > change && (change = d)
            end
        end
        change <= tol && break
    end
    (sweeps = sweeps, change = change, converged = change <= tol)
end

# The oxygen leaving each open vessel through its wall faces (mol/(m s) per unit depth), and the
# oxygen the tissue uses, as `oxygen_field` counts them.
function _wall_flux(p::OxygenTissue, s::TissueSlice, g, P::Matrix{Float64}, nv::Integer)
    nx, ny, h = s.nx, s.ny, s.h
    indomain, source, tissue, owner = g.indomain, g.source, g.tissue, g.owner
    K = krogh_coefficient(p)
    flux = zeros(nv)
    demand = 0.0
    @inbounds for j in 1:ny, i in 1:nx
        tissue[i, j] && (demand += consumption(p, P[i, j]) * h^2)
        source[i, j] || continue
        k = owner[i, j]
        f = 0.0
        i > 1 && indomain[i - 1, j] && !source[i - 1, j] && (f += 2 * K * (P[i, j] - P[i - 1, j]))
        i < nx && indomain[i + 1, j] && !source[i + 1, j] && (f += 2 * K * (P[i, j] - P[i + 1, j]))
        j > 1 && indomain[i, j - 1] && !source[i, j - 1] && (f += 2 * K * (P[i, j] - P[i, j - 1]))
        j < ny && indomain[i, j + 1] && !source[i, j + 1] && (f += 2 * K * (P[i, j] - P[i, j + 1]))
        flux[k] += f
    end
    (flux = flux, demand = demand)
end

_default_omega(s::TissueSlice) = min(1.97, 2 / (1 + sin(pi / max(s.nx, s.ny))))

"""
    oxygen_field_walls(p, slice, vessels, Pwall; domain = nothing, P_start = nothing, tol = 1e-9,
                       maxiter = 200_000, omega = nothing) -> NamedTuple

The steady oxygen of `oxygen_field`, with open vessel `k` held at its own wall pressure `Pwall[k]`
(mmHg) instead of `p.P_blood` (closed vessels are inert and their entry is not used). `P_start`
(mmHg) starts the iteration from an earlier field. Returns `P` (NaN outside `domain`),
`iterations`, `converged`, `change`, `flux` (the oxygen leaving each vessel, mol/(m s) per unit depth
of slice; 0 for a closed vessel), `supply` (their sum), `demand` (the oxygen the tissue uses; equal to
`supply` once converged) and the Bool matrices `source`, `inert` and `tissue`. With every `Pwall`
equal to `p.P_blood` and no `P_start` it gives exactly what `oxygen_field` gives.
"""
function oxygen_field_walls(p::OxygenTissue, s::TissueSlice, vessels::AbstractVector{MicroVessel}, Pwall::AbstractVector{<:Real};
                            domain::Union{AbstractMatrix{Bool},Nothing} = nothing,
                            P_start::Union{AbstractMatrix{<:Real},Nothing} = nothing,
                            tol::Real = 1e-9, maxiter::Integer = 200_000, omega::Union{Real,Nothing} = nothing)
    length(Pwall) == length(vessels) || throw(ArgumentError("oxygen_field_walls: one wall pressure per vessel is needed"))
    all(k -> !vessels[k].open || (isfinite(Pwall[k]) && Pwall[k] >= 0), eachindex(vessels)) ||
        throw(ArgumentError("oxygen_field_walls: the wall pressure of an open vessel must be finite and not negative"))
    g = _wall_setup(s, vessels, domain)
    w = omega === nothing ? _default_omega(s) : Float64(omega)
    0 < w < 2 || throw(ArgumentError("oxygen_field_walls: omega must lie between 0 and 2"))
    P = zeros(s.nx, s.ny)
    if P_start === nothing
        pmax = maximum((Float64(Pwall[k]) for k in eachindex(vessels) if vessels[k].open); init = 0.0)
        any(g.source) && (P[g.tissue .| g.inert] .= 0.5 * pmax)                      # the starting guess of oxygen_field
    else
        size(P_start) == (s.nx, s.ny) || throw(ArgumentError("oxygen_field_walls: P_start must be $(s.nx) by $(s.ny)"))
        P .= ifelse.(isnan.(P_start), 0.0, P_start)
    end
    r = any(g.source) ? _sor_walls!(P, p, s, g, Pwall; tol = tol, maxsweeps = maxiter, omega = w) : (sweeps = 0, change = Inf, converged = true)
    any(g.source) || (P .= 0.0)
    fx = _wall_flux(p, s, g, P, length(vessels))
    P[.!g.indomain] .= NaN
    (P = P, iterations = r.sweeps, converged = r.converged, change = r.change, flux = fx.flux, supply = sum(fx.flux),
     demand = fx.demand, source = g.source, inert = g.inert, tissue = g.tissue)
end

"""
    blood_oxygen(net, flow, pressure, b, loss; P_in, still = 1e-9) -> NamedTuple

Carry oxygen through the network `net`. `flow` is the signed flow of every segment (m^3/s,
positive from `from` to `to`) and `pressure` the pressure of every node, both as `network_flow`
returns them; segments whose flow is below `still` times the largest carry no blood. Blood enters
through the inlet nodes at `P_in` (mmHg), and segment `e` gives `loss[e]` (mol/s) to the tissue
(negative: it takes oxygen up). Nodes are visited from the highest pressure down, so all the blood
flowing into a node has been followed before it mixes there. A segment cannot give more oxygen
than it carries: what it gives is capped at its inflow. Its midpoint pressure is taken from the
loss asked for, uncapped (0 once the loss reaches twice the inflow), so that the wall pressure keeps
falling until the tissue asks for no more than the blood brings. Once the tissue and the blood agree
(`flow_oxygen`) no cap is in force, which `entering - leaving == sum(loss)` shows.

Returns `P_mid` (the oxygen pressure of the blood at the midpoint of every segment, mmHg; NaN where
no blood flows), `P_node` (mmHg; NaN at nodes without blood), `moving` (the segments with blood),
`inflow` and `outflow` (oxygen entering and leaving every segment, mol/s), `delivered` (what every
segment gives, after the cap), `entering` (oxygen entering through the inlets) and `leaving`
(through the outlets), mol/s; `entering - leaving` equals `sum(delivered)`.
"""
function blood_oxygen(net::VesselNetwork, flow::AbstractVector{<:Real}, pressure::AbstractVector{<:Real}, b::BloodO2,
                      loss::AbstractVector{<:Real}; P_in::Real, still::Real = 1e-9)
    ns, nn = nsegments(net), nnodes(net)
    (length(flow) == ns && length(loss) == ns) || throw(ArgumentError("blood_oxygen: one flow and one loss per segment are needed"))
    length(pressure) == nn || throw(ArgumentError("blood_oxygen: one pressure per node is needed"))
    P_in >= 0 || throw(ArgumentError("blood_oxygen: the inflow pressure cannot be negative"))
    qmax = maximum(abs, flow)
    moving = BitVector([qmax > 0 && abs(flow[e]) > still * qmax for e in 1:ns])
    up(e) = flow[e] > 0 ? net.from[e] : net.to[e]
    down(e) = flow[e] > 0 ? net.to[e] : net.from[e]
    outof = [Int[] for _ in 1:nn]
    into = [Int[] for _ in 1:nn]
    for e in 1:ns
        moving[e] || continue
        (isfinite(pressure[up(e)]) && isfinite(pressure[down(e)]) && pressure[up(e)] > pressure[down(e)]) ||
            error("blood_oxygen: segment $e carries blood but its pressures do not fall along the flow")
        push!(outof[up(e)], e); push!(into[down(e)], e)
    end
    isinlet = falses(nn); isinlet[net.inlets] .= true
    isoutlet = falses(nn); isoutlet[net.outlets] .= true
    Cin = o2_content(b, P_in)
    key = [isfinite(pressure[k]) ? Float64(pressure[k]) : -Inf for k in 1:nn]
    order = sortperm(key; rev = true)
    Cnode = fill(NaN, nn)
    fin = zeros(ns); fout = zeros(ns); deliv = zeros(ns); Pmid = fill(NaN, ns)
    entering = 0.0
    for k in order
        (isempty(outof[k]) && isempty(into[k])) && continue
        if isinlet[k]
            isempty(into[k]) || error("blood_oxygen: blood flows into inlet node $k")
            Cnode[k] = Cin
        else
            Qin = sum(abs(flow[e]) for e in into[k]; init = 0.0)
            if Qin <= 0
                isempty(outof[k]) || error("blood_oxygen: blood leaves node $k, which is not an inlet, without any flowing in")
                continue
            end
            Cnode[k] = sum(fout[e] for e in into[k]) / Qin
        end
        for e in outof[k]
            q = abs(flow[e])
            fin[e] = q * Cnode[k]
            isinlet[k] && (entering += fin[e])
            d = min(Float64(loss[e]), fin[e])
            deliv[e] = d
            fout[e] = fin[e] - d
            # the midpoint content from the loss the tissue asks for, not the capped one: where the tissue
            # asks for more than the blood brings, the pressure falls to 0 and the wall follows it down
            Pmid[e] = o2_pressure(b, (fin[e] - Float64(loss[e]) / 2) / q)
        end
    end
    leaving = sum((fout[e] for k in 1:nn if isoutlet[k] for e in into[k]); init = 0.0)
    Pnode = [isnan(Cnode[k]) ? NaN : o2_pressure(b, Cnode[k]) for k in 1:nn]
    (P_mid = Pmid, P_node = Pnode, moving = moving, inflow = fin, outflow = fout, delivered = deliv, entering = entering, leaving = leaving)
end


# The order in which the blood is followed: the segments that carry blood, which leave and which enter every
# node, and the nodes from the highest pressure down.
function _blood_topology(net::VesselNetwork, flow::AbstractVector{<:Real}, pressure::AbstractVector{<:Real}; still::Real = 1e-9)
    ns, nn = nsegments(net), nnodes(net)
    qmax = maximum(abs, flow)
    moving = BitVector([qmax > 0 && abs(flow[e]) > still * qmax for e in 1:ns])
    outof = [Int[] for _ in 1:nn]
    into = [Int[] for _ in 1:nn]
    for e in 1:ns
        moving[e] || continue
        u, v = flow[e] > 0 ? (net.from[e], net.to[e]) : (net.to[e], net.from[e])
        (isfinite(pressure[u]) && isfinite(pressure[v]) && pressure[u] > pressure[v]) ||
            error("flow_oxygen: segment $e carries blood but its pressures do not fall along the flow")
        push!(outof[u], e); push!(into[v], e)
    end
    isinlet = falses(nn); isinlet[net.inlets] .= true
    key = [isfinite(pressure[k]) ? Float64(pressure[k]) : -Inf for k in 1:nn]
    (moving = moving, outof = outof, into = into, order = sortperm(key; rev = true), isinlet = isinlet)
end

# The wall pressures from the blood, segment by segment down the flow. The flux of disc e is taken as linear in its
# own wall pressure about the present state, f0[e] + s[e] (Pw - P0[e]) (s[e] > 0, a fixed share of the slope with the
# cells next to the wall held; see flow_oxygen), and its wall pressure Pw is the one whose blood, at the segment's midpoint, has the content left
# after half that loss:
#     C(Pw) + (f0[e] + s[e] (Pw - P0[e])) L / (2|Q|) = C(node).
# The left side rises with Pw, so the root is unique (found by bisection). Solving each segment this way keeps the
# update stable where a slow segment's blood runs short. Where that loss would exceed what the blood brings, the blood
# runs out within the segment, which one wall pressure cannot follow: the segment then gives all it brings and no more
# (its wall is the one whose flux is that on the line; where the line would need a negative wall, on the steeper line
# of the flux with the cells next to the wall held, `afix`, whose root is never negative), and passes nothing on.
function _implicit_walls(topo, flow, b::BloodO2, Cin::Real, f0, sl, P0, L, open, afix)
    ns = length(flow)
    fout = zeros(ns)
    Pnew = zeros(ns)
    for k in topo.order
        (isempty(topo.outof[k]) && isempty(topo.into[k])) && continue
        if topo.isinlet[k]
            Cn = Float64(Cin)
        else
            Qin = sum(abs(flow[e]) for e in topo.into[k]; init = 0.0)
            Qin > 0 || continue
            Cn = sum(fout[e] for e in topo.into[k]) / Qin
        end
        for e in topo.outof[k]
            q = abs(flow[e])
            if !open[e]
                fout[e] = q * Cn
                continue
            end
            k2 = L[e] / (2q)
            h(P) = o2_content(b, P) + (f0[e] + sl[e] * (P - P0[e])) * k2 - Cn
            if h(0.0) >= 0
                P = 0.0
            else
                lo = 0.0
                hi = max(1.0, P0[e])
                while h(hi) < 0
                    hi *= 2
                    hi < 1e7 || error("flow_oxygen: no wall pressure balances segment $e")
                end
                for _ in 1:200
                    mid = (lo + hi) / 2
                    h(mid) < 0 ? (lo = mid) : (hi = mid)
                    hi - lo <= 1e-11 * max(1.0, hi) && break
                end
                P = (lo + hi) / 2
            end
            fin = q * Cn
            loss = (f0[e] + sl[e] * (P - P0[e])) * L[e]
            if loss > fin                                   # the blood runs out within the segment: the wall that gives what it brings
                P = P0[e] + (fin / L[e] - f0[e]) / sl[e]
                if P < 0                                    # beyond the line's reach: the slope with the cells next to the wall held,
                    P = P0[e] + (fin / L[e] - f0[e]) / afix[e]      # whose root is never negative (it is the cells' pressures plus fin / (L a))
                    P = max(P, 0.0)
                    loss = fin
                else
                    loss = fin
                end
            end
            Pnew[e] = P
            fout[e] = fin - loss
        end
    end
    (P = Pnew,)
end

# How far every wall is from what its blood gives it, for the losses `loss` (mol/s) of the present field (mmHg). A
# segment is right in one of two ways: its blood lasts (loss below inflow) and its wall is the midpoint pressure of its
# blood; or its blood runs out (loss equal to inflow) and its wall is below that midpoint pressure, Pb(C/2). The distance
# is the smaller of the two, the loss's distance from the inflow counted over the flux's slope.
function _wall_residual(bo, b::BloodO2, flow, Pw, loss, slope, L, open)
    res = 0.0
    for e in eachindex(Pw)
        open[e] || continue
        d_last = loss[e] <= bo.inflow[e] ? abs(bo.P_mid[e] - Pw[e]) : Inf
        Cn = bo.inflow[e] / abs(flow[e])
        d_out = max(abs(loss[e] - bo.inflow[e]) / (slope[e] * L[e]), Pw[e] - o2_pressure(b, Cn / 2))
        res = max(res, min(d_last, d_out))
    end
    res
end

"""
    flow_oxygen(p, b, slice, vessels, net, flow, pressure; P_in, seg_length = net.len, relax = 1.0,
                tol = 0.01, field_tol = 1e-6, inner = 200, maxouter = 400, domain = nothing,
                P_start = nothing, omega = nothing, wall_scale = 1.0, slope_share = 0.1,
                verbose = false) -> NamedTuple

The tissue and the blood together. `vessels[e]` is the disc of segment `e` in `slice` (`open` for a
perfused segment; a perfused segment must carry blood), and `flow` and `pressure` are those of
`network_flow` for the open segments and the driving pressure. Every open wall starts at `P_in`.
Then, in turn: up to `inner` sweeps of the tissue solver, and new wall pressures from the blood,
found segment by segment down the flow, each with its disc's flux taken as linear in its own wall
pressure (with `slope_share` of the slope it has when the cells next to the wall are held), so that each wall is the
midpoint pressure of its blood for the loss it gives (stable where a slow segment's blood runs short,
as a plain update is not), moved a share `relax` of the way. This stops when the tissue has converged
(no cell changes by more than `field_tol` in a sweep) and every wall pressure is within `tol` (mmHg)
of the midpoint pressure of its blood for the losses of that field (`blood_oxygen`). Where the blood
runs out within a segment, which one wall pressure cannot follow, the segment gives all its blood
brings and no more; there the condition is that its loss exceed what its blood brings by no more
than `tol` times the flux's slope.

Returns the tissue field `P` and its `source`, `inert` and `tissue` cells, `Pwall` (the wall pressure
of every segment, NaN for one not perfused), `blood` (what `blood_oxygen` returns for the final
losses), `flux` (per unit depth), `loss` (mol/s), `supply` and `demand` of the slice (per unit depth),
`outer` (rounds), `sweeps` (tissue sweeps), `converged`, `wall_change` (the last move, mmHg), `mismatch` (the largest distance of a wall from what
its blood gives it, as in the stop rule, for the final losses) and `unsupplied` (oxygen the tissue
took from segments beyond what their blood brought, mol/s; small once converged).

`wall_scale` holds the cells of each disc at that multiple of its wall pressure in the tissue solve
(the blood is unchanged). It is for a coarse grid on which a vessel is one cell held at an effective
pressure, `calibrate_coarse` giving the factor at one wall pressure; 1 for the full model.
"""
function flow_oxygen(p::OxygenTissue, b::BloodO2, s::TissueSlice, vessels::AbstractVector{MicroVessel}, net::VesselNetwork,
                     flow::AbstractVector{<:Real}, pressure::AbstractVector{<:Real}; P_in::Real,
                     seg_length::AbstractVector{<:Real} = net.len, relax::Real = 1.0, tol::Real = 0.01, field_tol::Real = 1e-6,
                     inner::Integer = 200, maxouter::Integer = 400, domain::Union{AbstractMatrix{Bool},Nothing} = nothing,
                     P_start::Union{AbstractMatrix{<:Real},Nothing} = nothing, omega::Union{Real,Nothing} = nothing,
                     wall_scale::Real = 1.0, slope_share::Real = 0.1, verbose::Bool = false)
    ns = nsegments(net)
    (length(vessels) == ns && length(seg_length) == ns) || throw(ArgumentError("flow_oxygen: one disc and one length per segment are needed"))
    0 < relax <= 1 || throw(ArgumentError("flow_oxygen: relax must lie in (0, 1]"))
    0 < slope_share <= 1 || throw(ArgumentError("flow_oxygen: slope_share must lie in (0, 1]"))
    wall_scale > 0 || throw(ArgumentError("flow_oxygen: wall_scale must be positive"))
    P_in >= 0 || throw(ArgumentError("flow_oxygen: the inflow pressure cannot be negative"))
    g = _wall_setup(s, vessels, domain)
    qmax = maximum(abs, flow)
    for e in 1:ns
        vessels[e].open && !(qmax > 0 && abs(flow[e]) > 1e-9 * qmax) &&
            throw(ArgumentError("flow_oxygen: segment $e is perfused but carries no blood"))
    end
    topo = _blood_topology(net, flow, pressure)
    open = [vessels[e].open for e in 1:ns]
    w = omega === nothing ? _default_omega(s) : Float64(omega)
    Pw = [open[e] ? Float64(P_in) : 0.0 for e in 1:ns]
    P = zeros(s.nx, s.ny)
    if P_start === nothing
        any(g.source) && (P[g.tissue .| g.inert] .= 0.5 * P_in)
    else
        size(P_start) == (s.nx, s.ny) || throw(ArgumentError("flow_oxygen: P_start must be $(s.nx) by $(s.ny)"))
        P .= ifelse.(isnan.(P_start), 0.0, P_start)
    end
    # the wall faces of every disc: the cells across them (in the slice, not a lumen)
    K = krogh_coefficient(p)
    lin = LinearIndices((s.nx, s.ny))
    faces = [Int[] for _ in 1:ns]
    @inbounds for j in 1:s.ny, i in 1:s.nx
        g.source[i, j] || continue
        k = g.owner[i, j]
        i > 1 && g.indomain[i - 1, j] && !g.source[i - 1, j] && push!(faces[k], lin[i - 1, j])
        i < s.nx && g.indomain[i + 1, j] && !g.source[i + 1, j] && push!(faces[k], lin[i + 1, j])
        j > 1 && g.indomain[i, j - 1] && !g.source[i, j - 1] && push!(faces[k], lin[i, j - 1])
        j < s.ny && g.indomain[i, j + 1] && !g.source[i, j + 1] && push!(faces[k], lin[i, j + 1])
    end
    # the flux's slope with the cells next to the wall held is 2K times the wall faces (times the wall scale); with the
    # tissue answering it is smaller (about 2 pi K / ln(R / r) for a disc of radius r whose tissue is held at R, roughly a
    # tenth of the first for the discs of radius 10 um on cells of 4 um and the spacings of part E). The update uses the
    # fixed share `slope_share` of the first: it only sets how fast the walls settle, not where (the stop rule checks them)
    a = [2K * length(faces[e]) * wall_scale for e in 1:ns]
    slope = slope_share .* a
    Cin = o2_content(b, P_in)
    sweeps = 0
    outer = 0
    converged = false
    wall_change = Inf
    resid = Inf
    while outer < maxouter
        outer += 1
        r = _sor_walls!(P, p, s, g, wall_scale .* Pw; tol = field_tol, maxsweeps = inner, omega = w)
        sweeps += r.sweeps
        f = _wall_flux(p, s, g, P, ns).flux
        # how far the walls are from the midpoint pressures of their blood for these losses
        lossnow = [open[e] ? f[e] * seg_length[e] : 0.0 for e in 1:ns]
        bo = blood_oxygen(net, flow, pressure, b, lossnow; P_in = P_in)
        resid = _wall_residual(bo, b, flow, Pw, lossnow, slope, seg_length, open)
        verbose && println("  round ", outer, ": ", r.sweeps, " sweeps, field converged ", r.converged, ", wall residual ", resid)
        if r.converged && resid <= tol
            converged = true
            wall_change = 0.0
            break
        end
        im = _implicit_walls(topo, flow, b, Cin, f, slope, Pw, seg_length, open, a)
        wall_change = 0.0
        for e in 1:ns
            open[e] || continue
            new = Pw[e] + relax * (im.P[e] - Pw[e])
            wall_change = max(wall_change, abs(new - Pw[e]))
            Pw[e] = new
        end
    end
    # the field for the final walls, and the blood for its losses
    r = _sor_walls!(P, p, s, g, wall_scale .* Pw; tol = field_tol, maxsweeps = 200_000, omega = w)
    sweeps += r.sweeps
    fx = _wall_flux(p, s, g, P, ns)
    loss = [open[e] ? fx.flux[e] * seg_length[e] : 0.0 for e in 1:ns]
    bo = blood_oxygen(net, flow, pressure, b, loss; P_in = P_in)
    mismatch = _wall_residual(bo, b, flow, Pw, loss, slope, seg_length, open)
    unsupplied = sum(loss) - sum(bo.delivered)
    converged &= r.converged
    P[.!g.indomain] .= NaN
    (P = P, source = g.source, inert = g.inert, tissue = g.tissue,
     Pwall = [open[e] ? Pw[e] : NaN for e in 1:ns], blood = bo, flux = fx.flux, loss = loss,
     supply = sum(fx.flux), demand = fx.demand, outer = outer, sweeps = sweeps, converged = converged,
     wall_change = wall_change, mismatch = mismatch, unsupplied = unsupplied)
end
