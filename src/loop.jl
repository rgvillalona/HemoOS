# Step 6 model: low oxygen raises tissue factor, and so the loop closes.
#
# Steps 2 and 3 run one way. Tissue factor (TF) on a vessel wall decides whether coagulation
# starts (the rule of Step 2); a vessel in which it starts is counted as blocked; the tissue it
# supplied loses oxygen (Step 3). Tumour cells short of oxygen make more TF. That is the way back,
# and it is added here in the simplest form: the length of wall on which a working vessel
# exposes TF grows with the share of the tissue around it that is short of oxygen,
#
#     L_k = L0 (1 + gain h_k)
#
# L0 is the TF length before any feedback, h_k the share of the tissue in the "zone" of vessel k
# whose oxygen is below the hypoxia level, and `gain` says how strongly low oxygen raises TF. A
# vessel clots when its wall shear rate is below the Step 2 threshold for its L_k. Blocked
# vessels stay blocked. One round is: oxygen map, h_k, L_k, new clots. Rounds repeat until
# nothing changes.
#
# Two things are not known and are the axes of every result: the gain, and how far the zone of a
# vessel reaches. The zone is either the vessel's territory (the tissue nearer to it than to any
# other vessel) or all tissue within a given distance of it. The form of the feedback (TF length
# proportional to the hypoxic share of the zone) is an assumption made here.
#
# In `tf_loop` oxygen is the Step 3 field: every point of tissue uses oxygen at the full rate for
# ever. `tf_loop_cells` puts the cells of Step 5 into the loop. They switch state, may cut their
# oxygen use and may die while TF rises, which takes hours, so the low oxygen that would raise TF
# can be gone before TF has risen.

"""
    rule_from_table(lengths, thresholds) -> function

The rule of Step 2 as a function of the TF length `L`: the shear rate below which coagulation
starts, read from a table by straight lines between its points, with the first and the last
line continued beyond the ends of the table. `lengths` must increase.
"""
function rule_from_table(lengths, thresholds)
    Ls = Float64.(collect(lengths)); Ts = Float64.(collect(thresholds))
    length(Ls) == length(Ts) >= 2 || throw(ArgumentError("rule_from_table: at least two points are needed, as many lengths as thresholds"))
    issorted(Ls; lt = <=) || throw(ArgumentError("rule_from_table: lengths must increase"))
    function rule(L::Real)
        k = clamp(searchsortedlast(Ls, L), 1, length(Ls) - 1)
        Ts[k] + (Ts[k + 1] - Ts[k]) * (L - Ls[k]) / (Ls[k + 1] - Ls[k])
    end
    rule
end

"""
    vessel_zones(slice, vessels; domain = nothing, reach = nothing) -> Vector{Vector{Int}}

For every vessel the tissue it "sees", as a list of grid cells (linear indices into the slice).
With `reach = nothing` a vessel sees its territory: the tissue nearer to it than to any other
vessel. With a number (m) it sees all tissue within that distance of its centre, whichever
vessel is nearest; zones then overlap. Tissue is the domain outside every vessel, open or closed.
"""
function vessel_zones(s::TissueSlice, vessels::AbstractVector{MicroVessel};
                      domain::Union{AbstractMatrix{Bool},Nothing} = nothing, reach::Union{Real,Nothing} = nothing)
    isempty(vessels) && throw(ArgumentError("vessel_zones: no vessels"))
    domain === nothing || size(domain) == (s.nx, s.ny) || throw(ArgumentError("vessel_zones: domain must be $(s.nx) by $(s.ny)"))
    reach === nothing || reach > 0 || throw(ArgumentError("vessel_zones: reach must be positive"))
    tissue = domain === nothing ? trues(s.nx, s.ny) : BitMatrix(domain)
    for v in vessels
        tissue .&= .!vessel_cells(s, v)
    end
    zones = [Int[] for _ in vessels]
    xs = xcenters(s); ys = ycenters(s)
    lin = LinearIndices((s.nx, s.ny))
    for j in 1:s.ny, i in 1:s.nx
        tissue[i, j] || continue
        if reach === nothing
            best = Inf; who = 0
            for (k, v) in enumerate(vessels)
                d2 = (xs[i] - v.x)^2 + (ys[j] - v.y)^2
                d2 < best && (best = d2; who = k)
            end
            push!(zones[who], lin[i, j])
        else
            for (k, v) in enumerate(vessels)
                (xs[i] - v.x)^2 + (ys[j] - v.y)^2 <= reach^2 && push!(zones[k], lin[i, j])
            end
        end
    end
    zones
end

"""
    hypoxic_share(P, zones, level) -> Vector{Float64}

Share of the grid cells of each zone whose oxygen pressure `P` is below `level` (0 for an empty zone).
"""
hypoxic_share(P::AbstractMatrix{<:Real}, zones::AbstractVector{<:AbstractVector{<:Integer}}, level::Real) =
    [isempty(z) ? 0.0 : count(idx -> P[idx] < level, z) / length(z) for z in zones]

"""
    tf_loop(p, slice, vessels, threshold; L0, gain, domain = nothing, reach = nothing, zones = nothing,
            level = p.P_hypoxia, tol = 1e-6, max_rounds = 200, P_start = nothing) -> NamedTuple

Run the loop to its end. `vessels[k].shear` is the wall shear rate of vessel k (1/s) and
`threshold(L)` the shear rate below which coagulation starts for a TF length `L` (m): the rule
of Step 2 (see `rule_from_table`). Vessels closed on entry stay closed. Round 0 clots every
vessel whose shear rate is below `threshold(L0)`. Every later round computes the oxygen field,
the share `h` of each working vessel's zone that is below `level` (see `vessel_zones`; `reach`
chooses the zone, or pass ready-made `zones`), the TF length `L0 (1 + gain h)`, and clots the
vessels whose shear rate is below the threshold for that length. `P_start` is a first guess
for the oxygen field of round 0 (it saves sweeps; the result changes by a few times `tol` at most).

Returns `blocked` (BitVector), `first_blocked` (the round-0 set), `rounds` (rounds that added
clots after round 0), `history` (one row per oxygen map: `(round, blocked, hypoxic_tissue,
anoxic_tissue)`, the two shares taken over all tissue), the first and the last oxygen field
`P_first` and `P` (mmHg), `hypoxic` (for every vessel, working or not, the share of its zone
below `level` on the last oxygen map), `L` (m; for every vessel the last TF length it had while
it still worked), and the last `grid`.
"""
function tf_loop(p::OxygenTissue, s::TissueSlice, vessels::AbstractVector{MicroVessel}, threshold;
                 L0::Real, gain::Real, domain::Union{AbstractMatrix{Bool},Nothing} = nothing,
                 reach::Union{Real,Nothing} = nothing, zones = nothing, level::Real = p.P_hypoxia,
                 tol::Real = 1e-6, max_rounds::Integer = 200, P_start::Union{AbstractMatrix{<:Real},Nothing} = nothing)
    gain >= 0 || throw(ArgumentError("tf_loop: the gain cannot be negative"))
    L0 >= 0 || throw(ArgumentError("tf_loop: L0 cannot be negative"))
    nv = length(vessels)
    zs = zones === nothing ? vessel_zones(s, vessels; domain = domain, reach = reach) : zones
    length(zs) == nv || throw(ArgumentError("tf_loop: one zone per vessel is needed"))
    P_start === nothing || size(P_start) == (s.nx, s.ny) || throw(ArgumentError("tf_loop: P_start must be $(s.nx) by $(s.ny)"))
    blocked = BitVector([!v.open for v in vessels])
    thr0 = threshold(L0)
    for k in 1:nv
        blocked[k] || (vessels[k].shear < thr0 && (blocked[k] = true))
    end
    first_blocked = copy(blocked)
    P = P_start === nothing ? zeros(s.nx, s.ny) : Matrix{Float64}(P_start)
    use = ones(s.nx, s.ny)
    L = fill(Float64(L0), nv)
    h = zeros(nv)
    history = NamedTuple{(:round, :blocked, :hypoxic_tissue, :anoxic_tissue),Tuple{Int,Int,Float64,Float64}}[]
    rounds = 0
    cold = P_start === nothing
    P_first = P
    local G
    while true
        vs = [blocked[k] && v.open ? with_open(v, false) : v for (k, v) in enumerate(vessels)]
        G = cell_grid(s, vs; domain = domain)
        if cold
            any(G.source) && (P[G.tissue .| G.inert] .= 0.5 * p.P_blood)
            cold = false
        end
        r = oxygen_with_cells!(P, p, G, use; tol = tol)
        r.converged || error("tf_loop: the oxygen field did not settle in round $rounds")
        rounds == 0 && (P_first = copy(P))
        h = hypoxic_share(P, zs, level)
        nt = max(G.ntissue, 1)
        push!(history, (round = rounds, blocked = count(blocked), hypoxic_tissue = count(G.tissue .& (P .< level)) / nt,
                        anoxic_tissue = count(G.tissue .& (P .< p.P_necrosis)) / nt))
        newly = falses(nv)
        for k in 1:nv
            blocked[k] && continue
            L[k] = L0 * (1 + gain * h[k])
            vessels[k].shear < threshold(L[k]) && (newly[k] = true)
        end
        any(newly) || break
        blocked .|= newly
        rounds += 1
        rounds <= max_rounds || error("tf_loop: more than $max_rounds rounds")
    end
    (blocked = blocked, first_blocked = first_blocked, rounds = rounds, history = history, P_first = P_first, P = P,
     hypoxic = h, L = L, grid = G)
end

"""
    tf_loop_cells(p, m, slice, vessels, threshold; L0, gain, domain = nothing, reach = nothing, zones = nothing,
                  measure = :state, level = p.P_hypoxia, round_time = 8 * 3600.0, rounds = 9,
                  dt = 300.0, oxygen_tol = 1e-4) -> NamedTuple

The loop with the cells of Step 5 in it (cell model `m`). The tissue starts full of cells in the
well-oxygenated state. Round 0 clots every vessel whose shear rate is below `threshold(L0)`.
Then, `rounds` times: the cells live for `round_time` seconds (the time TF needs to rise), the
quantity `h` is measured in the zone of every working vessel, and the vessels clot whose shear
rate is below the threshold for `L0 (1 + gain h)`. With `measure = :state`, `h` is the amount of
cells in the low-oxygen state in the zone, as a fraction of what the zone can hold (the mean of
g, counted up to 1 at any point). With `measure = :oxygen` it is the share of the zone whose
oxygen is below `level` at that moment. Blocked vessels stay blocked. The run has a fixed
length: the cells keep changing, so there is no round after which nothing can happen.

Returns `blocked`, `first_blocked`, `history` (one row per round, the first for round 0:
`(round, t, blocked, dead, low_oxygen_cells)`, the last two as in `cell_summary` over all
tissue), the last `hypoxic` values and TF lengths `L` (m), the final cells `state` and `grid`.
"""
function tf_loop_cells(p::OxygenTissue, m::CellModel, s::TissueSlice, vessels::AbstractVector{MicroVessel}, threshold;
                       L0::Real, gain::Real, domain::Union{AbstractMatrix{Bool},Nothing} = nothing,
                       reach::Union{Real,Nothing} = nothing, zones = nothing, measure::Symbol = :state,
                       level::Real = p.P_hypoxia, round_time::Real = 8 * 3600.0, rounds::Integer = 9,
                       dt::Real = 300.0, oxygen_tol::Real = 1e-4)
    measure in (:state, :oxygen) || throw(ArgumentError("tf_loop_cells: measure must be :state or :oxygen"))
    gain >= 0 || throw(ArgumentError("tf_loop_cells: the gain cannot be negative"))
    L0 >= 0 || throw(ArgumentError("tf_loop_cells: L0 cannot be negative"))
    (round_time > 0 && rounds >= 0) || throw(ArgumentError("tf_loop_cells: round_time must be positive and rounds not negative"))
    nv = length(vessels)
    zs = zones === nothing ? vessel_zones(s, vessels; domain = domain, reach = reach) : zones
    length(zs) == nv || throw(ArgumentError("tf_loop_cells: one zone per vessel is needed"))
    blocked = BitVector([!v.open for v in vessels])
    thr0 = threshold(L0)
    for k in 1:nv
        blocked[k] || (vessels[k].shear < thr0 && (blocked[k] = true))
    end
    first_blocked = copy(blocked)
    laid() = cell_grid(s, [blocked[k] && v.open ? with_open(v, false) : v for (k, v) in enumerate(vessels)]; domain = domain)
    G = laid()
    st = tissue_cells(G)
    settle_oxygen!(st, m, p, G; cold = true, tol = 1e-6).converged || error("tf_loop_cells: the oxygen field did not settle at the start")
    L = fill(Float64(L0), nv)
    h = zeros(nv)
    history = NamedTuple{(:round, :t, :blocked, :dead, :low_oxygen_cells),Tuple{Int,Float64,Int,Float64,Float64}}[]
    function record(r)
        sm = cell_summary(st, p, G)
        push!(history, (round = r, t = st.t, blocked = count(blocked), dead = sm.dead, low_oxygen_cells = sm.hypoxic_cells))
    end
    record(0)
    for r in 1:rounds
        advance!(st, m, p, G, st.t + round_time; dt = dt, oxygen_tol = oxygen_tol, record_every = round_time)
        h = measure == :state ? [isempty(z) ? 0.0 : sum(i -> min(st.g[i], 1.0), z) / length(z) for z in zs] : hypoxic_share(st.P, zs, level)
        newly = falses(nv)
        for k in 1:nv
            blocked[k] && continue
            L[k] = L0 * (1 + gain * h[k])
            vessels[k].shear < threshold(L[k]) && (newly[k] = true)
        end
        if any(newly)
            blocked .|= newly
            G = laid()                                   # the same cells, fewer working vessels
            settle_oxygen!(st, m, p, G; tol = 1e-6).converged || error("tf_loop_cells: the oxygen field did not settle in round $r")
        end
        record(r)
    end
    (blocked = blocked, first_blocked = first_blocked, history = history, hypoxic = h, L = L, state = st, grid = G)
end
