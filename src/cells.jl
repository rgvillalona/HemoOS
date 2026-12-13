# Step 5 model: cells that live, change, move and die on the oxygen map of Step 3.
#
# The tissue of Step 3 had no cells: every point consumed oxygen for ever, and "necrotic" was a
# label put on low oxygen. Here each point of tissue holds three amounts, as fractions of the
# largest cell density the tissue can hold:
#
#   n   cells in the well-oxygenated state ("normoxic": they divide faster and move little)
#   g   cells in the low-oxygen state ("hypoxic": they divide slower, move ten times faster and
#       use a fifth of the oxygen)
#   d   dead material (necrosis); it stays where it is and still takes up space
#
# Nothing in the equations keeps the three below 1. Fast-moving cells can enter tissue that is
# already full, and cells that keep arriving in a dead zone and dying there pile up dead material
# above the largest density. Shares of "dead tissue" therefore count at most 1 at any point.
#
# The equations are those of Martinez-Gonzalez, Calvo, Perez Romasanta and Perez-Garcia
# (Bull Math Biol 2012;74:2875-2896), with T = n + g + d:
#
#   dn/dt = Dn lap(n) + n (1 - T)/tau_n + S_hn g/tau_hn - S_nh n/tau_nh
#   dg/dt = Dh lap(g) + g (1 - T)/tau_h - S_hn g/tau_hn + S_nh n/tau_nh - S_hd g/tau_hd
#   dd/dt =                                                              S_hd g/tau_hd
#
# S_nh is 1 where oxygen is below the hypoxia level and 0 above it, S_hn = 1 - S_nh, and S_hd is
# 1 below the anoxia level. The paper calls these "step-like" and gives no formula; a smooth step
# of width dP is used here (dP = 0 gives a sharp step).
#
# In the paper only cells in the low-oxygen state die: a cell must switch before it can die, and
# the switch is also what cuts its oxygen use. With `death_needs_switch = false` cells in either
# state die in anoxia at the same rate (a term - S_hd n/tau_hd in the first equation, added to the
# third), so the time the switch takes can be varied without also delaying death.
#
# Oxygen follows the cells. It settles in seconds, the cells change over hours, so at every step
# the oxygen field is the steady field for the cells present at that moment:
#
#   K lap(P) = M0 (n + use_h g) P / (P + Pm),    P = P_blood in open vessels
#
# With n = 1, g = 0 everywhere this is exactly the Step 3 field. Dead material uses no oxygen.
#
# What differs from the paper: the paper marches oxygen in time with a transfer condition at the
# vessel; here oxygen is steady and the vessel wall is held at P_blood, as in Step 3. The paper
# works on a line between two vessels; here the same equations run on the two-dimensional slice.
#
# Parameters and their sources are in refs/step5_notes.md.

"""
Parameters of the cell model. Times in s, lengths in m. The defaults are Table 1 of
Martinez-Gonzalez et al. (2012); `dP` and the form of the switches are choices made here, and
`death_needs_switch = false` is a variant that is not in the paper.
"""
Base.@kwdef struct CellModel
    D_n::Float64 = 6.6e-16           # random motility of normoxic cells, m^2/s (6.6e-12 cm^2/s)
    D_h::Float64 = 6.6e-15           # random motility of hypoxic cells, m^2/s (ten times D_n)
    tau_n::Float64 = 24 * 3600.0     # growth time of normoxic cells, s
    tau_h::Float64 = 48 * 3600.0     # growth time of hypoxic cells, s
    tau_nh::Float64 = 1 * 3600.0     # time to switch to the hypoxic state when oxygen is low, s
    tau_hn::Float64 = 96 * 3600.0    # time to switch back when oxygen returns, s
    tau_hd::Float64 = 48 * 3600.0    # mean time to death in anoxia, s
    use_h::Float64 = 0.2             # oxygen use of a hypoxic cell relative to a normoxic one
    dP::Float64 = 0.1                # width of the oxygen switches, mmHg (0 = sharp step)
    death_needs_switch::Bool = true  # true (the paper): only hypoxic cells die; false: anoxia kills both states
end

"1 where `P` is below `P0`, 0 above, over a width `dP` (a sharp step when `dP` is 0)."
function switch_below(P::Real, P0::Real, dP::Real)
    dP > 0 || return P < P0 ? 1.0 : 0.0
    x = (P - P0) / dP
    # tanh(20) equals 1 to the last digit a Float64 holds, so the shortcut changes nothing
    x >= 20 ? 0.0 : x <= -20 ? 1.0 : 0.5 * (1 - tanh(x))
end

"""
    cell_rates(m, p, n, g, d, P) -> (dn, dg, dd)

The local part of the model (no movement): growth, the two switches and death, for one point of
tissue holding `n`, `g`, `d` at oxygen pressure `P` (mmHg). `p` supplies the hypoxia and anoxia
levels. Rates are per second.
"""
cell_rates(m::CellModel, p::OxygenTissue, n::Real, g::Real, d::Real, P::Real) =
    _rates(m, n, g, d, switch_below(P, p.P_hypoxia, m.dP), switch_below(P, p.P_necrosis, m.dP))

# the same rates once the two switches are known (they depend on the oxygen pressure alone)
@inline function _rates(m::CellModel, n::Real, g::Real, d::Real, s_nh::Real, s_hd::Real)
    room = 1 - (n + g + d)
    to_hyp = s_nh * n / m.tau_nh
    to_norm = (1 - s_nh) * g / m.tau_hn
    death = s_hd * g / m.tau_hd
    death_n = m.death_needs_switch ? 0.0 : s_hd * n / m.tau_hd
    (n * room / m.tau_n + to_norm - to_hyp - death_n, g * room / m.tau_h - to_norm + to_hyp - death, death + death_n)
end

"""
The grid of one run: which cells of the slice are tissue, which supply oxygen and which are
inert, with the neighbour weights the oxygen sweeps need. Built by `cell_grid`.
"""
struct CellGrid
    slice::TissueSlice
    indomain::BitMatrix
    source::BitMatrix
    inert::BitMatrix
    tissue::BitMatrix
    wW::Matrix{Float64}      # weight of the neighbour at i-1 (0 none, 1 tissue, 2 vessel wall)
    wE::Matrix{Float64}
    wS::Matrix{Float64}
    wN::Matrix{Float64}
    wsum::Matrix{Float64}
    ntissue::Int
end

"""
    cell_grid(slice, vessels; domain = nothing, fixed = nothing) -> CellGrid

Lay vessels on the slice exactly as `oxygen_field` does: open vessels (and the cells marked in
`fixed`) supply oxygen, closed vessels are inert, the rest of `domain` is tissue.
"""
function cell_grid(s::TissueSlice, vessels::AbstractVector{MicroVessel};
                   domain::Union{AbstractMatrix{Bool},Nothing} = nothing,
                   fixed::Union{AbstractMatrix{Bool},Nothing} = nothing)
    nx, ny = s.nx, s.ny
    indomain = domain === nothing ? trues(nx, ny) : BitMatrix(domain)
    size(indomain) == (nx, ny) || throw(ArgumentError("cell_grid: domain must be $(nx) by $(ny)"))
    source = fixed === nothing ? falses(nx, ny) : BitMatrix(fixed)
    size(source) == (nx, ny) || throw(ArgumentError("cell_grid: fixed must be $(nx) by $(ny)"))
    inert = falses(nx, ny)
    for v in vessels
        cells = vessel_cells(s, v)
        any(cells) || error("cell_grid: a vessel of radius $(v.radius) m covers no grid cell; refine h")
        v.open ? (source .|= cells) : (inert .|= cells)
    end
    cell_grid(s, source, inert; domain = indomain)
end

"""
    cell_grid(slice, source, inert; domain = nothing) -> CellGrid

The same from ready-made maps: the cells marked in `source` supply oxygen, those marked in
`inert` (and not in `source`) neither supply nor use it, the rest of `domain` is tissue.
"""
function cell_grid(s::TissueSlice, source_cells::AbstractMatrix{Bool}, inert_cells::AbstractMatrix{Bool};
                   domain::Union{AbstractMatrix{Bool},Nothing} = nothing)
    nx, ny = s.nx, s.ny
    indomain = domain === nothing ? trues(nx, ny) : BitMatrix(domain)
    (size(indomain) == (nx, ny) && size(source_cells) == (nx, ny) && size(inert_cells) == (nx, ny)) ||
        throw(ArgumentError("cell_grid: the maps must be $(nx) by $(ny)"))
    source = BitMatrix(source_cells) .& indomain
    inert = BitMatrix(inert_cells) .& indomain .& .!source
    tissue = indomain .& .!source .& .!inert
    wW = zeros(nx, ny); wE = zeros(nx, ny); wS = zeros(nx, ny); wN = zeros(nx, ny)
    wt(i, j) = (1 <= i <= nx && 1 <= j <= ny && indomain[i, j]) ? (source[i, j] ? 2.0 : 1.0) : 0.0
    for j in 1:ny, i in 1:nx
        (indomain[i, j] && !source[i, j]) || continue
        wW[i, j] = wt(i - 1, j); wE[i, j] = wt(i + 1, j); wS[i, j] = wt(i, j - 1); wN[i, j] = wt(i, j + 1)
    end
    CellGrid(s, indomain, source, inert, tissue, wW, wE, wS, wN, wW .+ wE .+ wS .+ wN, count(tissue))
end

"""
    oxygen_with_cells!(P, p, G, use; tol = 1e-6, maxiter = 200_000, omega = nothing)
        -> (iterations, change, converged)

Bring `P` (mmHg, changed in place) to the steady oxygen field for the consumption weights `use`
(1 = the full rate `p.M0`, 0 = none), starting from the values `P` holds. Cells that supply
oxygen are set to `p.P_blood`. The sweeps are those of `oxygen_field`: with `use` equal to 1 in
all tissue and the same starting values they give the same field, bit for bit. Iteration stops
when no cell changes by more than `tol` in a sweep.
"""
function oxygen_with_cells!(P::Matrix{Float64}, p::OxygenTissue, G::CellGrid, use::AbstractMatrix{<:Real};
                            tol::Real = 1e-6, maxiter::Integer = 200_000, omega::Union{Real,Nothing} = nothing)
    s = G.slice
    nx, ny, h = s.nx, s.ny, s.h
    size(P) == (nx, ny) || throw(ArgumentError("oxygen_with_cells!: P must be $(nx) by $(ny)"))
    size(use) == (nx, ny) || throw(ArgumentError("oxygen_with_cells!: use must be $(nx) by $(ny)"))
    K = krogh_coefficient(p)
    c0 = p.M0 / K * h^2
    w = omega === nothing ? min(1.97, 2 / (1 + sin(pi / max(nx, ny)))) : Float64(omega)
    0 < w < 2 || throw(ArgumentError("oxygen_with_cells!: omega must lie between 0 and 2"))
    Pm = p.Pm
    source, tissue, indomain = G.source, G.tissue, G.indomain
    wW, wE, wS, wN, wsum = G.wW, G.wE, G.wS, G.wN, G.wsum
    @inbounds for j in 1:ny, i in 1:nx
        source[i, j] && (P[i, j] = p.P_blood)
        indomain[i, j] || (P[i, j] = 0.0)
    end
    if !any(source)                          # with no supply the answer is P = 0 everywhere
        fill!(P, 0.0)
        return (iterations = 0, change = 0.0, converged = true)
    end
    change = Inf
    iterations = 0
    converged = false
    while !converged && iterations < maxiter
        iterations += 1
        change = 0.0
        for color in 0:1
            @inbounds for j in 1:ny, i in 1:nx
                ((i + j) & 1) == color || continue
                (indomain[i, j] && !source[i, j]) || continue
                n = wsum[i, j]
                # a weight of zero marks a missing neighbour; its index is then kept inside the array
                S = wW[i, j] * P[max(i - 1, 1), j] + wE[i, j] * P[min(i + 1, nx), j] +
                    wS[i, j] * P[i, max(j - 1, 1)] + wN[i, j] * P[i, min(j + 1, ny)]
                old = P[i, j]
                if n == 0
                    target = 0.0
                elseif !tissue[i, j]
                    target = S / n
                elseif Pm > 0
                    c = c0 * use[i, j]
                    b = n * Pm + c - S
                    target = (-b + sqrt(b * b + 4 * n * S * Pm)) / (2 * n)
                else
                    target = max(0.0, (S - c0 * use[i, j]) / n)
                end
                new = max(0.0, old + w * (target - old))
                P[i, j] = new
                dlt = abs(new - old)
                dlt > change && (change = dlt)
            end
        end
        converged = change <= tol
    end
    (iterations = iterations, change = change, converged = converged)
end

"The state of a run: the three cell fields, the oxygen field (mmHg) and the time (s)."
mutable struct TissueCells
    n::Matrix{Float64}
    g::Matrix{Float64}
    d::Matrix{Float64}
    P::Matrix{Float64}
    t::Float64
end

"""
    tissue_cells(G; n0 = 1.0, g0 = 0.0, d0 = 0.0) -> TissueCells

Starting state on grid `G`. `n0`, `g0`, `d0` are numbers or matrices; outside the tissue the
fields are zero. Oxygen starts at zero: call `settle_oxygen!` before the first step.
"""
function tissue_cells(G::CellGrid; n0 = 1.0, g0 = 0.0, d0 = 0.0)
    nx, ny = G.slice.nx, G.slice.ny
    fld(v) = (m = v isa Real ? fill(Float64(v), nx, ny) : Matrix{Float64}(v);
              size(m) == (nx, ny) || throw(ArgumentError("tissue_cells: a field must be $(nx) by $(ny)"));
              m[.!G.tissue] .= 0.0; m)
    n = fld(n0); g = fld(g0); d = fld(d0)
    (all(>=(0), n) && all(>=(0), g) && all(>=(0), d)) || throw(ArgumentError("tissue_cells: densities cannot be negative"))
    TissueCells(n, g, d, zeros(nx, ny), 0.0)
end

"Oxygen use of the cells of `st`, relative to the full rate: n + use_h g."
oxygen_use(m::CellModel, st::TissueCells) = st.n .+ m.use_h .* st.g

"""
    settle_oxygen!(st, m, p, G; cold = false, kw...) -> (iterations, change, converged)

Set the oxygen field of `st` to the steady field for its cells. `cold = true` starts from the
same guess as `oxygen_field` (half the vessel pressure); otherwise from the field `st` holds.
"""
function settle_oxygen!(st::TissueCells, m::CellModel, p::OxygenTissue, G::CellGrid; cold::Bool = false, kw...)
    if cold
        fill!(st.P, 0.0)
        any(G.source) && (st.P[G.tissue .| G.inert] .= 0.5 * p.P_blood)
    end
    oxygen_with_cells!(st.P, p, G, oxygen_use(m, st); kw...)
end

# one explicit diffusion step of field u between neighbouring tissue cells (no flux elsewhere)
function _spread!(u::Matrix{Float64}, scratch::Matrix{Float64}, G::CellGrid, r::Float64)
    nx, ny = G.slice.nx, G.slice.ny
    tissue = G.tissue
    @inbounds for j in 1:ny, i in 1:nx
        if tissue[i, j]
            c = u[i, j]
            acc = 0.0
            i > 1 && tissue[i - 1, j] && (acc += u[i - 1, j] - c)
            i < nx && tissue[i + 1, j] && (acc += u[i + 1, j] - c)
            j > 1 && tissue[i, j - 1] && (acc += u[i, j - 1] - c)
            j < ny && tissue[i, j + 1] && (acc += u[i, j + 1] - c)
            scratch[i, j] = c + r * acc
        else
            scratch[i, j] = 0.0
        end
    end
    copyto!(u, scratch)
    u
end

"""
    longest_step(m) -> s

Longest time step the explicit step for growth, switching and death may take: half the shortest
of the model's times. Beyond it the step would empty a state in one go and create cells.
"""
longest_step(m::CellModel) = 0.5 * min(m.tau_n, m.tau_h, m.tau_nh, m.tau_hn, m.tau_hd)

"""
    step_cells!(st, m, p, G, dt; scratch = nothing) -> st

Advance the cells by `dt` seconds with the oxygen field held as it is: first growth, switching
and death (a second-order step in each cell), then movement (explicit steps, as many as
stability needs). The oxygen field is not touched; `advance!` does both. `dt` may not exceed
`longest_step(m)`.
"""
function step_cells!(st::TissueCells, m::CellModel, p::OxygenTissue, G::CellGrid, dt::Real;
                     scratch::Union{Matrix{Float64},Nothing} = nothing)
    dt > 0 || throw(ArgumentError("step_cells!: dt must be positive"))
    dt <= longest_step(m) || throw(ArgumentError("step_cells!: a step of $(dt) s is too long for this model (at most $(longest_step(m)) s)"))
    nx, ny, h = G.slice.nx, G.slice.ny, G.slice.h
    n, g, d, P = st.n, st.g, st.d, st.P
    tissue = G.tissue
    @inbounds for j in 1:ny, i in 1:nx
        tissue[i, j] || continue
        a, b, c, o = n[i, j], g[i, j], d[i, j], P[i, j]
        s_nh = switch_below(o, p.P_hypoxia, m.dP)          # the oxygen field is held during the step
        s_hd = switch_below(o, p.P_necrosis, m.dP)
        k1 = _rates(m, a, b, c, s_nh, s_hd)
        a1 = max(0.0, a + dt * k1[1]); b1 = max(0.0, b + dt * k1[2]); c1 = max(0.0, c + dt * k1[3])
        k2 = _rates(m, a1, b1, c1, s_nh, s_hd)
        n[i, j] = max(0.0, a + 0.5 * dt * (k1[1] + k2[1]))
        g[i, j] = max(0.0, b + 0.5 * dt * (k1[2] + k2[2]))
        d[i, j] = max(0.0, c + 0.5 * dt * (k1[3] + k2[3]))
    end
    Dmax = max(m.D_n, m.D_h)
    if Dmax > 0
        sc = scratch === nothing ? similar(n) : scratch
        sub = max(1, ceil(Int, Dmax * dt / (0.2 * h^2)))
        rn = m.D_n * dt / sub / h^2
        rg = m.D_h * dt / sub / h^2
        for _ in 1:sub
            rn > 0 && _spread!(n, sc, G, rn)
            rg > 0 && _spread!(g, sc, G, rg)
        end
    end
    st.t += dt
    st
end

"""
    cell_summary(st, p, G; mask = nothing) -> NamedTuple

Amounts of cells as fractions of what the tissue can hold: `living` (mean of n + g),
`hypoxic_cells` (mean of g) and `dead_material` (mean of d; it has no upper limit, because cells
can keep arriving in a dead zone and dying there). Shares of the tissue, between 0 and 1: `dead`
(mean of d counted up to 1 at any point), `dead_area` (share of tissue where more than half of
what is there is dead: d > n + g), `low_oxygen` (share of tissue below the hypoxia level) and
`anoxic` (below the anoxia level, the Step 3 "necrotic" label). `P_min` is the lowest tissue
pressure (mmHg). With `mask` (a Bool matrix) only the tissue cells it marks are counted.
"""
function cell_summary(st::TissueCells, p::OxygenTissue, G::CellGrid; mask::Union{AbstractMatrix{Bool},Nothing} = nothing)
    mask === nothing || size(mask) == size(st.n) || throw(ArgumentError("cell_summary: mask has the wrong size"))
    nt = mask === nothing ? G.ntissue : count(G.tissue .& mask)
    nt > 0 || return (living = NaN, hypoxic_cells = NaN, dead = NaN, dead_area = NaN, low_oxygen = NaN, anoxic = NaN, P_min = NaN, dead_material = NaN)
    live = 0.0; hyp = 0.0; dead = 0.0; material = 0.0; da = 0; lo = 0; an = 0; pmin = Inf
    @inbounds for j in axes(st.n, 2), i in axes(st.n, 1)
        G.tissue[i, j] || continue
        (mask === nothing || mask[i, j]) || continue
        a, b, c, o = st.n[i, j], st.g[i, j], st.d[i, j], st.P[i, j]
        live += a + b; hyp += b; dead += min(c, 1.0); material += c
        c > a + b && (da += 1)
        o < p.P_hypoxia && (lo += 1)
        o < p.P_necrosis && (an += 1)
        o < pmin && (pmin = o)
    end
    (living = live / nt, hypoxic_cells = hyp / nt, dead = dead / nt, dead_area = da / nt,
     low_oxygen = lo / nt, anoxic = an / nt, P_min = pmin, dead_material = material / nt)
end

"""
    advance!(st, m, p, G, t_end; dt = 300.0, oxygen_tol = 1e-4, omega = nothing,
             record_every = 3600.0, snapshot_every = 0.0, history = nothing, snapshots = nothing,
             mask = nothing) -> (history, snapshots, sweeps)

March `st` to time `t_end` (s): at every step the cells move on by `dt` with the oxygen field
they have, then the oxygen field is brought to the steady field of the new cells (sweeps until
no cell changes by more than `oxygen_tol` mmHg). `history` gets one row
`(t, living, hypoxic_cells, dead, dead_area, low_oxygen, anoxic, P_min)` every `record_every`
seconds, starting with the state on entry and ending with the state at `t_end` (so the last row
is always the end state), and `snapshots` a copy of the fields every `snapshot_every` seconds
(0 = none). The columns are those of `cell_summary`. Pass the vectors of an earlier call to
continue a run. `dt` may not exceed `longest_step(m)`.
With `mask` the history counts only the tissue cells it marks (see `cell_summary`).
The oxygen field must be settled before the first call (`settle_oxygen!`).
"""
function advance!(st::TissueCells, m::CellModel, p::OxygenTissue, G::CellGrid, t_end::Real;
                  dt::Real = 300.0, oxygen_tol::Real = 1e-4, omega::Union{Real,Nothing} = nothing,
                  record_every::Real = 3600.0, snapshot_every::Real = 0.0,
                  history = nothing, snapshots = nothing, mask::Union{AbstractMatrix{Bool},Nothing} = nothing)
    dt > 0 || throw(ArgumentError("advance!: dt must be positive"))
    dt <= longest_step(m) || throw(ArgumentError("advance!: a step of $(dt) s is too long for this model (at most $(longest_step(m)) s)"))
    hist = history === nothing ? NTuple{8,Float64}[] : history
    snaps = snapshots === nothing ? NamedTuple[] : snapshots
    scratch = similar(st.n)
    use = similar(st.n)
    row() = (s = cell_summary(st, p, G; mask = mask); (st.t, s.living, s.hypoxic_cells, s.dead, s.dead_area, s.low_oxygen, s.anoxic, s.P_min))
    snap() = (t = st.t, n = copy(st.n), g = copy(st.g), d = copy(st.d), P = copy(st.P))
    isempty(hist) && push!(hist, row())
    snapshot_every > 0 && isempty(snaps) && push!(snaps, snap())
    next_rec = record_every > 0 ? (floor(st.t / record_every + 1e-9) + 1) * record_every : Inf
    next_snap = snapshot_every > 0 ? (floor(st.t / snapshot_every + 1e-9) + 1) * snapshot_every : Inf
    sweeps = 0
    while st.t < t_end - 1e-9
        step = min(dt, t_end - st.t, next_rec - st.t, next_snap - st.t)
        step = max(step, 1e-9)
        step_cells!(st, m, p, G, step; scratch = scratch)
        @. use = st.n + m.use_h * st.g
        r = oxygen_with_cells!(st.P, p, G, use; tol = oxygen_tol, omega = omega)
        r.converged || error("advance!: the oxygen field did not settle at t = $(st.t) s")
        sweeps += r.iterations
        if st.t >= next_rec - 1e-9
            push!(hist, row())
            next_rec += record_every
        end
        if st.t >= next_snap - 1e-9
            push!(snaps, snap())
            next_snap += snapshot_every
        end
    end
    st.t > hist[end][1] + 1e-6 && push!(hist, row())        # the end state, when t_end is not a recording time
    (history = hist, snapshots = snaps, sweeps = sweeps)
end

"""
    fisher_speed(D, tau) -> m/s

Speed at which a population that spreads with motility `D` and grows at rate 1/`tau` invades
empty, well-supplied tissue: 2 sqrt(D / tau) (Fisher 1937; Kolmogorov, Petrovsky and Piskunov
1937). Used to check the cell solver.
"""
fisher_speed(D::Real, tau::Real) = 2 * sqrt(D / tau)
