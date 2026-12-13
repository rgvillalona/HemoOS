# Step 4 (first version): from clotting onset to a fibrin gel, and whether the gel closes the vessel.
#
# Step 2 stops when thrombin at the wall passes the level that defines initiation. This file adds
# what thrombin does next. In plasma, thrombin cuts fibrinogen F into fibrin P:
#
#     rate = kcat * [thrombin] * F / (Km + F)            (Higgins, Lewis and Shafer 1983)
#
# Fibrin is carried by the flow and diffuses. Where it reaches the gel point (a share `theta` of
# the plasma fibrinogen) in a cell that touches a wall, or touches gel directly above or below it
# in its column, that cell becomes gel: no plasma flows through it and the fibrin in it stays put,
# while thrombin and fibrinogen still diffuse through it. So the gel grows from the walls inward,
# column by column; it does not spread sideways along the vessel from one column to the next.
#
# The gel narrows the vessel, and the flow is recomputed in the lubrication approximation: at each
# position along the vessel a parabolic profile across the open gap, carrying the same flow rate
# everywhere. The flow rate is either held fixed (a syringe pump, as in flow experiments) or set by
# a fixed pressure drop over the computed stretch (a vessel inside a network); in the second case
# it falls as the gap narrows, and stops when the gel spans the vessel. The flow also stops when
# the openings of two neighbouring columns no longer overlap, because nothing can pass between them.
#
# What is and is not in here: plasma only. No platelets, no red cells, no fibrin fibres or their
# structure, no break-up of the gel by the flow, no lysis. The patch keeps releasing thrombin at
# the Step 2 rate under the gel; in blood, supply of clotting factors through the gel would limit
# it. Read refs/step4_notes.md before using a number from this model.

"""
    FibrinModel(; F0, kcat, Km, theta, D_F, D_P)

Fibrin formation in plasma. Concentrations in uM, time in s, lengths in m.
"""
Base.@kwdef struct FibrinModel
    F0::Float64 = 8.8          # plasma fibrinogen, uM (3 g/L at 340 kDa)
    kcat::Float64 = 84.0       # 1/s, thrombin releasing fibrinopeptide A (Higgins et al. 1983)
    Km::Float64 = 7.2          # uM, same source
    theta::Float64 = 0.2       # share of the fibrinogen converted at the gel point (15 to 20%, Weisel and Litvinov 2013)
    D_F::Float64 = 2.47e-11    # fibrinogen diffusivity, m^2/s (refs/step2_targets.md)
    D_P::Float64 = 1.50e-11    # fibrin diffusivity before it gels, m^2/s (same table)
end

"Rate at which thrombin (nM) converts fibrinogen `F` (uM) to fibrin, in uM/s."
fibrin_rate(m::FibrinModel, A_nM::Real, F::Real) = m.kcat * 1e-3 * A_nM * F / (m.Km + F)

"""
    gel_time(m, A_nM)

Time (s) for well-mixed plasma held at a constant thrombin concentration (nM) to reach the gel
point. Exact for the Michaelis-Menten law: Km ln(F0/F) + (F0 - F) = kcat [thrombin] t.
"""
gel_time(m::FibrinModel, A_nM::Real) =
    (m.Km * log(1 / (1 - m.theta)) + m.theta * m.F0) / (m.kcat * 1e-3 * A_nM)

"""
    ClotChannel

A plane channel with a tissue-factor patch on its lower wall, for the Step 4 solver. Built by
`clot_channel`. `Q0` is the flow rate per unit width with no gel (m^2/s) and `shear0` the wall
shear rate that goes with it.
"""
struct ClotChannel
    nx::Int
    ny::Int
    dx::Float64
    dy::Float64
    H::Float64
    L::Float64
    x0::Float64
    x1::Float64
    ipatch::UnitRange{Int}
    shear0::Float64
    Q0::Float64
end

"""
    clot_channel(patch_len, shear; H = 20e-6, up = 1.6e-4, down = 1e-3, dx = 5e-6, dy = 1e-6)

Channel of height `H` with `up` metres of plain wall before the patch and `down` metres after
it. As in `surface_vessel`, the cell width is adjusted (to at most `dx`) so that the patch is a
whole number of cells.
"""
function clot_channel(patch_len::Real, shear::Real; H::Real = 20e-6, up::Real = 1.6e-4,
                      down::Real = 1e-3, dx::Real = 5e-6, dy::Real = 1e-6)
    (patch_len > 0 && H > 0 && up >= 0 && down > 0) || throw(ArgumentError("clot_channel: lengths must be positive"))
    shear > 0 || throw(ArgumentError("clot_channel: the wall shear rate must be positive (this solver needs a flow)"))
    npatch = max(1, ceil(Int, patch_len / dx - 1e-9))
    dxa = patch_len / npatch
    nup = ceil(Int, up / dxa - 1e-9)
    ndown = max(1, ceil(Int, down / dxa - 1e-9))
    nx = nup + npatch + ndown
    ny = max(4, round(Int, H / dy))
    dya = H / ny
    ClotChannel(nx, ny, dxa, dya, Float64(H), nx * dxa, nup * dxa, (nup + npatch) * dxa,
                (nup + 1):(nup + npatch), Float64(shear), Float64(shear) * H^2 / 6)
end

"""
    ClotState

Fields and gel of one Step 4 run. `A` thrombin (nM), `F` fibrinogen (uM), `P` fibrin (uM), each
`nx` by `ny`. `kb[i]` and `kt[i]` count the gel cells of column `i` from the lower and from the
upper wall. `Q` is the current flow rate per unit width (m^2/s).
"""
mutable struct ClotState
    A::Matrix{Float64}
    F::Matrix{Float64}
    P::Matrix{Float64}
    kb::Vector{Int}
    kt::Vector{Int}
    Q::Float64
    t::Float64
    J::Vector{Float64}
    psi::Matrix{Float64}      # stream function at cell corners, (nx+1) by (ny+1)
    fx::Matrix{Float64}       # volume flow through x-faces, (nx+1) by ny, m^2/s per unit width
    fy::Matrix{Float64}       # volume flow through y-faces, nx by (ny+1)
    star::Matrix{Float64}
    ta::Vector{Float64}
    tb::Vector{Float64}
    tc::Vector{Float64}
    td::Vector{Float64}
    tcp::Vector{Float64}
    tdp::Vector{Float64}
    tx::Vector{Float64}
end

function ClotState(ch::ClotChannel, m::FibrinModel)
    nx, ny = ch.nx, ch.ny
    ClotState(zeros(nx, ny), fill(m.F0, nx, ny), zeros(nx, ny), zeros(Int, nx), zeros(Int, nx),
              ch.Q0, 0.0, zeros(nx), zeros(nx + 1, ny + 1), zeros(nx + 1, ny), zeros(nx, ny + 1),
              zeros(nx, ny), zeros(ny), zeros(ny), zeros(ny), zeros(ny), zeros(ny), zeros(ny), zeros(ny))
end

"Open gap of column `i` (m)."
gap(st::ClotState, ch::ClotChannel, i::Integer) = (ch.ny - st.kb[i] - st.kt[i]) * ch.dy

"""
    face_gap(st, ch, i)

Height (m) that is open in both column `i` and column `i + 1`: what plasma can pass through from
one to the other. Zero or less when their openings do not overlap.
"""
face_gap(st::ClotState, ch::ClotChannel, i::Integer) =
    (ch.ny - max(st.kb[i], st.kb[i + 1]) - max(st.kt[i], st.kt[i + 1])) * ch.dy

"""
    min_gap(st, ch)

Smallest opening along the channel (m): over the columns and over the passages between
neighbouring columns. Zero when the channel is closed.
"""
function min_gap(st::ClotState, ch::ClotChannel)
    g = minimum(gap(st, ch, i) for i in 1:ch.nx)
    for i in 1:(ch.nx - 1)
        g = min(g, face_gap(st, ch, i))
    end
    max(g, 0.0)
end

"Is cell (i, j) gel?"
is_gel(st::ClotState, ch::ClotChannel, i::Integer, j::Integer) = j <= st.kb[i] || j > ch.ny - st.kt[i]

"""
    flow_rate(st, ch; mode = :pressure, L_ext = 0.0)

Flow rate per unit width for the present gel. It is zero once the channel is closed: a column
filled with gel, or two neighbouring columns whose openings do not overlap. Otherwise `:flow`
keeps `Q0`, and `:pressure` keeps the pressure drop that drove `Q0` through the open channel:
each passage between two columns adds a resistance proportional to 1/(its opening)^3 (half a
cell at each end uses the end column's own gap), and `L_ext` metres of open channel in series
(the rest of the vessel, outside the computed stretch) can be added.
"""
function flow_rate(st::ClotState, ch::ClotChannel; mode::Symbol = :pressure, L_ext::Real = 0.0)
    (mode === :flow || mode === :pressure) || throw(ArgumentError("flow_rate: mode must be :flow or :pressure"))
    min_gap(st, ch) <= 0 && return 0.0
    mode === :flow && return ch.Q0
    open_gap = ch.ny * ch.dy
    r = 0.5 * ch.dx / gap(st, ch, 1)^3 + 0.5 * ch.dx / gap(st, ch, ch.nx)^3
    r0 = 0.5 * ch.dx / open_gap^3 + 0.5 * ch.dx / open_gap^3        # the same sum for the channel without gel,
    for i in 1:(ch.nx - 1)                                          # term by term, so that no gel gives exactly Q0
        r += ch.dx / face_gap(st, ch, i)^3
        r0 += ch.dx / open_gap^3
    end
    ch.Q0 * ((r0 + L_ext / ch.H^3) / (r + L_ext / ch.H^3))
end

"""
    update_flow!(st, ch; mode = :pressure, L_ext = 0.0) -> largest outflow rate of any cell (1/s)

Recompute the flow for the present gel. The stream function at each x-face is the plane
Poiseuille one across the gap that is open on both sides of the face, so no plasma enters a gel
cell; face flows are differences of the stream function, which makes the discrete flow field
free of divergence in every cell.
"""
function update_flow!(st::ClotState, ch::ClotChannel; mode::Symbol = :pressure, L_ext::Real = 0.0)
    nx, ny, dy = ch.nx, ch.ny, ch.dy
    st.Q = flow_rate(st, ch; mode = mode, L_ext = L_ext)
    psi, fx, fy = st.psi, st.fx, st.fy
    @inbounds for f in 0:nx
        kb = f == 0 ? st.kb[1] : f == nx ? st.kb[nx] : max(st.kb[f], st.kb[f + 1])
        kt = f == 0 ? st.kt[1] : f == nx ? st.kt[nx] : max(st.kt[f], st.kt[f + 1])
        nopen = ny - kb - kt
        for c in 0:ny
            if nopen <= 0 || st.Q == 0.0
                psi[f + 1, c + 1] = 0.0
            else
                eta = clamp((c - kb) / nopen, 0.0, 1.0)
                psi[f + 1, c + 1] = st.Q * eta * eta * (3 - 2 * eta)
            end
        end
    end
    @inbounds for f in 0:nx, j in 1:ny
        fx[f + 1, j] = psi[f + 1, j + 1] - psi[f + 1, j]
    end
    @inbounds for i in 1:nx, c in 0:ny
        fy[i, c + 1] = -(psi[i + 1, c + 1] - psi[i, c + 1])
    end
    worst = 0.0
    @inbounds for i in 1:nx, j in 1:ny
        out = max(fx[i + 1, j], 0.0) + max(-fx[i, j], 0.0) + max(fy[i, j + 1], 0.0) + max(-fy[i, j], 0.0)
        worst = max(worst, out)
    end
    worst / (ch.dx * dy)
end

"""
    transport_field!(c, st, ch, D, dt; inflow, through_gel = true, wall_flux = nothing)

One step for one field: upwind advection with the face flows of `update_flow!`, diffusion along
the channel (explicit) and across it (implicit, one tridiagonal solve per column). With
`through_gel = false` the field neither enters nor leaves gel cells (fibrin). `wall_flux` adds a
source at the lower wall (thrombin on the patch), in the field's units times m/s.
"""
function transport_field!(c::Matrix{Float64}, st::ClotState, ch::ClotChannel, D::Real, dt::Real;
                          inflow::Real, through_gel::Bool = true, wall_flux = nothing)
    nx, ny, dx, dy = ch.nx, ch.ny, ch.dx, ch.dy
    fx, fy, star = st.fx, st.fy, st.star
    vol = dx * dy
    @inbounds for i in 1:nx, j in 1:ny
        # advection: what leaves through each face is the upwind cell's concentration
        fl = fx[i, j]
        fr = fx[i + 1, j]
        fb = fy[i, j]
        ft = fy[i, j + 1]
        cl = fl >= 0 ? (i == 1 ? inflow : c[i - 1, j]) : c[i, j]
        cr = fr >= 0 ? c[i, j] : (i == nx ? c[nx, j] : c[i + 1, j])
        cb = fb >= 0 ? (j == 1 ? 0.0 : c[i, j - 1]) : c[i, j]
        ct = ft >= 0 ? c[i, j] : (j == ny ? 0.0 : c[i, j + 1])
        adv = -(fr * cr - fl * cl + ft * ct - fb * cb) / vol
        # diffusion along the channel: inlet held at the inflow value, outlet zero-gradient
        dif = 0.0
        me_gel = !through_gel && is_gel(st, ch, i, j)
        if !me_gel
            if i == 1
                dif += inflow - c[i, j]
            elseif through_gel || !is_gel(st, ch, i - 1, j)
                dif += c[i - 1, j] - c[i, j]
            end
            if i < nx && (through_gel || !is_gel(st, ch, i + 1, j))
                dif += c[i + 1, j] - c[i, j]
            end
        end
        star[i, j] = c[i, j] + dt * (adv + D * dif / dx^2)
    end
    if wall_flux !== nothing
        @inbounds for i in 1:nx
            star[i, 1] += dt * wall_flux[i] / dy
        end
    end
    r = D * dt / dy^2
    a, b, cc, d, cp, dp, x = st.ta, st.tb, st.tc, st.td, st.tcp, st.tdp, st.tx
    @inbounds for i in 1:nx
        jlo = through_gel ? 1 : st.kb[i] + 1
        jhi = through_gel ? ny : ny - st.kt[i]
        for j in 1:ny
            c[i, j] = star[i, j]
        end
        jhi > jlo || continue
        n = jhi - jlo + 1
        for k in 1:n
            a[k] = k == 1 ? 0.0 : -r
            cc[k] = k == n ? 0.0 : -r
            b[k] = 1 + r * ((k == 1 || k == n) ? 1 : 2)
            d[k] = star[i, jlo + k - 1]
        end
        cp[1] = cc[1] / b[1]
        dp[1] = d[1] / b[1]
        for k in 2:n
            den = b[k] - a[k] * cp[k - 1]
            cp[k] = cc[k] / den
            dp[k] = (d[k] - a[k] * dp[k - 1]) / den
        end
        x[n] = dp[n]
        for k in (n - 1):-1:1
            x[k] = dp[k] - cp[k] * x[k + 1]
        end
        for k in 1:n
            c[i, jlo + k - 1] = x[k]
        end
    end
    c
end

"""
    grow_gel!(st, ch, m) -> Bool

Turn into gel every open cell that touches a wall or gel (below or above it in its column) and
holds fibrin at or above the gel point. Returns whether anything changed.
"""
function grow_gel!(st::ClotState, ch::ClotChannel, m::FibrinModel)
    changed = false
    level = m.theta * m.F0
    @inbounds for i in 1:ch.nx
        while st.kb[i] + st.kt[i] < ch.ny && st.P[i, st.kb[i] + 1] >= level
            st.kb[i] += 1
            changed = true
        end
        while st.kb[i] + st.kt[i] < ch.ny && st.P[i, ch.ny - st.kt[i]] >= level
            st.kt[i] += 1
            changed = true
        end
    end
    changed
end

"""
    run_clot(m, p, ch; mode = :pressure, gel = true, t_end = 600.0, L_ext = 0.0, rbc_gap = 3e-6,
             stop_when_blocked = true, after_block = 0.0, steady_rtol = 0.0, flux = nothing,
             record_every = 1.0, snapshot_every = 0.0) -> NamedTuple

Advance thrombin, fibrinogen and fibrin from clean plasma. `p` is the Step 2 surface model, which
sets the thrombin released on the patch; pass `flux` (nM*m/s) to release a fixed amount instead
(a membrane experiment). With `gel = false` no gel forms and the flow never changes: the run
then shows where fibrin would pass the gel point. With `steady_rtol > 0` the run stops when the
gel has not changed for 30 s and the fibrin in the plasma (gel cells are left out: fibrin locked
in gel keeps collecting) has changed by less than that relative amount over 10 s. With `stop_when_blocked` the run ends `after_block` seconds after the flow has fallen
below 1% of its starting value. With `snapshot_every > 0` the fields are kept every that many
seconds, starting at time zero (for pictures).

Returns the state and, among others, `t_on` (thrombin at the wall first at or above `p.K`; it is
resolved to one time step, and for a fixed release of `2 K D / dy` or more it is the first step,
because the wall value is rebuilt from the first cell's average and the flux across half a cell),
`t_gel` (first gel), `t_rbc` (the smallest opening first narrower than `rbc_gap`, too narrow for
a red cell), `t_stop_flow` (flow below 1% of its starting value; with a fixed flow rate that
happens only when the channel closes), each NaN if it did not happen, `steady` (whether the run
ended because the steady test was passed), the history `(t, Q/Q0, smallest opening)` at time
zero and then once every `record_every` seconds, and `snapshots`, each `(t, Q, kb, kt, A, C)`
with `C` the fibrin as a share of the plasma fibrinogen (inside gel it passes 1, because gel keeps
collecting fibrin).
"""
function run_clot(m::FibrinModel, p::SurfaceClotting, ch::ClotChannel; mode::Symbol = :pressure,
                  gel::Bool = true, t_end::Real = 600.0, L_ext::Real = 0.0, rbc_gap::Real = 3e-6,
                  stop_when_blocked::Bool = true, after_block::Real = 0.0, steady_rtol::Real = 0.0,
                  flux::Union{Real,Nothing} = nothing, record_every::Real = 1.0,
                  snapshot_every::Real = 0.0)
    st = ClotState(ch, m)
    nx, ny = ch.nx, ch.ny
    slope = max_flux_slope(p)
    cw = ch.dy / (2 * p.D)
    (flux !== nothing || cw * slope < 0.9) ||
        error("run_clot: the surface switch is too steep for dy = $(ch.dy) m (dy/(2D) * max dJ/dA = " *
              "$(round(cw * slope, digits = 2)) must be < 0.9); refine dy")
    eff = flux === nothing ? slope / (1 - cw * slope) : 0.0
    dmax = max(p.D, m.D_F, m.D_P)
    function step_size(rate)          # its own variable `d`: a helper that assigned to the loop's `dt` made every step slow
        d = 0.4 / (rate + 2 * dmax / ch.dx^2)
        eff > 0 && (d = min(d, 0.5 * ch.dy / eff))
        min(d, 0.1 / p.kinh)
    end
    rate = update_flow!(st, ch; mode = mode, L_ext = L_ext)
    dt = step_size(rate)
    for i in ch.ipatch
        st.J[i] = flux === nothing ? p.J_tf : Float64(flux)
    end
    t_gel = NaN
    t_rbc = NaN
    t_stop_flow = NaN
    t_on = NaN
    hist = Tuple{Float64,Float64,Float64}[(0.0, st.Q / ch.Q0, min_gap(st, ch))]
    next_record = Float64(record_every)
    snaps = NamedTuple{(:t, :Q, :kb, :kt, :A, :C),Tuple{Float64,Float64,Vector{Int},Vector{Int},Matrix{Float32},Matrix{Float32}}}[]
    snap() = push!(snaps, (t = st.t, Q = st.Q / ch.Q0, kb = copy(st.kb), kt = copy(st.kt),
                           A = Float32.(st.A), C = Float32.(st.P ./ m.F0)))
    snapshot_every > 0 && snap()
    next_snap = Float64(snapshot_every)
    last_change = 0.0
    Pref = copy(st.P)
    t_ref = 0.0
    steady = false
    made = 0.0          # thrombin released so far, nM*m^2 per unit width
    while st.t < t_end - 1e-12
        h = min(dt, t_end - st.t)
        if flux === nothing
            @inbounds for i in ch.ipatch
                st.J[i] = wall_value(p, st.A[i, 1], ch.dy, st.J[i])[2]
            end
        end
        made += h * ch.dx * sum(st.J)
        transport_field!(st.A, st, ch, p.D, h; inflow = 0.0, wall_flux = st.J)
        transport_field!(st.F, st, ch, m.D_F, h; inflow = m.F0)
        transport_field!(st.P, st, ch, m.D_P, h; inflow = 0.0, through_gel = false)
        decay = exp(-p.kinh * h)
        k = m.kcat * 1e-3 * h
        @inbounds for j in 1:ny, i in 1:nx
            a = st.A[i, j] * decay
            st.A[i, j] = a
            f = st.F[i, j]
            if a > 0 && f > 0
                df = f * (1 - exp(-k * a / (m.Km + f)))
                st.F[i, j] = f - df
                st.P[i, j] += df
            end
        end
        st.t += h
        if isnan(t_on)
            # at the wall itself: the first cell's average plus the step the wall flux makes across half a cell
            aw = flux === nothing ? maximum(wall_value(p, st.A[i, 1], ch.dy, st.J[i])[1] for i in ch.ipatch) :
                                    maximum(st.A[i, 1] for i in ch.ipatch) + Float64(flux) * cw
            aw >= p.K && (t_on = st.t)
        end
        if gel && grow_gel!(st, ch, m)
            isnan(t_gel) && (t_gel = st.t)
            last_change = st.t
            rate = update_flow!(st, ch; mode = mode, L_ext = L_ext)
            dt = step_size(rate)
            isnan(t_rbc) && min_gap(st, ch) < rbc_gap && (t_rbc = st.t)
            isnan(t_stop_flow) && st.Q < 0.01 * ch.Q0 && (t_stop_flow = st.t)
        end
        if st.t >= next_record - 1e-12
            push!(hist, (st.t, st.Q / ch.Q0, min_gap(st, ch)))
            next_record += record_every
        end
        if snapshot_every > 0 && st.t >= next_snap - 1e-12
            snap()
            next_snap += snapshot_every
        end
        if stop_when_blocked && !isnan(t_stop_flow) && st.t >= t_stop_flow + after_block
            break
        end
        if steady_rtol > 0 && st.t - t_ref >= 10.0
            change = 0.0
            scale = 0.0
            @inbounds for j in 1:ny, i in 1:nx
                is_gel(st, ch, i, j) && continue      # fibrin locked in gel keeps collecting; the test looks at the plasma
                change = max(change, abs(st.P[i, j] - Pref[i, j]))
                scale = max(scale, st.P[i, j])
            end
            if st.t - last_change >= 30.0 && change <= steady_rtol * max(scale, 1e-300)
                steady = true
                break
            end
            copyto!(Pref, st.P)
            t_ref = st.t
        end
    end
    # the end state, unless it was recorded a moment ago
    hist[end][1] < st.t - 1e-9 && push!(hist, (st.t, st.Q / ch.Q0, min_gap(st, ch)))
    snapshot_every > 0 && snaps[end].t < st.t - 1e-9 && snap()
    (state = st, t = st.t, t_on = t_on, t_gel = t_gel, t_rbc = t_rbc, t_stop_flow = t_stop_flow,
     Q = st.Q / ch.Q0, min_gap = min_gap(st, ch), steady = steady, history = hist, made = made,
     snapshots = snaps)
end

"""
    conversion(st, m)

Fibrin in each cell as a share of the plasma fibrinogen (`P / F0`). In plasma this is the share
converted; inside gel it passes 1, because fibrinogen keeps diffusing in and the fibrin stays.
"""
conversion(st::ClotState, m::FibrinModel) = st.P ./ m.F0

"""
    gel_reach(st, ch, m) -> NamedTuple

Where the fibrin field is at or above the gel point. `x_wall` is how far downstream of the start
of the patch the cells along the lower wall first reach it, `x_top` the same for the upper wall,
and `x_full` how far downstream of the END of the patch every cell across the channel reaches it
(negative if that is on the patch). The crossing is placed by a straight line between the
centres of the two cells on either side of it. NaN where it never happens in the computed
stretch. Lengths in m. Meant for runs with `gel = false`.
"""
function gel_reach(st::ClotState, ch::ClotChannel, m::FibrinModel)
    level = m.theta * m.F0
    i0 = first(ch.ipatch)
    # position (m from the inlet) at which the values `v`, one per column, first reach the level from column i0 on
    function crossing(v)
        for i in i0:ch.nx
            if v[i] >= level
                frac = (i > 1 && v[i - 1] < level) ? (level - v[i - 1]) / (v[i] - v[i - 1]) : 1.0
                return (i - 1.5 + frac) * ch.dx
            end
        end
        NaN
    end
    lowest = [minimum(view(st.P, i, :)) for i in 1:ch.nx]
    (x_wall = crossing(view(st.P, :, 1)) - ch.x0,
     x_top = crossing(view(st.P, :, ch.ny)) - ch.x0,
     x_full = crossing(lowest) - ch.x1,
     c_wall_max = maximum(view(st.P, i0:ch.nx, 1)) / m.F0,
     c_out_min = minimum(view(st.P, ch.nx, :)) / m.F0,
     c_out_mixed = ch.Q0 > 0 && st.Q > 0 ? sum(st.P[ch.nx, j] * st.fx[ch.nx + 1, j] for j in 1:ch.ny) / st.Q / m.F0 : NaN)
end

"""
    alternative_switch(s; base = SurfaceClotting())

The Step 2 surface model with the amplified release `J_amp` multiplied by `s` and the basal
release `J_tf` divided by `s`. The switch shear pins only the product `J_tf * J_amp / K^2`
(refs/step2_notes.md, section 6), so these models start coagulation at nearly the same shear
rate but release `s` times more thrombin once started.
"""
alternative_switch(s::Real; base::SurfaceClotting = SurfaceClotting()) =
    SurfaceClotting(D = base.D, kinh = base.kinh, J_tf = base.J_tf / s, J_amp = base.J_amp * s, K = base.K, n = base.n)
