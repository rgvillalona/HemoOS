# Step 2 model: thrombin under flow over a tissue-factor patch with surface-anchored
# amplification.
#
#   dA/dt + u(y) dA/dx = D (A_xx + A_yy) - kinh A             in the plasma
#   -D dA/dy |wall = J(A_wall) = J_tf + J_amp * A_wall^n / (K^n + A_wall^n)   on the patch
#
# A is thrombin (nM). In the plasma it is carried by the flow, diffuses, and is cleared by
# antithrombin at the first-order rate kinh = k41 * [ATIII], taken from the verified
# Hockin-Mann table (src/hockin_mann.jl). On the patch, tissue factor gives a basal
# production J_tf, and the coagulation enzyme complexes that assemble on the surface
# (tenase, prothrombinase) add production J_amp that switches on cooperatively once the
# wall concentration nears K. With the assumed cooperativity (n = 2) the patch can have
# more than one steady state at the same shear rate: off (basal) and on (amplified). Below
# a critical wall shear rate the off state disappears and clean plasma switches on (a fold);
# a patch that is already on stays on up to a higher washout shear. With n = 1 there is one
# steady state and no jump. Anchoring the feedback to the wall is an assumption of this
# model, not a requirement for a threshold: see refs/step2_notes.md, sections 6 and 7, for
# the comparison with a switch dissolved in the plasma (src/reduced.jl).
#
# The surface switch is phenomenological: J_tf, J_amp, K and n are not taken from the
# kinetics; J_tf is calibrated to Shen et al. (2008) in scripts/calibrate_step2.jl.

"Thrombin inhibition rate by antithrombin, k41 * [ATIII], from the verified Step 1 table (1/s)."
const KINH_ATIII = 7.1e3 * 3.4e-6       # M^-1 s^-1 * M

"Parameters of the surface-switch model. Concentrations in nM, lengths m, time s."
Base.@kwdef struct SurfaceClotting
    D::Float64 = 6.47e-11        # thrombin diffusivity, 6.47e-7 cm^2/s (refs/step2_targets.md)
    kinh::Float64 = KINH_ATIII   # first-order inhibition in the plasma (1/s)
    J_tf::Float64 = 5.434e-7     # basal TF-driven production on the patch (nM*m/s), calibrated by
                                 # scripts/calibrate_step2.jl: a 200 um patch switches at 28 s^-1
    J_amp::Float64 = 1.0e-4      # extra production once the surface switches on (nM*m/s)
    K::Float64 = 2.0             # wall thrombin at which the switch is half on (nM)
    n::Float64 = 2.0             # cooperativity of the switch
end

"Production flux on the patch for wall concentration `Aw` (nM*m/s)."
wall_flux(p::SurfaceClotting, Aw::Real) = p.J_tf + p.J_amp * Aw^p.n / (p.K^p.n + Aw^p.n)

"Largest slope dJ/dA of the switch (nM*m/s per nM), found numerically."
function max_flux_slope(p::SurfaceClotting)
    best = 0.0
    for A in range(0, 10 * p.K; length = 4001)
        h = 1e-6 * p.K
        best = max(best, (wall_flux(p, A + h) - wall_flux(p, max(A - h, 0.0))) / (A + h - max(A - h, 0.0)))
    end
    best
end

"""
    wall_value(p, A1, dy, J0) -> (Aw, J)

The concentration at the wall itself, reconstructed from the first cell's average `A1` and
the wall flux: with -D dA/dy = J at the wall, Aw = A1 + J*dy/(2D) (second-order accurate).
J depends on Aw, so this solves J = wall_flux(Aw) by fixed-point iteration from `J0`; it is
a contraction when dy/(2D) * max_flux_slope < 1, which `run_surface` checks.
"""
function wall_value(p::SurfaceClotting, A1::Real, dy::Real, J0::Real)
    c = dy / (2 * p.D)
    J = J0
    for _ in 1:60
        Jn = wall_flux(p, A1 + c * J)
        if abs(Jn - J) <= 1e-13 * max(abs(Jn), 1e-300)
            J = Jn
            break
        end
        J = Jn
    end
    (A1 + c * J, J)
end

"Decay length sqrt(D/kinh) of thrombin in plasma: how far it diffuses before inhibition."
inhibition_length(p::SurfaceClotting) = sqrt(p.D / p.kinh)

"""
    surface_vessel(p, patch_len, shear; H = 2e-4, margin = 3, dx = 5e-6, dy = 2e-6)
        -> (vessel, x0, x1)

A vessel for one patch run: `margin` inhibition lengths of plain wall before and after the
patch. The cell width is adjusted (to at most `dx`) so the patch is a whole number of cells,
starting and ending on cell faces: its length is then exact on every grid, which keeps grid
refinement studies clean. The thrombin boundary layer, (9 D x / shear)^(1/3) at a distance x
downstream of the patch's upstream edge, is about 9-29 um thick for x = 50-200 um at
5-40 s^-1, so dy = 2 um resolves it. The row count is ceil(H/dy); floating-point rounding
can add a row when H/dy is a whole number: the default grid (H = 200 um, dy = 2 um) has 101
rows of 1.98 um.
"""
function surface_vessel(p::SurfaceClotting, patch_len::Real, shear::Real; H::Real = 2e-4,
                        margin::Real = 3, dx::Real = 5e-6, dy::Real = 2e-6)
    patch_len > 0 || throw(ArgumentError("surface_vessel: patch_len must be positive"))
    npatch = max(1, ceil(Int, patch_len / dx - 1e-9))
    dxa = patch_len / npatch
    nmargin = ceil(Int, margin * inhibition_length(p) / dxa)
    nx = 2 * nmargin + npatch
    ny = max(8, ceil(Int, H / dy))
    x0 = nmargin * dxa
    (Vessel(L = nx * dxa, H = H, nx = nx, ny = ny, shear = max(Float64(shear), 0.0)), x0, x0 + patch_len)
end

"""
    run_surface(p, ch; x0, x1, t_end = 800, A_init = nothing, save = false, steady_rtol = 1e-7,
                stop_when_steady = true, dt = nothing) -> NamedTuple

Advance from clean plasma (or from `A_init`) until the patch's wall concentration is steady
or `t_end` (s) is reached. Steady means it changed by at most `steady_rtol` (relative) over
the last 30 s, after at least 60 s. Returns `(on, Awall, t_stop, reason, steady, t_on, A)`, where `Awall` is the
largest wall concentration over the patch (reconstructed at the wall itself) and `on` is `Awall >= K`: the patch has switched
to its amplified state (initiation). `steady` says whether a steady state was reached (if not,
the result depends on the observation window `t_end`), and `t_on` is the first time the wall
reached K (NaN if never). Pass `stop_when_steady = false` to run the full window regardless.
"""
function run_surface(p::SurfaceClotting, ch::Vessel; x0::Real, x1::Real, t_end::Real = 800.0,
                     A_init::Union{AbstractMatrix,Nothing} = nothing, save::Bool = false,
                     steady_rtol::Real = 1e-7, stop_when_steady::Bool = true,
                     dt::Union{Real,Nothing} = nothing)
    A = A_init === nothing ? zeros(ch.nx, ch.ny) : copy(A_init)
    w = TransportWork(ch)
    mask = patch_mask(ch, x0, x1)
    any(mask) || error("run_surface: the patch covers no grid cell; refine the grid")
    pidx = findall(mask)
    J = zeros(ch.nx)
    for i in pidx
        J[i] = p.J_tf
    end
    slope = max_flux_slope(p)
    c = ch.dy / (2 * p.D)
    c * slope < 0.9 || error("run_surface: the surface switch is too steep for dy = $(ch.dy) m " *
                             "(dy/(2D) * max dJ/dA = $(round(c * slope, digits = 2)) must be < 0.9); refine dy")
    # explicit stability of the wall source: dt * (effective dJ/dA1) / dy < 1/2
    eff = slope / (1 - c * slope)
    dtt = dt === nothing ? min(cfl_dt(ch, p.D), 0.5 * ch.dy / max(eff, eps()), 0.1 / p.kinh) : Float64(dt)
    decay = exp(-p.kinh * dtt)
    t = 0.0
    step = 0
    check = max(1, round(Int, 1.0 / dtt))     # once per second
    hist = Float64[]
    reason = "window"
    Awall = 0.0
    t_on = NaN
    while t < t_end - 1e-12
        h = min(dtt, t_end - t)            # the last step lands exactly on t_end
        @inbounds for i in pidx
            J[i] = wall_value(p, A[i, 1], ch.dy, J[i])[2]
        end
        transport_step!(A, ch, p.D, h, w; inflow = 0.0, wall_flux = J)
        A .*= h == dtt ? decay : exp(-p.kinh * h)
        t = h == dtt ? t + dtt : Float64(t_end)
        step += 1
        if step % check == 0
            Awall = maximum(wall_value(p, A[i, 1], ch.dy, J[i])[1] for i in pidx)
            push!(hist, Awall)
            isnan(t_on) && Awall >= p.K && (t_on = t)
            # steady: changed by less than steady_rtol over the last 30 s, after at least 60 s.
            # Strict on purpose: near the switch the state drifts slowly before it jumps.
            is_steady = t >= 60 && length(hist) > 30 &&
                        abs(Awall - hist[end - 30]) <= steady_rtol * max(Awall, eps())
            reason = is_steady ? "steady" : "window"      # describes the latest state
            is_steady && stop_when_steady && break
        end
    end
    Awall = maximum(wall_value(p, A[i, 1], ch.dy, J[i])[1] for i in pidx)
    (on = Awall >= p.K, Awall = Awall, t_stop = t, reason = reason, steady = reason == "steady",
     t_on = t_on, A = save ? A : nothing)
end

"""
    switches_on(p, patch_len, shear; t_end = 800, kw...) -> Bool

Does the patch switch on (initiate) at this wall shear rate, starting from clean plasma?
Warns if the run reached `t_end` without a steady state, because the answer then depends on
the observation window.
"""
function switches_on(p::SurfaceClotting, patch_len::Real, shear::Real; t_end::Real = 800.0, kw...)
    ch, a, b = surface_vessel(p, patch_len, shear; kw...)
    r = run_surface(p, ch; x0 = a, x1 = b, t_end = t_end)
    r.steady || @warn "switches_on: no steady state by t_end = $(t_end) s (patch $(round(patch_len * 1e6, digits = 2)) um, shear $(shear) s^-1, wall $(round(r.Awall, digits = 3)) nM); the result depends on the observation window" maxlog = 20
    r.on
end

"""
    switch_shear(p, patch_len; lo = 0.5, hi = 400, tol = 0.01, kw...) -> NamedTuple

Critical wall shear rate (s^-1) for a patch of length `patch_len` (m): starting from clean
plasma the patch switches on below it and stays off above it. Geometric bisection to a
relative bracket width `tol`. Returns `(gamma_crit, lo, hi, note)`.
"""
function switch_shear(p::SurfaceClotting, patch_len::Real; lo::Real = 0.5, hi::Real = 400.0,
                      tol::Real = 0.01, t_end::Real = 800.0, kw...)
    f(g) = switches_on(p, patch_len, g; t_end = t_end, kw...)
    f(lo) || return (gamma_crit = NaN, lo = lo, hi = hi, note = "off even at shear $lo")
    f(hi) && return (gamma_crit = NaN, lo = lo, hi = hi, note = "on even at shear $hi")
    while hi / lo > 1 + tol
        mid = sqrt(lo * hi)
        f(mid) ? (lo = mid) : (hi = mid)
    end
    (gamma_crit = sqrt(lo * hi), lo = lo, hi = hi, note = "")
end

"""
    static_switch_length(p; lo = 1e-6, hi = 1e-3, tol = 0.02, kw...) -> NamedTuple

With no flow, the shortest patch that switches on within the window (m).
"""
function static_switch_length(p::SurfaceClotting; lo::Real = 1e-6, hi::Real = 1e-3, tol::Real = 0.02,
                              t_end::Real = 800.0, kw...)
    # a patch must span at least two grid cells to be resolved
    lo = max(lo, 2 * get(kw, :dx, 5e-6))
    f(Lp) = switches_on(p, Lp, 0.0; t_end = t_end, kw...)
    f(lo) && return (patch_crit = NaN, lo = lo, hi = hi,
                     note = "on even at $(round(lo * 1e6, digits = 2)) um, the shortest patch this grid resolves; refine dx")
    f(hi) || return (patch_crit = NaN, lo = lo, hi = hi, note = "off even at $(hi) m")
    while hi / lo > 1 + tol
        mid = sqrt(lo * hi)
        f(mid) ? (hi = mid) : (lo = mid)
    end
    (patch_crit = sqrt(lo * hi), lo = lo, hi = hi, note = "")
end
