# Comparison model: the clotting switch DISSOLVED in the flowing plasma.
#
#     dA/dt + u(y) dA/dx = D (A_xx + A_yy) + R(A),   -D dA/dy|wall = J on the patch
#     R(A) = krate * (A/A0) * (A/A0 - alpha) * (1 - A/A0) * A0
#
# One activator A with a bistable (Nagumo-type: cubic, two stable states) reaction, seeded by a
# constant source on the patch. This was the first Step 2 model; it is kept for comparison. The
# Step 2 model is src/surface.jl, where the amplifying feedback is anchored to the patch
# surface. Unlike the surface model it has no antithrombin term: its only sink is the bistable
# reaction, which returns A below alpha*A0 to zero. In the runs made (see
# scripts/compare_dissolved_switch.jl and refs/step2_notes.md, section 7): with slow kinetics
# (krate 0.5-5 s^-1) the steady state falls smoothly with shear and clean and active starts
# end in the same state; with fast kinetics (15 s^-1) and J = 2e-4 it is bistable at
# 0.5-4 s^-1; clean plasma ignites all or nothing at 1 and 5 s^-1 once J passes about 2.1e-4;
# and for a 200 um patch at 10-40 s^-1 no hysteresis was found (a 400 um patch at 20 s^-1
# ignites steeply and was not checked).

"Parameters of the dissolved-switch model. Concentrations in nM, lengths in m, time in s."
Base.@kwdef struct ReducedClotting
    D::Float64 = 6.47e-11       # thrombin diffusivity (m^2/s)
    A0::Float64 = 100.0         # upper rest state / plateau (nM)
    alpha::Float64 = 0.25       # unstable middle state as a fraction of A0
    krate::Float64 = 0.5        # reaction rate (1/s)
    tf_flux::Float64 = 2.0e-4   # source on the patch (nM*m/s)
end

"Bistable reaction term R(A) (nM/s), elementwise."
function reaction(p::ReducedClotting, A)
    a = A ./ p.A0
    @. p.krate * a * (a - p.alpha) * (1 - a) * p.A0
end
function reaction!(dst, p::ReducedClotting, A)
    k, A0, al = p.krate, p.A0, p.alpha
    @inbounds for i in eachindex(A)
        a = A[i] / A0
        dst[i] = k * a * (a - al) * (1 - a) * A0
    end
    dst
end

"The reaction-diffusion length sqrt(D/krate)."
reaction_length(p::ReducedClotting) = sqrt(p.D / p.krate)

"""
    patch_vessel(p, patch_len, shear; H = 2e-4, margin = 15, res_x = 1.0, res_y = 3.0)
        -> (vessel, x0, x1)

A vessel sized for one patch run, with the grid set in reaction lengths l = sqrt(D/krate):
`res_x` cells per l along the flow, `res_y` across it, and `margin` reaction lengths of
plain wall before and after the patch.
"""
function patch_vessel(p::ReducedClotting, patch_len::Real, shear::Real; H::Real = 2e-4,
                      margin::Real = 15, res_x::Real = 1.0, res_y::Real = 3.0)
    l = reaction_length(p)
    x0 = margin * l
    L = 2 * margin * l + patch_len
    nx = max(8, ceil(Int, L / (l / res_x)))
    ny = max(8, ceil(Int, H / (l / res_y)))
    (Vessel(L = L, H = H, nx = nx, ny = ny, shear = max(Float64(shear), 0.0)), x0, x0 + patch_len)
end

"""
    run_patch(p, ch; x0, x1, t_end = 800, steady_rtol = 1e-6, save = false, A_init = nothing)
        -> NamedTuple

Advance from clean plasma (or from `A_init`) until the field is steady or `t_end` (s) is
reached. Steady means both the peak and the total amount changed by at most `steady_rtol`
(relative) over the last 30 s, after at least 60 s. Returns `(Apeak, total, area_half, t_stop,
reason, steady, A)`: the peak concentration (nM), the total amount (nM*um^2 per unit depth),
and the area (um^2 per unit depth) where A exceeds A0/2.
"""
function run_patch(p::ReducedClotting, ch::Vessel; x0::Real, x1::Real, t_end::Real = 800.0,
                   steady_rtol::Real = 1e-6, save::Bool = false,
                   A_init::Union{AbstractMatrix,Nothing} = nothing)
    A = A_init === nothing ? zeros(ch.nx, ch.ny) : copy(A_init)
    w = TransportWork(ch)
    mask = patch_mask(ch, x0, x1)
    any(mask) || error("run_patch: the patch covers no grid cell; refine the grid")
    J = [mask[i] ? p.tf_flux : 0.0 for i in 1:ch.nx]
    dtt = min(cfl_dt(ch, p.D), 0.05 / p.krate)
    rterm = zeros(ch.nx, ch.ny)
    check = max(1, round(Int, 1.0 / dtt))                  # once per second
    hpeak = Float64[]
    htot = Float64[]
    t = 0.0
    step = 0
    reason = "window"
    while t < t_end - 1e-12
        h = min(dtt, t_end - t)
        transport_step!(A, ch, p.D, h, w; inflow = 0.0, wall_flux = J)
        reaction!(rterm, p, A)
        @inbounds for i in eachindex(A)
            v = A[i] + h * rterm[i]
            A[i] = v > 0 ? v : 0.0
        end
        t += h
        step += 1
        if step % check == 0
            push!(hpeak, maximum(A))
            push!(htot, sum(A))
            # the peak alone is not enough: an active layer can sit at its plateau while its
            # edges are still moving, so the total amount must be steady as well
            if t >= 60 && length(hpeak) > 30 &&
               abs(hpeak[end] - hpeak[end - 30]) <= steady_rtol * max(hpeak[end], eps()) &&
               abs(htot[end] - htot[end - 30]) <= steady_rtol * max(htot[end], eps())
                reason = "steady"
                break
            end
        end
    end
    cell = ch.dx * ch.dy * 1e12                            # um^2
    (Apeak = maximum(A), total = sum(A) * cell, area_half = count(>(0.5 * p.A0), A) * cell,
     t_stop = t, reason = reason, steady = reason == "steady", A = save ? A : nothing)
end
