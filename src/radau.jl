# Three-stage Radau IIA (order 5; Hairer & Wanner, Solving ODEs II, Sect. IV.8) with a
# simplified Newton iteration on the stage equations and step-doubling error control.
# Written from the tableau so that no external solver is needed; see test/runtests.jl for
# the exact-solution and order checks that guard it.

const RADAU_C = ((4 - sqrt(6)) / 10, (4 + sqrt(6)) / 10, 1.0)
const RADAU_A = [(88 - 7sqrt(6))/360      (296 - 169sqrt(6))/1800   (-2 + 3sqrt(6))/225;
                 (296 + 169sqrt(6))/1800  (88 + 7sqrt(6))/360       (-2 - 3sqrt(6))/225;
                 (16 - sqrt(6))/36        (16 + sqrt(6))/36         1/9]

mutable struct RadauStats
    steps::Int
    rejected::Int
    newton_iters::Int
    newton_failures::Int
    jac_evals::Int
    f_evals::Int
end
RadauStats() = RadauStats(0, 0, 0, 0, 0, 0)

struct RadauWork{F,G}
    n::Int
    f!::F
    jac!::G
    J::Matrix{Float64}
    M::Matrix{Float64}
    Z::Vector{Float64}
    R::Vector{Float64}
    Ystage::Vector{Vector{Float64}}
    Fstage::Vector{Vector{Float64}}
    maxiter::Int
end
RadauWork(n, f!, jac!; maxiter = 12) = RadauWork(n, f!, jac!, zeros(n, n), zeros(3n, 3n), zeros(3n),
                                                 zeros(3n), [zeros(n) for _ in 1:3], [zeros(n) for _ in 1:3], maxiter)

"""
    radau_step!(ws, y, t, h, rtol, atol, stats) -> (converged, ynew)

One Radau IIA step of size h from (t, y). The stage increments Z solve
Z = h (A ⊗ I) F(y + Z); the Jacobian is frozen at (t, y) for the Newton iteration.
"""
function radau_step!(ws::RadauWork, y::AbstractVector, t::Real, h::Real, rtol::Real, atol::Real, stats::RadauStats)
    n = ws.n
    A = RADAU_A
    ws.jac!(ws.J, y, t)
    stats.jac_evals += 1
    M = ws.M
    fill!(M, 0.0)
    @inbounds for I in 1:3, Jb in 1:3
        a = h * A[I, Jb]
        for q in 1:n, p in 1:n
            M[(I - 1) * n + p, (Jb - 1) * n + q] = -a * ws.J[p, q]
        end
    end
    @inbounds for i in 1:3n
        M[i, i] += 1.0
    end
    F = lu!(M)
    Z = ws.Z
    fill!(Z, 0.0)
    converged = false
    nrmprev = Inf
    for iter in 1:ws.maxiter
        for I in 1:3
            yi = ws.Ystage[I]
            @inbounds for i in 1:n
                yi[i] = y[i] + Z[(I - 1) * n + i]
            end
            ws.f!(ws.Fstage[I], yi, t + RADAU_C[I] * h)
            stats.f_evals += 1
        end
        R = ws.R   # residual G(Z) = Z - h (A ⊗ I) F
        @inbounds for I in 1:3
            off = (I - 1) * n
            for i in 1:n
                g = Z[off + i]
                for Jb in 1:3
                    g -= h * A[I, Jb] * ws.Fstage[Jb][i]
                end
                R[off + i] = g
            end
        end
        ldiv!(F, R)          # R <- M \ G  (the Newton increment)
        Z .-= R
        stats.newton_iters += 1
        nrm = 0.0
        @inbounds for I in 1:3, i in 1:n
            sc = atol + rtol * abs(y[i])
            nrm = max(nrm, abs(R[(I - 1) * n + i]) / sc)
        end
        if nrm <= 0.03 || (iter >= 4 && nrm < 0.5 && nrm > 0.5 * nrmprev)
            converged = true
            break
        end
        if iter > 1 && nrm > 4 * nrmprev
            break
        end
        nrmprev = nrm
    end
    converged || return (false, y)
    ynew = similar(y)
    @inbounds for i in 1:n
        ynew[i] = y[i] + Z[2n + i]      # stiffly accurate: y_{n+1} = y_n + Z_3
    end
    (true, ynew)
end

"""
    radau5(f!, jac!, y0, (t0, t1); saveat, rtol = 1e-8, atol = 1e-18, h0, hmax, maxsteps, nonneg = true)

Adaptive stiff integration. `f!(dy, y, t)` and `jac!(J, y, t)` fill `dy` and `J` in place.
Error control by step doubling (one step of h against two of h/2); the two-half-step result
is kept. Steps land exactly on every time in `saveat`. Returns `(t, Y, stats)` with `Y`
of size `length(y0) × length(t)`. With `nonneg`, negative values below `atol` are set to 0.
"""
function radau5(f!, jac!, y0::AbstractVector{<:Real}, tspan::Tuple{<:Real,<:Real};
                saveat::AbstractVector{<:Real} = range(tspan[1], tspan[2], length = 1001),
                rtol::Real = 1e-8, atol::Real = 1e-18, h0 = nothing, hmax::Real = Inf,
                maxsteps::Int = 10_000_000, nonneg::Bool = true, maxiter::Int = 12)
    t0, t1 = Float64(tspan[1]), Float64(tspan[2])
    t1 > t0 || error("radau5: need t1 > t0")
    y = Float64.(collect(y0))
    n = length(y)
    ws = RadauWork(n, f!, jac!; maxiter = maxiter)
    tsave = Float64.(collect(saveat))
    (issorted(tsave) && tsave[1] >= t0 && tsave[end] <= t1) || error("radau5: saveat must be sorted and inside tspan")
    Y = zeros(n, length(tsave))
    isave = 1
    if tsave[1] == t0
        Y[:, 1] = y
        isave = 2
    end
    stats = RadauStats()
    t = t0
    hctrl = h0 === nothing ? 1e-6 * (t1 - t0) : Float64(h0)
    hctrl = min(hctrl, hmax)
    while t < t1
        stats.steps + stats.rejected > maxsteps && error("radau5: more than $maxsteps steps")
        tnext = isave <= length(tsave) ? tsave[isave] : t1
        h = hctrl
        hitting = false
        if t + h >= tnext - 1e-10 * max(1.0, abs(tnext))
            h = tnext - t
            hitting = true
        end
        ok1, ybig = radau_step!(ws, y, t, h, rtol, atol, stats)
        ok2, ymid = ok1 ? radau_step!(ws, y, t, h / 2, rtol, atol, stats) : (false, y)
        ok3, ysmall = ok2 ? radau_step!(ws, ymid, t + h / 2, h / 2, rtol, atol, stats) : (false, y)
        if !(ok1 && ok2 && ok3)
            stats.newton_failures += 1
            hctrl = h * 0.25
            hctrl < 1e-14 * max(1.0, abs(t)) && error("radau5: step size underflow at t = $t")
            continue
        end
        err = 0.0
        @inbounds for i in 1:n
            sc = atol + rtol * max(abs(y[i]), abs(ysmall[i]))
            err = max(err, abs(ysmall[i] - ybig[i]) / sc)
        end
        err /= 31.0                      # local error of the two-half-step result, order 5
        fac = err == 0.0 ? 5.0 : clamp(0.9 * err^(-1 / 6), 0.2, 5.0)
        if err <= 1.0
            t = hitting ? tnext : t + h
            y = ysmall
            if nonneg
                @inbounds for i in 1:n
                    if y[i] < 0.0 && -y[i] <= atol
                        y[i] = 0.0
                    end
                end
            end
            stats.steps += 1
            if hitting
                Y[:, isave] = y
                isave += 1
            end
            hctrl = hitting ? max(hctrl, min(h * fac, hmax)) : min(h * fac, hmax)
        else
            stats.rejected += 1
            hctrl = h * clamp(0.9 * err^(-1 / 6), 0.1, 0.5)
        end
    end
    (tsave, Y, stats)
end

"""
    radau_fixed(f!, jac!, y0, (t0, t1), nsteps) -> y(t1)

Fixed-step Radau IIA with `nsteps` equal steps and no error control. Used by the tests to
check the order of the method.
"""
function radau_fixed(f!, jac!, y0::AbstractVector{<:Real}, tspan::Tuple{<:Real,<:Real}, nsteps::Int;
                     rtol::Real = 1e-12, atol::Real = 1e-14)
    y = Float64.(collect(y0))
    ws = RadauWork(length(y), f!, jac!; maxiter = 30)
    stats = RadauStats()
    h = (tspan[2] - tspan[1]) / nsteps
    t = Float64(tspan[1])
    for _ in 1:nsteps
        ok, y = radau_step!(ws, y, t, h, rtol, atol, stats)
        ok || error("radau_fixed: Newton did not converge at t = $t")
        t += h
    end
    y
end
