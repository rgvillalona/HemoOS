# FEDSM step: pulsatile flow. The heartbeat's pulse carried through a network of compliant vessels.
#
# Up to here every network was solved for steady flow (`network_flow`): one pressure per node, one
# flow per segment, Poiseuille's law in every vessel. Here the inflow beats. A periodic inflow is a
# sum of harmonics of the heart rate, and because every equation below is linear each harmonic can
# be solved on its own and the waveforms added back together afterwards.
#
# For one harmonic of angular frequency omega the pressure P(x) and flow Q(x) along a segment are
# complex amplitudes (the signal is Re(P exp(i omega t))) and obey the linear one-dimensional
# equations of a transmission line:
#
#     dP/dx = -Z' Q        Z' = series impedance per unit length: the blood's viscosity and inertia
#     dQ/dx = -Y' P        Y' = i omega C' / (1 + i omega tau): the wall stretching (compliance C'
#                          per unit length; tau > 0 gives a viscoelastic, Voigt wall)
#
# Z' is Womersley's: oscillatory flow in a straight tube, exact for a rigid wall and the usual
# choice in linear one-dimensional models. At zero frequency it is Poiseuille's resistance
# 128 mu / (pi d^4); at low frequency it adds the inertance 4 rho / (3 pi r^2); at high frequency
# it tends to the inviscid i omega rho / A. In capillaries the Womersley number is about 0.005, so
# there a segment is a resistance with some compliance; in the aorta it is 10 to 20.
#
# A segment of length L joining nodes a and b is then exactly a two-port. With x^2 = Z' Y' L^2,
#
#     Q_a = y1 P_a - y2 P_b,   Q_b = y2 P_a - y1 P_b,
#     y1 = (x coth x) / (Z' L),   y2 = (x / sinh x) / (Z' L),
#
# Q_a entering the segment at a and Q_b leaving it at b. Both factors depend on x^2 only, so the
# square root's sign never matters, and at zero frequency (x = 0) y1 = y2 = 1 / (Z' L), the
# Poiseuille conductance: the matrix below is then the steady solver's.
#
# The nodal matrix of a network is assembled as in `network_flow` (flows into every inner node add
# up to zero) but is complex symmetric, not Hermitian, and is solved by dense LU. Boundary nodes
# have a held pressure, a prescribed inflow, or (outlets) a terminal impedance to a reference
# pressure. Nothing here depends on which way blood flows, so open loops are fine.
#
# What is left out: the nonlinear terms of the one-dimensional equations (convection and a
# pressure-dependent area), red-cell effects other than a viscosity per segment, and energy lost
# at junctions. A published benchmark measures what the first of these costs.

"""
    womersley_number(r, omega; rho = 1050.0, viscosity = 3.5e-3) -> Float64

The Womersley number `r * sqrt(omega * rho / viscosity)` of a vessel of radius `r` (m) at angular
frequency `omega` (rad/s), for blood of density `rho` (kg/m^3) and viscosity (Pa s).
"""
womersley_number(r::Real, omega::Real; rho::Real = 1050.0, viscosity::Real = 3.5e-3) = r * sqrt(omega * rho / viscosity)

"""
    bessel_j0j1(z) -> (J0(z), J1(z))

Bessel functions of the first kind, orders 0 and 1, at a complex (or real) argument, summed from
their power series. Accurate to a few units in the last place for |z| up to about 5 and to about
1e-13 relative for |z| up to 20 along the Womersley line `z = x * exp(3 pi i / 4)`; meant for
checks (`ber(x) + i bei(x) = J0(x exp(3 pi i / 4))`), not for large arguments.
"""
function bessel_j0j1(z::Number)
    zc = complex(float(z))
    q = -zc^2 / 4
    j0 = zero(zc); j1 = zero(zc)
    t0 = one(zc); t1 = zc / 2                              # k-th terms of J0 and J1
    k = 0
    while true
        j0 += t0; j1 += t1
        k += 1
        t0 *= q / (k * k)
        t1 *= q / (k * (k + 1))
        if abs(t0) <= eps(Float64) * abs(j0) && abs(t1) <= eps(Float64) * abs(j1) && k > 2
            break
        end
        k > 500 && break
    end
    z isa Real ? (real(j0), real(j1)) : (j0, j1)
end

# J1(z) / J0(z) by the continued fraction J_n / J_(n-1) = 1 / (2n / z - J_(n+1) / J_n), summed
# backwards from far beyond |z| (the minimal solution, so the backward recurrence is stable).
function _j1_over_j0(z::Complex)
    n = ceil(Int, abs(z)) + 60
    r = zero(z)
    for k in n:-1:1
        r = 1 / (2k / z - r)
    end
    r
end

# Womersley's series impedance divided by Poiseuille's, as a ratio of two power series in
# t = -i alpha^2 / 4, so that nothing cancels at small alpha:
#     Z' / R0 = D(t) / E(t),  D = sum (-t)^k / (k!)^2,  E = sum (-t)^k 2 / (k! (k + 2)!).
function _womersley_series(alpha2::Real)
    t = -im * alpha2 / 4
    D = complex(1.0); E = complex(1.0)
    dk = complex(1.0); ek = complex(1.0)
    for k in 1:200
        dk *= -t / (k * k)
        ek *= -t / (k * (k + 2))                           # 2/(k!(k+2)!) from 2/((k-1)!(k+1)!)
        D += dk; E += ek
        abs(dk) <= eps(Float64) * abs(D) && abs(ek) <= eps(Float64) * abs(E) && break
    end
    D / E
end

"""
    womersley_impedance(r, omega; rho = 1050.0, viscosity = 3.5e-3) -> ComplexF64

Womersley's series impedance per unit length Z' (Pa s / m^4) of a straight tube of radius `r` (m)
for oscillatory flow at angular frequency `omega` (rad/s): the pressure gradient per unit flow,
`dP/dx = -Z' Q`. At `omega = 0` it is Poiseuille's `8 mu / (pi r^4)`.

With `alpha` the Womersley number, `Z' = i omega rho / (A (1 - F10))`, `F10 = 2 J1(z) / (z J0(z))`
and `z = alpha exp(3 pi i / 4)`. For `alpha <= 4` it is summed as a ratio of two series that start
at Poiseuille's value (no cancellation at small `alpha`); above, from a continued fraction for
`J1/J0` (no overflow at large `alpha`).
"""
function womersley_impedance(r::Real, omega::Real; rho::Real = 1050.0, viscosity::Real = 3.5e-3)
    (r > 0 && rho > 0 && viscosity > 0) || throw(ArgumentError("womersley_impedance: radius, density and viscosity must be positive"))
    omega >= 0 || throw(ArgumentError("womersley_impedance: the angular frequency cannot be negative"))
    R0 = 8 * viscosity / (pi * r^4)
    omega == 0 && return complex(Float64(R0))
    alpha2 = r^2 * omega * rho / viscosity
    if alpha2 <= 16
        return R0 * _womersley_series(alpha2)
    end
    z = sqrt(alpha2) * cis(3pi / 4)
    F10 = 2 * _j1_over_j0(z) / z
    im * omega * rho / (pi * r^2 * (1 - F10))
end

"""
    compliance_from_wave_speed(d, c0; rho = 1050.0) -> Float64

The compliance per unit length C' = A / (rho c0^2) (m^2/Pa) of a vessel of diameter `d` (m) in which
a pressure wave travels at `c0` (m/s) (the Moens-Korteweg speed).
"""
function compliance_from_wave_speed(d::Real, c0::Real; rho::Real = 1050.0)
    (d > 0 && c0 > 0 && rho > 0) || throw(ArgumentError("compliance_from_wave_speed: arguments must be positive"))
    pi * d^2 / 4 / (rho * c0^2)
end

"""
    wall_compliance(d, E, h; nu = 0.5) -> Float64

The compliance per unit length C' = dA/dp = 2 pi r^3 (1 - nu^2) / (E h) (m^2/Pa) of a thin elastic
wall: diameter `d` (m), Young's modulus `E` (Pa), thickness `h` (m), Poisson's ratio `nu` (the wall
held lengthwise).
"""
function wall_compliance(d::Real, E::Real, h::Real; nu::Real = 0.5)
    (d > 0 && E > 0 && h > 0) || throw(ArgumentError("wall_compliance: diameter, modulus and thickness must be positive"))
    0 <= nu < 1 || throw(ArgumentError("wall_compliance: Poisson's ratio must lie in [0, 1)"))
    r = d / 2
    2pi * r^3 * (1 - nu^2) / (E * h)
end

# x coth x and x / sinh x for x^2 = s: a series near zero, the closed form elsewhere (written with
# exp(-x), Re x >= 0, so that long lossy lines do not overflow).
function _line_factors(s::Complex)
    if abs(s) < 1e-2
        c = 1 + s * (1 / 3 + s * (-1 / 45 + s * (2 / 945 + s * (-1 / 4725 + s * (2 / 93555)))))
        d = 1 + s * (-1 / 6 + s * (7 / 360 + s * (-31 / 15120 + s * (127 / 604800 + s * (-73 / 3421440)))))
        return c, d
    end
    x = sqrt(s)
    e2 = exp(-2x)
    x * (1 + e2) / (1 - e2), 2x * exp(-x) / (1 - e2)
end

"""
    line_admittance(Zs, Ys, L) -> (y1, y2)

The two-port of a uniform transmission line of length `L` (m) with series impedance `Zs` and shunt
admittance `Ys` per unit length: `Q_a = y1 P_a - y2 P_b` enters at end a, `Q_b = y2 P_a - y1 P_b`
leaves at end b. With `Ys = 0` both equal the conductance `1 / (Zs L)`.
"""
function line_admittance(Zs::Number, Ys::Number, L::Real)
    L > 0 || throw(ArgumentError("line_admittance: the length must be positive"))
    c, d = _line_factors(complex(float(Zs * Ys * L^2)))
    g = 1 / (Zs * L)
    g * c, g * d
end

_per_item(v::Number, n, what, fname) = fill(v, n)
function _per_item(v::AbstractVector, n, what, fname)
    length(v) == n || throw(ArgumentError("$fname: one $what is needed for each of the $n"))
    collect(v)
end

"""
    harmonic_flow(net, omega; compliance, rho = 1050.0, viscosity = 3.5e-3, wall_time = 0.0,
                  open = trues(nsegments(net)), inlet_pressure = nothing, inflow = nothing,
                  outlet_pressure = 0.0, outlet_impedance = nothing) -> NamedTuple

One harmonic, of angular frequency `omega` (rad/s), of the pulsatile flow through the open segments
of `net`. Every segment is a transmission line (see the file header): Womersley's series impedance
for its diameter, `viscosity` (Pa s; one value, or one per segment) and `rho` (kg/m^3), and a
shunt admittance `i omega C' / (1 + i omega tau)` from its `compliance` C' per unit length (m^2/Pa;
one value or one per segment) and `wall_time` tau (s; 0 for an elastic wall).

Exactly one of `inlet_pressure` (complex amplitude held at each inlet; one value or one per
inlet) and `inflow` (complex flow amplitude entering at each inlet, m^3/s) is given. Outlets are
held at `outlet_pressure`, or, with `outlet_impedance` (Pa s/m^3; one value or one per outlet),
joined to `outlet_pressure` through that impedance.

At `omega = 0` with held pressures this is the steady problem: the pressures and flows equal those
of `network_flow` with the same viscosity.

Returns `pressure` (complex, one per node; NaN where no open path reaches a boundary node),
`flow_in` and `flow_out` (complex, per segment: entering at `from`, leaving at `to`; equal at zero
frequency), `inflow` (per inlet), `outflow` (per outlet), `power` (time-averaged power lost in each
segment, W: `Re(P_a conj(Q_a) - P_b conj(Q_b)) / 2`, without the 1/2 at zero frequency),
`power_in` (entering through the inlets), `power_out` (leaving through the outlets), `joined`
and `imbalance` (largest flow residual at a node over the largest segment flow).
"""
function harmonic_flow(net::VesselNetwork, omega::Real; compliance, rho::Real = 1050.0, viscosity = 3.5e-3, wall_time = 0.0,
                       open::AbstractVector{Bool} = trues(nsegments(net)), inlet_pressure = nothing, inflow = nothing,
                       outlet_pressure = 0.0, outlet_impedance = nothing)
    fn = "harmonic_flow"
    nn = nnodes(net); ns = nsegments(net)
    omega >= 0 || throw(ArgumentError("$fn: the angular frequency cannot be negative"))
    rho > 0 || throw(ArgumentError("$fn: the density must be positive"))
    length(open) == ns || throw(ArgumentError("$fn: one open flag per segment is needed"))
    mu = Float64.(_per_item(viscosity, ns, "viscosity", fn))
    C = Float64.(_per_item(compliance, ns, "compliance", fn))
    tau = Float64.(_per_item(wall_time, ns, "wall time", fn))
    all(>(0), mu) || throw(ArgumentError("$fn: viscosities must be positive"))
    all(>=(0), C) || throw(ArgumentError("$fn: compliances cannot be negative"))
    all(>=(0), tau) || throw(ArgumentError("$fn: wall times cannot be negative"))
    (inlet_pressure === nothing) == (inflow === nothing) &&
        throw(ArgumentError("$fn: give exactly one of inlet_pressure and inflow"))
    nin = length(net.inlets); nout = length(net.outlets)
    pin = inlet_pressure === nothing ? nothing : ComplexF64.(_per_item(inlet_pressure, nin, "inlet pressure", fn))
    qin = inflow === nothing ? nothing : ComplexF64.(_per_item(inflow, nin, "inflow", fn))
    pout = ComplexF64.(_per_item(outlet_pressure, nout, "outlet pressure", fn))
    zout = outlet_impedance === nothing ? nothing : ComplexF64.(_per_item(outlet_impedance, nout, "outlet impedance", fn))
    zout === nothing || all(z -> z != 0 && isfinite(z), zout) || throw(ArgumentError("$fn: outlet impedances must be finite and not zero"))

    # the two-port of every open segment
    y1 = zeros(ComplexF64, ns); y2 = zeros(ComplexF64, ns)
    for e in 1:ns
        open[e] || continue
        Zs = womersley_impedance(net.diam[e] / 2, omega; rho = rho, viscosity = mu[e])
        Ys = im * omega * C[e] / (1 + im * omega * tau[e])
        y1[e], y2[e] = line_admittance(Zs, Ys, net.len[e])
    end

    # nodes joined to a boundary node through open segments
    nbrs = [Tuple{Int,Int}[] for _ in 1:nn]
    for e in 1:ns
        open[e] || continue
        push!(nbrs[net.from[e]], (net.to[e], e)); push!(nbrs[net.to[e]], (net.from[e], e))
    end
    held = falses(nn)
    pin === nothing || (held[net.inlets] .= true)
    zout === nothing && (held[net.outlets] .= true)
    joined = falses(nn); joined[net.inlets] .= true; joined[net.outlets] .= true
    stack = findall(joined)
    while !isempty(stack)
        k = pop!(stack)
        for (m, _) in nbrs[k]
            joined[m] || (joined[m] = true; push!(stack, m))
        end
    end

    P = fill(complex(NaN, NaN), nn)
    pin === nothing || (P[net.inlets] .= pin)
    zout === nothing && (P[net.outlets] .= pout)
    free = [k for k in 1:nn if joined[k] && !held[k]]
    if !isempty(free)
        idx = zeros(Int, nn); idx[free] .= 1:length(free)
        scale = maximum(abs, y1)                             # rows scaled to order one
        scale > 0 || (scale = 1.0)
        A = zeros(ComplexF64, length(free), length(free)); rhs = zeros(ComplexF64, length(free))
        for e in 1:ns
            (open[e] && joined[net.from[e]]) || continue
            i, j = net.from[e], net.to[e]
            ii, jj = idx[i], idx[j]
            a1 = y1[e] / scale; a2 = y2[e] / scale
            if ii > 0
                A[ii, ii] += a1
                jj > 0 ? (A[ii, jj] -= a2) : (rhs[ii] += a2 * P[j])
            end
            if jj > 0
                A[jj, jj] += a1
                ii > 0 ? (A[jj, ii] -= a2) : (rhs[jj] += a2 * P[i])
            end
        end
        if qin !== nothing
            for (m, k) in enumerate(net.inlets)
                rhs[idx[k]] += qin[m] / scale
            end
        end
        if zout !== nothing
            for (m, k) in enumerate(net.outlets)
                A[idx[k], idx[k]] += 1 / (zout[m] * scale)
                rhs[idx[k]] += pout[m] / (zout[m] * scale)
            end
        end
        P[free] = lu(A) \ rhs
    end

    Qa = zeros(ComplexF64, ns); Qb = zeros(ComplexF64, ns)
    for e in 1:ns
        (open[e] && joined[net.from[e]]) || continue
        pa, pb = P[net.from[e]], P[net.to[e]]
        Qa[e] = y1[e] * pa - y2[e] * pb
        Qb[e] = y2[e] * pa - y1[e] * pb
    end
    out_of(k) = sum((net.from[e] == k ? Qa[e] : -Qb[e]) for (_, e) in nbrs[k]; init = zero(ComplexF64))
    q_in = [out_of(k) for k in net.inlets]
    q_out = [-out_of(k) for k in net.outlets]
    half = omega == 0 ? 1.0 : 0.5
    pw(p, q) = half * real(p * conj(q))
    power = [(open[e] && joined[net.from[e]]) ? pw(P[net.from[e]], Qa[e]) - pw(P[net.to[e]], Qb[e]) : 0.0 for e in 1:ns]
    power_in = sum(pw(P[k], q_in[m]) for (m, k) in enumerate(net.inlets))
    power_out = sum(pw(P[k], q_out[m]) for (m, k) in enumerate(net.outlets))
    # flow residuals at the nodes whose pressure was solved for
    qmax = max(maximum(abs, Qa), maximum(abs, Qb))
    worst = 0.0
    for k in free
        r = out_of(k)
        if qin !== nothing && k in net.inlets
            r -= qin[findfirst(==(k), net.inlets)]
        elseif zout !== nothing && k in net.outlets
            m = findfirst(==(k), net.outlets)
            r += (P[k] - pout[m]) / zout[m]
        end
        worst = max(worst, abs(r))
    end
    imbalance = qmax == 0 ? 0.0 : worst / qmax
    (pressure = P, flow_in = Qa, flow_out = Qb, inflow = q_in, outflow = q_out, power = power,
     power_in = power_in, power_out = power_out, joined = joined, imbalance = imbalance)
end
