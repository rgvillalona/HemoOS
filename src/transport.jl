# Step 2: transport of clotting species in a straight vessel.
#
# Plane channel of height H and length L. Poiseuille flow with wall shear rate `shear`
# at the lower wall (y = 0), where the tissue-factor patch sits:
#
#     u(y) = shear * y * (1 - y/H)          u(0) = u(H) = 0, du/dy|_0 = shear
#
# Each soluble species obeys  dc/dt + u(y) dc/dx = D (d2c/dx2 + d2c/dy2).
# Advection and x-diffusion are explicit (upwind / central); y-diffusion is implicit
# (tridiagonal per column), because the concentration boundary layer at the wall is thin.
# Walls are no-flux apart from any surface source over the patch; the inlet is Dirichlet
# and the outlet is zero-gradient.

"""
    Vessel(; L, H, nx, ny, shear)
    Vessel(; L, H, nx, ny, u)

A rectangular vessel (plane channel) discretised into `nx` by `ny` finite volumes. Give `shear` (s^-1)
for a Poiseuille profile, or `u` (m/s, length `ny`) for an arbitrary one, which the tests
use for uniform flow.
"""
struct Vessel
    L::Float64
    H::Float64
    nx::Int
    ny::Int
    dx::Float64
    dy::Float64
    yc::Vector{Float64}
    u::Vector{Float64}
    shear::Float64
end

function Vessel(; L::Real, H::Real, nx::Integer, ny::Integer,
                 shear::Union{Real,Nothing} = nothing, u::Union{AbstractVector,Nothing} = nothing)
    (nx > 0 && ny > 0) || throw(ArgumentError("Vessel: nx and ny must be positive"))
    (shear === nothing) == (u === nothing) && throw(ArgumentError("Vessel: give exactly one of shear or u"))
    dx, dy = L / nx, H / ny
    yc = [(j - 0.5) * dy for j in 1:ny]
    uu = u === nothing ? [shear * y * (1 - y / H) for y in yc] : Float64.(collect(u))
    length(uu) == ny || throw(ArgumentError("Vessel: u must have ny entries"))
    Vessel(Float64(L), Float64(H), Int(nx), Int(ny), dx, dy, yc, uu, shear === nothing ? NaN : Float64(shear))
end

"Mean velocity over the channel height (m/s)."
mean_velocity(ch::Vessel) = sum(ch.u) / length(ch.u)

"Peclet number for a species of diffusivity D over the channel length."
peclet(ch::Vessel, D::Real) = mean_velocity(ch) * ch.L / D

"""
    cfl_dt(ch, D; safety = 0.4)

Largest stable step for the explicit x-sweep (advection plus x-diffusion). The implicit
y-sweep imposes no limit of its own.
"""
function cfl_dt(ch::Vessel, D::Real; safety::Real = 0.4)
    umax = maximum(abs, ch.u)
    inv = umax / ch.dx + 2D / ch.dx^2
    inv <= 0 && return Inf
    safety / inv
end

"Solve a tridiagonal system in place (Thomas algorithm). `b` is overwritten."
function _thomas!(x::AbstractVector, a::AbstractVector, b::AbstractVector,
                  c::AbstractVector, d::AbstractVector, cp::AbstractVector, dp::AbstractVector)
    n = length(d)
    cp[1] = c[1] / b[1]
    dp[1] = d[1] / b[1]
    @inbounds for i in 2:n
        m = b[i] - a[i] * cp[i - 1]
        abs(m) < 1e-300 && error("transport: singular tridiagonal system")
        cp[i] = c[i] / m
        dp[i] = (d[i] - a[i] * dp[i - 1]) / m
    end
    x[n] = dp[n]
    @inbounds for i in (n - 1):-1:1
        x[i] = dp[i] - cp[i] * x[i + 1]
    end
    x
end

"Workspace for the y-sweep, allocated once per run."
struct TransportWork
    a::Vector{Float64}
    b::Vector{Float64}
    c::Vector{Float64}
    d::Vector{Float64}
    cp::Vector{Float64}
    dp::Vector{Float64}
    col::Vector{Float64}
    star::Matrix{Float64}
end
TransportWork(ch::Vessel) = TransportWork(zeros(ch.ny), zeros(ch.ny), zeros(ch.ny), zeros(ch.ny),
                                           zeros(ch.ny), zeros(ch.ny), zeros(ch.ny), zeros(ch.nx, ch.ny))

"""
    transport_step!(c, ch, D, dt, work; inflow, wall_flux)

Advance one field `c` (size `nx` by `ny`, in mol/m^3) by `dt`. `inflow` is the inlet
concentration (a scalar or a length-`ny` profile); `wall_flux` is a length-`nx` surface
flux into the fluid at the lower wall in mol/(m^2 s), zero away from the patch.
"""
function transport_step!(c::AbstractMatrix, ch::Vessel, D::Real, dt::Real, w::TransportWork;
                         inflow = 0.0, wall_flux = nothing)
    nx, ny, dx, dy = ch.nx, ch.ny, ch.dx, ch.dy
    cin = inflow isa Number ? fill(Float64(inflow), ny) : Float64.(collect(inflow))
    length(cin) == ny || throw(ArgumentError("transport_step!: inflow must be scalar or length ny"))
    star = w.star

    # --- explicit sweep in x: upwind advection (u >= 0) and central diffusion -------
    @inbounds for j in 1:ny
        uj = ch.u[j]
        for i in 1:nx
            cm = i == 1 ? cin[j] : c[i - 1, j]
            cp_ = i == nx ? c[nx, j] : c[i + 1, j]       # zero-gradient outlet
            adv = -uj * (c[i, j] - cm) / dx
            dif = D * (cp_ - 2c[i, j] + cm) / dx^2
            star[i, j] = c[i, j] + dt * (adv + dif)
        end
    end

    # --- surface source at the lower wall over the patch ---------------------------
    if wall_flux !== nothing
        length(wall_flux) == nx || throw(ArgumentError("transport_step!: wall_flux must have nx entries"))
        @inbounds for i in 1:nx
            star[i, 1] += dt * wall_flux[i] / dy
        end
    end

    # --- implicit sweep in y: diffusion with no-flux walls -------------------------
    r = D * dt / dy^2
    a, b, cc, d, cp, dp, col = w.a, w.b, w.c, w.d, w.cp, w.dp, w.col
    @inbounds for j in 1:ny
        a[j] = j == 1 ? 0.0 : -r
        cc[j] = j == ny ? 0.0 : -r
        b[j] = 1 + r * ((j == 1 || j == ny) ? 1 : 2)
    end
    @inbounds for i in 1:nx
        for j in 1:ny
            d[j] = star[i, j]
        end
        _thomas!(col, a, b, cc, d, cp, dp)
        for j in 1:ny
            c[i, j] = col[j]
        end
    end
    c
end

"""
    patch_mask(ch, x0, x1) -> Vector{Bool}

Which x-cells lie inside the patch spanning `x0` to `x1` (metres from the inlet).
"""
patch_mask(ch::Vessel, x0::Real, x1::Real) =
    [((i - 0.5) * ch.dx) >= x0 && ((i - 0.5) * ch.dx) <= x1 for i in 1:ch.nx]

"""
    leveque_thickness(x, D, shear)

Concentration boundary-layer thickness for a wall source in a shear flow,
`(9 D x / shear)^(1/3)`. Step 2's grid must resolve this at the patch.
"""
leveque_thickness(x::Real, D::Real, shear::Real) = cbrt(9 * D * x / shear)
