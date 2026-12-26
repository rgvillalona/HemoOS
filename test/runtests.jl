# HemoOS test suite. Uses only Base: a small harness stands in for the Test stdlib.
#
#   julia --project=. test/runtests.jl
#
# Exits with status 1 if anything fails, so it can be used in a check script.

using HemoOS
using LinearAlgebra

const PASSED = Ref(0)
const FAILED = Ref(0)
const FAILURES = String[]
const CURRENT = Ref("")

section(name) = (CURRENT[] = name; println("-- ", name))

function record(ok::Bool, what::AbstractString)
    if ok
        PASSED[] += 1
    else
        FAILED[] += 1
        push!(FAILURES, CURRENT[] * ": " * what)
        println("   FAIL  ", what)
    end
end

"Check that an expression is true, reporting the expression text when it is not."
macro t(ex)
    s = string(ex)
    quote
        local ok
        try
            ok = $(esc(ex)) === true
        catch err
            println("   ERROR while evaluating: ", $s, "\n          ", err)
            ok = false
        end
        record(ok, $s)
    end
end

"Check that an expression throws."
macro t_throws(ex)
    s = string(ex)
    quote
        local threw = false
        try
            $(esc(ex))
        catch
            threw = true
        end
        record(threw, "should throw: " * $s)
    end
end

# ---------------------------------------------------------------------------------
section("formatting helpers (replacing Printf)")
@t fmt_fixed(3.14159, 2) == "3.14"
@t fmt_fixed(0.0, 3) == "0.000"
@t fmt_fixed(-2.5, 0) == "-3" || fmt_fixed(-2.5, 0) == "-2"   # round-half behaviour
@t fmt_fixed(1234.5678, 1) == "1234.6"
@t fmt_fixed(0.04, 1) == "0.0"
@t fmt_fixed(-0.004, 2) == "-0.00" || fmt_fixed(-0.004, 2) == "0.00"
@t fmt_sci(1234.0, 2) == "1.23e+03"
@t fmt_sci(0.00031, 1) == "3.1e-04"
@t fmt_sci(-5.0e7, 1) == "-5.0e+07"
@t fmt_sci(0.0, 2) == "0.00e+00"
@t fmt_sci(9.99, 1) == "9.99e+00" || fmt_sci(9.99, 1) == "1.0e+01"
@t fmt_g(0.5) == "0.5"
@t fmt_g(1.0e8) == "1e+08"
@t fmt_g(160.0) == "160"
@t fmt_g(1.0e-3) == "0.001"
@t fmt_int(698.6) == "699"
@t fmt_fixed(1e40, 2) isa String      # falls back rather than overflowing

# ---------------------------------------------------------------------------------
section("radau5: exact solution of a stiff linear problem")
# y' = λ (y - cos t) - sin t,  y(0) = 2  ->  y(t) = cos t + exp(λ t)
let λ = -1000.0
    f!(dy, y, t) = (dy[1] = λ * (y[1] - cos(t)) - sin(t); dy)
    jac!(J, y, t) = (J[1, 1] = λ; J)
    t, Y, stats = radau5(f!, jac!, [2.0], (0.0, 2.0); saveat = [0.0, 0.5, 1.0, 2.0], rtol = 1e-10, atol = 1e-12)
    for (j, tj) in enumerate(t)
        @t abs(Y[1, j] - (cos(tj) + exp(λ * tj))) < 1e-8
    end
    @t stats.steps < 400
end

section("radau: order 5 on a smooth problem (fixed steps)")
# y' = -y + 2 cos t,  y(0) = 1  ->  y(t) = cos t + sin t
let
    f!(dy, y, t) = (dy[1] = -y[1] + 2cos(t); dy)
    jac!(J, y, t) = (J[1, 1] = -1.0; J)
    exact = cos(1.0) + sin(1.0)
    e8 = abs(radau_fixed(f!, jac!, [1.0], (0.0, 1.0), 8)[1] - exact)
    e16 = abs(radau_fixed(f!, jac!, [1.0], (0.0, 1.0), 16)[1] - exact)
    e32 = abs(radau_fixed(f!, jac!, [1.0], (0.0, 1.0), 32)[1] - exact)
    @t e8 > e16 > e32
    @t 20 < e8 / e16 < 45       # order 5 halving the step -> error / 32
    @t 20 < e16 / e32 < 45
end

section("radau5: Robertson problem, conservation and self-consistency")
let
    f!(dy, y, t) = (dy[1] = -0.04y[1] + 1e4 * y[2] * y[3]; dy[3] = 3e7 * y[2]^2; dy[2] = -dy[1] - dy[3]; dy)
    function jac!(J, y, t)
        J[1, 1] = -0.04; J[1, 2] = 1e4 * y[3]; J[1, 3] = 1e4 * y[2]
        J[3, 1] = 0.0;   J[3, 2] = 6e7 * y[2]; J[3, 3] = 0.0
        J[2, 1] = -J[1, 1] - J[3, 1]; J[2, 2] = -J[1, 2] - J[3, 2]; J[2, 3] = -J[1, 3] - J[3, 3]
        J
    end
    t, Y, _ = radau5(f!, jac!, [1.0, 0.0, 0.0], (0.0, 1e5); saveat = [0.0, 40.0, 1e3, 1e5], rtol = 1e-8, atol = 1e-14)
    _, Y2, _ = radau5(f!, jac!, [1.0, 0.0, 0.0], (0.0, 1e5); saveat = [0.0, 40.0, 1e3, 1e5], rtol = 1e-11, atol = 1e-16)
    @t all(abs.(vec(sum(Y, dims = 1)) .- 1.0) .< 1e-10)
    @t maximum(abs.(Y .- Y2) ./ (1e-12 .+ abs.(Y2))) < 1e-5
    @t 0.70 < Y[1, 2] < 0.73        # y1(40) ~ 0.7158
    @t all(Y .>= 0.0)
end

# ---------------------------------------------------------------------------------
section("network: mass action, Jacobian, equilibrium")
let net = ReactionNetwork(["A", "B", "C"],
                          [Reaction(["A", "B"], ["C"], 1e6, "on"), Reaction(["C"], ["A", "B"], 1e-2, "off")])
    c = [1e-6, 2e-6, 5e-7]
    dc = zeros(3)
    rhs!(dc, net, c)
    v = 1e6 * c[1] * c[2] - 1e-2 * c[3]
    @t dc ≈ [-v, -v, v]
    J = zeros(3, 3); jacobian!(J, net, c)
    Jfd = zeros(3, 3)
    for i in 1:3
        h = 1e-7 * max(c[i], 1e-9)
        cp = copy(c); cp[i] += h
        cm = copy(c); cm[i] -= h
        dp, dm = zeros(3), zeros(3)
        rhs!(dp, net, cp); rhs!(dm, net, cm)
        Jfd[:, i] = (dp - dm) / (2h)
    end
    @t maximum(abs.(J - Jfd)) < 1e-6 * maximum(abs.(J))
    t, Y, _ = simulate(net, c, 1e4; saveat = [0.0, 1e4])
    A, B, C = Y[:, end]
    @t abs(1e6 * A * B - 1e-2 * C) / (1e-2 * C) < 1e-6      # equilibrium reached
    @t isapprox(A + C, c[1] + c[3]; rtol = 1e-10)
end

section("network: rejects a bad species name")
@t_throws ReactionNetwork(["A"], [Reaction(["A"], ["Nope"], 1.0)])

# ---------------------------------------------------------------------------------
section("Hockin-Mann: structure")
let net = hockin_mann()
    @t nspecies(net) == 34
    @t length(net.reactions) == 43          # 42 constants; k25 appears twice
    @t length(unique(first.(TABLE))) == 42
    @t all(members -> all(s -> haskey(net.index, s), members), values(CONSERVED))
    @t length(unique(reduce(vcat, collect(values(CONSERVED))))) == 33
end

section("Hockin-Mann: conservation and thrombin generation")
let net = hockin_mann()
    c0 = initial_conditions(net; tf_pM = 5.0)
    t, Y, _ = simulate(net, c0, 1200.0)
    @t maximum(values(conservation(net, Y[:, 1], Y[:, end]))) < 1e-9
    @t all(Y .>= 0.0)
    s = summarize(net, t, Y)
    @t s.t_2nM_s !== nothing && 100 < s.t_2nM_s < 400
    @t 200 < s.peak_nM < 800
    @t isapprox(s.II_consumed_nM, 1400; rtol = 1e-3)
    # cross-implementation check: the same table under SciPy LSODA (rtol 1e-8) gave
    # t(2 nM) = 199.2 s, t(10 nM) = 372.0 s, peak 395.2 nM at 699 s (2026-11-05).
    @t abs(s.t_2nM_s - 199.2) < 3
    @t abs(s.t_10nM_s - 372.0) < 3
    @t abs(s.peak_nM - 395.2) / 395.2 < 0.01
    @t abs(s.t_peak_s - 699.0) < 8
    # TF titration: clot time falls, peak rises
    runs = [summarize(net, simulate(net, initial_conditions(net; tf_pM = tf), 1200.0)[1:2]...) for tf in (5.0, 10.0, 25.0)]
    @t issorted([r.t_2nM_s for r in runs]; rev = true)
    @t issorted([r.peak_nM for r in runs])
    # without ATIII, thrombin is not cleared
    _, Y2, _ = simulate(net, initial_conditions(net; tf_pM = 5.0, changes_nM = Dict("ATIII" => 0.0)), 1200.0)
    thr = thrombin(net, Y2)
    @t thr[end] > 0.5 * maximum(thr)
end

# ---------------------------------------------------------------------------------
section("SBML reader (synthetic file in BioModels style)")
let m = read_sbml(joinpath(@__DIR__, "fixtures", "synthetic_hockin.xml"))
    @t length(m.species) == 11
    @t "TF:VIIa:X" in m.species
    @t m.initial["TF"] ≈ 5e-12                  # initialConcentration
    @t m.initial["ATIII"] ≈ 3.4e-6              # initialAmount, compartment size 1
    @t m.initial["Xa"] == 0.0
    @t [r.id for r in m.reactions] == ["r1", "r2", "r9", "r10", "r38", "rX"]
    byid = Dict(r.id => r for r in m.reactions)
    @t byid["r1"].k ≈ 3.1e-3                    # local parameter
    @t byid["r9"].k ≈ 2.5e7                     # global parameter
    @t byid["r38"].k ≈ 1.5e4                    # the deliberately wrong one
    @t byid["rX"].modifiers == ["VIIa"]         # modifier read as catalyst
    @t byid["r2"].reactants == ["TF", "VII"] && byid["r2"].products == ["TF:VII"]

    cmp = compare_with_table(m)
    agree_k = sort([a.k_index for a in cmp.agree])
    @t 1 in agree_k && 2 in agree_k && 9 in agree_k && 10 in agree_k
    @t [d.k_index for d in cmp.differ] == [38]  # the planted error, and only it
    @t cmp.differ[1].mine ≈ 1.5e3
    @t cmp.differ[1].sbml ≈ 1.5e4
    @t cmp.differ[1].rel > 5
    @t length(cmp.missing_in_sbml) == length(TABLE) - length(cmp.agree) - length(cmp.differ)
    @t any(e -> e.id == "rX", cmp.extra_in_sbml)
end

section("SBML reader: refuses what it cannot parse")
let bad = tempname() * ".xml"
    write(bad, """<?xml version="1.0"?><sbml level="2"><model id="m">
      <listOfSpecies><species id="a" name="A" initialConcentration="1"/></listOfSpecies>
      <listOfReactions><reaction id="r" reversible="true">
        <listOfReactants><speciesReference species="a"/></listOfReactants>
        <listOfProducts/><kineticLaw><math><apply><times/><ci>k</ci><ci>a</ci></apply></math>
        <listOfParameters><parameter id="k" value="1"/></listOfParameters></kineticLaw>
      </reaction></listOfReactions></model></sbml>""")
    @t_throws read_sbml(bad)
    rm(bad)
end

# ---------------------------------------------------------------------------------
section("SBML reader: net-rate laws (kf*A*B - kr*C in one reaction), BioModels style")
let m = read_sbml(joinpath(@__DIR__, "fixtures", "netrate_biomodels_style.xml"))
    ids = [r.id for r in m.reactions]
    # each net-rate reaction becomes a forward and a reverse entry
    @t ids == ["R1", "R1_rev", "R20", "R20_rev", "R23", "R6b", "Rcn"]
    byid = Dict(r.id => r for r in m.reactions)
    @t byid["R1"].k ≈ 3.2e6                   # forward constant, NOT kf*kr = 9920
    @t byid["R1_rev"].k ≈ 3.1e-3              # reverse constant
    @t byid["R1"].reactants == ["TF", "VII"] && byid["R1"].products == ["TF_VII"]
    @t byid["R1_rev"].reactants == ["TF_VII"] && byid["R1_rev"].products == ["TF", "VII"]
    @t byid["R20"].k ≈ 9.0e5 && byid["R20_rev"].k ≈ 3.6e-4
    @t byid["R23"].k ≈ 1500.0                 # one-way, compartment factor of size 1 ignored
    @t byid["R6b"].k ≈ 6.0
    @t byid["Rcn"].k ≈ 19.0                  # literal 2 times parameter 9.5
    @t m.initial["TF"] ≈ 2.5e-11              # the file's 25 pM default
    # the comparison must now match these against TABLE by reaction, despite _ vs : naming
    cmp = compare_with_table(m)
    got = Dict(a.k_index => a.sbml for a in cmp.agree)
    @t haskey(got, 1) && haskey(got, 2) && haskey(got, 33) && haskey(got, 34) && haskey(got, 38) && haskey(got, 10)
    @t isempty(cmp.differ)
    @t [e.id for e in cmp.extra_in_sbml] == ["Rcn"]
end

section("SBML reader: refuses a <plus/> rate law rather than guessing")
let bad = tempname() * ".xml"
    write(bad, """<?xml version="1.0"?><sbml level="2"><model id="m">
      <listOfSpecies><species id="A" name="A" initialConcentration="1"/><species id="B" name="B" initialConcentration="0"/></listOfSpecies>
      <listOfReactions><reaction id="r" reversible="false">
        <listOfReactants><speciesReference species="A"/></listOfReactants>
        <listOfProducts><speciesReference species="B"/></listOfProducts>
        <kineticLaw><math><apply><plus/><apply><times/><ci>k</ci><ci>A</ci></apply><apply><times/><ci>k</ci><ci>B</ci></apply></apply></math>
        <listOfParameters><parameter id="k" value="1"/></listOfParameters></kineticLaw>
      </reaction></listOfReactions></model></sbml>""")
    @t_throws read_sbml(bad)
    rm(bad)
end

# ---------------------------------------------------------------------------------
section("transport: vessel geometry and flow profile")
let ch = Vessel(L = 2e-3, H = 1e-4, nx = 50, ny = 20, shear = 100.0)
    @t ch.dx ≈ 2e-3 / 50 && ch.dy ≈ 1e-4 / 20
    @t length(ch.u) == 20
    @t all(ch.u .>= 0)                               # forward flow everywhere
    @t ch.u[1] ≈ ch.u[end]                           # profile symmetric about mid-height
    @t isapprox(maximum(ch.u), 100.0 * 1e-4 / 4; rtol = 1e-2)   # u_max = shear*H/4
    # the one-sided estimate at the first cell centre is shear*(1 - dy/2H) by construction
    @t isapprox(ch.u[1] / ch.yc[1], 100.0 * (1 - ch.dy / (2ch.H)); rtol = 1e-10)
    # a two-point linear extrapolation to the wall recovers the true shear rate
    let dudy = (ch.u[2] - ch.u[1]) / (ch.yc[2] - ch.yc[1]), wall = ch.u[1] - dudy * ch.yc[1]
        @t isapprox(dudy + 0 * wall, 100.0 * (1 - (ch.yc[1] + ch.yc[2]) / ch.H); rtol = 1e-10)
    end
    @t isapprox(mean_velocity(ch), 100.0 * 1e-4 / 6; rtol = 0.02)   # mean = 2/3 u_max
    @t count(patch_mask(ch, 1e-4, 3e-4)) == 5
    @t_throws Vessel(L = 1e-3, H = 1e-4, nx = 10, ny = 10)                      # neither shear nor u
    @t_throws Vessel(L = 1e-3, H = 1e-4, nx = 10, ny = 10, shear = 1.0, u = zeros(10))
end

section("transport: y-diffusion decays a cosine mode at the exact rate")
# with no-flux walls the modes are cos(n pi y / H), decaying as exp(-D (n pi/H)^2 t)
let H = 1e-4, D = 5e-11, nx = 4, ny = 64
    ch = Vessel(L = 1e-3, H = H, nx = nx, ny = ny, u = zeros(ny))
    prof = [1.0 + 0.5 * cos(pi * y / H) for y in ch.yc]
    c = repeat(reshape(prof, 1, ny), nx, 1)
    w = TransportWork(ch)
    t_end = 0.05
    nsteps = 400
    dt = t_end / nsteps
    for _ in 1:nsteps
        transport_step!(c, ch, D, dt, w; inflow = prof)
    end
    expected = 0.5 * exp(-D * (pi / H)^2 * t_end)
    amp = (c[2, 1] - c[2, ny]) / 2                   # cosine amplitude from the two walls
    @t isapprox(amp, expected; rtol = 0.02)
    @t isapprox(sum(c[2, :]) / ny, 1.0; rtol = 1e-10)    # mean preserved: walls are no-flux
end

section("transport: uniform state stays uniform; mass is conserved across the walls")
let ch = Vessel(L = 1e-3, H = 1e-4, nx = 30, ny = 16, shear = 50.0)
    D = 5e-11
    c = fill(2.5, ch.nx, ch.ny)
    w = TransportWork(ch)
    dt = cfl_dt(ch, D)
    for _ in 1:200
        transport_step!(c, ch, D, dt, w; inflow = 2.5)
    end
    @t maximum(abs.(c .- 2.5)) < 1e-12               # no spurious sources
    # with a wall flux and no flow, everything injected stays in the vessel
    ch2 = Vessel(L = 1e-3, H = 1e-4, nx = 30, ny = 16, u = zeros(16))
    c2 = zeros(ch2.nx, ch2.ny)
    w2 = TransportWork(ch2)
    J = zeros(ch2.nx); J[10:20] .= 1e-9              # mol/(m^2 s) over part of the wall
    dt2 = 1e-3
    nst = 300
    for _ in 1:nst
        transport_step!(c2, ch2, 5e-11, dt2, w2; inflow = 0.0, wall_flux = J)
    end
    injected = sum(J) * ch2.dx * dt2 * nst           # mol per unit depth
    held = sum(c2) * ch2.dx * ch2.dy
    @t isapprox(held, injected; rtol = 1e-6)
end

section("transport: discrete mass budget is exact (advection + diffusion + wall source)")
let ch = Vessel(L = 2e-3, H = 1e-4, nx = 120, ny = 40, shear = 150.0), D = 5e-11
    c = zeros(ch.nx, ch.ny); w = TransportWork(ch)
    J = zeros(ch.nx); J[patch_mask(ch, 3e-4, 7e-4)] .= 2e-9
    dt = cfl_dt(ch, D)
    injected = 0.0; outflow = 0.0
    for _ in 1:2000
        injected += sum(J) * ch.dx * dt
        outflow += sum(ch.u[j] * c[ch.nx, j] for j in 1:ch.ny) * ch.dy * dt   # pre-step: what the scheme applies
        transport_step!(c, ch, D, dt, w; inflow = 0.0, wall_flux = J)
    end
    held = sum(c) * ch.dx * ch.dy
    @t isapprox(held + outflow, injected; rtol = 1e-10)       # nothing created or lost
    @t all(c .>= 0)                                            # a one-signed source stays non-negative
    @t maximum(c[:, end]) < maximum(c[:, 1])                   # stays near the wall it was injected at
end

section("transport: advection moves a band at the mean speed (plug flow)")
let ch = Vessel(L = 4e-3, H = 1e-4, nx = 400, ny = 10, u = fill(1e-3, 10)), D = 1e-13
    c = zeros(ch.nx, ch.ny); w = TransportWork(ch)
    c[20:40, :] .= 1.0                                         # a band near the inlet
    x0 = sum(((1:ch.nx) .- 0.5) .* ch.dx .* vec(sum(c, dims = 2))) / sum(c)
    dt = cfl_dt(ch, D); T = 1.0
    for _ in 1:round(Int, T / dt); transport_step!(c, ch, D, dt, w; inflow = 0.0); end
    x1 = sum(((1:ch.nx) .- 0.5) .* ch.dx .* vec(sum(c, dims = 2))) / sum(c)
    @t isapprox(x1 - x0, 1e-3 * T; rtol = 0.05)               # centroid advances by u*T
end

section("transport: refuses a wall flux of the wrong length")
let ch = Vessel(L = 1e-3, H = 1e-4, nx = 10, ny = 8, shear = 10.0)
    c = zeros(10, 8); w = TransportWork(ch)
    @t_throws transport_step!(c, ch, 5e-11, 1e-3, w; wall_flux = zeros(5))
    @t_throws transport_step!(c, ch, 5e-11, 1e-3, w; inflow = zeros(3))
end

# ---------------------------------------------------------------------------------
section("dissolved-switch model: bistable reaction has the right rest states and signs")
let p = ReducedClotting()
    A0, al = p.A0, p.alpha
    @t reaction(p, [0.0])[1] == 0.0
    @t abs(reaction(p, [al * A0])[1]) < 1e-12
    @t abs(reaction(p, [A0])[1]) < 1e-12
    @t all(reaction(p, collect(range(0.01, al - 0.01; length = 20)) .* A0) .< 0)   # below threshold: decays
    @t all(reaction(p, collect(range(al + 0.01, 0.99; length = 20)) .* A0) .> 0)   # above: grows
    @t all(reaction(p, [1.2 * A0, 2.0 * A0]) .< 0)                                  # above A0: relaxes back
    dst = zeros(3); reaction!(dst, p, [5.0, 40.0, 95.0])
    @t dst ≈ reaction(p, [5.0, 40.0, 95.0])
    @t isapprox(reaction_length(p), sqrt(p.D / p.krate); rtol = 1e-12)
end

section("dissolved-switch model: patch vessel geometry")
let p = ReducedClotting()
    ch, x0, x1 = patch_vessel(p, 200e-6, 10.0)
    l = reaction_length(p)
    @t isapprox(x1 - x0, 200e-6; rtol = 1e-12)
    @t isapprox(x0, 15l; rtol = 1e-12)
    @t isapprox(ch.L, 30l + 200e-6; rtol = 1e-12)
    @t ch.dx <= l && ch.dy <= l / 3 + 1e-15             # resolution in reaction lengths
    @t count(patch_mask(ch, x0, x1)) >= 15               # the patch spans many cells
    ch0, _, _ = patch_vessel(p, 100e-6, 0.0)
    @t all(ch0.u .== 0)                                  # no flow is allowed
    @t_throws run_patch(p, ch; x0 = 1.0, x1 = 1.0 + 1e-9)   # a patch outside the vessel
end

section("dissolved-switch comparison model: graded decline, no hysteresis (krate = 0.5)")
# At slow kinetics (krate = 0.5, tested here) the dissolved switch's steady peak falls
# gradually with shear, and clean plasma and an active start end in the same state. Faster
# kinetics behave differently (bistable at low shear at krate 15; refs/step2_notes.md,
# section 7). A steep decline alone does not show a fold; the no-hysteresis check is the one
# that matters.
let p = ReducedClotting()
    peaks = Float64[]
    for g in (5.0, 7.0, 10.0, 14.0)
        ch, a, b = patch_vessel(p, 200e-6, g)
        push!(peaks, run_patch(p, ch; x0 = a, x1 = b, t_end = 300.0).Apeak)
    end
    @t issorted(peaks; rev = true)
    @t maximum(peaks[i] / peaks[i + 1] for i in 1:3) < 1.5
    ch, a, b = patch_vessel(p, 200e-6, 7.0)
    rc = run_patch(p, ch; x0 = a, x1 = b, t_end = 300.0)
    A_on = zeros(ch.nx, ch.ny); A_on[:, 1:ceil(Int, 3 * reaction_length(p) / ch.dy)] .= p.A0
    ro = run_patch(p, ch; x0 = a, x1 = b, t_end = 300.0, A_init = A_on)
    @t rc.steady && ro.steady                                    # both settled (peak and total)
    @t isapprox(rc.Apeak, ro.Apeak; rtol = 0.01)                # one steady state
    @t isapprox(rc.total, ro.total; rtol = 0.01)                # the same everywhere, not just at the peak
end

# ---------------------------------------------------------------------------------
section("surface model: parameters link to the verified Step 1 chemistry")
let p = SurfaceClotting()
    k41 = only(kv for (k, kv, r, pr) in TABLE if k == 41)
    @t (r -> r == ["IIa", "ATIII"])(only(r for (k, kv, r, pr) in TABLE if k == 41))
    @t KINH_ATIII == k41 * PLASMA_nM["ATIII"] * 1e-9           # k41 * [ATIII], in 1/s
    @t p.kinh == KINH_ATIII
    @t isapprox(inhibition_length(p), sqrt(p.D / p.kinh); rtol = 1e-12)
end

section("surface model: the switch and the wall reconstruction")
let p = SurfaceClotting()
    @t wall_flux(p, 0.0) == p.J_tf
    @t isapprox(wall_flux(p, p.K), p.J_tf + p.J_amp / 2; rtol = 1e-12)
    @t isapprox(wall_flux(p, 1e4 * p.K), p.J_tf + p.J_amp; rtol = 1e-6)
    @t issorted([wall_flux(p, A) for A in range(0, 20; length = 200)])
    @t isapprox(max_flux_slope(p), 3sqrt(3) / 8 * p.J_amp / p.K; rtol = 1e-3)   # n = 2: (3*sqrt3/8) J_amp/K
    for A1 in (0.0, 0.5, 2.0, 15.0)
        Aw, J = wall_value(p, A1, 2e-6, p.J_tf)
        @t isapprox(J, wall_flux(p, Aw); rtol = 1e-10)             # self-consistent
        @t isapprox(Aw, A1 + J * 2e-6 / (2p.D); rtol = 1e-12)      # Aw = A1 + J dy / 2D
    end
    # a grid too coarse to resolve the switch is refused, not silently wrong
    ch, a, b = surface_vessel(p, 200e-6, 10.0; dy = 10e-6)
    @t_throws run_surface(p, ch; x0 = a, x1 = b)
    # the patch is a whole number of cells, so its length is exact on every grid
    for (Lp, dx) in ((200e-6, 5e-6), (200e-6, 7.5e-6), (130e-6, 3e-6), (7e-6, 1e-6), (100e-6, 10e-6))
        ch, a, b = surface_vessel(p, Lp, 5.0; dx = dx)
        @t isapprox(count(patch_mask(ch, a, b)) * ch.dx, Lp; rtol = 1e-12)
        @t ch.dx <= dx * (1 + 1e-12)
    end
    @t_throws surface_vessel(p, 0.0, 5.0)
end

section("surface model: the switch needs cooperativity (n = 1 gives one steady state)")
# The fold and hysteresis need the assumed cooperativity (n = 2) and the chosen strong
# amplification. With n = 1 clean plasma and an active start end in the same state.
let p1 = SurfaceClotting(n = 1.0)
    ch, a, b = surface_vessel(p1, 200e-6, 40.0)
    rc = run_surface(p1, ch; x0 = a, x1 = b)
    A_on = zeros(ch.nx, ch.ny); A_on[:, 1:3] .= 3p1.K
    ro = run_surface(p1, ch; x0 = a, x1 = b, A_init = A_on)
    @t isapprox(rc.Awall, ro.Awall; rtol = 0.01)
end

section("surface model: Shen 2008 spot checks, built in by the calibration (a 200 um patch is on at 5 s^-1, off at 40)")
let p = SurfaceClotting()
    r5 = run_surface(p, surface_vessel(p, 200e-6, 5.0)[1]; x0 = surface_vessel(p, 200e-6, 5.0)[2], x1 = surface_vessel(p, 200e-6, 5.0)[3])
    @t r5.on
    @t r5.steady && isfinite(r5.t_on) && r5.t_on < r5.t_stop      # reports when it switched on
    ch, a, b = surface_vessel(p, 200e-6, 40.0)
    r40 = run_surface(p, ch; x0 = a, x1 = b)
    @t !r40.on
    @t r40.reason == "steady" && r40.steady
    @t isnan(r40.t_on)                                            # never reached K
    # stop_when_steady = false runs the whole window
    rfull = run_surface(p, ch; x0 = a, x1 = b, t_end = 75.0, stop_when_steady = false)
    @t isapprox(rfull.t_stop, 75.0; atol = 1e-6) && !rfull.on
    @t switches_on(p, 400e-6, 40.0)                             # a longer patch survives 40 s^-1
    # a jump across the calibrated switch at 28 s^-1 (it needs the assumed cooperativity and the
    # chosen amplification)
    lo = run_surface(p, surface_vessel(p, 200e-6, 25.0)[1]; x0 = surface_vessel(p, 200e-6, 25.0)[2], x1 = surface_vessel(p, 200e-6, 25.0)[3])
    hi = run_surface(p, surface_vessel(p, 200e-6, 32.0)[1]; x0 = surface_vessel(p, 200e-6, 32.0)[2], x1 = surface_vessel(p, 200e-6, 32.0)[3])
    @t lo.on && !hi.on
    @t lo.Awall / hi.Awall > 10
    # hysteresis: a patch already switched on stays on at 40 s^-1
    A_on = zeros(ch.nx, ch.ny); A_on[:, 1:3] .= 3p.K
    @t run_surface(p, ch; x0 = a, x1 = b, A_init = A_on).on
end

section("svg writer")
let path = tempname() * ".svg"
    svg_lines(path, [(x = 0:0.1:1, y = sin.(0:0.1:1), label = "sin", color = "#2a78d6")];
              xlabel = "x", ylabel = "y", title = "t")
    s = read(path, String)
    @t startswith(s, "<svg")
    @t occursin("polyline", s)
    @t endswith(strip(s), "</svg>")
    @t !occursin("NaN", s)
    rm(path)
    # log axes, markers, reference lines, and escaping of labels
    path2 = tempname() * ".svg"
    svg_lines(path2, [(x = [1.0, 10.0, 100.0], y = [0.01, 1.0, 100.0], label = "a < b & c", color = "#2a78d6", marker = true),
                      (x = [2.0, 20.0], y = [0.0, 5.0], label = "pts", color = "#eb6834", line = false, marker = true)];
              xlog = true, ylog = true, vlines = [(28.0, "switch")], hlines = [(2.0, "K")])
    s2 = read(path2, String)
    @t occursin("<circle", s2)
    @t occursin("a &lt; b &amp; c", s2)              # escaped, so the SVG stays valid
    @t occursin(">100<", s2) && occursin(">0.01<", s2)  # decade ticks on the log axis
    @t !occursin("NaN", s2) && !occursin("Inf", s2)   # the y = 0 point was dropped, not plotted
    @t count("<circle", s2) == 4 + 1                  # 3 + 1 plotted points, plus one legend marker
    @t_throws svg_lines(tempname() * ".svg", [(x = [1.0, 2.0], y = [1.0, 2.0], label = "a", color = "#000")]; legend = :middle)
    rm(path2)
    # notes: text placed at a point of the plot, escaped like every other label
    path3 = tempname() * ".svg"
    svg_lines(path3, [(x = [0.0, 1.0], y = [0.0, 1.0], label = "a", color = "#2a78d6")]; notes = [(0.5, 0.5, "mid < here", "middle"), (0.2, 0.8, "left")])
    s3 = read(path3, String)
    @t occursin("mid &lt; here", s3) && occursin("text-anchor=\"middle\"", s3) && occursin(">left<", s3)
    @t_throws svg_lines(tempname() * ".svg", [(x = [0.0, 1.0], y = [0.0, 1.0], label = "a", color = "#000")]; notes = [(0.5, 0.5, "x", "centre")])
    rm(path3)
end

# ---------------------------------------------------------------------------------
# Step 3: oxygen in tissue (src/oxygen.jl)

section("oxygen: slab between two walls reproduces the parabola (zero-order consumption)")
let pz = OxygenTissue(Pm = 0.0), s = TissueSlice(100e-6, 6e-6; h = 2e-6)
    fixed = falses(s.nx, s.ny); fixed[1, :] .= true; fixed[end, :] .= true
    f = oxygen_field(pz, s, MicroVessel[]; fixed = fixed, tol = 1e-12)
    q = pz.M0 / krogh_coefficient(pz)
    x = xcenters(s)
    exact = [pz.P_blood - q / 2 * (xi - s.h) * (s.Lx - s.h - xi) for xi in x]     # walls on the inner faces of the fixed columns
    @t f.converged
    @t maximum(abs.(f.P[2:end-1, 2] .- exact[2:end-1])) / pz.P_blood < 2e-3
    @t_throws TissueSlice(100e-6, 7e-6; h = 2e-6)                                # not a whole number of cells
end

section("oxygen: Krogh's cylinder, formula against the one-dimensional and two-dimensional solvers")
let pz = OxygenTissue(Pm = 0.0), pm = OxygenTissue(), Rc = 10e-6
    R0 = krogh_supply_radius(pz; Rc = Rc)
    @t 100e-6 < R0 < 150e-6
    @t abs(krogh_profile(pz, R0; Rc = Rc, Rt = R0)) < 1e-6 * pz.P_blood          # the pressure reaches zero at the supply radius
    Rt = 0.75 * R0
    rr, Pr = radial_profile(pz; Rc = Rc, Rt = Rt, n = 2000)
    @t maximum(abs.(Pr .- [krogh_profile(pz, r; Rc = Rc, Rt = Rt) for r in rr])) / pz.P_blood < 1e-4
    function disc(q, Rt, h)
        L = 2 * ceil(Rt / h + 2) * h
        s = TissueSlice(L, L; h = h)
        x = xcenters(s); y = ycenters(s)
        dom = [hypot(xi - L / 2, yj - L / 2) <= Rt for xi in x, yj in y]
        f = oxygen_field(q, s, [MicroVessel(x = L / 2, y = L / 2, radius = Rc)]; domain = dom, tol = 1e-10)
        (f, [hypot(xi - L / 2, yj - L / 2) for xi in x, yj in y])
    end
    err(h) = begin
        f, r = disc(pz, Rt, h)
        t = f.tissue
        maximum(abs.(f.P[t] .- [krogh_profile(pz, max(ri, Rc); Rc = Rc, Rt = Rt) for ri in r][t])) / pz.P_blood
    end
    e4 = err(4e-6); e2 = err(2e-6)
    @t e2 < 0.02                                                                  # within 2% on the working grid
    @t e4 > e2                                                                    # and better than on the coarse grid
    # Michaelis-Menten consumption: no formula, so the two solvers are compared with each other
    f, r = disc(pm, 1.15 * R0, 2e-6)
    ra, Pa = radial_profile(pm; Rc = Rc, Rt = 1.15 * R0, n = 4000)
    interp(x) = (k = clamp(searchsortedlast(ra, x), 1, length(ra) - 1); Pa[k] + (Pa[k + 1] - Pa[k]) * (x - ra[k]) / (ra[k + 1] - ra[k]))
    t = f.tissue .& (r .>= Rc + 2e-6)
    @t maximum(abs.(f.P[t] .- interp.(r[t]))) / pm.P_blood < 0.02
    @t abs(f.supply - f.demand) / f.demand < 1e-6                                 # oxygen out of the vessel = oxygen consumed
    @t all(Pa .>= 0)
end

section("oxygen: a published calculation (Grimes et al. 2014) and the supply radius on the grid")
let g40 = OxygenTissue(D = 2e-9, alpha = 1.0, M0 = 15.159, Pm = 0.0, P_blood = 40.0),
    g100 = OxygenTissue(D = 2e-9, alpha = 1.0, M0 = 15.159, Pm = 0.0, P_blood = 100.0)
    # they report 81.4 and 113.1 um for hyperbolic consumption, about 10 um above constant consumption
    @t 9e-6 < 81.36e-6 - krogh_supply_radius(g40; Rc = 5e-6) < 13e-6
    @t 9e-6 < 113.12e-6 - krogh_supply_radius(g100; Rc = 5e-6) < 13e-6
    pz = OxygenTissue(Pm = 0.0)
    R0 = krogh_supply_radius(pz; Rc = 10e-6)
    L = 2 * ceil(1.5 * R0 / 4e-6) * 4e-6
    s = TissueSlice(L, L; h = 4e-6)
    f = oxygen_field(pz, s, [MicroVessel(x = L / 2, y = L / 2)]; tol = 1e-9)
    Rnum = sqrt((count(f.tissue .& (f.P .> 0)) + count(f.source)) * s.h^2 / pi)
    @t abs(Rnum - R0) / R0 < 0.05                                                 # the free edge of the supplied region
end

section("oxygen: bounds, closing a vessel, the vessel array and the map writer")
let pm = OxygenTissue(), s = TissueSlice(400e-6, 400e-6; h = 4e-6)
    vs = [MicroVessel(x = 100e-6, y = 200e-6), MicroVessel(x = 300e-6, y = 200e-6)]
    a = oxygen_field(pm, s, vs)
    b = oxygen_field(pm, s, [vs[1], with_open(vs[2], false)])
    @t a.converged && b.converged
    @t all(0 .<= a.P .<= pm.P_blood + 1e-9)
    @t all(b.P[b.tissue] .<= a.P[b.tissue] .+ 1e-7)                              # closing a vessel never raises the pressure
    @t maximum(abs.(a.P .- reverse(a.P, dims = 1))) < 1e-6                        # two equal vessels: mirror symmetry
    st = tissue_state(pm, s, b)
    @t abs(st.frac_necrotic + st.frac_hypoxic + st.frac_normoxic - 1) < 1e-12
    @t st.area_necrotic > tissue_state(pm, s, a).area_necrotic
    none = oxygen_field(pm, s, [with_open(vs[1], false)])
    @t none.converged && all(none.P .== 0)                                        # no open vessel: no oxygen
    @t_throws oxygen_field(pm, TissueSlice(400e-6, 400e-6; h = 40e-6), [MicroVessel(x = 111e-6, y = 111e-6, radius = 5e-6)])   # vessel smaller than a cell

    g = hex_vessels(160e-6; rings = 1, h = 4e-6)
    @t length(g.vessels) == 7 && abs(g.vessels[1].x - g.slice.Lx / 2) < 1e-12     # the centre comes first
    @t abs(count(g.domain) * g.slice.h^2 - 7 * sqrt(3) / 2 * 160e-6^2) / (7 * sqrt(3) / 2 * 160e-6^2) < 0.02
    @t length(hex_vessels(160e-6; rings = 2, h = 8e-6).vessels) == 19
    f = oxygen_field(pm, g.slice, g.vessels; domain = g.domain, tol = 1e-8)
    st = tissue_state(pm, g.slice, f)
    Req = sqrt(sqrt(3) / 2 * 160e-6^2 / pi)                                       # disc with the area of one hexagon
    _, P1 = radial_profile(pm; Rc = 10e-6, Rt = Req, n = 2000)
    @t abs(st.P_min - P1[end]) < 0.1 * pm.P_blood                                 # each vessel supplies about its own hexagon
    path = tempname() * ".svg"
    svg_field(path, xcenters(g.slice) .* 1e6, ycenters(g.slice) .* 1e6, f.P; zmax = pm.P_blood, title = "a < b & c",
              zlabel = "oxygen (mmHg)", grey = st.necrotic, grey_label = "necrotic", contours = [(pm.P_hypoxia, "7 mmHg", "")],
              open_vessels = [(v.x * 1e6, v.y * 1e6, v.radius * 1e6) for v in g.vessels])
    txt = read(path, String)
    @t startswith(txt, "<svg") && endswith(strip(txt), "</svg>")
    @t occursin("a &lt; b &amp; c", txt)
    @t count("fill=\"#eb6834\"", txt) == 7 + 1                                    # seven vessels and one key entry
    @t !occursin("NaN", txt)
    @t_throws svg_field(path, [1.0, 2.0], [1.0, 2.0], zeros(3, 3); zmax = 1.0)
    rm(path)
end

section("chain: Step 2 decides whether a vessel clots; a clotted vessel supplies no oxygen")
let clot = SurfaceClotting()
    slow = MicroVessel(x = 0.0, y = 0.0, radius = 10e-6, shear = 5.0, tf_length = 200e-6)
    fast = MicroVessel(x = 0.0, y = 0.0, radius = 10e-6, shear = 150.0, tf_length = 200e-6)
    bare = MicroVessel(x = 0.0, y = 0.0, radius = 10e-6, shear = 5.0)             # no tissue factor exposed
    @t coagulation_starts(clot, slow)
    @t !coagulation_starts(clot, fast)
    @t !coagulation_starts(clot, bare)
    after, started = apply_clot_rule(clot, [slow, fast, bare])
    @t started == [true, false, false]
    @t [v.open for v in after] == [false, true, true]
    @t after[1].tf_length == slow.tf_length && after[1].shear == slow.shear       # only `open` changes
end

section("fibrin: conversion rate and the gel time of still plasma")
let m = FibrinModel()
    @t abs(fibrin_rate(m, 10.0, m.F0) - 84.0 * 0.010 * 8.8 / (7.2 + 8.8)) < 1e-12        # uM/s at 10 nM thrombin
    @t fibrin_rate(m, 0.0, m.F0) == 0.0 && fibrin_rate(m, 10.0, 0.0) == 0.0
    t = gel_time(m, 10.0)
    F = m.F0                                                                              # integrate the rate law to that time
    n = 20000
    for _ in 1:n
        F -= t / n * fibrin_rate(m, 10.0, F)
    end
    @t abs((1 - F / m.F0) - m.theta) < 1e-4                                               # the gel point is reached at gel_time
    @t abs(gel_time(m, 5.0) / gel_time(m, 10.0) - 2) < 1e-12                              # inversely proportional to thrombin
    @t gel_time(FibrinModel(theta = 0.15), 10.0) < t
end

section("clot flow: free of divergence, none through gel, the flow rate follows the gap")
let m = FibrinModel()
    ch = clot_channel(100e-6, 30.0; H = 20e-6, up = 50e-6, down = 200e-6)
    @t ch.nx == 70 && ch.ny == 20 && first(ch.ipatch) == 11 && last(ch.ipatch) == 30
    @t abs(ch.Q0 - 30.0 * (20e-6)^2 / 6) < 1e-24
    st = ClotState(ch, m)
    for i in 1:ch.nx                                                                      # an uneven gel on both walls
        st.kb[i] = i % 7 == 0 ? 5 : (i % 3 == 0 ? 2 : 0)
        st.kt[i] = i % 5 == 0 ? 4 : 0
    end
    rate = update_flow!(st, ch; mode = :flow)
    @t maximum(abs(sum(st.fx[f, :]) - ch.Q0) for f in 1:ch.nx + 1) < 1e-12 * ch.Q0        # the same flow through every section
    @t maximum(abs(st.fx[i + 1, j] - st.fx[i, j] + st.fy[i, j + 1] - st.fy[i, j]) for i in 1:ch.nx, j in 1:ch.ny) < 1e-12 * ch.Q0
    @t all(st.fx[i + 1, j] == 0 && st.fx[i, j] == 0 && st.fy[i, j + 1] == 0 && st.fy[i, j] == 0
           for i in 1:ch.nx, j in 1:ch.ny if is_gel(st, ch, i, j))
    @t rate > 0 && min_gap(st, ch) ≈ (20 - 5 - 4) * ch.dy
    c = ones(ch.nx, ch.ny)                                                                # a uniform field stays uniform
    dt = 0.4 / (rate + 2 * 6e-11 / ch.dx^2)
    for _ in 1:500
        transport_field!(c, st, ch, 6e-11, dt; inflow = 1.0)
    end
    @t maximum(abs.(c .- 1)) < 1e-12
    c = [is_gel(st, ch, i, j) ? 0.0 : 1.0 for i in 1:ch.nx, j in 1:ch.ny]                 # and stays out of the gel if told to
    for _ in 1:500
        transport_field!(c, st, ch, 6e-11, dt; inflow = 1.0, through_gel = false)
    end
    @t maximum(abs(c[i, j] - 1) for i in 1:ch.nx, j in 1:ch.ny if !is_gel(st, ch, i, j)) < 1e-12
    @t maximum(c[i, j] for i in 1:ch.nx, j in 1:ch.ny if is_gel(st, ch, i, j)) == 0.0
    open_ch = ClotState(ch, m)                                                            # no gel: Poiseuille, cell by cell
    update_flow!(open_ch, ch; mode = :flow)
    exact = [ch.shear0 * ((j * ch.dy)^2 / 2 - (j * ch.dy)^3 / (3 * ch.H) - ((j - 1) * ch.dy)^2 / 2 + ((j - 1) * ch.dy)^3 / (3 * ch.H)) for j in 1:ch.ny]
    @t maximum(abs.(open_ch.fx[5, :] .- exact) ./ exact) < 1e-10
    @t flow_rate(open_ch, ch; mode = :pressure) == ch.Q0 && flow_rate(open_ch, ch; mode = :pressure, L_ext = 3e-4) == ch.Q0   # exactly: no gel, no change
    odd = clot_channel(100e-6, 30.0; H = 20e-6, up = 50e-6, down = 310e-6)                # a grid on which a plain ratio of sums would round off
    @t flow_rate(ClotState(odd, m), odd; mode = :pressure) == odd.Q0
    layer = ClotState(ch, m)
    layer.kb .= 2
    layer.kt .= 3
    @t abs(flow_rate(layer, ch; mode = :pressure) / ch.Q0 - (15 / 20)^3) < 1e-12          # fixed pressure: flow goes as gap cubed
    @t flow_rate(layer, ch; mode = :flow) == ch.Q0                                        # fixed flow: unchanged
    @t abs(flow_rate(layer, ch; mode = :pressure, L_ext = ch.L) / ch.Q0 - 2 / ((20 / 15)^3 + 1)) < 1e-12
    layer.kb[10] = 17                                                                     # one column closed: no flow either way
    @t flow_rate(layer, ch; mode = :pressure) == 0.0 && flow_rate(layer, ch; mode = :flow) == 0.0
    @t_throws flow_rate(layer, ch; mode = :other)
end

section("clot flow: a passage between two columns that narrows and closes")
let m = FibrinModel()
    ch = clot_channel(100e-6, 30.0; H = 20e-6, up = 50e-6, down = 200e-6)
    st = ClotState(ch, m)
    st.kb[10] = 12                                                                        # column 10 open at the top (8 cells),
    st.kt[11] = 7                                                                         # column 11 open at the bottom (13): they share 1 cell
    @t gap(st, ch, 10) ≈ 8 * ch.dy && gap(st, ch, 11) ≈ 13 * ch.dy && face_gap(st, ch, 10) ≈ ch.dy
    @t min_gap(st, ch) ≈ ch.dy
    rate = update_flow!(st, ch; mode = :flow)
    @t st.Q == ch.Q0 && rate > 0
    @t maximum(abs(sum(st.fx[f, :]) - ch.Q0) for f in 1:ch.nx + 1) < 1e-12 * ch.Q0        # everything squeezes through the shared cell
    @t abs(st.fx[11, 13] - ch.Q0) < 1e-12 * ch.Q0 && all(st.fx[11, j] == 0 for j in 1:ch.ny if j != 13)
    @t maximum(abs(st.fx[i + 1, j] - st.fx[i, j] + st.fy[i, j + 1] - st.fy[i, j]) for i in 1:ch.nx, j in 1:ch.ny) < 1e-12 * ch.Q0
    @t all(st.fx[i + 1, j] == 0 && st.fx[i, j] == 0 && st.fy[i, j + 1] == 0 && st.fy[i, j] == 0
           for i in 1:ch.nx, j in 1:ch.ny if is_gel(st, ch, i, j))
    qp = flow_rate(st, ch; mode = :pressure)                                              # fixed pressure: the passage dominates the resistance
    expect = ch.L / ch.H^3 / ((ch.nx - 3) * ch.dx / ch.H^3 + ch.dx / (8 * ch.dy)^3 + ch.dx / ch.dy^3 + ch.dx / (13 * ch.dy)^3)
    @t abs(qp / ch.Q0 - expect) < 1e-12 && qp < 0.02 * ch.Q0
    c = zeros(ch.nx, ch.ny)                                                               # a field marched in from zero through the one-cell passage
    dtp = 0.4 / (rate + 2 * 6e-11 / ch.dx^2)
    lowest_rise = Inf
    highest = 0.0
    for _ in 1:4000
        before = copy(c)
        transport_field!(c, st, ch, 6e-11, dtp; inflow = 1.0)
        lowest_rise = min(lowest_rise, minimum(c .- before))
        highest = max(highest, maximum(c))
    end
    @t lowest_rise > -1e-12 && highest <= 1 + 1e-12 && minimum(c) >= 0                    # it only rises, and never passes the inflow value
    st.kt[11] = 8                                                                         # now the two openings do not overlap
    @t gap(st, ch, 10) > 0 && gap(st, ch, 11) > 0 && face_gap(st, ch, 10) == 0.0 && min_gap(st, ch) == 0.0
    @t flow_rate(st, ch; mode = :pressure) == 0.0 && flow_rate(st, ch; mode = :flow) == 0.0
    update_flow!(st, ch; mode = :flow)
    @t st.Q == 0.0 && all(==(0), st.fx) && all(==(0), st.fy)                              # no flow anywhere: none through gel or a wall
    st.kt[11] = 12                                                                        # overlapping gels count as closed too
    @t min_gap(st, ch) == 0.0 && flow_rate(st, ch; mode = :flow) == 0.0
end

section("clot transport: the discrete budget of one step is exact")
let m = FibrinModel()
    ch = clot_channel(100e-6, 30.0; H = 20e-6, up = 50e-6, down = 200e-6)
    st = ClotState(ch, m)
    for i in 1:ch.nx
        st.kb[i] = i % 4 == 0 ? 3 : 0
    end
    rate = update_flow!(st, ch; mode = :flow)
    D = 5e-11
    dt = 0.4 / (rate + 2 * D / ch.dx^2)
    c = [0.3 + 0.2 * sin(0.37 * i) * cos(0.9 * j) for i in 1:ch.nx, j in 1:ch.ny]
    before = sum(c)
    cin = 0.7
    flux = [i in ch.ipatch ? 2e-6 : 0.0 for i in 1:ch.nx]
    adv_in = sum(st.fx[1, j] * cin for j in 1:ch.ny)                                      # inlet, advection
    adv_out = sum(st.fx[ch.nx + 1, j] * c[ch.nx, j] for j in 1:ch.ny)                     # outlet, advection
    dif_in = sum(D * (cin - c[1, j]) / ch.dx * ch.dy for j in 1:ch.ny)                    # inlet, diffusion
    src = sum(flux) * ch.dx                                                               # wall source
    transport_field!(c, st, ch, D, dt; inflow = cin, wall_flux = flux)
    change = (sum(c) - before) * ch.dx * ch.dy
    @t abs(change - dt * (adv_in - adv_out + dif_in + src)) < 1e-12 * abs(before * ch.dx * ch.dy)
    @t minimum(c) > 0
end

section("clot gel: grows only from a wall or from gel, and only at the gel point")
let m = FibrinModel()
    ch = clot_channel(100e-6, 30.0; H = 20e-6, up = 50e-6, down = 200e-6)
    st = ClotState(ch, m)
    level = m.theta * m.F0
    st.P[5, 1] = level                # touches the lower wall: gels
    st.P[5, 2] = level                # touches the new gel: gels in the same call
    st.P[5, 4] = 2 * level            # above the gel point but touching neither wall nor gel: stays open
    st.P[9, ch.ny] = 1.01 * level     # touches the upper wall: gels
    st.P[12, 1] = 0.99 * level        # just below the gel point: stays open
    @t grow_gel!(st, ch, m)
    @t st.kb[5] == 2 && st.kt[5] == 0 && st.kt[9] == 1 && st.kb[9] == 0 && st.kb[12] == 0
    @t is_gel(st, ch, 5, 2) && !is_gel(st, ch, 5, 4) && is_gel(st, ch, 9, ch.ny)
    @t gap(st, ch, 5) ≈ 18 * ch.dy
    @t !grow_gel!(st, ch, m)                                                              # nothing more to do
    st.P[20, :] .= level                                                                  # a whole column at the gel point closes
    @t grow_gel!(st, ch, m) && gap(st, ch, 20) == 0.0 && min_gap(st, ch) == 0.0
end

section("clot results: where the gel point is reached")
let m = FibrinModel()
    ch = clot_channel(100e-6, 30.0; H = 20e-6, up = 50e-6, down = 200e-6)
    st = ClotState(ch, m)
    level = m.theta * m.F0
    xc = [(i - 0.5) * ch.dx for i in 1:ch.nx]
    for i in 1:ch.nx, j in 1:ch.ny                 # fibrin rising in a straight line along the channel, the same at every height
        st.P[i, j] = level * (1 + (xc[i] - ch.x0 - 37e-6) / 100e-6)
    end
    update_flow!(st, ch; mode = :flow)
    g = gel_reach(st, ch, m)
    @t abs(g.x_wall - 37e-6) < 1e-12 && abs(g.x_top - 37e-6) < 1e-12                      # 37 um after the start of the patch
    @t abs(g.x_full - (37e-6 - 100e-6)) < 1e-12                                           # from the END of the patch: on the patch
    st.P .= 0.5 * level
    g = gel_reach(st, ch, m)
    @t isnan(g.x_wall) && isnan(g.x_top) && isnan(g.x_full)                               # never reached
    @t abs(g.c_wall_max - 0.5 * m.theta) < 1e-12 && abs(g.c_out_mixed - 0.5 * m.theta) < 1e-12
end

section("clot solver: without gel it reproduces the Step 2 solver; fibrinogen is conserved")
let p = SurfaceClotting(), m = FibrinModel()
    ch0, a, b = surface_vessel(p, 100e-6, 15.0; H = 20e-6, dy = 1.0000001e-6)             # 20 rows in both solvers
    r0 = run_surface(p, ch0; x0 = a, x1 = b, t_end = 800.0)
    ch = clot_channel(100e-6, 15.0; H = 20e-6, up = a, down = ch0.L - b, dy = 1e-6)
    @t ch.nx == ch0.nx && ch.ny == ch0.ny == 20
    r = run_clot(m, p, ch; mode = :flow, gel = false, t_end = r0.t_stop)
    st = r.state
    aw = maximum(wall_value(p, st.A[i, 1], ch.dy, st.J[i])[1] for i in ch.ipatch)
    @t r0.on && aw >= p.K
    @t abs(aw - r0.Awall) < 0.015 * r0.Awall                                              # same wall thrombin within 1.5%
    @t r.t_on > 0 && isnan(r.t_gel) && r.Q == 1.0 && r.min_gap ≈ ch.H                     # no gel was allowed
    @t all(==(0), st.kb) && all(==(0), st.kt)
    @t minimum(st.F) > 0 && minimum(st.P) >= 0 && maximum(st.F) <= m.F0 * (1 + 1e-12)
    off = run_clot(m, p, clot_channel(100e-6, 25.0; H = 20e-6, up = a, down = ch0.L - b, dy = 1e-6); mode = :flow, gel = false, t_end = 80.0)
    @t isnan(off.t_on) && maximum(off.state.P) < 0.05 * m.F0                              # above the threshold: not started, little fibrin
    same = FibrinModel(D_P = m.D_F)                                                       # equal diffusivities: F + P = F0 everywhere
    r2 = run_clot(same, p, ch; mode = :flow, gel = false, t_end = 30.0)
    @t maximum(abs.(r2.state.F .+ r2.state.P .- same.F0)) < 1e-9 * same.F0
end

section("clot solver: a strong fixed thrombin release closes a small channel; alternative switches")
let p = SurfaceClotting(), m = FibrinModel()
    ch = clot_channel(100e-6, 15.0; H = 20e-6, up = 50e-6, down = 300e-6, dy = 1e-6)
    r = run_clot(m, p, ch; mode = :pressure, t_end = 120.0, flux = 5e-4)                  # 5e-13 nmol/um^2/s
    @t !isnan(r.t_gel) && !isnan(r.t_rbc) && !isnan(r.t_stop_flow)
    @t r.t_gel <= r.t_rbc <= r.t_stop_flow && r.Q < 0.01 && r.min_gap < 3e-6
    @t all(h -> 0 <= h[2] <= 1 + 1e-12, r.history) && issorted([h[1] for h in r.history])
    @t r.history[1][1] == 0.0 && r.history[1][2] == 1.0 && r.history[1][3] ≈ ch.H                       # the record starts at time zero
    @t allunique([h[1] for h in r.history]) && r.history[end][1] == r.t                                 # and holds the end state once
    @t r.t_on < 0.05                                             # a fixed release is judged at the wall: 5e-4 * dy/(2D) = 3.9 nM from the first step
    # The wall value is rebuilt as the first cell's average plus flux * dy / (2D), which is 2.01 nM for this
    # release whatever the average: so t_on is the first step. A property of the half-cell rule, not of nature.
    weak = run_clot(m, p, ch; mode = :pressure, t_end = 1e-4, flux = 2.6e-4)
    @t weak.t_on == 1e-4 && maximum(weak.state.A) < 0.1
    @t isnan(run_clot(m, p, ch; mode = :pressure, t_end = 1e-4, flux = 2.5e-4).t_on)      # 1.93 nM from the flux alone: not yet
    shots = run_clot(m, p, ch; mode = :pressure, t_end = 0.2, flux = 2.6e-4, snapshot_every = 0.05)
    @t shots.snapshots[1].t == 0.0 && all(==(0), shots.snapshots[1].A) && shots.snapshots[end].t ≈ shots.t && allunique([q.t for q in shots.snapshots])
    early = run_clot(m, p, ch; mode = :pressure, t_end = 120.0, flux = 5e-4, rbc_gap = 0.0)
    @t isnan(early.t_rbc) && early.t_stop_flow == r.t_stop_flow && early.t == r.t < 120.0   # the stop does not wait for the red-cell mark
    later = run_clot(m, p, ch; mode = :pressure, t_end = 120.0, flux = 5e-4, after_block = 5.0)
    @t later.t_stop_flow == r.t_stop_flow && 5.0 <= later.t - later.t_stop_flow <= 5.2      # after_block: five more seconds, then the stop
    two = run_clot(m, p, ch; mode = :pressure, t_end = 2.0, flux = 5e-4, record_every = 1.0, stop_when_blocked = false)
    @t allunique([h[1] for h in two.history]) && two.history[end][1] == 2.0 && length(two.history) == 3   # the end state once, also when it falls on a record time
    fine = run_clot(m, p, ch; mode = :pressure, t_end = 3.0, flux = 5e-4, record_every = 0.25, stop_when_blocked = false)
    @t length(fine.history) == 13 && fine.history[end][1] == 3.0                            # record_every is honoured: 0, 0.25, ..., 3
    series = run_clot(m, p, ch; mode = :pressure, t_end = 120.0, flux = 5e-4, L_ext = 20 * ch.L)
    @t series.t_stop_flow > r.t_stop_flow + 0.05                                            # open vessel in series: the flow falls later
    short = clot_channel(100e-6, 15.0; H = 20e-6, up = 50e-6, down = 50e-6, dy = 1e-6)
    quiet = run_clot(m, p, short; mode = :pressure, t_end = 300.0, flux = 1e-5, steady_rtol = 1e-5)
    @t quiet.steady && isnan(quiet.t_gel) && 30.0 <= quiet.t < 60.0                         # no gel: steady, and the run stops there
    layer = run_clot(m, p, short; mode = :flow, t_end = 300.0, flux = 2e-4, steady_rtol = 1e-5)
    @t layer.steady && !isnan(layer.t_gel) && isnan(layer.t_stop_flow) && layer.t < 100.0 && 0 < layer.min_gap < short.H   # gel on the wall, open, steady
    @t maximum(layer.state.P) > m.F0                                                        # fibrin locked in gel passes the plasma's fibrinogen
    @t !run_clot(m, p, short; mode = :flow, t_end = 20.0, flux = 2e-4, steady_rtol = 1e-5).steady   # too soon to call it steady
    none = run_clot(m, p, ch; mode = :pressure, t_end = 60.0, flux = 0.0)                 # no thrombin: nothing happens
    @t isnan(none.t_gel) && none.Q == 1.0 && maximum(none.state.P) == 0.0
    q = alternative_switch(5.0)
    @t q.J_amp == 5 * p.J_amp && abs(q.J_tf * q.J_amp - p.J_tf * p.J_amp) < 1e-18 && q.K == p.K
    @t_throws run_clot(m, q, ch; t_end = 1.0)                                             # too steep a switch for this grid
    @t_throws clot_channel(-1.0, 15.0)
    @t_throws clot_channel(100e-6, 0.0)                                                   # this solver needs a flow
end

section("clot pictures: colour bands, gel averaging and the playback file")
let p = SurfaceClotting(), m = FibrinModel()
    nb = length(HemoOS.FIELD_RAMP)
    @t HemoOS._clot_band(0.0, 30.0) == 1 && HemoOS._clot_band(29.99, 30.0) == nb && HemoOS._clot_band(45.0, 30.0) == nb
    @t all(HemoOS._clot_band(30.0 * (k + 0.5) / nb, 30.0) == k + 1 for k in 0:(nb - 1))
    Z = [30.0 * (i - 0.5) / 8 for i in 1:8, j in 1:2]                                     # eight columns, averaged in pairs
    code = HemoOS._encode_field(Z, 30.0, 2, 4, 2)
    @t length(code) == 8 && code[1:4] == code[5:8]
    @t [findfirst(==(c), HemoOS.CLOT_ALPHABET) for c in code[1:4]] == [HemoOS._clot_band(30.0 * (2k - 1) / 8, 30.0) for k in 1:4]
    b, t = HemoOS._down_gel([1, 3, 0, 0, 5, 20, 19, 0], [0, 0, 2, 4, 0, 0, 0, 19], 2, 4, 20)
    @t b == [2, 0, 20, 19] && t == [0, 3, 0, 1]      # means; closed where a column is filled, or where two neighbours' openings do not overlap
    b, t = HemoOS._down_gel([0, 1, 12, 0, 19, 0], [0, 0, 0, 10, 0, 0], 2, 3, 20)
    @t b == [1, 12, 10] && t == [0, 8, 0]            # a thin layer is kept; a closed passage inside a block shows as closed; an open block keeps a cell open
    b, t = HemoOS._down_gel([12, 0], [0, 10], 1, 2, 20)
    @t b == [12, 0] && t == [0, 10]                  # without averaging the columns are drawn as they are
    ch = clot_channel(100e-6, 15.0; H = 20e-6, up = 50e-6, down = 300e-6, dy = 1e-6)
    r = run_clot(m, p, ch; mode = :pressure, t_end = 30.0, flux = 5e-4, snapshot_every = 0.5, after_block = 1.0)
    dir = mktempdir()
    page = clot_movie(joinpath(dir, "run.html"), r.snapshots, ch, m; title = "test", t_on = r.t_on)
    txt = read(page, String)
    @t occursin("<canvas", txt) && occursin("\"nx\":90", txt) && occursin("\"ny\":20", txt) && !occursin("@DATA@", txt) && !occursin("NaN", txt)
    still = svg_clot(joinpath(dir, "run.svg"), r.snapshots[end], ch, m; title = "test")
    @t occursin("</svg>", read(still, String)) && occursin("smallest opening 0 µm", read(still, String))
    @t_throws clot_movie(joinpath(dir, "none.html"), typeof(r.snapshots)(), ch, m; title = "none")
end

# ---------------------------------------------------------------------------------
# Step 5: cells on the oxygen map (src/cells.jl)

section("cells: the oxygen switches and the local rates")
let m = CellModel(), p = OxygenTissue(), hour = 3600.0
    @t switch_below(7.0, 7.0, 0.1) == 0.5
    @t switch_below(0.0, 7.0, 0.1) > 1 - 1e-12 && switch_below(20.0, 7.0, 0.1) < 1e-12
    @t switch_below(6.9, 7.0, 0.0) == 1.0 && switch_below(7.0, 7.0, 0.0) == 0.0           # a sharp step when the width is 0
    dn, dg, dd = cell_rates(m, p, 0.5, 0.0, 0.0, 40.0)                                    # plenty of oxygen: growth only
    @t isapprox(dn, 0.5 * 0.5 / (24hour); rtol = 1e-12) && dg == 0.0 && dd == 0.0
    dn, dg, dd = cell_rates(m, p, 0.6, 0.0, 0.4, 3.0)                                     # low oxygen, tissue full: cells switch, none die
    @t isapprox(dn, -0.6 / hour; rtol = 1e-9) && isapprox(dg, 0.6 / hour; rtol = 1e-9) && abs(dd) < 1e-15
    dn, dg, dd = cell_rates(CellModel(dP = 0.0), p, 0.0, 0.4, 0.6, 0.1)                   # anoxia: hypoxic cells die
    @t isapprox(dd, 0.4 / (48hour); rtol = 1e-12) && isapprox(dg, -0.4 / (48hour); rtol = 1e-12) && dn == 0.0
    dn, dg, dd = cell_rates(m, p, 0.2, 0.3, 0.1, 40.0)                                    # oxygen back: hypoxic cells return slowly
    @t dd == 0.0 && isapprox(dn + dg, (0.2 / (24hour) + 0.3 / (48hour)) * 0.4; rtol = 1e-9)
    still = CellModel(tau_n = Inf, tau_h = Inf)                                           # without growth nothing is created or lost
    @t all(abs(sum(cell_rates(still, p, 0.3, 0.2, 0.1, P))) < 1e-18 for P in (0.0, 0.5, 0.7, 3.0, 7.0, 30.0))
    both = CellModel(dP = 0.0, death_needs_switch = false)                                # the variant: anoxia kills cells in either state
    dn, dg, dd = cell_rates(both, p, 0.3, 0.2, 0.5, 0.1)
    @t isapprox(dd, 0.5 / (48hour); rtol = 1e-12) && isapprox(dn, -0.3 / hour - 0.3 / (48hour); rtol = 1e-12)
    @t cell_rates(both, p, 0.3, 0.2, 0.5, 3.0) == cell_rates(CellModel(dP = 0.0), p, 0.3, 0.2, 0.5, 3.0)   # above the anoxia level the variant changes nothing
end

section("cells: the oxygen field follows the cells")
let p = OxygenTissue(), m = CellModel(), um = 1e-6
    geom = hex_vessels(140um; rings = 1, h = 4um)
    vs = [k == 1 ? with_open(v, false) : v for (k, v) in enumerate(geom.vessels)]
    f = oxygen_field(p, geom.slice, vs; domain = geom.domain, tol = 1e-8)
    G = cell_grid(geom.slice, vs; domain = geom.domain)
    st = tissue_cells(G)
    r = settle_oxygen!(st, m, p, G; cold = true, tol = 1e-8)
    Pf = copy(f.P); Pf[isnan.(Pf)] .= 0.0
    @t r.converged && r.iterations == f.iterations
    @t Pf == st.P                                              # every cell present: the Step 3 field, bit for bit
    @t G.tissue == f.tissue && G.source == f.source && G.inert == f.inert && G.ntissue == count(f.tissue)
    s0 = cell_summary(st, p, G)
    lab = tissue_state(p, geom.slice, f)
    @t s0.living == 1.0 && s0.dead == 0.0 && s0.anoxic == lab.frac_necrotic && isapprox(s0.low_oxygen, lab.frac_necrotic + lab.frac_hypoxic; atol = 1e-12)
    half = tissue_cells(G; n0 = 0.5)                           # half the cells: more oxygen everywhere
    settle_oxygen!(half, m, p, G; cold = true, tol = 1e-8)
    @t all(half.P[G.tissue] .>= st.P[G.tissue] .- 1e-9) && sum(half.P[G.tissue]) > sum(st.P[G.tissue])
    hyp = tissue_cells(G; n0 = 0.0, g0 = 1.0)                  # hypoxic cells use a fifth: the same field as a fifth of the cells
    fifth = tissue_cells(G; n0 = 0.2)
    settle_oxygen!(hyp, m, p, G; cold = true, tol = 1e-9); settle_oxygen!(fifth, m, p, G; cold = true, tol = 1e-9)
    @t maximum(abs.(hyp.P .- fifth.P)) < 1e-9
    none = tissue_cells(G; n0 = 0.0)                           # no cells: nothing uses oxygen, the tissue fills to the vessel pressure
    settle_oxygen!(none, m, p, G; cold = true, tol = 1e-9)
    @t maximum(abs.(none.P[G.tissue] .- p.P_blood)) < 1e-4
    warm = tissue_cells(G); settle_oxygen!(warm, m, p, G; cold = true, tol = 1e-8)
    again = settle_oxygen!(warm, m, p, G; tol = 1e-8)          # a settled field stays put: far fewer sweeps, the same field
    @t again.converged && again.iterations < r.iterations / 4 && maximum(abs.(warm.P .- st.P)) < 1e-6
    @t_throws oxygen_with_cells!(zeros(3, 3), p, G, ones(3, 3))
    @t_throws tissue_cells(G; n0 = -0.1)
    empty_grid = cell_grid(TissueSlice(40um, 40um; h = 4um), MicroVessel[])
    alone = tissue_cells(empty_grid); r0 = settle_oxygen!(alone, m, p, empty_grid; cold = true)
    @t r0.converged && all(==(0.0), alone.P)                   # no vessel at all: no oxygen
end

section("cells: dead tissue around a vessel uses no oxygen (Krogh's cylinder with a dead shell)")
let pz = OxygenTissue(Pm = 0.0), m = CellModel(), um = 1e-6, Rc = 10um, Rd = 70um, h = 2um
    half = 110um
    s = TissueSlice(2half, 2half; h = h)
    v = MicroVessel(x = half, y = half, radius = Rc)
    xs = xcenters(s)
    dist = [hypot(x - half, y - half) for x in xs, y in xs]
    G = cell_grid(s, [v]; domain = dist .<= 100um)
    st = tissue_cells(G; n0 = Float64.(dist .<= Rd))           # living cells out to Rd, none beyond
    r = settle_oxygen!(st, m, pz, G; cold = true, tol = 1e-10)
    edge = krogh_profile(pz, Rd; Rc = Rc, Rt = Rd)             # no flux leaves the living disc, so Krogh's formula holds inside it
    shell = [st.P[i, j] for i in eachindex(xs), j in eachindex(xs) if G.tissue[i, j] && dist[i, j] > Rd + 2h]
    inner = [(dist[i, j], st.P[i, j]) for i in eachindex(xs), j in eachindex(xs) if G.tissue[i, j] && Rc + 2h < dist[i, j] < Rd - 2h]
    @t r.converged && edge > 5
    @t maximum(shell) - minimum(shell) < 0.01 * pz.P_blood                                     # the dead shell is flat
    @t abs(sum(shell) / length(shell) - edge) < 0.02 * pz.P_blood                              # at the pressure of the living edge
    @t maximum(abs(P - krogh_profile(pz, d; Rc = Rc, Rt = Rd)) for (d, P) in inner) < 0.02 * pz.P_blood
end

section("cells: movement keeps every cell and spreads at the stated rate")
let p = OxygenTissue(), um = 1e-6, h = 2um, D = 5e-15
    m = CellModel(D_n = D, D_h = D / 2, tau_n = Inf, tau_h = Inf, tau_nh = Inf, tau_hn = Inf, tau_hd = Inf)
    s = TissueSlice(400um, 3h; h = h)
    G = cell_grid(s, MicroVessel[])
    x = xcenters(s)
    bump = [0.5 * exp(-((xi - 200um) / 12um)^2 / 2) for xi in x, j in 1:3]
    st = tissue_cells(G; n0 = bump, g0 = bump)
    var(f) = (w = f[:, 2]; mu = sum(w .* x) / sum(w); sum(w .* (x .- mu) .^ 2) / sum(w))
    n0, g0, v0n, v0g = sum(st.n), sum(st.g), var(st.n), var(st.g)
    T = 20 * 3600.0
    for _ in 1:40
        step_cells!(st, m, p, G, T / 40)
    end
    @t abs(sum(st.n) - n0) < 1e-10 * n0 && abs(sum(st.g) - g0) < 1e-10 * g0
    @t isapprox(var(st.n) - v0n, 2 * D * T; rtol = 0.01)                    # variance grows by 2 D t
    @t isapprox(var(st.g) - v0g, 2 * (D / 2) * T; rtol = 0.01)
    @t st.t == T && all(>=(0), st.n)
    # a vessel in the way: nothing enters it, nothing is lost
    s2 = TissueSlice(120um, 120um; h = 4um)
    G2 = cell_grid(s2, [MicroVessel(x = 60um, y = 60um, radius = 12um, open = false)])
    st2 = tissue_cells(G2; n0 = [exp(-((i - 12)^2 + (j - 15)^2) / 20) for i in 1:30, j in 1:30])
    tot = sum(st2.n)
    for _ in 1:50
        step_cells!(st2, m, p, G2, 3600.0)
    end
    @t abs(sum(st2.n) - tot) < 1e-10 * tot && all(st2.n[.!G2.tissue] .== 0)
    @t_throws step_cells!(st2, m, p, G2, 0.0)
end

section("cells: death, switching and growth against exact answers")
let p = OxygenTissue(), um = 1e-6, hour = 3600.0, day = 86400.0
    G = cell_grid(TissueSlice(24um, 24um; h = 4um), MicroVessel[])              # no vessel: no oxygen anywhere
    chain = CellModel(D_n = 0.0, D_h = 0.0, tau_n = Inf, tau_h = Inf, dP = 0.0)
    st = tissue_cells(G); settle_oxygen!(st, chain, p, G; cold = true)
    out = advance!(st, chain, p, G, 3day; dt = 300.0, record_every = hour)
    k1, k2 = 1 / chain.tau_nh, 1 / chain.tau_hd
    n_exact(t) = exp(-k1 * t); g_exact(t) = k1 / (k2 - k1) * (exp(-k1 * t) - exp(-k2 * t))
    @t abs(st.n[3, 3] - n_exact(3day)) < 1e-6 && abs(st.g[3, 3] - g_exact(3day)) < 2e-4
    @t abs(st.d[3, 3] - (1 - n_exact(3day) - g_exact(3day))) < 2e-4            # normoxic -> hypoxic -> dead, as two exponentials
    @t abs(sum(st.n .+ st.g .+ st.d) - G.ntissue) < 1e-9 * G.ntissue           # without growth nothing is created or lost
    @t length(out.history) == 73 && out.history[1][1] == 0.0 && out.history[end][1] == 3day
    @t all(out.history[k][4] >= out.history[k - 1][4] for k in 2:73) && isapprox(out.history[end][4], st.d[3, 3]; atol = 1e-12)
    @t out.history[end][7] == 1.0 && out.history[end][8] == 0.0                # all tissue anoxic, lowest pressure 0
    half_dead = out.history[findfirst(r -> r[4] >= 0.5, out.history)][1]
    @t half_dead == 35hour                                                      # exact: 48 h x ln(96/47) = 34.28 h, so the 35th hourly record is the first past one half
    @t abs(out.history[35][4] - (1 - n_exact(34hour) - g_exact(34hour))) < 2e-4 && out.history[35][4] < 0.5
    # the last row is the end state even when the end is not a recording time
    st3 = tissue_cells(G); settle_oxygen!(st3, chain, p, G; cold = true)
    o3 = advance!(st3, chain, p, G, 2.3day; dt = 300.0, record_every = day / 8)
    @t o3.history[end][1] == st3.t && isapprox(st3.t, 2.3day; rtol = 1e-12) && o3.history[end - 1][1] == 2.25day
    @t o3.history[end][4] == cell_summary(st3, p, G).dead && o3.history[end][4] > o3.history[end - 1][4]
    # dead tissue counts at most 1 at any point; the dead material has no such limit
    st3.d[2:3, 2:3] .= 1.5
    s3 = cell_summary(st3, p, G)
    @t s3.dead_material > s3.dead && s3.dead <= 1.0
    @t isapprox(s3.dead_material - s3.dead, 4 * 0.5 / G.ntissue; atol = 1e-12)
    # a step longer than half the shortest of the model's times is refused (it would create cells)
    @t longest_step(CellModel()) == 1800.0 && longest_step(CellModel(tau_nh = 400.0)) == 200.0
    @t_throws step_cells!(st3, CellModel(tau_nh = 400.0), p, G, 300.0)
    @t_throws advance!(st3, CellModel(tau_nh = 400.0), p, G, st3.t + day; dt = 300.0)
    # the variant in which death does not wait for the switch: one exponential, whatever the switch time
    direct = CellModel(D_n = 0.0, D_h = 0.0, tau_n = Inf, tau_h = Inf, dP = 0.0, tau_nh = 24hour, death_needs_switch = false)
    st1 = tissue_cells(G); settle_oxygen!(st1, direct, p, G; cold = true)
    advance!(st1, direct, p, G, 2day; dt = 300.0)
    @t abs(st1.d[3, 3] - (1 - exp(-2day / direct.tau_hd))) < 1e-6 && abs(st1.n[3, 3] + st1.g[3, 3] + st1.d[3, 3] - 1) < 1e-12
    # growth with plenty of oxygen: the logistic curve
    s2 = TissueSlice(40um, 12um; h = 4um)
    fixed = falses(s2.nx, s2.ny); fixed[1, :] .= true; fixed[end, :] .= true
    G2 = cell_grid(s2, MicroVessel[]; fixed = fixed)
    grow = CellModel(D_n = 0.0, D_h = 0.0)
    st2 = tissue_cells(G2; n0 = 0.1); settle_oxygen!(st2, grow, p, G2; cold = true)
    advance!(st2, grow, p, G2, 2day; dt = 300.0)
    @t minimum(st2.P[G2.tissue]) > 50                                           # well supplied
    @t abs(st2.n[4, 2] - 1 / (1 + 9 * exp(-2day / grow.tau_n))) < 1e-4 && st2.g[4, 2] < 1e-12 && st2.d[4, 2] == 0.0
    # a mask counts only the cells it marks
    msk = falses(s2.nx, s2.ny); msk[2:4, :] .= true
    st2.d[2:4, :] .= 0.25
    @t cell_summary(st2, p, G2; mask = msk).dead == 0.25 && cell_summary(st2, p, G2).dead < 0.25
    @t_throws cell_summary(st2, p, G2; mask = falses(2, 2))
    @t_throws advance!(st2, grow, p, G2, 3day; dt = 0.0)
end

section("cells: an invading front moves at Fisher's speed")
let um = 1e-6, day = 86400.0, h = 2um
    p = OxygenTissue(M0 = 7.4e-6)                                  # almost no oxygen use: the tissue stays well supplied
    m = CellModel()
    nx = 252
    s = TissueSlice(nx * h, 3h; h = h)
    fixed = falses(nx, 3); fixed[1, :] .= true; fixed[nx, :] .= true
    G = cell_grid(s, MicroVessel[]; fixed = fixed)
    x = [(i - 1.5) * h for i in 1:nx]
    st = tissue_cells(G; n0 = [0 < x[i] <= 100um ? 1.0 : 0.0 for i in 1:nx, j in 1:3])
    settle_oxygen!(st, m, p, G; cold = true)
    front() = (i = findlast(k -> st.n[k, 2] >= 0.5, 2:nx - 1) + 1; x[i] + h * (st.n[i, 2] - 0.5) / (st.n[i, 2] - st.n[i + 1, 2]))
    advance!(st, m, p, G, 6day; dt = 300.0)
    a = front()
    advance!(st, m, p, G, 14day; dt = 300.0)
    b = front()
    speed = (b - a) / (8day)
    @t minimum(st.P[G.tissue]) > 50 && maximum(st.g) < 1e-9
    @t isapprox(fisher_speed(m.D_n, m.tau_n), 2 * sqrt(6.6e-16 / 86400); rtol = 1e-12)
    # a front that starts from a block of cells lags Fisher's speed c: position c t - (3/2) sqrt(D tau) ln t (long-time law)
    lagged = fisher_speed(m.D_n, m.tau_n) - 1.5 * sqrt(m.D_n * m.tau_n) * log(14 / 6) / (8day)
    @t abs(speed / lagged - 1) < 0.03 && speed < fisher_speed(m.D_n, m.tau_n)
end

section("cells: a blocked vessel next to a working one (the line of Martinez-Gonzalez et al. 2012)")
let um = 1e-6, day = 86400.0, hour = 3600.0, h = 2um, L = 300um
    p = OxygenTissue()
    function line(m; both, days = nothing)             # days = nothing: stop when the far vessel is reached
        nx = round(Int, L / h) + 2
        s = TissueSlice(nx * h, 3h; h = h)
        fixed = falses(nx, 3); fixed[nx, :] .= true
        both && (fixed[1, :] .= true)
        dom = trues(nx, 3); both || (dom[1, :] .= false)
        G = cell_grid(s, MicroVessel[]; domain = dom, fixed = fixed)
        x = [(i - 1.5) * h for i in 1:nx]
        st = tissue_cells(G; n0 = [0 < x[i] <= L / 2 ? 1.0 : 0.0 for i in 1:nx, j in 1:3])
        settle_oxygen!(st, m, p, G; cold = true, tol = 1e-6)
        start = cell_summary(st, p, G)
        t_hit = NaN
        while st.t < (days === nothing ? 16day : days * day) - 1 && (days !== nothing || isnan(t_hit))
            advance!(st, m, p, G, st.t + 6hour; dt = 300.0, oxygen_tol = 1e-5)
            isnan(t_hit) && st.n[nx - 1, 2] + st.g[nx - 1, 2] >= 0.45 && (t_hit = st.t / day)
        end
        (t_hit = t_hit, start = start, st = st, G = G)
    end
    blocked = line(CellModel(); both = false)
    open2 = line(CellModel(); both = true)
    @t blocked.start.anoxic > 0.05 && open2.start.low_oxygen == 0.0             # the block leaves part of the cells without oxygen
    @t 7 <= blocked.t_hit <= 11                                                 # the paper reports 8 days
    @t 10 <= open2.t_hit <= 15                                                  # and 13.5 days with both vessels working
    @t blocked.t_hit < open2.t_hit - 1                                          # low-oxygen cells reach the far vessel sooner
    @t maximum(open2.st.g) < 1e-6 && maximum(open2.st.d) == 0.0
    cut10 = line(CellModel(); both = false, days = 10.0)                        # both runs to the same day
    full10 = line(CellModel(use_h = 1.0); both = false, days = 10.0)            # without the cut in oxygen use more cells die
    @t cut10.st.t == full10.st.t == 10day && sum(full10.st.d) > sum(cut10.st.d) + 10.0
end

section("cell pictures: the map and the playback file")
let p = OxygenTissue(), m = CellModel(use_h = 1.0), um = 1e-6, day = 86400.0
    geom = hex_vessels(240um; rings = 1, h = 8um)
    vs = [k <= 4 ? with_open(v, false) : v for (k, v) in enumerate(geom.vessels)]
    G = cell_grid(geom.slice, vs; domain = geom.domain)
    st = tissue_cells(G); settle_oxygen!(st, m, p, G; cold = true, tol = 1e-6)
    out = advance!(st, m, p, G, 4day; dt = 600.0, record_every = day / 2, snapshot_every = day / 2)
    @t length(out.snapshots) == 9 && out.snapshots[1].t == 0.0 && out.snapshots[end].t == 4day
    @t out.history[end][5] > 0.02                                               # some tissue is mostly dead by day 4
    snap = cell_snapshot(st)
    @t snap.t == st.t && snap.d == st.d && snap.d !== st.d                      # a copy, not the state itself
    dir = mktempdir()
    map = svg_cells(joinpath(dir, "cells.svg"), G, snap, p; vessels = vs, title = "test")
    txt = read(map, String)
    @t occursin("</svg>", txt) && occursin("mostly dead", txt) && occursin("living cells", txt) && occursin("clotted vessel", txt)
    @t occursin("low-oxygen cells", read(svg_cells(joinpath(dir, "hyp.svg"), G, snap, p; what = :hypoxic), String))
    @t_throws svg_cells(joinpath(dir, "bad.svg"), G, snap, p; what = :other)
    shown = trues(4, 2); shown[1, 1] = false
    dead = falses(4, 2); dead[2, 1] = true
    code = HemoOS._encode_cells([0.0 0.0; 0.2 0.5; 0.99 1.0; 1.5 0.0], 1.0, shown, dead, 1)
    @t length(code) == 8 && code[1] == '.' && code[2] == '/'                    # outside the tissue; mostly dead
    @t code[3] == HemoOS.CLOT_ALPHABET[13] && code[4] == code[3]                # full, and above full, share the darkest band
    @t code[5] == HemoOS.CLOT_ALPHABET[1] && code[6] == HemoOS.CLOT_ALPHABET[7]
    @t HemoOS._encode_cells(fill(0.5, 4, 4), 1.0, trues(4, 4), nothing, 2) == repeat(string(HemoOS.CLOT_ALPHABET[7]), 4)   # averaged two by two
    page = cells_movie(joinpath(dir, "run.html"), out.snapshots, G, p; vessels = vs, title = "test", history = out.history)
    html = read(page, String)
    @t occursin("<canvas", html) && occursin("\"nx\":", html) && !occursin("@DATA@", html) && !occursin("@TITLE@", html) && !occursin("NaN", html)
    @t occursin("\"t\":[0.0,0.5,1.0", html) && count("\"/", html) == 0
    page2 = cells_movie(joinpath(dir, "thin.html"), out.snapshots, G, p; title = "thin", max_frames = 3)
    @t occursin("\"t\":[0.0,2.0,4.0]", read(page2, String))                   # thinned evenly, first and last kept
    @t_throws cells_movie(joinpath(dir, "none.html"), typeof(out.snapshots)(), G, p; title = "none")
end

# ---------------------------------------------------------------------------------
# Step 6: low oxygen raises tissue factor (src/loop.jl)

section("loop: the rule as a table, zones and hypoxic shares")
let um = 1e-6
    rule = rule_from_table((100um, 200um, 400um), (20.0, 40.0, 70.0))
    @t rule(100um) == 20.0 && rule(200um) == 40.0 && isapprox(rule(150um), 30.0; rtol = 1e-12) && isapprox(rule(300um), 55.0; rtol = 1e-12)
    @t isapprox(rule(50um), 10.0; rtol = 1e-12) && isapprox(rule(600um), 100.0; rtol = 1e-12)       # the end lines continue beyond the table
    @t_throws rule_from_table((100um,), (20.0,))
    @t_throws rule_from_table((200um, 100um), (20.0, 40.0))
    geom = hex_vessels(140um; rings = 2, h = 4um)
    nv = length(geom.vessels)
    terr = vessel_zones(geom.slice, geom.vessels; domain = geom.domain)
    tissue = copy(geom.domain)
    for v in geom.vessels
        tissue .&= .!vessel_cells(geom.slice, v)
    end
    @t length(terr) == nv && sum(length, terr) == count(tissue) && allunique(reduce(vcat, terr))     # every tissue cell is in exactly one territory
    hexagon = sqrt(3) / 2 * (140um)^2 / (4um)^2                                                      # grid cells in one hexagon
    @t all(abs(length(terr[k]) + count(vessel_cells(geom.slice, geom.vessels[k])) - hexagon) < 0.03 * hexagon for k in 1:7)
    near = vessel_zones(geom.slice, geom.vessels; domain = geom.domain, reach = 60um)                # 60 um lies inside the hexagon (70 um to its sides)
    @t all(issubset(near[k], terr[k]) && length(near[k]) < length(terr[k]) for k in 1:7)
    disc = pi * (60um)^2 / (4um)^2
    @t abs(length(near[1]) + count(vessel_cells(geom.slice, geom.vessels[1])) - disc) < 0.04 * disc
    far = vessel_zones(geom.slice, geom.vessels; domain = geom.domain, reach = 200um)
    @t length(far[1]) > 4 * length(terr[1]) && sum(length, far) > count(tissue)                      # zones overlap
    @t_throws vessel_zones(geom.slice, geom.vessels; domain = geom.domain, reach = 0.0)
    @t_throws vessel_zones(geom.slice, MicroVessel[])
    P = fill(20.0, geom.slice.nx, geom.slice.ny)
    P[terr[1][1:2:end]] .= 3.0                                                                       # every other cell of the central territory is short of oxygen
    h = hypoxic_share(P, terr, 7.0)
    @t isapprox(h[1], length(terr[1][1:2:end]) / length(terr[1]); rtol = 1e-12) && all(h[2:end] .== 0.0)
    @t hypoxic_share(P, [Int[]], 7.0) == [0.0]
end

section("loop: low oxygen raises tissue factor until nothing changes")
let um = 1e-6, p = OxygenTissue()
    rule = rule_from_table((100um, 800um), (18.0, 144.0))                    # 0.18 1/s per um of TF
    geom = hex_vessels(240um; rings = 1, h = 8um)                             # a vessel and its six neighbours
    nv = length(geom.vessels)
    shear = fill(100.0, nv); shear[1] = 10.0                                  # only the central vessel is slow
    vs = [MicroVessel(x = v.x, y = v.y, radius = v.radius, shear = shear[k]) for (k, v) in enumerate(geom.vessels)]
    L0 = 350um                                                                # threshold 63 1/s: the central vessel clots, the others do not
    none = tf_loop(p, geom.slice, vs, rule; L0 = L0, gain = 0.0, domain = geom.domain)
    @t none.rounds == 0 && none.blocked == none.first_blocked && count(none.blocked) == 1 && none.blocked[1]
    @t length(none.history) == 1 && none.history[1].round == 0 && none.history[1].blocked == 1
    f = oxygen_field(p, geom.slice, [k == 1 ? with_open(v, false) : v for (k, v) in enumerate(vs)]; domain = geom.domain, tol = 1e-8)
    @t maximum(abs.(none.P[f.tissue] .- f.P[f.tissue])) < 1e-3                # the oxygen map is the Step 3 map for that blocked set
    @t isapprox(none.history[1].anoxic_tissue, tissue_state(p, geom.slice, f).frac_necrotic; atol = 1e-12)
    @t all(none.hypoxic[2:end] .> 0) && none.hypoxic[1] > maximum(none.hypoxic[2:end])   # the neighbours' territories are partly short of oxygen
    @t all(isapprox.(none.L, L0))                                             # without gain the TF length does not change
    # the gain that lifts the neighbours' threshold to their shear rate of 100 1/s
    need(h) = (100.0 / 0.18 * um / L0 - 1) / h
    big = tf_loop(p, geom.slice, vs, rule; L0 = L0, gain = 1.05 * need(minimum(none.hypoxic[2:end])), domain = geom.domain)
    @t big.rounds == 1 && all(big.blocked) && big.first_blocked == none.first_blocked     # they all clot in the next round
    @t length(big.history) == 2 && big.history[2].blocked == nv && big.history[2].hypoxic_tissue == 1.0 && all(big.P .== 0.0)
    @t maximum(abs.(big.P_first .- none.P)) < 1e-9 && big.history[1] == none.history[1]
    small = tf_loop(p, geom.slice, vs, rule; L0 = L0, gain = 0.95 * need(maximum(none.hypoxic[2:end])), domain = geom.domain)
    @t small.rounds == 0 && count(small.blocked) == 1                         # just too little gain: nothing follows
    @t all(small.L[2:end] .> L0) && maximum(rule.(small.L[2:end])) < 100.0
    # a first guess for the oxygen field changes nothing; ready-made zones give the same as the default
    again = tf_loop(p, geom.slice, vs, rule; L0 = L0, gain = 0.0, domain = geom.domain, P_start = none.P,
                    zones = vessel_zones(geom.slice, vs; domain = geom.domain))
    @t again.blocked == none.blocked && maximum(abs.(again.P .- none.P)) < 1e-4 && maximum(abs.(again.hypoxic .- none.hypoxic)) < 1e-3
    # a wider zone sees the blocked vessel's territory as well: more of it is short of oxygen
    wide = tf_loop(p, geom.slice, vs, rule; L0 = L0, gain = 0.0, domain = geom.domain, reach = 300um)
    @t all(wide.hypoxic[2:end] .> none.hypoxic[2:end])
    # a vessel closed on entry stays closed and counts as blocked from the start
    vs2 = [k == 2 ? with_open(v, false) : v for (k, v) in enumerate(vs)]
    pre = tf_loop(p, geom.slice, vs2, rule; L0 = L0, gain = 0.0, domain = geom.domain)
    @t pre.first_blocked[1] && pre.first_blocked[2] && count(pre.blocked) == 2
    # more gain never leaves fewer vessels blocked
    mixed = [MicroVessel(x = v.x, y = v.y, radius = v.radius, shear = (10.0, 70.0, 90.0, 120.0, 160.0, 220.0, 300.0)[k]) for (k, v) in enumerate(geom.vessels)]
    sets = [tf_loop(p, geom.slice, mixed, rule; L0 = L0, gain = g, domain = geom.domain).blocked for g in (0.0, 0.5, 1.0, 2.0, 4.0, 8.0)]
    @t all(all(sets[k] .<= sets[k + 1]) for k in 1:5) && count(sets[1]) == 1 && count(sets[end]) > count(sets[1])
    # the loop with the cells of step 5 in it
    rigid = CellModel(use_h = 1.0, D_n = 0.0, D_h = 0.0, tau_n = Inf, tau_h = Inf, tau_hd = Inf)        # cells that switch state and change nothing else
    enough = 1.05 * need(minimum(none.hypoxic[2:end]))
    stat = tf_loop_cells(p, rigid, geom.slice, vs, rule; L0 = L0, gain = enough, domain = geom.domain, rounds = 2)
    @t stat.first_blocked == none.first_blocked && [r.blocked for r in stat.history] == [1, nv, nv]    # without adaptation it is the loop above, with a clock
    @t [r.t for r in stat.history] == [0.0, 8 * 3600.0, 16 * 3600.0] && stat.history[end].dead == 0.0
    adapt = tf_loop_cells(p, CellModel(), geom.slice, vs, rule; L0 = L0, gain = enough, domain = geom.domain, rounds = 2)
    @t all(adapt.hypoxic[2:end] .< 0.5 .* none.hypoxic[2:end]) && count(adapt.blocked) == 1             # cells that cut their oxygen use: fewer than half as many in the low-oxygen state, and no further clot
    byox = tf_loop_cells(p, CellModel(), geom.slice, vs, rule; L0 = L0, gain = enough, domain = geom.domain, rounds = 1, measure = :oxygen)
    @t all(byox.hypoxic[2:end] .< 0.5 .* none.hypoxic[2:end]) && count(byox.blocked) == 1               # and the low oxygen itself is mostly gone after 8 hours
    nogain = tf_loop_cells(p, CellModel(), geom.slice, vs, rule; L0 = L0, gain = 0.0, domain = geom.domain, rounds = 1)
    @t nogain.blocked == nogain.first_blocked && length(nogain.history) == 2 && nogain.history[2].low_oxygen_cells > 0
    @t_throws tf_loop_cells(p, CellModel(), geom.slice, vs, rule; L0 = L0, gain = 1.0, domain = geom.domain, measure = :other)
    @t_throws tf_loop_cells(p, CellModel(), geom.slice, vs, rule; L0 = L0, gain = 1.0, domain = geom.domain, round_time = 0.0)
    @t_throws tf_loop(p, geom.slice, vs, rule; L0 = L0, gain = -1.0, domain = geom.domain)
    @t_throws tf_loop(p, geom.slice, vs, rule; L0 = L0, gain = 1.0, domain = geom.domain, zones = [Int[]])
    @t_throws tf_loop(p, geom.slice, vs, rule; L0 = L0, gain = 1.0, domain = geom.domain, P_start = zeros(2, 2))
end

# ---------------------------------------------------------------------------------
# Step 7: a network of vessels in which the blood finds other ways (src/vesselnet.jl)
# ---------------------------------------------------------------------------------
section("network: the flow through segments against exact answers")
let um = 1e-6
    g(d, l) = pi * d^4 / (128 * l)                                                  # Poiseuille, viscosity 1
    wall(q, d) = 32 * abs(q) / (pi * d^3)
    # two segments in a row
    series = VesselNetwork([0.0, 100um, 300um], [0.0, 0.0, 0.0], [1, 2], [2, 3], [20um, 10um]; inlets = [1], outlets = [3])
    @t nnodes(series) == 3 && nsegments(series) == 2 && series.len == [100um, 200um]
    f = network_flow(series; dp = 2.0)
    q = 2.0 / (1 / g(20um, 100um) + 1 / g(10um, 200um))
    @t isapprox(f.total, q; rtol = 1e-12) && all(isapprox.(f.flow, q; rtol = 1e-12)) && isapprox(f.outflow, q; rtol = 1e-12)
    @t isapprox(f.shear[1], wall(q, 20um); rtol = 1e-12) && isapprox(f.shear[2], wall(q, 10um); rtol = 1e-12)
    @t isapprox(f.pressure[2], 2.0 - q / g(20um, 100um); rtol = 1e-12) && f.pressure[1] == 2.0 && f.pressure[3] == 0.0
    # the wall shear rate of one tube: gamma = d dp / (4 mu l)
    one = VesselNetwork([0.0, 250um], [0.0, 0.0], [1], [2], [16um]; inlets = [1], outlets = [2])
    @t isapprox(network_flow(one; dp = 5.0, viscosity = 3e-3).shear[1], 16um * 5.0 / (4 * 3e-3 * 250um); rtol = 1e-12)
    # two segments side by side, with their own lengths
    par = VesselNetwork([0.0, 100um], [0.0, 0.0], [1, 1], [2, 2], [20um, 10um]; len = [100um, 200um], inlets = [1], outlets = [2])
    f = network_flow(par; dp = 3.0)
    @t isapprox(f.total, 3.0 * (g(20um, 100um) + g(10um, 200um)); rtol = 1e-12)
    @t isapprox(f.flow[1] / f.flow[2], g(20um, 100um) / g(10um, 200um); rtol = 1e-12)
    # a bridge: nodes 1 (in), 2 and 3 (middle), 4 (out); segments 1-2, 1-3, 2-4, 3-4 and the bridge 2-3
    xs = [0.0, 100um, 100um, 200um]; ys = [0.0, 100um, -100um, 0.0]
    bridge = VesselNetwork(xs, ys, [1, 1, 2, 3, 2], [2, 3, 4, 4, 3], fill(20um, 5); inlets = [1], outlets = [4])
    f = network_flow(bridge)
    @t abs(f.flow[5]) < 1e-12 * f.total && isapprox(f.pressure[2], 0.5; rtol = 1e-12) && isapprox(f.pressure[3], 0.5; rtol = 1e-12)
    uneven = with_diameters(bridge, [20um, 12um, 14um, 20um, 16um])
    f = network_flow(uneven)
    G = [g(uneven.diam[e], uneven.len[e]) for e in 1:5]
    p23 = [G[1] + G[3] + G[5] -G[5]; -G[5] G[2] + G[4] + G[5]] \ [G[1], G[2]]            # the two inner pressures by hand
    @t isapprox(f.pressure[2], p23[1]; rtol = 1e-12) && isapprox(f.pressure[3], p23[2]; rtol = 1e-12)
    @t isapprox(f.flow[5], G[5] * (p23[1] - p23[2]); rtol = 1e-10) && f.imbalance < 1e-12 && isapprox(f.total, f.outflow; rtol = 1e-12)
    # twice the pressure, twice the flow; twice the viscosity, half the flow
    @t isapprox(network_flow(uneven; dp = 2.0).flow, 2 .* f.flow; rtol = 1e-12) && isapprox(network_flow(uneven; viscosity = 2.0).flow, f.flow ./ 2; rtol = 1e-12)
    # a closed segment carries nothing, and what it cuts off has no pressure
    f = network_flow(uneven; open = [true, true, true, true, false])
    @t f.flow[5] == 0.0 && isapprox(f.total, 1 / (1 / G[1] + 1 / G[3]) + 1 / (1 / G[2] + 1 / G[4]); rtol = 1e-12)
    f = network_flow(uneven; open = [false, true, false, true, false])                       # node 2 hangs on nothing
    @t isnan(f.pressure[2]) && !f.joined[2] && f.joined[3] && isapprox(f.total, 1 / (1 / G[2] + 1 / G[4]); rtol = 1e-12)
    f = network_flow(uneven; open = [true, false, true, false, true])                        # node 3 is a dead end behind the bridge
    @t f.joined[3] && abs(f.flow[5]) < 1e-12 * f.total && isapprox(f.pressure[3], f.pressure[2]; rtol = 1e-12)
    f = network_flow(uneven; open = [false, false, true, true, true])                        # nothing leaves the inlet
    @t f.total == 0.0 && all(abs.(f.flow) .< 1e-30) && all(f.shear .< 1e-10)
    dp = pressure_for_mean_shear(uneven, 77.0)
    @t isapprox(sum(network_flow(uneven; dp = dp).shear) / 5, 77.0; rtol = 1e-12)
    among = BitVector([true, false, false, true, false])
    @t isapprox(sum(network_flow(uneven; dp = pressure_for_mean_shear(uneven, 50.0; among = among)).shear[among]) / 2, 50.0; rtol = 1e-12)
    @t_throws VesselNetwork(xs, ys, [1, 1], [2, 5], [20um, 20um]; inlets = [1], outlets = [4])      # node 5 does not exist
    @t_throws VesselNetwork(xs, ys, [1, 2], [2, 2], [20um, 20um]; inlets = [1], outlets = [4])      # a segment from a node to itself
    @t_throws VesselNetwork(xs, ys, [1, 2], [2, 4], [20um, 0.0]; inlets = [1], outlets = [4])
    @t_throws VesselNetwork(xs, ys, [1, 2], [2, 4], [20um, 20um]; inlets = [1], outlets = [1])      # inlet and outlet at once
    @t_throws VesselNetwork(xs, ys, [1, 2], [2, 4], [20um, 20um]; inlets = Int[], outlets = [4])
    @t_throws network_flow(uneven; open = [true, true])
    @t_throws network_flow(uneven; viscosity = 0.0)
    @t_throws pressure_for_mean_shear(uneven, 77.0; among = falses(5))
end

section("network: the honeycomb")
let um = 1e-6
    hc = honeycomb_network(4, 8; side = 150um)
    net = hc.net
    degree = zeros(Int, nnodes(net))
    for e in 1:nsegments(net)
        degree[net.from[e]] += 1; degree[net.to[e]] += 1
    end
    @t length(net.inlets) == 4 && length(net.outlets) == 4 && nnodes(net) == 4 * 8 + 8
    @t nsegments(net) == 4 * 7 + 3 * 4 + 8 && count(hc.stem) == 3 * 4 + 8                 # 28 branches; 12 stems between chains, 8 at the ends
    @t all(degree[net.inlets] .== 1) && all(degree[net.outlets] .== 1) && count(==(3), degree) == 4 * 6 && count(==(2), degree) == 8
    @t all(isapprox.(net.len, 150um; rtol = 1e-12))
    @t all(isapprox(hypot(net.x[net.from[e]] - net.x[net.to[e]], net.y[net.from[e]] - net.y[net.to[e]]), 150um; rtol = 1e-9) for e in 1:nsegments(net))   # drawn to scale
    @t all(isapprox.(net.diam[hc.stem], 20um; rtol = 1e-12)) && all(isapprox.(net.diam[.!hc.stem], 20um / cbrt(2); rtol = 1e-12))
    @t all(net.x[net.inlets] .== 0.0) && all(isapprox.(net.x[net.outlets], maximum(net.x); rtol = 1e-12))
    # without edges every segment has the same wall shear rate, and a branch carries half the flow of a stem
    round_hc = honeycomb_network(4, 8; side = 150um, wrap = true)
    f = network_flow(round_hc.net)
    @t maximum(f.shear) / minimum(f.shear) - 1 < 1e-10 && f.imbalance < 1e-10
    @t all(isapprox.(abs.(f.flow[.!round_hc.stem]), f.flow[findfirst(round_hc.stem)] / 2; rtol = 1e-10))
    @t all(f.flow[round_hc.stem] .> 0)                                                   # stems are counted along the flow
    # with branches as wide as stems, a stem has twice the wall shear rate of a branch
    same = honeycomb_network(4, 8; side = 150um, wrap = true, murray = false)
    f = network_flow(same.net)
    @t all(isapprox.(f.shear[same.stem] ./ f.shear[findfirst(.!same.stem)], 2.0; rtol = 1e-10))
    # the size of the mesh does not change the pattern of the flow
    big = honeycomb_network(4, 8; side = 300um)
    fa = network_flow(hc.net; dp = pressure_for_mean_shear(hc.net, 77.0)); fb = network_flow(big.net; dp = pressure_for_mean_shear(big.net, 77.0))
    @t isapprox(fa.shear, fb.shear; rtol = 1e-10)
    @t_throws honeycomb_network(4, 7; wrap = true)
    @t_throws honeycomb_network(0, 8)
    @t_throws honeycomb_network(4, 8; side = 0.0)
end

section("network: clots, and the blood that finds another way")
let um = 1e-6
    rule = (L, d) -> 0.2e6 * L                                                           # 0.2 1/s per um of TF, whatever the width
    # two equal tubes side by side, each from the inlet to the outlet
    two = VesselNetwork([0.0, 200um], [0.0, 0.0], [1, 1], [2, 2], [20um, 20um]; len = [200um, 200um], inlets = [1], outlets = [2])
    dp = pressure_for_mean_shear(two, 50.0)
    c = clot_cascade(two, rule; L = [300um, 200um], dp = dp)                                 # thresholds 60 and 40 1/s: only the first clots
    @t c.blocked == [true, false] && c.first_blocked == [true, false] && c.rounds == 1 && c.clot_round == [0, -1]
    @t isapprox(c.shear[2], 50.0; rtol = 1e-12) && isapprox(c.flow / c.flow_first, 0.5; rtol = 1e-12) && isapprox(c.drop, dp; rtol = 1e-12)   # a fixed pressure: the other tube keeps its flow
    c = clot_cascade(two, rule; L = [300um, 200um], dp = dp, upstream_share = 1.0)           # a fixed flow: the other tube takes it all
    @t c.blocked == [true, false] && isapprox(c.shear[2], 100.0; rtol = 1e-12) && isapprox(c.flow, c.flow_first; rtol = 1e-12) && isapprox(c.drop, 2 * dp; rtol = 1e-12)
    c = clot_cascade(two, rule; L = [300um, 200um], dp = dp, upstream_share = 0.5)           # in between: dp / (0.5 + 0.5 * 0.5)
    @t isapprox(c.drop, dp * 4 / 3; rtol = 1e-12) && isapprox(c.shear[2], 50.0 * 4 / 3; rtol = 1e-12)
    # both below their threshold (60 1/s): together they both clot; one by one, the second is saved if the flow is fixed
    c = clot_cascade(two, rule; L = 300um, dp = dp, upstream_share = 1.0)
    @t all(c.blocked) && !c.connected && c.flow == 0.0 && c.drop == Inf && !any(c.no_flow)     # both clotted while blood still flowed
    c = clot_cascade(two, rule; L = 300um, dp = dp, upstream_share = 1.0, order = :one_by_one)
    @t count(c.blocked) == 1 && c.connected && isapprox(maximum(c.shear), 100.0; rtol = 1e-12) && all(c.first_blocked)
    c = clot_cascade(two, rule; L = 300um, dp = dp, order = :one_by_one)                     # a fixed pressure saves nothing
    @t all(c.blocked) && c.rounds == 2 && sort(c.clot_round) == [0, 1]
    # the order: the segment furthest below its threshold goes first
    c = clot_cascade(two, rule; L = [300um, 400um], dp = dp, upstream_share = 1.0, order = :one_by_one)   # 50/60 against 50/80
    @t c.blocked == [false, true]
    # two tubes in a row: the slow one clots, the other loses its flow and clots in the next round
    row = VesselNetwork([0.0, 200um, 400um], [0.0, 0.0, 0.0], [1, 2], [2, 3], [20um, 10um]; inlets = [1], outlets = [3])
    f = network_flow(row)
    dprow = 80.0 / f.shear[2]                                                                # shear rates 10 and 80 1/s
    c = clot_cascade(row, rule; L = 100um, dp = dprow)                                       # threshold 20 1/s
    @t isapprox(c.shear_first, [10.0, 80.0]; rtol = 1e-12) && c.first_blocked == [true, false] && all(c.blocked) && c.clot_round == [0, 1] && c.rounds == 2 && !c.connected
    @t c.no_flow == [false, true]                                                            # the second tube carried no blood when it was counted as clotted
    c = clot_cascade(row, rule; L = 100um, dp = dprow, redistribute = false)                 # vessels that do not know of each other
    @t c.blocked == [true, false] && c.rounds == 1 && c.flow == 0.0 && !c.connected && !any(c.no_flow)
    c = clot_cascade(row, rule; L = 40um, dp = dprow)                                        # threshold 8 1/s: nothing clots
    @t !any(c.blocked) && c.rounds == 0 && c.clot_round == [-1, -1] && c.flow == c.flow_first && c.connected
    c = clot_cascade(row, rule; L = [0.0, 0.0], dp = dprow, blocked = [true, false])         # no TF: the second never clots, even without flow
    @t c.blocked == [true, false] && c.clot_round == [0, -1] && c.flow == 0.0
    # the rule with the width of the vessel in it
    wide = rule_with_width(L -> 0.2e6 * L, (10um, 20um, 40um), (1.8, 1.0, 0.85))
    @t isapprox(wide(100um, 20um), 20.0; rtol = 1e-12) && isapprox(wide(100um, 10um), 36.0; rtol = 1e-12) && isapprox(wide(100um, 15um), 28.0; rtol = 1e-12)
    @t isapprox(wide(100um, 5um), 36.0; rtol = 1e-12) && isapprox(wide(100um, 80um), 17.0; rtol = 1e-12) && isapprox(wide(100um, 30um), 18.5; rtol = 1e-12)
    c = clot_cascade(row, wide; L = 100um, dp = dprow * 0.4)                                 # shear rates 4 and 32 1/s against 20 and 36: both below at once
    @t all(c.first_blocked) && all(c.clot_round .== 0)
    # a honeycomb: more TF never leaves fewer segments below their threshold at first, and clots stay
    hc = honeycomb_network(6, 10)
    widths = hc.net.diam .* [1 + 0.3 * sin(7.0 * e) for e in 1:nsegments(hc.net)]
    net = with_diameters(hc.net, widths)
    dph = pressure_for_mean_shear(net, 77.0)
    last_first = 0
    for L in (50um, 100um, 200um, 400um)
        c = clot_cascade(net, wide; L = L, dp = dph)
        frozen = clot_cascade(net, wide; L = L, dp = dph, redistribute = false)
        @t count(c.first_blocked) >= last_first && all(c.first_blocked .<= c.blocked) && frozen.blocked == c.first_blocked
        @t all((c.clot_round .>= 0) .== c.blocked) && (c.connected ? c.flow > 0 : c.flow == 0.0)
        last_first = count(c.first_blocked)
    end
    c = clot_cascade(net, wide; L = 100um, dp = dph)
    again = clot_cascade(net, wide; L = 100um, dp = dph, blocked = c.blocked)                 # nothing more to clot
    @t again.blocked == c.blocked && again.rounds == 0
    @t_throws clot_cascade(net, wide; L = 100um, dp = 0.0)
    @t_throws clot_cascade(net, wide; L = 100um, dp = dph, upstream_share = 1.5)
    @t_throws clot_cascade(net, wide; L = 100um, dp = dph, order = :sideways)
    @t_throws clot_cascade(net, wide; L = [100um, 200um], dp = dph)
    @t_throws clot_cascade(net, wide; L = -1.0, dp = dph)
    @t_throws rule_with_width(L -> L, (20um, 10um), (1.0, 2.0))
end

section("network: laid in the plane of the tissue slice")
let um = 1e-6, p0 = OxygenTissue(Pm = 0.0)
    # one straight vessel, 20 um wide, on a row of cell centres
    one = VesselNetwork([0.0, 800um], [0.0, 0.0], [1], [2], [20um]; inlets = [1], outlets = [2])
    lay = network_layout(one; h = 4um, margin = 102um)
    s = lay.slice
    @t (s.nx, s.ny) == (251, 51) && isapprox(lay.x0, -102um; rtol = 1e-12)
    rows = [count(lay.vessel[126, :])]                                                        # the lumen across the vessel, at mid-length
    @t rows == [5] && all(lay.vessel[126, 24:28])                                             # 5 cells of 4 um
    stadium = (800um * 20um + pi * (10um)^2) / (4um)^2
    @t abs(length(lay.lumen[1]) - stadium) < 0.02 * stadium && count(lay.vessel) == length(lay.lumen[1])
    @t length(lay.territory[1]) == s.nx * s.ny - count(lay.vessel)
    # the tissue a segment sees: its territory, or all tissue within a reach of its centre line
    ring = (800um * 100um + pi * (50um)^2 - 800um * 20um - pi * (10um)^2) / (4um)^2             # within 50 um of the centre line, lumen left out
    near = network_zones(one, lay; reach = 50um)
    @t abs(length(near[1]) - ring) < 0.02 * ring && issubset(near[1], lay.territory[1]) && !any(lay.vessel[near[1]])
    @t network_zones(one, lay) == lay.territory
    @t_throws network_zones(one, lay; reach = 0.0)
    # oxygen from a vessel that acts as a wall: P = P0 - (M0 / K) (w x - x^2 / 2) across tissue w wide (zero-order use)
    o = network_oxygen(p0, lay, [true]; tol = 1e-8)
    a = p0.M0 / krogh_coefficient(p0)
    w = 92um
    exact(x) = p0.P_blood - a * (w * x - x^2 / 2)
    @t o.converged && all(abs(o.P[126, 28 + k] - exact((k - 0.5) * 4um)) < 0.05 for k in 1:23)        # above the vessel, at mid-length
    @t abs(o.P[126, 51] - exact(90um)) < 0.05 && abs(o.P[126, 1] - o.P[126, 51]) < 1e-6           # the same below
    closed = network_oxygen(p0, lay, [false])
    @t closed.converged && maximum(closed.P) == 0.0 && count(closed.grid.inert) == count(lay.vessel) && !any(closed.grid.source)
    # a honeycomb: lumens overlap at the nodes, territories share out the tissue
    hc = honeycomb_network(3, 6; side = 150um)
    lay = network_layout(hc.net; h = 5um, margin = 75um)
    ns = nsegments(hc.net)
    @t sum(length, lay.lumen) > count(lay.vessel) && sort(unique(reduce(vcat, lay.lumen))) == findall(vec(lay.vessel))
    @t sum(length, lay.territory) == lay.slice.nx * lay.slice.ny - count(lay.vessel) && allunique(reduce(vcat, lay.territory))
    G = network_grid(lay, trues(ns))
    @t G.source == lay.vessel && !any(G.inert) && G.ntissue == sum(length, lay.territory)
    only_first = falses(lay.slice.nx, lay.slice.ny); only_first[lay.territory[1]] .= true
    seen = network_zones(hc.net, lay; within = only_first)                                    # nothing counts but the territory of segment 1
    @t seen[1] == lay.territory[1] && all(isempty, seen[2:end])
    wide = network_zones(hc.net, lay; reach = 100um, within = only_first)
    @t issubset(wide[1], lay.territory[1]) && count(!isempty, wide) > 1 && all(issubset(z, lay.territory[1]) for z in wide)   # its neighbours see part of it too
    @t_throws network_zones(hc.net, lay; within = falses(2, 2))
    @t_throws network_zones(honeycomb_network(2, 4).net, lay)
    open = trues(ns); open[1] = false
    G = network_grid(lay, open)
    @t count(G.inert) > 0 && count(G.inert) < length(lay.lumen[1]) && count(G.source) + count(G.inert) == count(lay.vessel)   # the ends of the clotted segment lie in open ones
    @t_throws network_layout(honeycomb_network(2, 4; wrap = true).net)                         # not drawn to scale
    @t_throws network_grid(lay, trues(3))
    @t_throws network_layout(hc.net; h = 0.0)
    # the map with the vessels drawn as lines: orange for open, black for clotted
    o = network_oxygen(OxygenTissue(), lay, open)
    seg(e) = ((hc.net.x[hc.net.from[e]] - lay.x0) / um, (hc.net.y[hc.net.from[e]] - lay.y0) / um, (hc.net.x[hc.net.to[e]] - lay.x0) / um, (hc.net.y[hc.net.to[e]] - lay.y0) / um, hc.net.diam[e] / um)
    path = tempname() * ".svg"
    svg_field(path, xcenters(lay.slice) ./ um, ycenters(lay.slice) ./ um, o.P; zmax = 60.0, title = "a network",
              open_segments = [seg(e) for e in 1:ns if open[e]], closed_segments = [seg(e) for e in 1:ns if !open[e]])
    txt = read(path, String)
    @t startswith(txt, "<svg") && endswith(strip(txt), "</svg>") && !occursin("NaN", txt)
    @t count("stroke=\"#eb6834\"", txt) == (ns - 1) + 1 && occursin(">open vessel<", txt) && occursin(">clotted vessel<", txt)   # one line per open segment and one in the key
    rm(path)
end

section("network: the whole chain, with and without the way back")
let um = 1e-6, p = OxygenTissue()
    rule = (L, d) -> 0.2e6 * L
    # three vessels side by side, 300 um apart, each from its own inlet to its own outlet; the middle one is narrow and slow
    x = [0.0, 800um, 0.0, 800um, 0.0, 800um]; y = [0.0, 0.0, 300um, 300um, 600um, 600um]
    net = VesselNetwork(x, y, [1, 3, 5], [2, 4, 6], [20um, 10um, 20um]; inlets = [1, 3, 5], outlets = [2, 4, 6])
    dp = 100.0 / network_flow(net).shear[1]                                                  # shear rates 100, 50 and 100 1/s
    lay = network_layout(net; h = 5um, margin = 100um)
    L0 = 300um                                                                               # threshold 60 1/s: the middle vessel clots
    r0 = network_loop(p, net, lay, rule; L0 = L0, dp = dp)
    c0 = clot_cascade(net, rule; L = L0, dp = dp)
    @t r0.blocked == [false, true, false] && r0.blocked == c0.blocked && r0.rounds == 0 && r0.cascade_blocked == r0.blocked && r0.first_blocked == [false, true, false]
    @t isapprox(r0.flow / r0.flow_first, 32 / 33; rtol = 1e-12)                                 # the narrow vessel carried 1/33 of the flow (widths 2 : 1 : 2, flow as the fourth power)
    alone = network_oxygen(p, lay, [true, false, true])
    @t r0.P == alone.P && r0.P == r0.P_first
    h = hypoxic_share(alone.P, lay.territory, p.P_hypoxia)
    @t 0.02 < h[1] < 0.6 && isapprox(h[1], h[3]; rtol = 1e-6) && r0.hypoxic == h                  # part of the outer vessels' territories is short of oxygen
    need = (100.0 / 60.0 - 1) / h[1]                                                          # the gain that lifts their threshold to 100 1/s
    under = network_loop(p, net, lay, rule; L0 = L0, dp = dp, gain = 0.98 * need)
    over = network_loop(p, net, lay, rule; L0 = L0, dp = dp, gain = 1.02 * need)
    @t under.blocked == [false, true, false] && under.rounds == 0 && isapprox(under.L[1], L0 * (1 + 0.98 * need * h[1]); rtol = 1e-12)
    @t all(over.blocked) && over.rounds == 1 && over.cascade_blocked == [false, true, false] && over.first_blocked == [false, true, false] && over.flow == 0.0
    @t maximum(over.P) < 1e-6 && over.P_first == alone.P                                         # no vessel left: no oxygen
    frozen = network_loop(p, net, lay, rule; L0 = L0, dp = dp, gain = 1.02 * need, redistribute = false)
    @t all(frozen.blocked) && frozen.rounds == 1                                                 # side by side, the vessels do not share flow: the same answer
    @t_throws network_loop(p, net, lay, rule; L0 = L0, dp = dp, gain = -1.0)
    @t_throws network_loop(p, net, lay, rule; L0 = L0, dp = dp, zones = lay.territory[1:2])
end

# ---------------------------------------------------------------------------------
# Statistics for replicate runs (src/stats.jl)
# ---------------------------------------------------------------------------------
section("statistics: quantiles and summaries against hand calculations")
let
    @t sample_quantile([1, 2, 3, 4], 0.25) == 1.75 && sample_quantile([1, 2, 3, 4], 0.5) == 2.5 && sample_quantile([4, 1, 3, 2], 1.0) == 4.0
    @t sample_quantile([7.0], 0.3) == 7.0 && sample_quantile([1, 3], 0.0) == 1.0
    d = describe([2, 4, 4, 4, 5, 5, 7, 9])
    @t d.n == 8 && d.mean == 5.0 && isapprox(d.sd, sqrt(32 / 7); rtol = 1e-14) && isapprox(d.sem, sqrt(32 / 7) / sqrt(8); rtol = 1e-14)
    @t d.median == 4.5 && d.q1 == 4.0 && d.q3 == 5.5 && d.min == 2.0 && d.max == 9.0
    @t isnan(describe([3.0]).sd)
    @t_throws sample_quantile(Float64[], 0.5)
    @t_throws sample_quantile([1.0], 1.5)
    @t_throws describe(Int[])
end

section("statistics: bootstrap intervals and paired comparisons")
let
    x = [10.0, 12.0, 9.0, 11.0, 14.0, 8.0, 13.0, 10.0, 12.0, 11.0]
    lo, hi = bootstrap_ci(x; seed = 3)
    @t lo < 11.0 < hi && hi - lo < 4.0
    @t bootstrap_ci(x; seed = 3) == (lo, hi)                                          # the same seed gives the same interval
    @t bootstrap_ci(fill(2.5, 6)) == (2.5, 2.5)
    lo4, hi4 = bootstrap_ci(repeat(x, 4); seed = 3)                                    # four copies of the values: about half the width
    @t 0.4 < (hi4 - lo4) / (hi - lo) < 0.6
    pc = paired_comparison([3.0, 5.0, 4.0, 6.0], [1.0, 2.0, 3.0, 4.0])                 # differences 2, 3, 1, 2: all positive
    @t pc.n == 4 && pc.mean_diff == 2.0 && pc.higher == 4 && pc.lower == 0 && pc.equal == 0
    @t pc.p == 2 / 16                                                                 # exact: only all-plus and all-minus are as extreme
    same = paired_comparison([1.0, 2.0, 3.0], [1.0, 2.0, 3.0])
    @t same.p == 1.0 && same.mean_diff == 0.0 && same.ci == (0.0, 0.0) && same.equal == 3
    g = [sin(1.7 * i) for i in 1:40]
    shifted = paired_comparison(g .+ 0.5, g)                                          # every difference 0.5: random sign patterns never reach it
    @t shifted.p < 1e-3 && shifted.ci == (0.5, 0.5) && shifted.higher == 40
    noise = paired_comparison(g, -g)                                                  # differences 2 sin(1.7 i), mean close to 0
    @t noise.p > 0.05
    @t paired_comparison(g, -g; seed = 5).p == paired_comparison(g, -g; seed = 5).p
    @t_throws paired_comparison([1.0, 2.0], [1.0])
    @t_throws bootstrap_ci([1.0])
    z = 1.959963984540054                                                             # Wilson interval for a share of draws
    @t wilson_ci(0, 10)[1] == 0.0 && isapprox(wilson_ci(0, 10)[2], z^2 / (10 + z^2); rtol = 1e-12)
    @t all(isapprox.(wilson_ci(5, 10), (0.236594, 0.763406); atol = 1e-5))
    @t wilson_ci(10, 10)[2] == 1.0 && wilson_ci(10, 10)[1] < 1.0
    @t_throws wilson_ci(11, 10)
    @t_throws wilson_ci(1, 10; level = 0.8)
    dd = bootstrap_diff_ci(x .+ 3.0, x; seed = 4)                                    # unpaired: the same values shifted by 3
    @t isapprox(dd[1], 3.0; rtol = 1e-12) && dd[2] < 3.0 < dd[3]
    @t bootstrap_diff_ci(x .+ 3.0, x; seed = 4) == dd                                 # the same seed gives the same interval
    wpair = hi - lo                                                                    # two independent samples: about sqrt(2) times one sample's width
    @t 1.2 < (dd[3] - dd[2]) / wpair < 1.65
    @t bootstrap_diff_ci(fill(2.0, 5), fill(0.5, 7)) == (1.5, 1.5, 1.5)
    @t_throws bootstrap_diff_ci([1.0], [1.0, 2.0])
    # Holm's step-down adjustment, by hand: sorted 0.01, 0.03, 0.04 times 3, 2, 1 gives 0.03, 0.06, 0.04,
    # and the last is raised to the 0.06 before it
    @t all(isapprox.(holm_adjust([0.01, 0.04, 0.03]), [0.03, 0.06, 0.06]; rtol = 1e-12))
    @t holm_adjust([0.6, 0.7]) == [1.0, 1.0]                                          # capped at 1
    @t holm_adjust([0.2]) == [0.2]                                                     # a family of one is not changed
    @t isempty(holm_adjust(Float64[]))
    let q = [0.001, 0.2, 0.012, 0.04, 0.5], a = holm_adjust(q)
        @t all(a .>= q) && all(a .<= 1)                                                # never below the raw value
        @t issorted(a[sortperm(q)])                                                    # the order of the raw values is kept
        @t isapprox(a[1], 5 * 0.001; rtol = 1e-12) && isapprox(a[3], 4 * 0.012; rtol = 1e-12)
    end
    @t_throws holm_adjust([0.5, 1.2])
end

# ---------------------------------------------------------------------------------
# 3-D networks for the flow and the cascade (src/vesselnet3d.jl)
# ---------------------------------------------------------------------------------
section("3-D networks: structure, equal shear rates and conservation")
let um = 1e-6
    degrees(net) = (d = zeros(Int, nnodes(net)); for e in 1:nsegments(net); d[net.from[e]] += 1; d[net.to[e]] += 1; end; d)
    function reach(net, start)                                                          # nodes joined to `start` by any segments
        nb = [Int[] for _ in 1:nnodes(net)]
        for e in 1:nsegments(net); push!(nb[net.from[e]], net.to[e]); push!(nb[net.to[e]], net.from[e]); end
        seen = falses(nnodes(net)); seen[start] = true; st = [start]
        while !isempty(st); k = pop!(st); for m in nb[k]; seen[m] || (seen[m] = true; push!(st, m)); end; end
        seen
    end
    cl = chain_lattice_network(6, 4, 4; side = 100um, diameter = 20um)
    inslabs = 6 * 4 * 4 ÷ 2                                                             # the lattice splits in two; one half is kept
    d = degrees(cl.net)
    ends = [cl.net.inlets; cl.net.outlets]
    @t all(d[k] == 3 for k in 1:nnodes(cl.net) if !(k in ends)) && all(d[ends] .== 1)   # three segments at every junction
    @t length(cl.net.inlets) == 4 && length(cl.net.outlets) == 4 && nnodes(cl.net) == inslabs + 8
    @t nsegments(cl.net) == (6 * 16 + 5 * 8 + 16) ÷ 2 && count(cl.stem) == (5 * 8 + 16) ÷ 2 && all(cl.net.len .== 100um)
    stems_at = zeros(Int, nnodes(cl.net))
    for e in 1:nsegments(cl.net); cl.stem[e] && (stems_at[cl.net.from[e]] += 1; stems_at[cl.net.to[e]] += 1); end
    @t all(stems_at .== 1)                                                              # one stem per node
    f = network_flow(cl.net; dp = 1.0)
    @t maximum(f.shear) / minimum(f.shear) - 1 < 1e-9 && f.imbalance < 1e-9 && isapprox(f.total, f.outflow; rtol = 1e-12)
    @t all(reach(cl.net, 1))                                                            # turned: one network in three dimensions
    flat = chain_lattice_network(6, 4, 4; side = 100um, turn = false)
    @t all(reach(flat.net, 1)) && all(abs.(flat.z) .< 1e-12) && nsegments(flat.net) == (6 * 4 + 5 * 2 + 4)   # not turned: one honeycomb is kept
    ff = network_flow(flat.net; dp = 1.0)
    @t maximum(ff.shear) / minimum(ff.shear) - 1 < 1e-9                                  # a honeycomb without side edges: one shear rate
    @t all(0 .<= cl.z .<= 3 * 100um) && count(cl.inner) > 0 && length(unique(round.(cl.z; digits = 9))) == 4     # it spans the third direction
    @t !any(cl.inner[e] for e in 1:nsegments(cl.net) if cl.net.from[e] in ends || cl.net.to[e] in ends)              # end stems are not scored
    dm = diamond_network(2, 2, 12; side = 100um, diameter = 15um)
    dd = degrees(dm.net)
    zmax = maximum(dm.z)
    @t all(dd[k] == 4 for k in 1:nnodes(dm.net) if 1e-12 < dm.z[k] < zmax - 1e-12)          # four segments at every inner junction
    @t all(reach(dm.net, 1))
    fd = network_flow(dm.net; dp = 1.0)
    @t maximum(fd.shear) / minimum(fd.shear) - 1 < 1e-9 && fd.imbalance < 1e-9 && all(dm.net.len .== 100um)
    @t all(isapprox(hypot(dm.net.x[dm.net.from[e]] - dm.net.x[dm.net.to[e]], dm.net.y[dm.net.from[e]] - dm.net.y[dm.net.to[e]], dm.z[dm.net.from[e]] - dm.z[dm.net.to[e]]), 100um; rtol = 1e-9)
             for e in 1:nsegments(dm.net) if abs(dm.net.x[dm.net.from[e]] - dm.net.x[dm.net.to[e]]) < 50um && abs(dm.net.y[dm.net.from[e]] - dm.net.y[dm.net.to[e]]) < 50um)
    @t count(chain_lattice_network(8, 4, 4).inner) == 44 && count(chain_lattice_network(6, 4, 4; side = 100um).inner) == 20   # boundary midpoints are out, whatever the rounding
    @t count(diamond_network(2, 2, 12; side = 100um).inner) == 64
    @t_throws chain_lattice_network(6, 5, 4)
    @t_throws chain_lattice_network(6, 4, 3)
    @t_throws diamond_network(2, 2, 4)
end

section("3-D networks: a way through, and when random cuts take it")
let um = 1e-6
    line = VesselNetwork(collect(0.0:100um:500um), zeros(6), 1:5, 2:6, fill(10um, 5); inlets = [1], outlets = [6])
    @t has_way_through(line, trues(5)) && !has_way_through(line, [true, true, false, true, true])
    half = Ref(0.0); u_half() = 0.5
    @t random_cut_share(line, u_half) == 100 / 5                                        # in series the first cut severs
    twin = VesselNetwork([0.0, 100um], [0.0, 0.0], [1, 1], [2, 2], [10um, 12um]; len = [100um, 100um], inlets = [1], outlets = [2])
    @t random_cut_share(twin, u_half) == 100.0                                          # in parallel both must go
    g = Ref(UInt64(20261129))
    u() = (g[] = g[] * 0x5851f42d4c957f2d + 0x14057b7ef767814f; ((g[] >> 11) + 0.5) / 9007199254740992.0)
    hc = honeycomb_network(8, 14; side = 200um).net
    dm = diamond_network(3, 3, 17; side = 200um).net
    s_hc = sum(random_cut_share(hc, u) for _ in 1:40) / 40
    s_dm = sum(random_cut_share(dm, u) for _ in 1:40) / 40
    @t 28 < s_hc < 41 && s_dm > s_hc + 10                                               # four segments at a junction hold a way through for longer
    cl = chain_lattice_network(8, 4, 4)
    ends = [cl.net.inlets; cl.net.outlets]
    @t has_way_through(cl.net, trues(nsegments(cl.net))) && !has_way_through(cl.net, [!(cl.net.from[e] in cl.net.inlets || cl.net.to[e] in cl.net.inlets) for e in 1:nsegments(cl.net)])
    @t_throws has_way_through(line, trues(4))
    @t_throws random_cut_share(VesselNetwork([0.0, 1.0, 2.0], [0.0, 0.0, 0.0], [2], [3], [1.0]; inlets = [1], outlets = [3]), u_half)
end

# ---------------------------------------------------------------------------------
# Large networks: the flow by conjugate gradients (src/bignet.jl)
# ---------------------------------------------------------------------------------
section("large networks: conjugate-gradient flow against the direct solver")
let um = 1e-6
    widths(n, seed) = (st = UInt64(seed); [begin st = st * 0x5851f42d4c957f2d + 0x14057b7ef767814f; 20um * (0.7 + 0.6 * ((st >> 11) / 9007199254740992.0)) end for _ in 1:n])
    hc = honeycomb_network(8, 14; side = 200um).net
    worst = 0.0
    for seed in 1:5
        n = with_diameters(hc, widths(nsegments(hc), seed))
        a = network_flow(n; dp = 3.0, viscosity = 2e-3); b = network_flow_cg(n; dp = 3.0, viscosity = 2e-3)
        worst = max(worst, maximum(abs.(a.flow .- b.flow)) / maximum(abs.(a.flow)), abs(a.total / b.total - 1))
    end
    @t worst < 1e-9
    cl = chain_lattice_network(8, 4, 4)
    n3 = with_diameters(cl.net, widths(nsegments(cl.net), 9))
    a = network_flow(n3); b = network_flow_cg(n3)
    @t maximum(abs.(a.flow .- b.flow)) / maximum(abs.(a.flow)) < 1e-9 && b.imbalance < 1e-9 && b.residual <= 1e-12 && b.iterations > 0
    warm = network_flow_cg(n3; p_start = b.pressure)
    @t warm.iterations <= 2 && maximum(abs.(warm.flow .- b.flow)) / maximum(abs.(b.flow)) < 1e-9          # a solved start needs (almost) nothing
    far = network_flow_cg(n3; p_start = 1e6 .* a.pressure)                                               # a start far off: the true residual decides
    @t far.residual <= 1e-10 && maximum(abs.(far.flow .- a.flow)) / maximum(abs.(a.flow)) < 1e-9 && far.imbalance < 1e-9
    # closed segments and a part cut off: the same answers as the direct solver, NaN where nothing joins
    open = trues(nsegments(hc)); open[1:12] .= false
    n = with_diameters(hc, widths(nsegments(hc), 3))
    a = network_flow(n; open = open); b = network_flow_cg(n; open = open)
    @t isequal(isnan.(a.pressure), isnan.(b.pressure)) && maximum(abs.(a.flow .- b.flow)) / maximum(abs.(a.flow)) < 1e-9 && a.joined == b.joined
    line = VesselNetwork([0.0, 100um, 200um], [0.0, 0.0, 0.0], [1, 2], [2, 3], [10um, 10um]; inlets = [1], outlets = [3])
    @t isapprox(network_flow_cg(line; dp = 2.0).pressure[2], 1.0; rtol = 1e-12)
    @t_throws network_flow_cg(line; open = [true])
    @t_throws network_flow_cg(line; p_start = [1.0])
    @t_throws network_flow_cg(n3; maxiter = 1)
end

section("large networks: the cascade with the iterative solver")
let um = 1e-6
    rule(L, d) = 0.14e6 * L * (20um / d)                                                   # a rule of the kind of step 2: threshold grows with TF length
    widths(n, seed) = (st = UInt64(seed); [begin st = st * 0x5851f42d4c957f2d + 0x14057b7ef767814f; 20um * exp(0.3 * (((st >> 11) / 9007199254740992.0) - 0.5) * 3.4) end for _ in 1:n])
    hc = honeycomb_network(8, 14; side = 200um).net
    same = true
    for seed in 1:6, (L, kw) in ((100um, (upstream_share = 0.0,)), (150um, (upstream_share = 0.0,)), (150um, (upstream_share = 1.0, order = :one_by_one)), (100um, (redistribute = false,)))
        n = with_diameters(hc, widths(nsegments(hc), seed))
        dp = pressure_for_mean_shear(n, 77.0)
        @t isapprox(dp, pressure_for_mean_shear(n, 77.0; solver = :cg); rtol = 1e-9)
        c1 = clot_cascade(n, rule; L = L, dp = dp, kw...); c2 = clot_cascade(n, rule; L = L, dp = dp, solver = :cg, kw...)
        same &= c1.blocked == c2.blocked && c1.rounds == c2.rounds && c1.clot_round == c2.clot_round && c1.connected == c2.connected &&
                isapprox(c1.flow, c2.flow; rtol = 1e-8, atol = 1e-30)
    end
    @t same
    same_len = true                                                                        # segments 150 instead of 200 um long: the same shear rates, the same cascade
    hc150 = honeycomb_network(8, 14; side = 150um).net
    for seed in 1:4, kw in ((upstream_share = 0.0,), (upstream_share = 1.0, order = :one_by_one))
        w = widths(nsegments(hc), seed)
        a = with_diameters(hc, w); b = with_diameters(hc150, w)
        ca = clot_cascade(a, rule; L = 125um, dp = pressure_for_mean_shear(a, 77.0), kw...)
        cb = clot_cascade(b, rule; L = 125um, dp = pressure_for_mean_shear(b, 77.0), kw...)
        same_len &= ca.blocked == cb.blocked && ca.rounds == cb.rounds && any(ca.blocked) && !all(ca.blocked)
    end
    @t same_len
    apart = VesselNetwork([0.0, 1.0, 2.0, 3.0], [0.0, 0.0, 0.0, 0.0], [1, 3], [2, 4], [1e-5, 1e-5]; inlets = [1], outlets = [4])   # no way through
    @t_throws clot_cascade(apart, rule; L = 100um, dp = 1.0)
    @t_throws clot_cascade(apart, rule; L = 100um, dp = 1.0, solver = :cg)
    @t_throws clot_cascade(hc, rule; L = 100um, dp = 1.0, solver = :sparse)
    @t_throws pressure_for_mean_shear(hc, 77.0; solver = :sparse)
end

# ---------------------------------------------------------------------------------
# Fast rules for the tissue without oxygen (src/necrosis.jl, anoxic_share_3d in src/bignet.jl)
# ---------------------------------------------------------------------------------
section("necrosis rules: the distance transform against brute force")
let
    st = Ref(UInt64(7)); u() = (st[] = st[] * 0x5851f42d4c957f2d + 0x14057b7ef767814f; (st[] >> 11) / 9007199254740992.0)
    m = BitMatrix([u() < 0.02 for i in 1:37, j in 1:23]); m[5, 5] = true
    src = [(i, j) for i in 1:37, j in 1:23 if m[i, j]]
    D = distance_map(m; h = 2.0)
    @t D == [minimum(hypot(2.0 * (i - a), 2.0 * (j - b)) for (a, b) in src) for i in 1:37, j in 1:23]
    m3 = BitArray([u() < 0.01 for i in 1:15, j in 1:11, k in 1:9]); m3[3, 4, 5] = true
    src3 = [(i, j, k) for i in 1:15, j in 1:11, k in 1:9 if m3[i, j, k]]
    D3 = distance_map(m3; h = 1.5)
    @t maximum(abs.(D3 .- [1.5 * minimum(sqrt((i - a)^2 + (j - b)^2 + (k - c)^2) for (a, b, c) in src3) for i in 1:15, j in 1:11, k in 1:9])) < 1e-12
    @t all(isinf, distance_map(falses(4, 5); h = 1.0))
    one = falses(9, 9); one[5, 5] = true
    rule = distance_rule(one, trues(9, 9); h = 1.0, reach = 2.5)
    @t rule[5, 5] == false && rule[5, 7] == false && rule[5, 8] == true && rule[7, 7] == true && count(rule) == 81 - 21   # 21 cells within 2.5 cells
    @t_throws distance_map(trues(2, 2, 2, 2); h = 1.0)
    @t_throws distance_map(trues(3, 3); h = 0.0)
end

section("necrosis rules: one parameter each, set on a single vessel")
let um = 1e-6
    p = OxygenTissue()
    reach = calibrate_reach(p)
    r, P = radial_profile(p; Rc = 10um, Rt = 400um, n = 4000)
    Rlabel = r[findfirst(<(p.P_necrosis), P)]
    @t abs(reach + 9um - Rlabel) < 4um                                               # the reach is the label radius less the lumen
    # the rule reproduces the full solver around the vessel it was set on
    R = 1.6 * krogh_supply_radius(OxygenTissue(Pm = 0.0); Rc = 10um) + 8um; half = ceil(R / 2um) * 2um
    s = TissueSlice(2half, 2half; h = 2um)
    dom = BitMatrix([((i - 0.5) * 2um - half)^2 + ((j - 0.5) * 2um - half)^2 <= R^2 for i in 1:s.nx, j in 1:s.ny])
    f = oxygen_field(p, s, [MicroVessel(x = half, y = half, radius = 10um)]; domain = dom, tol = 1e-8)
    full = tissue_state(p, s, f).necrotic
    fast = distance_rule(f.source, f.tissue; h = 2um, reach = reach)
    @t count(full .!= fast) <= 0.01 * count(full)
    Pe = calibrate_coarse(p)
    @t p.P_blood < Pe < 2p.P_blood                                                  # a single coarse cell needs a little more than blood pressure
    # the calibration takes the ring of coarse cells whose area is nearest the target, and says where that ring ends
    rg = calibrate_coarse(p; ring = true)
    @t rg.P_eff == Pe && rg.lo == Pe && rg.lo < rg.hi
    @t abs(rg.cells - rg.target_cells) <= 4.5                                          # around one vessel the rings of 20-um cells are 4 to 8 cells apart here
    rt = HemoOS._nearest_ring(x -> floor(x), 3.4, 1.0, 10.0)                            # a toy area: one ring per mmHg
    @t isapprox(rt.lo, 3.0; atol = 1e-6) && isapprox(rt.hi, 4.0; atol = 1e-6) && rt.area == 3.0     # 3 is nearer 3.4 than 4 is
    rt = HemoOS._nearest_ring(x -> floor(x), 3.6, 1.0, 10.0)
    @t isapprox(rt.lo, 4.0; atol = 1e-6) && isapprox(rt.hi, 5.0; atol = 1e-6) && rt.area == 4.0
    @t_throws HemoOS._nearest_ring(x -> floor(x), 20.0, 1.0, 10.0)                      # no pressure up to the limit is enough
    rm = calibrate_coarse(OxygenTissue(P_blood = 26.0, M0 = 10.7 * 1.06e-3); ring = true)
    @t rm.cells == 61 && 26.0 < rm.lo < 27.5 && rm.hi > 29.0                          # the measured values: the 61-cell ring, 0.4 cells from the target (the ring of 69 was 13% over)
    @t abs(calibrate_coarse(p; from = :fine) - 64.28) < 0.01                          # the target from the 2-um disc instead: the next ring up
    @t_throws calibrate_coarse(p; from = :disc)
    measured = calibrate_reach(OxygenTissue(P_blood = 26.0, M0 = 10.7 * 1.06e-3))
    @t measured < 0.7 * reach                                                         # less oxygen and faster use reach less far
    node4 = calibrate_reach(p; h = 4um, from = :centre); spread4 = calibrate_reach(p; h = 4um, from = :centre, placements = 4)
    radial = r[findfirst(<(p.P_necrosis), P)]
    @t abs(spread4 - radial) < abs(node4 - radial) && abs(spread4 - radial) < 1.5um    # a vessel placed anywhere: the reach of the radial solver
    @t calibrate_reach(p; h = 4um, from = :centre, placements = 1) == node4
    @t_throws calibrate_reach(p; placements = 0)
end

section("necrosis rules: a cord fed from its surface, and a straight vessel in three dimensions")
let um = 1e-6
    z = OxygenTissue(Pm = 0.0); K = krogh_coefficient(z); q = z.M0 / K
    rr, P = cord_profile(z; R = 150um, P0 = 40.0)
    @t maximum(abs.(P .- (40.0 .- q / 4 .* ((150um)^2 .- rr .^ 2)))) < 1e-3 * 40        # all oxygenated: the parabola
    c = cord_rim(z; P0 = 40.0)
    @t isapprox(c.Rcrit, 2 * sqrt((40.0 - z.P_necrosis) * K / z.M0); rtol = 5e-3)       # the axis reaches the anoxia level at the exact radius
    @t 0.6 < c.ratio < 0.72                                                             # rim against critical radius: below 1 (1/sqrt(2) only for a zero threshold and a cord much wider than its rim; 1 in a slab)
    cm = cord_rim(OxygenTissue(); P0 = 20.0)
    @t 0.6 < cm.ratio < 0.8
    # one straight perfused segment through a box: the share farther than the reach is known exactly
    line = VesselNetwork([-1.0, 3.0, 1.0], [0.0, 0.0, 0.0], [1, 3], [2, 1], [1e-5, 1e-5]; len = [4.0, 2.0], inlets = [1], outlets = [2])
    zz = [0.0, 0.0, 0.0]
    a = anoxic_share_3d(line, zz, [true, false]; reach = 0.3, box = ((0.0, 2.0), (-0.5, 0.5), (-0.5, 0.5)), npoints = 100_000, seed = 3)
    exact = 1 - pi * 0.3^2 / 1.0
    @t abs(a.share - exact) < 4 * a.se && a.n == 100_000
    none = anoxic_share_3d(line, zz, [false, false]; reach = 0.3, box = ((0.0, 2.0), (-0.5, 0.5), (-0.5, 0.5)), npoints = 1000)
    @t none.share == 1.0
    skip = anoxic_share_3d(line, zz, [true, false]; reach = 0.3, box = ((0.0, 2.0), (-0.5, 0.5), (-0.5, 0.5)), npoints = 1000, longest = 1.0)
    @t skip.share == 1.0                                                                # a segment longer than `longest` is left out
    @t_throws anoxic_share_3d(line, zz[1:2], [true, false]; reach = 0.3, box = ((0.0, 2.0), (-0.5, 0.5), (-0.5, 0.5)))
    @t_throws cord_profile(z; R = -1.0, P0 = 40.0)
end

# ---------------------------------------------------------------------------------
# The coarse oxygen grid in three dimensions (src/oxygen3d.jl)
# ---------------------------------------------------------------------------------
section("3-D oxygen: against the two-dimensional solver, and the cells a segment passes through")
let um = 1e-6
    p = OxygenTissue()
    # parallel lines of cells along z are vessels crossing a slice: the 3-D answer must be the 2-D one
    n = 30; fixed3 = falses(n, n, 3); centres = Tuple{Float64,Float64}[]; fixed2 = falses(n, n)
    for (i, j) in ((6, 7), (19, 9), (12, 24))
        fixed3[i, j, :] .= true; fixed2[i, j] = true
    end
    q = OxygenTissue(P_blood = 64.0)
    f3 = oxygen_field_3d(q, fixed3; h = 20um, tol = 1e-9)
    s2 = TissueSlice(n * 20um, n * 20um; h = 20um)
    f2 = oxygen_field(q, s2, MicroVessel[]; fixed = fixed2, tol = 1e-9)
    @t maximum(abs.(f3.P[:, :, 2] .- f2.P)) < 1e-6 && maximum(abs.(f3.P[:, :, 1] .- f3.P[:, :, 3])) < 1e-9
    @t f3.converged && count(f3.tissue) == 3 * (n * n - 3)
    none = oxygen_field_3d(p, falses(5, 5, 5); h = 20um)
    @t all(none.P .== 0.0) && none.converged
    dom = trues(8, 8, 8); dom[1, :, :] .= false
    fd = oxygen_field_3d(p, BitArray([i == 4 && j == 4 for i in 1:8, j in 1:8, k in 1:8]); h = 20um, domain = dom)
    @t all(isnan, fd.P[1, :, :]) && all(isfinite, fd.P[2:end, :, :])
    # a segment along x through the middle of a row of cells
    line = VesselNetwork([10um, 190um], [50um, 50um], [1], [2], [10um]; inlets = [1], outlets = [2])
    m = segment_cells(line, [50um, 50um], [true]; h = 20um, origin = (0.0, 0.0, 0.0), dims = (10, 5, 5))
    @t count(m) == 10 && all(m[:, 3, 3])
    @t !any(segment_cells(line, [50um, 50um], [false]; h = 20um, origin = (0.0, 0.0, 0.0), dims = (10, 5, 5)))
    @t !any(segment_cells(line, [50um, 50um], [true]; h = 20um, origin = (0.0, 0.0, 0.0), dims = (10, 5, 5), longest = 100um))
    Pe = calibrate_coarse_3d(p; h = 20um)
    @t p.P_blood < Pe < 2p.P_blood && abs(Pe - calibrate_coarse(p; H = 20um)) < 0.2      # the 2-D grid's value: the same ring of cells
    @t_throws oxygen_field_3d(p, falses(3, 3, 3); h = 0.0)
    @t_throws oxygen_field_3d(p, falses(3, 3, 3); h = 1.0, domain = trues(2, 2, 2))
end

# ---------------------------------------------------------------------------------
# Oxygen carried by the blood (src/o2transport.jl)
# ---------------------------------------------------------------------------------
section("blood-borne oxygen: the content curve, walls of their own, the march through a network, the coupled solution")
let um = 1e-6
    b = BloodO2()
    @t all(P -> isapprox(o2_pressure(b, o2_content(b, P)), P; rtol = 1e-8), [0.1, 1.0, 10.0, 26.8, 60.0, 95.0, 200.0])
    @t o2_saturation(b, b.P50) == 0.5 && o2_content(b, 0.0) == 0.0 && o2_pressure(b, -1.0) == 0.0
    @t isapprox(o2_content(b, 60.0), 0.45 * 20.7 / (1 + (26.8 / 60)^2.7) + 1.37e-3 * 60; rtol = 1e-12)
    # with one wall pressure for all, the field is oxygen_field's, bit for bit
    p = OxygenTissue()
    s = TissueSlice(240um, 200um; h = 4um)
    vs = [MicroVessel(x = 60um, y = 60um), MicroVessel(x = 180um, y = 100um), MicroVessel(x = 120um, y = 160um, open = false)]
    f1 = oxygen_field(p, s, vs; tol = 1e-6)
    f2 = oxygen_field_walls(p, s, vs, fill(p.P_blood, 3); tol = 1e-6)
    @t isequal(f1.P, f2.P) && f1.iterations == f2.iterations && isapprox(f1.supply, f2.supply; rtol = 1e-12) && f2.flux[3] == 0.0
    f3 = oxygen_field_walls(p, s, vs, [60.0, 30.0, 0.0]; tol = 1e-8)
    @t isapprox(f3.supply, f3.demand; rtol = 1e-5) && f3.flux[1] > f3.flux[2] > 0
    @t_throws oxygen_field_walls(p, s, vs, [60.0, 30.0])
    @t_throws oxygen_field_walls(p, s, vs, [60.0, -1.0, 0.0])
    # mixing at a node: two inlets join and drain through one segment
    y = VesselNetwork([0.0, 0.0, 100um, 200um], [0.0, 100um, 50um, 50um], [1, 2, 3], [3, 3, 4], [20um, 15um, 20um]; inlets = [1, 2], outlets = [4])
    fl = network_flow(y; dp = 1.0)
    Q = abs.(fl.flow)
    loss = [0.2, 0.3, 0.1] .* Q .* o2_content(b, 60.0)
    bo = blood_oxygen(y, fl.flow, fl.pressure, b, loss; P_in = 60.0)
    Cmix = (Q[1] * o2_content(b, 60.0) - loss[1] + Q[2] * o2_content(b, 60.0) - loss[2]) / (Q[1] + Q[2])
    @t isapprox(o2_content(b, bo.P_node[3]), Cmix; rtol = 1e-8) && isapprox(o2_content(b, bo.P_mid[3]), Cmix - loss[3] / 2 / Q[3]; rtol = 1e-8)
    @t isapprox(bo.entering - bo.leaving, sum(loss); rtol = 1e-12) && bo.P_mid[1] > bo.P_mid[3]
    # a loss of more than the blood brings is capped; with twice the inflow the midpoint pressure is 0
    big = [2.5, 0.0, 0.0] .* Q .* o2_content(b, 60.0)
    bc = blood_oxygen(y, fl.flow, fl.pressure, b, big; P_in = 60.0)
    @t bc.outflow[1] == 0.0 && isapprox(bc.delivered[1], bc.inflow[1]; rtol = 1e-12) && bc.P_mid[1] == 0.0
    @t_throws blood_oxygen(y, fl.flow, fl.pressure, b, loss[1:2]; P_in = 60.0)
    @t_throws blood_oxygen(y, fl.flow, fl.pressure[1:3], b, loss; P_in = 60.0)
    # a chain of five segments, each disc alone in a square of tissue, zero-order use: every disc gives
    # exactly M0 times its tissue area, so the content of the blood falls by known steps
    pz = OxygenTissue(Pm = 0.0)
    N = 5; L = 150um; side = 80um; gap = 200um
    ch = VesselNetwork([k * L for k in 0:N], zeros(N + 1), 1:N, 2:N + 1, fill(20um, N); inlets = [1], outlets = [N + 1])
    sl = TissueSlice(N * gap, gap; h = 4um)
    xs = xcenters(sl); ys = ycenters(sl)
    discs = [MicroVessel(x = (e - 0.5) * gap, y = gap / 2) for e in 1:N]
    insq(e, i, j) = abs(xs[i] - discs[e].x) <= side / 2 && abs(ys[j] - discs[e].y) <= side / 2
    dom = BitMatrix([any(e -> insq(e, i, j), 1:N) for i in 1:sl.nx, j in 1:sl.ny])
    lum = reduce(.|, [vessel_cells(sl, v) for v in discs])
    area = [count(BitMatrix([insq(e, i, j) for i in 1:sl.nx, j in 1:sl.ny]) .& .!lum) * sl.h^2 for e in 1:N]
    fc = network_flow(ch; dp = pressure_for_mean_shear(ch, 77.0) / 10)
    Qc = fc.flow[1]
    lz = pz.M0 .* area .* L
    expected = [o2_pressure(b, o2_content(b, 60.0) - (sum(lz[1:e-1]) + lz[e] / 2) / Qc) for e in 1:N]
    r = flow_oxygen(pz, b, sl, discs, ch, fc.flow, fc.pressure; P_in = 60.0, domain = dom, tol = 1e-4, field_tol = 1e-8)
    @t r.converged && maximum(abs.(r.Pwall .- expected)) < 0.01 && minimum(r.P[r.tissue]) > 0.7
    @t isapprox(r.blood.entering - r.blood.leaving, sum(r.loss); rtol = 1e-10) && isapprox(sum(r.loss), r.demand * L; rtol = 1e-5)
    # the same chain with the blood running out within a segment (the physics review's check): a flow that brings
    # 2.5 squares' worth of oxygen must give exactly 1, 1, 0.5, 0 and 0 squares' worth, and nothing leaves
    sr = 2.5 * lz[1] / o2_content(b, 60.0) / Qc
    ro = flow_oxygen(pz, b, sl, discs, ch, fc.flow .* sr, fc.pressure .* sr; P_in = 60.0, domain = dom, tol = 1e-4, field_tol = 1e-8)
    @t ro.converged && maximum(abs.(ro.loss ./ lz .- [1.0, 1.0, 0.5, 0.0, 0.0])) < 1e-3 && ro.blood.leaving < 1e-6 * ro.blood.entering
    @t isapprox(sum(ro.loss), ro.blood.entering; rtol = 1e-6) && ro.unsupplied < 1e-6 * sum(ro.loss) && maximum(ro.Pwall[4:5]) < 1e-6
    # a flow a million times faster: every wall holds the inflow pressure, and the field is oxygen_field's
    hc = honeycomb_network(3, 4; side = 150um, diameter = 20um)
    nh = nsegments(hc.net)
    mx = [(hc.net.x[hc.net.from[e]] + hc.net.x[hc.net.to[e]]) / 2 for e in 1:nh]; my = [(hc.net.y[hc.net.from[e]] + hc.net.y[hc.net.to[e]]) / 2 for e in 1:nh]
    sh = TissueSlice(ceil((maximum(mx) - minimum(mx) + 240um) / 20um) * 20um, ceil((maximum(my) - minimum(my) + 240um) / 20um) * 20um; h = 4um)
    dh = [MicroVessel(x = mx[e] - minimum(mx) + 120um, y = my[e] - minimum(my) + 120um) for e in 1:nh]
    fh = network_flow(hc.net; dp = pressure_for_mean_shear(hc.net, 77.0))
    fast = flow_oxygen(p, b, sh, dh, hc.net, fh.flow .* 1e6, fh.pressure .* 1e6; P_in = 60.0)
    ref = oxygen_field(p, sh, dh; tol = 1e-6)
    @t fast.converged && maximum(abs.(fast.Pwall .- 60.0)) < 0.01 && maximum(abs.(filter(!isnan, fast.P .- ref.P))) < 0.05
    slow = flow_oxygen(p, b, sh, dh, hc.net, fh.flow, fh.pressure; P_in = 60.0)
    @t slow.converged && slow.mismatch < 0.05 && all(slow.Pwall .< 60.0) && isapprox(slow.blood.entering - slow.blood.leaving, sum(slow.loss); rtol = 1e-10)
    shut = [MicroVessel(x = v.x, y = v.y, open = true) for v in dh]
    @t_throws flow_oxygen(p, b, sh, shut, hc.net, zeros(nh), fh.pressure; P_in = 60.0)    # perfused segments without blood
end

# ---------------------------------------------------------------------------------
section("pulsatile: Bessel functions and Womersley's impedance against references")
let r = 1e-3, rho = 1050.0, mu = 3.5e-3
    j0, j1 = bessel_j0j1(1.0)
    @t isapprox(j0, 0.7651976865579666; rtol = 1e-15) && isapprox(j1, 0.44005058574493355; rtol = 1e-15)
    j0, j1 = bessel_j0j1(5.0)
    @t isapprox(j0, -0.1775967713143383; rtol = 1e-13) && isapprox(j1, -0.3275791375914652; rtol = 1e-13)
    kv = bessel_j0j1(cis(3pi / 4))[1]                                   # ber(1) + i bei(1)
    @t isapprox(real(kv), 0.9843817812130869; rtol = 1e-15) && isapprox(imag(kv), 0.2495660400366597; rtol = 1e-14)
    # Z'/R0 summed again in 256-bit arithmetic: checks the series (alpha <= 4) and the continued fraction (above)
    function zref(alpha)
        setprecision(BigFloat, 256) do
            t = -im * big(alpha)^2 / 4
            D = one(Complex{BigFloat}); E = one(Complex{BigFloat}); dk = one(Complex{BigFloat}); ek = one(Complex{BigFloat})
            for k in 1:2000
                dk *= -t / (k * k); ek *= -t / (k * (k + 2)); D += dk; E += ek
                abs(dk) < big(10)^-60 * abs(D) && abs(ek) < big(10)^-60 * abs(E) && break
            end
            ComplexF64(D / E)
        end
    end
    R0 = 8mu / (pi * r^4)
    worst = 0.0
    for alpha in (1e-4, 0.01, 0.5, 1.0, 2.0, 3.9, 4.1, 6.0, 10.0, 20.0, 40.0, 60.0)
        om = alpha^2 * mu / (rho * r^2)
        zr = zref(alpha)
        worst = max(worst, abs(womersley_impedance(r, om; rho = rho, viscosity = mu) / R0 - zr) / abs(zr))
    end
    @t worst < 1e-12
    om = 1e-6 * mu / (rho * r^2)                                        # alpha = 1e-3
    z = womersley_impedance(r, om; rho = rho, viscosity = mu)
    @t isapprox(real(z), R0; rtol = 1e-12) && isapprox(imag(z) / om, 4rho / (3pi * r^2); rtol = 1e-6)   # Poiseuille, and its inertance
    om = 400.0^2 * mu / (rho * r^2)
    @t abs(womersley_impedance(r, om; rho = rho, viscosity = mu) * pi * r^2 / (im * om * rho) - 1) < 0.01   # inviscid at large alpha
    @t womersley_impedance(r, 0.0; rho = rho, viscosity = mu) == R0
    @t isapprox(womersley_number(r, 2pi; rho = rho, viscosity = mu), r * sqrt(2pi * rho / mu); rtol = 1e-15)
    @t_throws womersley_impedance(-r, 1.0)
    @t_throws womersley_impedance(r, -1.0)
end

section("pulsatile: Womersley's flow against a radial finite-difference solution")
let rho = 1050.0, mu = 3.5e-3, R = 1e-3
    # i omega rho u = -G + mu (u'' + u'/r), u(R) = 0, on n radial intervals (second order);
    # Z' = -G / Q, Q = 2 pi int u r dr by the trapezoid rule. Written apart from the library.
    function zfd(alpha, n)
        om = alpha^2 * mu / (rho * R^2); h = R / n; G = -1.0
        d = zeros(ComplexF64, n); dl = zeros(ComplexF64, n - 1); du = zeros(ComplexF64, n - 1)
        d[1] = -4mu / h^2 - im * om * rho; du[1] = 4mu / h^2              # the axis: u'' + u'/r -> 2 u''
        for j in 1:n - 1
            rj = j * h
            dl[j] = mu * (1 / h^2 - 1 / (2h * rj))
            d[j + 1] = -2mu / h^2 - im * om * rho
            j + 1 <= n - 1 && (du[j + 1] = mu * (1 / h^2 + 1 / (2h * rj)))
        end
        u = vcat(Tridiagonal(dl, d, du) \ fill(complex(G), n), 0.0)
        f = 2pi .* u .* ((0:n) .* h)
        -G / (h * (sum(f) - (f[1] + f[end]) / 2))
    end
    for alpha in (3.0, 12.0)
        Z = womersley_impedance(R, alpha^2 * mu / (rho * R^2); rho = rho, viscosity = mu)
        e1 = abs(zfd(alpha, 200) - Z) / abs(Z); e2 = abs(zfd(alpha, 400) - Z) / abs(Z)
        @t e2 < 1e-3 && 3.5 < e1 / e2 < 4.5                               # converges to Z' at second order
    end
end

section("pulsatile: zero frequency reproduces the steady network solver; a viscosity per segment")
let um = 1e-6
    widths(n, seed) = (st = UInt64(seed); [begin st = st * 0x5851f42d4c957f2d + 0x14057b7ef767814f; 20um * (0.7 + 0.6 * ((st >> 11) / 9007199254740992.0)) end for _ in 1:n])
    n = with_diameters(honeycomb_network(6, 8; side = 150um).net, widths(nsegments(honeycomb_network(6, 8; side = 150um).net), 4))
    ns = nsegments(n); C = 1e-13
    st = network_flow(n; dp = 2000.0, viscosity = 3.5e-3)
    h0 = harmonic_flow(n, 0.0; compliance = C, viscosity = 3.5e-3, inlet_pressure = 2000.0)
    @t maximum(abs.(real.(h0.pressure) .- st.pressure)) / 2000 < 1e-12 && maximum(abs.(imag.(h0.pressure))) == 0
    @t maximum(abs.(h0.flow_in .- st.flow)) / maximum(abs.(st.flow)) < 1e-10 && h0.flow_in == h0.flow_out
    @t isapprox(real(sum(h0.inflow)), st.total; rtol = 1e-10) && isapprox(h0.power_in, 2000 * st.total; rtol = 1e-10) && h0.imbalance < 1e-10
    mu = 3.5e-3 .* (0.5 .+ (1:ns) ./ ns)                                   # a viscosity per segment, and closed segments
    open = trues(ns); open[3:7] .= false
    st2 = network_flow(n; dp = 2000.0, viscosity = mu, open = open)
    h2 = harmonic_flow(n, 0.0; compliance = C, viscosity = mu, open = open, inlet_pressure = 2000.0)
    @t isequal(isnan.(st2.pressure), isnan.(real.(h2.pressure))) && maximum(abs.(h2.flow_in .- st2.flow)) / maximum(abs.(st2.flow)) < 1e-10
    cg = network_flow_cg(n; dp = 2000.0, viscosity = mu, open = open)
    @t maximum(abs.(cg.flow .- st2.flow)) / maximum(abs.(st2.flow)) < 1e-9
    @t network_flow(n; viscosity = fill(2e-3, ns)).flow == network_flow(n; viscosity = 2e-3).flow
    line = VesselNetwork([0.0, 100um, 200um], [0.0, 0.0, 0.0], [1, 2], [2, 3], [10um, 10um]; inlets = [1], outlets = [3])
    @t isapprox(network_flow(line; dp = 3.0, viscosity = [1.0, 2.0]).pressure[2], 2.0; rtol = 1e-12)   # splits by resistance
    @t_throws network_flow(line; viscosity = [1.0])
    @t_throws network_flow(line; viscosity = [1.0, -1.0])
    @t_throws network_flow_cg(line; viscosity = [1.0, 0.0])
end

section("pulsatile: a tube, the same tube in pieces, and a bifurcation against exact input impedances")
let rho = 1050.0, mu = 3.5e-3
    function line(d, om, C)                                            # characteristic impedance and propagation constant
        Zs = womersley_impedance(d / 2, om; rho = rho, viscosity = mu); g = sqrt(Zs * im * om * C)
        (Zs / g, g)
    end
    zin(Zc, g, L, ZT) = Zc * (ZT + Zc * tanh(g * L)) / (Zc + ZT * tanh(g * L))
    tube(d, L, n) = VesselNetwork(collect(range(0.0, L; length = n + 1)), zeros(n + 1), 1:n, 2:n + 1, fill(d, n); inlets = [1], outlets = [n + 1])
    d = 0.02; C = compliance_from_wave_speed(d, 6.0; rho = rho)
    worst = 0.0; worst_pieces = 0.0; worst_match = 0.0; worst_held = 0.0
    for f in (1.2, 12.0), L in (0.05, 0.4)
        om = 2pi * f; Zc, g = line(d, om, C)
        for ZT in (Zc, 3Zc, 1e8 + 1e7im)
            h = harmonic_flow(tube(d, L, 1), om; compliance = C, viscosity = mu, rho = rho, inflow = 1.0, outlet_impedance = ZT)
            worst = max(worst, abs(h.pressure[1] / zin(Zc, g, L, ZT) - 1))
            h7 = harmonic_flow(tube(d, L, 7), om; compliance = C, viscosity = mu, rho = rho, inflow = 1.0, outlet_impedance = ZT)
            worst_pieces = max(worst_pieces, abs(h7.pressure[1] / h.pressure[1] - 1), abs(h7.pressure[end] / h.pressure[end] - 1))
            ZT === Zc && (worst_match = max(worst_match, abs(h.pressure[2] / h.pressure[1] / exp(-g * L) - 1)))
        end
        hh = harmonic_flow(tube(d, L, 1), om; compliance = C, viscosity = mu, rho = rho, inflow = 1.0)      # end held: Zc tanh(gamma L)
        worst_held = max(worst_held, abs(hh.pressure[1] / (Zc * tanh(g * L)) - 1))
    end
    @t worst < 1e-10
    @t worst_pieces < 1e-10                                              # seven pieces are the same line
    @t worst_match < 1e-10 && worst_held < 1e-10                         # no reflection from a matched end
    dc = 10e-6; Lc = 200e-6; Cc = 2e-16; om = 2pi * 1.2                  # a capillary: the short-line series
    Zc, g = line(dc, om, Cc)
    @t abs(g^2 * Lc^2) < 1e-2 &&                                         # so the series branch is the one tested
       isapprox(harmonic_flow(tube(dc, Lc, 1), om; compliance = Cc, viscosity = mu, rho = rho, inflow = 1e-12, outlet_impedance = 5e14).pressure[1],
                1e-12 * zin(Zc, g, Lc, 5e14 + 0im); rtol = 1e-10)
    dp, d1, d2 = 0.01, 0.007, 0.006; L0, L1, L2 = 0.1, 0.15, 0.08; om = 2pi * 3.6
    C0, C1, C2 = (compliance_from_wave_speed(x, 7.0; rho = rho) for x in (dp, d1, d2))
    (Z0, g0), (Z1, g1), (Z2, g2) = line(dp, om, C0), line(d1, om, C1), line(d2, om, C2)
    T1 = 2e8 - 3e7im; T2 = 5e8 + 1e7im
    zi1 = zin(Z1, g1, L1, T1); zi2 = zin(Z2, g2, L2, T2)
    bif = VesselNetwork([0.0, L0, L0 + L1, L0 + L2], [0.0, 0.0, 0.01, -0.01], [1, 2, 2], [2, 3, 4], [dp, d1, d2];
                        len = [L0, L1, L2], inlets = [1], outlets = [3, 4])
    h = harmonic_flow(bif, om; compliance = [C0, C1, C2], viscosity = mu, rho = rho, inflow = 1.0, outlet_impedance = [T1, T2])
    @t isapprox(h.pressure[1], zin(Z0, g0, L0, 1 / (1 / zi1 + 1 / zi2)); rtol = 1e-10)
    @t isapprox(h.flow_in[2] / h.flow_in[3], zi2 / zi1; rtol = 1e-10)    # the junction splits flow inversely to the daughters' input impedances
end

section("pulsatile: power balance, passivity, the short-segment series, bad arguments")
let um = 1e-6
    hc = honeycomb_network(5, 6; side = 150um).net
    C = compliance_from_wave_speed(20um, 0.5); nin = length(hc.inlets); nout = length(hc.outlets)
    for om in (2pi * 1.2, 2pi * 30.0)
        h = harmonic_flow(hc, om; compliance = C, wall_time = 0.01, inflow = fill(1e-12 + 0.3e-12im, nin), outlet_impedance = fill(1e12 - 2e11im, nout))
        @t isapprox(h.power_in, sum(h.power) + h.power_out; rtol = 1e-9) && minimum(h.power) > -1e-12 * maximum(h.power) &&
           h.power_out > 0 && h.imbalance < 1e-10
        @t isapprox(h.power_out, sum(abs2.(h.outflow)) * real(1e12 - 2e11im) / 2; rtol = 1e-12)   # time average of a harmonic: |Q|^2 Re(Z) / 2
    end
    worst = 0.0
    for th in range(0, 2pi; length = 13)                                  # the series meets the closed form at its edge
        s = 0.0099 * cis(th); x = sqrt(s); e2 = exp(-2x)
        cs, ds = HemoOS._line_factors(s)
        worst = max(worst, abs(cs - x * (1 + e2) / (1 - e2)), abs(ds - 2x * exp(-x) / (1 - e2)))
    end
    @t worst < 1e-13
    a, b = line_admittance(2.0 + 0im, 0.0, 3.0)
    @t a == b == 1 / 6
    @t isapprox(wall_compliance(0.02, 4e5, 0.002), 2pi * 0.01^3 * 0.75 / (4e5 * 0.002); rtol = 1e-15)
    @t_throws harmonic_flow(hc, 1.0; compliance = C)
    @t_throws harmonic_flow(hc, 1.0; compliance = C, inflow = 1.0, inlet_pressure = 1.0)
    @t_throws harmonic_flow(hc, -1.0; compliance = C, inflow = 1.0)
    @t_throws harmonic_flow(hc, 1.0; compliance = -C, inflow = 1.0)
    @t_throws harmonic_flow(hc, 1.0; compliance = C, inflow = 1.0, outlet_impedance = 0.0)
    @t_throws harmonic_flow(hc, 1.0; compliance = fill(C, 3), inflow = 1.0)
    @t_throws compliance_from_wave_speed(0.01, 0.0)
    @t_throws wall_compliance(0.01, 1e5, 1e-3; nu = 1.0)
end

# ---------------------------------------------------------------------------------
# Regression: do the published numbers still stand? test/regress.jl holds the comparison and the
# runner, test/published.jl the numbers and where each one is printed, test/regress_table.jl what
# to run. The sections below are the part of that check that takes seconds. The scripts
# themselves are run again by  julia --project=. test/regress.jl run quick  (minutes) and
# julia --project=. test/regress.jl run record  (hours).
const UNIT_TESTS = PASSED[] + FAILED[]            # everything above
include(joinpath(@__DIR__, "regress.jl"))

section("regression: reading the numbers in a line of text")
let toks = s -> [m.match for m in eachmatch(Regress.NUMBER, s)]
    @t toks("paired 10.4 points [9.8, 11.0]; higher in 551 of 600") == ["10.4", "9.8", "11.0", "551", "600"]
    @t toks("CI 9.8-11.0 and 2-D and 8-by-14") == ["9.8", "11.0", "2", "8", "14"]            # a dash after a digit or in a word is text
    @t toks("bias -2.46 against (-1.2, 0.6) x=-3 p < 1e-12 and 9.705e-13") == ["-2.46", "-1.2", "0.6", "-3", "1e-12", "9.705e-13"]
    @t toks("1,001,275 segments, 167 more") == ["1,001,275", "167"]                         # thousands commas
    @t toks("a list 1, 2, 3 and 12,34") == ["1", "2", "3", "12", "34"]                      # a comma is part of a number only before three digits
    @t toks("no numbers here") == String[]
    @t Regress.number_value("1,001,275") == 1001275.0
    @t Regress.number_value("-2.46") == -2.46 && Regress.number_value("9.705e-13") == 9.705e-13
    @t Regress.last_place("12.3") == 0.1 && Regress.last_place("600") == 1.0 && Regress.last_place("1,001,275") == 1.0
    @t isapprox(Regress.last_place("9.7e-13"), 1e-14; rtol = 1e-12) && Regress.last_place("-0.05") == 0.01
    @t Regress.skeleton("x = 12.3 after 5 rounds") == ("x = # after # rounds", ["12.3", "5"])
end

section("regression: a number in a file against the number as published")
@t Regress.rounds_to("3.7", "4") && Regress.rounds_to("39.7", "40") && Regress.rounds_to("99.363871", "99.4")
@t Regress.rounds_to("14.6", "15") && Regress.rounds_to("-2.46", "-2.5") && Regress.rounds_to("1001275", "1,001,275")
@t Regress.rounds_to("6.55", "6.5") && Regress.rounds_to("6.55", "6.6")                  # a half counts either way
@t !Regress.rounds_to("3.4", "4") && !Regress.rounds_to("22.7", "22.6") && !Regress.rounds_to("22.66", "22.6")
@t !Regress.rounds_to("12.3", "-12.3") && !Regress.rounds_to("about", "4")
@t Regress.states_number("lost 22.6 +/- 9.1% of scored segments", "22.6") && Regress.states_number("(n = 4)", "4")
@t !Regress.states_number("lost 44.4%", "4") && !Regress.states_number("lost 4.5%", "4") && !Regress.states_number("1,004 cases", "4")
@t Regress.states_number("to 99.4%.", "99.4") && Regress.states_number("1,001,275 segments", "1,001,275")
let lines = ["Part A", "  mean 22.6 (SD 9.1)", "Part B", "  mean 44.4 (SD 20.7)"]
    e = (anchor = r"^\s+mean ([\d.]+) ", context = "Part B")
    @t Regress.find_published(lines, e) == (4, "44.4")                                   # the first match after the context line
    @t Regress.find_published(lines, (anchor = r"^\s+mean ([\d.]+) ", context = "")) isa String        # two lines match: refused
    @t Regress.find_published(lines, (anchor = r"SD ([\d.]+)\)", context = "Part A")) == (2, "9.1")
    @t Regress.find_published(lines, (anchor = r"median ([\d.]+)", context = "")) isa String           # no line matches
    @t Regress.find_published(lines, (anchor = r"mean ([\d.]+)", context = "Part C")) isa String       # no such context line
    @t Regress.find_published(lines, (anchor = r"mean [\d.]+", context = "Part B")) isa String         # nothing captured
    @t Regress.find_published(lines, (anchor = r"(mean) [\d.]+", context = "Part B")) == (4, "mean")    # a word is captured: the row decides whether that is allowed
end
# a number the record states as a word ("half", "seven"): the saved output must still state the same word
let dir = mktempdir()
    write(joinpath(dir, "record.md"), "lost half of them, seven times over\n")
    write(joinpath(dir, "out.txt"), "a segment closes below half its threshold\nseven of the means are reproduced\nand 12.3% were lost\n")
    old = (Regress.NUMBERS[], Regress.EXPECTED[])
    Regress.EXPECTED[] = dir
    row(published, anchor; range = nothing) =
        Any[Regress.pub("word", published, "", "a number the record states as a word"; record = joinpath(dir, "record.md"),
                        says = "lost half of them, seven times over", file = "out.txt", anchor = anchor, range = range)]
    verdict() = (r = Regress.check_published(); (r[1][2], r[1][3]))
    Regress.NUMBERS[] = row("half", r"closes below (\S+) its threshold")
    ok, msg = verdict(); @t ok && occursin("still says \"half\"", msg)                  # the word is there
    Regress.NUMBERS[] = row("seven", r"^(\S+) of the means are reproduced")
    @t verdict()[1]
    Regress.NUMBERS[] = row("half", r"^(\S+) of the means are reproduced")
    ok, msg = verdict(); @t !ok && occursin("says \"seven\" where the record says \"half\"", msg)   # another word: not the same claim
    Regress.NUMBERS[] = row("half", r"closes below (\S+) its threshold"; range = (40.0, 60.0))
    ok, msg = verdict(); @t !ok && occursin("which is not a number, and the row gives a range", msg)
    Regress.NUMBERS[] = row("12.3", r"closes below (\S+) its threshold")
    ok, msg = verdict(); @t !ok && occursin("captured \"half\", not the published number 12.3", msg)
    Regress.NUMBERS[] = row("half", r"and ([\d.]+)% were lost"; range = (12.0, 13.0))     # a word with a number behind it
    @t verdict()[1]
    Regress.NUMBERS[] = row("half", r"and ([\d.]+)% were lost")                          # the same row without the range
    ok, msg = verdict()                                                                   # the number would be held against nothing: say so
    @t !ok && occursin("give a `range`", msg) && occursin("prints 12.3", msg)
    Regress.NUMBERS[], Regress.EXPECTED[] = old
    rm(dir; recursive = true, force = true)
end

# a run time differs on every machine, so it is held against the record and the saved copy but left out of
# the fresh check -- and left out means not compared, not passed. What the model computed on the same line stays.
let dir = mktempdir()
    write(joinpath(dir, "record.md"), "the cascade reached 442.4 s and closed 22.6% of segments\n")
    write(joinpath(dir, "out.txt"), "cascade 442.39 s: segments lost 22.6%\n")
    old = (Regress.NUMBERS[], Regress.EXPECTED[], Regress.TABLE[])
    Regress.EXPECTED[] = dir
    Regress.TABLE[] = Any[Regress.entry("out"; tier = :record, script = "out.jl", minutes = 0.01,
                                        masks = [r"(?<=cascade )[\d.]+(?= s:)"])]
    one = (id, published, anchor) ->
        Regress.pub(id, published, "s", "a number on a line that also holds a run time"; record = joinpath(dir, "record.md"),
                    says = "the cascade reached 442.4 s and closed 22.6% of segments", file = "out.txt", anchor = anchor)
    Regress.NUMBERS[] = Any[one("time", "442.4", r"^cascade ([\d.]+) s"), one("lost", "22.6", r"segments lost ([\d.]+)%")]
    @t all(r -> r[2] && r[4], Regress.check_published())                     # against the record and the saved copy, both stand
    fresh = Regress.check_published(; locate = f -> joinpath(dir, f), records = false)
    @t length(fresh) == 2
    @t fresh[1][2] && !fresh[1][4] && occursin("run time", fresh[1][3])      # the run time: left out, and not counted among those that stand
    @t fresh[2][2] && fresh[2][4] && occursin("prints 22.6", fresh[2][3])    # the share printed on the same line is still compared
    Regress.NUMBERS[], Regress.EXPECTED[], Regress.TABLE[] = old
    rm(dir; recursive = true, force = true)
end

section("regression: comparing an output with its saved copy")
let a = "x = 12.3 after 5 rounds\n  (192 cases in 990 s)\nbias -2.46 points\n", mask = [r"(?<=cases in )\d+(?= s\))"]
    c = Regress.compare_text(a, a)
    @t c.verdict == :same && c.identical && c.lines == 3
    c = Regress.compare_text(replace(a, "\n" => "\r\n"), a)                               # Windows line endings
    @t c.verdict == :same && c.identical
    b = replace(a, "990 s" => "1203 s")
    c = Regress.compare_text(b, a)                                                        # a run time, not masked: a number that moved
    @t c.verdict == :moved && length(c.moved) == 1 && c.moved[1].old == "990" && c.moved[1].new == "1203"
    c = Regress.compare_text(b, a; masks = mask)
    @t c.verdict == :same && !c.identical && c.machine_lines == 1
    c = Regress.compare_text(replace(b, "192 cases" => "193 cases"), a; masks = mask)     # the mask hides the seconds, not the count beside them
    @t c.verdict == :moved && length(c.moved) == 1 && c.moved[1].old == "192"
    c = Regress.compare_text(b, a; skip = [r"cases in"])                                  # a whole line left out
    @t c.verdict == :same && c.machine_lines == 1
    c = Regress.compare_text(replace(a, "12.3" => "12.4"), a)
    @t c.verdict == :moved && c.moved[1].line == 1 && isapprox(c.moved[1].steps, 1; rtol = 1e-9) && isapprox(c.moved[1].rel, 0.1 / 12.4; rtol = 1e-9)
    c = Regress.compare_text(replace(a, "-2.46" => "2.46"), a)                            # a lost sign
    @t c.verdict == :moved && c.moved[1].rel == 2.0
    @t Regress.compare_text(replace(a, "rounds" => "sweeps"), a).verdict == :broken       # a changed word
    @t Regress.compare_text(a * "one more line\n", a).verdict == :broken                  # an added line
    @t Regress.compare_text("x = 12.3 after 5 rounds\n", a).verdict == :broken            # lines missing
    @t Regress.compare_text(replace(a, "12.3 after" => "12.3 and 7 after"), a).verdict == :broken      # an added number
    @t Regress.compare_text(replace(a, "x = 12.3" => "x = NaN"), a).verdict == :broken    # a number that is no longer one
    @t Regress.compare_text(a * "FAIL  a check\n", a * "PASS  a check\n").verdict == :broken                  # a check that now fails
    c = Regress.compare_text(replace(a, "12.3" => "12.30"), a)                            # the same value printed differently: flagged, not hidden
    @t c.verdict == :moved && isempty(c.moved) && c.format_lines == 1
    @t Regress.compare_text("", a).verdict == :broken && Regress.compare_text("", "").verdict == :same
    @t occursin("1 number on 1 line moved", Regress.describe(Regress.compare_text(replace(a, "12.3" => "12.4"), a)))
end

section("regression: the run times left out of a comparison")
# Five saved outputs print how long their own computation took. The patterns in test/regress_table.jl
# hide those numbers and nothing else: the counts below were worked out by hand from the saved outputs
# at stage 0, and whatever the model computed on the same line as a run time is still compared.
let saved = name -> read(joinpath(Regress.ROOT, "expected", name * ".txt"), String)
    hid = name -> (e = Regress.entry_named(name); h = Regress.hidden(saved(name), e.masks, e.skip); (length(h), sum(x -> length(x[2]), h)))
    pick = (name, pat) -> only(filter(l -> occursin(pat, l), Regress.text_lines(saved(name))))
    hidden_on = (name, line) -> (e = Regress.entry_named(name); Regress.hidden_numbers(line, e.masks, e.skip))
    once = (text, change) -> (@assert count(first(change), text) == 1 "not exactly once: $(first(change))"; replace(text, change))
    @t hid("aps_scale") == (22, 109)                 # 15 rows of 6 run times, 3 cost slopes, 2 extrapolations, 2 sums of 4, 6 times per map
    @t hid("aps_summary") == (13, 55)                # 7 lines of 7 run times, 6 times per map
    @t hid("aps_flowo2") == (2, 2) && hid("aps_flowo2_budget") == (3, 3)
    @t hid("aps_slab3d") == (97, 97)                 # 96 cases and their total
    # which numbers, not only how many: taken from the saved outputs themselves, not retyped, so the
    # test cannot drift from the file. The widest row of the scale table holds six run times among
    # eleven results, and the summary's timing line of the same network seven times among two counts.
    @t hidden_on("aps_scale", pick("aps_scale", r"^ {4}110\^3")) ==
       ["0.55", "6.71", "442.39", "101.16", "15.75", "0.55"]        # not 110, 1001275, 1, the 1141 iterations, the rounds, or any share
    @t hidden_on("aps_scale", pick("aps_scale", r"^ {4}12\^3 +1332 +1 ")) ==
       ["0.0", "0.0", "2.16", "0.01", "0.01", "0.12"]               # the smallest network: its own times, not its 200 iterations or 9 rounds
    @t hidden_on("aps_summary", pick("aps_summary", r"flow solve 6\.71")) ==
       ["6.71", "442.4", "101.2", "15.75", "0.55", "449.6", "108.4"]  # not the 1141 iterations or the 130 rounds
    @t hidden_on("aps_slab3d", pick("aps_slab3d", r"cases in")) == ["4274"] &&
       hidden_on("aps_slab3d", pick("aps_slab3d", r"^  default, draw 1, fixed flow")) == ["64"]   # the sweeps stay, the seconds go
    timed = ("aps_scale.jl", "aps_summary.jl", "aps_flowo2.jl", "aps_flowo2_budget.jl", "aps_slab3d.jl", "time_rule.jl")
    @t all(e -> (isempty(e.masks) && isempty(e.skip)) == !(e.script in timed || e.name == "check_sbml" || e.script == "validate_step2.jl"), Regress.ENTRIES)   # no other output has anything left out ...
    let e = Regress.entry_named("validate_step2_d")                                                   # ... but for the run time of each grid in one part of the validation battery
        @t Regress.mask_line("D grid dx=5.0 um dy=2.0 um: switch shear 27.98 s^-1  (63.0 s)", e.masks, e.skip) == "D grid dx=5.0 um dy=2.0 um: switch shear 27.98 s^-1  ({machine} s)"
        @t Regress.mask_line("  40.0 s^-1 from clean plasma: 0.21 nM  (steady at 412.0 s)", e.masks, e.skip) == "  40.0 s^-1 from clean plasma: 0.21 nM  (steady at 412.0 s)"   # a time the model computed stays
    end
    let e = Regress.entry_named("check_sbml"), line = "HemoOS: comparison of src/hockin_mann.jl against C:\\Users\\some one\\HemoOS\\scripts\\..\\refs\\BIOMD0000000335_url.xml"
        @t Regress.mask_line(line, e.masks, e.skip) == "HemoOS: comparison of src/hockin_mann.jl against {machine}BIOMD0000000335_url.xml"    # ... and for one path
        @t Regress.mask_line("species in file: 34, reactions: 43", e.masks, e.skip) == "species in file: 34, reactions: 43"
    end
    @t all(e -> all(x -> x.script != e.script || (x.masks == e.masks && x.skip == e.skip), Regress.ENTRIES), Regress.ENTRIES)   # one script, one set of patterns
    e = Regress.entry_named("aps_scale"); a = saved("aps_scale")
    cmp = b -> Regress.compare_text(b, a; masks = e.masks, skip = e.skip)
    b = a
    for change in ("2.16 (9) " => "13.07 (9)", "0.55 (693)" => "0.6 (693) ", "449.6 s (6.71 + 442.4 + 0.55)" => "512.0 s (7.5 + 503.9 + 0.6)",
                   "(9.6 s per map)" => "(11.25 s per map)", "N^1.34" => "N^1.29", "~ 363.1 min" => "~ 401.7 min")
        b = once(b, change)
    end
    c = cmp(b)                                       # every kind of run time changed, columns padded again: the same
    @t c.verdict == :same && !c.identical && c.machine_lines == 6
    @t Regress.compare_text(b, a).verdict != :same   # and without the patterns it is not
    c = cmp(once(a, "2.16 (9) " => "2.16 (10)"))     # the number of rounds beside a run time
    @t c.verdict == :moved && length(c.moved) == 1 && c.moved[1].old == "9" && c.moved[1].new == "10" && c.moved[1].line == 7
    c = cmp(once(a, "0.55 (693)" => "0.55 (694)"))   # the iterations of the flow solver
    @t c.verdict == :moved && length(c.moved) == 1 && c.moved[1].old == "693"
    c = cmp(once(a, "99.4 / 30.7 / 12.2 " => "99.35 / 30.7 / 12.2"))        # a share on the row of the largest network, printed wider
    @t c.verdict == :moved && length(c.moved) == 1 && c.moved[1].old == "99.4" && c.moved[1].new == "99.35"
    c = cmp(once(a, "(rounds ~ N^0.49)" => "(rounds ~ N^0.52)"))             # how the rounds grow is a result, not a run time
    @t c.verdict == :moved && length(c.moved) == 1 && c.moved[1].old == "0.49"
    c = cmp(once(a, "1.4861095984861532e-9" => "1.4861095984861534e-9"))     # the last digit of the largest imbalance
    @t c.verdict == :moved && length(c.moved) == 1
    c = cmp(once(a, "January 0.0% (9.6 s per map)" => "January 0.1% (9.6 s per map)"))
    @t c.verdict == :moved && length(c.moved) == 1 && c.moved[1].new == "0.1"
    e = Regress.entry_named("aps_summary"); a = saved("aps_summary")
    cmp = b -> Regress.compare_text(b, a; masks = e.masks, skip = e.skip)
    b = once(once(a, "flow solve 6.71 (1141 iterations), cascade at fixed pressure 442.4 (130 rounds), at fixed flow 101.2, January count 15.75, one anoxic map 0.55" =>
                     "flow solve 7.9 (1141 iterations), cascade at fixed pressure 501.25 (130 rounds), at fixed flow 99.0, January count 17.1, one anoxic map 0.6"),
             "fixed pressure 449.6 s, fixed flow 108.4 s" => "fixed pressure 509.7 s, fixed flow 107.5 s")
    @t cmp(b).verdict == :same && cmp(b).machine_lines == 1
    c = cmp(once(a, "cascade at fixed pressure 442.4 (130 rounds)" => "cascade at fixed pressure 442.4 (131 rounds)"))
    @t c.verdict == :moved && length(c.moved) == 1 && c.moved[1].old == "130"
    c = cmp(once(a, "after the cascade at fixed pressure 36.1 (42.4), after the cascade at fixed flow 9.5 (20.4), January 0.0 (10.0); 127.1 s per map" =>
                    "after the cascade at fixed pressure 36.2 (42.4), after the cascade at fixed flow 9.5 (20.4), January 0.0 (10.0); 140.0 s per map"))
    @t c.verdict == :moved && length(c.moved) == 1 && c.moved[1].old == "36.1"
    e = Regress.entry_named("aps_slab3d"); a = saved("aps_slab3d")
    cmp = b -> Regress.compare_text(b, a; masks = e.masks, skip = e.skip)
    @t cmp(once(once(a, "(536 sweeps, 64 s)" => "(536 sweeps, 81 s)"), "(96 cases in 4274 s)" => "(96 cases in 5120 s)")).verdict == :same
    c = cmp(once(a, "(536 sweeps, 64 s)" => "(537 sweeps, 64 s)"))           # the sweeps of the oxygen solver beside a run time
    @t c.verdict == :moved && length(c.moved) == 1 && c.moved[1].old == "536"
    c = cmp(once(a, "(96 cases in 4274 s)" => "(95 cases in 4274 s)"))
    @t c.verdict == :moved && length(c.moved) == 1 && c.moved[1].old == "96"
    e = Regress.entry_named("aps_flowo2_budget"); a = saved("aps_flowo2_budget")
    c = Regress.compare_text(once(a, "(192 cases in 383 s; flows raised 9.3 to 14.4 times)" => "(192 cases in 520 s; flows raised 9.3 to 14.5 times)"), a; masks = e.masks)
    @t c.verdict == :moved && length(c.moved) == 1 && c.moved[1].old == "14.4"
    c = Regress.compare_text("a    9.8   yes\n", "a    10.1  yes\n")          # a padded column: the blanks follow the digits
    @t c.verdict == :moved && length(c.moved) == 1 && c.moved[1].old == "10.1"
    c = Regress.compare_text("a  9.8\n", "a 9.8\n")                           # only the blanks differ: flagged, not hidden
    @t c.verdict == :moved && isempty(c.moved) && c.format_lines == 1
end

# `compare` is the command for comparing two files by hand. It leaves out what the rest of the suite
# leaves out, so a copy that differs only in how long the run took reads as the same output.
let dir = mktempdir(), say = f -> (r = nothing; text = mktemp() do path, io
                                      redirect_stdout(() -> (r = try f() catch err; err end), io); flush(io); read(path, String)
                                  end; (r, text))
    a = read(joinpath(Regress.ROOT, "expected", "aps_slab3d.txt"), String)
    write(joinpath(dir, "aps_slab3d.txt"), a)
    write(joinpath(dir, "fresh.txt"), replace(a, "(96 cases in 4274 s)" => "(96 cases in 4999 s)"))
    code, text = say(() -> Regress.main(["compare", joinpath(dir, "fresh.txt"), joinpath(dir, "aps_slab3d.txt")]))
    @t code == 0 && occursin("same", text) && occursin("aps_slab3d", text)       # only the run time differs
    write(joinpath(dir, "moved.txt"), replace(a, "segments lost 27.8%" => "segments lost 28.4%"))
    code, text = say(() -> Regress.main(["compare", joinpath(dir, "moved.txt"), joinpath(dir, "aps_slab3d.txt")]))
    @t code == 1 && occursin("MOVED", text)                                      # a result does not
    cp(joinpath(dir, "aps_slab3d.txt"), joinpath(dir, "nameless.txt"))
    code, text = say(() -> Regress.main(["compare", joinpath(dir, "fresh.txt"), joinpath(dir, "nameless.txt")]))
    @t code == 1 && occursin("no row of the table", text)                        # under another name: nothing is left out, and it shows
    rm(dir; recursive = true, force = true)
end

section("regression: the bracket a saved threshold came from")
let (lo, hi) = Regress.bisection_bracket(62.97946121786677; lo = 2.0, hi = 2000.0, tol = 0.002)
    @t sqrt(lo * hi) == 62.97946121786677                    # the saved threshold is the bracket's geometric mean, to the last digit
    @t hi / lo <= 1.002 && hi / lo > 1.001
    @t_throws Regress.bisection_bracket(1.0; lo = 2.0, hi = 2000.0, tol = 0.002)
end

section("regression: the table of what is run")
let E = Regress.ENTRIES, at = Dict(e.name => i for (i, e) in enumerate(Regress.ENTRIES))
    named = Regress.entry_named
    tier_of(e, n) = Regress.producer(e, n).tier
    @t allunique(e.name for e in E)
    @t allunique(Regress.reference_path(e) for e in E)                                         # no two rows are judged by one saved copy
    @t all(e -> isfile(joinpath(Regress.SCRIPTS[], e.script)), E)
    @t all(e -> all(f -> isfile(joinpath(Regress.ROOT, f)), e.inputs), E)
    @t all(e -> all(n -> Regress.producer(e, n) !== nothing, e.needs), E)                      # every need has a row that makes it
    @t all(e -> all(n -> at[Regress.producer(e, n).name] < at[e.name], e.needs), E)            # running order: nothing needs a row below it
    @t all(e -> e.tier != :record || all(n -> tier_of(e, n) == :record, e.needs), E)           # the record is made from the record alone
    @t all(e -> e.tier != :quick || all(n -> tier_of(e, n) == :quick, e.needs), E)             # the fast alarm never waits for a slow run
    @t all(e -> e.tier != :pin || all(n -> tier_of(e, n) in (:pin, :quick), e.needs), E)       # nor does a pinned output wait for the record
    @t all(e -> isfile(Regress.reference_path(e)), E)                                          # every row has its saved copy
    # the saved copies are compared byte for byte, so git must not translate their line endings elsewhere
    @t occursin(r"^expected/\*\* -text$"m, read(joinpath(Regress.ROOT, ".gitattributes"), String))
    # every saved output of the record has its row, and there are 23 of them
    @t sort([Regress.output_name(e) for e in E if e.tier == :record]) == sort(filter(endswith(".txt"), readdir(joinpath(Regress.ROOT, "expected"))))
    @t count(e -> e.tier == :record, E) == 23
    @t sum(e.minutes for e in E if e.tier == :quick) <= 20                                     # the fast alarm stays fast (minutes, one after another)
    @t Regress.need_from("a.csv" => "b.csv") == "a.csv" && Regress.need_as("a.csv" => "b.csv") == "b.csv"
    @t Regress.need_from("a.csv") == "a.csv" && Regress.need_as("a.csv") == "a.csv"
    @t Regress.producer(named("aps_cascade"), "step7_rule.csv").name == "step7"                # the rule: each tier from its own run of step 7 ...
    @t Regress.producer(named("aps_cascade_quick"), "step7_rule.csv").name == "step7_quick"
    @t Regress.producer(named("aps_slab3d_quick"), "step7_rule.csv").name == "step7_quick"     # ... and a pinned row from the quick one
    @t Regress.producer(named("aps_slab3d_quick"), "aps_necrosis_quick.csv" => "aps_necrosis.csv").name == "aps_necrosis_quick"
    @t_throws Regress.producer(named("step7"), "no_such_file.csv")
    # what a run consists of, in words; it is kept with the run
    @t Regress.recipe(named("step7")) == "scripts/step7.jl (threads); judged by step7.txt"
    @t Regress.recipe(named("strip_vs_disc")) == "scripts/strip_vs_disc.jl; judged by what it prints"
    @t Regress.recipe(named("aps_slab3d_quick")) == "scripts/aps_slab3d.jl quick (threads); needs step7_rule.csv, aps_necrosis_quick.csv as aps_necrosis.csv; judged by aps_slab3d_quick.txt"
    @t allunique(Regress.recipe(e) for e in E)
    # choosing what to run
    names(es) = [e.name for e in es]
    @t length(Regress.select(["quick"])) == 10 && all(e -> e.tier == :quick, Regress.select(["quick"]))
    @t names(Regress.select(["aps_summary", "step7", "step7"])) == ["step7", "aps_summary"]     # in the table's order, each once
    @t length(Regress.select(["all"])) == length(E) == length(Regress.select(["quick", "record", "pin"]))
    @t_throws Regress.select(["no_such_entry"])
    @t all(e -> e.tier == :record, Regress.select(["cmbe"])) && !isempty(Regress.select(["cmbe"]))
end

section("regression: the plan of what must run before what")
let old = Regress.WORK[]
    Regress.WORK[] = mktempdir()
    names(es) = [e.name for e in es]
    e7 = Regress.entry_named("step7"); ec = Regress.entry_named("aps_cascade"); es = Regress.entry_named("aps_summary")
    pretend(e) = (mkpath(dirname(Regress.fresh_path(e))); write(Regress.fresh_path(e), "x\n");
                  foreach(f -> write(joinpath(Regress.box(e), "results", f), "x\n"), e.makes); sleep(0.05);
                  write(Regress.done_path(e), "seconds=0.0 threads=1\nrecipe=", Regress.recipe(e), "\n"); sleep(0.05))
    @t names(Regress.plan([ec])) == ["step7", "aps_cascade"]                 # nothing has been run: what it needs comes first
    @t !Regress.up_to_date(e7)
    pretend(e7)
    @t Regress.up_to_date(e7)
    @t names(Regress.plan([ec])) == ["aps_cascade"]                          # step7 is there and newer than the code
    @t names(Regress.plan([e7])) == ["step7"]                                # what is asked for is run again all the same
    write(Regress.done_path(e7), "seconds=0.0 threads=1\n")                  # a run that does not say what it ran
    @t !Regress.up_to_date(e7) && Regress.ran_as(e7) === nothing
    write(Regress.done_path(e7), "seconds=0.0 threads=1\nrecipe=scripts/step7.jl quick (threads); judged by step7.txt\n")
    @t !Regress.up_to_date(e7)                                               # run as another row of the table said: not this row's run
    @t names(Regress.plan([ec])) == ["step7", "aps_cascade"]
    pretend(e7)
    pretend(ec)
    @t Regress.up_to_date(ec)
    rm(joinpath(Regress.box(e7), "results", "step7_rule.csv"))               # what it needs is gone from where it was made
    @t !Regress.up_to_date(ec)
    pretend(e7); pretend(ec)
    @t Regress.up_to_date(ec)
    pretend(e7)                                                              # step7 run again: what was made from the old one is out of date
    @t !Regress.up_to_date(ec)
    @t names(Regress.plan([e7, es]))[1] == "step7" && "aps_cascade" in names(Regress.plan([e7, es]))   # running step7 again reruns what summary needs
    p = names(Regress.plan([es]))
    @t p[end] == "aps_summary" && findfirst(==("aps_cascade"), p) < findfirst(==("aps_summary"), p)
    # a pinned row that takes what it needs from quick rows: the quick rows are run for it, and no row of the record
    @t names(Regress.plan([Regress.entry_named("aps_flowo2_budget_quick")])) ==
       ["step7_quick", "aps_necrosis_quick", "aps_necrosis_measured_quick", "aps_flowo2_quick", "aps_flowo2_budget_quick"]
    @t all(e -> e.tier != :record, Regress.plan(Regress.select(["quick", "pin"])))
    @t all(e -> e.tier == :record, Regress.plan(Regress.select(["record"])))
    @t length(Regress.plan(Regress.select(["all"]))) == length(Regress.ENTRIES)
    let q = Regress.plan(Regress.select(["all"])), at = Dict(e.name => i for (i, e) in enumerate(q))
        @t all(e -> all(n -> at[Regress.producer(e, n).name] < at[e.name], e.needs), q)      # in the plan too, everything needed comes first
    end
    rm(Regress.WORK[]; recursive = true, force = true)
    Regress.WORK[] = old
end

section("regression: which runs may share the machine")
let w = (; threads = true), s = (; threads = false), room = Regress.has_room
    @t room(w, [], false, 1) && room(s, [], false, 1) && !room(s, [s], false, 1) && !room(w, [s], false, 1)        # --jobs 1: one at a time
    @t room(w, [], false, 4) && room(w, [s], false, 4) && !room(w, [s, s], false, 4) && !room(w, [w], false, 4)    # never two that use every core
    @t room(s, [w], false, 4) && !room(s, [w, s], false, 4)                                                        # one single-threaded run beside it
    @t room(s, [s, s, s], false, 4) && !room(s, [s, s, s, s], false, 4)                                            # none of those left: `jobs` at a time
    @t room(s, [], true, 4) && !room(s, [s], true, 4)                                                              # one is waiting its turn: its room is kept
end

section("regression: a run in a folder of its own, from the script to the saved copy")
let old = (Regress.WORK[], Regress.SCRIPTS[], Regress.EXPECTED[], Regress.TABLE[], Regress.NUMBERS[])
    # A small world of its own: five scripts that stand for the model's (they need nothing but Julia), a table
    # of rows for them, a record that quotes one number, and empty folders for the runs and the saved copies.
    world = mktempdir()
    scripts = joinpath(world, "scripts"); mkpath(scripts)
    Regress.WORK[] = joinpath(world, "work"); Regress.SCRIPTS[] = scripts; Regress.EXPECTED[] = joinpath(world, "expected")
    make_script(value) = write(joinpath(scripts, "make.jl"), replace(raw"""
        out = joinpath(@__DIR__, "..", "results"); mkpath(out)
        open(joinpath(out, ARGS[1] * ".txt"), "w") do io
            println(io, "share lost: VALUE %")
            println(io, "PASS  a check of its own")
            println(io, "1 of 1 checks passed")
        end
        write(joinpath(out, "made.csv"), "VALUE\n")
        """, "VALUE" => value))
    make_script("12.34")
    write(joinpath(scripts, "use.jl"), raw"""
        out = joinpath(@__DIR__, "..", "results")
        println("in my results folder: ", join(sort(readdir(out)), " "))
        println("given: ", strip(read(joinpath(out, "given.csv"), String)))
        println("(took ", round(time() % 1000, digits = 4), " s)")
        """)
    write(joinpath(scripts, "fails.jl"), raw"""
        out = joinpath(@__DIR__, "..", "results"); mkpath(out)
        write(joinpath(out, "fails.txt"), "PASS  one check\nFAIL  another check\n1 of 2 checks passed\n")
        """)
    write(joinpath(scripts, "stops.jl"), "error(\"it stops here\")\n")
    write(joinpath(scripts, "silent.jl"), "println(\"nothing written\")\n")
    write(joinpath(scripts, "slow.jl"), raw"""
        out = joinpath(@__DIR__, "..", "results"); mkpath(out)
        t0 = time(); sleep(0.4)
        write(joinpath(out, ARGS[1] * ".txt"), string(t0, " ", time(), "\n"))
        """)
    row = Regress.entry
    make = row("make"; tier = :quick, script = "make.jl", args = ["make"], minutes = 0.01, makes = ["made.csv"])
    use = row("use"; tier = :quick, script = "use.jl", minutes = 0.01, output = :stdout, needs = ["made.csv" => "given.csv"], masks = [r"(?<=took )\S+(?= s\))"])
    fails = row("fails"; tier = :pin, script = "fails.jl", minutes = 0.01)
    stops = row("stops"; tier = :pin, script = "stops.jl", minutes = 0.01)
    silent = row("silent"; tier = :pin, script = "silent.jl", minutes = 0.01)
    rec = row("rec"; tier = :record, script = "make.jl", args = ["rec"], minutes = 0.01)
    Regress.TABLE[] = Any[make, use, fails, stops, silent, rec]
    write(joinpath(world, "record.md"), "In the small world 12.3% of the vessels\nwere lost.\n")
    Regress.NUMBERS[] = Any[Regress.pub("world.lost", "12.3", "%", "share of vessels lost in the small world"; record = joinpath(world, "record.md"),
                                        says = "12.3% of the vessels were lost", file = "rec.txt", anchor = r"^share lost: (\S+) %")]
    quiet(f) = (r = nothing; text = mktemp() do path, io
                    redirect_stdout(() -> (r = try f() catch err; err end), io); flush(io); read(path, String)
                end; (r, text))
    in_box(e, parts...) = joinpath(Regress.box(e), parts...)

    # one run: a folder holding a copy of the script, what it was given and what it wrote, and nothing else
    ok, secs, msg = Regress.run_entry(make)
    @t ok && msg == "" && secs > 0
    @t sort(readdir(Regress.box(make))) == ["done", "figures", "results", "scripts", "stderr.txt", "stdout.txt"]
    @t sort(readdir(in_box(make, "results"))) == ["made.csv", "make.txt"] && readdir(in_box(make, "scripts")) == ["make.jl"]
    @t read(in_box(make, "results", "make.txt"), String) == "share lost: 12.34 %\nPASS  a check of its own\n1 of 1 checks passed\n"
    @t Regress.ran_as(make) == Regress.recipe(make) && Regress.up_to_date(make)
    # what it needs is copied from the run that made it, here under another name; it sees that file and no other
    ok, secs, msg = Regress.run_entry(use)
    @t ok
    @t startswith(read(in_box(use, "stdout.txt"), String), "in my results folder: given.csv\ngiven: 12.34\n(took ")
    @t Regress.up_to_date(use)
    # a script whose own check fails is a failed run, though it ends without an error; so is one that stops, and one that writes nothing
    ok, secs, msg = Regress.run_entry(fails)
    @t !ok && occursin("1 of the script's own checks failed: FAIL  another check", msg) && !isfile(Regress.done_path(fails)) && !Regress.up_to_date(fails)
    ok, secs, msg = Regress.run_entry(stops)
    @t !ok && occursin("stopped with status 1", msg) && occursin("it stops here", msg) && !isfile(Regress.done_path(stops))
    ok, secs, msg = Regress.run_entry(silent)
    @t !ok && occursin("did not write silent.txt", msg) && !isfile(Regress.done_path(silent))
    @t Regress.failed_checks("PASS  a\nFAIL  b is wrong\n  FAIL  indented: not a check line\n2 of 3 checks passed\n") == ["FAIL  b is wrong"]
    @t isempty(Regress.failed_checks(read(joinpath(Regress.ROOT, "expected", "step7.txt"), String)))
    # a run whose need was never made does not start
    rm(Regress.box(make); recursive = true)
    ok, secs, msg = Regress.run_entry(use)
    @t !ok && msg == "needs made.csv, which make did not write"

    # the commands, in the order they are used. Nothing saved yet: the run is made (with what it needs first) and has no copy to be judged by.
    code, text = quiet(() -> Regress.main(["run", "use", "rec"]))
    @t code == 1 && occursin("with make, needed first", text) && occursin(r"use +no copy", text) && occursin(r"rec +no copy", text)
    # saving the copies: the tool saves a quick or pinned output, and never one of the record
    code, text = quiet(() -> Regress.main(["pin", "quick"]))
    @t code == 0 && isfile(joinpath(world, "expected", "quick", "make.txt")) && isfile(joinpath(world, "expected", "quick", "use.txt"))
    @t quiet(() -> Regress.main(["pin", "rec"]))[1] isa ErrorException          # the record is changed by hand, with a reason
    @t !isfile(joinpath(world, "expected", "rec.txt"))
    @t quiet(() -> Regress.main(["pin", "fails"]))[1] isa ErrorException        # nor is a failing output saved
    cp(in_box(rec, "results", "rec.txt"), joinpath(world, "expected", "rec.txt"))                         # by hand, as the record was saved
    # a second run: the same, though the run time it prints differs; the published number stands in the record, the saved copy and the fresh output
    first_time = read(in_box(use, "stdout.txt"), String)
    code, text = quiet(() -> Regress.main(["run", "quick", "rec"]))
    @t code == 0 && occursin(r"make +same +identical", text) && occursin(r"rec +same +identical", text)
    @t occursin(r"use +same +the same but for what is left out of the comparison \(1 line\)", text)
    @t read(in_box(use, "stdout.txt"), String) != first_time
    @t occursin("published numbers, in the records and the saved outputs: 1 of 1 stand", text) && occursin("published numbers, in the fresh outputs: 1 of 1 stand", text)
    @t occursin("3 same", text)
    @t quiet(() -> Regress.main(["status", "quick", "rec"]))[1] == 0
    # the script changes in the last digit: everything made from it is out of date, and a new run says what moved; the published 12.3 still stands
    sleep(0.05); make_script("12.33")
    @t !Regress.up_to_date(make) && !Regress.up_to_date(use) && !Regress.up_to_date(rec)
    code, text = quiet(() -> Regress.main(["status"]))
    @t code == 1 && occursin(r"make +STALE", text) && occursin(r"use +STALE", text) && occursin(r"rec +STALE", text)
    @t quiet(() -> Regress.main(["pin", "make"]))[1] isa ErrorException                                   # not run since the change: nothing to save
    code, text = quiet(() -> Regress.main(["run", "use", "rec"]))
    @t code == 1 && occursin("with make, needed first", text) && occursin(r"use +MOVED", text) && occursin("12.34 -> 12.33", text) && occursin(r"rec +MOVED", text)
    @t occursin("published numbers, in the fresh outputs: 1 of 1 stand", text)
    # it changes in a digit that was published: the fresh output no longer prints the published number
    sleep(0.05); make_script("12.36")
    code, text = quiet(() -> Regress.main(["run", "rec"]))
    @t code == 1 && occursin(r"rec +MOVED", text) && occursin("CHANGED  world.lost", text) && occursin("prints 12.36, not the published 12.3", text)
    # the output loses a line: broken, not moved
    sleep(0.05); write(joinpath(scripts, "make.jl"), replace(read(joinpath(scripts, "make.jl"), String), "    println(io, \"PASS  a check of its own\")\n" => ""))
    code, text = quiet(() -> Regress.main(["run", "rec"]))
    @t code == 1 && occursin(r"rec +BROKEN", text)
    # a failing script is reported as failed, and what needs a failed run is not run
    sleep(0.05); write(joinpath(scripts, "make.jl"), "error(\"it stops here\")\n")
    code, text = quiet(() -> Regress.main(["run", "use"]))
    @t code == 1 && occursin("FAILED make", text) && occursin("skip   use", text) && occursin(r"use +FAILED +not run: something it needs failed", text)
    # the saved copy of the record was never touched by any of this
    @t read(joinpath(world, "expected", "rec.txt"), String) == "share lost: 12.34 %\nPASS  a check of its own\n1 of 1 checks passed\n"
    # and the record itself: change its words, and the number no longer stands
    write(joinpath(world, "record.md"), "In the small world 12.4% of the vessels\nwere lost.\n")
    @t Regress.check_published()[1][2] == false && occursin("no longer contains the quote", Regress.check_published()[1][3])

    # several at once: two runs that use every core never overlap, and at most one other run is beside one of them
    slow(name, wide) = row(name; tier = :pin, script = "slow.jl", args = [name], threads = wide, minutes = 0.01)
    many = Any[slow("w1", true), slow("w2", true), slow("s1", false), slow("s2", false), slow("s3", false)]
    Regress.TABLE[] = many
    ran = Dict{String,Any}()
    quiet(() -> Regress.run_all(many, ran, 4, "2"))
    @t length(ran) == 5 && all(r -> r[1], values(ran))
    span(e) = Tuple(parse.(Float64, split(read(in_box(e, "results", e.name * ".txt"), String))))
    overlap(a, b) = span(a)[1] < span(b)[2] && span(b)[1] < span(a)[2]
    @t !overlap(many[1], many[2])
    @t !any(w -> any(i -> any(j -> i < j && overlap(w, many[i]) && overlap(w, many[j]) && overlap(many[i], many[j]), 3:5), 3:5), many[1:2])
    @t all(e -> occursin("threads=" * (e.threads ? "2" : "1"), read(Regress.done_path(e), String)), many)   # the thread count asked for, and one for the rest

    Regress.WORK[], Regress.SCRIPTS[], Regress.EXPECTED[], Regress.TABLE[], Regress.NUMBERS[] = old
    rm(world; recursive = true, force = true)
end

section("regression: the published numbers, in the records and in the saved outputs")
# One check per number in test/published.jl: the record still quotes it, and where a saved output
# prints it, the output still prints a number that agrees with it at the digits published.
for (id, ok, msg) in Regress.check_published()
    record(ok, id * ": " * msg)
end
@t allunique(e.id for e in Regress.PUBLISHED)

section("regression: the thresholds of Step 2, live")
# A saved threshold is the middle of the bracket its bisection ended in. Coagulation must still
# start at the lower end of that bracket and not at the upper end; then switch_shear returns the
# same threshold again, digit for digit. Two evaluations of the model stand in for the whole
# bisection, which is what makes this fast enough for every test run.
function threshold_stands(what, g, printed, in_output, on; lo, hi, tol)
    a, b = Regress.bisection_bracket(g; lo = lo, hi = hi, tol = tol)
    agrees = Regress.rounds_to(string(g), printed)
    below = on(a); above = on(b)
    record(agrees && in_output && below && !above,
           what * ": " * printed * " 1/s" * (agrees ? "" : "; the saved threshold $g does not round to it") *
           (in_output ? "" : "; the saved output no longer prints it") *
           (below ? "" : "; coagulation no longer starts at $(round(a, sigdigits = 6)) 1/s") *
           (above ? "; coagulation now starts at $(round(b, sigdigits = 6)) 1/s" : ""))
end
# The rule every network result is built on: twelve thresholds in a narrow vessel (TF length um, vessel
# width um, threshold 1/s, as expected/step7.txt prints it), as scripts/step7.jl computed them at stage 0
# of the restructure in the run whose step7.txt is identical to expected/step7.txt. They are that run's
# step7_rule.csv, the file the network scripts read.
const RULE_AT_STAGE0 = [(25, 20, 5.323544565890718, "5.3"), (50, 20, 10.241901189817522, "10.2"), (100, 20, 19.37474745751947, "19.4"),
                        (200, 20, 36.96184389330775, "37.0"), (400, 20, 71.71259287594269, "71.7"), (800, 20, 140.07702507618788, "140.1"),
                        (350, 8, 151.12137419190012, "151.1"), (350, 10, 113.64402244334825, "113.6"), (350, 14, 79.21516223197654, "79.2"),
                        (350, 20, 62.97946121786677, "63.0"), (350, 28, 57.01459587543422, "57.0"), (350, 40, 53.56565760854967, "53.6")]
let um = 1e-6, clot = SurfaceClotting()
    saved = read(joinpath(Regress.ROOT, "expected", "step7.txt"), String)
    for (L, w, g, printed) in RULE_AT_STAGE0
        where_printed = L == 350 ? "$printed 1/s in a vessel $w um wide" : "$printed 1/s at $L um"
        threshold_stands("the rule: TF $L um in a vessel $w um wide", g, printed, occursin(where_printed, saved),
                         shear -> switches_on(clot, L * um, shear; H = w * um, dy = 1e-6); lo = 2.0, hi = 2000.0, tol = 0.002)
    end
    # The thresholds in the 200 um channel of the experiment, as scripts/cross_check.jl computed them
    # at stage 0 (in the run whose text is identical to expected/step2_cross_check.txt). The CMBE
    # abstract reports these three: 28 1/s (the fitted point), and 15 and 41 1/s.
    channel = [(100, 14.563733307816404, "14.6"), (200, 27.975483362868587, "28.0"), (300, 41.38858014424698, "41.4")]
    saved = read(joinpath(Regress.ROOT, "expected", "step2_cross_check.txt"), String)
    for (L, g, printed) in channel
        threshold_stands("the 200 um channel: patch $L um", g, printed, occursin("patch $L um: $printed 1/s", saved),
                         shear -> switches_on(clot, L * um, shear); lo = 0.5, hi = 400.0, tol = 0.01)
    end
end

section("regression: the smallest network of the scale table, live")
# Part C of the APS abstract in small. The first three rows of the table in expected/aps_scale.txt (a lattice of
# 12 x 12 x 12 junctions, 1332 segments, three draws of the widths) are computed again here the way
# scripts/aps_scale.jl computes them, starting from the twelve thresholds checked above: the iterations of the
# flow solver, the rounds of each cascade, the vessels lost under each drive and counted one by one, whether a
# way through remains, and the tissue left anoxic by the distance rule for both sets of oxygen values. Line 3 of
# the same output, the oxygen reach of one vessel, is computed too. The random widths come from the script's own
# generator, copied here; when the restructure moves it into the package this copy goes.
mutable struct ScaleLcg; state::UInt64; end
function scale_uniform!(g::ScaleLcg)
    g.state = g.state * 0x5851f42d4c957f2d + 0x14057b7ef767814f
    ((g.state >> 11) + 0.5) / 9007199254740992.0
end
scale_normal!(g::ScaleLcg) = sqrt(-2 * log(scale_uniform!(g))) * cos(2pi * scale_uniform!(g))
function scale_width_draw(net0, cv, seed)
    sigma = sqrt(log(1 + cv^2)); mu = -sigma^2 / 2
    g = ScaleLcg(UInt64(seed))
    for _ in 1:20
        scale_uniform!(g)
    end
    with_diameters(net0, net0.diam .* [exp(mu + sigma * scale_normal!(g)) for _ in 1:nsegments(net0)])
end
let um = 1e-6, n = 12, side = 100e-6, r1 = x -> string(round(x, digits = 1))
    saved = Regress.text_lines(read(joinpath(Regress.ROOT, "expected", "aps_scale.txt"), String))
    at = Dict((L, w) => g for (L, w, g, _) in RULE_AT_STAGE0)
    rule20 = rule_from_table([25, 50, 100, 200, 400, 800] .* um, [at[(L, 20)] for L in [25, 50, 100, 200, 400, 800]])
    threshold = rule_with_width(rule20, [8, 10, 14, 20, 28, 40] .* um, [at[(350, w)] / at[(350, 20)] for w in [8, 10, 14, 20, 28, 40]])
    reach = p -> ((r, P) = radial_profile(p; Rc = 10um, Rt = 600um, n = 6000); r[findfirst(<(p.P_necrosis), P)])
    reach_default = reach(OxygenTissue()); reach_measured = reach(OxygenTissue(P_blood = 26.0, M0 = 10.7 * 1.06e-3))
    m = match(r"default parameters \(60\.0 mmHg, 7\.0 mmHg/s\) (\S+) um; measured in tumours \(26 mmHg, 10\.7 mmHg/s\) (\S+) um$", saved[3])
    record(m !== nothing && [r1(reach_default / um), r1(reach_measured / um)] == m.captures,
           "the oxygen reach of one vessel: " * r1(reach_default / um) * " um with the default values, " * r1(reach_measured / um) *
           " um with those measured in tumours" * (m === nothing ? "; line 3 of the saved output no longer states them" : "; the saved output prints " * join(m.captures, " and ")))
    cl = chain_lattice_network(n, n, n; side = side)
    inner = cl.inner
    box = ((2.5side, (n - 1.5) * side), (side, (n - 2) * side), (side, (n - 2) * side))
    row = r"^ {4}12\^3 +1332 +(\d) +\S+ +\S+ \((\d+)\) +\S+ \((\d+)\) +\S+ \((\d+)\) +\S+ +(\S+) / (\S+) / (\S+) +(yes|no) +(\S+) / (\S+) / (\S+) / (\S+) +(\S+) / (\S+) / (\S+) / (\S+) +\S+$"
    for d in 1:3
        net = scale_width_draw(cl.net, 0.3, 20261116 + 1000n + d)
        f = network_flow_cg(net)
        dp = 77.0 / (sum(f.shear[inner]) / count(inner))
        c = clot_cascade(net, threshold; L = 100um, dp = dp, solver = :cg)
        c0 = clot_cascade(net, threshold; L = 100um, dp = dp, redistribute = false, solver = :cg)
        cf = clot_cascade(net, threshold; L = 100um, dp = dp, upstream_share = 1.0, solver = :cg)
        lost = x -> r1(100 * count(x.blocked[inner]) / count(inner))
        an = (perfused, reach) -> r1(100 * anoxic_share_3d(net, cl.z, perfused; reach = reach, box = box, npoints = 200_000, seed = n + d, longest = 1.5side).share)
        now = [string(d), string(f.iterations), string(c.rounds), string(cf.rounds), lost(c), lost(cf), lost(c0), c.connected ? "yes" : "no",
               an(trues(nsegments(net)), reach_default), an(.!c.blocked, reach_default), an(.!cf.blocked, reach_default), an(.!c0.blocked, reach_default),
               an(trues(nsegments(net)), reach_measured), an(.!c.blocked, reach_measured), an(.!cf.blocked, reach_measured), an(.!c0.blocked, reach_measured)]
        m = match(row, saved[6 + d])
        was = m === nothing ? String[] : String.(m.captures)
        differ = [i for i in eachindex(now) if i > length(was) || now[i] != was[i]]
        names = ["draw", "flow iterations", "rounds at fixed pressure", "rounds at fixed flow", "lost at fixed pressure", "lost at fixed flow", "lost one by one",
                 "a way through", "anoxic, all open", "anoxic after fixed pressure", "anoxic after fixed flow", "anoxic, one by one",
                 "anoxic (measured values), all open", "after fixed pressure", "after fixed flow", "one by one"]
        record(isempty(differ), "12^3 lattice, draw $d: lost " * join(now[5:7], " / ") * "%, " * now[2] * " iterations, " * now[3] * " and " * now[4] * " rounds" *
               (m === nothing ? "; line $(6 + d) of the saved output is no longer that row" :
                isempty(differ) ? "" : "; differs from the saved output in: " * join((names[i] * " " * (i <= length(was) ? was[i] : "?") * " -> " * now[i] for i in differ), ", ")))
    end
end


section("regression: the accuracy the pulsatile solver was verified to")
# refs/fedsm_notes.md (build 1) quotes the errors the pulsatile solver achieved; the unit tests above assert
# looser bounds (1e-10, 1e-9), so a change that cost the solver four or five digits would still pass them.
# The quoted figures are held here at the digits quoted, or, for the ones at the level of rounding (a few
# units of the last place, which another machine may round differently), below a bound that is still
# rounding: on the machine where this suite was written they came out as noted on each line.
let rho = 1050.0, mu = 3.5e-3, R = 1e-3, s1 = x -> string(round(x, sigdigits = 1)), s2 = x -> string(round(x, sigdigits = 2))
    # "converges to Womersley at second order (error ratio 4.0 when the grid is halved; 9e-6 and 2e-5 at 400
    # intervals)": the radial finite-difference solution of the unit tests above, written apart from the library
    function zfd(alpha, n)
        om = alpha^2 * mu / (rho * R^2); h = R / n; G = -1.0
        d = zeros(ComplexF64, n); dl = zeros(ComplexF64, n - 1); du = zeros(ComplexF64, n - 1)
        d[1] = -4mu / h^2 - im * om * rho; du[1] = 4mu / h^2
        for j in 1:n - 1
            rj = j * h
            dl[j] = mu * (1 / h^2 - 1 / (2h * rj))
            d[j + 1] = -2mu / h^2 - im * om * rho
            j + 1 <= n - 1 && (du[j + 1] = mu * (1 / h^2 + 1 / (2h * rj)))
        end
        u = vcat(Tridiagonal(dl, d, du) \ fill(complex(G), n), 0.0)
        f = 2pi .* u .* ((0:n) .* h)
        -G / (h * (sum(f) - (f[1] + f[end]) / 2))
    end
    for (alpha, quoted) in ((3.0, "9.0e-6"), (12.0, "2.0e-5"))            # 9.008e-6 and 2.110e-5 here; ratios 4.00008 and 4.00020
        Z = womersley_impedance(R, alpha^2 * mu / (rho * R^2); rho = rho, viscosity = mu)
        e200 = abs(zfd(alpha, 200) - Z) / abs(Z); e400 = abs(zfd(alpha, 400) - Z) / abs(Z)
        record(s1(e400) == quoted && round(e200 / e400, digits = 1) == 4.0,
               "alpha $alpha: error " * s2(e400) * " at 400 intervals (quoted " * quoted * "), ratio " * string(round(e200 / e400, digits = 5)) * " when the grid is halved (quoted 4.0)")
    end
    # "3e-16 at |gamma L| = 5.1 (0.8 wavelength)": a uniform tube against its exact input impedance, 1.2 and 12 Hz,
    # 0.05 and 0.4 m, three loads. Here 2.6e-16, 2.6e-16 and 5.3e-16 at |gamma L| = 5.1018 (0.8119 wavelength);
    # the largest error of all twelve cases is 1.6e-14, in the shortest tube (|gamma L| = 0.066).
    function line(d, om, C)
        Zs = womersley_impedance(d / 2, om; rho = rho, viscosity = mu); g = sqrt(Zs * im * om * C)
        (Zs / g, g)
    end
    zin(Zc, g, L, ZT) = Zc * (ZT + Zc * tanh(g * L)) / (Zc + ZT * tanh(g * L))
    tube(d, L, n) = VesselNetwork(collect(range(0.0, L; length = n + 1)), zeros(n + 1), 1:n, 2:n + 1, fill(d, n); inlets = [1], outlets = [n + 1])
    d = 0.02; C = compliance_from_wave_speed(d, 6.0; rho = rho)
    worst = 0.0
    for f in (1.2, 12.0), L in (0.05, 0.4)
        om = 2pi * f; Zc, g = line(d, om, C)
        here = maximum(abs(harmonic_flow(tube(d, L, 1), om; compliance = C, viscosity = mu, rho = rho, inflow = 1.0, outlet_impedance = ZT).pressure[1] /
                           zin(Zc, g, L, ZT) - 1) for ZT in (Zc, 3Zc, 1e8 + 1e7im))
        worst = max(worst, here)
        if f == 12.0 && L == 0.4
            record(round(abs(g * L), digits = 1) == 5.1 && round(L * imag(g) / (2pi), digits = 1) == 0.8 && here < 2e-15,
                   "the long tube at 12 Hz: |gamma L| " * string(round(abs(g * L), digits = 4)) * " (quoted 5.1), " * string(round(L * imag(g) / (2pi), digits = 4)) *
                   " wavelength (quoted 0.8), largest error of the three loads " * s2(here) * " (quoted 3e-16; held below 2e-15)")
        end
    end
    record(worst < 1e-13, "a tube against its exact input impedance, all twelve cases: largest error " * s2(worst) * " (held below 1e-13)")
    # "power in = power lost + power out to 2e-16; every segment dissipates; flow residual 2e-16": a honeycomb at
    # 1.2 and 30 Hz with a viscoelastic wall. Here the balance is 0.0 and 1.8e-16, the residual 7.3e-16 and 2.5e-16.
    um = 1e-6
    hc = honeycomb_network(5, 6; side = 150um).net
    Cw = compliance_from_wave_speed(20um, 0.5); nin = length(hc.inlets); nout = length(hc.outlets)
    for hz in (1.2, 30.0)
        h = harmonic_flow(hc, 2pi * hz; compliance = Cw, wall_time = 0.01, inflow = fill(1e-12 + 0.3e-12im, nin), outlet_impedance = fill(1e12 - 2e11im, nout))
        balance = abs(h.power_in - (sum(h.power) + h.power_out)) / abs(h.power_in)
        record(balance < 1e-15 && h.imbalance < 2e-15 && minimum(h.power) > -1e-15 * maximum(h.power),
               "the honeycomb at $hz Hz: power balance " * s2(balance) * " (quoted 2e-16; held below 1e-15), flow residual " * s2(h.imbalance) *
               " (quoted 2e-16; held below 2e-15), the least power of a segment " * s2(minimum(h.power) / maximum(h.power)) * " of the largest (no segment may create energy)")
    end
end

# ---------------------------------------------------------------------------------
println()
println("passed: ", PASSED[], "   failed: ", FAILED[], "   total: ", PASSED[] + FAILED[],
        "   (", UNIT_TESTS, " unit tests, ", PASSED[] + FAILED[] - UNIT_TESTS, " regression checks)")
if FAILED[] > 0
    println("\nfailures:")
    for f in FAILURES
        println("  ", f)
    end
    exit(1)
end
println("all tests passed")
