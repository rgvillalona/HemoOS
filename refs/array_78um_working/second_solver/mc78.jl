# Random sets of blocked vessels at 78 um, solved with my own solver, to turn the hand-chosen
# configurations into the tables the script prints.
#
#   julia mc78.jl pop  <default|measured> <draws> <draws solved in full> <seed>
#   julia mc78.jl cond <default|measured> <seed>
#
# "pop": each draw gives 61 log-normal shear rates (mean 77 1/s, coefficient of variation 0.7) from
# Julia's own MersenneTwister -- NOT the generator of scripts/rule_in_array.jl, so these are not the
# draws of the run being predicted. A vessel is blocked at a TF length when its shear rate is below
# that length's threshold (the eight thresholds are those printed in the saved 140 um outputs).
# Solves are skipped only where the answer is implied:
#   mono7   a superset of the blocked vessels left no scored tissue below 7 mmHg -> necrotic = hypoxic = 0
#   mono07  a superset left no scored tissue below 0.7 mmHg -> necrotic = 0 (hypoxic not computed)
#   dist    every scored cell is within R_safe of an open vessel -> necrotic = 0 (hypoxic not computed)
# "cond": sets with a given number of the inner 19 blocked (a random subset) and the 42 buffer
# vessels blocked independently with the share expected at that TF length.
include(joinpath(@__DIR__, "fast.jl"))
BLAS.set_num_threads(1)
const T0 = time()
const TF = (100, 200, 250, 300, 350, 400, 500, 600)
const THR = (19.37474745751947, 36.96184389330775, 45.64953113896649, 54.33721838462522,
             63.02490563028395, 71.71259287594269, 88.80370092600398, 105.89480897606529)
const SHARE = (3.0789627447245613, 19.864691216688065, 30.426865870257085, 40.66076577984451,
               49.94393896083408, 58.046779429667474, 70.59516080572068, 79.39864857372008) ./ 100
mode = ARGS[1]; name = ARGS[2]
g = build_geom(78um); w = Work(g); t = tissue_named(name)
nv = length(g.vx)
innerlist = findall(g.inner); bufferlist = findall(.!g.inner)
R_safe = name == "default" ? 135.0 : 80.0
sigma = sqrt(log(1 + 0.7^2)); mu = log(77.0) - sigma^2 / 2
bits(bl) = join(bl[k] ? '1' : '0' for k in 1:nv)

function cases!(io, tag, L, bl, r)
    for m in innerlist
        bl[m] || continue
        k = count(bl[g.nbrs[m]])
        @printf(io, "%s,%d,%d,%d,%.6f,%.6f\n", tag, L, m, k, r === nothing ? 0.0 : 100 * r.territory[m], r === nothing ? NaN : r.terr_min[m])
    end
end

if mode == "pop"
    ndraws = parse(Int, ARGS[3]); nfull = parse(Int, ARGS[4]); seed = parse(Int, ARGS[5])
    rng = MersenneTwister(seed)
    sio = open(joinpath(@__DIR__, "mc_$(name)_sets.csv"), "w")
    cio = open(joinpath(@__DIR__, "mc_$(name)_cases.csv"), "w")
    println(sio, "draw,tf,blocked61,blocked19,dmax_um,how,necrotic_pct,hypoxic_pct,pmin_scored,stray,steps,factorisations,seconds,pattern")
    println(cio, "draw,tf,vessel,blocked_neighbours,territory_necrotic_pct,territory_min_P")
    for d in 1:ndraws
        shear = exp.(mu .+ sigma .* randn(rng, nv))
        prev = nothing; nec_zero = false; hyp_zero = false
        for c in 8:-1:1
            bl = BitVector(shear .< THR[c])
            nb61 = count(bl); nb19 = count(bl .& g.inner)
            dmax = nb61 == nv ? Inf : farthest(w, bl)
            full = d <= nfull
            r = nothing
            nec = 0.0; hyp = NaN; how = ""
            if hyp_zero
                hyp = 0.0; how = "mono7"
            elseif !full && nec_zero
                how = "mono07"
            elseif !full && dmax <= R_safe
                how = "dist"; nec_zero = true
            else
                r = solve!(w, t, bl; P0 = prev === nothing ? nothing : prev.P)
                prev = r
                nec = 100 * r.necrotic; hyp = 100 * r.hypoxic; how = "solved"
                r.nnec == 0 && (nec_zero = true)
                r.nbelow == 0 && (hyp_zero = true)
            end
            @printf(sio, "%d,%d,%d,%d,%.1f,%s,%.6f,%.6f,%.4f,%d,%d,%d,%.2f,%s\n", d, TF[c], nb61, nb19, dmax, how, nec, hyp,
                    r === nothing ? NaN : r.pmin_scored, r === nothing ? 0 : r.stray, r === nothing ? 0 : r.iterations,
                    r === nothing ? 0 : r.factorisations, r === nothing ? 0.0 : r.seconds, bits(bl))
            cases!(cio, string(d), TF[c], bl, r)
        end
        flush(sio); flush(cio)
        d % 16 == 0 && (@printf("  %s: %d draws done, %d solves, %.1f s in the solver, %.1f s in all\n", name, d, w.nsolve, w.tsolve, time() - T0); flush(stdout))
    end
    close(sio); close(cio)
elseif mode == "cond"
    seed = parse(Int, ARGS[3])
    rng = MersenneTwister(seed)
    # (TF length, inner vessels blocked, sets, how many of them are also solved at 140 um spacing)
    specs = name == "default" ? [(600, 19, 8, 6), (500, 19, 8, 6), (500, 18, 4, 0), (400, 16, 4, 0)] :
                                 [(600, 19, 5, 0), (500, 18, 5, 0), (400, 16, 5, 0), (350, 16, 5, 0), (300, 14, 5, 0), (250, 11, 5, 0)]
    w140 = any(sp[4] > 0 for sp in specs) ? Work(build_geom(140um)) : nothing
    sio = open(joinpath(@__DIR__, "cond_$(name)_sets.csv"), "w")
    cio = open(joinpath(@__DIR__, "cond_$(name)_cases.csv"), "w")
    println(sio, "tf,inner_blocked,rep,blocked61,dmax_um,how,necrotic_pct,hypoxic_pct,pmin_scored,stray,seconds,necrotic_pct_at_140um,hypoxic_pct_at_140um,seconds_140,pattern")
    println(cio, "set,tf,vessel,blocked_neighbours,territory_necrotic_pct,territory_min_P")
    for (L, s, K, K140) in specs
        c = findfirst(==(L), TF)
        for rep in 1:K
            bl = falses(nv)
            for m in shuffle(rng, innerlist)[1:s]
                bl[m] = true
            end
            for m in bufferlist
                bl[m] = rand(rng) < SHARE[c]
            end
            dmax = count(bl) == nv ? Inf : farthest(w, bl)
            r = nothing; nec = 0.0; hyp = NaN; how = "dist"
            if !(name == "default" && dmax <= R_safe)
                r = solve!(w, t, bl)
                nec = 100 * r.necrotic; hyp = 100 * r.hypoxic; how = "solved"
            end
            n140 = NaN; h140 = NaN; s140 = 0.0
            if rep <= K140
                r140 = solve!(w140, t, bl)
                n140 = 100 * r140.necrotic; h140 = 100 * r140.hypoxic; s140 = r140.seconds
            end
            @printf(sio, "%d,%d,%d,%d,%.1f,%s,%.6f,%.6f,%.4f,%d,%.2f,%.6f,%.6f,%.2f,%s\n", L, s, rep, count(bl), dmax, how, nec, hyp,
                    r === nothing ? NaN : r.pmin_scored, r === nothing ? 0 : r.stray, r === nothing ? 0.0 : r.seconds, n140, h140, s140, bits(bl))
            cases!(cio, string(L, "-", s, "-", rep), L, bl, r)
        end
        flush(sio); flush(cio)
    end
    w140 === nothing || @printf("  at 140 um: %d solves, %.1f s\n", w140.nsolve, w140.tsolve)
    close(sio); close(cio)
end
@printf("%s %s: %d solves, %.1f s in the solver, %.1f s in all\n", mode, name, w.nsolve, w.tsolve, time() - T0)
