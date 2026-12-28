# More hand-chosen sets at 78 um: margins of the neighbour-count statements, the smallest clusters that
# give necrosis, the reach of a lone vessel on the grid, and (argument "fine") the same cases on a 1 um grid.
include(joinpath(@__DIR__, "fast.jl"))
BLAS.set_num_threads(1)
const T0 = time()
mode = length(ARGS) >= 1 ? ARGS[1] : "coarse"
h_um = mode == "fine" ? 1.0 : 2.0
g = build_geom(78um; h = h_um * um)
w = Work(g)
nv = length(g.vx)
@printf("geometry 78 um, grid %.1f um: %d x %d cells, %d unknowns, scored tissue cells %d (%.1f s)\n", h_um, g.nx, g.ny, w.n, length(w.scored), time() - T0)
V(a, b) = vessel_at(g, a, b)
ringk(d) = [k for k in 1:nv if g.ring[k] == d]
dist(k) = hypot(g.vx[k] - g.vx[1], g.vy[k] - g.vy[1]) / g.spacing
R1 = [V(a, b) for (a, b) in RING1]
R2 = [V(a, b) for (a, b) in ((2, 0), (1, 1), (0, 2), (-1, 2), (-2, 2), (-2, 1), (-2, 0), (-1, -1), (0, -2), (1, -2), (2, -2), (2, -1))]
R2edge = R2[2:2:end]; R2corner = R2[1:2:end]
R3 = ringk(3); R4 = ringk(4)
R4corner = [k for k in R4 if dist(k) > 3.9]; R4mid = [k for k in R4 if dist(k) < 3.5]; R4other = setdiff(R4, R4corner, R4mid)
allbut(open) = (bl = trues(nv); foreach(k -> bl[k] = false, open); bl)
side(thresh) = blockset(g, [k for k in 1:nv if (g.vx[k] - g.vx[1]) / g.spacing > thresh])
"The `m` vessels nearest to the point (x, y), given in spacings from the centre vessel."
function nearest(x, y, m)
    d = [hypot(g.vx[k] - g.vx[1] - x * g.spacing, g.vy[k] - g.vy[1] - y * g.spacing) for k in 1:nv]
    sortperm(d)[1:m]
end
vertex = (0.5, sqrt(3) / 6)          # where the territories of the centre, (1,0) and (0,1) meet
midpt = (0.5, 0.0)                   # midway between the centre and (1,0)
column = sort([k for k in 1:nv if abs(g.vx[k] - g.vx[1]) < 0.1 * g.spacing], by = k -> abs(g.vy[k] - g.vy[1]))

function show(t, id, label, bl; focus = 1)
    r = solve!(w, t, bl)
    mx = maximum(r.territory[k] for k in 1:nv if g.inner[k])
    @printf("  %-6s %2d/%2d  focus-terr %7.3f%% (min P there %7.3f)  max-inner-terr %7.3f%%  scored nec %7.3f%% hyp %7.3f%%  Pmin-scored %7.3f  stray %d  [%d steps, %.2f s]  %s\n",
            id, count(bl), count(bl .& g.inner), 100 * r.territory[focus], r.terr_min[focus], 100 * mx, 100 * r.necrotic, 100 * r.hypoxic, r.pmin_scored, r.stray, r.iterations, r.seconds, label)
    r
end

if mode == "fine"
    for name in ("default", "measured")
        t = tissue_named(name)
        println(uppercase(name), " oxygen set, grid 1 um (the same sets on the 2 um grid are in configs78.out / extra78.out)")
        if name == "default"
            show(t, "C43", "37 + the 6 mid-edge of ring 4 (2 um grid: no necrosis, Pmin 0.883)", blockset(g, [1; R1; R2; R3; R4mid]))
            show(t, "E4", "one side blocked: x > -0.25 spacings (2 um grid: 2.195% necrotic)", side(-0.25))
        else
            show(t, "B12", "7 + 5 adjacent of ring 2 (2 um grid: no necrosis, Pmin 0.798)", blockset(g, [1; R1; R2[1:5]]))
            show(t, "B13h", "7 + 6 adjacent of ring 2 (2 um grid: 2.012% necrotic)", blockset(g, [1; R1; R2[1:6]]))
            show(t, "C19", "all 19 scored blocked, rings 3-4 open (2 um grid: 18.082%)", blockset(g, [1; R1; R2]))
        end
    end
    @printf("fine grid: %d solves, %.1f s in the solver, %.1f s in all\n", w.nsolve, w.tsolve, time() - T0)
    exit(0)
end

for name in ("default", "measured")
    t = tissue_named(name)
    println(uppercase(name), " oxygen set, 78 um, grid 2 um")
    println(" cross-check of the two arrangements of my solver:")
    name == "default" && show(t, "C37", "(first arrangement: Pmin 2.201, hypoxic 29.503%)", blockset(g, [1; R1; R2; R3]))
    name == "measured" && show(t, "B13h", "(first arrangement: necrotic 2.012%, centre 13.371%)", blockset(g, [1; R1; R2[1:6]]))
    # reach of a lone vessel on the grid
    r = show(t, "D60", "only the centre open", allbut([1]))
    let rr = [hypot((w.ci[p] - 0.5) * g.h - g.vx[1], (w.cj[p] - 0.5) * g.h - g.vy[1]) / um for p in 1:w.n]
        necr = [rr[p] for p in 1:w.n if w.lum[p] == 0 && r.P[p] < t.Pnec]
        alive = [rr[p] for p in 1:w.n if w.lum[p] == 0 && r.P[p] >= t.Pnec]
        hyp = [rr[p] for p in 1:w.n if w.lum[p] == 0 && r.P[p] < t.Phyp]
        @printf("    lone vessel on the grid: nearest necrotic cell %.1f um from it, farthest living cell %.1f um, nearest cell below 7 mmHg %.1f um\n",
                minimum(necr), maximum(alive), minimum(hyp))
        for d in (78.0, 90.1, 119.1, 135.1)
            near = [r.P[p] for p in 1:w.n if w.lum[p] == 0 && abs(rr[p] - d) < 1.5]
            @printf("    P at %.1f um from the lone vessel: %.2f to %.2f mmHg\n", d, minimum(near), maximum(near))
        end
    end
    println(" worst surroundings for a blocked vessel with k blocked neighbours (everything else blocked); focus = the centre vessel:")
    show(t, "k0", "centre blocked, its 6 neighbours open, all else blocked", allbut(R1))
    show(t, "k1", "5 neighbours open", allbut(R1[1:5]))
    show(t, "k2", "4 adjacent neighbours open", allbut(R1[1:4]))
    show(t, "k3", "3 adjacent neighbours open", allbut(R1[1:3]))
    show(t, "k3b", "3 adjacent neighbours open (another orientation)", allbut(R1[2:4]))
    show(t, "k3c", "3 neighbours open, two adjacent and one apart", allbut([R1[1], R1[2], R1[4]]))
    show(t, "k4", "2 adjacent neighbours open", allbut(R1[1:2]))
    show(t, "k4b", "2 adjacent neighbours open (another orientation)", allbut(R1[2:3]))
    show(t, "k4c", "2 adjacent neighbours open (third orientation)", allbut(R1[3:4]))
    show(t, "k5", "1 neighbour open", allbut(R1[1:1]))
    show(t, "k5b", "1 neighbour open (another orientation)", allbut(R1[2:2]))
    println(" the same for a ring-2 vessel, (2,0), as the focus:")
    f = V(2, 0); fn = g.nbrs[f]
    inn = sort(fn, by = k -> dist(k))             # its neighbours, nearest to the array centre first
    show(t, "r2k3i", "its 3 inner neighbours open, all else blocked", allbut(inn[1:3]); focus = f)
    show(t, "r2k3o", "its 3 outer neighbours open, all else blocked", allbut(inn[4:6]); focus = f)
    show(t, "r2k4o", "its 2 outermost neighbours open, all else blocked", allbut(inn[5:6]); focus = f)
    show(t, "r2k5o", "its outermost neighbour open, all else blocked", allbut(inn[6:6]); focus = f)
    println(" compact clusters, all else open:")
    for (m, pt, tag) in ((10, midpt, "M10"), (12, vertex, "V12"), (14, midpt, "M14"), (18, vertex, "V18"))
        ks = nearest(pt[1], pt[2], m)
        show(t, tag, string(m, " vessels nearest to ", pt == vertex ? "a point where three territories meet" : "the midpoint between two vessels"), blockset(g, ks))
    end
    show(t, "B13e", "7 + the 6 edge-type of ring 2", blockset(g, [1; R1; R2edge]))
    show(t, "B13h", "7 + 6 adjacent of ring 2", blockset(g, [1; R1; R2[1:6]]))
    show(t, "B14", "7 + 7 adjacent of ring 2", blockset(g, [1; R1; R2[1:7]]))
    show(t, "B14e", "7 + the 6 edge-type + 1 corner of ring 2", blockset(g, [1; R1; R2edge; R2[1:1]]))
    show(t, "V13", "13 vessels nearest to a point where three territories meet", blockset(g, nearest(vertex[1], vertex[2], 13)))
    println(" clusters against the edge of the array (focus = the ring-2 vessel (2,0)):")
    c30 = V(3, 0)
    k7 = [c30; g.nbrs[c30]]
    k14 = [k for k in 1:nv if hypot(g.vx[k] - g.vx[c30], g.vy[k] - g.vy[c30]) < 2.05 * g.spacing]
    show(t, "K" * string(length(k7)), "the ring-3 corner vessel (3,0) and its neighbours", blockset(g, k7); focus = f)
    show(t, "K" * string(length(k14)), "all vessels within 2 spacings of (3,0)", blockset(g, k14); focus = f)
    if name == "default"
        println(" between 43 and 55 blocked, centred; and one-sided between 28 and 33:")
        show(t, "C49a", "rings 0-3 + 12 of ring 4 blocked; open: the 6 corners and 6 mid-edges of ring 4", allbut([R4corner; R4mid]))
        show(t, "C49b", "rings 0-3 + corners and mid-edges of ring 4 blocked; open: the other 12 of ring 4", allbut(R4other))
        show(t, "C55m", "open: only the 6 mid-edge vessels of ring 4", allbut(R4mid))
        show(t, "C52", "open: 9 adjacent vessels of ring 4", allbut(sort(R4, by = k -> atan(g.vy[k] - g.vy[1], g.vx[k] - g.vx[1]))[1:9]))
        for m in 1:4
            show(t, "E3+" * string(m), string("x > +0.25 spacings blocked, plus ", m, " of the centre column"), blockset(g, [findall(side(0.25)); column[1:m]]))
        end
        show(t, "R3o", "open: only ring 3 (18 vessels)", allbut(R3))
        show(t, "R2o", "open: only ring 2 (12 vessels)", allbut(R2))
        show(t, "R2c", "open: only the 6 corners of ring 2", allbut(R2corner))
        show(t, "T3", "open: only 3 vessels of ring 2, 120 degrees apart", allbut(R2corner[1:2:5]))
    end
end
@printf("extra: %d solves, %.1f s in the solver, %.1f s in all\n", w.nsolve, w.tsolve, time() - T0)
