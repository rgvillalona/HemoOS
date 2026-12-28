# Hand-chosen sets of blocked vessels at 78 um spacing (61 vessels, grid 2 um), both oxygen sets.
# For each: necrotic share of the centre vessel's territory, of the scored tissue, hypoxic share,
# and the lowest oxygen tension in the scored tissue.
include(joinpath(@__DIR__, "o2solver.jl"))
BLAS.set_num_threads(1)
const T0 = time()
spacing_um = length(ARGS) >= 1 ? parse(Float64, ARGS[1]) : 78.0
h_um = length(ARGS) >= 2 ? parse(Float64, ARGS[2]) : 2.0
only = length(ARGS) >= 3 ? split(ARGS[3], ",") : String[]
g = build_geom(spacing_um * um; h = h_um * um)
nv = length(g.vx)
@printf("geometry %.0f um, grid %.1f um: half %.1f um, %d x %d cells, %d in the domain, %d vessels, %d inner; scored tissue cells %d (%.1f s)\n",
        spacing_um, h_um, g.half / um, g.nx, g.ny, count(g.domain), nv, count(g.inner),
        count(g.domain[i, j] && g.lumen[i, j] == 0 && g.inner[g.owner[i, j]] for i in 1:g.nx, j in 1:g.ny), time() - T0)
V(a, b) = vessel_at(g, a, b)
ringk(d) = [k for k in 1:nv if g.ring[k] == d]
dist(k) = hypot(g.vx[k] - g.vx[1], g.vy[k] - g.vy[1]) / g.spacing
R1 = [V(a, b) for (a, b) in RING1]
# ring 2 in order round the hexagon, starting with the corner on the +x axis
R2 = [V(a, b) for (a, b) in ((2, 0), (1, 1), (0, 2), (-1, 2), (-2, 2), (-2, 1), (-2, 0), (-1, -1), (0, -2), (1, -2), (2, -2), (2, -1))]
R2edge = R2[2:2:end]; R2corner = R2[1:2:end]
R3 = ringk(3); R3corner = [k for k in R3 if dist(k) > 2.9]; R3edge = [k for k in R3 if dist(k) <= 2.9]
R4 = ringk(4); R4corner = [k for k in R4 if dist(k) > 3.9]; R4mid = [k for k in R4 if dist(k) < 3.5]; R4other = setdiff(R4, R4corner, R4mid)
allbut(open) = (bl = trues(nv); foreach(k -> bl[k] = false, open); bl)
side(thresh) = blockset(g, [k for k in 1:nv if (g.vx[k] - g.vx[1]) / g.spacing > thresh])

configs = Tuple{String,String,BitVector}[
    ("A0", "every vessel open", falses(nv)),
    ("A1", "centre alone", blockset(g, [1])),
    ("A2", "centre + 1 neighbour", blockset(g, [1; R1[1:1]])),
    ("A3", "centre + 2 adjacent neighbours (triangle)", blockset(g, [1; R1[1:2]])),
    ("A4", "centre + 3 adjacent neighbours", blockset(g, [1; R1[1:3]])),
    ("A5", "centre + 4 adjacent neighbours", blockset(g, [1; R1[1:4]])),
    ("A6", "centre + 5 neighbours", blockset(g, [1; R1[1:5]])),
    ("A7", "centre + all 6 neighbours (7)", blockset(g, [1; R1])),
    ("B8e", "7 + 1 of ring 2 (edge type, 135 um)", blockset(g, [1; R1; R2[2:2]])),
    ("B8c", "7 + 1 of ring 2 (corner type, 156 um)", blockset(g, [1; R1; R2[1:1]])),
    ("B9", "7 + 2 adjacent of ring 2", blockset(g, [1; R1; R2[1:2]])),
    ("B10", "7 + 3 adjacent of ring 2", blockset(g, [1; R1; R2[1:3]])),
    ("B11", "7 + 4 adjacent of ring 2", blockset(g, [1; R1; R2[1:4]])),
    ("B12", "7 + 5 adjacent of ring 2", blockset(g, [1; R1; R2[1:5]])),
    ("B13h", "7 + 6 adjacent of ring 2 (half of it)", blockset(g, [1; R1; R2[1:6]])),
    ("B13e", "7 + the 6 edge-type of ring 2 (all within 135 um)", blockset(g, [1; R1; R2edge])),
    ("B13c", "7 + the 6 corner-type of ring 2", blockset(g, [1; R1; R2corner])),
    ("B16", "7 + 9 adjacent of ring 2", blockset(g, [1; R1; R2[1:9]])),
    ("B18", "7 + 11 of ring 2 (one open)", blockset(g, [1; R1; R2[1:11]])),
    ("C19", "centre + rings 1-2 (all 19 scored), rings 3-4 open", blockset(g, [1; R1; R2])),
    ("C25", "19 + the 6 corners of ring 3", blockset(g, [1; R1; R2; R3corner])),
    ("C28", "19 + 9 adjacent of ring 3", blockset(g, [1; R1; R2; sort(R3, by = k -> atan(g.vy[k] - g.vy[1], g.vx[k] - g.vx[1]))[1:9]])),
    ("C31", "19 + the 12 edge-type of ring 3", blockset(g, [1; R1; R2; R3edge])),
    ("C37", "centre + rings 1-3 (37), ring 4 open", blockset(g, [1; R1; R2; R3])),
    ("C43", "37 + the 6 mid-edge of ring 4", blockset(g, [1; R1; R2; R3; R4mid])),
    ("C55", "all but the 6 corners of ring 4", allbut(R4corner)),
    ("C36", "rings 1-3 blocked, centre and ring 4 open", blockset(g, [R1; R2; R3])),
    ("D60", "only the centre open (60 blocked)", allbut([1])),
    ("D6", "centre blocked, its 6 neighbours open, all else blocked", allbut(R1)),
    ("D5", "all blocked but 5 neighbours of the centre", allbut(R1[1:5])),
    ("D4", "all blocked but 4 adjacent neighbours of the centre", allbut(R1[1:4])),
    ("D3", "all blocked but 3 adjacent neighbours of the centre", allbut(R1[1:3])),
    ("D2", "all blocked but 2 adjacent neighbours of the centre", allbut(R1[1:2])),
    ("D2o", "all blocked but 2 opposite neighbours of the centre", allbut([R1[1], R1[4]])),
    ("D1", "all blocked but 1 neighbour of the centre", allbut(R1[1:1])),
    ("E1", "one side blocked: x > +1.25 spacings", side(1.25)),
    ("E2", "one side blocked: x > +0.75 spacings", side(0.75)),
    ("E3", "one side blocked: x > +0.25 spacings", side(0.25)),
    ("E4", "one side blocked: x > -0.25 spacings", side(-0.25)),
    ("E5", "one side blocked: x > -0.75 spacings", side(-0.75)),
    ("E6", "one side blocked: x > -1.25 spacings", side(-1.25)),
]
isempty(only) || (configs = [c for c in configs if c[1] in only])

open(joinpath(@__DIR__, @sprintf("configs_%d_h%.0f.csv", round(Int, spacing_um), h_um)), "w") do io
    println(io, "oxygen,id,label,blocked_of_61,blocked_of_19,centre_territory_necrotic_pct,max_inner_territory_necrotic_pct,scored_necrotic_pct,scored_hypoxic_pct,pmin_scored_mmHg,pmin_all_mmHg,stray_cells,newton_steps,balance,seconds")
    for name in ("default", "measured")
        t = tissue_named(name)
        println(uppercase(name), " oxygen set, ", spacing_um, " um spacing, grid ", h_um, " um")
        println("  id    blocked(61/19)  centre-terr%  max-inner-terr%  scored-nec%  scored-hyp%   Pmin-scored  Pmin-all  stray  label")
        nsol = 0; tsol = 0.0
        for (id, label, bl) in configs
            s = solve(t, g, bl)
            nsol += 1; tsol += s.seconds
            mx = maximum(s.territory[k] for k in 1:nv if g.inner[k])
            @printf("  %-5s %2d / %2d        %8.3f      %8.3f       %8.3f     %8.3f     %8.3f   %8.3f  %5d  %s\n",
                    id, count(bl), count(bl .& g.inner), 100 * s.territory[1], 100 * mx, 100 * s.necrotic, 100 * s.hypoxic, s.pmin_scored, s.pmin_all, s.stray, label)
            @printf(io, "%s,%s,%s,%d,%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%d,%d,%.2e,%.2f\n", name, id, label, count(bl), count(bl .& g.inner),
                    100 * s.territory[1], 100 * mx, 100 * s.necrotic, 100 * s.hypoxic, s.pmin_scored, s.pmin_all, s.stray, s.iterations, s.balance, s.seconds)
        end
        @printf("  %d solves, %.1f s in the solver\n", nsol, tsol)
    end
end
@printf("total %.1f s\n", time() - T0)
