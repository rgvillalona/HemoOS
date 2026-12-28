include(joinpath(@__DIR__, "o2solver.jl"))
t00 = time()
for name in ("default", "measured")
    t = tissue_named(name)
    rk = krogh_radius(t)
    rs, _, _ = solo_reach(t)
    rh, _, _ = solo_reach(t; level = t.Phyp)
    @printf("%s: zero-order Krogh radius %.2f um; lone vessel in endless MM tissue: P = 0.7 at %.2f um, P = 7 at %.2f um\n",
            name, rk / um, rs / um, rh / um)
end
g = build_geom(78um)
@printf("geometry 78 um: half %.1f um, %d x %d cells, %d in the domain, %d vessels, %d inner, build %.2f s\n",
        g.half / um, g.nx, g.ny, count(g.domain), length(g.vx), count(g.inner), time() - t00)
for name in ("default", "measured")
    t = tissue_named(name)
    s = solve(t, g, falses(61))
    @printf("%s all open: %d Newton steps, last step %.1e, necrotic %.2f%%, hypoxic %.2f%%, Pmin scored %.3f, %.2f s\n",
            name, s.iterations, s.residual, 100 * s.necrotic, 100 * s.hypoxic, s.pmin_scored, s.seconds)
    bl = blockset(g, [1; g.nbrs[1]])
    s = solve(t, g, bl)
    @printf("%s centre+6 blocked: %d Newton steps, last step %.1e, necrotic %.2f%%, hypoxic %.2f%%, centre territory %.2f%%, Pmin scored %.3f, %.2f s\n",
            name, s.iterations, s.residual, 100 * s.necrotic, 100 * s.hypoxic, 100 * s.territory[1], s.pmin_scored, s.seconds)
    bl = trues(61); bl[1] = false
    s = solve(t, g, bl)
    @printf("%s only the centre open: %d Newton steps, last step %.1e, necrotic %.2f%%, hypoxic %.2f%%, Pmin scored %.3f, %.2f s\n",
            name, s.iterations, s.residual, 100 * s.necrotic, 100 * s.hypoxic, s.pmin_scored, s.seconds)
end
@printf("total %.1f s\n", time() - t00)
