# The same discrete model as o2solver.jl, arranged for many solves on one geometry:
# every cell of the tissue domain is an unknown (cells inside an open vessel get the trivial equation
# P = P_blood), so the matrix has one sparsity pattern for every set of blocked vessels and the
# symbolic Cholesky analysis is done once. Newton from a sub-solution (zero, or the solution for a
# superset of blocked vessels), as before.
include(joinpath(@__DIR__, "o2solver.jl"))

mutable struct Work
    g::Geom
    n::Int
    ci::Vector{Int}; cj::Vector{Int}            # grid position of each unknown
    nb::Matrix{Int}                              # 4 neighbours of each unknown (0 = outside the tissue)
    slot_diag::Vector{Int}                       # position of the diagonal entry in nzval
    slot_off::Matrix{Int}                        # position of entry (row nb[p,d], column p)
    A::SparseMatrixCSC{Float64,Int}
    lum::Vector{Int}                             # vessel covering the cell, 0 for tissue
    own::Vector{Int}
    nt::Vector{Int}                              # tissue cells per territory
    scored::Vector{Int}                          # unknowns that are scored tissue
    dist::Matrix{Float32}                        # distance (um) from each scored tissue cell to each vessel centre
    F::Any
    nsolve::Int
    tsolve::Float64
end

function Work(g::Geom)
    nx, ny = g.nx, g.ny
    idx = zeros(Int, nx, ny)
    n = 0
    for j in 1:ny, i in 1:nx
        g.domain[i, j] && (n += 1; idx[i, j] = n)
    end
    ci = zeros(Int, n); cj = zeros(Int, n)
    for j in 1:ny, i in 1:nx
        p = idx[i, j]; p == 0 && continue
        ci[p] = i; cj[p] = j
    end
    nb = zeros(Int, n, 4)
    I = Int[]; J = Int[]
    ediag = zeros(Int, n); eoff = zeros(Int, n, 4)
    for p in 1:n
        i = ci[p]; j = cj[p]
        push!(I, p); push!(J, p); ediag[p] = length(I)
        for (d, (di, dj)) in enumerate(((-1, 0), (1, 0), (0, -1), (0, 1)))
            ii = i + di; jj = j + dj
            (1 <= ii <= nx && 1 <= jj <= ny) || continue
            q = idx[ii, jj]; q == 0 && continue
            nb[p, d] = q
            push!(I, q); push!(J, p); eoff[p, d] = length(I)
        end
    end
    A = sparse(I, J, collect(1.0:length(I)), n, n)
    slot = zeros(Int, length(I))
    for s in 1:length(A.nzval)
        slot[round(Int, A.nzval[s])] = s
    end
    slot_diag = slot[ediag]
    slot_off = zeros(Int, n, 4)
    for p in 1:n, d in 1:4
        eoff[p, d] != 0 && (slot_off[p, d] = slot[eoff[p, d]])
    end
    lum = [g.lumen[ci[p], cj[p]] for p in 1:n]
    own = [g.owner[ci[p], cj[p]] for p in 1:n]
    nv = length(g.vx)
    nt = zeros(Int, nv)
    for p in 1:n
        lum[p] == 0 && (nt[own[p]] += 1)
    end
    scored = [p for p in 1:n if lum[p] == 0 && g.inner[own[p]]]
    dist = zeros(Float32, length(scored), nv)
    for (r, p) in enumerate(scored), k in 1:nv
        dist[r, k] = hypot((ci[p] - 0.5) * g.h - g.vx[k], (cj[p] - 0.5) * g.h - g.vy[k]) / um
    end
    Work(g, n, ci, cj, nb, slot_diag, slot_off, A, lum, own, nt, scored, dist, nothing, 0, 0.0)
end

struct Result
    P::Vector{Float64}
    iterations::Int
    factorisations::Int
    balance::Float64
    necrotic::Float64
    hypoxic::Float64
    nbelow::Int                 # scored tissue cells below P_hypoxia
    nnec::Int                   # scored tissue cells below P_necrosis
    territory::Vector{Float64}
    terr_min::Vector{Float64}   # lowest P in each territory
    stray::Int
    pmin_scored::Float64
    seconds::Float64
end

function solve!(w::Work, t::Tissue, blocked::AbstractVector{Bool}; P0 = nothing, tol = 1e-9, maxit = 100)
    t0 = time()
    g = w.g; n = w.n; nv = length(g.vx)
    nz = w.A.nzval
    src = [w.lum[p] != 0 && !blocked[w.lum[p]] for p in 1:n]
    c = t.M0 / t.K * g.h^2
    b = zeros(n); adiag = zeros(n)
    tis = [w.lum[p] == 0 ? 1.0 : 0.0 for p in 1:n]
    @inbounds for p in 1:n
        if src[p]
            adiag[p] = 1.0; b[p] = t.Pb
            for d in 1:4
                w.slot_off[p, d] != 0 && (nz[w.slot_off[p, d]] = 0.0)
            end
        else
            dg = 0.0
            for d in 1:4
                q = w.nb[p, d]; q == 0 && continue
                if src[q]
                    dg += 2.0; b[p] += 2.0 * t.Pb
                    nz[w.slot_off[p, d]] = 0.0
                else
                    dg += 1.0
                    nz[w.slot_off[p, d]] = -1.0
                end
            end
            adiag[p] = dg
        end
    end
    P = zeros(n)
    if P0 !== nothing
        @inbounds for p in 1:n
            P[p] = min(P0[p], t.Pb)
        end
    end
    @inbounds for p in 1:n
        src[p] && (P[p] = t.Pb)
    end
    its = 0; nfac = 0
    G = zeros(n)
    if any(src)
        chord = false; prevstep = Inf
        while its < maxit
            its += 1
            @inbounds for p in 1:n
                nz[w.slot_diag[p]] = adiag[p]
            end
            mul!(G, w.A, P)
            @inbounds for p in 1:n
                G[p] += c * tis[p] * P[p] / (P[p] + t.Pm) - b[p]
            end
            if !chord
                # a Newton step: new Jacobian, new numeric factorisation
                @inbounds for p in 1:n
                    nz[w.slot_diag[p]] = adiag[p] + c * tis[p] * t.Pm / (P[p] + t.Pm)^2
                end
                if w.F === nothing
                    w.F = cholesky(Symmetric(w.A))
                else
                    cholesky!(w.F, Symmetric(w.A))
                end
                nfac += 1
            end
            d = w.F \ G
            step = 0.0
            @inbounds for p in 1:n
                P[p] -= d[p]
                P[p] < 0 && (P[p] = 0.0)
                abs(d[p]) > step && (step = abs(d[p]))
            end
            step < tol && break
            # once the steps are small, keep the last factorisation (chord steps); go back to a
            # Newton step if a chord step does not shrink the correction at least tenfold
            chord = chord ? step < 0.1 * prevstep : step < 1e-2
            prevstep = step
        end
    end
    # balance of the final field
    @inbounds for p in 1:n
        nz[w.slot_diag[p]] = adiag[p]
    end
    mul!(G, w.A, P)
    bal = 0.0
    @inbounds for p in 1:n
        r = abs(G[p] + c * tis[p] * P[p] / (P[p] + t.Pm) - b[p])
        r > bal && (bal = r)
    end
    nn = zeros(Int, nv); nh = zeros(Int, nv); tmin = fill(Inf, nv)
    @inbounds for p in 1:n
        w.lum[p] == 0 || continue
        k = w.own[p]; v = P[p]
        if v < t.Pnec
            nn[k] += 1
        elseif v < t.Phyp
            nh[k] += 1
        end
        v < tmin[k] && (tmin[k] = v)
    end
    sn = sum(nn[g.inner]); sh = sum(nh[g.inner]); st = sum(w.nt[g.inner])
    sec = time() - t0
    w.nsolve += 1; w.tsolve += sec
    Result(P, its, nfac, bal, sn / st, sh / st, sn + sh, sn, nn ./ w.nt, tmin, sum(nn[.!BitVector(blocked)]),
           minimum(tmin[g.inner]), sec)
end

"Largest distance (um) from a scored tissue cell to its nearest open vessel centre."
function farthest(w::Work, blocked::AbstractVector{Bool})
    openk = [k for k in 1:length(blocked) if !blocked[k]]
    isempty(openk) && return Inf
    worst = 0.0f0
    @inbounds for r in 1:size(w.dist, 1)
        m = Inf32
        for k in openk
            w.dist[r, k] < m && (m = w.dist[r, k])
        end
        m > worst && (worst = m)
    end
    Float64(worst)
end
