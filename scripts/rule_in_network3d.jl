# The rule in a mapped network: the tissue factor rule applied to every vessel of a three-dimensional network
# of tumor microvessels that was mapped in a living tumor, and the oxygen in the tissue around it.
#
#   julia --project=. -t 4 scripts/rule_in_network3d.jl ../GreensV4/Tumor1998/network.dat
#   julia --project=. -t 4 scripts/rule_in_network3d.jl ../GreensV4/Tumor1998/network.dat measured
#   julia --project=. -t 4 scripts/rule_in_network3d.jl ../GreensV4/Tumor1998/network.dat default 4         (cells of 4 um)
#   julia --project=. -t 4 scripts/rule_in_network3d.jl ../GreensV4/Tumor1998/network.dat default 8 quick   (a short trial:
#                                                             three TF lengths, the flows as written only)
#   julia --project=. -t 4 scripts/rule_in_network3d.jl ../GreensV4/Tumor1998/network.dat median=77         (one flow level:
#                                                             the flows scaled so that the median vessel has 77 1/s)
#
# The network file is NOT part of this repository. It is a `network.dat` in the format of T. W. Secomb's
# Green's function programs (github.com/secomb/GreensV4, free for non-commercial use with acknowledgement):
# the box, then every vessel segment (its two nodes, diameter and flow), the nodes (x, y, z) and the nodes
# where the network crosses the faces of the box. Two such files hold tumor networks: Tumor1998 (a rat
# mammary carcinoma, R3230Ac; Secomb et al. 1998) and Tumor_FaDu1012 (a human carcinoma grown in a mouse,
# FaDu; Pries et al. 2009). refs/network3d_prediction.md says where each comes from and what its flows are.
#
# What is done here is what scripts/rule_in_array.jl does, with the array replaced by the mapped network:
#
#   1. A vessel is the run of segments between two branch points. Its wall shear rate is 32 Q / (pi d^3)
#      along it (Poiseuille flow in a round vessel), from the flow and the diameters in the file.
#   2. For a given length of wall exposing tissue factor (TF), the same on every vessel, the vessel clots
#      if its shear rate is below the threshold of the Step 2 rule. Two forms of the rule: the abstract's
#      (a channel 20 um tall for every vessel) and the one of step 7 (the threshold scaled for the vessel's
#      own width).
#   3. A clotted vessel carries no blood. Neither does a vessel that the clots leave on no path between two
#      of the places where the network crosses the box: this is new with a network (the array of the
#      abstract "is not a flow network"). The flows in the vessels that still carry blood are NOT worked out
#      again, and the oxygen at their walls is left as it was.
#   4. Oxygen: the equations of Step 3 in three dimensions on cubic cells (2 um unless another size is
#      given), the lumen of every vessel that carries blood held at the wall pressure, no flux through the
#      faces of the box. Tissue below 0.7 mmHg is called necrotic, below 7 mmHg hypoxic, as in Step 3.
#
# The flows in the file are taken at two levels: as written, and times the factor in the SoluteParams.dat that
# lies beside the network file (the setting its authors ship with it). Every table is given at both.
#
# With "median=<1/s>" the flows are taken at one level instead: every flow of the file times the one number that
# puts the median wall shear rate of the vessels at the value given. 77 1/s is the shear rate of the abstract's
# array (the mean of its vessels; refs/network3d_median_prediction.md says what that choice does and does not
# mean). The flow level enters through the rule only: the oxygen at the wall of a vessel that carries blood is
# the same at every level. The files of such a run carry "_median<value>" in their names.
#
# Writes results/network3d_<name>[...].txt, .csv, _sets.csv and _vessels.csv, and figures: necrosis against the TF
# length and against the vessel length lost, the network seen from above on its oxygen map, and the network in its
# box. The cases drawn are every vessel open, and 350 um of TF with the abstract's rule at each flow level.
# The _vessels.csv repeats the geometry of the network file: like that file, it stays out of this repository.

using HemoOS

const OUT = joinpath(@__DIR__, "..", "results")
const FIG = joinpath(@__DIR__, "..", "figures")
mkpath(OUT); mkpath(FIG)
const LINES = String[]
const RESULTS = Bool[]
say(s...) = (line = string(s...); println(line); push!(LINES, line); flush(stdout))
check(label, ok) = (push!(RESULTS, ok); say((ok ? "PASS  " : "FAIL  ") * label))
const um = 1e-6
r1(x) = round(x, digits = 1)
r2(x) = round(x, digits = 2)
r3(x) = round(x, digits = 3)
avg(v) = sum(v) / length(v)
pct(a, b) = 100 * a / b
function quantile_of(v, q)                       # straight lines between the sorted values
    s = sort(v); n = length(s)
    n == 1 && return s[1]
    t = q * (n - 1) + 1; k = clamp(floor(Int, t), 1, n - 1)
    s[k] + (s[k + 1] - s[k]) * (t - k)
end

isempty(ARGS) && error("give the path to a network.dat file (see the top of this script)")
const NETFILE = ARGS[1]
isfile(NETFILE) || error("there is no file ", NETFILE)
# after the file: "quick" and "median=<1/s>" wherever they stand, and of the rest the oxygen values and then the cell size
const QUICK = "quick" in ARGS[2:end]
const MEDIAN_ARGS = filter(a -> startswith(a, "median="), ARGS[2:end])
const PLAIN = filter(a -> a != "quick" && !startswith(a, "median="), ARGS[2:end])
length(MEDIAN_ARGS) <= 1 || error("give one median wall shear rate, not ", length(MEDIAN_ARGS), ": ", join(MEDIAN_ARGS, " "))
length(PLAIN) <= 2 || error("these arguments are not understood: ", join(PLAIN[3:end], " "), " (a median wall shear rate is written in one piece, as median=77)")
const OXYGEN = length(PLAIN) >= 1 ? PLAIN[1] : "default"
OXYGEN in ("default", "measured") || error("the oxygen values must be \"default\" or \"measured\", not \"", OXYGEN, "\" (a median wall shear rate is written in one piece, as median=77)")
const H_UM = length(PLAIN) >= 2 ? something(tryparse(Float64, PLAIN[2]), NaN) : 2.0
H_UM > 0 && isfinite(H_UM) || error("the size of the cells (um) must be a positive number, not \"", PLAIN[2], "\"")
# the median wall shear rate asked for, 1/s; nothing when the flows are taken as the file and its factor give them
const MEDIAN_SHEAR = isempty(MEDIAN_ARGS) ? nothing : something(tryparse(Float64, MEDIAN_ARGS[1][8:end]), NaN)
MEDIAN_SHEAR === nothing || (MEDIAN_SHEAR > 0 && isfinite(MEDIAN_SHEAR)) || error("the median wall shear rate must be a positive number of 1/s, as in median=77, not \"", MEDIAN_ARGS[1], "\"")
num(x) = isinteger(x) ? string(Int(x)) : string(x)        # 77.0 is written 77
const NAME = replace(lowercase(basename(dirname(abspath(NETFILE)))), r"[^a-z0-9]+" => "_")
const TAG = string("network3d_", NAME, OXYGEN == "default" ? "" : "_measured", MEDIAN_SHEAR === nothing ? "" : string("_median", num(MEDIAN_SHEAR)),
                   H_UM == 2.0 ? "" : string("_h", H_UM), QUICK ? "_quick" : "")
# "measured": oxygen values measured in a rat carcinoma (Dewhirst 1992, 1994), as in scripts/rule_in_array.jl
const TISSUE = OXYGEN == "measured" ? OxygenTissue(P_blood = 26.0, M0 = 10.7 * 1.06e-3) : OxygenTissue()
const TF_LENGTHS = QUICK ? (100, 350, 600) : (100, 200, 250, 300, 350, 400, 500, 600)      # um of wall exposing TF
const h = H_UM * um
const TOL = 1e-5                # mmHg: the largest change of any cell in one sweep at which the solver stops
const MARGIN = 50um             # the strip left out along the four sides in the second count of the tissue

# ---------------------------------------------------------------------------------------
# reading the file
function read_network(path)
    L = [filter(isascii, l) for l in readlines(path)]
    nums(s) = [parse(Float64, m.match) for m in eachmatch(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?", s)]
    box = nums(L[2])[1:3] .* um
    is = findfirst(l -> occursin(r"total number of segments"i, l), L)
    is === nothing && error("no line with the total number of segments in ", path)
    ns = round(Int, nums(L[is])[1])
    srow = [split(L[is + 1 + k]) for k in 1:ns]
    inn = findnext(l -> occursin(r"number of nodes"i, l), L, is + 1 + ns)
    inn === nothing && error("no line with the number of nodes in ", path)
    nn = round(Int, nums(L[inn])[1])
    nrow = [split(L[inn + 1 + k]) for k in 1:nn]
    ib = findnext(l -> occursin(r"number of boundary"i, l), L, inn + 1 + nn)
    ib === nothing && error("no line with the number of boundary nodes in ", path)
    nb = round(Int, nums(L[ib])[1])
    brow = [split(L[ib + 1 + k]) for k in 1:nb]
    (title = String(strip(L[1])), box = box, flow_header = join(split(L[is + 1]), " "), srow = srow, nrow = nrow, brow = brow, counts = (ns, nn, nb))
end
# the factor on the flows in the SoluteParams.dat beside the network file, if there is one
function flow_factor(netfile)
    f = joinpath(dirname(abspath(netfile)), "SoluteParams.dat")
    isfile(f) || return nothing
    for l in readlines(f)
        l = filter(isascii, l)
        occursin(r"factor to vary flows"i, l) || continue
        m = match(r"^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)", l)
        m === nothing || return parse(Float64, m.captures[1])
    end
    nothing
end

# the runs of segments between branch points. A node ends a run when it is a boundary node or when the number
# of segments that meet there is not two.
function unbranched(nn, sa, sb, isend)
    inc = [Int[] for _ in 1:nn]
    for s in eachindex(sa)
        push!(inc[sa[s]], s); push!(inc[sb[s]], s)
    end
    vessel = zeros(Int, length(sa)); vsegs = Vector{Int}[]; va = Int[]; vb = Int[]
    function walk(s, start)
        chain = [s]; node = sa[s] == start ? sb[s] : sa[s]
        while !isend[node] && node != start
            nxt = inc[node][1] == chain[end] ? inc[node][2] : inc[node][1]
            push!(chain, nxt)
            node = sa[nxt] == node ? sb[nxt] : sa[nxt]
        end
        push!(vsegs, chain); push!(va, start); push!(vb, node)
        vessel[chain] .= length(vsegs)
    end
    for n in 1:nn, s in inc[n]
        isend[n] && vessel[s] == 0 && walk(s, n)
    end
    for s in eachindex(sa)                           # a closed ring that touches no branch point
        vessel[s] == 0 && walk(s, sa[s])
    end
    (vessel = vessel, vsegs = vsegs, va = va, vb = vb)
end

# Which vessels still carry blood when some are shut: those that lie on a path, through open vessels, between
# two different boundary nodes. Found from the blocks (two-connected parts) of the open network with one node
# added and joined to every boundary node: a vessel carries blood when its block holds one of the added joins.
function carries_blood(nn, va, vb, isopen, bnodes)
    nv = length(va); S = nn + 1
    ea = vcat(va, fill(S, length(bnodes))); eb = vcat(vb, bnodes)
    adj = [Tuple{Int,Int}[] for _ in 1:S]
    for e in eachindex(ea)
        (e > nv || isopen[e]) || continue
        ea[e] == eb[e] && continue                   # a ring from a node back to itself has no pressure across it
        push!(adj[ea[e]], (eb[e], e)); push!(adj[eb[e]], (ea[e], e))
    end
    disc = zeros(Int, S); low = zeros(Int, S); next = ones(Int, S)
    flow = falses(nv); stack = Int[]; t = 1
    disc[S] = low[S] = t
    path = [(S, 0)]
    while !isempty(path)
        u, pe = path[end]
        if next[u] <= length(adj[u])
            w, e = adj[u][next[u]]; next[u] += 1
            e == pe && continue
            if disc[w] == 0
                push!(stack, e); t += 1; disc[w] = low[w] = t
                push!(path, (w, e))
            elseif disc[w] < disc[u]
                push!(stack, e); low[u] = min(low[u], disc[w])
            end
        else
            pop!(path)
            isempty(path) && break
            p = path[end][1]
            low[p] = min(low[p], low[u])
            if low[u] >= disc[p]                     # the edges down to the one that led to u are one block
                block = Int[]
                while true
                    e = pop!(stack); push!(block, e)
                    e == pe && break
                end
                if length(block) >= 2 && any(>(nv), block)
                    for e in block
                        e <= nv && (flow[e] = true)
                    end
                end
            end
        end
    end
    flow
end

# the cells (linear indices) whose centre lies within r of the straight piece from a to b, and the cells the
# piece itself passes through (so that a vessel thinner than a cell is never lost)
function segment_lumen(dims, hh, a, b, r)
    nx, ny, nz = dims
    ux, uy, uz = b[1] - a[1], b[2] - a[2], b[3] - a[3]
    L2 = ux^2 + uy^2 + uz^2
    lin = LinearIndices(dims); out = Int[]
    lo(p, q) = floor(Int, (min(p, q) - r) / hh) + 1; hi(p, q) = ceil(Int, (max(p, q) + r) / hh)
    for k in clamp(lo(a[3], b[3]), 1, nz):clamp(hi(a[3], b[3]), 1, nz), j in clamp(lo(a[2], b[2]), 1, ny):clamp(hi(a[2], b[2]), 1, ny),
        i in clamp(lo(a[1], b[1]), 1, nx):clamp(hi(a[1], b[1]), 1, nx)
        x = (i - 0.5) * hh - a[1]; y = (j - 0.5) * hh - a[2]; z = (k - 0.5) * hh - a[3]
        t = L2 > 0 ? clamp((x * ux + y * uy + z * uz) / L2, 0.0, 1.0) : 0.0
        (x - t * ux)^2 + (y - t * uy)^2 + (z - t * uz)^2 <= r^2 && push!(out, lin[i, j, k])
    end
    steps = max(1, ceil(Int, 4 * sqrt(L2) / hh))
    for s in 0:steps
        t = s / steps
        i = floor(Int, (a[1] + t * ux) / hh) + 1; j = floor(Int, (a[2] + t * uy) / hh) + 1; k = floor(Int, (a[3] + t * uz) / hh) + 1
        (1 <= i <= nx && 1 <= j <= ny && 1 <= k <= nz) && push!(out, lin[i, j, k])
    end
    out
end

# what is read off one oxygen field: cells of tissue below the two levels (in the whole box and away from its
# four sides), the oxygen the cells use and the oxygen that enters through the vessel walls (they are equal in
# a solution), and for every column of cells the mean pressure and the share of its depth that is necrotic
function field_numbers(p::OxygenTissue, P::Array{Float64,3}, fixed::BitArray{3}, anylumen::BitArray{3}, inner_i::BitVector, inner_j::BitVector, hh::Float64)
    nx, ny, nz = size(P)
    acc = zeros(6, nz)
    Threads.@threads for k in 1:nz
        nec = 0; hyp = 0; neci = 0; hypi = 0; used = 0.0; given = 0.0
        @inbounds for j in 1:ny, i in 1:nx
            anylumen[i, j, k] && continue
            v = P[i, j, k]; isin = inner_i[i] && inner_j[j]
            if v < p.P_necrosis
                nec += 1; isin && (neci += 1)
            elseif v < p.P_hypoxia
                hyp += 1; isin && (hypi += 1)
            end
            used += consumption(p, v)
            i > 1 && fixed[i - 1, j, k] && (given += p.P_blood - v)
            i < nx && fixed[i + 1, j, k] && (given += p.P_blood - v)
            j > 1 && fixed[i, j - 1, k] && (given += p.P_blood - v)
            j < ny && fixed[i, j + 1, k] && (given += p.P_blood - v)
            k > 1 && fixed[i, j, k - 1] && (given += p.P_blood - v)
            k < nz && fixed[i, j, k + 1] && (given += p.P_blood - v)
        end
        acc[1, k] = nec; acc[2, k] = hyp; acc[3, k] = neci; acc[4, k] = hypi; acc[5, k] = used; acc[6, k] = given
    end
    s = vec(sum(acc, dims = 2))
    (necrotic = s[1], hypoxic = s[2], necrotic_inner = s[3], hypoxic_inner = s[4], used = s[5] * hh^3, given = 2 * krogh_coefficient(p) * hh * s[6])
end
function column_numbers(p::OxygenTissue, P::Array{Float64,3}, anylumen::BitArray{3}, block::Int)
    nx, ny, nz = size(P)
    bx, by = cld(nx, block), cld(ny, block)
    total = zeros(bx, by); cells = zeros(Int, bx, by); nec = zeros(Int, bx, by)
    @inbounds for k in 1:nz, j in 1:ny, i in 1:nx
        anylumen[i, j, k] && continue
        I = div(i - 1, block) + 1; J = div(j - 1, block) + 1
        total[I, J] += P[i, j, k]; cells[I, J] += 1; P[i, j, k] < p.P_necrosis && (nec[I, J] += 1)
    end
    (mean = [cells[I, J] > 0 ? total[I, J] / cells[I, J] : NaN for I in 1:bx, J in 1:by],
     necrotic = [cells[I, J] > 0 ? nec[I, J] / cells[I, J] : 0.0 for I in 1:bx, J in 1:by])
end

# ---------------------------------------------------------------------------------------
say("HemoOS: the clotting rule applied to every vessel of a mapped three-dimensional tumor network")
println("(running on ", Threads.nthreads(), " threads)")
const NET = read_network(NETFILE)
say("network file: ", basename(dirname(abspath(NETFILE))), "/", basename(NETFILE), ", \"", NET.title, "\"")
say("oxygen: ", OXYGEN == "measured" ? "values measured in a rat carcinoma, " : "default values, ", TISSUE.P_blood, " mmHg at the wall of a vessel that carries blood, ",
    round(TISSUE.M0 / TISSUE.alpha, digits = 1), " mmHg/s consumed", OXYGEN == "measured" ? " (Dewhirst 1992, 1994)" : "", "; cubic cells of ", H_UM, " um")
say("")

# --- 1. the network
const NODE_ID = Dict(parse(Int, r[1]) => k for (k, r) in enumerate(NET.nrow))
const PX = [parse(Float64, r[2]) * um for r in NET.nrow]
const PY = [parse(Float64, r[3]) * um for r in NET.nrow]
const PZ = [parse(Float64, r[4]) * um for r in NET.nrow]
const NN = length(PX)
const USED = [parse(Int, r[2]) in (4, 5) for r in NET.srow]          # the segment types that carry flow in Secomb's programs
const SROW = NET.srow[USED]
const SA = [NODE_ID[parse(Int, r[3])] for r in SROW]
const SB = [NODE_ID[parse(Int, r[4])] for r in SROW]
const SD = [parse(Float64, r[5]) * um for r in SROW]                  # diameter, m
const SQ = [parse(Float64, r[6]) for r in SROW]                       # flow as written, from the first node to the second
const NS = length(SA)
const SL = [sqrt((PX[SA[s]] - PX[SB[s]])^2 + (PY[SA[s]] - PY[SB[s]])^2 + (PZ[SA[s]] - PZ[SB[s]])^2) for s in 1:NS]
const BNODE = [NODE_ID[parse(Int, r[1])] for r in NET.brow]
const ISB = let b = falses(NN)
    b[BNODE] .= true
    b
end
const DEG = let d = zeros(Int, NN)
    for s in 1:NS
        d[SA[s]] += 1; d[SB[s]] += 1
    end
    d
end
const CH = unbranched(NN, SA, SB, BitVector([ISB[n] || DEG[n] != 2 for n in 1:NN]))
const NV = length(CH.vsegs)
const VLEN = [sum(SL[c]) for c in CH.vsegs]
const VDIAM = [sum(SL[c] .* SD[c]) / sum(SL[c]) for c in CH.vsegs]                      # mean along the vessel
# wall shear rate with the flow as written taken as nl/min: 32 Q / (pi d^3), Q in m^3/s
shear_of(q, d) = 32 * (abs(q) * 1e-12 / 60) / (pi * d^3)
const SSHEAR = [shear_of(SQ[s], SD[s]) for s in 1:NS]
const VSHEAR = [sum(SL[c] .* SSHEAR[c]) / sum(SL[c]) for c in CH.vsegs]                 # mean along the vessel
const VSHEAR_LOW = [minimum(SSHEAR[c]) for c in CH.vsegs]                               # its slowest segment
const VFLOW_SPREAD = maximum(c -> (q = abs.(SQ[c]); (maximum(q) - minimum(q)) / maximum(q)), CH.vsegs)
const BOX = NET.box
const TOTLEN = sum(SL)
# flow into the box: through the boundary nodes at which the segment's flow points inwards
const INFLOW = sum(abs(SQ[s]) for s in 1:NS if (ISB[SA[s]] && SQ[s] > 0) || (ISB[SB[s]] && SQ[s] < 0); init = 0.0)
const OUTFLOW = sum(abs(SQ[s]) for s in 1:NS if (ISB[SA[s]] && SQ[s] < 0) || (ISB[SB[s]] && SQ[s] > 0); init = 0.0)
const IMBALANCE = let net = zeros(NN), thru = zeros(NN)
    for s in 1:NS
        net[SA[s]] -= SQ[s]; net[SB[s]] += SQ[s]; thru[SA[s]] += abs(SQ[s]); thru[SB[s]] += abs(SQ[s])
    end
    maximum(n -> ISB[n] || thru[n] == 0 ? 0.0 : abs(net[n]) / (thru[n] / 2), 1:NN)
end
const FACTOR = flow_factor(NETFILE)
const WRITTEN = (fac = 1.0, key = "written", label = "the flows as written in the file")
# The flow levels of the tables. With "median=...": one level, the flows times the number that puts the median wall shear
# rate of the vessels at the value asked for. Without it: the flows as written and, unless the run is a quick one, times the
# factor of the file.
const LEVELS = if MEDIAN_SHEAR === nothing
    let l = Any[WRITTEN]
        (FACTOR === nothing || FACTOR == 1.0 || QUICK) ||
            push!(l, (fac = FACTOR, key = "factor", label = string("the flows times ", FACTOR, ", the factor in the SoluteParams.dat beside the file")))
        l
    end
else
    let fac = MEDIAN_SHEAR / quantile_of(VSHEAR, 0.5)
        Any[(fac = fac, key = string("median", num(MEDIAN_SHEAR)),
             label = string("the flows times ", round(fac, sigdigits = 4), ", which puts the median wall shear rate of the vessels at ", num(MEDIAN_SHEAR), " 1/s"))]
    end
end
# how a flow level is named in the title of a figure
in_title(lv; long = true) = MEDIAN_SHEAR === nothing ? string(r1(lv.fac * INFLOW), " nl/min", long ? " into the box" : "") : string("median shear rate ", num(MEDIAN_SHEAR), " 1/s")
const VOLUME = BOX[1] * BOX[2] * BOX[3]
const DENSITY = TOTLEN / VOLUME                                                           # m of vessel per m^3

say("Part 1. The network")
say("  box ", r1(BOX[1] / um), " by ", r1(BOX[2] / um), " by ", r1(BOX[3] / um), " um (", r3(VOLUME * 1e9), " mm^3); ", NS, " segments, ", NN, " nodes, ", length(BNODE),
    " of them where the network crosses the box; depth of the nodes ", r1(minimum(PZ) / um), " to ", r1(maximum(PZ) / um), " um")
say("  ", NV, " vessels (runs of segments between branch points): length ", r1(quantile_of(VLEN, 0.5) / um), " um at the median (", r1(minimum(VLEN) / um), " to ", r1(maximum(VLEN) / um),
    "), ", r1(pct(count(<(100um), VLEN), NV)), "% of them shorter than 100 um and ", r1(pct(count(>(350um), VLEN), NV)), "% longer than 350 um")
say("  vessel length ", r2(TOTLEN * 1e3), " mm, ", r1(DENSITY * 1e-6), " mm per mm^3: as dense as straight parallel vessels ", r1(1 / sqrt(sqrt(3) / 2 * DENSITY) / um),
    " um apart on a triangular lattice; blood is ", r1(pct(sum(pi .* SD .^ 2 ./ 4 .* SL), VOLUME)), "% of the box")
say("  diameter of the segments: ", r2(quantile_of(SD, 0.5) / um), " um at the median (", r1(minimum(SD) / um), " to ", r1(maximum(SD) / um), "); ",
    r1(pct(sum(SL[SD .< 8um]), TOTLEN)), "% of the length is thinner than 8 um and ", r1(pct(sum(SL[SD .> 40um]), TOTLEN)), "% wider than 40 um")
say("  flow column of the file: \"", NET.flow_header, "\"; into the box ", r2(INFLOW), " and out of it ", r2(OUTFLOW), " as written")
for lv in (MEDIAN_SHEAR === nothing ? LEVELS : vcat(Any[WRITTEN], LEVELS))      # with a median asked for, the flows as written are shown beside it
    g = lv.fac .* VSHEAR
    say("  at ", lv.label, ": ", r2(lv.fac * INFLOW), " nl/min into the box (", r2(lv.fac * INFLOW / (VOLUME * 1e9) * 1e-3), " ml per ml of box a minute); wall shear rate of the vessels ",
        r1(quantile_of(g, 0.5)), " 1/s at the median (", r1(quantile_of(g, 0.1)), " at the tenth, ", r1(quantile_of(g, 0.9)), " at the ninetieth percentile; ", r1(minimum(g)), " to ", r1(maximum(g)), ")")
end
check("the file is read whole: as many segments, nodes and boundary nodes as its own counts say, every segment of a type that carries flow",
      (NET.counts[1], NET.counts[2], NET.counts[3]) == (length(NET.srow), NN, length(BNODE)) && all(USED))
check("every node lies in the box and every boundary node ends one segment",
      all(n -> -1e-9 <= PX[n] <= BOX[1] + 1e-9 && -1e-9 <= PY[n] <= BOX[2] + 1e-9 && -1e-9 <= PZ[n] <= BOX[3] + 1e-9, 1:NN) && all(n -> DEG[n] == 1, BNODE))
check(string("flow is conserved at every branch point of the file (largest imbalance ", r3(100 * IMBALANCE), "% of the flow through the node; within 0.5%) and along every vessel (within 0.5%)"),
      IMBALANCE <= 0.005 && VFLOW_SPREAD <= 0.005)
check("with no clot every vessel lies on a path between two boundary nodes, as its flow in the file says",
      all(carries_blood(NN, CH.va, CH.vb, trues(NV), BNODE)) && all(!=(0.0), SQ))
say("")

# --- 2. the rule
# thresholds as the abstract gives them (expected/step3_array.txt) and the width factors of step 7 (expected/step7.txt)
const RULE20 = rule_from_table([100, 200, 400, 800] .* um, [19.4, 37.0, 71.7, 140.1])
const RULEW = rule_with_width(RULE20, [8, 10, 14, 20, 28, 40] .* um, [2.4, 1.804, 1.258, 1.0, 0.905, 0.851])
say("Part 2. The rule")
say("  a vessel 20 um wide: coagulation starts below 19.4 1/s with 100 um of TF, 37.0 with 200, 71.7 with 400, 140.1 with 800 (the abstract's rule; straight lines between)")
say("  another width: that threshold times 2.4 (8 um), 1.804 (10), 1.258 (14), 1.0 (20), 0.905 (28), 0.851 (40), straight lines between and the end values beyond (step 7)")
say("  a clotted vessel carries no blood, and neither does a vessel the clots leave on no path between two boundary nodes; the other flows are not worked out again")
# rule = :abstract (20 um for every vessel) or :width (the vessel's own); capped: TF no longer than the vessel itself
threshold_of(L, v, rule; capped = false) = (Leff = capped ? min(L * um, VLEN[v]) : L * um; rule == :width ? RULEW(Leff, VDIAM[v]) : RULE20(Leff))
clotted_set(fac, L, rule; capped = false, lowest = false) = BitVector([fac * (lowest ? VSHEAR_LOW[v] : VSHEAR[v]) < threshold_of(L, v, rule; capped = capped) for v in 1:NV])
say("")

# --- 3. the grid, and the lumen of every vessel on it
const DIMS = (ceil(Int, BOX[1] / h - 1e-9), ceil(Int, BOX[2] / h - 1e-9), ceil(Int, BOX[3] / h - 1e-9))
const LUMEN = [unique!(sort!(reduce(vcat, [segment_lumen(DIMS, h, (PX[SA[s]], PY[SA[s]], PZ[SA[s]]), (PX[SB[s]], PY[SB[s]], PZ[SB[s]]), SD[s] / 2) for s in c]))) for c in CH.vsegs]
const ANYLUMEN = let m = falses(DIMS)
    for v in 1:NV
        m[LUMEN[v]] .= true
    end
    m
end
const NTISSUE = count(!, ANYLUMEN)
const INNER_I = BitVector([MARGIN < (i - 0.5) * h < BOX[1] - MARGIN for i in 1:DIMS[1]])
const INNER_J = BitVector([MARGIN < (j - 0.5) * h < BOX[2] - MARGIN for j in 1:DIMS[2]])
const NINNER = count(!ANYLUMEN[i, j, k] for i in findall(INNER_I), j in findall(INNER_J), k in 1:DIMS[3])
say("Part 3. The oxygen grid")
say("  ", DIMS[1], " x ", DIMS[2], " x ", DIMS[3], " cubic cells of ", H_UM, " um (", r2(prod(DIMS) / 1e6), " million); the lumens take ", r2(pct(count(ANYLUMEN), prod(DIMS))),
    "% of them (the vessels as cylinders: ", r2(pct(sum(pi .* SD .^ 2 ./ 4 .* SL), VOLUME)), "% of the box)")
# one straight vessel alone on this grid against the one-dimensional solution (the radius at which the tissue falls to the necrosis level)
function alone(rc, corner)
    rr, PP = radial_profile(TISSUE; Rc = rc, Rt = 800e-6, n = 8000)
    k = findfirst(<(TISSUE.P_necrosis), PP)
    k === nothing && return (grid = NaN, exact = NaN)
    R = rr[k]; half = ceil(Int, 2 * R / h); n = corner ? 2half : 2half + 1
    c = n * h / 2                                    # the middle of a cell when n is odd, the corner of four cells when even
    fixed = falses(n, n, 3); fixed[segment_lumen((n, n, 3), h, (c, c, 0.0), (c, c, 3h), rc)] .= true
    f = oxygen_field_3d(TISSUE, fixed; h = h, tol = 1e-8)
    (grid = sqrt(count(>=(TISSUE.P_necrosis), f.P[:, :, 2]) * h^2 / pi), exact = R)
end
const ALONE = [(d = d, corner = c, a = alone(d / 2, c)) for d in (minimum(SD), quantile_of(SD, 0.5), 20um) for c in (false, true)]
for d in unique(a.d for a in ALONE)
    a = [x for x in ALONE if x.d == d]
    say("  one straight vessel ", r2(d / um), " um wide, alone: tissue stays above ", TISSUE.P_necrosis, " mmHg out to ", r1(a[1].a.exact / um), " um from its centre line in one dimension; on this grid ",
        r1(a[1].a.grid / um), " um with the centre line through the middle of a cell and ", r1(a[2].a.grid / um), " um with it along an edge between cells")
end
# relaxation factor of the solver: the gaps it has to cross are set by the distance one vessel supplies, not by the box.
# Three times that distance gave the fewest sweeps in trials on both networks and both sets of oxygen values; the
# answer does not depend on it.
const OMEGA = 2 / (1 + sin(pi * h / (3 * (isfinite(ALONE[end].a.exact) ? ALONE[end].a.exact : 90um))))
check("one vessel alone on this grid keeps tissue above the necrosis level out to within 5% of the one-dimensional distance (the thinnest and the median vessel of the file, and 20 um)",
      all(x -> abs(x.a.grid / x.a.exact - 1) <= 0.05, ALONE))
say("")

# --- 4. oxygen for a set of vessels without supply; every distinct set is solved once
const SOLVED = Dict{BitVector,Any}()
const START = Ref{Union{Nothing,Array{Float64,3}}}(nothing)
const KEPT = Dict{String,Any}()
function oxygen_for(nosupply::BitVector; keep = "")
    if !haskey(SOLVED, nosupply)
        fixed = falses(DIMS)
        for v in 1:NV
            nosupply[v] || (fixed[LUMEN[v]] .= true)
        end
        domain = .!(ANYLUMEN .& .!fixed)             # the lumen of a vessel without supply neither gives nor uses oxygen
        t0 = time()
        f = oxygen_field_3d(TISSUE, fixed; h = h, domain = domain, tol = TOL, omega = OMEGA, P_start = START[])
        n = field_numbers(TISSUE, f.P, fixed, ANYLUMEN, INNER_I, INNER_J, h)
        println("    (", count(nosupply), " of ", NV, " vessels without supply: ", f.iterations, " sweeps, ", round(Int, time() - t0), " s)")
        START[] === nothing && (START[] = f.P)       # every later case starts from the field with every vessel open
        SOLVED[copy(nosupply)] = (necrotic = pct(n.necrotic, NTISSUE), hypoxic = pct(n.hypoxic, NTISSUE), necrotic_inner = pct(n.necrotic_inner, NINNER),
                                  hypoxic_inner = pct(n.hypoxic_inner, NINNER), balance = n.used > 0 ? n.given / n.used : 1.0, converged = f.converged,
                                  sweeps = f.iterations, length_pct = pct(sum(VLEN[nosupply]), TOTLEN), vessels = count(nosupply), order = length(SOLVED) + 1,
                                  columns = column_numbers(TISSUE, f.P, ANYLUMEN, max(1, round(Int, 10um / h))))
    end
    keep == "" || (KEPT[keep] = (set = copy(nosupply), res = SOLVED[nosupply]))
    SOLVED[nosupply]
end
say("Part 4. Every vessel open")
const OPEN = oxygen_for(falses(NV); keep = "open")
say("  tissue necrotic (below ", TISSUE.P_necrosis, " mmHg) ", r2(OPEN.necrotic), "%, hypoxic (", TISSUE.P_necrosis, " to ", TISSUE.P_hypoxia, " mmHg) ", r2(OPEN.hypoxic), "%; leaving out ",
    round(Int, MARGIN / um), " um along the four sides of the box: ", r2(OPEN.necrotic_inner), "% and ", r2(OPEN.hypoxic_inner), "%")
say("")

# --- 5. the rule at every TF length, both forms, both flow levels
const ROWS = Any[]
const RULES = ((:abstract, "the abstract's rule (a channel 20 um tall for every vessel)"), (:width, "the rule for the vessel's own width (step 7)"))
say("Part 5. The rule on every vessel (% of the ", NV, " vessels; % of the vessel length; % of the tissue)")
const HEAD1 = rpad("TF length", 12) * rpad("20-um", 12) * rpad("vessels clotted", 25) * rpad("more left without blood", 26) * rpad("length without", 17) *
              rpad("tissue necrotic, %", 29) * rpad("tissue", 12) * "necrotic with the"
const HEAD2 = rpad("(um)", 12) * rpad("threshold", 12) * rpad("number", 14) * rpad("% length", 11) * rpad("number", 10) * rpad("% length", 16) * rpad("supply, %", 17) *
              rpad("whole box", 12) * rpad("away from sides", 17) * rpad("hypoxic %", 12) * "clots alone, %"
for lv in LEVELS, (rule, rule_label) in RULES
    say("  ", rule_label, ", at ", lv.label, " (", r2(lv.fac * INFLOW), " nl/min):")
    say("    ", HEAD1)
    say("    ", HEAD2)
    for L in TF_LENGTHS
        clot = clotted_set(lv.fac, L, rule)
        dry = .!clot .& .!carries_blood(NN, CH.va, CH.vb, .!clot, BNODE)
        both = oxygen_for(clot .| dry; keep = (L == 350 && rule == :abstract) ? "clotted_" * lv.key : "")
        alone_ = oxygen_for(clot)
        push!(ROWS, (fac = lv.fac, rule = rule, L = L, thr = RULE20(L * um), clot = count(clot), clot_len = pct(sum(VLEN[clot]), TOTLEN), dry = count(dry),
                     dry_len = pct(sum(VLEN[dry]), TOTLEN), both = both, alone = alone_))
        say("    ", rpad(L, 12), rpad(r1(RULE20(L * um)), 12), rpad(string(count(clot), " (", r1(pct(count(clot), NV)), "%)"), 14), rpad(r1(pct(sum(VLEN[clot]), TOTLEN)), 11),
            rpad(count(dry), 10), rpad(r1(pct(sum(VLEN[dry]), TOTLEN)), 16), rpad(r1(both.length_pct), 17), rpad(r1(both.necrotic), 12), rpad(r1(both.necrotic_inner), 17),
            rpad(r1(both.hypoxic), 12), r1(alone_.necrotic))
    end
end
say("")

# --- 6. other readings of the rule: counts only (% of the vessels by number)
say("Part 6. Other readings of the rule (vessels clotted, % of the ", NV, "; no oxygen is solved for these)")
for lv in LEVELS
    say("  at ", lv.label, ":")
    say("    TF length   20-um rule   own width   20-um rule, TF no longer   own width, TF no longer   20-um rule on the vessel's")
    say("    (um)                                 than the vessel            than the vessel           slowest segment")
    for L in TF_LENGTHS
        n(s) = r1(pct(count(s), NV))
        say("    ", rpad(L, 11), " ", rpad(n(clotted_set(lv.fac, L, :abstract)), 12), " ", rpad(n(clotted_set(lv.fac, L, :width)), 11), " ", rpad(n(clotted_set(lv.fac, L, :abstract; capped = true)), 26), " ",
            rpad(n(clotted_set(lv.fac, L, :width; capped = true)), 25), " ", n(clotted_set(lv.fac, L, :abstract; lowest = true)))
    end
end
say("")

# --- 7. every distinct set of vessels without supply that the rule produced, in order of the length lost
const SETS = sort(collect(SOLVED); by = kv -> (kv[2].length_pct, kv[2].necrotic))
say("Part 7. Necrosis against the vessels without supply: the ", length(SETS), " distinct sets solved, by length of vessel without supply")
say("    vessels   % of length   tissue necrotic %   tissue hypoxic %   necrotic away from the sides, %")
for (_, r) in SETS
    say("    ", rpad(r.vessels, 9), " ", rpad(r1(r.length_pct), 13), " ", rpad(r1(r.necrotic), 19), " ", rpad(r1(r.hypoxic), 18), " ", r1(r.necrotic_inner))
end
say("")

say("Checks")
check("every oxygen solution converged (largest change in a sweep below 1e-5 mmHg)", all(kv -> kv[2].converged, SETS))
check(string("in every solution the oxygen entering through the vessel walls equals the oxygen the tissue uses, within 1% (worst: ",
             r3(100 * maximum(kv -> abs(kv[2].balance - 1), SETS)), "%)"), all(kv -> abs(kv[2].balance - 1) <= 0.01, SETS))
check("necrosis never falls when more vessels are without supply (every pair of sets of which one holds the other)",
      all(a[2].necrotic <= b[2].necrotic + 0.01 for a in SETS for b in SETS if all(a[1] .<= b[1])))
check("leaving a clotted vessel's dry neighbours without supply never lowers the necrosis", all(r -> r.both.necrotic >= r.alone.necrotic - 0.01, ROWS))

# --- 8. files and figures
open(joinpath(OUT, TAG * ".csv"), "w") do io
    println(io, "flow_factor,inflow_nl_min,rule,tf_length_um,threshold_20um_per_s,clotted_vessels,clotted_pct_vessels,clotted_pct_length,dry_vessels,dry_pct_length,",
            "nosupply_pct_length,necrotic_pct,hypoxic_pct,necrotic_inner_pct,necrotic_clots_alone_pct,hypoxic_clots_alone_pct")
    for r in ROWS
        println(io, join((r.fac, r.fac * INFLOW, r.rule, r.L, r.thr, r.clot, pct(r.clot, NV), r.clot_len, r.dry, r.dry_len, r.both.length_pct, r.both.necrotic, r.both.hypoxic,
                          r.both.necrotic_inner, r.alone.necrotic, r.alone.hypoxic), ","))
    end
end
open(joinpath(OUT, TAG * "_sets.csv"), "w") do io
    println(io, "vessels_without_supply,pct_of_length,necrotic_pct,hypoxic_pct,necrotic_inner_pct,hypoxic_inner_pct,supply_over_use,sweeps,order_solved")
    for (_, r) in SETS
        println(io, join((r.vessels, r.length_pct, r.necrotic, r.hypoxic, r.necrotic_inner, r.hypoxic_inner, r.balance, r.sweeps, r.order), ","))
    end
end
# the cases that are drawn: 350 um of TF and the abstract's rule, at each flow level
const DRAWN = [(lv = lv, clot = clotted_set(lv.fac, 350, :abstract), k = KEPT["clotted_" * lv.key]) for lv in LEVELS]
state_of(d, v) = d.clot[v] ? "clotted" : d.k.set[v] ? "no blood" : "open"
open(joinpath(OUT, TAG * "_vessels.csv"), "w") do io
    println(io, "segment,vessel,x1_um,y1_um,z1_um,x2_um,y2_um,z2_um,diameter_um,flow_as_written,shear_as_written_per_s,vessel_length_um,vessel_diameter_um,vessel_shear_as_written_per_s,",
            join(("state_350um_flows_" * d.lv.key for d in DRAWN), ","))
    for s in 1:NS
        v = CH.vessel[s]
        println(io, join((s, v, PX[SA[s]] / um, PY[SA[s]] / um, PZ[SA[s]] / um, PX[SB[s]] / um, PY[SB[s]] / um, PZ[SB[s]] / um, SD[s] / um, SQ[s], SSHEAR[s], VLEN[v] / um, VDIAM[v] / um, VSHEAR[v],
                          (state_of(d, v) for d in DRAWN)...), ","))
    end
end

const BLUE = "#2a78d6"; const ORANGE = "#eb6834"; const INK = "#0b0b0b"; const GREY = "#888888"
# necrosis against the TF length, one figure for each flow level
for lv in LEVELS
    series = Any[]
    for (rule, _) in RULES
        rs = [r for r in ROWS if r.fac == lv.fac && r.rule == rule]
        push!(series, (x = Float64[r.L for r in rs], y = [r.both.necrotic for r in rs], color = rule == :abstract ? ORANGE : BLUE, marker = true,
                       label = rule == :abstract ? "the abstract's rule (20 µm channel)" : "the rule for each vessel's own width"))
    end
    early = maximum(r.both.necrotic for r in ROWS if r.fac == lv.fac && r.L <= 300)        # the key goes where the curves are not
    svg_lines(joinpath(FIG, string(TAG, "_tf_", lv.key, ".svg")), series; xlabel = "length of vessel wall exposing tissue factor (µm)", ylabel = "tissue necrotic (%)",
              title = string("Necrosis after clotting, ", in_title(lv)), width = 560, height = 400, xlim = (0.0, 650.0), ylim = (0.0, 105.0),
              legend = early > 55 ? :bottomright : :topleft)
end
svg_lines(joinpath(FIG, TAG * "_lost.svg"),
          [(x = [0.0, 100.0], y = [0.0, 100.0], label = "necrosis = length without supply", color = GREY, dash = "6,4"),
           (x = [kv[2].length_pct for kv in SETS], y = [kv[2].necrotic for kv in SETS], label = "one set of vessels without supply", color = ORANGE, marker = true, line = false)];
          xlabel = "vessel length without supply (%)", ylabel = "tissue necrotic (%)", title = "Necrosis against the vessels lost", width = 560, height = 400,
          xlim = (0.0, 102.0), ylim = (0.0, 102.0), legend = :topleft)

# the network seen from above, on the mean oxygen pressure through the depth; grey where more than half of the depth is necrotic
function draw_above(key, title, k)
    col = k.res.columns; b = max(1, round(Int, 10um / h))
    xs = [((I - 0.5) * b * h) / um for I in axes(col.mean, 1)]; ys = [((J - 0.5) * b * h) / um for J in axes(col.mean, 2)]
    seg(s) = (PX[SA[s]] / um, PY[SA[s]] / um, PX[SB[s]] / um, PY[SB[s]] / um, SD[s] / um)
    svg_field(joinpath(FIG, string(TAG, "_above_", key, ".svg")), xs, ys, col.mean; zmax = TISSUE.P_blood, title = title, xlabel = "µm", ylabel = "µm", zlabel = "mean oxygen, mmHg",
              grey = col.necrotic .> 0.5, grey_label = "mostly necrotic",
              open_segments = [seg(s) for s in 1:NS if !k.set[CH.vessel[s]]], closed_segments = [seg(s) for s in 1:NS if k.set[CH.vessel[s]]], width = 640, height = 520)
end
# the network in its box, seen from the front and above: x to the right, y into the page, depth downwards
function draw_view(key, title, state, necrotic)
    W = 760.0; ax = 0.42; ay = 0.30; az = 0.95
    wide = BOX[1] + ax * BOX[2]; tall = ay * BOX[2] + az * BOX[3]
    sc = (W - 60) / wide; H = tall * sc + 150
    sx(x, y, z) = 30 + (x + ax * y) * sc; sy(x, y, z) = 70 + (ay * (BOX[2] - y) + az * z) * sc
    f(v) = string(round(v, digits = 1))
    colour = Dict("open" => ORANGE, "clotted" => INK, "no blood" => BLUE)
    states = [state(v) for v in 1:NV]
    open(joinpath(FIG, string(TAG, "_view_", key, ".svg")), "w") do io
        println(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"", f(W), "\" height=\"", f(H), "\" viewBox=\"0 0 ", f(W), " ", f(H), "\" font-family=\"Helvetica, Arial, sans-serif\">")
        println(io, "<rect width=\"100%\" height=\"100%\" fill=\"white\"/>")
        println(io, "<text x=\"30\" y=\"30\" font-size=\"17\" font-weight=\"bold\" fill=\"#222\">", title, "</text>")
        println(io, "<text x=\"30\" y=\"50\" font-size=\"12\" fill=\"#444\">box ", r1(BOX[1] / um), " × ", r1(BOX[2] / um), " µm, ", r1(BOX[3] / um), " µm deep; ", NV,
                " vessels, each drawn at its own width</text>")
        c = [(0.0, 0.0, 0.0), (BOX[1], 0.0, 0.0), (BOX[1], BOX[2], 0.0), (0.0, BOX[2], 0.0), (0.0, 0.0, BOX[3]), (BOX[1], 0.0, BOX[3]), (BOX[1], BOX[2], BOX[3]), (0.0, BOX[2], BOX[3])]
        for (a, b) in ((1, 2), (2, 3), (3, 4), (4, 1), (5, 6), (6, 7), (7, 8), (8, 5), (1, 5), (2, 6), (3, 7), (4, 8))
            println(io, "<line x1=\"", f(sx(c[a]...)), "\" y1=\"", f(sy(c[a]...)), "\" x2=\"", f(sx(c[b]...)), "\" y2=\"", f(sy(c[b]...)), "\" stroke=\"#c9c9c9\" stroke-width=\"1\"/>")
        end
        for s in sort(collect(1:NS); by = s -> -(PY[SA[s]] + PY[SB[s]]))                 # far vessels first
            println(io, "<line x1=\"", f(sx(PX[SA[s]], PY[SA[s]], PZ[SA[s]])), "\" y1=\"", f(sy(PX[SA[s]], PY[SA[s]], PZ[SA[s]])), "\" x2=\"", f(sx(PX[SB[s]], PY[SB[s]], PZ[SB[s]])), "\" y2=\"",
                    f(sy(PX[SB[s]], PY[SB[s]], PZ[SB[s]])), "\" stroke=\"", colour[states[CH.vessel[s]]], "\" stroke-width=\"", f(max(SD[s] * sc, 1.4)), "\" stroke-linecap=\"round\"/>")
        end
        ky = H - 52; kx = 30.0
        for (st, label) in (("open", "carries blood"), ("clotted", "clotted"), ("no blood", "left without blood"))
            n = count(==(st), states)
            n == 0 && continue
            println(io, "<line x1=\"", f(kx), "\" y1=\"", f(ky), "\" x2=\"", f(kx + 26), "\" y2=\"", f(ky), "\" stroke=\"", colour[st], "\" stroke-width=\"5\" stroke-linecap=\"round\"/>")
            println(io, "<text x=\"", f(kx + 34), "\" y=\"", f(ky + 4), "\" font-size=\"13\" fill=\"#222\">", label, " (", n, ")</text>")
            kx += 210
        end
        bar = 100um * sc
        println(io, "<line x1=\"30\" y1=\"", f(H - 20), "\" x2=\"", f(30 + bar), "\" y2=\"", f(H - 20), "\" stroke=\"#222\" stroke-width=\"2\"/>")
        println(io, "<text x=\"", f(38 + bar), "\" y=\"", f(H - 16), "\" font-size=\"12\" fill=\"#444\">100 µm; ", necrotic, "</text>")
        println(io, "</svg>")
    end
end
draw_above("open", "Every vessel open", KEPT["open"])
draw_view("open", "Mapped tumor network, every vessel open", v -> "open", string(r1(OPEN.necrotic), "% of the tissue necrotic"))
say("")
for d in DRAWN
    draw_above(d.lv.key, string("After clotting: 350 µm of TF, ", in_title(d.lv; long = false)), d.k)
    draw_view(d.lv.key, string("After clotting: 350 µm of tissue factor, ", in_title(d.lv)), v -> state_of(d, v),
              string(r1(d.k.res.necrotic), "% of the tissue necrotic (", r1(OPEN.necrotic), "% with every vessel open)"))
    say("drawn (", d.lv.key, "): 350 um of TF, the abstract's rule, ", d.lv.label, ": ", count(d.clot), " vessels clotted, ", count(d.k.set) - count(d.clot),
        " more left without blood, ", r1(d.k.res.necrotic), "% of the tissue necrotic")
end
say("wrote results/", TAG, " .txt, .csv, _sets.csv, _vessels.csv")
say("wrote figures/", TAG, " _lost.svg, _above_open.svg, _view_open.svg", join(string(", _tf_", d.lv.key, ".svg, _above_", d.lv.key, ".svg, _view_", d.lv.key, ".svg") for d in DRAWN))
say("")
say(count(RESULTS), " of ", length(RESULTS), " checks passed")
open(joinpath(OUT, TAG * ".txt"), "w") do io
    foreach(l -> println(io, l), LINES)
end
all(RESULTS) || exit(1)
