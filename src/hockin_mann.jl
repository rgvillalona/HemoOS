# Hockin, Jones, Everse & Mann (2002) J Biol Chem 277:18322, "A model for the stoichiometric
# regulation of blood coagulation". BioModels BIOMD0000000335.
#
# Rate constants k1..k42 as in Table I of the paper. The table below was written down from
# the paper as remembered on 2026-11-05; test/runtests.jl holds the checks, and the SBML
# comparison (scripts/check_sbml.jl) is the authority on every value.

const SPECIES = ["TF", "VII", "TF:VII", "VIIa", "TF:VIIa", "Xa", "IIa", "X", "TF:VIIa:X", "TF:VIIa:Xa",
                 "IX", "TF:VIIa:IX", "IXa", "II", "VIII", "VIIIa", "IXa:VIIIa", "IXa:VIIIa:X",
                 "VIIIa1L", "VIIIa2", "V", "Va", "Xa:Va", "Xa:Va:II", "mIIa", "TFPI", "Xa:TFPI",
                 "TF:VIIa:Xa:TFPI", "ATIII", "Xa:ATIII", "mIIa:ATIII", "IXa:ATIII", "IIa:ATIII", "TF:VIIa:ATIII"]

# (k index, value, reactants, products); M^-1 s^-1 with two reactants, s^-1 with one.
const TABLE = [
    (1, 3.1e-3, ["TF:VII"], ["TF", "VII"]),
    (2, 3.2e6, ["TF", "VII"], ["TF:VII"]),
    (3, 3.1e-3, ["TF:VIIa"], ["TF", "VIIa"]),
    (4, 2.3e7, ["TF", "VIIa"], ["TF:VIIa"]),
    (5, 4.4e5, ["TF:VIIa", "VII"], ["TF:VIIa", "VIIa"]),
    (6, 1.3e7, ["Xa", "VII"], ["Xa", "VIIa"]),
    (7, 2.3e4, ["IIa", "VII"], ["IIa", "VIIa"]),
    (8, 1.05, ["TF:VIIa:X"], ["TF:VIIa", "X"]),
    (9, 2.5e7, ["TF:VIIa", "X"], ["TF:VIIa:X"]),
    (10, 6.0, ["TF:VIIa:X"], ["TF:VIIa:Xa"]),
    (11, 19.0, ["TF:VIIa:Xa"], ["TF:VIIa", "Xa"]),
    (12, 2.2e7, ["TF:VIIa", "Xa"], ["TF:VIIa:Xa"]),
    (13, 2.4, ["TF:VIIa:IX"], ["TF:VIIa", "IX"]),
    (14, 1.0e7, ["TF:VIIa", "IX"], ["TF:VIIa:IX"]),
    (15, 1.8, ["TF:VIIa:IX"], ["TF:VIIa", "IXa"]),
    (16, 7.5e3, ["Xa", "II"], ["Xa", "IIa"]),
    (17, 2.0e7, ["IIa", "VIII"], ["IIa", "VIIIa"]),
    (18, 5.0e-3, ["IXa:VIIIa"], ["VIIIa", "IXa"]),
    (19, 1.0e7, ["VIIIa", "IXa"], ["IXa:VIIIa"]),
    (20, 1.0e-3, ["IXa:VIIIa:X"], ["IXa:VIIIa", "X"]),
    (21, 1.0e8, ["IXa:VIIIa", "X"], ["IXa:VIIIa:X"]),
    (22, 8.2, ["IXa:VIIIa:X"], ["IXa:VIIIa", "Xa"]),
    (23, 2.2e4, ["VIIIa1L", "VIIIa2"], ["VIIIa"]),
    (24, 6.0e-3, ["VIIIa"], ["VIIIa1L", "VIIIa2"]),
    (25, 1.0e-3, ["IXa:VIIIa:X"], ["VIIIa1L", "VIIIa2", "X", "IXa"]),
    (25, 1.0e-3, ["IXa:VIIIa"], ["VIIIa1L", "VIIIa2", "IXa"]),
    (26, 2.0e7, ["IIa", "V"], ["IIa", "Va"]),
    (27, 0.2, ["Xa:Va"], ["Xa", "Va"]),
    (28, 4.0e8, ["Xa", "Va"], ["Xa:Va"]),
    (29, 103.0, ["Xa:Va:II"], ["Xa:Va", "II"]),
    (30, 1.0e8, ["Xa:Va", "II"], ["Xa:Va:II"]),
    (31, 63.5, ["Xa:Va:II"], ["Xa:Va", "mIIa"]),
    (32, 1.5e7, ["mIIa", "Xa:Va"], ["IIa", "Xa:Va"]),
    (33, 3.6e-4, ["Xa:TFPI"], ["Xa", "TFPI"]),
    (34, 9.0e5, ["Xa", "TFPI"], ["Xa:TFPI"]),
    (35, 1.1e-4, ["TF:VIIa:Xa:TFPI"], ["TF:VIIa:Xa", "TFPI"]),
    (36, 3.2e8, ["TF:VIIa:Xa", "TFPI"], ["TF:VIIa:Xa:TFPI"]),
    (37, 5.0e7, ["TF:VIIa", "Xa:TFPI"], ["TF:VIIa:Xa:TFPI"]),
    (38, 1.5e3, ["Xa", "ATIII"], ["Xa:ATIII"]),
    (39, 7.1e3, ["mIIa", "ATIII"], ["mIIa:ATIII"]),
    (40, 4.9e2, ["IXa", "ATIII"], ["IXa:ATIII"]),
    (41, 7.1e3, ["IIa", "ATIII"], ["IIa:ATIII"]),
    (42, 2.3e2, ["TF:VIIa", "ATIII"], ["TF:VIIa:ATIII"]),
]

"Mean plasma concentrations (nM) used in the paper. TF is the input; 5 pM = 0.005 nM."
const PLASMA_nM = Dict("TF" => 0.005, "VII" => 10.0, "VIIa" => 0.1, "X" => 160.0, "IX" => 90.0,
                       "II" => 1400.0, "VIII" => 0.7, "V" => 20.0, "TFPI" => 2.5, "ATIII" => 3400.0)

"Groups whose summed concentration is conserved; a table error usually breaks one of them."
const CONSERVED = Dict(
    "TF" => ["TF", "TF:VII", "TF:VIIa", "TF:VIIa:X", "TF:VIIa:Xa", "TF:VIIa:IX", "TF:VIIa:Xa:TFPI", "TF:VIIa:ATIII"],
    "VII" => ["VII", "TF:VII", "VIIa", "TF:VIIa", "TF:VIIa:X", "TF:VIIa:Xa", "TF:VIIa:IX", "TF:VIIa:Xa:TFPI", "TF:VIIa:ATIII"],
    "X" => ["X", "Xa", "TF:VIIa:X", "TF:VIIa:Xa", "IXa:VIIIa:X", "Xa:Va", "Xa:Va:II", "Xa:TFPI", "TF:VIIa:Xa:TFPI", "Xa:ATIII"],
    "IX" => ["IX", "IXa", "TF:VIIa:IX", "IXa:VIIIa", "IXa:VIIIa:X", "IXa:ATIII"],
    "II" => ["II", "IIa", "mIIa", "Xa:Va:II", "mIIa:ATIII", "IIa:ATIII"],
    "V" => ["V", "Va", "Xa:Va", "Xa:Va:II"],
    "VIII" => ["VIII", "VIIIa", "IXa:VIIIa", "IXa:VIIIa:X", "VIIIa2"],
    "TFPI" => ["TFPI", "Xa:TFPI", "TF:VIIa:Xa:TFPI"],
    "ATIII" => ["ATIII", "Xa:ATIII", "mIIa:ATIII", "IXa:ATIII", "IIa:ATIII", "TF:VIIa:ATIII"],
)

"""
    hockin_mann(; overrides = Dict{Int,Float64}())

The Hockin–Mann network. `overrides` maps a k index to a replacement value (both k25 entries
change together).
"""
function hockin_mann(; overrides = Dict{Int,Float64}())
    rxs = [Reaction(r, p, get(overrides, k, kv), "k$k") for (k, kv, r, p) in TABLE]
    ReactionNetwork(SPECIES, rxs)
end

"""
    initial_conditions(net; tf_pM = 5.0, changes_nM = Dict())

Initial concentrations in M: plasma values, TF in pM, and any species overridden in nM
(`Dict("TFPI" => 0.0)` removes TFPI).
"""
function initial_conditions(net::ReactionNetwork; tf_pM::Real = 5.0, changes_nM = Dict{String,Float64}())
    c = zeros(nspecies(net))
    for (s, v) in PLASMA_nM
        c[net.index[s]] = v * 1e-9
    end
    c[net.index["TF"]] = tf_pM * 1e-12
    for (s, v) in changes_nM
        c[net.index[s]] = v * 1e-9
    end
    c
end

"""
    simulate(net, c0, t_end; saveat, rtol = 1e-8, atol = 1e-18) -> (t, Y, stats)

Integrate the network from `c0` (M) to `t_end` (s). `Y[i, j]` is species i at `t[j]`.
"""
function simulate(net::ReactionNetwork, c0::AbstractVector, t_end::Real;
                  saveat = range(0.0, t_end, length = 1201), rtol = 1e-8, atol = 1e-18)
    v = similar(net.k)
    f!(dy, y, t) = rhs!(dy, net, y, v)
    jac!(J, y, t) = jacobian!(J, net, y)
    radau5(f!, jac!, c0, (0.0, Float64(t_end)); saveat = saveat, rtol = rtol, atol = atol)
end

"Thrombin as plotted by Hockin et al.: IIa + 1.2 mIIa (M), one value per column of Y."
thrombin(net::ReactionNetwork, Y::AbstractMatrix) = vec(Y[net.index["IIa"], :] .+ 1.2 .* Y[net.index["mIIa"], :])

"Relative change of each conserved group between two states."
function conservation(net::ReactionNetwork, c0::AbstractVector, c1::AbstractVector)
    Dict(g => begin
             idx = [net.index[s] for s in members]
             a, b = sum(c0[idx]), sum(c1[idx])
             a == 0 ? abs(b) : abs(b - a) / a
         end for (g, members) in CONSERVED)
end

"First time at which thrombin reaches `level_nM` (s), or `nothing`."
function clot_time(t, thr; level_nM = 2.0)
    i = findfirst(>=(level_nM * 1e-9), thr)
    i === nothing ? nothing : t[i]
end

"Summary of a run: clot times, thrombin peak, prothrombin consumed."
function summarize(net::ReactionNetwork, t, Y)
    thr = thrombin(net, Y)
    ip = argmax(thr)
    (t_2nM_s = clot_time(t, thr; level_nM = 2.0),
     t_10nM_s = clot_time(t, thr; level_nM = 10.0),
     peak_nM = thr[ip] * 1e9,
     t_peak_s = t[ip],
     IIa_peak_nM = maximum(Y[net.index["IIa"], :]) * 1e9,
     mIIa_peak_nM = maximum(Y[net.index["mIIa"], :]) * 1e9,
     II_consumed_nM = (Y[net.index["II"], 1] - Y[net.index["II"], end]) * 1e9)
end
