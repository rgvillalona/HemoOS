"""
    Reaction(reactants, products, k, label = "")

One mass-action reaction. Reactants and products are species names; a species listed twice
has stoichiometry 2. A catalyst appears on both sides (e.g. `["Xa", "II"] -> ["Xa", "IIa"]`).
`k` is in M^-1 s^-1 for two reactants and s^-1 for one.
"""
struct Reaction
    reactants::Vector{String}
    products::Vector{String}
    k::Float64
    label::String
    Reaction(r, p, k, label = "") = new(String.(collect(r)), String.(collect(p)), Float64(k), String(label))
end

"""
    ReactionNetwork(species, reactions)

Mass-action network: dc/dt = S * v(c), with v_j = k_j * prod_i c_i^(R_ij).
`S` is the n × m stoichiometry matrix; `reac[j]` lists (species index, order) for reaction j.
"""
struct ReactionNetwork
    species::Vector{String}
    index::Dict{String,Int}
    reactions::Vector{Reaction}
    S::Matrix{Float64}
    k::Vector{Float64}
    reac::Vector{Vector{Tuple{Int,Int}}}
end

function ReactionNetwork(species, reactions)
    species = String.(collect(species))
    length(unique(species)) == length(species) || error("duplicate species name")
    index = Dict(s => i for (i, s) in enumerate(species))
    n, m = length(species), length(reactions)
    S = zeros(n, m)
    R = zeros(Int, n, m)
    for (j, rx) in enumerate(reactions)
        for s in rx.reactants
            haskey(index, s) || error("unknown species $(repr(s)) in reaction $(rx.label)")
            R[index[s], j] += 1
            S[index[s], j] -= 1
        end
        for s in rx.products
            haskey(index, s) || error("unknown species $(repr(s)) in reaction $(rx.label)")
            S[index[s], j] += 1
        end
    end
    reac = [[(i, R[i, j]) for i in 1:n if R[i, j] > 0] for j in 1:m]
    ReactionNetwork(species, index, collect(reactions), S, [rx.k for rx in reactions], reac)
end

nspecies(net::ReactionNetwork) = length(net.species)

"Reaction rates v(c), in place."
function rates!(v::AbstractVector, net::ReactionNetwork, c::AbstractVector)
    @inbounds for j in eachindex(v)
        r = net.k[j]
        for (i, order) in net.reac[j]
            r *= order == 1 ? c[i] : c[i]^order
        end
        v[j] = r
    end
    v
end

"dc/dt = S v(c), in place. `v` is scratch space of length m."
function rhs!(dc::AbstractVector, net::ReactionNetwork, c::AbstractVector, v::AbstractVector = similar(net.k))
    rates!(v, net, c)
    mul!(dc, net.S, v)
    dc
end

"Jacobian of dc/dt with respect to c, in place (n × n)."
function jacobian!(J::AbstractMatrix, net::ReactionNetwork, c::AbstractVector)
    fill!(J, 0.0)
    n = nspecies(net)
    @inbounds for j in eachindex(net.k)
        lst = net.reac[j]
        for (i, order) in lst
            d = net.k[j] * order * (order == 1 ? 1.0 : c[i]^(order - 1))
            for (i2, order2) in lst
                i2 == i && continue
                d *= order2 == 1 ? c[i2] : c[i2]^order2
            end
            for row in 1:n
                s = net.S[row, j]
                s == 0.0 && continue
                J[row, i] += s * d
            end
        end
    end
    J
end
