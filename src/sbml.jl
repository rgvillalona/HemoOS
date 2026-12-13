# A minimal reader for the SBML level 2 files BioModels distributes, using only the
# standard library. It is not a general SBML parser: it reads species initial
# concentrations and mass-action kinetic laws of the form k*A*B (optionally times a
# compartment), which is all BIOMD0000000335 uses. Anything else raises an error rather
# than guessing. test/runtests.jl checks it against a synthetic file in the same style.

"One reaction as written in the SBML file."
struct SBMLReaction
    id::String
    name::String
    reactants::Vector{String}
    products::Vector{String}
    modifiers::Vector{String}
    k::Float64
    formula::String
end

"A model read from SBML: species names, initial concentrations and reactions."
struct SBMLModel
    species::Vector{String}
    initial::Dict{String,Float64}
    reactions::Vector{SBMLReaction}
    parameters::Dict{String,Float64}
    substance_units::String
end

_attr(tag::AbstractString, name::AbstractString) = begin
    m = match(Regex("\\b" * name * "\\s*=\\s*\"([^\"]*)\""), tag)
    m === nothing ? nothing : String(m.captures[1])
end

# every <tag ...>...</tag> or <tag .../> block for a given tag name
function _blocks(xml::AbstractString, tag::AbstractString)
    out = Tuple{String,String}[]          # (opening tag, inner text)
    i = 1
    open_re = Regex("<" * tag * "(\\s[^>]*?)?(/?)>")
    while true
        m = match(open_re, xml, i)
        m === nothing && break
        opening = String(m.match)
        if m.captures[2] == "/"           # self-closing
            push!(out, (opening, ""))
            i = m.offset + length(m.match)
        else
            close_tag = "</" * tag * ">"
            j = findnext(close_tag, xml, m.offset + length(m.match))
            j === nothing && error("SBML: unclosed <$tag>")
            push!(out, (opening, String(xml[(m.offset + length(m.match)):(first(j) - 1)])))
            i = last(j) + 1
        end
    end
    out
end

# ---- a small MathML expression parser ---------------------------------------------
# BioModels kinetic laws use a tiny MathML subset: <ci>, <cn>, and <apply> with
# <times/>, <plus/>, <minus/>, <divide/>. The tree is expanded into a sum of product
# terms, so `compartment*(k1*A*B - k2*C)` and `k1*A*B - k2*C` both come out as two terms.

struct MExpr
    kind::Symbol                 # :sym, :num, :times, :plus, :minus, :divide, :power
    sym::String
    num::Float64
    args::Vector{MExpr}
end
MExpr(kind::Symbol, args::Vector{MExpr}) = MExpr(kind, "", NaN, args)

"Tokens of a MathML block: tags (with their attributes) and non-blank text."
function _math_tokens(math::AbstractString)
    toks = Tuple{Symbol,String}[]
    for m in eachmatch(r"<[^>]+>|[^<]+", math)
        t = m.match
        if startswith(t, "<")
            startswith(t, "<?") && continue
            push!(toks, (:tag, String(t)))
        else
            txt = strip(t)
            isempty(txt) || push!(toks, (:text, String(txt)))
        end
    end
    toks
end

_tagname(t::AbstractString) = begin
    m = match(r"^</?\s*(?:[A-Za-z0-9]+:)?([A-Za-z]+)", t)
    m === nothing ? "" : String(m.captures[1])
end
_isclose(t::AbstractString) = startswith(t, "</")

function _parse_expr(toks, i::Int)
    i <= length(toks) || error("SBML: unexpected end of kinetic law")
    kind, t = toks[i]
    kind === :tag || error("SBML: unexpected text $(repr(t)) in kinetic law")
    name = _tagname(t)
    if name == "ci"
        toks[i + 1][1] === :text || error("SBML: empty <ci>")
        _tagname(toks[i + 2][2]) == "ci" || error("SBML: unterminated <ci>")
        return MExpr(:sym, toks[i + 1][2], NaN, MExpr[]), i + 3
    elseif name == "cn"
        toks[i + 1][1] === :text || error("SBML: empty <cn>")
        j = i + 2
        # a <cn type="rational"> or e-notation uses <sep/>; refuse rather than guess
        if _tagname(toks[j][2]) == "sep"
            error("SBML: <cn> with <sep/> is not handled")
        end
        _tagname(toks[j][2]) == "cn" || error("SBML: unterminated <cn>")
        v = tryparse(Float64, toks[i + 1][2])
        v === nothing && error("SBML: cannot parse number $(repr(toks[i + 1][2]))")
        return MExpr(:num, "", v, MExpr[]), j + 1
    elseif name == "apply" && !_isclose(t)
        opname = _tagname(toks[i + 1][2])
        op = opname == "times" ? :times : opname == "plus" ? :plus : opname == "minus" ? :minus :
             opname == "divide" ? :divide : opname == "power" ? :power :
             error("SBML: operator <$opname/> in a kinetic law is not handled")
        j = i + 2
        args = MExpr[]
        while !(toks[j][1] === :tag && _tagname(toks[j][2]) == "apply" && _isclose(toks[j][2]))
            e, j = _parse_expr(toks, j)
            push!(args, e)
        end
        return MExpr(op, args), j + 1
    else
        error("SBML: unexpected tag $(repr(t)) in kinetic law")
    end
end

"Parse the <math> content of a kinetic law into an expression tree."
function _parse_math(klbody::AbstractString)
    # accept <math ...> with or without a namespace prefix (<m:math>, <mml:math>)
    m = match(r"<(?:[A-Za-z0-9]+:)?math\b[^>]*>(.*?)</(?:[A-Za-z0-9]+:)?math>"s, klbody)
    m === nothing && error("SBML: kinetic law has no <math> element")
    toks = _math_tokens(m.captures[1])
    isempty(toks) && error("SBML: empty <math> element")
    e, j = _parse_expr(toks, 1)
    j == length(toks) + 1 || error("SBML: trailing content in kinetic law")
    e
end

"A product term: sign, symbols, numbers."
struct MTerm
    sign::Float64
    syms::Vector{String}
    nums::Vector{Float64}
end

"Expand an expression into a sum of product terms (distributing times over plus/minus)."
function _expand(e::MExpr)::Vector{MTerm}
    if e.kind === :sym
        return [MTerm(1.0, [e.sym], Float64[])]
    elseif e.kind === :num
        return [MTerm(1.0, String[], [e.num])]
    elseif e.kind === :plus
        return reduce(vcat, _expand.(e.args); init = MTerm[])
    elseif e.kind === :minus
        length(e.args) in (1, 2) || error("SBML: <minus/> with $(length(e.args)) arguments")
        neg(ts) = [MTerm(-t.sign, t.syms, t.nums) for t in ts]
        return length(e.args) == 1 ? neg(_expand(e.args[1])) : vcat(_expand(e.args[1]), neg(_expand(e.args[2])))
    elseif e.kind === :times
        terms = [MTerm(1.0, String[], Float64[])]
        for a in e.args
            ta = _expand(a)
            terms = [MTerm(t.sign * u.sign, vcat(t.syms, u.syms), vcat(t.nums, u.nums)) for t in terms for u in ta]
        end
        return terms
    elseif e.kind === :divide
        length(e.args) == 2 || error("SBML: <divide/> with $(length(e.args)) arguments")
        den = _expand(e.args[2])
        (length(den) == 1 && isempty(den[1].syms) && !isempty(den[1].nums)) ||
            error("SBML: division by anything but a literal number is not handled")
        d = den[1].sign * prod(den[1].nums)
        return [MTerm(t.sign, t.syms, vcat(t.nums, [1 / d])) for t in _expand(e.args[1])]
    else
        error("SBML: <power/> in a kinetic law is not handled (not mass action)")
    end
end

"""
    _rate_terms(klbody) -> Vector{MTerm}

The product terms of a kinetic law. One positive term is an irreversible step; one
positive and one negative term is a reversible step written as a net rate (how
BioModels encodes `kf*A*B - kr*C`, often wrapped as `compartment*(...)`).
"""
_rate_terms(klbody::AbstractString) = _expand(_parse_math(klbody))

"""
    read_sbml(path) -> SBMLModel

Read a BioModels-style SBML file. Raises an error on any kinetic law that is not a
product of a rate constant and species concentrations.
"""
function read_sbml(path::AbstractString)
    xml = read(path, String)
    mblocks = _blocks(xml, "model")
    isempty(mblocks) && error("SBML: no <model> element in $path")
    model = mblocks[1][2]
    substance = something(_attr(mblocks[1][1], "substanceUnits"), "")

    # compartments (so that a compartment factor in a kinetic law can be divided out)
    comp = Dict{String,Float64}()
    for (tag, _) in _blocks(model, "compartment")
        id = _attr(tag, "id")
        id === nothing && continue
        sz = _attr(tag, "size")
        comp[id] = sz === nothing ? 1.0 : parse(Float64, sz)
    end

    # global parameters
    params = Dict{String,Float64}()
    for (tag, _) in _blocks(model, "parameter")
        id = _attr(tag, "id")
        val = _attr(tag, "value")
        (id === nothing || val === nothing) && continue
        params[id] = parse(Float64, val)
    end

    # species: id -> display name, and initial concentration
    name_of = Dict{String,String}()
    initial = Dict{String,Float64}()
    order = String[]
    for (tag, _) in _blocks(model, "species")
        id = _attr(tag, "id")
        id === nothing && continue
        nm = something(_attr(tag, "name"), id)
        name_of[id] = nm
        push!(order, nm)
        ic = _attr(tag, "initialConcentration")
        ia = _attr(tag, "initialAmount")
        c = _attr(tag, "compartment")
        initial[nm] = if ic !== nothing
            parse(Float64, ic)
        elseif ia !== nothing
            parse(Float64, ia) / get(comp, something(c, ""), 1.0)
        else
            0.0
        end
    end

    reactions = SBMLReaction[]
    for (rtag, body) in _blocks(model, "reaction")
        rid = something(_attr(rtag, "id"), "?")
        rname = something(_attr(rtag, "name"), rid)
        rev = _attr(rtag, "reversible")
        rev == "true" && error("SBML: reaction $rid is reversible; this reader needs irreversible steps")
        grab(which) = begin
            bl = _blocks(body, which)
            out = String[]
            for (_, inner) in bl
                for (sr, _) in _blocks(inner, "speciesReference")
                    sp = _attr(sr, "species")
                    sp === nothing && continue
                    st = _attr(sr, "stoichiometry")
                    n = st === nothing ? 1 : round(Int, parse(Float64, st))
                    for _ in 1:n
                        push!(out, get(name_of, sp, sp))
                    end
                end
                for (mr, _) in _blocks(inner, "modifierSpeciesReference")
                    sp = _attr(mr, "species")
                    sp === nothing || push!(out, get(name_of, sp, sp))
                end
            end
            out
        end
        reac = grab("listOfReactants")
        prod = grab("listOfProducts")
        modi = grab("listOfModifiers")

        kl = _blocks(body, "kineticLaw")
        isempty(kl) && error("SBML: reaction $rid has no kineticLaw")
        klbody = kl[1][2]
        local_p = Dict{String,Float64}()
        for (tag, _) in _blocks(klbody, "parameter")
            id = _attr(tag, "id"); val = _attr(tag, "value")
            (id === nothing || val === nothing) && continue
            local_p[id] = parse(Float64, val)
        end

        "Constant of one term: the product of its parameters and literals (species excluded)."
        function constant_of(term::MTerm)
            k = 1.0
            found = false
            for id in term.syms
                if haskey(local_p, id)
                    k *= local_p[id]; found = true
                elseif haskey(params, id)
                    k *= params[id]; found = true
                elseif haskey(comp, id)
                    comp[id] == 1.0 || error("SBML: reaction $rid scales by compartment $id of size $(comp[id]); not handled")
                elseif haskey(name_of, id)
                    # a species concentration: part of the mass-action term, not the constant
                else
                    error("SBML: reaction $rid refers to unknown identifier $id")
                end
            end
            for v in term.nums
                k *= v; found = true
            end
            found || error("SBML: reaction $rid has no rate constant in its kinetic law")
            k
        end

        terms = _rate_terms(klbody)
        pos = [t for t in terms if t.sign > 0]
        negs = [t for t in terms if t.sign < 0]
        length(pos) == 1 || error("SBML: reaction $rid has $(length(pos)) positive rate terms; expected 1")
        length(negs) <= 1 || error("SBML: reaction $rid has $(length(negs)) negative rate terms; expected 0 or 1")
        push!(reactions, SBMLReaction(rid, rname, reac, prod, modi, constant_of(pos[1]), klbody))
        if length(negs) == 1
            # kf*reactants - kr*products inside one reaction: emit the reverse step too.
            rev_ids = Set(negs[1].syms)
            any(p -> p in rev_ids, prod) ||
                error("SBML: reaction $rid has a negative rate term that does not involve its products")
            push!(reactions, SBMLReaction(rid * "_rev", rname * " (reverse)", prod, reac, modi, constant_of(negs[1]), klbody))
        end
    end
    SBMLModel(order, initial, reactions, params, substance)
end

"Canonical signature of a reaction, so two tables can be compared regardless of ordering."
function _signature(reactants, products)
    # BioModels names complexes TF_VIIa_X and VIIIa1_L; this package writes TF:VIIa:X and
    # VIIIa1L. Strip both separators so the two spellings compare equal.
    norm(s) = uppercase(replace(s, " " => "", "_" => "", ":" => ""))
    join(sort(norm.(reactants)), "+") * "=>" * join(sort(norm.(products)), "+")
end

"""
    compare_with_table(m::SBMLModel; rtol = 0.01) -> NamedTuple

Match every reaction in `TABLE` against the SBML file by its reactant/product signature
and report which constants agree, which differ, and what is present in one table only.
"""
function compare_with_table(m::SBMLModel; rtol::Real = 0.01)
    sbml_by_sig = Dict{String,Vector{SBMLReaction}}()
    for rx in m.reactions
        # modifiers act as catalysts: put them on both sides, as TABLE writes them
        reac = vcat(rx.reactants, rx.modifiers)
        prod = vcat(rx.products, rx.modifiers)
        push!(get!(sbml_by_sig, _signature(reac, prod), SBMLReaction[]), rx)
    end
    agree = NamedTuple[]
    differ = NamedTuple[]
    missing_in_sbml = NamedTuple[]
    used = Set{String}()
    for (k, kv, r, p) in TABLE
        sig = _signature(r, p)
        if haskey(sbml_by_sig, sig)
            push!(used, sig)
            cands = sbml_by_sig[sig]
            best = argmin([abs(c.k - kv) / max(kv, eps()) for c in cands])
            rx = cands[best]
            rel = abs(rx.k - kv) / max(kv, eps())
            row = (k_index = k, mine = kv, sbml = rx.k, rel = rel, id = rx.id, reaction = sig)
            rel <= rtol ? push!(agree, row) : push!(differ, row)
        else
            push!(missing_in_sbml, (k_index = k, mine = kv, reaction = sig))
        end
    end
    extra = [(id = rx.id, k = rx.k, reaction = _signature(vcat(rx.reactants, rx.modifiers), vcat(rx.products, rx.modifiers)))
             for rx in m.reactions if !(_signature(vcat(rx.reactants, rx.modifiers), vcat(rx.products, rx.modifiers)) in used)]
    (agree = agree, differ = differ, missing_in_sbml = missing_in_sbml, extra_in_sbml = extra)
end
