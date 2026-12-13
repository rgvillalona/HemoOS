# Compare the rate constants in src/hockin_mann.jl against the published SBML file.
# This is the step that turns the table from "transcribed" into "verified".
#
#   julia --project=. scripts/check_sbml.jl refs\BIOMD0000000335_url.xml
#
# Download the file first from:
#   https://www.ebi.ac.uk/biomodels/BIOMD0000000335
#   (Files -> "BIOMD0000000335_url.xml", the SBML, not the PDF or the Octave file)
using HemoOS

path = isempty(ARGS) ? joinpath(@__DIR__, "..", "refs", "BIOMD0000000335_url.xml") : ARGS[1]
isfile(path) || error("""
    SBML file not found: $path
    Download it from https://www.ebi.ac.uk/biomodels/BIOMD0000000335 and pass the path,
    e.g.  julia --project=. scripts/check_sbml.jl refs\\BIOMD0000000335_url.xml""")

println("reading $path")
m = read_sbml(path)
println("  ", length(m.species), " species, ", length(m.reactions), " reactions, substance units ",
        isempty(m.substance_units) ? "(unset)" : m.substance_units, "\n")

# --- species initial concentrations -------------------------------------------------
println("INITIAL CONCENTRATIONS (nM): file vs PLASMA_nM in src/hockin_mann.jl")
nonzero = sort([(s, v) for (s, v) in m.initial if v > 0], by = x -> -x[2])
unit_guess = maximum(v for (_, v) in nonzero) > 1e-3 ? "nM (file appears to be in nM)" : "M (file appears to be in M)"
println("  largest initial value is $(nonzero[1][2]), so: $unit_guess")
for (s, v) in nonzero
    nM = v > 1e-3 ? v : v * 1e9              # accept a file written in M or in nM
    mine = get(PLASMA_nM, s, nothing)
    mark = mine === nothing ? "  (not in my table)" :
           abs(nM - mine) / max(mine, eps()) < 0.01 ? "  ok" : "  <-- MINE: $mine"
    println("  ", rpad(s, 18), lpad(fmt_g(nM; sig = 4), 12), mark)
end
for (s, v) in sort(collect(PLASMA_nM), by = x -> -x[2])
    haskey(m.initial, s) || println("  ", rpad(s, 18), lpad(fmt_g(v; sig = 4), 12), "  <-- in my table, NOT found in the file")
end
let tf_file = get(m.initial, "TF", NaN)
    tf_file_nM = tf_file > 1e-3 ? tf_file : tf_file * 1e9
    if isfinite(tf_file) && abs(tf_file_nM - PLASMA_nM["TF"]) / PLASMA_nM["TF"] > 0.01
        println("  note: TF is the experimental input, not a plasma constant. The file ships with ",
                fmt_g(tf_file_nM * 1e3), " pM; this package defaults to ", fmt_g(PLASMA_nM["TF"] * 1e3),
                " pM (the paper's standard figure condition). Pass tf_pM to initial_conditions to use either.")
    end
end

# --- rate constants -----------------------------------------------------------------
println("\nRATE CONSTANTS: TABLE in src/hockin_mann.jl vs the file")
cmp = compare_with_table(m)
println("  agree (within 1%): ", length(cmp.agree), " of ", length(TABLE))
println("  DIFFER:            ", length(cmp.differ))
println("  in my table only:  ", length(cmp.missing_in_sbml))
println("  in the file only:  ", length(cmp.extra_in_sbml), "\n")

if !isempty(cmp.differ)
    println("  --- constants that DIFFER (these are the ones to fix) ---")
    for d in sort(cmp.differ, by = x -> -x.rel)
        println("  k", rpad(d.k_index, 3), " mine ", rpad(fmt_g(d.mine), 12), " file ", rpad(fmt_g(d.sbml), 12),
                "  (", fmt_fixed(d.sbml / max(d.mine, eps()), 1), "x)  ", d.reaction, "  [", d.id, "]")
    end
    println()
end
if !isempty(cmp.missing_in_sbml)
    println("  --- in my table but not matched in the file ---")
    for d in cmp.missing_in_sbml
        println("  k", rpad(d.k_index, 3), " ", rpad(fmt_g(d.mine), 12), " ", d.reaction)
    end
    println()
end
if !isempty(cmp.extra_in_sbml)
    println("  --- in the file but not in my table ---")
    for e in cmp.extra_in_sbml
        println("  ", rpad(e.id, 8), " ", rpad(fmt_g(e.k), 12), " ", e.reaction)
    end
    println()
end

open(joinpath(@__DIR__, "..", "results", "sbml_check.txt"), "w") do io
    println(io, "HemoOS: comparison of src/hockin_mann.jl against $path")
    println(io, "species in file: $(length(m.species)), reactions: $(length(m.reactions))")
    println(io, "agree: $(length(cmp.agree)) / $(length(TABLE)); differ: $(length(cmp.differ)); mine only: $(length(cmp.missing_in_sbml)); file only: $(length(cmp.extra_in_sbml))")
    for d in cmp.differ
        println(io, "DIFFER k", d.k_index, " mine ", fmt_g(d.mine), " file ", fmt_g(d.sbml), " ", d.reaction, " [", d.id, "]")
    end
    for d in cmp.missing_in_sbml
        println(io, "MINE_ONLY k", d.k_index, " ", fmt_g(d.mine), " ", d.reaction)
    end
    for e in cmp.extra_in_sbml
        println(io, "FILE_ONLY ", e.id, " ", fmt_g(e.k), " ", e.reaction)
    end
end

if isempty(cmp.differ) && isempty(cmp.missing_in_sbml) && isempty(cmp.extra_in_sbml)
    println("RESULT: the table matches the published model. Step 1 is verified.")
else
    println("RESULT: differences found. Paste this output back; the fixes go into src/hockin_mann.jl.")
end
println("(also written to results\\sbml_check.txt)")
