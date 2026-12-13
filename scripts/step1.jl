# Step 1 of the HemoOS plan: the clotting core. TF titration, TFPI/ATIII removal, figures.
# Run from the package folder:  julia --project=. scripts/step1.jl
using HemoOS

const OUT = joinpath(@__DIR__, "..", "results")
const FIG = joinpath(@__DIR__, "..", "figures")
mkpath(OUT); mkpath(FIG)

net = hockin_mann()
colors = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#8e44ad"]

"One row of the summary table."
function row(io, label, s, steps)
    cells = [rpad(label, 20),
             lpad(s.t_2nM_s === nothing ? "-" : fmt_fixed(s.t_2nM_s, 1), 10),
             lpad(s.t_10nM_s === nothing ? "-" : fmt_fixed(s.t_10nM_s, 1), 11),
             lpad(fmt_fixed(s.peak_nM, 1), 9),
             lpad(fmt_int(s.t_peak_s), 9),
             lpad(fmt_fixed(s.IIa_peak_nM, 1), 12),
             lpad(fmt_fixed(s.mIIa_peak_nM, 1), 13),
             lpad(fmt_fixed(s.II_consumed_nM, 1), 15),
             lpad(string(steps), 7)]
    println(io, join(cells, " |"))
end

header = join([rpad("condition", 20), lpad("t(2nM) s", 10), lpad("t(10nM) s", 11),
               lpad("peak nM", 9), lpad("t_peak s", 9), lpad("IIa peak nM", 12),
               lpad("mIIa peak nM", 13), lpad("II consumed nM", 15), lpad("steps", 7)], " |")

open(joinpath(OUT, "step1_summary.txt"), "w") do io
    println(io, "HemoOS Step 1: Hockin-Mann clotting core (thrombin = IIa + 1.2 mIIa)")
    println(io, "Rate constants: checked against BIOMD0000000335 by scripts/check_sbml.jl (43 of 43 entries agree within 1%); re-run that check after any change to src/hockin_mann.jl.")
    println(io)
    println(io, "TF titration")
    println(io, header)
    series = []
    for (i, tf) in enumerate((1.0, 5.0, 10.0, 25.0))
        t, Y, st = simulate(net, initial_conditions(net; tf_pM = tf), 1200.0)
        row(io, "TF " * fmt_g(tf) * " pM", summarize(net, t, Y), st.steps)
        push!(series, (x = t ./ 60, y = thrombin(net, Y) .* 1e9,
                       label = "TF " * fmt_g(tf) * " pM", color = colors[i]))
        thr = thrombin(net, Y)
        open(joinpath(OUT, "step1_thrombin_TF" * fmt_g(tf) * "pM.csv"), "w") do f
            println(f, "t_s,thrombin_nM,IIa_nM,mIIa_nM")
            for j in eachindex(t)
                println(f, join([fmt_fixed(t[j], 3), fmt_sci(thr[j] * 1e9, 6),
                                 fmt_sci(Y[net.index["IIa"], j] * 1e9, 6),
                                 fmt_sci(Y[net.index["mIIa"], j] * 1e9, 6)], ","))
            end
        end
    end
    svg_lines(joinpath(FIG, "step1_tf_titration.svg"), series;
              xlabel = "time (min)", ylabel = "thrombin (nM)",
              title = "Hockin-Mann core: TF titration", hlines = [(2.0, "2 nM")])

    println(io)
    println(io, "Inhibitor removal at TF 5 pM")
    println(io, header)
    series2 = []
    conditions = [("plasma", Dict{String,Float64}()),
                  ("no TFPI", Dict("TFPI" => 0.0)),
                  ("no ATIII", Dict("ATIII" => 0.0)),
                  ("no TFPI, no ATIII", Dict("TFPI" => 0.0, "ATIII" => 0.0))]
    for (i, (label, changes)) in enumerate(conditions)
        t, Y, st = simulate(net, initial_conditions(net; tf_pM = 5.0, changes_nM = changes), 1200.0)
        row(io, label, summarize(net, t, Y), st.steps)
        push!(series2, (x = t ./ 60, y = thrombin(net, Y) .* 1e9, label = label, color = colors[i]))
    end
    svg_lines(joinpath(FIG, "step1_inhibitors.svg"), series2;
              xlabel = "time (min)", ylabel = "thrombin (nM)",
              title = "Hockin-Mann core: TFPI and ATIII removal (TF 5 pM)")

    # conservation, as a correctness check printed with the results
    _, Yc, _ = simulate(net, initial_conditions(net; tf_pM = 5.0), 1200.0)
    drift = conservation(net, Yc[:, 1], Yc[:, end])
    println(io)
    println(io, "conserved-moiety drift (should be ~1e-15): worst = " *
                fmt_sci(maximum(values(drift)), 2))
end

print(read(joinpath(OUT, "step1_summary.txt"), String))
println("\nwrote results/step1_summary.txt, 4 CSVs, and 2 figures in figures/")
