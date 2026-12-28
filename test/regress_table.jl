# What test/regress.jl runs: one row per output that has a saved copy.
#
#   name      the row's name; also its folder under results/regress/ and, unless `output` says
#             otherwise, the name of the text file its script writes into results/
#   tier      :record  the saved outputs behind the submissions, the corrections to them and the runs added since (expected/*.txt); hours
#             :quick   the fast alarm (expected/quick/); about a quarter of an hour
#             :pin     pinned at stage 0, too slow for the alarm (expected/pins/); to be run before a merge
#   script    the file in scripts/; args are passed to it
#   threads   true for the scripts that use every processor core (run with -t auto)
#   minutes   about how long it takes on a 4-core machine: timed at stage 0 for the rows whose figure has a
#             decimal, an estimate for the round ones (`regress.jl status` prints what a run really took)
#   output    the text file the row is judged by, or :stdout for a script that only prints
#   needs     files in results/ that it reads and other rows write; the row sees these and no others.
#             "a.csv" => "b.csv" gives it the other row's a.csv under the name b.csv
#   makes     files it writes into results/ that other rows need
#   inputs    files of the repository, other than its script, that it reads beside its own folder
#   masks     patterns for the parts of a line that depend on the machine (run times)
#   skip      patterns for whole lines that do
#
# The rows are in running order: nothing needs a row below it. A record row needs only record rows and a
# quick row only quick rows, so neither tier can be changed by the other; test/runtests.jl checks both.

entry(name; tier, script, args = String[], threads = false, minutes, output = name * ".txt",
      needs = String[], makes = String[], inputs = String[], masks = Regex[], skip = Regex[], note = "") =
    (; name, tier, script, args, threads, minutes, output, needs, makes, inputs, masks, skip, note)

const RULE = "step7_rule.csv"       # the rule of Step 2, computed by step7.jl and read by every network script
const SBML = joinpath("refs", "BIOMD0000000335_url.xml")     # the published coagulation model the chemistry is checked against

# Run times printed inside the outputs. Five scripts print how long their own computation took; those
# numbers differ on every machine and every run. Each pattern takes the run time alone and leaves what
# stands around it (an iteration count, a number of rounds, a share of tissue), so everything the model
# computed on the same line is still compared. test/runtests.jl checks on the saved outputs that the
# patterns hide the run times and nothing else.
const T_CASES   = r"(?<=cases in )\d+(?= s[;)])"                     # "(192 cases in 990 s)"
const T_SWEEPS  = r"(?<=sweeps, )\d+(?= s\))"                       # "(539 sweeps, 59 s)"
const T_PER_MAP = r"(?<=[(;] |\()[\d.]+(?= s per map)"              # "(9.6 s per map)", "; 9.6 s per map"
# the table of aps_scale.jl: build s, flow s (iterations), cascade s (rounds), fixed-flow cascade s (rounds),
# January s, the shares, anoxic map s. The columns are padded, so the blanks after a time change with its digits.
const T_SCALE_ROW = r"^( {4}\d+\^3 +\d+ +\d+ +)\S+ +\S+ (\(\d+\)) +\S+ (\(\d+\)) +\S+ (\(\d+\)) +\S+ +(\S+ / \S+ / \S+ +(?:yes|no) +\S+ / \S+ / \S+ / \S+ +\S+ / \S+ / \S+ / \S+) +\S+$" =>
                    s"\1{machine} \2 {machine} \3 {machine} \4 {machine} \5 {machine}"
const SCALE_TIMES = [T_SCALE_ROW,
                     r"(?<=one flow solve ~ N\^)[^,\s]+", r"(?<=the cascade ~ N\^)[^,\s]+", r"(?<=points ~ N\^)\S+",   # how the cost grows ("rounds ~ N^" is a result)
                     r"(?<=million segments ~ )\S+(?= min on one thread)",
                     r"\S+ s \(\S+ \+ \S+ \+ \S+\)",                                                               # "449.6 s (6.71 + 442.4 + 0.55)"
                     T_PER_MAP]
# aps_summary.jl repeats the times of aps_scale.csv
const SUMMARY_TIMES = [r"(?<=seconds on one thread: flow solve )\S+(?= \(\d+ iterations\))",
                       r"(?<=iterations\), cascade at fixed pressure )\S+(?= \(\d+ rounds\))",
                       r"(?<=rounds\), at fixed flow )[^,\s]+(?=, January count)",
                       r"(?<=, January count )[^,\s]+(?=, one anoxic map)",
                       r"(?<=, one anoxic map )[^;\s]+(?=; the three stages)",
                       r"(?<=one map\): fixed pressure )\S+(?= s(?:,|$))",
                       r"(?<= s, fixed flow )\S+(?= s$)",
                       T_PER_MAP]

# part d of validate_step2.jl times each grid: "switch shear 27.5 s^-1  (63.0 s)". The stop times that other
# parts print ("... at 800.0 s)") are results of the model and stay compared.
# time_rule.jl compares the cost of one surface-model run with the cost of the comparison rule. Almost
# every number it prints is a duration; what it computes are the four starts/no verdicts and the count of
# vessels the rule clots, and those stay. The seconds are taken alone, never the verdict beside them.
const T_RULE_COST = [r"\d+\.\d+(?= s$)", r"(?<=decided in )\d+\.\d+(?= ms)", r"(?<=about )\d+\.\d+(?= ns each$)",
                     r"(?<=costs between )\d+\.\d+(?= and )", r"(?<= and )\d+\.\d+(?= s here)", r"(?<=the rule about )\d+\.\d+(?= ns)",
                     r"(?<=a factor of about )\S+(?= or more$)"]   # the ratio of two measured times moves with them
const T_GRID = r"(?<=s\^-1  \()[\d.]+(?= s\)$)"
# check_sbml.jl prints where it found the file of the published model: a path, different in every folder
const P_SBML = r"(?<=against ).*(?=BIOMD0000000335_url\.xml)"

const ENTRIES = [
    # ---- quick: the fast alarm, about a quarter of an hour on four cores (expected/quick/*.txt). The quick modes of
    #      the scripts behind the record, pinned at stage 0: small versions of the published runs, not published
    #      numbers. Every row sees only quick results.
    entry("step7_quick"; tier = :quick, script = "step7.jl", args = ["quick"], threads = true, minutes = 1.6, makes = [RULE]),
    entry("step2_checks_quick"; tier = :quick, script = "step2.jl", args = ["quick"], minutes = 0.7),
    entry("step5_quick"; tier = :quick, script = "step5.jl", args = ["quick"], minutes = 1.1),      # the quick mode stops before the parts that use every core
    entry("step6_quick"; tier = :quick, script = "step6.jl", args = ["quick"], threads = true, minutes = 1.4),
    entry("aps_cascade_quick"; tier = :quick, script = "aps_cascade.jl", args = ["quick"], threads = true, minutes = 0.5, needs = [RULE],
          makes = ["aps_cascade_quick.csv", "aps_cascade_fine_quick.csv"]),
    entry("aps_net3d_quick"; tier = :quick, script = "aps_net3d.jl", args = ["quick"], threads = true, minutes = 1.9, needs = [RULE], makes = ["aps_net3d_quick.csv"]),
    entry("aps_scale_quick"; tier = :quick, script = "aps_scale.jl", args = ["quick"], minutes = 1.6, needs = [RULE],
          makes = ["aps_scale_quick.csv", "aps_scale_coarse_quick.csv"], masks = SCALE_TIMES),
    # part 3 of part D (the cells of step 5) has no quick form: it needs the full runs of step 5, so it is left out here
    # and only the record run covers it
    entry("aps_necrosis_quick"; tier = :quick, script = "aps_necrosis.jl", args = ["quick"], threads = true, minutes = 3.1, needs = [RULE],
          makes = ["aps_necrosis_quick.csv"]),
    entry("aps_necrosis_measured_quick"; tier = :quick, script = "aps_necrosis.jl", args = ["measured", "quick"], threads = true, minutes = 3.3,
          needs = [RULE], makes = ["aps_necrosis_measured_quick.csv"]),
    entry("aps_summary_quick"; tier = :quick, script = "aps_summary.jl", args = ["quick"], minutes = 0.2,
          needs = ["aps_cascade_quick.csv", "aps_cascade_fine_quick.csv", "aps_net3d_quick.csv", "aps_scale_quick.csv", "aps_scale_coarse_quick.csv",
                   "aps_necrosis_quick.csv", "aps_necrosis_measured_quick.csv"], masks = SUMMARY_TIMES),

    # ---- the record: the 37 saved outputs behind the abstracts, the step notes, the corrected necrosis
    #      numbers of the CMBE record and the array runs added to that record since (expected/*.txt)
    entry("step7"; tier = :record, script = "step7.jl", threads = true, minutes = 8.6, makes = [RULE]),
    entry("grid_check"; tier = :record, script = "grid_check.jl", minutes = 47.3),
    entry("step3_array"; tier = :record, script = "rule_in_array.jl", minutes = 9.6),
    entry("step3_array_140_cv0.7"; tier = :record, script = "rule_in_array.jl", args = ["140"], minutes = 11.3),
    entry("step3_array_220_cv0.7"; tier = :record, script = "rule_in_array.jl", args = ["220"], minutes = 25.8),
    entry("step3_array_240_cv0.7"; tier = :record, script = "rule_in_array.jl", args = ["240"], minutes = 16.7),
    # The corrected rows of the CMBE record's necrosis table: more draws, and the oxygen values measured in a rat
    # tumor. These eight copies were written on a second machine (Windows, Julia 1.13.5) on 26 and 27 December
    # 2026, each by one run made by hand; the first is byte-identical to a run made on the Linux machine that
    # wrote the other 23 record copies. Minutes: 58.7 is that Linux run. The other seven of these eight were
    # not timed and are estimates: with 88 draws, the 16-draw row above by the number of distinct sets at the
    # rate found at 140 um; measured, the 16-draw row.
    entry("step3_array_140_cv0.7_n160"; tier = :record, script = "rule_in_array.jl", args = ["140", "0.7", "160"], minutes = 58.7),
    entry("step3_array_n88"; tier = :record, script = "rule_in_array.jl", args = ["180", "0.7", "88"], minutes = 27.0),
    entry("step3_array_220_cv0.7_n88"; tier = :record, script = "rule_in_array.jl", args = ["220", "0.7", "88"], minutes = 73.0),
    entry("step3_array_240_cv0.7_n88"; tier = :record, script = "rule_in_array.jl", args = ["240", "0.7", "88"], minutes = 47.0),
    entry("step3_array_140_cv0.7_measured"; tier = :record, script = "rule_in_array.jl", args = ["140", "0.7", "16", "measured"], minutes = 11.0),
    entry("step3_array_measured"; tier = :record, script = "rule_in_array.jl", args = ["180", "0.7", "16", "measured"], minutes = 10.0),
    entry("step3_array_220_cv0.7_measured"; tier = :record, script = "rule_in_array.jl", args = ["220", "0.7", "16", "measured"], minutes = 26.0),
    entry("step3_array_240_cv0.7_measured"; tier = :record, script = "rule_in_array.jl", args = ["240", "0.7", "16", "measured"], minutes = 17.0),
    # Six more copies written on that second machine, on 27 and 28 December 2026, each by one run made by hand and
    # none of them written anywhere else: the array at 78 um, with both sets of oxygen values, and the measured
    # oxygen values on the draws of the more-draws rows. What each was expected to print was committed before the
    # runs (refs/array_78um_prediction.md, refs/array_measured_more_draws_prediction.md). Minutes: none was timed.
    # At 78 um they are the estimates of the first of those notes for a four-core Linux machine; the other four
    # are given the figure of the default-values row with the same draws.
    entry("step3_array_78_cv0.7_n160"; tier = :record, script = "rule_in_array.jl", args = ["78", "0.7", "160"], minutes = 17.0),
    entry("step3_array_78_cv0.7_measured"; tier = :record, script = "rule_in_array.jl", args = ["78", "0.7", "16", "measured"], minutes = 3.0),
    entry("step3_array_140_cv0.7_n160_measured"; tier = :record, script = "rule_in_array.jl", args = ["140", "0.7", "160", "measured"], minutes = 59.0),
    entry("step3_array_n88_measured"; tier = :record, script = "rule_in_array.jl", args = ["180", "0.7", "88", "measured"], minutes = 27.0),
    entry("step3_array_220_cv0.7_n88_measured"; tier = :record, script = "rule_in_array.jl", args = ["220", "0.7", "88", "measured"], minutes = 73.0),
    entry("step3_array_240_cv0.7_n88_measured"; tier = :record, script = "rule_in_array.jl", args = ["240", "0.7", "88", "measured"], minutes = 47.0),
    entry("step4"; tier = :record, script = "step4.jl", minutes = 30.0),
    entry("step2_cross_check"; tier = :record, script = "cross_check.jl", minutes = 10.0),
    entry("step2_lumen_reach"; tier = :record, script = "lumen_reach.jl", minutes = 10.0),
    entry("step3_chain"; tier = :record, script = "necrosis_chain.jl", minutes = 10.0),
    entry("step5"; tier = :record, script = "step5.jl", threads = true, minutes = 7.7, makes = ["step5_vessel.csv"]),
    entry("step5_array"; tier = :record, script = "cells_in_array.jl", threads = true, minutes = 17.2, makes = ["step5_array.csv"]),
    entry("step5_array_140_tf350_d10_h4.0"; tier = :record, script = "cells_in_array.jl", args = ["140"], threads = true, minutes = 7.8,
          makes = ["step5_array_140_tf350_d10_h4.0.csv"]),
    entry("step6"; tier = :record, script = "step6.jl", threads = true, minutes = 20.0),
    entry("aps_cascade"; tier = :record, script = "aps_cascade.jl", threads = true, minutes = 17.0, needs = [RULE],
          makes = ["aps_cascade.csv", "aps_cascade_fine.csv"]),
    entry("aps_net3d"; tier = :record, script = "aps_net3d.jl", threads = true, minutes = 10.0, needs = [RULE], makes = ["aps_net3d.csv"]),
    entry("aps_scale"; tier = :record, script = "aps_scale.jl", minutes = 30.0, needs = [RULE], makes = ["aps_scale.csv", "aps_scale_coarse.csv"], masks = SCALE_TIMES),
    entry("aps_necrosis"; tier = :record, script = "aps_necrosis.jl", threads = true, minutes = 20.0,
          needs = [RULE, "step5_vessel.csv", "step5_array.csv", "step5_array_140_tf350_d10_h4.0.csv"], makes = ["aps_necrosis.csv"]),
    entry("aps_necrosis_measured"; tier = :record, script = "aps_necrosis.jl", args = ["measured"], threads = true, minutes = 15.0,
          needs = [RULE], makes = ["aps_necrosis_measured.csv"]),
    entry("aps_summary"; tier = :record, script = "aps_summary.jl", minutes = 1.0,
          needs = ["aps_cascade.csv", "aps_cascade_fine.csv", "aps_net3d.csv", "aps_scale.csv", "aps_scale_coarse.csv", "aps_necrosis.csv", "aps_necrosis_measured.csv"], masks = SUMMARY_TIMES),
    entry("aps_flowo2"; tier = :record, script = "aps_flowo2.jl", threads = true, minutes = 20.0,
          needs = [RULE, "aps_necrosis.csv", "aps_necrosis_measured.csv"], makes = ["aps_flowo2.csv"], masks = [T_CASES]),
    entry("aps_flowo2_budget"; tier = :record, script = "aps_flowo2_budget.jl", threads = true, minutes = 10.0, needs = [RULE, "aps_flowo2.csv"], masks = [T_CASES]),
    entry("aps_slab3d"; tier = :record, script = "aps_slab3d.jl", threads = true, minutes = 60.0,
          needs = [RULE, "aps_necrosis.csv", "aps_necrosis_measured.csv"], masks = [T_SWEEPS, T_CASES]),

    # ---- pinned at stage 0 (expected/pins/*.txt): what is too slow for the fast alarm and is not part of the record.
    #      To be run before a merge. A row here may take what it needs from a quick row.
    #
    # The quick modes that take more than ten minutes.
    entry("grid_check_quick"; tier = :pin, script = "grid_check.jl", args = ["quick"], minutes = 11.8),
    # The quick modes of the blood-borne oxygen (part E) and of the slab open part D's result files under their full-run
    # names. Here they get the quick part D results under those names, so that the comparison with part D is made (and
    # its two checks run) without the 41-minute full run of part D.
    entry("aps_flowo2_quick"; tier = :pin, script = "aps_flowo2.jl", args = ["quick"], threads = true, minutes = 16.4,
          needs = [RULE, "aps_necrosis_quick.csv" => "aps_necrosis.csv", "aps_necrosis_measured_quick.csv" => "aps_necrosis_measured.csv"],
          makes = ["aps_flowo2_quick.csv"], masks = [T_CASES]),
    entry("aps_flowo2_budget_quick"; tier = :pin, script = "aps_flowo2_budget.jl", args = ["quick"], threads = true, minutes = 3.0,
          needs = [RULE, "aps_flowo2_quick.csv"], masks = [T_CASES]),
    entry("aps_slab3d_quick"; tier = :pin, script = "aps_slab3d.jl", args = ["quick"], threads = true, minutes = 5.0,
          needs = [RULE, "aps_necrosis_quick.csv" => "aps_necrosis.csv"], masks = [T_SWEEPS, T_CASES]),

    # Scripts that had no saved output before stage 0. Each computes all it needs.
    entry("step1"; tier = :pin, script = "step1.jl", minutes = 0.1, output = "step1_summary.txt"),
    entry("check_sbml"; tier = :pin, script = "check_sbml.jl", minutes = 0.1, output = "sbml_check.txt", inputs = [SBML], masks = [P_SBML]),
    entry("verify_components"; tier = :pin, script = "verify_components.jl", minutes = 1.1, inputs = [SBML]),
    entry("strip_vs_disc"; tier = :pin, script = "strip_vs_disc.jl", minutes = 0.1, output = :stdout),
    entry("time_rule"; tier = :pin, script = "time_rule.jl", minutes = 0.6, output = "time_rule.txt", masks = T_RULE_COST),
    entry("calibrate_step2"; tier = :pin, script = "calibrate_step2.jl", minutes = 5.0, output = :stdout),
    entry("compare_dissolved_switch"; tier = :pin, script = "compare_dissolved_switch.jl", minutes = 5.0, output = :stdout),
    entry("step2_checks"; tier = :pin, script = "step2.jl", minutes = 15.0),
    entry("step3_checks"; tier = :pin, script = "step3.jl", minutes = 5.0),
    # The validation battery of Step 2, one row for each of its ten parts (the script takes the part as its argument
    # and only prints). Most of the model's numbers in refs/step2_notes.md come from these runs.
    (entry("validate_step2_" * part; tier = :pin, script = "validate_step2.jl", args = [part], minutes = about, output = :stdout, masks = [T_GRID])
     for (part, about) in ("a" => 7.0, "b" => 7.0, "c" => 22.0, "d" => 8.0, "e" => 5.0, "f" => 1.5, "g" => 15.0, "h" => 12.0, "i" => 1.5, "j" => 1.5))...,
]
