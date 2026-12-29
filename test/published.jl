# The numbers HemoOS has published, and what in the repository holds each one.
#
# One row for every number in the three submissions' records and in docs/verification.md: the
# abstracts as submitted (CMBE 2027, APS 2027), the rest of their records, what build 1 of the
# pulsatile solver was verified to (FEDSM 2027), and the checks the documentation states. Each
# row was read out of the text by one reader and then checked against the files by a second,
# independent one (stage 0 of the restructure, December 2026; refs/restructure.md).
#
# Not in the list: the last section of refs/cmbe_record.md, added after the submission (the commands
# for the necrosis table, its rows run again on 26 and 27 December 2026, six more runs of 27 and 28
# December, and the runs on two mapped networks of 28 and 29 December). Nothing here checks those numbers.
# test/regress.jl check compares the saved outputs of the array runs; the network reports are in refs/.
#
#   id         a name for the number
#   published  the number as the text prints it ("22.6", "1,001,275"; sometimes a word: "half")
#   unit, meaning   what it is, with every qualifier that tells it from its neighbours
#   record     the file that states it;  says  the words there that state it (checked to be there still)
#   kind       :result (HemoOS computed it), :setting (an input or design choice), :external (from the
#              literature), :derived (arithmetic on other rows)
#   backing    what holds it:
#                :output  a saved output in expected/ prints it: `file` (under expected/), `anchor` (a pattern
#                         that selects one line and captures the number), `context` (the heading line the
#                         match must come after, where the same row label recurs)
#                :pin     the same, for an output first saved at stage 0 (expected/pins/ or expected/quick/)
#                :test    a section of test/runtests.jl enforces it: `test` is the section's name
#                :script  a script prints it, but no saved output holds what it printed
#                :notes   only the notes state it
#                :none    nothing in the repository holds it
#   range      for a published word or a rounded statement: the values of the output that count as agreeing
#   script     the script (and arguments) that computes it
#   note       how the published form follows from the output, and any caveat
#
# test/regress.jl checks every row (check_published): the record still says it, and for :output and :pin
# rows the output still prints a number that agrees with it at the digits published. The unit tests run
# that check each time (test/runtests.jl, "regression: the published numbers ...").

pub(id, published, unit, meaning; record, says, kind = :result, backing = :output, file = "", anchor = r"$^",
    context = "", test = "", script = "", range = nothing, note = "") =
    (; id, published, unit, meaning, record, says, kind, backing, file, anchor, context, test, script, range, note)

const PUBLISHED = [
    # ---- CMBE 2027: the abstract as submitted (refs/cmbe_record.md)
    pub("cmbe.cost.simulation.seconds", "seconds", "s per vessel", "Wall-clock cost of ONE clotting decision when it is simulated with the Step 2 surface model (one vessel); a magnitude stated in words, no numeral";
        record = "refs/cmbe_record.md", says = "simulating it costs seconds per vessel. I sought a rule fast enough for whole-tumor digital twins",
        kind = :result, backing = :script, script = "scripts/time_rule.jl",
        note = "Word-form number (no numeral in the abstract). scripts/time_rule.jl times four simulated decisions (its line 33 prints each in s; this line, continued on line 51, prints the smallest and the largest) and writes results/time_rule.txt, which is not kept in expected/ (docs/usage.md:119 lists no saved output for it). The only recorded values are in refs/step3_notes.md:362-363: 'simulated with the step 2 model took 7 to 14 s in the 200 um channel of Shen's experiment and' / '0.5 to 1.4 s in a 20 um vessel; the rule decided a million vessels in about 2 ms. The'. Machine-dependent ('The seconds depend on the machine', scripts/time_rule.jl:8), so it can only be pinned as an order of magnitude."),
    pub("cmbe.fit.parameters.count", "One", "fitted parameters", "Number of model parameters fitted to data: one, the basal TF production J_tf of the Step 2 surface model (fitted to Shen et al.'s flow data); a count stated as a word";
        record = "refs/cmbe_record.md",
        says = "I modeled plasma flowing over a TF patch that releases thrombin, faster once thrombin is present. One", kind = :setting,
        backing = :notes,
        note = "refs/step2_notes.md:63. Word-form number (a count; 'One' ends line 16 of the record and 'parameter was fitted' starts line 17). No saved output or test states the count. The code agrees with it: scripts/calibrate_step2.jl bisects the single parameter J_tf and its header comment (lines 12-13) says that everything else (J_amp, K, n, the antithrombin rate, the diffusivity) is held fixed; the fitted value is the default J_tf in src/surface.jl:30; docs/usage.md:113 calls it 'the one fitted parameter'. The notes add that three more parameters (J_amp, K, n) are chosen, not fitted."),
    pub("cmbe.cite.shen.year", "2008", "year", "Publication year in the citation of Shen et al., the flow experiment (200 um TF patch) to whose data the one parameter was fitted; a citation year, not a quantity of the model";
        record = "refs/cmbe_record.md", says = "parameter was fitted to Shen et al.'s (2008) flow data for a 200 um patch", kind = :external,
        backing = :output, file = "step2_cross_check.txt", anchor = r"^beside the experiment \(Shen et al\. (\d+); numbers seen in excerpts only\):",
        script = "scripts/cross_check.jl",
        note = "Exact match. A citation year, not a computed value: fixed text of scripts/cross_check.jl:44, the heading of the comparison with the experiment (the next line of the output, 15, is the fit: 'the model was fitted to switch at 28.0 1/s'), so the anchor only proves that the output still names its source. The same citation is printed in expected/step3_chain.txt:33 ('whereas Shen et al. (2008) saw it start at 5 1/s', fixed text of scripts/necrosis_chain.jl:122) and agrees with the record's reference list (refs/cmbe_record.md:87, 'Arterioscler Thromb Vasc Biol 2008;28:2035-2041'). False friend: expected/aps_summary.txt:165 prints 2008 for another paper ('Griguer 2008'). In the quote, 2008 is not the 200 of '200 um patch' (that is cmbe.fit.patch.length). One of the four citation years that the first reader left out on purpose and the checker listed as numbers of the scope without an entry; whether a citation year deserves a row in the suite is a design choice."),
    pub("cmbe.fit.patch.length", "200", "um", "Length of the TF patch of Shen et al.'s flow experiment to which the one parameter was fitted (the model's fitted point: a 200 um patch in the 200 um channel)";
        record = "refs/cmbe_record.md", says = "parameter was fitted to Shen et al.'s (2008) flow data for a 200 um patch", kind = :setting,
        backing = :output, file = "step2_cross_check.txt", anchor = r"^\s*patch (\d+) um: [\d.]+ 1/s\s+\(the fitted point\)",
        script = "scripts/cross_check.jl",
        note = "A setting, not a computed value: the patch length is hard-coded (scripts/cross_check.jl marks L == 200 as 'the fitted point'; the fit itself is scripts/calibrate_step2.jl, which sets J_tf so that a 200 um patch switches at 28 1/s). The same line holds the fitted threshold 28.0 1/s, which the abstract does not print; line 15 of the file says that this fit target is 12% above the threshold of about 25 1/s reported for the experiment."),
    pub("cmbe.cite.fisher.year", "2016", "year", "Publication year in the citation of Fisher et al., the source of the human melanoma mean wall shear rate (77 1/s in the code) around which the array's shear rates are drawn; a citation year, not a quantity of the model";
        record = "refs/cmbe_record.md", says = "vessel array with shear rates around the human melanoma mean (Fisher et al., 2016), treated clotted",
        kind = :external, backing = :none,
        note = "A citation year, not a computed value; no saved output and no unit test prints it (no file in expected/ contains 2016), so by the rule for external values that no output echoes the backing is none. The repository restates the citation without contradiction: the record's reference list (refs/cmbe_record.md:89, 'Fisher DT et al. Nat Commun 2016;7:10684. doi:10.1038/ncomms10684'), the research notes (refs/step3_notes.md:243, 'Drawn from a log-normal distribution with mean 77 s^-1 (Fisher et al. 2016,', and :692, 'Fisher DT et al., Nat Commun 2016 (PMC4757793)') and comments of the script that draws the array (scripts/rule_in_array.jl:21, :22 and :58; never printed). The saved outputs print the value taken from that paper without its source: 'wall shear rates: log-normal, mean 77.0 1/s' (expected/step3_array_140_cv0.7.txt:3) and 'at 77.0 1/s, the mean measured in human tumor vessels' (expected/step3_chain.txt:21); the abstract prints no number for that mean, so the 77 has no entry. One of the four citation years that the first reader left out on purpose and the checker listed as numbers of the scope without an entry; whether a citation year deserves a row in the suite is a design choice."),
    pub("cmbe.rule.coefficient.channel200um", "0.14", "1/s per um", "Coefficient of the rule in the 200 um channel of the flow experiment: threshold wall shear rate (1/s) divided by TF-exposing length (um), 'about 0.14'";
        record = "refs/cmbe_record.md", says = "Clotting starts when wall shear rate (1/s) is below about 0.14 times TF-exposing length (um)",
        kind = :derived, backing = :none,
        note = "No saved output, no script print and no test assertion holds 0.14. It is a ratio of numbers that expected/step2_cross_check.txt does print (scripts/cross_check.jl): 28.0/200 = 0.140 (line 5, the fitted point; operand anchor ^\\s*patch 200 um: ([\\d.]+) 1/s), 14.6/100 = 0.146 (line 4), 41.4/300 = 0.138 (line 6). The record's table sends it to scripts/step2.jl and refs/step2_notes.md, but neither contains it (see discrepancies). It is otherwise only restated (refs/submissions.md:24, docs/overview.md:29, docs/applications.md:30) or hard-coded as a first guess of a search (scripts/grid_check.jl:81). test/runtests.jl:477 only brackets it: a 200 um patch is on at 25 1/s and off at 32 1/s (0.125 to 0.16). False friends: expected/step2_lumen_reach.txt:48 and :50 (and refs/step3_notes.md:512 and :514) print 0.14 for a flow-weighted mean thrombin in nM, not for this coefficient, and test/runtests.jl:1647 uses 0.14e6 in a made-up rule of a network test, not as an assertion on the model."),
    pub("cmbe.rule.coefficient.vessel20um", "0.18", "1/s per um", "Coefficient of the rule in a 20 um vessel (plane channel 20 um tall): threshold wall shear rate (1/s) divided by TF-exposing length (um)";
        record = "refs/cmbe_record.md", says = "wall shear rate (1/s) is below about 0.14 times TF-exposing length (um); 0.18 in", kind = :result,
        backing = :output, file = "step3_chain.txt", anchor = r"^\s*TF length 400\s+um: [\d.]+ 1/s\s+\(([\d.]+) 1/s per um\)",
        script = "scripts/necrosis_chain.jl",
        note = "Exact match on the 400 um row only. The file prints threshold/TF length to three decimals for four lengths (bisection to 2%): 0.194 at 100 um (line 16), 0.186 at 200 um (line 17), 0.18 at 400 um (line 18), 0.174 at 800 um (line 19); refs/step3_notes.md:230 gives the range '0.17 to 0.19 s^-1 per um'. Consistent elsewhere: 63.0/350 = 0.180 (expected/step3_array_140_cv0.7.txt:24), 63.04/350 (expected/grid_check.txt:7), 71.7/400 = 0.179 with the tighter bisection of the array runs. The record's table wrongly sends it to scripts/step2.jl and refs/step2_notes.md (see discrepancies). The run guide repeats line 18 as the expected output (RUN_ON_YOUR_MACHINE.md:491). expected/step3_chain.txt is not among the three outputs that the record's reproduction of 13 December 2026 re-ran (refs/cmbe_record.md:79-80). Elsewhere 0.18 is typed in, not computed: scripts/time_rule.jl:41-47, scripts/clot_try.jl:54, scripts/grid_check.jl:81, docs/usage.md:61 and the made-up rules of two unit tests (test/runtests.jl:1171 and :1186)."),
    pub("cmbe.rule.vessel.width", "20", "um", "Vessel width for which the coefficient 0.18 holds (height of the plane channel that stands in for a tumor microvessel)";
        record = "refs/cmbe_record.md", says = "20 um vessels. At 100 and 300 um the model gives 15 and 41 1/s", kind = :setting, backing = :output,
        file = "step3_chain.txt", anchor = r"^does coagulation start\? \(Step 2 surface model, channel ([\d.]+) um tall\)",
        script = "scripts/necrosis_chain.jl",
        note = "A setting, printed as 20.0: twice the hard-coded vessel radius of 10 um (scripts/necrosis_chain.jl:27 and :50). The array runs print the same setting ('the rule (Step 2 surface model, channel 20.0 um tall): coagulation starts below', line 5 of expected/step3_array_140_cv0.7.txt, of the 220 and 240 um files and of expected/step3_array.txt, the 180 um run)."),
    pub("cmbe.threshold.100um.length", "100", "um", "Shorter of the two TF patch lengths at which the model's threshold shear rate is set beside the published model's (200 um channel)";
        record = "refs/cmbe_record.md", says = "At 100 and 300 um the model gives 15 and 41 1/s; a published model, 12 and 42.5", kind = :setting,
        backing = :output, file = "step2_cross_check.txt", anchor = r"^\s*patch (100) um: [\d.]+ 1/s", script = "scripts/cross_check.jl",
        note = "A setting: the row label, hard-coded in the script's loop over (100, 200, 300). The capture group is the literal label, so the anchor only proves that the row is still there; the label recurs as the first column of line 10."),
    pub("cmbe.threshold.300um.length", "300", "um", "Longer of the two TF patch lengths at which the model's threshold shear rate is set beside the published model's (200 um channel)";
        record = "refs/cmbe_record.md", says = "At 100 and 300 um the model gives 15 and 41 1/s; a published model, 12 and 42.5", kind = :setting,
        backing = :output, file = "step2_cross_check.txt", anchor = r"^\s*patch (300) um: [\d.]+ 1/s", script = "scripts/cross_check.jl",
        note = "A setting: the row label, hard-coded in the script's loop over (100, 200, 300). The capture group is the literal label, so the anchor only proves that the row is still there; the label recurs as the first column of line 12."),
    pub("cmbe.threshold.100um.model", "15", "1/s", "Model's threshold wall shear rate for a 100 um TF patch in the 200 um channel (clotting starts below it; from clean plasma, bisection to 1%)";
        record = "refs/cmbe_record.md", says = "At 100 and 300 um the model gives 15 and 41 1/s; a published model, 12 and 42.5", kind = :result,
        backing = :output, file = "step2_cross_check.txt", anchor = r"^\s*patch 100 um: ([\d.]+) 1/s", script = "scripts/cross_check.jl",
        note = "14.6 rounds to the published 15. The same 14.6 is printed again in the comparison table (line 10). Other runs of the same threshold, with other search brackets and tolerances, give 14.57 (expected/grid_check.txt:6; refs/step2_notes.md:28) and 14.53 (refs/step2_notes.md:76 and :236); all round to 15. The record's own caveat (refs/cmbe_record.md:61-62): the abstract's thresholds are about 3 to 6% high against finer grids (14.2 with 2.5 um cells, expected/grid_check.txt:6)."),
    pub("cmbe.threshold.300um.model", "41", "1/s", "Model's threshold wall shear rate for a 300 um TF patch in the 200 um channel (clotting starts below it; from clean plasma, bisection to 1%)";
        record = "refs/cmbe_record.md", says = "At 100 and 300 um the model gives 15 and 41 1/s; a published model, 12 and 42.5", kind = :result,
        backing = :output, file = "step2_cross_check.txt", anchor = r"^\s*patch 300 um: ([\d.]+) 1/s", script = "scripts/cross_check.jl",
        note = "41.4 rounds to the published 41. The same 41.4 is printed again in the comparison table (line 12). refs/step2_notes.md:29 gives 41.32 for the same threshold from another run (40.68 with 2.5 um cells); both round to 41. The record's own caveat (refs/cmbe_record.md:61-62): the abstract's thresholds are about 3 to 6% high against finer grids."),
    pub("cmbe.threshold.100um.published", "12", "1/s", "Threshold shear rate of the published model of the same experiment (Bouchnita et al.) for a 100 um (0.1 mm) TF patch";
        record = "refs/cmbe_record.md", says = "At 100 and 300 um the model gives 15 and 41 1/s; a published model, 12 and 42.5", kind = :external,
        backing = :output, file = "step2_cross_check.txt", anchor = r"^\s*100\s+[\d.]+\s+([\d.]+)\s+[+-]\d+%", script = "scripts/cross_check.jl",
        note = "Literature value, not computed: hard-coded in scripts/cross_check.jl:27 (published = Dict(100 => 12.0, 200 => 27.5, 300 => 42.5)) and echoed as 12.0. The file's heading (line 8) says 'numbers seen in excerpts only'; the script's header (lines 14-15) says it is not settled which Bouchnita paper carries the values (PLoS ONE 2020 or Axioms 2023), while the abstract cites 2023 and the record's reference list (line 90) says Axioms 2023, Section 3.1 (see discrepancies)."),
    pub("cmbe.threshold.300um.published", "42.5", "1/s", "Threshold shear rate of the published model of the same experiment (Bouchnita et al.) for a 300 um (0.3 mm) TF patch";
        record = "refs/cmbe_record.md", says = "At 100 and 300 um the model gives 15 and 41 1/s; a published model, 12 and 42.5", kind = :external,
        backing = :output, file = "step2_cross_check.txt", anchor = r"^\s*300\s+[\d.]+\s+([\d.]+)\s+[+-]\d+%", script = "scripts/cross_check.jl",
        note = "Exact match. Literature value, not computed: hard-coded in scripts/cross_check.jl:27 and echoed. Same caveats as the 100 um value: 'numbers seen in excerpts only' (line 8 of the file) and the unsettled attribution in the script's header (lines 14-15) against the abstract's 2023."),
    pub("cmbe.cite.bouchnita.year", "2023", "year", "Publication year in the citation of Bouchnita et al., the published model whose thresholds 12 and 42.5 1/s (100 and 300 um patches) are set beside the model's; a citation year, not a quantity of the model";
        record = "refs/cmbe_record.md", says = "(Bouchnita et al., 2023). The threshold patch at 40 1/s is 290 um", kind = :external, backing = :none,
        note = "A citation year, not a computed value; no saved output and no unit test prints it (no file in expected/ contains 2023): the output that echoes 12.0 and 42.5 heads them 'beside an independent published model of the same experiment (numbers seen in excerpts only):' (expected/step2_cross_check.txt:8), with no author and no year, so the backing is none. The year agrees with the record's reference list (refs/cmbe_record.md:90, 'Bouchnita A et al. Axioms 2023;12:873. doi:10.3390/axioms12090873 (values in its Section 3.1)'), with refs/step2_targets.md:22 (T12, 'Bouchnita *Axioms* 2023;12:873', grade B) and with docs/verification.md:159 ('Bouchnita 2023'). Caveat, see discrepancies: the script that echoes the two thresholds and the step 3 notes say that the paper is not settled ('carries the three model thresholds (PLoS ONE 2020;15:e0235392 or Axioms 2023;12:873) is not settled.', scripts/cross_check.jl:14-15; refs/step3_notes.md:381-382), and the record's reference list has the 2020 paper as well (line 91). One of the four citation years that the first reader left out on purpose and the checker listed as numbers of the scope without an entry; whether a citation year deserves a row in the suite is a design choice."),
    pub("cmbe.thresholdpatch.shear", "40", "1/s", "Wall shear rate at which the threshold patch length is given (the constant shear rate of Shen et al.'s patch-size experiment)";
        record = "refs/cmbe_record.md", says = "The threshold patch at 40 1/s is 290 um; Shen et al. measured about 400. In the", kind = :setting,
        backing = :output, file = "step2_cross_check.txt",
        anchor = r"^\s*at (\d+) 1/s: reported threshold patch about \d+ um; the model's is about \d+ um", script = "scripts/cross_check.jl",
        note = "A setting: hard-coded in the script (the interpolation target in line 46 and the literal text of line 47). Not the abstract's other 40 (40% necrosis at 240 um)."),
    pub("cmbe.thresholdpatch.model", "290", "um", "Model's threshold TF patch length at a wall shear rate of 40 1/s in the 200 um channel (the patch length whose threshold shear rate is 40 1/s)";
        record = "refs/cmbe_record.md", says = "The threshold patch at 40 1/s is 290 um; Shen et al. measured about 400. In the", kind = :result,
        backing = :output, file = "step2_cross_check.txt",
        anchor = r"^\s*at \d+ 1/s: reported threshold patch about \d+ um; the model's is about (\d+) um", script = "scripts/cross_check.jl",
        note = "Exact match; the file says 'about 290 um'. Not a direct run: a straight line between the 200 um and 300 um thresholds, rounded to a whole um (scripts/cross_check.jl:46-47). Direct runs give '289-291 um (validate part a)' (refs/step2_notes.md:235). The same line prints the miss against Shen's 400 um as -28%."),
    pub("cmbe.thresholdpatch.shen", "400", "um", "Threshold patch size that Shen et al. (2008) measured at 40 1/s ('about 400')";
        record = "refs/cmbe_record.md", says = "The threshold patch at 40 1/s is 290 um; Shen et al. measured about 400. In the", kind = :external,
        backing = :output, file = "step2_cross_check.txt", anchor = r"^\s*at \d+ 1/s: reported threshold patch about (\d+) um",
        script = "scripts/cross_check.jl",
        note = "Literature value, not computed: part of the literal text of scripts/cross_check.jl:47 and echoed. The file's heading (line 14) says 'numbers seen in excerpts only'; refs/step2_targets.md:15 (T5) grades it B."),
    pub("cmbe.array.half.tflength", "350", "um", "Length of exposed TF at which the rule clots half the vessels of the model array: the TF length whose 20 um-vessel threshold equals the median of the log-normal shear-rate population (mean 77 1/s, coefficient of variation 0.7)";
        record = "refs/cmbe_record.md", says = "array, 350 um of exposed TF clots half the vessels; necrosis averages 4% of tissue at 140 um spacing",
        kind = :result, backing = :output, file = "step3_array_140_cv0.7.txt",
        anchor = r"^half of such a population is below [\d.]+ 1/s, the threshold for a TF length of (\d+) um",
        script = "scripts/rule_in_array.jl 140",
        note = "Exact match. Computed: scripts/rule_in_array.jl:115-127 bisects for the TF length whose threshold equals the population median (63.1 1/s) and prints it rounded to a whole um. Between the computed lengths (100, 200, 400 and 800 um) the threshold is a straight line (script lines 80-84), so 350 follows from the 200 and 400 um thresholds (37.0 and 71.7 1/s, lines 7-8 of the file). 350 is also a fixed row of the scan (line 24, threshold 63.0 1/s at exactly 350 um), the row from which the 50.7%, 3.7% and 39.7% are read; line 13 calls the median, 63.1 1/s, the threshold for 350 um because the bisected length is printed rounded to a whole um. The identical line 13 is in expected/step3_array_240_cv0.7.txt, step3_array_220_cv0.7.txt and step3_array.txt (the 180 um run)."),
    pub("cmbe.array.tf350.clotted", "half", "share of vessels (file: % of the inner 19)", "Share of the array's scored vessels that the rule clots with 350 um of exposed TF (mean over the 16 draws of the shear rates); stated as a word";
        record = "refs/cmbe_record.md", says = "array, 350 um of exposed TF clots half the vessels; necrosis averages 4% of tissue at 140 um spacing",
        kind = :result, backing = :output, file = "step3_array_140_cv0.7.txt",
        anchor = r"^\s*350\s+[\d.]+\s+[\d.]+\s+([\d.]+) \([\d.]+-[\d.]+\)\s+[\d.]+ \([\d.]+-[\d.]+\)\s+[\d.]+\s+\d+ of \d+",
        script = "scripts/rule_in_array.jl 140", range = (45.0, 55.0),
        note = "The abstract states this as a word (\"half\"), so the row accepts 45 to 55% of the scored vessels. step3_array_140_cv0.7.txt prints 50.7%."),
    pub("cmbe.array.tf350.necrosis.140um", "4", "% of scored tissue", "Necrotic share of the scored tissue (below 0.7 mmHg) with 350 um of exposed TF and vessels 140 um apart: mean over the 16 draws of the shear rates";
        record = "refs/cmbe_record.md", says = "array, 350 um of exposed TF clots half the vessels; necrosis averages 4% of tissue at 140 um spacing",
        kind = :result, backing = :output, file = "step3_array_140_cv0.7.txt",
        anchor = r"^\s*350\s+[\d.]+\s+[\d.]+\s+[\d.]+ \([\d.]+-[\d.]+\)\s+([\d.]+) \([\d.]+-[\d.]+\)\s+[\d.]+\s+\d+ of \d+",
        script = "scripts/rule_in_array.jl 140",
        note = "3.7 rounds to the published 4 (range over the draws 0.0-22.0; necrosis in 6 of 16 draws). Caveats, see discrepancies: the record itself (refs/cmbe_record.md:52 and :55) says 160 draws give 1.4%, which expected/step3_array_140_cv0.7_n160.txt prints (scripts/rule_in_array.jl 140 0.7 160); the same label recomputed on a 4 um grid is 3.9% (expected/step5_array_140_tf350_d10_h4.0.txt:8). Not line 44 of the same file ('with 9 or 10 of the 19 scored vessels blocked', 1.2%): that is the necrosis of the sets in which half of the scored vessels are blocked, each set counted once, not the mean over the 16 draws at 350 um, which the record names as the abstract's (refs/cmbe_record.md:51)."),
    pub("cmbe.array.spacing.140um", "140", "um", "Vessel spacing (centre to centre) of the closer of the two arrays for which necrosis is given (4%)";
        record = "refs/cmbe_record.md", says = "array, 350 um of exposed TF clots half the vessels; necrosis averages 4% of tissue at 140 um spacing",
        kind = :setting, backing = :output, file = "step3_array_140_cv0.7.txt",
        anchor = r"^array: \d+ vessels of radius [\d.]+ um, ([\d.]+) um apart; the inner \d+ are scored", script = "scripts/rule_in_array.jl 140",
        note = "A setting, printed as 140.0: the script's command-line argument (the file name carries it too). At this spacing the array has 61 vessels (two buffer rings) instead of 37."),
    pub("cmbe.array.tf350.necrosis.240um", "40", "% of scored tissue", "Necrotic share of the scored tissue (below 0.7 mmHg) with 350 um of exposed TF and vessels 240 um apart: mean over the 16 draws of the shear rates";
        record = "refs/cmbe_record.md", says = "40% at 240 um.", kind = :result, backing = :output, file = "step3_array_240_cv0.7.txt",
        anchor = r"^\s*350\s+[\d.]+\s+[\d.]+\s+[\d.]+ \([\d.]+-[\d.]+\)\s+([\d.]+) \([\d.]+-[\d.]+\)\s+[\d.]+\s+\d+ of \d+",
        script = "scripts/rule_in_array.jl 240",
        note = "39.7 rounds to the published 40 (range over the draws 14.3-75.0; necrosis in 16 of 16 draws). Caveats, see discrepancies: the record (refs/cmbe_record.md:52) gives 39.9 for 88 draws, which expected/step3_array_240_cv0.7_n88.txt prints (scripts/rule_in_array.jl 240 0.7 88); the same label recomputed on a 4 um grid is 40.6% (expected/step5_array.txt:8), which would round to 41. Not line 44 of the same file ('with 9 or 10 of the 19 scored vessels blocked', 39.1%), a different statistic (see the 140 um entry). Not the abstract's other 40 (40 1/s). The quote is short because line 25 of the record is only these four words; across the line break the sentence reads 'necrosis averages 4% of tissue at 140 um spacing,' then '40% at 240 um.'"),
    pub("cmbe.array.spacing.240um", "240", "um", "Vessel spacing (centre to centre) of the wider of the two arrays for which necrosis is given (40%)";
        record = "refs/cmbe_record.md", says = "40% at 240 um.", kind = :setting, backing = :output, file = "step3_array_240_cv0.7.txt",
        anchor = r"^array: \d+ vessels of radius [\d.]+ um, ([\d.]+) um apart; the inner \d+ are scored", script = "scripts/rule_in_array.jl 240",
        note = "A setting, printed as 240.0: the script's command-line argument (the file name carries it too)."),
    pub("cmbe.cost.rule.vessels", "a million", "vessels", "Number of vessels on which the rule (one comparison per vessel) is timed; stated in words";
        record = "refs/cmbe_record.md", says = "Checking a million vessels takes milliseconds: twins could compute, not assume, clotting onset",
        kind = :setting, backing = :script, script = "scripts/time_rule.jl",
        note = "scripts/time_rule.jl:37. Word-form number: 'a million' is n = 1_000_000 in the script, which prints n on its line 48 (the ' vessels decided in ' line). The output, results/time_rule.txt, is not kept in expected/ (docs/usage.md:119). refs/step3_notes.md:363 records 'the rule decided a million vessels in about 2 ms'."),
    pub("cmbe.cost.rule.milliseconds", "milliseconds", "ms", "Wall-clock time for the rule to decide a million vessels; a magnitude stated in words, no numeral";
        record = "refs/cmbe_record.md", says = "Checking a million vessels takes milliseconds: twins could compute, not assume, clotting onset",
        kind = :result, backing = :script, script = "scripts/time_rule.jl",
        note = "scripts/time_rule.jl:48. Word-form number (no numeral in the abstract). No saved output: results/time_rule.txt is not kept in expected/ (docs/usage.md:119), and the record's reproduction table has no row for this claim. The only recorded value is refs/step3_notes.md:363, 'the rule decided a million vessels in about 2 ms' (restated as 'about two milliseconds' in docs/applications.md:39). Machine-dependent, so it can only be pinned as an order of magnitude. The script times the comparison with the coefficient 0.18 (the 20 um vessel)."),
    pub("cmbe.cite.kastrup.year", "2006", "year", "Publication year in the citation of Kastrup et al., the no-flow experiments that the model fails (the last limit named in the abstract); a citation year, not a quantity of the model";
        record = "refs/cmbe_record.md", says = "(Kastrup et al., 2006).", kind = :external, backing = :none,
        note = "A citation year, not a computed value; no saved output and no unit test prints it (no file in expected/ contains 2006 or the name Kastrup), so the backing is none. The saved output that states the failure names no source: 'Tuned to the no-flow experiments, the model contradicts the flow' ... 'mismatch means that the model is not valid without flow' (expected/step3_chain.txt:33-35). The year agrees with the record's reference list (refs/cmbe_record.md:88, 'Kastrup CJ, Runyon MK, Shen F, Ismagilov RF. Proc Natl Acad Sci USA 2006;103:15747-15752') and with its line 64 ('the model fails without flow (Kastrup 2006)'). For a careful reader: the repository sets the model against two no-flow papers of that group, 2006 and 2007 ('is several times too small against Kastrup et al. (2006, 2007)', refs/step3_notes.md:608; comments of scripts/necrosis_chain.jl:85-86), and the step 2 notes' table of results states the failed check against the 2007 bracket ('Kastrup 2007: clot at 165 um or more, none at 90 um or less', refs/step2_notes.md:239), giving the 2006 study as 'their earlier study (PNAS 2006)' (refs/step2_notes.md:402; about 100 um there, refs/step3_notes.md:173); the abstract and the record's reference list cite 2006 only. The model's no-flow threshold of 7 to 8 um fails both, so this is not a contradiction. The quote is the whole of line 30 of the record. One of the four citation years that the first reader left out on purpose and the checker listed as numbers of the scope without an entry; whether a citation year deserves a row in the suite is a design choice."),

    # ---- CMBE 2027: the rest of the record: figures, the necrosis table, how each number is reproduced
    pub("cmbe.fig1.patch_um", "200", "um", "Figure 1 title: tissue-factor patch length of the wall-thrombin curve (200 um channel, clean start)";
        record = "refs/cmbe_record.md", says = "\"200 um TF patch\": steady thrombin at the wall against wall shear rate", kind = :setting,
        backing = :script, script = "scripts/step2.jl",
        note = "The output of scripts/step2.jl is not in expected/ (it writes results/step2_checks.txt and two CSV files, not kept). The figure title is a literal in scripts/abstract_figure.jl line 58."),
    pub("cmbe.fig1.shear_axis_min", "2", "1/s", "Figure 1: lowest wall shear rate of the x axis (first value of the step 2 shear scan)";
        record = "refs/cmbe_record.md", says = "against wall shear rate (2 to 70 1/s, log axes). It", kind = :setting, backing = :script,
        script = "scripts/step2.jl",
        note = "scripts/step2.jl:62. First value of the scan; the output of step2.jl is not in expected/. scripts/abstract_figure.jl draws all scanned points and sets no x limit."),
    pub("cmbe.fig1.shear_axis_max", "70", "1/s", "Figure 1: highest wall shear rate of the x axis (last value of the step 2 shear scan)";
        record = "refs/cmbe_record.md", says = "against wall shear rate (2 to 70 1/s, log axes). It", kind = :setting, backing = :script,
        script = "scripts/step2.jl",
        note = "scripts/step2.jl:62. DISAGREES: the scan ends at 80 1/s, not 70, and scripts/abstract_figure.jl sets no x limit, so the scripts as they stand draw 2 to 80 1/s. See discrepancies."),
    pub("cmbe.fig1.wall_thrombin_on", "18", "nM", "Figure 1: steady wall thrombin of the 200 um patch at 28 1/s, just below the jump ('about 18 nM')";
        record = "refs/cmbe_record.md", says = "jumps from about 18 nM to about 0.2 nM between 28 and 32 1/s;", kind = :result, backing = :script,
        script = "scripts/step2.jl",
        note = "scripts/step2.jl:67. Printed by step2.jl (one line per shear rate), whose output is not in expected/. refs/step2_notes.md line 247 records 17.7 nM at 28 s^-1."),
    pub("cmbe.fig1.wall_thrombin_off", "0.2", "nM", "Figure 1: steady wall thrombin of the 200 um patch at 32 1/s, just above the jump ('about 0.2 nM')";
        record = "refs/cmbe_record.md", says = "jumps from about 18 nM to about 0.2 nM between 28 and 32 1/s;", kind = :result, backing = :script,
        script = "scripts/step2.jl",
        note = "scripts/step2.jl:67. Printed by step2.jl, whose output is not in expected/. refs/step2_notes.md line 247 records 0.20 nM at 32 s^-1; test/runtests.jl line 478 asserts only a ratio above 10 between 25 and 32 1/s."),
    pub("cmbe.fig1.jump_shear_low", "28", "1/s", "Figure 1: scanned shear rate just below the jump (the 200 um patch is still on at 28 1/s)";
        record = "refs/cmbe_record.md", says = "jumps from about 18 nM to about 0.2 nM between 28 and 32 1/s;", kind = :result, backing = :script,
        script = "scripts/step2.jl",
        note = "scripts/step2.jl:62. That the patch is on at 28 is recorded only in refs/step2_notes.md line 247; the output of step2.jl is not in expected/. Fragile: the switch is at 28.06 1/s (expected/grid_check.txt line 5), 0.2% above 28."),
    pub("cmbe.fig1.jump_shear_high", "32", "1/s", "Figure 1: scanned shear rate just above the jump (the 200 um patch is off at 32 1/s)";
        record = "refs/cmbe_record.md", says = "jumps from about 18 nM to about 0.2 nM between 28 and 32 1/s;", kind = :result, backing = :test,
        test = "surface model: Shen 2008 spot checks, built in by the calibration (a 200 um patch is on at 5 s^-1, off at 40)",
        note = "Line 477 asserts on at 25 1/s and off at 32 1/s (hi is the 32.0 run of line 476)."),
    pub("cmbe.fig1.k_line", "2", "nM", "Figure 1: the marked line K, the wall thrombin level that defines initiation (model parameter K)";
        record = "refs/cmbe_record.md", says = "between 28 and 32 1/s; the 2 nM line (K) and Shen et al.'s", kind = :setting, backing = :output,
        file = "step2_lumen_reach.txt", anchor = r"^K = ([\d.]+) nM is the wall thrombin that defines initiation", script = "scripts/lumen_reach.jl",
        note = "Printed from the parameter p.K (scripts/lumen_reach.jl line 84); 2.0 is written 2."),
    pub("cmbe.fig1.shen_on_shear", "5", "1/s", "Figure 1: marked shear rate at which Shen et al. (2008) saw the 200 um patch initiate ('on')";
        record = "refs/cmbe_record.md", says = "\"on\" (5 1/s) and \"off\" (40 1/s) are marked.", kind = :external, backing = :output,
        file = "step3_chain.txt", anchor = r"Shen et al\. \(2008\) saw it start at ([\d.]+) 1/s", script = "scripts/necrosis_chain.jl",
        note = "Literature value, fixed text of scripts/necrosis_chain.jl line 122; test/runtests.jl line 462 asserts that the model is on at 5 1/s."),
    pub("cmbe.fig1.shen_off_shear", "40", "1/s", "Figure 1: marked shear rate at which Shen et al. (2008) saw no initiation on the 200 um patch ('off')";
        record = "refs/cmbe_record.md", says = "\"on\" (5 1/s) and \"off\" (40 1/s) are marked.", kind = :external, backing = :test,
        test = "surface model: Shen 2008 spot checks, built in by the calibration (a 200 um patch is on at 5 s^-1, off at 40)",
        note = "Literature value; no expected file echoes it for the 200 um patch. Line 466 asserts that the model is off at 40.0 1/s (run set up on line 464)."),
    pub("cmbe.fig2.model_threshold.tf100", "14.6", "1/s", "Figure 2: model threshold shear rate, 100 um patch, 200 um channel";
        record = "refs/cmbe_record.md", says = "the model's threshold (14.6, 28.0, 41.4, 54.5 1/s at 100 to", kind = :result, backing = :output,
        file = "step2_cross_check.txt", anchor = r"^\s*patch 100 um: ([\d.]+) 1/s", script = "scripts/cross_check.jl",
        note = "The plotted 100 um point comes from scripts/step2.jl (14.53 in refs/step2_notes.md line 76), not from this cross-check value. See discrepancies."),
    pub("cmbe.fig2.model_threshold.tf200", "28.0", "1/s", "Figure 2: model threshold shear rate, 200 um patch, 200 um channel (the fitted point)";
        record = "refs/cmbe_record.md", says = "the model's threshold (14.6, 28.0, 41.4, 54.5 1/s at 100 to", kind = :result, backing = :output,
        file = "step2_cross_check.txt", anchor = r"^\s*patch 200 um: ([\d.]+) 1/s", script = "scripts/cross_check.jl",
        note = "expected/grid_check.txt line 5 prints the same threshold as 28.06. See discrepancies."),
    pub("cmbe.fig2.model_threshold.tf300", "41.4", "1/s", "Figure 2: model threshold shear rate, 300 um patch, 200 um channel";
        record = "refs/cmbe_record.md", says = "the model's threshold (14.6, 28.0, 41.4, 54.5 1/s at 100 to", kind = :result, backing = :output,
        file = "step2_cross_check.txt", anchor = r"^\s*patch 300 um: ([\d.]+) 1/s", script = "scripts/cross_check.jl",
        note = "refs/step2_notes.md line 29 gives 41.32. See discrepancies."),
    pub("cmbe.fig2.model_threshold.tf400", "54.5", "1/s", "Figure 2: model threshold shear rate, 400 um patch, 200 um channel";
        record = "refs/cmbe_record.md", says = "the model's threshold (14.6, 28.0, 41.4, 54.5 1/s at 100 to", kind = :result, backing = :script,
        script = "scripts/step2.jl",
        note = "Only scripts/step2.jl computes the 400 um threshold; its output is not in expected/. refs/step2_notes.md line 76 records 54.52."),
    pub("cmbe.fig2.model_patch_min", "100", "um", "Figure 2: shortest patch length of the model's threshold curve";
        record = "refs/cmbe_record.md", says = "the model's threshold (14.6, 28.0, 41.4, 54.5 1/s at 100 to", kind = :setting, backing = :output,
        file = "step2_cross_check.txt", anchor = r"^\s*patch (100) um: [\d.]+ 1/s", script = "scripts/cross_check.jl",
        note = "Row label: the capture group is a literal."),
    pub("cmbe.fig2.model_patch_max", "400", "um", "Figure 2: longest patch length of the model's threshold curve";
        record = "refs/cmbe_record.md", says = "400 um) with the published model's (12, 27.5, 42.5 at 100 to 300 um)", kind = :setting,
        backing = :script, script = "scripts/step2.jl",
        note = "scripts/step2.jl:85. Patch lengths of the step2.jl run, in metres; its output is not in expected/."),
    pub("cmbe.fig2.published_model.tf100", "12", "1/s", "Figure 2: threshold of the published model (Bouchnita et al.), 100 um patch";
        record = "refs/cmbe_record.md", says = "400 um) with the published model's (12, 27.5, 42.5 at 100 to 300 um)", kind = :external,
        backing = :output, file = "step2_cross_check.txt", anchor = r"^\s*100\s+[\d.]+\s+([\d.]+)\s+[+-]\d+%\s*$", script = "scripts/cross_check.jl",
        note = "Literature value typed into scripts/cross_check.jl line 27. 12.0 is written 12."),
    pub("cmbe.fig2.published_model.tf200", "27.5", "1/s", "Figure 2: threshold of the published model (Bouchnita et al.), 200 um patch";
        record = "refs/cmbe_record.md", says = "400 um) with the published model's (12, 27.5, 42.5 at 100 to 300 um)", kind = :external,
        backing = :output, file = "step2_cross_check.txt", anchor = r"^\s*200\s+[\d.]+\s+([\d.]+)\s+[+-]\d+%\s*$", script = "scripts/cross_check.jl",
        note = "Literature value typed into scripts/cross_check.jl line 27."),
    pub("cmbe.fig2.published_model.tf300", "42.5", "1/s", "Figure 2: threshold of the published model (Bouchnita et al.), 300 um patch";
        record = "refs/cmbe_record.md", says = "400 um) with the published model's (12, 27.5, 42.5 at 100 to 300 um)", kind = :external,
        backing = :output, file = "step2_cross_check.txt", anchor = r"^\s*300\s+[\d.]+\s+([\d.]+)\s+[+-]\d+%\s*$", script = "scripts/cross_check.jl",
        note = "Literature value typed into scripts/cross_check.jl line 27."),
    pub("cmbe.fig2.published_model.patch_min", "100", "um", "Figure 2: shortest patch length of the published model's thresholds";
        record = "refs/cmbe_record.md", says = "400 um) with the published model's (12, 27.5, 42.5 at 100 to 300 um)", kind = :external,
        backing = :output, file = "step2_cross_check.txt", anchor = r"^\s*(100)\s+[\d.]+\s+[\d.]+\s+[+-]\d+%\s*$", script = "scripts/cross_check.jl",
        note = "Row label: the capture group is a literal."),
    pub("cmbe.fig2.published_model.patch_max", "300", "um", "Figure 2: longest patch length of the published model's thresholds";
        record = "refs/cmbe_record.md", says = "400 um) with the published model's (12, 27.5, 42.5 at 100 to 300 um)", kind = :external,
        backing = :output, file = "step2_cross_check.txt", anchor = r"^\s*(300)\s+[\d.]+\s+[\d.]+\s+[+-]\d+%\s*$", script = "scripts/cross_check.jl",
        note = "Row label: the capture group is a literal."),
    pub("cmbe.fig2.shen.initiates_shear", "5", "1/s", "Figure 2: Shen et al.'s point 'initiates', 200 um patch";
        record = "refs/cmbe_record.md", says = "(initiates at 5 1/s and none at 40 1/s for 200 um;", kind = :external, backing = :output,
        file = "step3_chain.txt", anchor = r"Shen et al\. \(2008\) saw it start at ([\d.]+) 1/s", script = "scripts/necrosis_chain.jl",
        note = "Literature value, fixed text of scripts/necrosis_chain.jl line 122."),
    pub("cmbe.fig2.shen.none_shear", "40", "1/s", "Figure 2: Shen et al.'s point 'none', 200 um patch";
        record = "refs/cmbe_record.md", says = "(initiates at 5 1/s and none at 40 1/s for 200 um;", kind = :external, backing = :test,
        test = "surface model: Shen 2008 spot checks, built in by the calibration (a 200 um patch is on at 5 s^-1, off at 40)",
        note = "Literature value; line 466 asserts that the model is off at 40.0 1/s."),
    pub("cmbe.fig2.shen.patch_um", "200", "um", "Figure 2: patch length of Shen et al.'s two points (initiates at 5, none at 40 1/s)";
        record = "refs/cmbe_record.md", says = "(initiates at 5 1/s and none at 40 1/s for 200 um;", kind = :external, backing = :output,
        file = "step2_cross_check.txt", anchor = r"^\s*(200) um patch: reported threshold about", script = "scripts/cross_check.jl",
        note = "Fixed text of scripts/cross_check.jl line 45; the capture group is a literal."),
    pub("cmbe.fig2.shen.threshold_shear", "40", "1/s", "Figure 2: shear rate of Shen et al.'s third point (a patch of about 400 um at threshold)";
        record = "refs/cmbe_record.md", says = "for 200 um; at threshold, 40 1/s, for about 400 um).", kind = :external, backing = :output,
        file = "step2_cross_check.txt", anchor = r"^\s*at ([\d.]+) 1/s: reported threshold patch about", script = "scripts/cross_check.jl",
        note = "Literature value, fixed text of scripts/cross_check.jl line 47."),
    pub("cmbe.fig2.shen.threshold_patch_um", "400", "um", "Figure 2: Shen et al.'s threshold patch length at 40 1/s ('about 400 um')";
        record = "refs/cmbe_record.md", says = "for 200 um; at threshold, 40 1/s, for about 400 um).", kind = :external, backing = :output,
        file = "step2_cross_check.txt", anchor = r"reported threshold patch about (\d+) um", script = "scripts/cross_check.jl",
        note = "Literature value, fixed text of scripts/cross_check.jl line 47."),
    pub("cmbe.fig3a.threshold_tf350", "63", "1/s", "Figure 3(a) title: threshold shear rate below which a vessel with 350 um of TF clots (20 um channel), as a whole number";
        record = "refs/cmbe_record.md", says = "\"Clotted where shear rate is below 63 1/s\": oxygen in one drawn array", kind = :result,
        backing = :output, file = "step3_array.txt", anchor = r"^map: draw \d+ at a TF length of 350 um \(threshold ([\d.]+) 1/s\)",
        script = "scripts/rule_in_array.jl",
        note = "The title is round(Int, threshold(350)) (scripts/rule_in_array.jl line 323). The record does not name the spacing of the drawn array; the 180 um run is used here, and every other array file prints the same 63.0."),
    pub("cmbe.fig3a.hypoxia_contour", "7", "mmHg", "Figure 3(a): oxygen level of the drawn contour (hypoxia level P_hypoxia)";
        record = "refs/cmbe_record.md", says = "open vessels as dots, the 7 mmHg contour and the necrotic area grey.", kind = :setting,
        backing = :output, file = "step3_array.txt", anchor = r"^with every vessel open, [\d.]+% of the tissue is hypoxic \(below ([\d.]+) mmHg\)",
        script = "scripts/rule_in_array.jl", note = "Printed from tissue.P_hypoxia (scripts/rule_in_array.jl line 184); 7.0 is written 7."),
    pub("cmbe.fig3b.spacing.140", "140", "um", "Figure 3(b): vessel spacing of the 140 um curve";
        record = "refs/cmbe_record.md", says = "clotted, for 140, 180, 220 and 240 um apart, under the upper limit.", kind = :setting,
        backing = :output, file = "step3_array_140_cv0.7.txt", anchor = r"^array: \d+ vessels of radius [\d.]+ um, ([\d.]+) um apart",
        script = "scripts/rule_in_array.jl 140",
        note = "Header line of the run; 140.0 is written 140. The plotted curve (scripts/array_figure.jl) is not in any saved output."),
    pub("cmbe.fig3b.spacing.180", "180", "um", "Figure 3(b): vessel spacing of the 180 um curve";
        record = "refs/cmbe_record.md", says = "clotted, for 140, 180, 220 and 240 um apart, under the upper limit.", kind = :setting,
        backing = :output, file = "step3_array.txt", anchor = r"^array: \d+ vessels of radius [\d.]+ um, ([\d.]+) um apart",
        script = "scripts/rule_in_array.jl",
        note = "Header line of the run; 180.0 is written 180. The plotted curve (scripts/array_figure.jl) is not in any saved output."),
    pub("cmbe.fig3b.spacing.220", "220", "um", "Figure 3(b): vessel spacing of the 220 um curve";
        record = "refs/cmbe_record.md", says = "clotted, for 140, 180, 220 and 240 um apart, under the upper limit.", kind = :setting,
        backing = :output, file = "step3_array_220_cv0.7.txt", anchor = r"^array: \d+ vessels of radius [\d.]+ um, ([\d.]+) um apart",
        script = "scripts/rule_in_array.jl 220",
        note = "Header line of the run; 220.0 is written 220. The plotted curve (scripts/array_figure.jl) is not in any saved output."),
    pub("cmbe.fig3b.spacing.240", "240", "um", "Figure 3(b): vessel spacing of the 240 um curve";
        record = "refs/cmbe_record.md", says = "clotted, for 140, 180, 220 and 240 um apart, under the upper limit.", kind = :setting,
        backing = :output, file = "step3_array_240_cv0.7.txt", anchor = r"^array: \d+ vessels of radius [\d.]+ um, ([\d.]+) um apart",
        script = "scripts/rule_in_array.jl 240",
        note = "Header line of the run; 240.0 is written 240. The plotted curve (scripts/array_figure.jl) is not in any saved output."),
    pub("cmbe.methods.table.tf_length", "350", "um", "Methods table caption: TF length on every vessel for the table's necrotic shares";
        record = "refs/cmbe_record.md", says = "Necrotic share of the scored tissue with 350 um of TF (%):", kind = :setting, backing = :output,
        file = "step3_array.txt", anchor = r"^\s*(350)\s+[\d.]+\s+[\d.]+\s+[\d.]+ \(", script = "scripts/rule_in_array.jl",
        note = "Row label: the capture group is a literal. Same row on line 24 of the eight files with the default oxygen values (line 25 in the four with the measured ones)."),
    pub("cmbe.methods.table.spacing.140", "140", "um", "Methods table header: vessel spacing of the 140 um column";
        record = "refs/cmbe_record.md", says = "| Vessel spacing (um) | 140 | 180 | 220 | 240 |", kind = :setting, backing = :output,
        file = "step3_array_140_cv0.7.txt", anchor = r"^array: \d+ vessels of radius [\d.]+ um, ([\d.]+) um apart",
        script = "scripts/rule_in_array.jl 140", note = "Header line of the run; 140.0 is written 140."),
    pub("cmbe.methods.table.spacing.180", "180", "um", "Methods table header: vessel spacing of the 180 um column";
        record = "refs/cmbe_record.md", says = "| Vessel spacing (um) | 140 | 180 | 220 | 240 |", kind = :setting, backing = :output,
        file = "step3_array.txt", anchor = r"^array: \d+ vessels of radius [\d.]+ um, ([\d.]+) um apart", script = "scripts/rule_in_array.jl",
        note = "Header line of the run; 180.0 is written 180."),
    pub("cmbe.methods.table.spacing.220", "220", "um", "Methods table header: vessel spacing of the 220 um column";
        record = "refs/cmbe_record.md", says = "| Vessel spacing (um) | 140 | 180 | 220 | 240 |", kind = :setting, backing = :output,
        file = "step3_array_220_cv0.7.txt", anchor = r"^array: \d+ vessels of radius [\d.]+ um, ([\d.]+) um apart",
        script = "scripts/rule_in_array.jl 220", note = "Header line of the run; 220.0 is written 220."),
    pub("cmbe.methods.table.spacing.240", "240", "um", "Methods table header: vessel spacing of the 240 um column";
        record = "refs/cmbe_record.md", says = "| Vessel spacing (um) | 140 | 180 | 220 | 240 |", kind = :setting, backing = :output,
        file = "step3_array_240_cv0.7.txt", anchor = r"^array: \d+ vessels of radius [\d.]+ um, ([\d.]+) um apart",
        script = "scripts/rule_in_array.jl 240", note = "Header line of the run; 240.0 is written 240."),
    pub("cmbe.methods.table.row16.ndraws", "16", "draws", "Methods table, 16-draw row: number of independent draws of the shear rates";
        record = "refs/cmbe_record.md", says = "| Mean of 16 draws (the abstract) | 3.7 | 15.1 | 32.5 | 39.7 |", kind = :setting, backing = :output,
        file = "step3_array.txt", anchor = r"; (\d+) independent draws$", script = "scripts/rule_in_array.jl",
        note = "The default of the script's third argument (scripts/rule_in_array.jl line 45); the same line in all nine files that use it."),
    pub("cmbe.methods.table.row16.necrotic.140", "3.7", "% of scored tissue", "Methods table, 16-draw row: necrotic share of the scored tissue, 350 um of TF, vessels 140 um apart, mean of 16 draws";
        record = "refs/cmbe_record.md", says = "| Mean of 16 draws (the abstract) | 3.7 | 15.1 | 32.5 | 39.7 |", kind = :result, backing = :output,
        file = "step3_array_140_cv0.7.txt", anchor = r"^\s*350\s+[\d.]+\s+[\d.]+\s+[\d.]+ \([\d.]+-[\d.]+\)\s+([\d.]+) \(",
        script = "scripts/rule_in_array.jl 140", note = "Mean of the 350 um row (range in the bracket)."),
    pub("cmbe.methods.table.row16.necrotic.180", "15.1", "% of scored tissue", "Methods table, 16-draw row: necrotic share of the scored tissue, 350 um of TF, vessels 180 um apart, mean of 16 draws";
        record = "refs/cmbe_record.md", says = "| Mean of 16 draws (the abstract) | 3.7 | 15.1 | 32.5 | 39.7 |", kind = :result, backing = :output,
        file = "step3_array.txt", anchor = r"^\s*350\s+[\d.]+\s+[\d.]+\s+[\d.]+ \([\d.]+-[\d.]+\)\s+([\d.]+) \(", script = "scripts/rule_in_array.jl",
        note = "Mean of the 350 um row (range in the bracket)."),
    pub("cmbe.methods.table.row16.necrotic.220", "32.5", "% of scored tissue", "Methods table, 16-draw row: necrotic share of the scored tissue, 350 um of TF, vessels 220 um apart, mean of 16 draws";
        record = "refs/cmbe_record.md", says = "| Mean of 16 draws (the abstract) | 3.7 | 15.1 | 32.5 | 39.7 |", kind = :result, backing = :output,
        file = "step3_array_220_cv0.7.txt", anchor = r"^\s*350\s+[\d.]+\s+[\d.]+\s+[\d.]+ \([\d.]+-[\d.]+\)\s+([\d.]+) \(",
        script = "scripts/rule_in_array.jl 220", note = "Mean of the 350 um row (range in the bracket)."),
    pub("cmbe.methods.table.row16.necrotic.240", "39.7", "% of scored tissue", "Methods table, 16-draw row: necrotic share of the scored tissue, 350 um of TF, vessels 240 um apart, mean of 16 draws";
        record = "refs/cmbe_record.md", says = "| Mean of 16 draws (the abstract) | 3.7 | 15.1 | 32.5 | 39.7 |", kind = :result, backing = :output,
        file = "step3_array_240_cv0.7.txt", anchor = r"^\s*350\s+[\d.]+\s+[\d.]+\s+[\d.]+ \([\d.]+-[\d.]+\)\s+([\d.]+) \(",
        script = "scripts/rule_in_array.jl 240", note = "Mean of the 350 um row (range in the bracket)."),
    pub("cmbe.methods.table.rowmore.ndraws_at_140", "160", "draws", "Methods table, more-draws row: number of draws at 140 um";
        record = "refs/cmbe_record.md", says = "| Mean of more draws (160 at 140 um, 88 otherwise) | 1.4 | 12.3 | 32.0 | 39.9 |", kind = :setting,
        backing = :output, file = "step3_array_140_cv0.7_n160.txt", anchor = r"; (\d+) independent draws$",
        script = "scripts/rule_in_array.jl 140 0.7 160",
        note = "The script's third argument (scripts/rule_in_array.jl line 45); line 3 of the output echoes it. This output and the seven others of rows two and three were written on a second machine on 26 and 27 December 2026; the last section of the record says what each was checked against."),
    pub("cmbe.methods.table.rowmore.spacing_of_160", "140", "um", "Methods table, more-draws row: spacing at which 160 draws were used";
        record = "refs/cmbe_record.md", says = "| Mean of more draws (160 at 140 um, 88 otherwise) | 1.4 | 12.3 | 32.0 | 39.9 |", kind = :setting,
        backing = :output, file = "step3_array_140_cv0.7_n160.txt", anchor = r"^array: \d+ vessels of radius [\d.]+ um, ([\d.]+) um apart",
        script = "scripts/rule_in_array.jl 140 0.7 160",
        note = "Header line of the 160-draw run; 140.0 is written 140."),
    pub("cmbe.methods.table.rowmore.ndraws_other", "88", "draws", "Methods table, more-draws row: number of draws at 180, 220 and 240 um";
        record = "refs/cmbe_record.md", says = "| Mean of more draws (160 at 140 um, 88 otherwise) | 1.4 | 12.3 | 32.0 | 39.9 |", kind = :setting,
        backing = :output, file = "step3_array_n88.txt", anchor = r"; (\d+) independent draws$",
        script = "scripts/rule_in_array.jl 180 0.7 88",
        note = "Line 3 of the 180 um run; the 220 and 240 um runs print the same count (step3_array_220_cv0.7_n88.txt, step3_array_240_cv0.7_n88.txt)."),
    pub("cmbe.methods.table.rowmore.necrotic.140", "1.4", "% of scored tissue", "Methods table, more-draws row: necrotic share of the scored tissue, 350 um of TF, vessels 140 um apart, mean of 160 draws";
        record = "refs/cmbe_record.md", says = "| Mean of more draws (160 at 140 um, 88 otherwise) | 1.4 | 12.3 | 32.0 | 39.9 |", kind = :result,
        backing = :output, file = "step3_array_140_cv0.7_n160.txt", anchor = r"^\s*350\s+[\d.]+\s+[\d.]+\s+[\d.]+ \([\d.]+-[\d.]+\)\s+([\d.]+) \(",
        script = "scripts/rule_in_array.jl 140 0.7 160",
        note = "Mean of the 350 um row over 160 draws (range in the bracket: 0.0-24.1; necrosis in 46 of the 160 draws). The 16-draw run prints 3.7."),
    pub("cmbe.methods.table.rowmore.necrotic.180", "12.3", "% of scored tissue", "Methods table, more-draws row: necrotic share of the scored tissue, 350 um of TF, vessels 180 um apart, mean of 88 draws";
        record = "refs/cmbe_record.md", says = "| Mean of more draws (160 at 140 um, 88 otherwise) | 1.4 | 12.3 | 32.0 | 39.9 |", kind = :result,
        backing = :output, file = "step3_array_n88.txt", anchor = r"^\s*350\s+[\d.]+\s+[\d.]+\s+[\d.]+ \([\d.]+-[\d.]+\)\s+([\d.]+) \(",
        script = "scripts/rule_in_array.jl 180 0.7 88",
        note = "Mean of the 350 um row over 88 draws (range in the bracket: 0.0-48.2; necrosis in 87 of the 88 draws). The 16-draw run prints 15.1."),
    pub("cmbe.methods.table.rowmore.necrotic.220", "32.0", "% of scored tissue", "Methods table, more-draws row: necrotic share of the scored tissue, 350 um of TF, vessels 220 um apart, mean of 88 draws";
        record = "refs/cmbe_record.md", says = "| Mean of more draws (160 at 140 um, 88 otherwise) | 1.4 | 12.3 | 32.0 | 39.9 |", kind = :result,
        backing = :output, file = "step3_array_220_cv0.7_n88.txt", anchor = r"^\s*350\s+[\d.]+\s+[\d.]+\s+[\d.]+ \([\d.]+-[\d.]+\)\s+([\d.]+) \(",
        script = "scripts/rule_in_array.jl 220 0.7 88",
        note = "Mean of the 350 um row over 88 draws (range in the bracket: 7.4-68.6; necrosis in all 88 draws). The 16-draw run prints 32.5."),
    pub("cmbe.methods.table.rowmore.necrotic.240", "39.9", "% of scored tissue", "Methods table, more-draws row: necrotic share of the scored tissue, 350 um of TF, vessels 240 um apart, mean of 88 draws";
        record = "refs/cmbe_record.md", says = "| Mean of more draws (160 at 140 um, 88 otherwise) | 1.4 | 12.3 | 32.0 | 39.9 |", kind = :result,
        backing = :output, file = "step3_array_240_cv0.7_n88.txt", anchor = r"^\s*350\s+[\d.]+\s+[\d.]+\s+[\d.]+ \([\d.]+-[\d.]+\)\s+([\d.]+) \(",
        script = "scripts/rule_in_array.jl 240 0.7 88",
        note = "Mean of the 350 um row over 88 draws (range in the bracket: 14.3-75.0; necrosis in all 88 draws). The 16-draw run prints 39.7."),
    pub("cmbe.methods.table.rowrat.ndraws", "16", "draws", "Methods table, rat-tumor oxygen row: number of draws of the shear rates";
        record = "refs/cmbe_record.md", says = "| Oxygen values measured in a rat tumor, 16 draws | 35 | 52 | 70 | 76 |", kind = :setting,
        backing = :output, file = "step3_array_140_cv0.7_measured.txt", anchor = r"; (\d+) independent draws$",
        script = "scripts/rule_in_array.jl 140 0.7 16 measured",
        note = "Line 3 of the 140 um run with the measured oxygen values; the runs at the other three spacings print the same count. scripts/aps_necrosis.jl measured uses the same 16 draws for the same arrays (expected/aps_necrosis_measured.txt lines 10-13)."),
    pub("cmbe.methods.table.rowrat.necrotic.140", "35", "% of scored tissue", "Methods table, rat-tumor oxygen row (26 mmHg, 10.7 mmHg/s): necrotic share of the scored tissue, 350 um of TF, vessels 140 um apart, mean of 16 draws";
        record = "refs/cmbe_record.md", says = "| Oxygen values measured in a rat tumor, 16 draws | 35 | 52 | 70 | 76 |", kind = :result,
        backing = :output, file = "step3_array_140_cv0.7_measured.txt", anchor = r"^\s*350\s+[\d.]+\s+[\d.]+\s+[\d.]+ \([\d.]+-[\d.]+\)\s+([\d.]+) \(",
        script = "scripts/rule_in_array.jl 140 0.7 16 measured",
        note = "The 350 um row prints 34.5 (range 8.2-71.2), half way between 34 and 35: the check counts a half either way, and the output, itself rounded to one decimal, does not say which whole number is nearer. Not the 34.5 of expected/aps_necrosis_measured.txt line 10: that is the mean over three TF lengths (250, 350 and 500 um), which the rows of this output give too (12.5, 34.5 and 56.4)."),
    pub("cmbe.methods.table.rowrat.necrotic.180", "52", "% of scored tissue", "Methods table, rat-tumor oxygen row (26 mmHg, 10.7 mmHg/s): necrotic share of the scored tissue, 350 um of TF, vessels 180 um apart, mean of 16 draws";
        record = "refs/cmbe_record.md", says = "| Oxygen values measured in a rat tumor, 16 draws | 35 | 52 | 70 | 76 |", kind = :result,
        backing = :output, file = "step3_array_measured.txt", anchor = r"^\s*350\s+[\d.]+\s+[\d.]+\s+[\d.]+ \([\d.]+-[\d.]+\)\s+([\d.]+) \(",
        script = "scripts/rule_in_array.jl 180 0.7 16 measured",
        note = "52.2 rounds to 52 (range 27.2-85.6). The mean over three TF lengths is 50.7 (expected/aps_necrosis_measured.txt line 11)."),
    pub("cmbe.methods.table.rowrat.necrotic.220", "70", "% of scored tissue", "Methods table, rat-tumor oxygen row (26 mmHg, 10.7 mmHg/s): necrotic share of the scored tissue, 350 um of TF, vessels 220 um apart, mean of 16 draws";
        record = "refs/cmbe_record.md", says = "| Oxygen values measured in a rat tumor, 16 draws | 35 | 52 | 70 | 76 |", kind = :result,
        backing = :output, file = "step3_array_220_cv0.7_measured.txt", anchor = r"^\s*350\s+[\d.]+\s+[\d.]+\s+[\d.]+ \([\d.]+-[\d.]+\)\s+([\d.]+) \(",
        script = "scripts/rule_in_array.jl 220 0.7 16 measured",
        note = "70.2 rounds to 70 (range 55.2-90.7). A total: 37.2% is necrotic with every vessel open (line 15 of the output). The mean over three TF lengths is 69.3 (expected/aps_necrosis_measured.txt line 12)."),
    pub("cmbe.methods.table.rowrat.necrotic.240", "76", "% of scored tissue", "Methods table, rat-tumor oxygen row (26 mmHg, 10.7 mmHg/s): necrotic share of the scored tissue, 350 um of TF, vessels 240 um apart, mean of 16 draws";
        record = "refs/cmbe_record.md", says = "| Oxygen values measured in a rat tumor, 16 draws | 35 | 52 | 70 | 76 |", kind = :result,
        backing = :output, file = "step3_array_240_cv0.7_measured.txt", anchor = r"^\s*350\s+[\d.]+\s+[\d.]+\s+[\d.]+ \([\d.]+-[\d.]+\)\s+([\d.]+) \(",
        script = "scripts/rule_in_array.jl 240 0.7 16 measured",
        note = "75.8 rounds to 76 (range 63.8-92.3). A total: 50.4% is necrotic with every vessel open (line 15 of the output). The mean over three TF lengths is 75.1 (expected/aps_necrosis_measured.txt line 13)."),
    pub("cmbe.methods.para1.necrotic_140_rounded", "4", "% of scored tissue", "Methods, paragraph 1: the abstract's necrotic share at 140 um (350 um of TF, 16 draws), as a whole percent";
        record = "refs/cmbe_record.md", says = "The 4% at 140 um rests on 16 draws, two of them unusually clotted;", kind = :result,
        backing = :output, file = "step3_array_140_cv0.7.txt", anchor = r"^\s*350\s+[\d.]+\s+[\d.]+\s+[\d.]+ \([\d.]+-[\d.]+\)\s+([\d.]+) \(",
        script = "scripts/rule_in_array.jl 140", note = "3.7 rounds to 4."),
    pub("cmbe.methods.para1.spacing_140", "140", "um", "Methods, paragraph 1: vessel spacing of the 4% value";
        record = "refs/cmbe_record.md", says = "The 4% at 140 um rests on 16 draws, two of them unusually clotted;", kind = :setting,
        backing = :output, file = "step3_array_140_cv0.7.txt", anchor = r"^array: \d+ vessels of radius [\d.]+ um, ([\d.]+) um apart",
        script = "scripts/rule_in_array.jl 140", note = "140.0 is written 140."),
    pub("cmbe.methods.para1.ndraws_16", "16", "draws", "Methods, paragraph 1: number of draws behind the 4% at 140 um";
        record = "refs/cmbe_record.md", says = "The 4% at 140 um rests on 16 draws, two of them unusually clotted;", kind = :setting,
        backing = :output, file = "step3_array_140_cv0.7.txt", anchor = r"; (\d+) independent draws$", script = "scripts/rule_in_array.jl 140",
        note = "'two of them unusually clotted' (spelled out, no entry) cannot be checked: per-draw values are not in the saved output (they go to results/step3_array_patterns_140_cv0.7.csv, not kept)."),
    pub("cmbe.methods.para1.ndraws_160", "160", "draws", "Methods, paragraph 1: number of draws of the larger run at 140 um";
        record = "refs/cmbe_record.md", says = "two of them unusually clotted; 160 draws give 1.4%. The 40% at", kind = :setting,
        backing = :output, file = "step3_array_140_cv0.7_n160.txt", anchor = r"; (\d+) independent draws$",
        script = "scripts/rule_in_array.jl 140 0.7 160",
        note = "Line 3 of the 160-draw run; second mention of cmbe.methods.table.rowmore.ndraws_at_140."),
    pub("cmbe.methods.para1.necrotic_140_160draws", "1.4", "% of scored tissue", "Methods, paragraph 1: necrotic share at 140 um (350 um of TF), mean of 160 draws";
        record = "refs/cmbe_record.md", says = "two of them unusually clotted; 160 draws give 1.4%. The 40% at", kind = :result,
        backing = :output, file = "step3_array_140_cv0.7_n160.txt", anchor = r"^\s*350\s+[\d.]+\s+[\d.]+\s+[\d.]+ \([\d.]+-[\d.]+\)\s+([\d.]+) \(",
        script = "scripts/rule_in_array.jl 140 0.7 160",
        note = "Mean of the 350 um row of the 160-draw run; second mention of cmbe.methods.table.rowmore.necrotic.140. The 16-draw run prints 3.7."),
    pub("cmbe.methods.para1.necrotic_240_rounded", "40", "% of scored tissue", "Methods, paragraph 1: the abstract's necrotic share at 240 um (350 um of TF, 16 draws), as a whole percent";
        record = "refs/cmbe_record.md", says = "two of them unusually clotted; 160 draws give 1.4%. The 40% at", kind = :result, backing = :output,
        file = "step3_array_240_cv0.7.txt", anchor = r"^\s*350\s+[\d.]+\s+[\d.]+\s+[\d.]+ \([\d.]+-[\d.]+\)\s+([\d.]+) \(",
        script = "scripts/rule_in_array.jl 240", note = "39.7 rounds to 40. With 88 draws the same row prints 39.9 (expected/step3_array_240_cv0.7_n88.txt), which rounds to 40 as well."),
    pub("cmbe.methods.para1.spacing_240", "240", "um", "Methods, paragraph 1: vessel spacing of the 40% value";
        record = "refs/cmbe_record.md", says = "240 um does not move. With oxygen values measured in a rat tumor", kind = :setting, backing = :output,
        file = "step3_array_240_cv0.7.txt", anchor = r"^array: \d+ vessels of radius [\d.]+ um, ([\d.]+) um apart",
        script = "scripts/rule_in_array.jl 240", note = "240.0 is written 240."),
    pub("cmbe.methods.para1.rat_wall_po2", "26", "mmHg", "Methods, paragraph 1: oxygen pressure measured next to flowing vessels of a rat tumor (Dewhirst 1992), the vessel-wall value of the measured oxygen set";
        record = "refs/cmbe_record.md", says = "With oxygen values measured in a rat tumor (26 mmHg next to flowing vessels,", kind = :external,
        backing = :output, file = "aps_necrosis_measured.txt", anchor = r"oxygen values measured in a tumour: ([\d.]+) mmHg at the vessel wall",
        script = "scripts/aps_necrosis.jl measured",
        note = "Literature value used as an input (scripts/aps_necrosis.jl line 61); 26.0 is written 26."),
    pub("cmbe.methods.para1.rat_consumption", "10.7", "mmHg/s", "Methods, paragraph 1: oxygen consumption measured in a rat tumor (Dewhirst 1994), the consumption of the measured oxygen set";
        record = "refs/cmbe_record.md", says = "10.7 mmHg/s; Dewhirst 1992, 1994) one vessel supplies only 88 um,", kind = :external,
        backing = :output, file = "aps_necrosis_measured.txt", anchor = r"at the vessel wall, consumption ([\d.]+) mmHg/s",
        script = "scripts/aps_necrosis.jl measured", note = "Literature value used as an input (scripts/aps_necrosis.jl line 61)."),
    pub("cmbe.methods.para1.rat_one_vessel_reach", "88", "um", "Methods, paragraph 1: reach of one vessel (axis to where tissue falls below 0.7 mmHg) with the rat-tumor oxygen values";
        record = "refs/cmbe_record.md", says = "10.7 mmHg/s; Dewhirst 1992, 1994) one vessel supplies only 88 um,", kind = :result, backing = :output,
        file = "aps_scale.txt", anchor = r"measured in tumours \([^)]*\) ([\d.]+) um$", script = "scripts/aps_scale.jl",
        note = "87.9 (radial solver) rounds to 88. Grid values of the same reach: 88.2 and 88.8 um (expected/aps_necrosis_measured.txt line 5). See discrepancies."),
    pub("cmbe.methods.para1.rat_noclot_necrotic.220", "37", "% of tissue", "Methods, paragraph 1: necrotic share with the rat-tumor oxygen values and no vessel clotted, vessels 220 um apart";
        record = "refs/cmbe_record.md", says = "one vessel supplies only 88 um, and 37% and 50% of the tissue is", kind = :result,
        backing = :output, file = "step3_array_220_cv0.7_measured.txt", anchor = r"^with no vessel blocked, ([\d.]+)% of the scored tissue is necrotic already",
        script = "scripts/rule_in_array.jl 220 0.7 16 measured",
        note = "37.2 rounds to 37. Line 15 of the output: the share of the scored tissue below 0.7 mmHg in one oxygen solve with every vessel open (scripts/rule_in_array.jl lines 173-183). Repeated in docs/applications.md."),
    pub("cmbe.methods.para1.rat_noclot_necrotic.240", "50", "% of tissue", "Methods, paragraph 1: necrotic share with the rat-tumor oxygen values and no vessel clotted, vessels 240 um apart";
        record = "refs/cmbe_record.md", says = "one vessel supplies only 88 um, and 37% and 50% of the tissue is", kind = :result,
        backing = :output, file = "step3_array_240_cv0.7_measured.txt", anchor = r"^with no vessel blocked, ([\d.]+)% of the scored tissue is necrotic already",
        script = "scripts/rule_in_array.jl 240 0.7 16 measured",
        note = "50.4 rounds to 50 (line 15 of the output; see cmbe.methods.para1.rat_noclot_necrotic.220)."),
    pub("cmbe.methods.para1.rat_noclot_spacing.220", "220", "um", "Methods, paragraph 1: vessel spacing of the 37% necrotic with no clot";
        record = "refs/cmbe_record.md", says = "necrotic at 220 and 240 um with no clot at all.", kind = :setting,
        backing = :output, file = "step3_array_220_cv0.7_measured.txt", anchor = r"^array: \d+ vessels of radius [\d.]+ um, ([\d.]+) um apart",
        script = "scripts/rule_in_array.jl 220 0.7 16 measured",
        note = "Header line of the run; 220.0 is written 220."),
    pub("cmbe.methods.para1.rat_noclot_spacing.240", "240", "um", "Methods, paragraph 1: vessel spacing of the 50% necrotic with no clot";
        record = "refs/cmbe_record.md", says = "necrotic at 220 and 240 um with no clot at all.", kind = :setting,
        backing = :output, file = "step3_array_240_cv0.7_measured.txt", anchor = r"^array: \d+ vessels of radius [\d.]+ um, ([\d.]+) um apart",
        script = "scripts/rule_in_array.jl 240 0.7 16 measured",
        note = "Header line of the run; 240.0 is written 240."),
    pub("cmbe.methods.para1.abstract_4pct", "4", "% of scored tissue", "Methods, paragraph 1, second mention ('The abstract's 4% and 40%'): necrotic share at 140 um, 350 um of TF, 16 draws";
        record = "refs/cmbe_record.md", says = "with no clot at all. The abstract's 4% and 40% illustrate one, probably", kind = :result,
        backing = :output, file = "step3_array_140_cv0.7.txt", anchor = r"^\s*350\s+[\d.]+\s+[\d.]+\s+[\d.]+ \([\d.]+-[\d.]+\)\s+([\d.]+) \(",
        script = "scripts/rule_in_array.jl 140", note = "3.7 rounds to 4; second mention of the same number."),
    pub("cmbe.methods.para1.abstract_40pct", "40", "% of scored tissue", "Methods, paragraph 1, second mention ('The abstract's 4% and 40%'): necrotic share at 240 um, 350 um of TF, 16 draws";
        record = "refs/cmbe_record.md", says = "with no clot at all. The abstract's 4% and 40% illustrate one, probably", kind = :result,
        backing = :output, file = "step3_array_240_cv0.7.txt", anchor = r"^\s*350\s+[\d.]+\s+[\d.]+\s+[\d.]+ \([\d.]+-[\d.]+\)\s+([\d.]+) \(",
        script = "scripts/rule_in_array.jl 240", note = "39.7 rounds to 40; second mention of the same number."),
    pub("cmbe.methods.limits.thresholds_high_pct_low", "3", "%", "Methods, other limits: lower end of 'thresholds are about 3 to 6% high' (200 um patch: usual grid against finer grids)";
        record = "refs/cmbe_record.md", says = "the abstract's thresholds are about 3 to 6% high (finer grids", kind = :derived, backing = :notes,
        note = "refs/step2_notes.md:189. No output prints it; it follows from expected/grid_check.txt line 5 (28.06/27.22 = 1.031)."),
    pub("cmbe.methods.limits.thresholds_high_pct_high", "6", "%", "Methods, other limits: upper end of 'thresholds are about 3 to 6% high' (100 um of TF in the 20 um channel: 19.4 1/s against about 18.3 on fine grids)";
        record = "refs/cmbe_record.md", says = "the abstract's thresholds are about 3 to 6% high (finer grids", kind = :derived, backing = :notes,
        note = "refs/step3_notes.md:635. Notes only: the 18.3 1/s comes from a side run that is not in the repository (also refs/step2_notes.md lines 37-39)."),
    pub("cmbe.methods.limits.fine_grid_threshold.cells_2p5um", "27.5", "1/s", "Methods, other limits: threshold of the 200 um patch (200 um channel) with cells 2.5 um long";
        record = "refs/cmbe_record.md", says = "give 27.5 and 27.2 1/s for the fitted 28); clotting onset is treated as blockage", kind = :result,
        backing = :output, file = "grid_check.txt", anchor = r"^\s*200 um\s+200 um\s+[\d.]+\s+([\d.]+)\s+-?[\d.]+%", script = "scripts/grid_check.jl",
        note = "27.49 rounds to 27.5."),
    pub("cmbe.methods.limits.fine_grid_threshold.cells_1p25um", "27.2", "1/s", "Methods, other limits: threshold of the 200 um patch (200 um channel) with cells 1.25 um long";
        record = "refs/cmbe_record.md", says = "give 27.5 and 27.2 1/s for the fitted 28); clotting onset is treated as blockage", kind = :result,
        backing = :output, file = "grid_check.txt", anchor = r"^\s*200 um\s+200 um\s+[\d.]+\s+[\d.]+\s+-?[\d.]+%\s+([\d.]+)\s+-?[\d.]+%",
        script = "scripts/grid_check.jl", note = "27.22 rounds to 27.2."),
    pub("cmbe.methods.limits.fitted_threshold", "28", "1/s", "Methods, other limits: the fitted threshold of the 200 um patch on the usual grid (cells 5 um long)";
        record = "refs/cmbe_record.md", says = "give 27.5 and 27.2 1/s for the fitted 28); clotting onset is treated as blockage", kind = :result,
        backing = :output, file = "grid_check.txt", anchor = r"^\s*200 um\s+200 um\s+([\d.]+)\s", script = "scripts/grid_check.jl",
        note = "28.06 rounds to 28; expected/step2_cross_check.txt line 5 prints the same threshold as 28.0."),
    pub("cmbe.methods.limits.fibrin_closes_low", "27", "% of vessels in which clotting starts", "Methods, other limits: lower estimate of the share of started vessels that a first fibrin model closes (250 um of vessel after the patch, 350 um of TF)";
        record = "refs/cmbe_record.md", says = "closes 27% to 68% of such vessels); platelets are absent", kind = :result, backing = :output,
        file = "step4.txt", anchor = r"clotting starts, between (\d+)% and \d+% would close", script = "scripts/step4.jl",
        note = "Printed from computed estimates (scripts/step4.jl line 469); also the 250 um row, line 126."),
    pub("cmbe.methods.limits.fibrin_closes_high", "68", "% of vessels in which clotting starts", "Methods, other limits: upper estimate of the share of started vessels that a first fibrin model closes (250 um of vessel after the patch, 350 um of TF)";
        record = "refs/cmbe_record.md", says = "closes 27% to 68% of such vessels); platelets are absent", kind = :result, backing = :output,
        file = "step4.txt", anchor = r"clotting starts, between \d+% and (\d+)% would close", script = "scripts/step4.jl",
        note = "Printed from computed estimates (scripts/step4.jl line 469); also the 250 um row, line 126."),
    pub("cmbe.methods.limits.prp_patch_um", "200", "um", "Methods, other limits: patch length of Shen et al.'s platelet-rich-plasma result";
        record = "refs/cmbe_record.md", says = "platelets are absent (in platelet-rich plasma Shen's 200 um patch", kind = :external,
        backing = :notes,
        note = "refs/step2_targets.md:14. Literature condition (target T4 of the notes); no output echoes a platelet-rich-plasma case."),
    pub("cmbe.methods.limits.prp_threshold_low", "60", "1/s", "Methods, other limits: lower end of the shear rate up to which Shen's 200 um patch clots in platelet-rich plasma";
        record = "refs/cmbe_record.md", says = "clots up to about 60 to 70 1/s); the model fails without flow", kind = :external, backing = :none,
        note = "Nothing in the repository states 60 to 70 1/s: the notes give 'initiation at 20, no initiation at 80' (refs/step2_targets.md line 14). See discrepancies."),
    pub("cmbe.methods.limits.prp_threshold_high", "70", "1/s", "Methods, other limits: upper end of the shear rate up to which Shen's 200 um patch clots in platelet-rich plasma";
        record = "refs/cmbe_record.md", says = "clots up to about 60 to 70 1/s); the model fails without flow", kind = :external, backing = :none,
        note = "Nothing in the repository states 60 to 70 1/s: the notes give 'initiation at 20, no initiation at 80' (refs/step2_targets.md line 14). See discrepancies."),
    pub("cmbe.repro.threshold.tf100", "14.6", "1/s", "Reproduction table: model threshold shear rate, 100 um patch, 200 um channel";
        record = "refs/cmbe_record.md", says = "| 14.6, 28.0 (fitted), 41.4 1/s; 290 um at 40 1/s; the comparison with Bouchnita and Shen |",
        kind = :result, backing = :output, file = "step2_cross_check.txt", anchor = r"^\s*patch 100 um: ([\d.]+) 1/s",
        script = "scripts/cross_check.jl", note = "Also line 10. refs/step2_notes.md line 76 gives 14.53 from scripts/step2.jl. See discrepancies."),
    pub("cmbe.repro.threshold.tf200_fitted", "28.0", "1/s", "Reproduction table: model threshold shear rate, 200 um patch, 200 um channel (fitted)";
        record = "refs/cmbe_record.md", says = "| 14.6, 28.0 (fitted), 41.4 1/s; 290 um at 40 1/s; the comparison with Bouchnita and Shen |",
        kind = :result, backing = :output, file = "step2_cross_check.txt", anchor = r"^\s*patch 200 um: ([\d.]+) 1/s",
        script = "scripts/cross_check.jl", note = "Also lines 11 and 15. expected/grid_check.txt line 5 prints 28.06. See discrepancies."),
    pub("cmbe.repro.threshold.tf300", "41.4", "1/s", "Reproduction table: model threshold shear rate, 300 um patch, 200 um channel";
        record = "refs/cmbe_record.md", says = "| 14.6, 28.0 (fitted), 41.4 1/s; 290 um at 40 1/s; the comparison with Bouchnita and Shen |",
        kind = :result, backing = :output, file = "step2_cross_check.txt", anchor = r"^\s*patch 300 um: ([\d.]+) 1/s",
        script = "scripts/cross_check.jl", note = "Also line 12. refs/step2_notes.md line 29 gives 41.32. See discrepancies."),
    pub("cmbe.repro.threshold_patch_at_40", "290", "um", "Reproduction table: the model's threshold patch length at 40 1/s";
        record = "refs/cmbe_record.md", says = "| 14.6, 28.0 (fitted), 41.4 1/s; 290 um at 40 1/s; the comparison with Bouchnita and Shen |",
        kind = :result, backing = :output, file = "step2_cross_check.txt", anchor = r"the model's is about (\d+) um",
        script = "scripts/cross_check.jl",
        note = "A straight line between the 200 and 300 um thresholds (scripts/cross_check.jl line 46), rounded to a whole um."),
    pub("cmbe.repro.threshold_patch_shear", "40", "1/s", "Reproduction table: shear rate at which the model's threshold patch (290 um) is read";
        record = "refs/cmbe_record.md", says = "| 14.6, 28.0 (fitted), 41.4 1/s; 290 um at 40 1/s; the comparison with Bouchnita and Shen |",
        kind = :setting, backing = :output, file = "step2_cross_check.txt", anchor = r"^\s*at ([\d.]+) 1/s: reported threshold patch about",
        script = "scripts/cross_check.jl", note = "Fixed text of scripts/cross_check.jl line 47 and the input of the interpolation on line 46."),
    pub("cmbe.repro.rule_coefficient.channel_200um", "0.14", "1/s per um", "Reproduction table: the rule's coefficient in the 200 um channel (threshold shear rate per um of TF-exposing length)";
        record = "refs/cmbe_record.md", says = "| 0.14 and 0.18 1/s per um | scripts/step2.jl, notes in refs/step2_notes.md |", kind = :derived,
        backing = :none,
        note = "Printed nowhere, and not in refs/step2_notes.md, which the record names. It equals 28.0/200 (expected/step2_cross_check.txt line 5); 14.6/100 = 0.146 and 41.4/300 = 0.138. See discrepancies."),
    pub("cmbe.repro.rule_coefficient.vessel_20um", "0.18", "1/s per um", "Reproduction table: the rule's coefficient in a 20 um vessel (threshold shear rate per um of TF-exposing length)";
        record = "refs/cmbe_record.md", says = "| 0.14 and 0.18 1/s per um | scripts/step2.jl, notes in refs/step2_notes.md |", kind = :result,
        backing = :output, file = "step3_chain.txt", anchor = r"^\s*TF length 400\s+um: [\d.]+ 1/s\s+\(([\d.]+) 1/s per um\)",
        script = "scripts/necrosis_chain.jl",
        note = "Not from scripts/step2.jl or refs/step2_notes.md as the record says: printed by scripts/necrosis_chain.jl, 400 um row (the four rows give 0.194, 0.186, 0.18, 0.174). See discrepancies."),
    pub("cmbe.repro.array.threshold_tf350", "63.0", "1/s", "Reproduction table: threshold shear rate for 350 um of TF in the 20 um channel, as used in the vessel arrays";
        record = "refs/cmbe_record.md", says = "| 63.0 1/s at 350 um; 50.7% of vessels clotted; necrosis 3.7% (140 um) and 39.7% (240 um) |",
        kind = :result, backing = :output, file = "step3_array_140_cv0.7.txt", anchor = r"^\s*350\s+([\d.]+)\s+[\d.]+\s+[\d.]+ \(",
        script = "scripts/rule_in_array.jl 140",
        note = "A straight line between the script's 200 and 400 um thresholds (37.0 and 71.7 1/s; scripts/rule_in_array.jl lines 81-84). Same on line 24 of the eight files with the default oxygen values (line 25 in the four with the measured ones); expected/grid_check.txt line 7 prints 63.04 and refs/step2_notes.md line 30 gives 62.93 (see discrepancies)."),
    pub("cmbe.repro.array.tf_length", "350", "um", "Reproduction table: TF length at which the threshold is 63.0 1/s";
        record = "refs/cmbe_record.md", says = "| 63.0 1/s at 350 um; 50.7% of vessels clotted; necrosis 3.7% (140 um) and 39.7% (240 um) |",
        kind = :setting, backing = :output, file = "step3_array_140_cv0.7.txt", anchor = r"^\s*(350)\s+[\d.]+\s+[\d.]+\s+[\d.]+ \(",
        script = "scripts/rule_in_array.jl 140",
        note = "Row label: the capture group is a literal. The 63.1 1/s on line 13 is the median shear rate, not a second threshold value."),
    pub("cmbe.repro.array.vessels_clotted_pct", "50.7", "% of the inner 19 vessels", "Reproduction table: share of the scored vessels that clot with 350 um of TF, mean of 16 draws";
        record = "refs/cmbe_record.md", says = "| 63.0 1/s at 350 um; 50.7% of vessels clotted; necrosis 3.7% (140 um) and 39.7% (240 um) |",
        kind = :result, backing = :output, file = "step3_array_140_cv0.7.txt", anchor = r"^\s*350\s+[\d.]+\s+[\d.]+\s+([\d.]+) \(",
        script = "scripts/rule_in_array.jl 140", note = "Mean of the 350 um row (range in the bracket); identical in the four 16-draw files with the default values and the four with the measured ones (50.9 with 160 draws, 52.1 with 88)."),
    pub("cmbe.repro.array.necrotic_140", "3.7", "% of scored tissue", "Reproduction table: necrotic share of the scored tissue, 350 um of TF, vessels 140 um apart, mean of 16 draws";
        record = "refs/cmbe_record.md", says = "| 63.0 1/s at 350 um; 50.7% of vessels clotted; necrosis 3.7% (140 um) and 39.7% (240 um) |",
        kind = :result, backing = :output, file = "step3_array_140_cv0.7.txt",
        anchor = r"^\s*350\s+[\d.]+\s+[\d.]+\s+[\d.]+ \([\d.]+-[\d.]+\)\s+([\d.]+) \(", script = "scripts/rule_in_array.jl 140",
        note = "The abstract rounds it to 4%."),
    pub("cmbe.repro.array.spacing_140", "140", "um", "Reproduction table: vessel spacing of the 3.7% value";
        record = "refs/cmbe_record.md", says = "| 63.0 1/s at 350 um; 50.7% of vessels clotted; necrosis 3.7% (140 um) and 39.7% (240 um) |",
        kind = :setting, backing = :output, file = "step3_array_140_cv0.7.txt",
        anchor = r"^array: \d+ vessels of radius [\d.]+ um, ([\d.]+) um apart", script = "scripts/rule_in_array.jl 140",
        note = "140.0 is written 140."),
    pub("cmbe.repro.array.necrotic_240", "39.7", "% of scored tissue", "Reproduction table: necrotic share of the scored tissue, 350 um of TF, vessels 240 um apart, mean of 16 draws";
        record = "refs/cmbe_record.md", says = "| 63.0 1/s at 350 um; 50.7% of vessels clotted; necrosis 3.7% (140 um) and 39.7% (240 um) |",
        kind = :result, backing = :output, file = "step3_array_240_cv0.7.txt",
        anchor = r"^\s*350\s+[\d.]+\s+[\d.]+\s+[\d.]+ \([\d.]+-[\d.]+\)\s+([\d.]+) \(", script = "scripts/rule_in_array.jl 240",
        note = "The abstract rounds it to 40%."),
    pub("cmbe.repro.array.spacing_240", "240", "um", "Reproduction table: vessel spacing of the 39.7% value";
        record = "refs/cmbe_record.md", says = "| 63.0 1/s at 350 um; 50.7% of vessels clotted; necrosis 3.7% (140 um) and 39.7% (240 um) |",
        kind = :setting, backing = :output, file = "step3_array_240_cv0.7.txt",
        anchor = r"^array: \d+ vessels of radius [\d.]+ um, ([\d.]+) um apart", script = "scripts/rule_in_array.jl 240",
        note = "240.0 is written 240."),
    pub("cmbe.repro.array.script_arg_140", "140", "um", "Reproduction table, Script column: argument of scripts/rule_in_array.jl (vessel spacing)";
        record = "refs/cmbe_record.md", says = "| scripts/rule_in_array.jl 140, 240 |", kind = :setting, backing = :output,
        file = "step3_array_140_cv0.7.txt", anchor = r"^array: \d+ vessels of radius [\d.]+ um, ([\d.]+) um apart",
        script = "scripts/rule_in_array.jl 140", note = "A command-line argument; the header line of the output echoes it (140.0)."),
    pub("cmbe.repro.array.script_arg_240", "240", "um", "Reproduction table, Script column: argument of scripts/rule_in_array.jl (vessel spacing)";
        record = "refs/cmbe_record.md", says = "| scripts/rule_in_array.jl 140, 240 |", kind = :setting, backing = :output,
        file = "step3_array_240_cv0.7.txt", anchor = r"^array: \d+ vessels of radius [\d.]+ um, ([\d.]+) um apart",
        script = "scripts/rule_in_array.jl 240", note = "A command-line argument; the header line of the output echoes it (240.0)."),
    pub("cmbe.repro.rerun.script_arg_140", "140", "um", "Reproduction paragraph: argument of the rerun `rule_in_array.jl 140` (vessel spacing)";
        record = "refs/cmbe_record.md",
        says = "`rule_in_array.jl 140` and `rule_in_array.jl 240` wrote files byte-identical to the three saved outputs", kind = :setting,
        backing = :output, file = "step3_array_140_cv0.7.txt", anchor = r"^array: \d+ vessels of radius [\d.]+ um, ([\d.]+) um apart",
        script = "scripts/rule_in_array.jl 140",
        note = "A command-line argument; the header line of the output echoes it (140.0). That the rerun was byte-identical is a statement about a past run with no log in the repository."),
    pub("cmbe.repro.rerun.script_arg_240", "240", "um", "Reproduction paragraph: argument of the rerun `rule_in_array.jl 240` (vessel spacing)";
        record = "refs/cmbe_record.md",
        says = "`rule_in_array.jl 140` and `rule_in_array.jl 240` wrote files byte-identical to the three saved outputs", kind = :setting,
        backing = :output, file = "step3_array_240_cv0.7.txt", anchor = r"^array: \d+ vessels of radius [\d.]+ um, ([\d.]+) um apart",
        script = "scripts/rule_in_array.jl 240",
        note = "A command-line argument; the header line of the output echoes it (240.0). That the rerun was byte-identical is a statement about a past run with no log in the repository."),

    # ---- APS 2027: the abstract as submitted, title and methods (refs/aps_record.md)
    pub("aps.intro.rule.one.vessel", "one", "vessel", "Word-form number: the earlier (CMBE, 'January') rule gives clotting onset for one vessel at a time, from that vessel's own wall shear rate and TF-exposing length (each vessel counted alone)";
        record = "refs/aps_record.md",
        says = "gives clotting onset in one vessel from wall shear rate and TF-exposing length. Objective: for a digital", kind = :setting,
        backing = :notes,
        note = "refs/aps_notes.md:20. Word-form number; no numeral in the abstract and nothing numeric to pin. Entered because the list carries word-form numbers (drop it if only numerals are wanted). The saved outputs show the one-vessel rule in words only: expected/aps_cascade.txt:3 states the rule for 'a 20 um vessel', expected/aps_summary.txt:6 labels its count 'each vessel alone (January count)'. The record's own Methods say 'The CMBE rule decides clotting onset for one vessel' (refs/aps_record.md:55). The unit tests exercise the per-vessel count (redistribute = false, test/runtests.jl:1351, section 'network: clots, and the blood that finds another way') but none states the number."),
    pub("aps.methods.lattice.dim.2d", "2", "dimensions", "Dimension of the planar lattices in which the clot rule was run on Poiseuille flow: '2-D' (two-dimensional), the honeycomb of step 7 and the same honeycomb periodic across the flow; the lower of the two lattice dimensions";
        record = "refs/aps_record.md", says = "Methods: Poiseuille flow in two- and three-dimensional (2-D, 3-D) lattices with", kind = :setting,
        backing = :output, file = "aps_net3d.txt", anchor = r"^\s+(\d)-D honeycomb of step 7 \(sides open\)\s+\d+\s+\d+\s",
        script = "scripts/aps_net3d.jl",
        note = "Exact. A dimension label, not a computed value: the row name is a literal string (scripts/aps_net3d.jl:117) on the table row of the network the script builds with honeycomb_network(8, 14) (:96); the segment and scored counts on the row are computed (:133). The capture is the label's digit, so the anchor only proves the row is still there; the column pattern after the label keeps it to the table row (the label recurs on lines 21 and 63). Same statement elsewhere, all literal: line 6 of the file ('2-D, degree 3: honeycomb periodic across') and expected/aps_summary.txt:4 ('the 2-D honeycomb of step 7'); line 1 of the file says 'two and three dimensions' in words. The abstract states this number twice in the quote, as the word 'two-' and as '2-D'; one entry covers both."),
    pub("aps.methods.lattice.dim.3d", "3", "dimensions", "Dimension of the spatial lattices in which the clot rule was run on Poiseuille flow: '3-D' (three-dimensional), the lattice with 3 segments per junction joined in three dimensions and the diamond lattice; the higher of the two lattice dimensions";
        record = "refs/aps_record.md", says = "Methods: Poiseuille flow in two- and three-dimensional (2-D, 3-D) lattices with", kind = :setting,
        backing = :output, file = "aps_net3d.txt", anchor = r"^\s+(\d)-D, degree \d+\s+\d+\s+\d+\s", script = "scripts/aps_net3d.jl",
        note = "Exact. A dimension label: the row name is a literal string (scripts/aps_net3d.jl:119) on the table row of the lattice built with chain_lattice_network(12, 8, 8; turn = true) (:102). The anchor selects the '3-D, degree 3' row (line 7); the diamond rows (lines 8-9) are also labelled '3-D'. A unit test checks that this constructor's lattice spans the third direction (test/runtests.jl:1571, section '3-D networks: structure, equal shear rates and conservation'). Also expected/aps_summary.txt:57 ('3-D lattice with 3 vessels per junction', literal heading). The abstract states this number twice in the quote, as the word 'three-' and as '3-D'; one entry covers both."),
    pub("aps.methods.junction.degree.low", "3", "vessels per junction", "Smaller of the two junction degrees of the lattices: 3 segments meet at every junction (the 2-D honeycombs and the 3-D lattice of parts B and C, which includes the 1,001,275-segment network)";
        record = "refs/aps_record.md", says = "in two- and three-dimensional (2-D, 3-D) lattices with 3 or 4 vessels per", kind = :setting,
        backing = :output, file = "aps_net3d.txt", anchor = r"^\s+\d-D, degree (\d+)\s+\d+\s+\d+\s", script = "scripts/aps_net3d.jl",
        note = "Exact. The row name 'degree 3' is a literal string (scripts/aps_net3d.jl:119); the code's enforcement of the degree is in the unit tests: section '3-D networks: structure, equal shear rates and conservation' (test/runtests.jl:1558, 'three segments at every junction') and, for the honeycomb, section 'network: the honeycomb' (:1297). Line 6 of the file is the 2-D lattice of the same degree. The abstract's own wording is on expected/aps_summary.txt:39 ('3 or 4 vessels per junction', literal heading; tested alternative anchor: ^B\\. Two and three dimensions, (\\d+) or \\d+ vessels per junction). The quote also contains the '3' of '3-D'; this entry is the '3' of '3 or 4 vessels per' (the word 'junction' follows on the record's next line)."),
    pub("aps.methods.junction.degree.high", "4", "vessels per junction", "Larger of the two junction degrees of the lattices: 4 segments meet at every inner junction (the 3-D diamond lattice of part B)";
        record = "refs/aps_record.md", says = "in two- and three-dimensional (2-D, 3-D) lattices with 3 or 4 vessels per", kind = :setting,
        backing = :output, file = "aps_net3d.txt", anchor = r"^\s+\d-D, degree (\d+): diamond\s+\d+\s+\d+\s", script = "scripts/aps_net3d.jl",
        note = "Exact. The row name 'degree 4: diamond' is a literal string (scripts/aps_net3d.jl:120) on the row of diamond_network(3, 3, 17) (:103); enforced by the unit test 'four segments at every inner junction' (test/runtests.jl:1576, section '3-D networks: structure, equal shear rates and conservation'). Line 9 of the file is the same lattice with a wider width spread. Also expected/aps_summary.txt:39 (tested alternative anchor: ^B\\. Two and three dimensions, \\d+ or (\\d+) vessels per junction)."),
    pub("aps.methods.segments.min", "167", "segments", "Lower end of the stated range of network sizes: number of segments of the 2-D honeycomb of step 7 (8 by 14, 79 scored inner segments), the network of part A and the smallest of part B";
        record = "refs/aps_record.md", says = "junction (167-1,001,275 segments; mean shear 77/s). The rule was applied and flow recomputed until",
        kind = :setting, backing = :output, file = "aps_cascade.txt", anchor = r"^the network: a honeycomb of (\d+) segments",
        script = "scripts/aps_cascade.jl",
        note = "Exact. Computed, not typed: the script prints nsegments of the honeycomb it builds (base.ns, scripts/aps_cascade.jl:94 and :128), so a change to the lattice constructor moves it. Printed again, also computed, at expected/aps_net3d.txt:5 (segments column) and expected/aps_flowo2.txt:3 (the same 8-by-14 honeycomb in part D's layout). See discrepancies: part 5 of this same file also runs a honeycomb of 89 segments (line 159), below the stated lower end."),
    pub("aps.methods.segments.max", "1,001,275", "segments", "Upper end of the stated range of network sizes: number of segments of the largest network of part C, the 3-D lattice with 3 vessels per junction at n = 110 (a cube 11.0 mm on a side)";
        record = "refs/aps_record.md", says = "junction (167-1,001,275 segments; mean shear 77/s). The rule was applied and flow recomputed until",
        kind = :setting, backing = :output, file = "aps_scale.txt", anchor = r"^the largest network: (\d+) segments", script = "scripts/aps_scale.jl",
        note = "Exact; the file prints the count without thousands commas (1001275). Computed: nsegments of chain_lattice_network(110, 110, 110) (scripts/aps_scale.jl:104-105, printed at :168); n^2(3n+1)/4 at n = 110 (refs/aps_notes.md:1255). Printed again on the table row of that network (line 21 of the file) and at expected/aps_summary.txt:76."),
    pub("aps.methods.shear.mean", "77", "1/s", "Mean wall shear rate over the scored (inner) segments of a network with every segment open: the target to which the driving pressure of each width draw is set, in every network";
        record = "refs/aps_record.md", says = "junction (167-1,001,275 segments; mean shear 77/s). The rule was applied and flow recomputed until",
        kind = :setting, backing = :output, file = "aps_cascade.txt", anchor = r"mean wall shear rate of the \d+ scored inner segments ([\d.]+) 1/s",
        script = "scripts/aps_cascade.jl",
        note = "Exact (printed as 77.0). A target echoed from the code, not a measured mean: the constant MEAN_SHEAR = 77.0 (scripts/aps_cascade.jl:47) is the mean shear rate for which pressure_for_mean_shear sets each draw's driving pressure (:101) and the value the line prints (:129). Each part types the value again: expected/aps_net3d.txt:3 prints '77.0 1/s' from scripts/aps_net3d.jl:42 (tested alternative anchor: ^the networks \\(widths log-normal; mean wall shear rate of the scored segments ([\\d.]+) 1/s\\)); expected/aps_flowo2.txt:3 prints '77 1/s' as literal text (scripts/aps_flowo2.jl:138; the value used is typed at :101, and again at scripts/aps_flowo2_budget.jl:97, scripts/aps_necrosis.jl:298 and scripts/aps_slab3d.jl:74); part C sets it at scripts/aps_scale.jl:47 and :111 and no line of expected/aps_scale.txt prints it. Seven scripts type 77.0 separately, so this pin covers part A only. Origin: the human melanoma mean of Fisher 2016 (refs/aps_record.md:73-74), a literature value used as an input."),
    pub("aps.methods.o2ref.dim", "2", "dimensions", "Dimension of the reference ('full') oxygen model against which the fast rules are tested: steady diffusion with Michaelis-Menten consumption on a 2-D slice of tissue, each segment a disc (part D)";
        record = "refs/aps_record.md", says = "Reference: 2-D oxygen diffusion with Michaelis-Menten consumption on 2-4-um grids, segments as discs",
        kind = :setting, backing = :output, file = "aps_slab3d.txt",
        anchor = r"^\s+default, every segment open: \d-D slab [\d.]+% against part D's (\d)-D discs", script = "scripts/aps_slab3d.jl",
        note = "Exact. A dimension label in literal text (scripts/aps_slab3d.jl:259-260). This is the only place in the saved outputs that writes part D's reference as '2-D' in numerals; the label is on lines 120-125 and the anchor takes the 'default, every segment open' row. Part D's own output (expected/aps_necrosis.txt) never prints the dimension; expected/aps_summary.txt:89 says 'the full model in two dimensions, section D' in words. The quote also contains the '2' of '2-4-um' (entry aps.methods.o2ref.cell.min); this entry is the '2' of '2-D'."),
    pub("aps.methods.o2ref.cell.min", "2", "um", "Finer of the two cell sizes of the reference oxygen grid ('2-4-um grids'): square cells of 2 um, used for the vessel arrays (and for a grid check on 16 of the networks)";
        record = "refs/aps_record.md", says = "oxygen diffusion with Michaelis-Menten consumption on 2-4-um grids, segments as discs",
        kind = :setting, backing = :output, file = "aps_necrosis.txt",
        anchor = r"^Part 2\. The vessel arrays of the January abstract \(the full model on cells of (\d+) um;", script = "scripts/aps_necrosis.jl",
        note = "Exact. The heading is literal text (scripts/aps_necrosis.jl:200); the grid itself is set at :204 (array_geometry(s, 2um)). The notes read '2-4-um grids' as 'square cells of 2 um (arrays) or 4 um (networks)' (refs/aps_notes.md:325). The networks were also run on 2-um cells as a grid check, 16 of them (line 47 of the file, 'cells of 4 um minus cells of 2 um on the same 16 networks'; scripts/aps_necrosis.jl:397). The record's own Methods say '2-4 um cells' (refs/aps_record.md:78)."),
    pub("aps.methods.o2ref.cell.max", "4", "um", "Coarser of the two cell sizes of the reference oxygen grid ('2-4-um grids'): square cells of 4 um, used for the networks after the cascade";
        record = "refs/aps_record.md", says = "oxygen diffusion with Michaelis-Menten consumption on 2-4-um grids, segments as discs",
        kind = :setting, backing = :output, file = "aps_necrosis.txt",
        anchor = r"^Part 4\. The networks of part A after the cascade, each segment a vessel crossing the tissue at its midpoint \(cells of (\d+) um\)",
        script = "scripts/aps_necrosis.jl",
        note = "Exact. The heading is literal text (scripts/aps_necrosis.jl:281); the grid is set at :318 (net_geometry(4um)). Not the 'cells of 4 um' of line 19 (part 3, the cells of step 5): the anchor is on the part 4 heading. Other 4-um statements, literal: expected/aps_flowo2.txt:3 (grid set at scripts/aps_flowo2.jl:106) and expected/aps_slab3d.txt:3 and :9 (the 3-D reference; scripts/aps_slab3d.jl:82)."),
    pub("aps.methods.o2ref.disc.spacing", "130", "um", "Distance between neighbouring discs of the oxygen reference on the networks: every segment of the honeycomb with 150-um sides is a disc at its midpoint, so neighbouring discs are 150 x sqrt(3)/2 = 129.9 um apart";
        record = "refs/aps_record.md", says = "130 um apart (anoxic <0.7 mmHg); added after the design: 2-D networks in a 3-D slab", kind = :setting,
        backing = :output, file = "aps_necrosis_measured.txt", anchor = r"shorter than the ([\d.]+) um from the centre of a hexagon to its sides",
        script = "scripts/aps_necrosis.jl measured",
        note = "129.9 rounds to the published 130. The hardest number of the scope to place: no saved output prints a disc spacing. The anchored line prints SIDE4 * sqrt(3) / 2 with SIDE4 = 150 um (scripts/aps_necrosis.jl:364 and :282) and calls it the distance from the centre of a hexagon to its sides; in a honeycomb whose segments are discs at their midpoints the same length, side x sqrt(3)/2, is the distance between neighbouring discs. It is computed from the side, so it moves if the side changes, but it is printed only in the 'measured' mode of the script (expected/aps_necrosis_measured.txt), not in the default run. In words: refs/aps_notes.md:1388 ('The spacing of the discs (130 um between neighbours)') and refs/aps_design.json:28 ('hexagon centres are 130 um from the nearest disc'). The 150-um side is printed as literal text at expected/aps_flowo2_budget.txt:3; part A's own honeycomb has 200-um segments (expected/aps_cascade.txt:4), the oxygen parts lay the same 8-by-14 honeycomb out with 150-um sides."),
    pub("aps.methods.anoxic.threshold", "0.7", "mmHg", "Oxygen partial pressure below which tissue is labelled anoxic, in the reference model and in the fast rules (the label P_necrosis of the oxygen model)";
        record = "refs/aps_record.md", says = "130 um apart (anoxic <0.7 mmHg); added after the design: 2-D networks in a 3-D slab", kind = :setting,
        backing = :output, file = "aps_scale.txt",
        anchor = r"^oxygen reach of one vessel \(radius \d+ um\), from its axis to where the tissue falls below ([\d.]+) mmHg",
        script = "scripts/aps_scale.jl",
        note = "Exact; the abstract prints it as '<0.7'. Anchored where the value is interpolated from the code: scripts/aps_scale.jl:78 prints OxygenTissue().P_necrosis (default 0.7, src/oxygen.jl:34), the parameter that labels tissue in part D too (tissue_state, src/oxygen.jl:223; scripts/aps_necrosis.jl:321). The outputs of the oxygen parts themselves print 0.7 only as literal text, so a pin there would not move with the parameter: expected/aps_necrosis.txt:9 and :27 (part D, the reference this sentence describes), expected/aps_slab3d.txt:9, expected/aps_flowo2.txt:9, expected/aps_summary.txt:91."),
    pub("aps.methods.slab.network.dim", "2", "dimensions", "Dimension of the networks that were laid in the slab of tissue for the test added after the design (part F): the planar (2-D) 8-by-14 honeycomb of step 7, the networks of part D";
        record = "refs/aps_record.md", says = "(anoxic <0.7 mmHg); added after the design: 2-D networks in a 3-D slab; oxygen carried by",
        kind = :setting, backing = :output, file = "aps_summary.txt", anchor = r"^A\. Clot spread in the (\d)-D honeycomb of step 7",
        script = "scripts/aps_summary.jl",
        note = "Exact, but reached through a chain of labels; a weak pin. expected/aps_slab3d.txt does not print '2-D' for its networks (line 1: 'the networks of part D lying in a slab of tissue'; line 3: 'the 8-by-14 honeycomb of part D'); part D's networks are 'The networks of part A' (expected/aps_necrosis.txt:26); part A's network is 'the 2-D honeycomb of step 7' on the anchored line (literal heading, scripts/aps_summary.jl:89; also the row label of expected/aps_net3d.txt:5). The slab script builds the planar honeycomb itself (scripts/aps_slab3d.jl:59). The notes say it directly: refs/aps_notes.md:119 ('With the 2-D networks of part D lying flat in a slab 140 um')."),
    pub("aps.methods.slab.dim", "3", "dimensions", "Dimension of the slab of tissue in which the planar networks were laid for the test added after the design (part F): a 3-D slab, 2120 by 2020 by 140 um, every segment a cylinder";
        record = "refs/aps_record.md", says = "(anoxic <0.7 mmHg); added after the design: 2-D networks in a 3-D slab; oxygen carried by",
        kind = :setting, backing = :output, file = "aps_slab3d.txt",
        anchor = r"^\s+default, every segment open: (\d)-D slab [\d.]+% against part D's \d-D discs", script = "scripts/aps_slab3d.jl",
        note = "Exact. A dimension label in literal text (scripts/aps_slab3d.jl:259). What makes the slab three-dimensional is computed on line 3 of the file ('Slab 2120.0 by 2020.0 by 140.0 um', three sizes interpolated at scripts/aps_slab3d.jl:130); line 1 says 'in three dimensions' in words and part 2 calls the reference the '3-D reference' (lines 9-10)."),
    pub("aps.methods.blood.inflow.po2", "60", "mmHg", "Oxygen partial pressure of the blood entering the network in the blood-borne-oxygen runs (part E, the main set: human blood); an assumed value, equal to the fixed wall value of part D";
        record = "refs/aps_record.md", says = "human blood (inflow 60 mmHg, assumed). Fast rules, each with one parameter set on one vessel: the",
        kind = :setting, backing = :output, file = "aps_flowo2.txt", anchor = r"; inflow ([\d.]+) mmHg:$", script = "scripts/aps_flowo2.jl",
        note = "Exact (printed as 60.0). Interpolated from the value the coupled runs use: DEFAULT.P_in = 60.0 (scripts/aps_flowo2.jl:60), passed to the solver at :223-225 and printed at :255. The same line, and line 6, also carry the literal label 'entering at 60 mmHg' (:61). 'Assumed': line 7 of the file says the walls of part D held 60.0 mmHg and that pressures measured next to flowing vessels of a rat carcinoma were 12 to 26 mmHg. Part 4 of the file varies the inflow as sensitivity runs (95 mmHg, line 33; rat blood at 35 and 50 mmHg, lines 37 and 44); the abstract's 60 mmHg is the main set."),
    pub("aps.methods.fastrule.parameters", "one", "parameters per fast rule", "Word-form number: each of the two fast oxygen rules has one parameter (the distance rule its reach R, the 20-um grid its effective vessel pressure)";
        record = "refs/aps_record.md", says = "human blood (inflow 60 mmHg, assumed). Fast rules, each with one parameter set on one vessel: the",
        kind = :setting, backing = :test, test = "necrosis rules: one parameter each, set on a single vessel",
        note = "Word-form number (a count). The anchored line is the title of the unit-test section that calibrates each rule's single number (calibrate_reach, calibrate_coarse) on one vessel and asserts that the rule set this way reproduces the full solver around that vessel (e.g. test/runtests.jl:1713). Lines up to 2033 of test/runtests.jl are the same in the last commit and in the working tree (which has uncommitted additions after that); the section name is the stable handle. Saved outputs state it in words, with no numeral to capture: expected/aps_necrosis.txt:3 and expected/aps_necrosis_measured.txt:3 ('Part 1. One number for each fast rule, set on one vessel of radius 10 um'), expected/aps_slab3d.txt:5. The two parameter values are on expected/aps_necrosis.txt:4 (reach R) and :6 (effective vessel pressure 61.44 mmHg). Caveats in that file: the 20-um grid's calibration fixes a ring of cells, i.e. a range of effective pressures ('the same ring up to 64.28 mmHg', line 6, where the grid is also run), and R is given for each reference grid (145.1 um on 2-um cells, 144.6 um on 4-um cells, line 4). The quote has 'one' twice; this entry is 'one parameter'."),
    pub("aps.methods.fastrule.calibration.vessels", "one", "vessels", "Word-form number: the single parameter of each fast rule is set on one vessel (a single straight vessel of radius 10 um), not on the test networks";
        record = "refs/aps_record.md", says = "human blood (inflow 60 mmHg, assumed). Fast rules, each with one parameter set on one vessel: the",
        kind = :setting, backing = :test, test = "necrosis rules: one parameter each, set on a single vessel",
        note = "Word-form number (a count); the title of the same unit-test section says 'set on a single vessel', and its calibrations run around one vessel of radius 10 um. Saved outputs, in words: expected/aps_necrosis.txt:3 ('set on one vessel of radius 10 um'), expected/aps_slab3d.txt:5 ('set on one straight vessel of radius 10 um (as in part D)'), expected/aps_scale.txt:35 ('held at an effective pressure set on one straight vessel'). Notes and design: refs/aps_notes.md:30-31; refs/aps_design.json:245 ('Fast-rule parameters are set on a single vessel only and never tuned on the test sets'). Detail: the distance rule's reach is the 'mean over 16 placements of the vessel within a cell' (expected/aps_necrosis.txt:4): one vessel, 16 positions on the grid. The quote has 'one' twice; this entry is 'one vessel'."),
    pub("aps.methods.fastgrid.cell", "20", "um", "Cell size of the coarse grid on which the second fast rule solves the same oxygen equations (the '20-um grid' rule of part D)";
        record = "refs/aps_record.md",
        says = "distance rule; the same equations on a 20-um grid. Tolerances (bias +/-2, 95% limits of agreement +/-5", kind = :setting,
        backing = :output, file = "aps_necrosis.txt", anchor = r"^\s+coarse grid \(([\d.]+) um cells\): effective vessel pressure",
        script = "scripts/aps_necrosis.jl",
        note = "Exact (printed as 20.0). Interpolated from const H = 20um, the cell size the coarse grid is run with (scripts/aps_necrosis.jl:60, printed at :137). Also interpolated: expected/aps_necrosis_measured.txt:6 (the same line in the measured mode) and expected/aps_scale.txt:35 ('cubic cells of 20.0 um', H3 = 20um at scripts/aps_scale.jl:51; tested alternative anchor: cubic cells of ([\\d.]+) um). Literal text: '20-um grid' at expected/aps_slab3d.txt:6 and expected/aps_flowo2.txt:22, 'cells of 20 um' at expected/aps_slab3d.txt:3."),
    pub("aps.methods.tolerance.bias", "2", "percentage points", "Tolerance on the bias (mean of fast rule minus full model, in % of the scored tissue anoxic) for a fast oxygen rule to count as adequate: within +/-2 points; set before the comparisons";
        record = "refs/aps_record.md",
        says = "distance rule; the same equations on a 20-um grid. Tolerances (bias +/-2, 95% limits of agreement +/-5", kind = :setting,
        backing = :output, file = "aps_summary.txt",
        anchor = r"\[set before the comparisons\] H2, networks, distance rule adequate \(\|bias\| <= (\d+) points", script = "scripts/aps_summary.jl",
        note = "Exact; the abstract prints '+/-2', the file '|bias| <= 2 points'. The criterion is one literal string (crit_text, scripts/aps_summary.jl:257) repeated on the 8 verdict lines of section D (94, 97, 100, 103, 126, 129, 132, 136); the anchor takes the verdict for the distance rule on the networks, which also carries the label '[set before the comparisons]'. The thresholds actually applied are typed separately (scripts/aps_summary.jl:279, :282, :291; scripts/aps_slab3d.jl:234; scripts/aps_flowo2.jl:290), so the pin holds the statement, not the comparison. The abstract names two of the four tolerances (the others on the same line: >= 90% of cases within 5 points, mean Dice >= 0.8). Also literal: expected/aps_slab3d.txt:108 and expected/aps_flowo2.txt:21; the notes' table row is refs/aps_notes.md:183. The quote also contains the '2' of '20-um'; this entry is the '2' of '+/-2'."),
    pub("aps.methods.tolerance.loa.level", "95", "%", "Coverage of the Bland-Altman limits of agreement to which the +/-5-point tolerance applies: 95% limits, i.e. bias +/- 1.96 SD of the single-case differences (fast rule minus full model)";
        record = "refs/aps_record.md",
        says = "distance rule; the same equations on a 20-um grid. Tolerances (bias +/-2, 95% limits of agreement +/-5", kind = :setting,
        backing = :notes,
        note = "refs/aps_notes.md:184. Not in any saved output: the outputs print 'limits of agreement' without a level (no line of expected/*.txt has '95%' together with 'limits'), and no unit test asserts it. The code carries the level as the multiplier 1.96, typed in every script that computes the limits (scripts/aps_necrosis.jl:89, scripts/aps_summary.jl:62, scripts/aps_slab3d.jl:230, scripts/aps_flowo2.jl:286, scripts/aps_flowo2_budget.jl:49). Also stated at refs/aps_design.json:220 ('95% limits within +/-5 points'), docs/verification.md:114 and in the record's own Methods (refs/aps_record.md:88). To pin it, an output line or a test on the multiplier would have to be added. Not the '95%' of the bootstrap CI (entry aps.methods.ci.level)."),
    pub("aps.methods.tolerance.loa", "5", "percentage points", "Tolerance on the 95% limits of agreement (fast rule minus full model, in % of the scored tissue anoxic) for a fast oxygen rule to count as adequate: both limits within +/-5 points; set before the comparisons";
        record = "refs/aps_record.md",
        says = "distance rule; the same equations on a 20-um grid. Tolerances (bias +/-2, 95% limits of agreement +/-5", kind = :setting,
        backing = :output, file = "aps_summary.txt",
        anchor = r"\[set before the comparisons\] H2, networks, distance rule adequate \(\|bias\| <= \d+ points, both limits of agreement within \+/-(\d+) points",
        script = "scripts/aps_summary.jl",
        note = "Exact ('+/-5' in both). The same literal string as the bias tolerance (crit_text, scripts/aps_summary.jl:257); applied as a.lo >= -5 && a.hi <= 5 (scripts/aps_summary.jl:279, :282, :291; scripts/aps_slab3d.jl:234; scripts/aps_flowo2.jl:290), typed separately. Not the 5 of '>= 90% of cases within 5 points' later on the same line (a tolerance the abstract does not name), and not the clot-spread criterion (entry aps.methods.criterion.clotspread). The quote also contains the '5' of '95%'; this entry is the '5' of '+/-5'."),
    pub("aps.methods.criterion.clotspread", "5", "percentage points", "Clot-spread criterion (H1): per-vessel counting is judged inadequate when the paired difference in segments lost, network minus each vessel alone on the same draws, is above 5 points; written after the pilot";
        record = "refs/aps_record.md",
        says = "percentage points) were set before the comparisons, the clot-spread criterion (>5 points) after a pilot", kind = :setting,
        backing = :output, file = "aps_summary.txt",
        anchor = r"^\s+criterion \(H1; written after a pilot of \d+ draws had shown the effect.*only if the paired difference is within (\d+) points$",
        script = "scripts/aps_summary.jl",
        note = "Exact. Literal text (scripts/aps_summary.jl:148). The file words the criterion from the other side ('an adequate shortcut for the twin only if the paired difference is within 5 points'); the abstract prints '>5 points'. The comparison applied is pc.ci[1] > 5, the lower end of the CI of the paired difference (scripts/aps_summary.jl:152; :184 for part B), typed separately; each verdict line repeats 'above 5 points (lower CI end ...)' (lines 29-32). The design's wording: 'by more than 5 percentage points at TF lengths of 100 to 150 um' (refs/aps_design.json:5)."),
    pub("aps.methods.pilot.draws", "200", "draws", "Size of the pilot after which the clot-spread criterion was written: the first 200 width draws, i.e. the first of the three sets of 200 of part A";
        record = "refs/aps_record.md", says = "(first 200 draws). Replicate: one width draw; mean +/- standard deviation, paired 95% bootstrap",
        kind = :setting, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s+criterion \(H1; written after a pilot of (\d+) draws had shown the effect", script = "scripts/aps_summary.jl",
        note = "Exact. Literal text (scripts/aps_summary.jl:148): the line records history and is not computed. The computed counterpart is the size of a set: expected/aps_cascade.txt:1 ('600 draws of the vessel widths (3 sets of 200)', from NPER = 200, scripts/aps_cascade.jl:49 and :57; tested alternative anchor: ^HemoOS, APS part A: clots in a vessel network, \\d+ draws of the vessel widths \\(\\d+ sets of (\\d+)\\)). The pilot is 'the first set of part A' (refs/aps_notes.md:152-153); its means are re-derived as a check at expected/aps_net3d.txt:68. Caveat from the notes: 'The 600-draw run of part A finished at 20:48 UTC, before the design was saved' (refs/aps_notes.md:155-156; the design, which carries the criterion, was saved at 21:15 UTC, :141); the notes call H1 'a re-analysis with a stated criterion' (:157) and the record says the criterion 'confirms rather than tests' (refs/aps_record.md:92)."),
    pub("aps.methods.replicate.draws", "one", "width draws per replicate", "Word-form number: the unit of replication of every statistic is one draw of the vessel widths (one network); segments and tissue cells within a draw are not resampled";
        record = "refs/aps_record.md", says = "(first 200 draws). Replicate: one width draw; mean +/- standard deviation, paired 95% bootstrap",
        kind = :setting, backing = :notes,
        note = "refs/aps_notes.md:371. Word-form number (a count). No saved output and no unit test states the unit of replication as a number; the outputs show it through their n ('mean +/- SD between draws ..., 600 draws', expected/aps_cascade.txt:16; 'n = 600', expected/aps_summary.txt:6). Also stated at refs/aps_design.json:235 ('Unit of replication. One network draw (one set of vessel widths)') and in the record's own Methods (refs/aps_record.md:86, 'One random width draw is the replicate')."),
    pub("aps.methods.ci.level", "95", "%", "Confidence level of the paired bootstrap confidence intervals (percentile interval of the mean paired difference over draws) quoted as 'CI' in the results";
        record = "refs/aps_record.md", says = "(first 200 draws). Replicate: one width draw; mean +/- standard deviation, paired 95% bootstrap",
        kind = :setting, backing = :output, file = "aps_cascade.txt",
        anchor = r"^Part 3\. Conditions compared on the same draws \(paired\): mean difference in percentage points \[(\d+)% bootstrap CI\]",
        script = "scripts/aps_cascade.jl",
        note = "Exact. Literal heading (scripts/aps_cascade.jl:202). The level the code uses is the default level = 0.95 of paired_comparison and bootstrap_ci (src/stats.jl:170 and :71); no script passes another level, and the unit tests of these two functions (section 'statistics: bootstrap intervals and paired comparisons') do not test the level, so the pin holds the statement only. Other statements, literal: expected/aps_summary.txt:5 and :11, expected/aps_net3d.txt:20 and :62, expected/aps_cascade.txt:16. See discrepancies for the number of resamples the record gives for these intervals. Not the '95%' of the limits of agreement (entry aps.methods.tolerance.loa.level)."),

    # ---- APS 2027: the abstract's results, the cascade (networks, three dimensions, scale)
    pub("aps.cascade.tf.length", "100", "um", "Length of the tissue-factor (TF) patch on each vessel in the part A clot cascade (2-D honeycomb, 600 draws) whose losses this sentence reports";
        record = "refs/aps_record.md",
        says = "Results: With 100 um of TF, 600 2-D networks lost 22.6 +/- 9.1% of vessels at fixed flow (clots one by", kind = :setting,
        backing = :output, file = "aps_summary.txt", anchor = r"^\s+TF (100) um, segments lost \(% of the scored segments\)",
        script = "scripts/aps_summary.jl",
        note = "Exact. A setting, not a result. The heading prints the TF length with which scripts/aps_summary.jl selects the rows of results/aps_cascade.csv (loop value L, lines 105-106); the length is one of the list TF of scripts/aps_cascade.jl:51. The capture is the literal 100 because the identical heading follows for TF 150 um (line 11): a capture of any digits would match both lines. If the length changed, the pattern would find no line. The cascade's own output heads the same block '  TF 100 um:' (expected/aps_cascade.txt:39)."),
    pub("aps.cascade.draws", "600", "networks (draws of the vessel widths)", "Number of 2-D honeycomb networks of part A: independent draws of the vessel widths (3 sets of 200), each run under every drive; also the denominator of 'higher in 551/600'";
        record = "refs/aps_record.md",
        says = "Results: With 100 um of TF, 600 2-D networks lost 22.6 +/- 9.1% of vessels at fixed flow (clots one by", kind = :setting,
        backing = :output, file = "aps_cascade.txt", anchor = r"^HemoOS, APS part A: clots in a vessel network, (\d+) draws of the vessel widths",
        script = "scripts/aps_cascade.jl",
        note = "Exact. Computed: NDRAWS = NPER * length(SEEDS) = 200 x 3 (scripts/aps_cascade.jl:48-50), printed at :57. Echoes in expected/aps_summary.txt: line 4 ('600 draws of the vessel widths, 3 sets of 200'; a literal string there, scripts/aps_summary.jl:89) and, counted from the result file, 'n = 600' on lines 6-8 and 'of 600' on lines 9-10. The '/600' of 'higher in 551/600' (same paragraph of the abstract) is this number, printed as 'of 600' on expected/aps_summary.txt:10; it has no entry of its own."),
    pub("aps.cascade.network.dim", "2", "dimensions", "Dimension of the part A networks ('2-D networks'): the planar honeycomb of step 7";
        record = "refs/aps_record.md",
        says = "Results: With 100 um of TF, 600 2-D networks lost 22.6 +/- 9.1% of vessels at fixed flow (clots one by", kind = :setting,
        backing = :output, file = "aps_summary.txt", anchor = r"^A\. Clot spread in the (\d)-D honeycomb of step 7",
        script = "scripts/aps_summary.jl",
        note = "Exact. A dimension label in a literal heading (scripts/aps_summary.jl:89), not a computed value: the pattern only proves that the label is still there. The network is the planar honeycomb built by honeycomb_network (scripts/aps_cascade.jl:92); expected/aps_cascade.txt never prints '2-D' (line 1: 'clots in a vessel network'). expected/aps_net3d.txt:5 labels the same network '2-D honeycomb of step 7 (sides open)'."),
    pub("aps.cascade.lost.fixedflow.mean", "22.6", "% of scored segments", "Mean share of the scored segments lost in the end in the network at a fixed total flow with clots forming one by one, TF 100 um, over the 600 draws (2-D honeycomb, part A)";
        record = "refs/aps_record.md",
        says = "Results: With 100 um of TF, 600 2-D networks lost 22.6 +/- 9.1% of vessels at fixed flow (clots one by", kind = :result,
        backing = :output, file = "aps_summary.txt", anchor = r"^\s+network, fixed flow, clots one by one\s+(\d+\.\d+) \+/- 9\.1 \[",
        context = "TF 100 um, segments lost", script = "scripts/aps_summary.jl",
        note = "Exact. 'Vessels' are the 79 scored (inner) segments of the 167-segment honeycomb (expected/aps_cascade.txt:16). THE ANCHOR CARRIES ONE VALUE OF THE ROW (its SD, 9.1): the row label recurs word for word in the TF 150 um block of the same table (line 14: 38.8 +/- 11.3), which also lies after the context line (5), so no pattern on words alone matches exactly one line there. Without the literal (any number in its place) the pattern matches lines 8 and 14, and line 8 is the first match after the context line. If the SD changed, the anchor as given would find no line (still a failure). Lines that print the same mean and that words alone select: expected/aps_summary.txt:79 ('one by one 22.6%') and expected/aps_cascade.txt:191 (part 8, the finer TF grid: '100 um 22.6 (15.2)'). Also expected/aps_cascade.txt:45 (part 2, under '  TF 100 um:'; the label recurs in five later blocks). Computed by scripts/aps_summary.jl:107-109 from results/aps_cascade.csv, which scripts/aps_cascade.jl writes."),
    pub("aps.cascade.lost.fixedflow.sd", "9.1", "% of scored segments", "Standard deviation between the 600 draws of the share of scored segments lost in the network at a fixed total flow, clots one by one, TF 100 um";
        record = "refs/aps_record.md",
        says = "Results: With 100 um of TF, 600 2-D networks lost 22.6 +/- 9.1% of vessels at fixed flow (clots one by", kind = :result,
        backing = :output, file = "aps_summary.txt", anchor = r"^\s+network, fixed flow, clots one by one\s+22\.6 \+/- (\d+\.\d+) \[",
        context = "TF 100 um, segments lost", script = "scripts/aps_summary.jl",
        note = "Exact. THE ANCHOR CARRIES ONE VALUE OF THE ROW (its mean, 22.6), for the reason given under aps.cascade.lost.fixedflow.mean: the row recurs in the TF 150 um block (line 14). Without the literal the pattern matches lines 8 and 14 (line 8 first). No saved line that words alone select prints this SD; expected/aps_cascade.txt:45 prints the same '22.6 +/- 9.1' (under '  TF 100 um:', line 39; the label recurs in later blocks). Sample SD, n - 1 in the denominator (src/stats.jl:59)."),
    pub("aps.cascade.lost.fixedpressure.mean", "44.4", "% of scored segments", "Mean share of the scored segments lost in the end in the network at a fixed pressure difference with clots forming together, TF 100 um, over the 600 draws (2-D honeycomb, part A)";
        record = "refs/aps_record.md", says = "one) and 44.4 +/- 20.7% at fixed pressure, vs 12.3 +/- 3.3% counted per vessel (paired excess 10.4",
        kind = :result, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s+network, fixed pressure, clots together\s+(\d+\.\d+) \+/- 20\.7 \[", context = "TF 100 um, segments lost",
        script = "scripts/aps_summary.jl",
        note = "Exact. THE ANCHOR CARRIES ONE VALUE OF THE ROW (its SD, 20.7), for the reason given under aps.cascade.lost.fixedflow.mean: the row recurs in the TF 150 um block (line 13: 89.7 +/- 14.1). Without the literal the pattern matches lines 7 and 13 (line 7 first). The sentence says 'at fixed pressure' without an order of clotting; the abstract's Methods give it ('at fixed pressure (clots together)', refs/aps_record.md:23); the neighbour 'fixed pressure, one by one' is 36.2 +/- 17.8 (expected/aps_cascade.txt:42). A line that prints the same mean and that words alone select: expected/aps_cascade.txt:190 (part 8: '100 um 44.4 (27.8)'). Also expected/aps_cascade.txt:41."),
    pub("aps.cascade.lost.fixedpressure.sd", "20.7", "% of scored segments", "Standard deviation between the 600 draws of the share of scored segments lost in the network at a fixed pressure difference, clots together, TF 100 um";
        record = "refs/aps_record.md", says = "one) and 44.4 +/- 20.7% at fixed pressure, vs 12.3 +/- 3.3% counted per vessel (paired excess 10.4",
        kind = :result, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s+network, fixed pressure, clots together\s+44\.4 \+/- (\d+\.\d+) \[", context = "TF 100 um, segments lost",
        script = "scripts/aps_summary.jl",
        note = "Exact. THE ANCHOR CARRIES ONE VALUE OF THE ROW (its mean, 44.4), for the reason given under aps.cascade.lost.fixedflow.mean: the row recurs in the TF 150 um block (line 13). Without the literal the pattern matches lines 7 and 13 (line 7 first). No saved line that words alone select prints this SD; expected/aps_cascade.txt:41 prints the same '44.4 +/- 20.7'. Sample SD (src/stats.jl:59)."),
    pub("aps.cascade.lost.pervessel.mean", "12.3", "% of scored segments", "Mean share of the scored segments counted as lost when each vessel is judged alone (the per-vessel or January count: below its threshold before any clot, flow not recomputed), TF 100 um, over the 600 draws";
        record = "refs/aps_record.md", says = "one) and 44.4 +/- 20.7% at fixed pressure, vs 12.3 +/- 3.3% counted per vessel (paired excess 10.4",
        kind = :result, backing = :output, file = "aps_summary.txt", anchor = r"^\s+each vessel alone \(January count\)\s+(\d+\.\d+) \+/- 3\.3 \[",
        context = "TF 100 um, segments lost", script = "scripts/aps_summary.jl",
        note = "Exact. THE ANCHOR CARRIES ONE VALUE OF THE ROW (its SD, 3.3), for the reason given under aps.cascade.lost.fixedflow.mean: the row recurs in the TF 150 um block (line 12: 20.4 +/- 3.9). Without the literal the pattern matches lines 6 and 12 (line 6 first). 'Counted per vessel' is the outputs' 'each vessel alone (January count)' or 'vessels alone': every segment below its threshold before any clot (expected/aps_cascade.txt:17). Lines that print the same mean and that words alone select: expected/aps_cascade.txt:189 (part 8: '100 um 12.3 (12.3)') and :90. Also expected/aps_cascade.txt:40. Neighbours that are other quantities: 12.3 +/- 1.6 (3-D lattice, expected/aps_summary.txt:42) and 12.2 +/- 3.3 (the first 200 draws, expected/aps_summary.txt:40)."),
    pub("aps.cascade.lost.pervessel.sd", "3.3", "% of scored segments", "Standard deviation between the 600 draws of the share of scored segments counted as lost when each vessel is judged alone (per-vessel count), TF 100 um";
        record = "refs/aps_record.md", says = "one) and 44.4 +/- 20.7% at fixed pressure, vs 12.3 +/- 3.3% counted per vessel (paired excess 10.4",
        kind = :result, backing = :output, file = "aps_summary.txt", anchor = r"^\s+each vessel alone \(January count\)\s+12\.3 \+/- (\d+\.\d+) \[",
        context = "TF 100 um, segments lost", script = "scripts/aps_summary.jl",
        note = "Exact. THE ANCHOR CARRIES ONE VALUE OF THE ROW (its mean, 12.3), for the reason given under aps.cascade.lost.fixedflow.mean: the row recurs in the TF 150 um block (line 12). Without the literal the pattern matches lines 6 and 12 (line 6 first). No saved line that words alone select prints this SD; expected/aps_cascade.txt:40 prints the same '12.3 +/- 3.3'. Not the '+/- 3.3' of expected/aps_summary.txt:40 (12.2 +/- 3.3, the first 200 draws). Sample SD (src/stats.jl:59)."),
    pub("aps.cascade.excess.fixedflow.mean", "10.4", "percentage points", "Mean paired difference over the 600 draws, TF 100 um: share of scored segments lost in the network at fixed flow (clots one by one) minus the per-vessel count on the same draw";
        record = "refs/aps_record.md", says = "one) and 44.4 +/- 20.7% at fixed pressure, vs 12.3 +/- 3.3% counted per vessel (paired excess 10.4",
        kind = :result, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s+paired, network, fixed flow, clots one by one minus each vessel alone: (-?\d+\.\d+) points \[[^\]]*\]; higher in 551,",
        context = "TF 100 um, segments lost", script = "scripts/aps_summary.jl",
        note = "Exact. THE ANCHOR CARRIES ONE VALUE OF THE ROW (the count 551), for the reason given under aps.cascade.lost.fixedflow.mean: the row recurs in the TF 150 um block (line 16: 18.4 points, higher in 584). Without the literal the pattern matches lines 10 and 16 (line 10 first). A line that prints the same mean difference and that words alone select: expected/aps_summary.txt:24 ('of the excess over each vessel alone (10.4 points)'). Also expected/aps_cascade.txt:116, whose row shape recurs on lines 126 and 136. Computed at scripts/aps_summary.jl:102 (printed at :113). The two rounded means give 22.6 - 12.3 = 10.3; the difference is within their rounding. Not the 10.4 of expected/aps_cascade.txt:138 (TF 150 um, fixed pressure together minus one by one)."),
    pub("aps.cascade.excess.fixedflow.ci.low", "9.8", "percentage points", "Lower end of the 95% bootstrap confidence interval of the mean paired difference, fixed flow (clots one by one) minus per-vessel count, TF 100 um, 600 draws";
        record = "refs/aps_record.md", says = "points, CI 9.8-11.0, higher in 551/600; 32.2, 30.6-33.8). If 10.7% of network vessels clotted, as in",
        kind = :result, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s+paired, network, fixed flow, clots one by one minus each vessel alone: 10\.4 points \[(-?\d+\.\d+), ",
        context = "TF 100 um, segments lost", script = "scripts/aps_summary.jl",
        note = "Exact. THE ANCHOR CARRIES ONE VALUE OF THE ROW (the mean difference, 10.4), for the reason given under aps.cascade.lost.fixedflow.mean: the row recurs in the TF 150 um block (line 16). Without the literal the pattern matches lines 10 and 16 (line 10 first). A line that prints the same end, at two decimals, and that words alone select: expected/aps_summary.txt:30 ('lower CI end 9.76'). The interval is from 100,000 resamples with seed 100 (scripts/aps_summary.jl:102, the settings of scripts/aps_cascade.jl:206, which prints the same interval at expected/aps_cascade.txt:116)."),
    pub("aps.cascade.excess.fixedflow.ci.high", "11.0", "percentage points", "Upper end of the 95% bootstrap confidence interval of the mean paired difference, fixed flow (clots one by one) minus per-vessel count, TF 100 um, 600 draws";
        record = "refs/aps_record.md", says = "points, CI 9.8-11.0, higher in 551/600; 32.2, 30.6-33.8). If 10.7% of network vessels clotted, as in",
        kind = :result, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s+paired, network, fixed flow, clots one by one minus each vessel alone: 10\.4 points \[-?\d+\.\d+, (-?\d+\.\d+)\]",
        context = "TF 100 um, segments lost", script = "scripts/aps_summary.jl",
        note = "Exact. THE ANCHOR CARRIES ONE VALUE OF THE ROW (the mean difference, 10.4), for the reason given under aps.cascade.lost.fixedflow.mean: the row recurs in the TF 150 um block (line 16). Without the literal the pattern matches lines 10 and 16 (line 10 first). No saved line that words alone select prints this end; expected/aps_cascade.txt:116 prints the same interval ('[9.8, 11.0]')."),
    pub("aps.cascade.excess.fixedflow.higher", "551", "draws (of 600)", "Number of the 600 draws in which the network at fixed flow (clots one by one) lost more scored segments than the per-vessel count, TF 100 um (27 lower, 22 equal)";
        record = "refs/aps_record.md", says = "points, CI 9.8-11.0, higher in 551/600; 32.2, 30.6-33.8). If 10.7% of network vessels clotted, as in",
        kind = :result, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s+paired, network, fixed flow, clots one by one minus each vessel alone: 10\.4 points \[[^\]]*\]; higher in (\d+),",
        context = "TF 100 um, segments lost", script = "scripts/aps_summary.jl",
        note = "Exact. THE ANCHOR CARRIES ONE VALUE OF THE ROW (the mean difference, 10.4), for the reason given under aps.cascade.lost.fixedflow.mean: the row recurs in the TF 150 um block (line 16: higher in 584). Without the literal the pattern matches lines 10 and 16 (line 10 first). No saved line that words alone select prints this count; expected/aps_cascade.txt:116 prints it as '551 / 27 / 22'. The denominator 600 is the entry aps.cascade.draws."),
    pub("aps.cascade.excess.fixedpressure.mean", "32.2", "percentage points", "Mean paired difference over the 600 draws, TF 100 um: share of scored segments lost in the network at fixed pressure (clots together) minus the per-vessel count on the same draw";
        record = "refs/aps_record.md", says = "points, CI 9.8-11.0, higher in 551/600; 32.2, 30.6-33.8). If 10.7% of network vessels clotted, as in",
        kind = :result, backing = :output, file = "aps_cascade.txt",
        anchor = r"^\s+TF 100\s+um: (-?\d+\.\d+) \[-?\d+\.\d+, -?\d+\.\d+\]; \d+ / \d+ / \d+$",
        context = "fixed pressure, together minus vessels alone:", script = "scripts/aps_cascade.jl",
        note = "Exact. No value in the anchor. Under this heading (line 102) the rows end after the three counts, with no p value (line 101: for this pair only the size of the difference is reported); the rows 'TF 100  um:' of the three later comparisons of part 3 (lines 116, 126, 136) carry one, so the pattern matches line 106 only. The summary prints the same numbers at expected/aps_summary.txt:9 ('32.2 points [30.6, 33.8]; higher in 596'), a row that recurs for TF 150 um (line 15). Computed at scripts/aps_cascade.jl:206 (100,000 resamples, seed 100). The two rounded means give 44.4 - 12.3 = 32.1; the difference is within their rounding."),
    pub("aps.cascade.excess.fixedpressure.ci.low", "30.6", "percentage points", "Lower end of the 95% bootstrap confidence interval of the mean paired difference, fixed pressure (clots together) minus per-vessel count, TF 100 um, 600 draws";
        record = "refs/aps_record.md", says = "points, CI 9.8-11.0, higher in 551/600; 32.2, 30.6-33.8). If 10.7% of network vessels clotted, as in",
        kind = :result, backing = :output, file = "aps_cascade.txt",
        anchor = r"^\s+TF 100\s+um: -?\d+\.\d+ \[(-?\d+\.\d+), -?\d+\.\d+\]; \d+ / \d+ / \d+$",
        context = "fixed pressure, together minus vessels alone:", script = "scripts/aps_cascade.jl",
        note = "Exact. No value in the anchor; it selects line 106 for the reason given under aps.cascade.excess.fixedpressure.mean. The same end stands at expected/aps_summary.txt:9 and, at two decimals, at expected/aps_summary.txt:29 ('lower CI end 30.62')."),
    pub("aps.cascade.excess.fixedpressure.ci.high", "33.8", "percentage points", "Upper end of the 95% bootstrap confidence interval of the mean paired difference, fixed pressure (clots together) minus per-vessel count, TF 100 um, 600 draws";
        record = "refs/aps_record.md", says = "points, CI 9.8-11.0, higher in 551/600; 32.2, 30.6-33.8). If 10.7% of network vessels clotted, as in",
        kind = :result, backing = :output, file = "aps_cascade.txt",
        anchor = r"^\s+TF 100\s+um: -?\d+\.\d+ \[-?\d+\.\d+, (-?\d+\.\d+)\]; \d+ / \d+ / \d+$",
        context = "fixed pressure, together minus vessels alone:", script = "scripts/aps_cascade.jl",
        note = "Exact. No value in the anchor; it selects line 106 for the reason given under aps.cascade.excess.fixedpressure.mean. The same end stands at expected/aps_summary.txt:9."),
    pub("aps.calibration.thrombosed.share", "10.7", "% of vessels", "Share of vessels carrying a thrombus in resected glioblastoma (Prayson et al. 2009, mean), used as the calibration target: the ratios of this sentence are taken at the TF length where the network's mean clotted share equals it";
        record = "refs/aps_record.md", says = "points, CI 9.8-11.0, higher in 551/600; 32.2, 30.6-33.8). If 10.7% of network vessels clotted, as in",
        kind = :external, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s+at the TF length where the network's clotted share is ([\d.]+)%:", script = "scripts/aps_summary.jl",
        note = "Exact. A literature value, not computed by HemoOS; the paper is not in the repository (refs/aps_design.json:211-212 records 'mean 10.7%' and the source, read from the PubMed abstract). The anchored line states the condition of the sentence above the two ratio rows (lines 183-184); the citation is on expected/aps_summary.txt:176 ('mean 10.7%'). Every 10.7 printed in part F is a literal of scripts/aps_summary.jl (lines 411, 412, 455, 472, 476), separate from the literals the calculation uses (lines 446, 450, 461, 484): the pin holds the statement only; what ties it to the calculation are the results at that target (TF 74.8 and 61.6 um, ratios 1.61 and 1.86). Not the 10.7 mmHg/s oxygen consumption of expected/aps_summary.txt:123 and :161."),
    pub("aps.calibration.ratio.fixedflow", "1.6", "times the per-vessel count", "Lower figure of '1.6-1.9 times': ratio of the mean share of segments lost in the network at fixed flow (clots one by one) to the mean per-vessel count, at the TF length (74.8 um) where the network's clotted share is 10.7%; 600 draws";
        record = "refs/aps_record.md", says = "glioblastoma, loss was 1.6-1.9 times the per-vessel count; if closure needed shear below half the",
        kind = :result, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s+network, fixed flow, clots one by one\s+TF [\d.]+ um: lost .*; ratio ([\d.]+) \[", script = "scripts/aps_summary.jl",
        note = "1.61 rounds to 1.6. The range '1.6-1.9' is two results, one per drive: 1.61 [1.56, 1.66] at fixed flow (this line: lost 13.8% against 8.6% alone) and 1.86 [1.81, 1.92] at fixed pressure (line 184); the record's own table says so (refs/aps_record.md:105). Computed at scripts/aps_summary.jl:472-473 from results/aps_cascade.csv and results/aps_cascade_fine.csv (TF lengths 1 um apart; scripts/aps_cascade.jl part 8). Printed in no other saved output."),
    pub("aps.calibration.ratio.fixedpressure", "1.9", "times the per-vessel count", "Upper figure of '1.6-1.9 times': ratio of the mean share of segments lost in the network at fixed pressure (clots together) to the mean per-vessel count, at the TF length (61.6 um) where the network's clotted share is 10.7%; 600 draws";
        record = "refs/aps_record.md", says = "glioblastoma, loss was 1.6-1.9 times the per-vessel count; if closure needed shear below half the",
        kind = :result, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s+network, fixed pressure, clots together\s+TF [\d.]+ um: lost .*; ratio ([\d.]+) \[", script = "scripts/aps_summary.jl",
        note = "1.86 rounds to 1.9. The fixed-pressure end of the range (lost 12.8% against 6.9% alone; interval [1.81, 1.92]); see aps.calibration.ratio.fixedflow. refs/aps_notes.md:1225-1229 records that an earlier reading on straight lines between TF 50 and 75 um gave 1.98, corrected to 1.86 on the finer grid ('the range of ratios is 1.6-1.9, not 1.6-2.0', refs/aps_notes.md:1277-1278); the abstract as submitted carries the corrected range."),
    pub("aps.halfthreshold.factor", "half", "of the shear-rate threshold", "Lower bracket of step 4: a segment is lost (closes) only once its wall shear rate is below half (0.5 times) its clotting threshold, instead of below the threshold itself";
        record = "refs/aps_record.md", says = "glioblastoma, loss was 1.6-1.9 times the per-vessel count; if closure needed shear below half the",
        kind = :setting, backing = :output, file = "aps_cascade.txt",
        anchor = r"^Part 7\. The lower bracket of step 4: a segment is lost only once its shear rate is below (half) its threshold",
        script = "scripts/aps_cascade.jl",
        note = "Word-form number: the saved output prints the same word, so the capture group holds a word, not digits, and the pattern only proves that the line is still there (a comparer that accepts only a numeric capture cannot use it as it is). The number itself is in the script alone: threshold_half(L, d) = 0.5 * threshold(L, d) (scripts/aps_cascade.jl:328), used for part 7 at :332; no unit test asserts the factor. The summary repeats the words at expected/aps_summary.txt:33 ('a segment is lost only below half its threshold'; literal, scripts/aps_summary.jl:155)."),
    pub("aps.halfthreshold.tf.length", "100", "um", "TF length at which the lower-bracket (half-threshold) excesses 1.4 and 2.4 points are quoted: the TF 100 um block of part 7 (the same 600 draws)";
        record = "refs/aps_record.md",
        says = "threshold, the excess at 100 um fell to 1.4-2.4. 3-D vs 2-D: no detectable difference (-1.2, CI -3.0 to", kind = :setting,
        backing = :output, file = "aps_cascade.txt", anchor = r"^\s+TF (100) um:\s*$", context = "Part 7. The lower bracket of step 4",
        script = "scripts/aps_cascade.jl",
        note = "Exact. A setting; second occurrence of '100 um' in the paragraph (the first is aps.cascade.tf.length). The block heading of part 7 under which the two paired differences stand (lines 178-179: 2.4 and 1.4), printed from the loop value with which the cascade is run (scripts/aps_cascade.jl:331-332, :338-339). The capture is the literal 100 because the same heading follows for TF 150 um (line 180); the context line is needed because '  TF 100 um:' also heads a block of part 2 (line 39). In the summary each of the two rows carries the length itself (expected/aps_summary.txt:34-35 begin 'TF 100 um, network, ...')."),
    pub("aps.halfthreshold.excess.fixedflow", "1.4", "percentage points", "Lower figure of '1.4-2.4': mean paired difference, network at fixed flow (clots one by one) minus per-vessel count, TF 100 um, 600 draws, when a segment is lost only below half its threshold (lower bracket of step 4)";
        record = "refs/aps_record.md",
        says = "threshold, the excess at 100 um fell to 1.4-2.4. 3-D vs 2-D: no detectable difference (-1.2, CI -3.0 to", kind = :result,
        backing = :output, file = "aps_summary.txt",
        anchor = r"^\s+TF 100 um, network, fixed flow, clots one by one\s+[\d.]+ \+/- [\d.]+ vs alone [\d.]+ \+/- [\d.]+; difference (-?[\d.]+) \[",
        script = "scripts/aps_summary.jl",
        note = "Exact. The range '1.4-2.4' is two results, one per drive: 1.4 [1.2, 1.6] at fixed flow (this line) and 2.4 [2.2, 2.7] at fixed pressure (line 34); the record's table says so (refs/aps_record.md:106). Only the four rows of the lower bracket contain 'vs alone' (lines 34-37), so the pattern needs no context line. The same difference and interval stand at expected/aps_cascade.txt:179 (part 7, under '  TF 100 um:'; that row label recurs for TF 150 um on line 185). The summary recomputes the interval with its own seed (scripts/aps_summary.jl:160); at 100 um the two files agree, at 150 um they do not (see discrepancies)."),
    pub("aps.halfthreshold.excess.fixedpressure", "2.4", "percentage points", "Upper figure of '1.4-2.4': mean paired difference, network at fixed pressure (clots together) minus per-vessel count, TF 100 um, 600 draws, when a segment is lost only below half its threshold (lower bracket of step 4)";
        record = "refs/aps_record.md",
        says = "threshold, the excess at 100 um fell to 1.4-2.4. 3-D vs 2-D: no detectable difference (-1.2, CI -3.0 to", kind = :result,
        backing = :output, file = "aps_summary.txt",
        anchor = r"^\s+TF 100 um, network, fixed pressure, clots together\s+[\d.]+ \+/- [\d.]+ vs alone [\d.]+ \+/- [\d.]+; difference (-?[\d.]+) \[",
        script = "scripts/aps_summary.jl",
        note = "Exact. The fixed-pressure end of the range (interval [2.2, 2.7]); see aps.halfthreshold.excess.fixedflow. The same difference and interval stand at expected/aps_cascade.txt:178. Not the SD 2.4 of the 'alone' column on the same line ('vs alone 5.0 +/- 2.4'): the capture is the number after 'difference'."),
    pub("aps.dimension.compared.3d", "3", "dimensions", "The three-dimensional network of the comparison '3-D vs 2-D': the 3-D lattice with 3 vessels per junction (592 segments)";
        record = "refs/aps_record.md",
        says = "threshold, the excess at 100 um fell to 1.4-2.4. 3-D vs 2-D: no detectable difference (-1.2, CI -3.0 to", kind = :setting,
        backing = :output, file = "aps_summary.txt", anchor = r"^\s+(\d)-D minus \d-D, both 3 vessels per junction",
        script = "scripts/aps_summary.jl",
        note = "Exact. A dimension label in a literal string (scripts/aps_summary.jl:195), not a computed value. The networks compared are picked by name at scripts/aps_summary.jl:190 and :194: '3-D, degree 3' against '2-D, degree 3: honeycomb periodic across', built by chain_lattice_network with turn = true and turn = false (scripts/aps_net3d.jl:101-102), 592 segments each (expected/aps_net3d.txt:6-7). expected/aps_net3d.txt does not print this comparison."),
    pub("aps.dimension.compared.2d", "2", "dimensions", "The two-dimensional network of the comparison '3-D vs 2-D': the 2-D honeycomb periodic across the flow, 3 vessels per junction (592 segments)";
        record = "refs/aps_record.md",
        says = "threshold, the excess at 100 um fell to 1.4-2.4. 3-D vs 2-D: no detectable difference (-1.2, CI -3.0 to", kind = :setting,
        backing = :output, file = "aps_summary.txt", anchor = r"^\s+\d-D minus (\d)-D, both 3 vessels per junction",
        script = "scripts/aps_summary.jl",
        note = "Exact. A dimension label in a literal string (scripts/aps_summary.jl:195); see aps.dimension.compared.3d. The 2-D network here is the periodic honeycomb of part B ('2-D, degree 3: honeycomb periodic across'), not the 167-segment honeycomb of part A."),
    pub("aps.dimension.difference.mean", "-1.2", "percentage points", "Mean paired difference of the share of scored segments lost, 3-D lattice minus 2-D periodic honeycomb (both 3 vessels per junction, 592 segments, same width draws), TF 100 um, fixed pressure, clots together, 200 draws";
        record = "refs/aps_record.md",
        says = "threshold, the excess at 100 um fell to 1.4-2.4. 3-D vs 2-D: no detectable difference (-1.2, CI -3.0 to", kind = :result,
        backing = :output, file = "aps_summary.txt", anchor = r"^\s+3-D minus 2-D, both 3 vessels per junction, .*\(paired\): (-?[\d.]+) points \[",
        script = "scripts/aps_summary.jl",
        note = "Exact. Printed only in the summary (scripts/aps_summary.jl:194-196; paired_comparison with seed 13 and the default 10,000 resamples, src/stats.jl:170); expected/aps_net3d.txt prints the two networks separately (its line 39: 45.6 +/- 11.3; its line 31: 46.7 +/- 13.2), whose rounded means differ by -1.1. TF 100 um, fixed pressure and clots together are stated in the heading of the block (expected/aps_summary.txt:39) and fixed in the call (scripts/aps_summary.jl:194). 'No detectable difference' is the output's own wording (the interval contains 0). Not the '-1.2' of expected/aps_summary.txt:52 ('differences from -1.2 to 1.0 points', the range over 21 comparisons)."),
    pub("aps.dimension.difference.ci.low", "-3.0", "percentage points", "Lower end of the 95% bootstrap confidence interval of the mean paired difference, 3-D lattice minus 2-D periodic honeycomb, TF 100 um, fixed pressure, clots together, 200 draws";
        record = "refs/aps_record.md",
        says = "threshold, the excess at 100 um fell to 1.4-2.4. 3-D vs 2-D: no detectable difference (-1.2, CI -3.0 to", kind = :result,
        backing = :output, file = "aps_summary.txt",
        anchor = r"^\s+3-D minus 2-D, both 3 vessels per junction, .*\(paired\): -?[\d.]+ points \[(-?[\d.]+), ", script = "scripts/aps_summary.jl",
        note = "Exact. Same line and computation as aps.dimension.difference.mean (10,000 resamples, seed 13). Printed in no other saved output."),
    pub("aps.dimension.difference.ci.high", "0.6", "percentage points", "Upper end of the 95% bootstrap confidence interval of the mean paired difference, 3-D lattice minus 2-D periodic honeycomb, TF 100 um, fixed pressure, clots together, 200 draws";
        record = "refs/aps_record.md", says = "0.6); 4 per junction cut the fixed-pressure excess from 33 to 4.5-14 points. At fixed flow (clots",
        kind = :result, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s+3-D minus 2-D, both 3 vessels per junction, .*\(paired\): -?[\d.]+ points \[-?[\d.]+, (-?[\d.]+)\]",
        script = "scripts/aps_summary.jl",
        note = "Exact. Same line and computation as aps.dimension.difference.mean. In the record the number opens a new line ('0.6); 4 per junction ...'), so the quote cannot include the '(-1.2, CI -3.0 to' that precedes it."),
    pub("aps.degree.four", "4", "vessels per junction", "Number of vessels meeting at every inner junction of the network compared with the 3-per-junction lattices: the 3-D diamond lattice of part B";
        record = "refs/aps_record.md", says = "0.6); 4 per junction cut the fixed-pressure excess from 33 to 4.5-14 points. At fixed flow (clots",
        kind = :setting, backing = :output, file = "aps_summary.txt", anchor = r"^\s+3-D, degree (\d+): diamond\s+alone ",
        script = "scripts/aps_summary.jl",
        note = "Exact. A label: the row name comes from results/aps_net3d.csv, where it is a literal string of scripts/aps_net3d.jl:120 on the network built by diamond_network(3, 3, 17) (:103). What enforces the number is a unit test: 'four segments at every inner junction' (test/runtests.jl:1576, section '3-D networks: structure, equal shear rates and conservation'). The row anchored is the diamond with the lattices' width spread (difference 4.5); line 44 is the same lattice with a matched shear spread (13.7). Also in the heading of the block (line 39, '3 or 4 vessels per junction') and at expected/aps_net3d.txt:8-9."),
    pub("aps.degree.three.excess", "33", "percentage points", "Fixed-pressure excess with 3 vessels per junction, the figure the 4-per-junction results are set against: mean paired difference, network (clots together) minus per-vessel count, 3-D lattice with 3 per junction, TF 100 um, 200 draws";
        record = "refs/aps_record.md", says = "0.6); 4 per junction cut the fixed-pressure excess from 33 to 4.5-14 points. At fixed flow (clots",
        kind = :result, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s+3-D, degree 3\s+alone [\d.]+ \+/- [\d.]+, network .*; difference (-?[\d.]+) \[", script = "scripts/aps_summary.jl",
        note = "33.3 rounds to 33. CAVEAT: the abstract gives one figure for '3 per junction'; the saved output has three networks with 3 per junction, with differences 32.0 (2-D honeycomb, line 40), 34.6 (2-D periodic honeycomb, line 41) and 33.3 (3-D lattice, line 42), and the record's own table gives the range ('32.0-34.6 points at degree 3', refs/aps_record.md:108). Only 33.3 rounds to 33, and it is the network the notes set the diamond against ('the excess over the January count fell from 33.3 to 13.7 points', refs/aps_notes.md:64), so the pin is the 3-D row. The same value stands at expected/aps_net3d.txt:65 ('100 um: 33.3 [31.8, 34.7]'). See discrepancies."),
    pub("aps.degree.four.excess.low", "4.5", "percentage points", "Lower figure of '4.5-14 points': fixed-pressure excess with 4 vessels per junction, 3-D diamond lattice with the same width spread as the lattices (CV 0.3): mean paired difference, network (clots together) minus per-vessel count, TF 100 um, 200 draws";
        record = "refs/aps_record.md", says = "0.6); 4 per junction cut the fixed-pressure excess from 33 to 4.5-14 points. At fixed flow (clots",
        kind = :result, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s+3-D, degree 4: diamond\s+alone [\d.]+ \+/- [\d.]+, network .*; difference (-?[\d.]+) \[", script = "scripts/aps_summary.jl",
        note = "Exact. The range '4.5-14' is two results, the two diamond runs: 4.5 [4.2, 4.9] with the lattices' width spread (this line) and 13.7 [13.0, 14.3] with the shear spread matched to theirs (line 44); the record's table says so (refs/aps_record.md:108). The same value stands at expected/aps_net3d.txt:66 ('100 um: 4.5 [4.2, 4.9]'). Not the 4.5 of expected/aps_summary.txt:37 (lower bracket, TF 150 um, fixed flow)."),
    pub("aps.degree.four.excess.high", "14", "percentage points", "Upper figure of '4.5-14 points': fixed-pressure excess with 4 vessels per junction, 3-D diamond lattice with its shear-rate spread matched to the 3-per-junction lattice (width CV 0.38): mean paired difference, network (clots together) minus per-vessel count, TF 100 um, 200 draws";
        record = "refs/aps_record.md", says = "0.6); 4 per junction cut the fixed-pressure excess from 33 to 4.5-14 points. At fixed flow (clots",
        kind = :result, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s+3-D, degree 4: diamond, matched shear spread\s+alone [\d.]+ \+/- [\d.]+, network .*; difference (-?[\d.]+) \[",
        script = "scripts/aps_summary.jl",
        note = "13.7 rounds to 14 (the abstract prints the upper figure of the range without a decimal). Interval [13.0, 14.3]. The same value stands at expected/aps_net3d.txt:67 ('100 um: 13.7 [13.0, 14.3]'). The capture is the number after 'difference', not the 'alone 13.7' earlier on the same line."),
    pub("aps.scale.networks", "15", "networks", "Number of 3-D networks of part C over which the fixed-flow ranges are taken: every draw of every size (3 draws each at 12^3, 20^3, 30^3 and 40^3; 1 each at 60^3, 80^3 and 110^3)";
        record = "refs/aps_record.md",
        says = "together, post hoc) 15 3-D networks up to 10^6 segments lost 30-32 vs 11-12%; fixed-pressure loss grew", kind = :setting,
        backing = :output, file = "aps_summary.txt",
        anchor = r"^\s+fixed flow, clots together, every network of every size \((\d+) networks\): lost ", script = "scripts/aps_summary.jl",
        note = "Exact. Counted: the number of rows of results/aps_scale.csv (length(sc), scripts/aps_summary.jl:235); the sizes and draws are set at scripts/aps_scale.jl:48 (3 + 3 + 3 + 3 + 1 + 1 + 1). expected/aps_scale.txt has the 15 rows (lines 7-21) but does not print the count."),
    pub("aps.scale.network.dim", "3", "dimensions", "Dimension of the part C networks ('15 3-D networks'): cubic blocks of the lattice with 3 vessels per junction";
        record = "refs/aps_record.md",
        says = "together, post hoc) 15 3-D networks up to 10^6 segments lost 30-32 vs 11-12%; fixed-pressure loss grew", kind = :setting,
        backing = :output, file = "aps_summary.txt",
        anchor = r"^C\. The twin's calculation at tumour scale \(results/aps_scale\.csv; (\d)-D lattice with 3 vessels per junction",
        script = "scripts/aps_summary.jl",
        note = "Exact. A dimension label in a literal heading (scripts/aps_summary.jl:211), not a computed value. The networks are chain_lattice_network(n, n, n) (scripts/aps_scale.jl:104), n by n by n blocks; expected/aps_scale.txt prints the sizes as n^3 (lines 7-21, column 'n x n x n') and no '3-D'. The builder's structure is unit-tested (test/runtests.jl:1544-1558, 'three segments at every junction')."),
    pub("aps.scale.segments.largest", "10^6", "segments", "Size of the largest part C network ('up to 10^6 segments'): the number of segments of the 110^3 lattice";
        record = "refs/aps_record.md",
        says = "together, post hoc) 15 3-D networks up to 10^6 segments lost 30-32 vs 11-12%; fixed-pressure loss grew", kind = :setting,
        backing = :output, file = "aps_scale.txt", anchor = r"^the largest network: (\d+) segments, a cube", script = "scripts/aps_scale.jl",
        range = (900000.0, 1100000.0),
        note = "The abstract states this as \"up to 10^6 segments\", so the row accepts a million give or take ten percent. The 110^3 lattice has 1001275."),
    pub("aps.scale.fixedflow.lost.min", "30", "% of scored segments", "Lower end of '30-32': smallest share of scored segments lost among the 15 3-D networks at a fixed total flow with clots forming together (TF 100 um)";
        record = "refs/aps_record.md",
        says = "together, post hoc) 15 3-D networks up to 10^6 segments lost 30-32 vs 11-12%; fixed-pressure loss grew", kind = :result,
        backing = :output, file = "aps_summary.txt",
        anchor = r"^\s+fixed flow, clots together, every network of every size \(\d+ networks\): lost ([\d.]+)-[\d.]+% against ",
        script = "scripts/aps_summary.jl",
        note = "30.1 rounds to 30. One end of a range over the 15 networks (minimum and maximum over every draw of every size, scripts/aps_summary.jl:234-235); the abstract prints the ends without a decimal. The minimum is the first draw at 30^3 (expected/aps_scale.txt:13, '48.1 / 30.1 / 11.9'). The primary output prints the 15 values (middle number of the column 'lost %: fixed pressure / fixed flow / January', expected/aps_scale.txt:7-21) but not the range. 'Clots together' at fixed flow differs from part A's 'one by one'; the abstract marks it '(clots together, post hoc)'."),
    pub("aps.scale.fixedflow.lost.max", "32", "% of scored segments", "Upper end of '30-32': largest share of scored segments lost among the 15 3-D networks at a fixed total flow with clots forming together (TF 100 um)";
        record = "refs/aps_record.md",
        says = "together, post hoc) 15 3-D networks up to 10^6 segments lost 30-32 vs 11-12%; fixed-pressure loss grew", kind = :result,
        backing = :output, file = "aps_summary.txt",
        anchor = r"^\s+fixed flow, clots together, every network of every size \(\d+ networks\): lost [\d.]+-([\d.]+)% against ",
        script = "scripts/aps_summary.jl",
        note = "32.1 rounds to 32. One end of a range over the 15 networks (minimum and maximum over every draw of every size, scripts/aps_summary.jl:234-235); the abstract prints the ends without a decimal. The maximum is the third draw at 20^3 (expected/aps_scale.txt:12, '54.4 / 32.1 / 12.4')."),
    pub("aps.scale.pervessel.min", "11", "% of scored segments", "Lower end of '11-12%': smallest per-vessel count (each vessel alone, January count) among the 15 3-D networks (TF 100 um)";
        record = "refs/aps_record.md",
        says = "together, post hoc) 15 3-D networks up to 10^6 segments lost 30-32 vs 11-12%; fixed-pressure loss grew", kind = :result,
        backing = :output, file = "aps_summary.txt",
        anchor = r"^\s+fixed flow, clots together, every network of every size \(\d+ networks\): lost [\d.]+-[\d.]+% against ([\d.]+)-[\d.]+% each vessel alone",
        script = "scripts/aps_summary.jl",
        note = "10.9 rounds to 11. One end of a range over the 15 networks (minimum and maximum over every draw of every size, scripts/aps_summary.jl:234-235); the abstract prints the ends without a decimal. The minimum is the first draw at 12^3 (expected/aps_scale.txt:7, '38.9 / 31.2 / 10.9')."),
    pub("aps.scale.pervessel.max", "12", "% of scored segments", "Upper end of '11-12%': largest per-vessel count (each vessel alone, January count) among the 15 3-D networks (TF 100 um)";
        record = "refs/aps_record.md",
        says = "together, post hoc) 15 3-D networks up to 10^6 segments lost 30-32 vs 11-12%; fixed-pressure loss grew", kind = :result,
        backing = :output, file = "aps_summary.txt",
        anchor = r"^\s+fixed flow, clots together, every network of every size \(\d+ networks\): lost [\d.]+-[\d.]+% against [\d.]+-([\d.]+)% each vessel alone",
        script = "scripts/aps_summary.jl",
        note = "12.4 rounds to 12. One end of a range over the 15 networks (minimum and maximum over every draw of every size, scripts/aps_summary.jl:234-235); the abstract prints the ends without a decimal. The maximum is reached twice (expected/aps_scale.txt:9 and :12, the third draws at 12^3 and 20^3)."),
    pub("aps.scale.fixedpressure.lost.largest", "99.4", "% of scored segments", "Share of scored segments lost at a fixed pressure difference (clots together) in the largest 3-D network, 110^3 = 1,001,275 segments, one draw, TF 100 um: the value the fixed-pressure loss grew to with size";
        record = "refs/aps_record.md", says = "with size, to 99.4%. In 64 2-D networks (O2 use 7.0 mmHg/s), clot spread at fixed pressure",
        kind = :result, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s+lost % \(clots together at both drives\): fixed pressure ([\d.]+), fixed flow ", context = "110^3:",
        script = "scripts/aps_summary.jl",
        note = "Exact. The row label recurs for every size (lines 59, 62, 65, 68, 71, 74, 77); 110^3 is the last block, so after the context line (76) the pattern matches line 77 only. The primary output prints the same value on the row of that network (expected/aps_scale.txt:21, '99.4 / 30.7 / 12.2'). 'Grew with size': the means by size are 45.9, 51.2, 53.5, 54.1, 57.7, 75.9, 99.4 (same row label, lines 59-77); the record's table gives the ends ('45.9% at 1,332 segments to 99.4% at 1,001,275', refs/aps_record.md:110). The quote runs into the next sentence because the sentence breaks across lines in the record ('... loss grew' / 'with size, to 99.4%.')."),

    # ---- APS 2027: the abstract's results, necrosis and oxygen, and its conclusions
    pub("aps.anoxia.networks.count", "64", "networks", "Number of 2-D networks (width draws of the 8-by-14 honeycomb of part D) in which tissue anoxia after clot spread was computed";
        record = "refs/aps_record.md", says = "In 64 2-D networks (O2 use 7.0 mmHg/s), clot spread at fixed pressure (TF 100 um)", kind = :setting,
        backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*default oxygen values: networks after the cascade \(\d+ um cells; (\d+) width draws;", script = "scripts/aps_summary.jl",
        note = "Exact (a count). Computed print: scripts/aps_summary.jl:316 counts the distinct draws in results/aps_necrosis.csv, which scripts/aps_necrosis.jl writes (nnet = quick ? 8 : 64, its line 291). Also printed at expected/aps_flowo2.txt:3 (^Networks of part D: (\\d+) width draws of the 8-by-14 honeycomb), expected/aps_necrosis.txt:41 ('(64 draws)') and expected/aps_flowo2_budget.txt:27 ('(64 draws)')."),
    pub("aps.anoxia.networks.dimension", "2", "D (dimensions; printed as 2-D)", "Dimension of the networks of part D and of their oxygen model, printed as the label '2-D' ('64 2-D networks'): planar honeycombs, each segment a disc in a plane of tissue";
        record = "refs/aps_record.md", says = "In 64 2-D networks (O2 use 7.0 mmHg/s), clot spread at fixed pressure", kind = :setting,
        backing = :output, file = "aps_slab3d.txt",
        anchor = r"^\s*default, fixed pressure, TF 100 um: 3-D slab [\d.]+% against part D.s (\d)-D discs", script = "scripts/aps_slab3d.jl",
        note = "A label, not a computed value: no output prints the dimension as a number. The words '2-D discs' on the anchored line are a string literal (scripts/aps_slab3d.jl:260), so the anchor only proves that the row is still there. Lines 120 to 125 of the file carry the same label; expected/aps_summary.txt:4 also calls the honeycomb of part A '2-D'. Published inside the compound '2-D'."),
    pub("aps.anoxia.o2use.default", "7.0", "mmHg/s", "Default oxygen consumption of the tissue ('O2 use'): the largest rate of the Michaelis-Menten law, M0/alpha, used for the 64 2-D networks";
        record = "refs/aps_record.md", says = "64 2-D networks (O2 use 7.0 mmHg/s), clot spread at fixed pressure (TF 100 um)", kind = :setting,
        backing = :output, file = "aps_summary.txt", anchor = r"^\s*parameters: default [\d.]+ mmHg in the vessel, consumption ([\d.]+) mmHg/s",
        script = "scripts/aps_summary.jl",
        note = "6.98 rounds to 7.0. Computed print (scripts/aps_summary.jl:382) of p_default.M0 / p_default.alpha = 7.4e-3 / 1.06e-3 = 6.981 mmHg/s (src/oxygen.jl:29-30). The other outputs print '7.0 mmHg/s' inside string-literal labels, which do not follow the parameter: expected/aps_necrosis.txt:51, expected/aps_flowo2.txt:6 and :11, expected/aps_flowo2_budget.txt:8, expected/aps_slab3d.txt:6 and :109."),
    pub("aps.anoxia.fixedpressure.tflength", "100", "um", "Length of exposed tissue factor (TF) in the clot-spread case at fixed pressure (clots together) for which 21.6% anoxic tissue is reported";
        record = "refs/aps_record.md", says = "networks (O2 use 7.0 mmHg/s), clot spread at fixed pressure (TF 100 um)", kind = :setting,
        backing = :output, file = "aps_necrosis.txt",
        anchor = r"^\s*TF (100) um, after the cascade \(fixed pressure, clots together\): segments lost", script = "scripts/aps_necrosis.jl",
        note = "Exact. The capture group is the literal row label, because the same row is printed for TF 75, 100 and 125 um (lines 29, 31, 33): the anchor only proves that the TF 100 um row is still there. The label is a computed print (round(Int, L), scripts/aps_necrosis.jl:369) of the setting tf4 = [75.0, 100.0, 125.0] (line 338). expected/aps_flowo2.txt:14 and expected/aps_flowo2_budget.txt:30 name the case 'TF 100 um' in string literals (scripts/aps_flowo2.jl:252, scripts/aps_flowo2_budget.jl:126)."),
    pub("aps.anoxia.fixedflow.tflength", "150", "um", "Length of exposed tissue factor (TF) in the clot-spread case at fixed flow (clots one by one) for which 10.9% anoxic tissue is reported";
        record = "refs/aps_record.md", says = "and fixed flow (one by one, TF 150 um) left 21.6% and 10.9% of tissue anoxic", kind = :setting,
        backing = :output, file = "aps_necrosis.txt", anchor = r"^\s*TF (\d+) um, after the cascade \(fixed flow, clots one by one\): segments lost",
        script = "scripts/aps_necrosis.jl",
        note = "Exact. Computed print (round(Int, L), scripts/aps_necrosis.jl:369) of the setting tf4_flow = [150.0] (line 339); the fixed-flow row is printed for 150 um only, so the group captures the digits. expected/aps_flowo2.txt:17 and expected/aps_flowo2_budget.txt:31 name the case 'TF 150 um' in string literals (scripts/aps_flowo2.jl:251, scripts/aps_flowo2_budget.jl:126)."),
    pub("aps.anoxia.fixedpressure.tf100.mean", "21.6", "% of tissue", "Mean share of the scored tissue left anoxic (below 0.7 mmHg; full 2-D oxygen model on 4-um cells, walls at 60 mmHg, default consumption) after clot spread at fixed pressure, clots together, TF 100 um; mean over the 64 networks";
        record = "refs/aps_record.md", says = "left 21.6% and 10.9% of tissue anoxic with walls at 60 mmHg, vs", kind = :result, backing = :output,
        file = "aps_necrosis.txt",
        anchor = r"^\s*TF 100 um, after the cascade \(fixed pressure, clots together\): segments lost [\d.]+%; anoxic tissue: full model ([\d.]+)%",
        script = "scripts/aps_necrosis.jl",
        note = "Exact at the digits published (the file prints one decimal; the mean is printed at scripts/aps_necrosis.jl:369-370). Also printed at expected/aps_summary.txt:118 ('anoxic tissue (full model) 21.6 +/- 27.6%'), expected/aps_flowo2.txt:14 ('with fixed walls 21.6 +/- 27.6%') and expected/aps_flowo2_budget.txt:30 ('fixed walls at 60 mmHg 21.6%'). The summary row is not the anchor because its label recurs for the measured values (line 151: 38.3), so only a first-match rule could select it (context 'default oxygen values: networks after the cascade')."),
    pub("aps.anoxia.fixedflow.tf150.mean", "10.9", "% of tissue", "Mean share of the scored tissue left anoxic (below 0.7 mmHg; full 2-D oxygen model on 4-um cells, walls at 60 mmHg, default consumption) after clot spread at fixed flow, clots one by one, TF 150 um; mean over the 64 networks";
        record = "refs/aps_record.md", says = "(one by one, TF 150 um) left 21.6% and 10.9% of tissue anoxic with walls at 60 mmHg, vs",
        kind = :result, backing = :output, file = "aps_necrosis.txt",
        anchor = r"^\s*TF 150 um, after the cascade \(fixed flow, clots one by one\): segments lost [\d.]+%; anoxic tissue: full model ([\d.]+)%",
        script = "scripts/aps_necrosis.jl",
        note = "Exact at the digits published (the file prints one decimal). Also printed at expected/aps_summary.txt:120 ('anoxic tissue (full model) 10.9 +/- 11.4%'), expected/aps_flowo2.txt:17 ('with fixed walls 10.9 +/- 11.4%') and expected/aps_flowo2_budget.txt:31 ('fixed walls at 60 mmHg 10.9%')."),
    pub("aps.anoxia.wallpo2", "60", "mmHg", "Oxygen pressure held at the wall of every open vessel ('walls at 60 mmHg') in the 2-D anoxia computation with fixed walls; the package default P_blood";
        record = "refs/aps_record.md", says = "21.6% and 10.9% of tissue anoxic with walls at 60 mmHg, vs", kind = :setting, backing = :output,
        file = "aps_necrosis.txt", anchor = r"^\s*coarse grid \([\d.]+ um cells\): effective vessel pressure [\d.]+ mmHg \(blood ([\d.]+) mmHg\)",
        script = "scripts/aps_necrosis.jl",
        note = "60.0 printed, 60 published. Computed print of p.P_blood (scripts/aps_necrosis.jl:137; default 60.0 at src/oxygen.jl:32). Other computed prints: expected/aps_summary.txt:161 (^\\s*parameters: default ([\\d.]+) mmHg in the vessel, consumption) and expected/aps_flowo2.txt:7 (^\\s*\\(the walls of part D held ([\\d.]+) mmHg). The same pattern in expected/aps_necrosis_measured.txt reads 26.0, the measured value set."),
    pub("aps.anoxia.pervessel.tf100.mean", "0", "% of tissue", "Mean share of the scored tissue anoxic when clotting is counted per vessel (the January count: each vessel judged alone, no spread) in the same 64 networks, TF 100 um, walls at 60 mmHg; the comparator of the 21.6%";
        record = "refs/aps_record.md", says = "0% counted per vessel; blood-borne oxygen added 13.1 and 11.1 points at the networks' perfusion",
        kind = :result, backing = :output, file = "aps_necrosis.txt",
        anchor = r"^\s*TF 100 um, January count: segments lost [\d.]+%; anoxic tissue: full model ([\d.]+)%", script = "scripts/aps_necrosis.jl",
        note = "0.0 printed, 0 published. The one numeral '0%' of the abstract stands for both cases, so it has two entries: this one (TF 100 um) and aps.anoxia.pervessel.tf150.mean. Also expected/aps_summary.txt:118 ('vs 0.0 +/- 0.0%') and expected/aps_flowo2.txt:14 ('January count (fixed walls) 0.0%')."),
    pub("aps.anoxia.pervessel.tf150.mean", "0", "% of tissue", "Mean share of the scored tissue anoxic when clotting is counted per vessel (the January count: each vessel judged alone, no spread) in the same 64 networks, TF 150 um, walls at 60 mmHg; the comparator of the 10.9%";
        record = "refs/aps_record.md", says = "0% counted per vessel; blood-borne oxygen added 13.1 and 11.1 points", kind = :result,
        backing = :output, file = "aps_necrosis.txt",
        anchor = r"^\s*TF 150 um, January count: segments lost [\d.]+%; anoxic tissue: full model ([\d.]+)%", script = "scripts/aps_necrosis.jl",
        note = "0.0 printed, 0 published: a rounded zero, not an exact one. refs/aps_notes.md:678-679 says the January count's cases are 0.0% in 254 of 256, the other two, at 150 um, 0.24 and 0.16%, which makes the mean over the 64 draws about 0.006%; expected/aps_summary.txt:116 prints 'full model 0.0% in 254 of 256'. Second entry for the abstract's one '0%' (see aps.anoxia.pervessel.tf100.mean). Also expected/aps_summary.txt:120 ('vs 0.0 +/- 0.0%') and expected/aps_flowo2.txt:17 ('January count (fixed walls) 0.0%')."),
    pub("aps.bloodborne.excess.fixedpressure.tf100.ownflow", "13.1", "percentage points", "Anoxic tissue added when the oxygen is carried by the blood (human blood entering at 60 mmHg) instead of held at 60 mmHg at the walls, after the cascade at fixed pressure (TF 100 um), at the networks' own perfusion: mean paired difference over the 64 networks";
        record = "refs/aps_record.md", says = "blood-borne oxygen added 13.1 and 11.1 points at the networks' perfusion (3.1", kind = :result,
        backing = :output, file = "aps_flowo2_budget.txt",
        anchor = r"^\s*after the cascade at fixed pressure \(TF 100 um\): anoxic with blood-borne oxygen .*blood-borne minus fixed walls .* at glioma.s flow \([^)]*\), (-?[\d.]+) \[[^\]]*\] at the networks. own",
        script = "scripts/aps_flowo2_budget.jl",
        note = "Exact at the digits published. The number is first printed by scripts/aps_flowo2.jl at expected/aps_flowo2.txt:15 ('blood-borne minus fixed walls (same perfused segments): 13.1 points [11.3, 14.7]'), the line whose interval the record's table quotes; but that row label is on lines 13, 15 and 18, and line 15 is not the last of them, so no pattern selects it alone under the one-line rule. With a first-match-after-context rule it is: context 'after the cascade at fixed pressure (TF 100 um, clots together): segments lost', regex ^\\s*blood-borne minus fixed walls \\(same perfused segments\\): (-?[\\d.]+) points. The anchored line is the recomputation of the same mean by scripts/aps_flowo2_budget.jl (line 274) from results/aps_flowo2.csv, so scripts/aps_flowo2.jl must have run first; its bootstrap interval differs in the last digit ([11.3, 14.8]; seed 4000 + L against 1000 + L; see discrepancies). Check: 34.7 - 21.6 = 13.1 (expected/aps_flowo2.txt:14)."),
    pub("aps.bloodborne.excess.fixedflow.tf150.ownflow", "11.1", "percentage points", "Anoxic tissue added when the oxygen is carried by the blood (human blood entering at 60 mmHg) instead of held at 60 mmHg at the walls, after the cascade at fixed flow (clots one by one, TF 150 um), at the networks' own perfusion: mean paired difference over the 64 networks";
        record = "refs/aps_record.md", says = "per vessel; blood-borne oxygen added 13.1 and 11.1 points at the networks' perfusion (3.1",
        kind = :result, backing = :output, file = "aps_flowo2.txt",
        anchor = r"^\s*blood-borne minus fixed walls \(same perfused segments\): (-?[\d.]+) points",
        context = "after the cascade at fixed flow (TF 150 um, clots one by one): segments lost", script = "scripts/aps_flowo2.jl",
        note = "Exact at the digits published. The row label is on lines 13, 15 and 18; the context is the heading of the fixed-flow case (line 17, the first line that contains it), after which only line 18 matches. Bootstrap interval [10.1, 12.0] (seed 1000 + L, scripts/aps_flowo2.jl:265). Recomputed at expected/aps_flowo2_budget.txt:31 ('11.1 [10.1, 12.1] at the networks' own', another seed). Check: 22.0 - 10.9 = 11.1 (line 17)."),
    pub("aps.bloodborne.perfusion.own", "3.1", "mL/100 mL/min", "Perfusion of the 64 networks at their own flow ('the networks' perfusion'): total blood flow per volume of tissue of the 150-um slab, every segment open; mean over the draws";
        record = "refs/aps_record.md", says = "oxygen added 13.1 and 11.1 points at the networks' perfusion (3.1", kind = :result, backing = :output,
        file = "aps_flowo2_budget.txt",
        anchor = r"^\s*every segment open: total blood flow [\d.]+ nL/min; perfusion ([\d.]+) \+/- [\d.]+ mL/100 mL/min",
        script = "scripts/aps_flowo2_budget.jl",
        note = "3.14 rounds to 3.1. Computed at scripts/aps_flowo2_budget.jl:183 (Q / V * 60 * 100) and printed at line 188 as mean +/- SD over the draws (3.14 +/- 0.33, range 2.52 to 3.88). It is the perfusion of the open networks. The file prints the same value after the cascade at fixed flow (line 12) but 1.95 +/- 0.87 after the cascade at fixed pressure (line 11), while the abstract attaches 3.1 to both excesses (see discrepancies). The '100' of the unit 'mL/100 mL/min' has no entry."),
    pub("aps.bloodborne.depth", "150", "um", "Depth of tissue that the 2-D slice stands for when the oxygen is carried by the blood ('150-um depth'): each segment's disc stands for the segment's whole length, so the perfusion is per volume of a 150-um slab";
        record = "refs/aps_record.md", says = "mL/100 mL/min, 150-um depth) but 2.1 and 1.7 at glioma flow (36, clots kept).", kind = :setting,
        backing = :output, file = "aps_flowo2_budget.txt",
        anchor = r"^\s*perfusion = total blood flow / tissue of the slab \(the slice.s tissue times (\d+) um\)",
        script = "scripts/aps_flowo2_budget.jl",
        note = "Exact. The '150 um' on this line is a string literal (scripts/aps_flowo2_budget.jl:162), as is the one on line 3 of the file (script line 146), so the anchor proves the row, not the setting. The value used is const SIDE4 = 150um, the side of the honeycomb (scripts/aps_flowo2_budget.jl:81, used at line 181), and, in the oxygen transport itself, the default seg_length = net.len (src/o2transport.jl:432). A computed consistency check is line 4 of the file: 2873.6 thousand um^3 / 19157 um^2 = 150.0 um. Not the 140-um slab of part F (expected/aps_slab3d.txt:3)."),
    pub("aps.bloodborne.excess.fixedpressure.tf100.gliomaflow", "2.1", "percentage points", "Anoxic tissue added by blood-borne oxygen over walls held at 60 mmHg after the cascade at fixed pressure (TF 100 um), with each network's flows raised to glioma perfusion (36.3 mL/100 mL/min) and the clots kept: mean paired difference over the 64 networks";
        record = "refs/aps_record.md", says = "mL/min, 150-um depth) but 2.1 and 1.7 at glioma flow (36, clots kept). The 20-um", kind = :result,
        backing = :output, file = "aps_flowo2_budget.txt",
        anchor = r"^\s*after the cascade at fixed pressure \(TF 100 um\): anoxic with blood-borne oxygen .*; blood-borne minus fixed walls (-?[\d.]+) points \[[^\]]*\] at glioma.s flow",
        script = "scripts/aps_flowo2_budget.jl",
        note = "Exact at the digits published. Bootstrap interval [1.7, 2.4] (seed 5000 + L, scripts/aps_flowo2_budget.jl:275). Check on the same line: 23.7 - 21.6 = 2.1. Not the 2.1 points of the open networks at their own flow (expected/aps_flowo2.txt:13, and line 29 of this file)."),
    pub("aps.bloodborne.excess.fixedflow.tf150.gliomaflow", "1.7", "percentage points", "Anoxic tissue added by blood-borne oxygen over walls held at 60 mmHg after the cascade at fixed flow (clots one by one, TF 150 um), with each network's flows raised to glioma perfusion (36.3 mL/100 mL/min) and the clots kept: mean paired difference over the 64 networks";
        record = "refs/aps_record.md", says = "150-um depth) but 2.1 and 1.7 at glioma flow (36, clots kept). The 20-um grid", kind = :result,
        backing = :output, file = "aps_flowo2_budget.txt",
        anchor = r"^\s*after the cascade at fixed flow \(TF 150 um\): anoxic with blood-borne oxygen .*; blood-borne minus fixed walls (-?[\d.]+) points \[[^\]]*\] at glioma.s flow",
        script = "scripts/aps_flowo2_budget.jl",
        note = "Exact at the digits published. Bootstrap interval [1.5, 1.9] (seed 5000 + L, scripts/aps_flowo2_budget.jl:275). Check on the same line: 12.6 - 10.9 = 1.7."),
    pub("aps.bloodborne.perfusion.glioma", "36", "mL/100 mL/min", "Glioma perfusion to which each open network's flows were raised ('glioma flow'): blood flow measured by PET in viable glioma, a literature value (Sasajima 1989) used as the target of the run";
        record = "refs/aps_record.md", says = "but 2.1 and 1.7 at glioma flow (36, clots kept). The 20-um grid met the", kind = :setting,
        backing = :output, file = "aps_flowo2_budget.txt",
        anchor = r"^Part 5\. The perfusion: each draw.s flows raised until its open network is perfused at ([\d.]+) mL/100 mL/min",
        script = "scripts/aps_flowo2_budget.jl",
        note = "36.3 rounds to 36. Computed print of const PET = 36.3 (scripts/aps_flowo2_budget.jl:253, printed at line 254). A literature value used as an input, hence a setting; line 13 of the file gives its source in a string literal ('PET in the viable part of 8 untreated malignant gliomas 36.3 +/- 13.0 mL/100 mL/min, Sasajima 1989, PMID 2594150'). The flows were raised 9.3 to 14.4 times (line 28)."),
    pub("aps.fastrules.grid.cellsize", "20", "um", "Cell size of the coarse grid on which the same oxygen equations are solved as a fast rule ('the 20-um grid')";
        record = "refs/aps_record.md", says = "2.1 and 1.7 at glioma flow (36, clots kept). The 20-um grid met the", kind = :setting,
        backing = :output, file = "aps_necrosis.txt", anchor = r"^\s*coarse grid \(([\d.]+) um cells\): effective vessel pressure",
        script = "scripts/aps_necrosis.jl",
        note = "20.0 printed, 20 published. Computed print of const H = 20um (scripts/aps_necrosis.jl:60, printed at line 137). The slab has its own const H = 20um (scripts/aps_slab3d.jl:81); expected/aps_slab3d.txt:3 prints 'cells of 20 um' from a string literal (scripts/aps_slab3d.jl:131). The other outputs only name it: '20-um grid' (expected/aps_flowo2.txt:22, expected/aps_slab3d.txt:110), '20 um grid' (expected/aps_summary.txt:95)."),
    pub("aps.fastrules.grid.tests.failed", "one", "tests", "Number of tests in which the 20-um grid did not meet the tolerances set before the comparisons (bias within 2 points, limits of agreement within 5): one, the slab with the rat-tumor values at the upper bound of its calibration; a count stated as a word";
        record = "refs/aps_record.md", says = "tolerances in every test but one (slab, rat-tumor 26 mmHg, 10.7 mmHg/s, upper calibration bound: bias",
        kind = :derived, backing = :notes, script = "scripts/aps_summary.jl; scripts/aps_flowo2.jl; scripts/aps_slab3d.jl",
        note = "refs/submissions.md:34. Word-form number (a count); no output prints the count itself. Stated in words on the cited line ('passed all but one') and at refs/aps_notes.md:1060-1061 ('the only' ends line 1060 and line 1061 continues 'time in parts D to F that the grid misses the bias or limit tolerances (part D's reading of Dice draw by'). It follows from the verdicts in the saved outputs. For the 20-um grid: 'MET' at expected/aps_summary.txt:97, 103, 129 and 136 (part D: arrays and networks, default and measured values); 'within the tolerances' at expected/aps_flowo2.txt:22, 23, 41, 42, 48 and 49 (blood-borne) and at expected/aps_slab3d.txt:110, 111 and 115 (slab); 'outside the tolerances' once, at expected/aps_slab3d.txt:116 (bias -2.46, see aps.fastrules.grid.slab.rat.top.bias). A pattern that pins the single miss in the slab output (it matches line 116 only): ^\\s*(?:20-um grid|at the top of its ring):\\s+bias (-?[\\d.]+) points .*-> outside the tolerances\$. Caveats the outputs print: with Dice read by draw the measured-values networks of part D would be 'not met' (expected/aps_summary.txt:135), and one subgroup line that carries no verdict has a bias above 2 (expected/aps_summary.txt:143: 2.04, measured values, fixed flow only)."),
    pub("aps.fastrules.grid.slab.rat.wallpo2", "26", "mmHg", "Oxygen pressure at the vessel wall in the rat-tumor value set of the slab test that the 20-um grid missed: measured at the periphery of a rat mammary carcinoma (Dewhirst 1992), a literature value used as input";
        record = "refs/aps_record.md", says = "in every test but one (slab, rat-tumor 26 mmHg, 10.7 mmHg/s, upper calibration bound: bias",
        kind = :setting, backing = :output, file = "aps_slab3d.txt",
        anchor = r"^\s*values measured in a rat carcinoma \(([\d.]+) mmHg, [\d.]+ mmHg/s\):$", script = "scripts/aps_slab3d.jl",
        note = "Exact. The label on the anchored line is a string literal (scripts/aps_slab3d.jl:137); the parameter is set beside it (OxygenTissue(P_blood = 26.0, M0 = 10.7 * 1.06e-3)), so the anchor proves the row of the slab test, not the setting. The pattern ends in ':\$' because the same label opens line 7. A computed print of the same value set, from scripts/aps_necrosis.jl measured (its line 125), is expected/aps_necrosis_measured.txt:4: ^\\s*\\(oxygen values measured in a tumour: ([\\d.]+) mmHg at the vessel wall, consumption [\\d.]+ mmHg/s; (it reads 26.0). Source: refs/aps_notes.md:396."),
    pub("aps.fastrules.grid.slab.rat.o2use", "10.7", "mmHg/s", "Oxygen consumption in the rat-tumor value set of the slab test that the 20-um grid missed: measured in a rat mammary carcinoma (Dewhirst 1994, converted to mmHg/s), a literature value used as input";
        record = "refs/aps_record.md", says = "every test but one (slab, rat-tumor 26 mmHg, 10.7 mmHg/s, upper calibration bound: bias",
        kind = :setting, backing = :output, file = "aps_slab3d.txt",
        anchor = r"^\s*values measured in a rat carcinoma \([\d.]+ mmHg, ([\d.]+) mmHg/s\):$", script = "scripts/aps_slab3d.jl",
        note = "Exact. String-literal label (scripts/aps_slab3d.jl:137); the parameter beside it is M0 = 10.7 * 1.06e-3, that is 10.7 mmHg/s, so the anchor proves the row, not the setting. A computed print of the same value set (r2(p.M0 / p.alpha), scripts/aps_necrosis.jl:125, run with the argument measured) is expected/aps_necrosis_measured.txt:4: ^\\s*\\(oxygen values measured in a tumour: [\\d.]+ mmHg at the vessel wall, consumption ([\\d.]+) mmHg/s; (it reads 10.7). Source: refs/aps_notes.md:397 (range 5.8-15.6)."),
    pub("aps.fastrules.grid.slab.rat.top.bias", "-2.5", "percentage points", "Bias of the 20-um grid at the upper bound of its calibration (the top of its ring of cells) against the 3-D reference in the slab with the rat-tumor values (26 mmHg, 10.7 mmHg/s): mean difference in anoxic share over the 32 after-cascade cases of 16 draws; the one test outside the tolerances";
        record = "refs/aps_record.md", says = "-2.5); the distance rule in none (60 mmHg: 2-D +6.5; slab +5.1; blood-borne -4.7).", kind = :result,
        backing = :output, file = "aps_slab3d.txt", anchor = r"^\s*at the top of its ring: bias (-?[\d.]+) points",
        context = "every segment open: 3-D reference", script = "scripts/aps_slab3d.jl",
        note = "-2.46 rounds to -2.5. Printed with its interval [-2.65, -2.26] and the verdict '-> outside the tolerances' (|bias| above 2; scripts/aps_slab3d.jl:234, 240 and 244; seed 92). The row label is on two lines: 111 (default values: -0.84) and 116 (rat-tumor values). The context is the last line of the default block (line 113, the first line that contains it), after which only line 116 matches; the heading of the rat-tumor block cannot serve, because its text also opens line 7. A pattern without context that selects the same line by its verdict: ^\\s*at the top of its ring: bias (-?[\\d.]+) points .*-> outside the tolerances\$. In the abstract the word 'bias' ends the line before the quote."),
    pub("aps.fastrules.distance.tests.met", "none", "tests", "Number of tests in which the distance rule met the tolerances set before the comparisons: none; a count stated as a word";
        record = "refs/aps_record.md", says = "the distance rule in none (60 mmHg: 2-D +6.5; slab +5.1; blood-borne -4.7).", kind = :derived,
        backing = :notes, script = "scripts/aps_summary.jl; scripts/aps_flowo2.jl; scripts/aps_slab3d.jl",
        note = "refs/submissions.md:34. Word-form number (a count of zero); no output prints the count itself. Stated in words on the cited line, whose sentence starts on line 33 ('A distance-based rule for' / 'anoxia failed every tolerance'); part by part in refs/aps_notes.md:81-82, 89-90, 115 and 123. It follows from the verdicts in the saved outputs. For the distance rule: 'NOT MET' at expected/aps_summary.txt:94, 100, 126 and 132 (part D: arrays and networks, default and measured values); 'outside the tolerances' at expected/aps_flowo2.txt:24, 43 and 50 (blood-borne) and at expected/aps_slab3d.txt:112 and 117 (slab); no distance-rule line reads 'MET' or 'within the tolerances'. The three biases in the abstract's brackets are those of the default-value tests (expected/aps_necrosis.txt:41, expected/aps_slab3d.txt:112, expected/aps_flowo2.txt:24)."),
    pub("aps.fastrules.distance.po2", "60", "mmHg", "Vessel oxygen pressure of the three tests whose distance-rule biases are quoted ('60 mmHg:'): walls held at 60 mmHg in the 2-D networks and in the slab, blood entering at 60 mmHg in the blood-borne test (the default value set, not the rat-tumor one)";
        record = "refs/aps_record.md", says = "distance rule in none (60 mmHg: 2-D +6.5; slab +5.1; blood-borne -4.7).", kind = :setting,
        backing = :output, file = "aps_flowo2.txt",
        anchor = r"^\s*default tissue values \([\d.]+ mmHg/s\), human blood .* entering at \d+ mmHg; inflow ([\d.]+) mmHg:$",
        script = "scripts/aps_flowo2.jl",
        note = "60.0 printed, 60 published. One numeral for three tests; the anchor takes the blood-borne one, where the number is a computed print (the inflow pressure, r2(P_in[set.name]), scripts/aps_flowo2.jl:255; DEFAULT.P_in = 60.0 at line 60); the 'entering at 60 mmHg' before it on the line is part of a string-literal label. For the 2-D networks the wall value is pinned by aps.anoxia.wallpo2 (expected/aps_necrosis.txt:6, computed). For the slab it stands in a string-literal heading, expected/aps_slab3d.txt:109: ^\\s*default values \\(([\\d.]+) mmHg at the wall, [\\d.]+ mmHg/s\\):\$ (scripts/aps_slab3d.jl:136; the parameter is OxygenTissue(), P_blood = 60.0)."),
    pub("aps.fastrules.distance.2d.dimension", "2", "D (dimensions; printed as 2-D)", "Dimension label of the first of the three distance-rule tests ('2-D +6.5'): the 2-D networks of part D";
        record = "refs/aps_record.md", says = "the distance rule in none (60 mmHg: 2-D +6.5; slab +5.1; blood-borne", kind = :setting,
        backing = :output, file = "aps_slab3d.txt", anchor = r"^\s*default, fixed flow, TF 150 um: 3-D slab [\d.]+% against part D.s (\d)-D discs",
        script = "scripts/aps_slab3d.jl",
        note = "A label, not a computed value (see aps.anoxia.networks.dimension). String literal (scripts/aps_slab3d.jl:260): the anchor only proves that the row is still there. The anchored line is another row of the same comparison (lines 120 to 125)."),
    pub("aps.fastrules.distance.2d.bias", "+6.5", "percentage points", "Bias of the distance rule against the full 2-D oxygen model (distance rule minus full model, share of tissue called anoxic) in the 64 2-D networks after the cascade, walls at 60 mmHg: the design's test set of 256 cases (TF 75, 100 and 125 um at fixed pressure, TF 150 um at fixed flow)";
        record = "refs/aps_record.md", says = "in none (60 mmHg: 2-D +6.5; slab +5.1; blood-borne -4.7).", kind = :result, backing = :output,
        file = "aps_necrosis.txt",
        anchor = r"^\s*after the cascade \(\d+ cases, the design.s test set\): distance rule minus full model: bias (-?[\d.]+) points",
        script = "scripts/aps_necrosis.jl",
        note = "The file prints 6.55 [6.02, 7.05] without a sign (the plus sign is the abstract's); the abstract prints +6.5. The two-decimal print sits exactly on the rounding boundary, so by itself it does not decide between 6.5 and 6.6, and a checker must let a half count either way (rounds_to in test/regress.jl does). The subgroup biases in expected/aps_summary.txt decide it: (192 x 6.06 + 64 x 8.00) / 256 = 6.545 (lines 105 and 109), and with the last-digit uncertainty of those two prints the pooled bias lies between 6.540 and 6.550, hence between 6.545 and 6.550 given its own print, which rounds to 6.5. Not a discrepancy. The same 6.55 is printed at expected/aps_summary.txt:99, and the record's own table gives +6.55 (refs/aps_record.md:116). Seed 43 (scripts/aps_necrosis.jl:380)."),
    pub("aps.fastrules.distance.slab.bias", "+5.1", "percentage points", "Bias of the distance rule against the 3-D reference in the slab with the default values (60 mmHg at the wall, 7.0 mmHg/s): mean difference in anoxic share over the 32 after-cascade cases of 16 draws";
        record = "refs/aps_record.md", says = "-2.5); the distance rule in none (60 mmHg: 2-D +6.5; slab +5.1;", kind = :result, backing = :output,
        file = "aps_slab3d.txt", anchor = r"^\s*distance rule:\s+bias (\d\.\d+) points", script = "scripts/aps_slab3d.jl",
        note = "5.09 rounds to 5.1 (the plus sign is the abstract's). Interval [3.98, 6.19], verdict '-> outside the tolerances' (seed 93, scripts/aps_slab3d.jl:241 and 245). The row label 'distance rule:' is on two lines, 112 (default values) and 117 (rat-tumor values: 10.27), and line 112 comes first, so no context line can exclude line 117 under the one-line rule. The pattern therefore tells the two apart by the form of the number (one digit before the point). That is a weak discriminator: it stops matching if the default bias reaches 10 or turns negative, and matches twice if the rat-tumor bias falls below 10. With a first-match-after-context rule use context 'Part 3. The fast rules against the 3-D reference' and regex ^\\s*distance rule:\\s+bias (-?[\\d.]+) points."),
    pub("aps.fastrules.distance.bloodborne.bias", "-4.7", "percentage points", "Bias of the distance rule (part D's maps, which do not see the blood) against the anoxic share with blood-borne oxygen in the 64 networks after the cascade (TF 100 um at fixed pressure and TF 150 um at fixed flow, 128 cases), default values, blood entering at 60 mmHg, at the networks' own perfusion";
        record = "refs/aps_record.md", says = "rule in none (60 mmHg: 2-D +6.5; slab +5.1; blood-borne -4.7).", kind = :result, backing = :output,
        file = "aps_flowo2.txt", anchor = r"^\s*distance rule \(part D.s maps; it cannot see the blood\): bias (-?[\d.]+) points",
        script = "scripts/aps_flowo2.jl",
        note = "-4.68 rounds to -4.7. Interval [-5.32, -4.06], verdict '-> outside the tolerances' (seed 53, scripts/aps_flowo2.jl:301-302). Recomputed with the same seed at expected/aps_flowo2_budget.txt:32 ('against -4.68 [-5.32, -4.06] at the networks' own (part E)'), where the same line gives 5.52 at glioma's flow. The rat-value sets print 'distance rule bias' with no bracket and no colon (lines 43 and 50), so the pattern matches line 24 only."),
    pub("aps.conclusions.tested.dimension", "2", "D (dimensions; printed as 2-D)", "Dimension label in the Conclusions: mapping anoxia by oxygen transport was 'tested in 2-D and a slab' (the 2-D networks of parts D and E, and the 3-D slab of part F)";
        record = "refs/aps_record.md", says = "transport (tested in 2-D and a slab), not distance; TF length, drive, size, junction degree, closure,",
        kind = :setting, backing = :output, file = "aps_slab3d.txt",
        anchor = r"^\s*default, every segment open: 3-D slab [\d.]+% against part D.s (\d)-D discs", script = "scripts/aps_slab3d.jl",
        note = "A label, not a computed value (see aps.anoxia.networks.dimension); it is the only numeral in the Conclusions paragraph. String literal (scripts/aps_slab3d.jl:260): the anchor only proves that the row is still there."),

    # ---- APS 2027: the rest of the record: methods, limits, independent checks
    pub("aps.rec.methods.drive.pressure.upstream_share", "0", "", "Value of the keyword upstream_share (share of the driving pressure taken up by the feeding vessels) that makes the cascade's drive a fixed pressure difference across the network";
        record = "refs/aps_record.md", says = "across the network (`upstream_share = 0`): a clot takes flow away and", kind = :setting,
        backing = :test, test = "network: clots, and the blood that finds another way",
        note = "Test section \"network: clots, and the blood that finds another way\" (from line 1321). The assertion follows clot_cascade called without the keyword (line 1327), so with its default upstream_share = 0.0 (src/vesselnet.jl:212), and requires the pressure difference to stay dp. The line does not show the value, so file_value is empty. Passed explicitly as 0.0 in scripts/aps_cascade.jl:52 and scripts/aps_net3d.jl:80. No saved output prints the keyword."),
    pub("aps.rec.methods.drive.flow.upstream_share", "1", "", "Value of the keyword upstream_share that makes the cascade's drive a fixed total flow through the network";
        record = "refs/aps_record.md", says = "fixed total flow** (`upstream_share = 1`): the blood a clot turns away is pushed through",
        kind = :setting, backing = :test, test = "network: clots, and the blood that finds another way",
        note = "Test section \"network: clots, and the blood that finds another way\" (from line 1321). This line runs the cascade with upstream_share = 1.0; the assertion on line 1331 requires the total flow to stay and the pressure difference to double. Passed as 1.0 in scripts/aps_cascade.jl:53. Written 1.0 in the code, 1 in the record. No saved output prints the keyword."),
    pub("aps.rec.methods.drives.count", "Two", "drives", "Number of drives that bracket a real network (fixed pressure difference; fixed total flow); a count stated as a word";
        record = "refs/aps_record.md", says = "until nothing new clots. Two drives bracket a real network, which lies between them:", kind = :setting,
        backing = :notes,
        note = "Word-form number; no saved output or test prints the count. docs/models.md:343 ('The two drives.') states it. The code takes any upstream_share from 0 to 1, and scripts/aps_cascade.jl:52-53 also runs 0.5 ('half upstream, together' in expected/aps_cascade.txt), which is not one of the two. Repeated on the record's line 131."),
    pub("aps.rec.methods.honeycomb.scored", "79", "segments", "Number of scored (inner) segments of the 2-D honeycomb of step 7 (167 segments in all); losses are given as % of these 79";
        record = "refs/aps_record.md",
        says = "(167 segments, 79 scored), the same honeycomb periodic across, 3-D lattices with 3 vessels per junction", kind = :setting,
        backing = :output, file = "aps_cascade.txt",
        anchor = r"^the network: a honeycomb of \d+ segments \(.*mean wall shear rate of the (\d+) scored inner segments",
        script = "scripts/aps_cascade.jl",
        note = "Exact match. A property of the network (8-by-14 honeycomb), not a statistic. Also expected/aps_cascade.txt:16 and :160, expected/aps_net3d.txt:5, expected/aps_flowo2.txt:3, expected/aps_slab3d.txt:3; NSCORED = 79 in scripts/aps_summary.jl:125. The summary does not print it."),
    pub("aps.rec.methods.direct.solver.nodes", "a few thousand", "nodes", "Network size up to which the direct (dense) flow solver is used, above which the preconditioned conjugate-gradient solver is used; a magnitude stated in words";
        record = "refs/aps_record.md", says = "A direct solver is used up to a few thousand nodes and a preconditioned conjugate-gradient",
        kind = :setting, backing = :none,
        note = "Word-form magnitude. Nothing in the repository sets or prints such a size: the code has no switch on size (solver::Symbol = :direct is the default, src/vesselnet.jl:214). The APS scripts use the direct solver on up to 670 segments (expected/aps_cascade.txt:162) and conjugate gradients (solver = :cg, scripts/aps_scale.jl:112-114) from 1332 segments (expected/aps_scale.txt:7). The comment in src/bignet.jl says 'exact and fast for a few' (line 5) 'hundred nodes' (line 6). See discrepancies."),
    pub("aps.rec.methods.fastrules.count", "Two", "fast rules", "Number of fast rules for anoxic tissue tested against the reference oxygen model (the distance rule; the 20-um grid); a count stated as a word";
        record = "refs/aps_record.md", says = "tissue below 0.7 mmHg is labelled anoxic. Two fast rules are tested against it, each", kind = :setting,
        backing = :notes,
        note = "Word-form number; no saved output or test prints the count (the outputs print one line per rule, e.g. expected/aps_necrosis.txt:4 and :6). refs/aps_notes.md:30 states it."),
    pub("aps.rec.methods.slab.thickness", "140", "um", "Thickness of the 3-D slab of tissue in which the 2-D networks of part D are laid (part F, added after the design)";
        record = "refs/aps_record.md", says = "the same 2-D networks laid in a **3-D slab** 140 um thick with each segment a", kind = :setting,
        backing = :output, file = "aps_slab3d.txt", anchor = r"^Slab [\d.]+ by [\d.]+ by ([\d.]+) um:", script = "scripts/aps_slab3d.jl",
        note = "A setting, printed as 140.0: const T = 140um in scripts/aps_slab3d.jl:83. Not the abstract's 150-um depth (tissue depth per segment in the blood-borne runs) or its 130 um (disc spacing)."),
    pub("aps.rec.methods.bootstrap.resamples", "2,000", "resamples", "Number of bootstrap resamples the record gives for the paired confidence intervals over draws";
        record = "refs/aps_record.md", says = "paired bootstrap confidence intervals over draws (2,000 resamples), sign-flip tests with Holm",
        kind = :setting, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*at the TF length where the network's clotted share is [\d.]+%: .*95% CI over draws, ([\d,]+) resamples\)",
        script = "scripts/aps_summary.jl",
        note = "Exact match on this line only, the calibration to glioblastoma's 10.7% ('for _ in 1:2000', scripts/aps_summary.jl:448 and :466; literal text of line 455). NOT the resamples of the other paired intervals: 100,000 in the paired comparisons of part A (scripts/aps_cascade.jl:206, :220, :334; scripts/aps_summary.jl:102), 10,000 by default elsewhere (src/stats.jl:71, :98, :170). See discrepancies."),
    pub("aps.rec.methods.tolerance.cases.share", "90", "% of cases", "Tolerance for the fast oxygen rules, set before the comparisons: at least this share of the cases must lie within 5 points of the full model";
        record = "refs/aps_record.md",
        says = "90% of cases within 5 points, mean Dice at least 0.8) were fixed **before** those comparisons were run.", kind = :setting,
        backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*(?:NOT )?MET\s+\[set before the comparisons\] H2, networks, 20 um grid adequate .*>= (\d+)% of cases within \d+ points",
        script = "scripts/aps_summary.jl",
        note = "Exact match. Literal text of the criterion (crit_text, scripts/aps_summary.jl:257), applied in code on lines 279 and 291; printed on 8 verdict lines (94, 97, 100, 103, 126, 129, 132, 136), of which this anchor takes line 103."),
    pub("aps.rec.methods.tolerance.cases.band", "5", "points", "Band of the per-case tolerance for the fast oxygen rules: a case counts as agreeing when the fast rule's anoxic share is within this many percentage points of the full model's (the criterion '90% of cases within 5 points')";
        record = "refs/aps_record.md",
        says = "90% of cases within 5 points, mean Dice at least 0.8) were fixed **before** those comparisons were run.", kind = :setting,
        backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*(?:NOT )?MET\s+\[set before the comparisons\] H2, networks, 20 um grid adequate .*>= \d+% of cases within (\d+) points",
        script = "scripts/aps_summary.jl",
        note = "Exact match; same line and text as aps.rec.methods.tolerance.cases.share. A separate criterion from the abstract's limits of agreement +/-5, with the same value; in code count(x -> abs(x) <= 5, diff), scripts/aps_summary.jl:74. The table repeats it (record line 114)."),
    pub("aps.rec.methods.tolerance.dice", "0.8", "", "Tolerance for the fast oxygen rules, set before the comparisons: mean Dice overlap of the anoxic maps at least this (over the cases where the full model has >= 5% anoxic)";
        record = "refs/aps_record.md",
        says = "90% of cases within 5 points, mean Dice at least 0.8) were fixed **before** those comparisons were run.", kind = :setting,
        backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*(?:NOT )?MET\s+\[set before the comparisons\] H2, networks, 20 um grid adequate .*mean Dice >= ([\d.]+) over the cases",
        script = "scripts/aps_summary.jl",
        note = "Exact match; same line and text as aps.rec.methods.tolerance.cases.share. In code: dice >= 0.8, scripts/aps_summary.jl:279 and :291."),
    pub("aps.rec.methods.criteria.before.met", "3", "criteria", "Number of the criteria set before the comparisons that were met (of 6)";
        record = "refs/aps_record.md", says = "carries the label of when it was written: 3 of 6 set before the comparisons were met, 4 of 4 written",
        kind = :result, backing = :output, file = "aps_summary.txt", anchor = r"^Criteria set before the comparisons: (\d+) of \d+ met",
        script = "scripts/aps_summary.jl",
        note = "Exact match. Tally printed by scripts/aps_summary.jl:491-494 from the verdict lines; met: 97, 103, 172; not met: 94, 100, 173. It covers the summary's criteria only: the slab and blood-borne tests carry their verdicts in their own outputs."),
    pub("aps.rec.methods.criteria.before.total", "6", "criteria", "Number of criteria set before the comparisons they judge (3 of them met)";
        record = "refs/aps_record.md", says = "carries the label of when it was written: 3 of 6 set before the comparisons were met, 4 of 4 written",
        kind = :setting, backing = :output, file = "aps_summary.txt", anchor = r"^Criteria set before the comparisons: \d+ of (\d+) met",
        script = "scripts/aps_summary.jl",
        note = "Exact match. The six verdict lines labelled '[set before the comparisons]': 94, 97, 100, 103, 172, 173."),
    pub("aps.rec.methods.criteria.pilot.met", "4", "criteria", "Number of the criteria written after the 200-draw pilot that were met (of 4; the clot-spread criterion H1 at TF 100 and 150 um under both drives)";
        record = "refs/aps_record.md", says = "carries the label of when it was written: 3 of 6 set before the comparisons were met, 4 of 4 written",
        kind = :result, backing = :output, file = "aps_summary.txt", anchor = r"^Criteria written after a pilot: (\d+) of \d+ met",
        script = "scripts/aps_summary.jl", note = "Exact match. The four verdict lines labelled '[written after a pilot]' are lines 29-32, all MET."),
    pub("aps.rec.methods.criteria.pilot.total", "4", "criteria", "Number of criteria written after the 200-draw pilot (all 4 met)";
        record = "refs/aps_record.md", says = "carries the label of when it was written: 3 of 6 set before the comparisons were met, 4 of 4 written",
        kind = :setting, backing = :output, file = "aps_summary.txt", anchor = r"^Criteria written after a pilot: \d+ of (\d+) met",
        script = "scripts/aps_summary.jl", note = "Exact match. Same line as aps.rec.methods.criteria.pilot.met."),
    pub("aps.rec.methods.criteria.after.met", "3", "criteria", "Number of the criteria added after the design that were met (of 5)";
        record = "refs/aps_record.md", says = "after the pilot, 3 of 5 added after the design.", kind = :result, backing = :output,
        file = "aps_summary.txt", anchor = r"^Criteria added after the design: (\d+) of \d+ met", script = "scripts/aps_summary.jl",
        note = "Exact match. Of the five verdict lines labelled '[added after the design]', met: 129, 136, 163; not met: 126, 132. The slab and blood-borne tests, also added after the design, are not in this count."),
    pub("aps.rec.methods.criteria.after.total", "5", "criteria", "Number of criteria added after the design (3 of them met)";
        record = "refs/aps_record.md", says = "after the pilot, 3 of 5 added after the design.", kind = :setting, backing = :output,
        file = "aps_summary.txt", anchor = r"^Criteria added after the design: \d+ of (\d+) met", script = "scripts/aps_summary.jl",
        note = "Exact match. Same line as aps.rec.methods.criteria.after.met."),
    pub("aps.rec.table.excess.pressure.higher", "596", "draws (of 600)", "Number of the 600 width draws in which the network at fixed pressure (clots together) lost more scored segments than the per-vessel count, TF 100 um";
        record = "refs/aps_record.md", says = "10.4 points [9.8, 11.0], higher in 551 of 600; 32.2 [30.6, 33.8], higher in 596", kind = :result,
        backing = :output, file = "aps_cascade.txt", anchor = r"^\s*TF 100\s+um: [-\d.]+ \[[-\d.]+, [-\d.]+\]; (\d+) / \d+ / \d+$",
        script = "scripts/aps_cascade.jl",
        note = "Exact match (596 higher / 0 lower / 4 equal). The only 'TF 100 um' row of part 3 that ends after the three counts (the rows of the other three pairs carry a p value). The summary prints it too (expected/aps_summary.txt:9, 'higher in 596'), but the same row text recurs on line 15 for TF 150 um, so no pattern selects line 9 alone."),
    pub("aps.rec.table.extra.noflow", "7.4", "points (% of scored segments)", "Part of the fixed-flow (one by one) excess over the per-vessel count at TF 100 um (10.4 points) that is segments left without flow: mean over 600 draws";
        record = "refs/aps_record.md", says = "What the extra losses are (fixed flow, TF 100 um) | 7.4 points left without flow, 3.0 extra clots",
        kind = :result, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*fixed flow, one by one, TF 100 um: of the excess over each vessel alone \([\d.]+ points\), ([\d.]+) are segments left without flow",
        script = "scripts/aps_summary.jl",
        note = "Exact match. Computed by aps_summary.jl from the column no_flow_pct of results/aps_cascade.csv; expected/aps_cascade.txt does not print it (its line 191 gives lost 22.6 and clotted 15.2). Also expected/aps_summary.txt:19."),
    pub("aps.rec.table.extra.clots", "3.0", "points (% of scored segments)", "Part of the fixed-flow (one by one) excess over the per-vessel count at TF 100 um that is clots beyond the per-vessel count (clotted while blood flowed minus counted alone): mean over 600 draws";
        record = "refs/aps_record.md", says = "What the extra losses are (fixed flow, TF 100 um) | 7.4 points left without flow, 3.0 extra clots",
        kind = :result, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*fixed flow, one by one, TF 100 um: of the excess over each vessel alone \([\d.]+ points\), [\d.]+ are segments left without flow and ([\d.]+) are clots beyond the January count",
        script = "scripts/aps_summary.jl",
        note = "Exact match. 7.4 + 3.0 = 10.4, the paired excess. Also expected/aps_summary.txt:19 ('clotted minus alone 3.0 [2.7, 3.3]'). The words 'and ... are clots beyond the January count' are printed only while the difference is not negative (scripts/aps_summary.jl:144-145)."),
    pub("aps.rec.table.glioblastoma.flow.ratio", "1.61", "times the per-vessel count", "Ratio of segments lost in the network (fixed flow, clots one by one) to those counted per vessel, at the TF length (74.8 um) where the network's clotted share equals glioblastoma's 10.7%";
        record = "refs/aps_record.md", says = "loss 1.61x [1.56, 1.66] (fixed flow, TF 74.8 um) and 1.86x [1.81, 1.92] (fixed pressure, TF 61.6 um)",
        kind = :result, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*network, fixed flow, clots one by one\s+TF [\d.]+ um: lost .*; ratio ([\d.]+) \[", script = "scripts/aps_summary.jl",
        note = "Exact match. The abstract rounds it to 1.6 ('1.6-1.9 times'). Section F of the summary; CI from 2,000 resamples (line 182); computed from results/aps_cascade.csv and results/aps_cascade_fine.csv (scripts/aps_cascade.jl, parts 2 and 8)."),
    pub("aps.rec.table.glioblastoma.flow.ratio.ci.low", "1.56", "times the per-vessel count", "Lower end of the 95% bootstrap CI of the loss ratio 1.61 (fixed flow, clots one by one, TF 74.8 um)";
        record = "refs/aps_record.md", says = "loss 1.61x [1.56, 1.66] (fixed flow, TF 74.8 um) and 1.86x [1.81, 1.92] (fixed pressure, TF 61.6 um)",
        kind = :result, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*network, fixed flow, clots one by one\s+TF [\d.]+ um: lost .*; ratio [\d.]+ \[([\d.]+), [\d.]+\]",
        script = "scripts/aps_summary.jl", note = "Exact match. Same line as aps.rec.table.glioblastoma.flow.ratio."),
    pub("aps.rec.table.glioblastoma.flow.ratio.ci.high", "1.66", "times the per-vessel count", "Upper end of the 95% bootstrap CI of the loss ratio 1.61 (fixed flow, clots one by one, TF 74.8 um)";
        record = "refs/aps_record.md", says = "loss 1.61x [1.56, 1.66] (fixed flow, TF 74.8 um) and 1.86x [1.81, 1.92] (fixed pressure, TF 61.6 um)",
        kind = :result, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*network, fixed flow, clots one by one\s+TF [\d.]+ um: lost .*; ratio [\d.]+ \[[\d.]+, ([\d.]+)\]",
        script = "scripts/aps_summary.jl", note = "Exact match. Same line as aps.rec.table.glioblastoma.flow.ratio."),
    pub("aps.rec.table.glioblastoma.flow.tf", "74.8", "um", "TF length at which the mean share of segments clotted while blood flowed equals 10.7% in the network at fixed flow, clots one by one (calibration to glioblastoma histology; 600 draws)";
        record = "refs/aps_record.md", says = "loss 1.61x [1.56, 1.66] (fixed flow, TF 74.8 um) and 1.86x [1.81, 1.92] (fixed pressure, TF 61.6 um)",
        kind = :result, backing = :output, file = "aps_summary.txt", anchor = r"^\s*network, fixed flow, clots one by one\s+TF ([\d.]+) um: lost ",
        script = "scripts/aps_summary.jl",
        note = "Exact match. Also line 179 ('74.8 um [73.0, 76.9]'). Same line as aps.rec.table.glioblastoma.flow.ratio."),
    pub("aps.rec.table.glioblastoma.pressure.ratio", "1.86", "times the per-vessel count", "Ratio of segments lost in the network (fixed pressure, clots together) to those counted per vessel, at the TF length (61.6 um) where the network's clotted share equals glioblastoma's 10.7%";
        record = "refs/aps_record.md", says = "loss 1.61x [1.56, 1.66] (fixed flow, TF 74.8 um) and 1.86x [1.81, 1.92] (fixed pressure, TF 61.6 um)",
        kind = :result, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*network, fixed pressure, clots together\s+TF [\d.]+ um: lost .*; ratio ([\d.]+) \[", script = "scripts/aps_summary.jl",
        note = "Exact match. The abstract rounds it to 1.9 ('1.6-1.9 times'). Background as for aps.rec.table.glioblastoma.flow.ratio."),
    pub("aps.rec.table.glioblastoma.pressure.ratio.ci.low", "1.81", "times the per-vessel count", "Lower end of the 95% bootstrap CI of the loss ratio 1.86 (fixed pressure, clots together, TF 61.6 um)";
        record = "refs/aps_record.md", says = "loss 1.61x [1.56, 1.66] (fixed flow, TF 74.8 um) and 1.86x [1.81, 1.92] (fixed pressure, TF 61.6 um)",
        kind = :result, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*network, fixed pressure, clots together\s+TF [\d.]+ um: lost .*; ratio [\d.]+ \[([\d.]+), [\d.]+\]",
        script = "scripts/aps_summary.jl", note = "Exact match. Same line as aps.rec.table.glioblastoma.pressure.ratio."),
    pub("aps.rec.table.glioblastoma.pressure.ratio.ci.high", "1.92", "times the per-vessel count", "Upper end of the 95% bootstrap CI of the loss ratio 1.86 (fixed pressure, clots together, TF 61.6 um)";
        record = "refs/aps_record.md", says = "loss 1.61x [1.56, 1.66] (fixed flow, TF 74.8 um) and 1.86x [1.81, 1.92] (fixed pressure, TF 61.6 um)",
        kind = :result, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*network, fixed pressure, clots together\s+TF [\d.]+ um: lost .*; ratio [\d.]+ \[[\d.]+, ([\d.]+)\]",
        script = "scripts/aps_summary.jl", note = "Exact match. Same line as aps.rec.table.glioblastoma.pressure.ratio."),
    pub("aps.rec.table.glioblastoma.pressure.tf", "61.6", "um", "TF length at which the mean share of segments clotted while blood flowed equals 10.7% in the network at fixed pressure, clots together (calibration to glioblastoma histology; 600 draws)";
        record = "refs/aps_record.md", says = "loss 1.61x [1.56, 1.66] (fixed flow, TF 74.8 um) and 1.86x [1.81, 1.92] (fixed pressure, TF 61.6 um)",
        kind = :result, backing = :output, file = "aps_summary.txt", anchor = r"^\s*network, fixed pressure, clots together\s+TF ([\d.]+) um: lost ",
        script = "scripts/aps_summary.jl",
        note = "Exact match. Also line 181 ('61.6 um [60.5, 62.7]'). Same line as aps.rec.table.glioblastoma.pressure.ratio."),
    pub("aps.rec.table.halfthreshold.flow.ci.low", "1.2", "points", "Lower end of the 95% bootstrap CI of the paired excess 1.4 points (fixed flow, clots one by one, minus per-vessel count) at TF 100 um when closure needs shear below half the threshold";
        record = "refs/aps_record.md", says = "Closure only below half the threshold | excess 1.4 [1.2, 1.6] and 2.4 [2.2, 2.7] points at TF 100 um",
        kind = :result, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*TF 100 um, network, fixed flow, clots one by one\s+[\d.]+ \+/- [\d.]+ vs alone [\d.]+ \+/- [\d.]+; difference [-\d.]+ \[([-\d.]+), [-\d.]+\]",
        script = "scripts/aps_summary.jl",
        note = "Exact match. Lower bracket (aps_cascade.jl part 7), the same 600 draws. The summary recomputes the interval with its own seed and 10,000 resamples (scripts/aps_summary.jl:160); part 7 uses 100,000 (scripts/aps_cascade.jl:334) and prints the same interval at TF 100 um (expected/aps_cascade.txt:179). At TF 150 um, not quoted, the two files differ in one end (see discrepancies)."),
    pub("aps.rec.table.halfthreshold.flow.ci.high", "1.6", "points", "Upper end of the 95% bootstrap CI of the paired excess 1.4 points (fixed flow, clots one by one, minus per-vessel count) at TF 100 um when closure needs shear below half the threshold";
        record = "refs/aps_record.md", says = "Closure only below half the threshold | excess 1.4 [1.2, 1.6] and 2.4 [2.2, 2.7] points at TF 100 um",
        kind = :result, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*TF 100 um, network, fixed flow, clots one by one\s+[\d.]+ \+/- [\d.]+ vs alone [\d.]+ \+/- [\d.]+; difference [-\d.]+ \[[-\d.]+, ([-\d.]+)\]",
        script = "scripts/aps_summary.jl",
        note = "Exact match. Not the abstract's 1.6 (low end of '1.6-1.9 times'). Same line as aps.rec.table.halfthreshold.flow.ci.low."),
    pub("aps.rec.table.halfthreshold.pressure.ci.low", "2.2", "points", "Lower end of the 95% bootstrap CI of the paired excess 2.4 points (fixed pressure, clots together, minus per-vessel count) at TF 100 um when closure needs shear below half the threshold";
        record = "refs/aps_record.md", says = "Closure only below half the threshold | excess 1.4 [1.2, 1.6] and 2.4 [2.2, 2.7] points at TF 100 um",
        kind = :result, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*TF 100 um, network, fixed pressure, clots together\s+[\d.]+ \+/- [\d.]+ vs alone [\d.]+ \+/- [\d.]+; difference [-\d.]+ \[([-\d.]+), [-\d.]+\]",
        script = "scripts/aps_summary.jl",
        note = "Exact match. Also expected/aps_cascade.txt:178 ('2.4 [2.2, 2.7]'). Background as for aps.rec.table.halfthreshold.flow.ci.low."),
    pub("aps.rec.table.halfthreshold.pressure.ci.high", "2.7", "points", "Upper end of the 95% bootstrap CI of the paired excess 2.4 points (fixed pressure, clots together, minus per-vessel count) at TF 100 um when closure needs shear below half the threshold";
        record = "refs/aps_record.md", says = "Closure only below half the threshold | excess 1.4 [1.2, 1.6] and 2.4 [2.2, 2.7] points at TF 100 um",
        kind = :result, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*TF 100 um, network, fixed pressure, clots together\s+[\d.]+ \+/- [\d.]+ vs alone [\d.]+ \+/- [\d.]+; difference [-\d.]+ \[[-\d.]+, ([-\d.]+)\]",
        script = "scripts/aps_summary.jl", note = "Exact match. Same line as aps.rec.table.halfthreshold.pressure.ci.low."),
    pub("aps.rec.table.3dvs2d.holm.p", "0.13", "", "Smallest Holm-adjusted two-sided sign-flip p value among the 21 paired comparisons of the 3-D against the 2-D lattice with 3 vessels per junction (every TF length and way of counting; 200 draws)";
        record = "refs/aps_record.md", says = "-1.2 points [-3.0, 0.6]; smallest Holm-adjusted p = 0.13 over 21 comparisons", kind = :result,
        backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*at every TF length and drive \(\d+ paired comparisons, Holm-adjusted\): the smallest adjusted p = ([\d.]+) ",
        script = "scripts/aps_summary.jl",
        note = "Exact match (2 significant digits, ptext, scripts/aps_summary.jl:32; below 1e-4 it would print '< 0.0001' and the pattern would not match). It belongs to TF 350 um, each vessel alone. Only the summary prints it; the '0.13' on expected/aps_net3d.txt:11 is a standard error."),
    pub("aps.rec.table.3dvs2d.holm.comparisons", "21", "paired comparisons", "Number of paired 3-D minus 2-D comparisons in the Holm family (7 TF lengths x 3 ways of counting: per vessel, fixed pressure together, fixed flow one by one)";
        record = "refs/aps_record.md", says = "-1.2 points [-3.0, 0.6]; smallest Holm-adjusted p = 0.13 over 21 comparisons", kind = :setting,
        backing = :output, file = "aps_summary.txt", anchor = r"^\s*at every TF length and drive \((\d+) paired comparisons, Holm-adjusted\)",
        script = "scripts/aps_summary.jl",
        note = "Exact match. length(fam), scripts/aps_summary.jl:198 and :202: 7 TF lengths (75 to 350 um) x 3 ways of counting."),
    pub("aps.rec.table.degree3.excess.low", "32.0", "points", "Smallest fixed-pressure excess over the per-vessel count among the three networks with 3 vessels per junction (the 2-D honeycomb of step 7, sides open), TF 100 um, 200 draws";
        record = "refs/aps_record.md", says = "32.0-34.6 points at degree 3 against 4.5 [4.2, 4.9] and 13.7 [13.0, 14.3] at degree 4", kind = :result,
        backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*2-D honeycomb of step 7 \(sides open\)\s+alone [\d.]+ \+/- [\d.]+, network .*; difference ([-\d.]+) \[",
        script = "scripts/aps_summary.jl",
        note = "Exact match. Low end of the range 32.0-34.6 over three rows: 32.0 (line 40), 34.6 (line 41), 33.3 for the 3-D lattice (line 42; the abstract's 33). Part B: TF 100 um, fixed pressure, 200 draws, paired. Also expected/aps_net3d.txt:63-67 (the '100 um:' item of each row)."),
    pub("aps.rec.table.degree3.excess.high", "34.6", "points", "Largest fixed-pressure excess over the per-vessel count among the three networks with 3 vessels per junction (the 2-D honeycomb periodic across), TF 100 um, 200 draws";
        record = "refs/aps_record.md", says = "32.0-34.6 points at degree 3 against 4.5 [4.2, 4.9] and 13.7 [13.0, 14.3] at degree 4", kind = :result,
        backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*2-D, degree 3: honeycomb periodic across\s+alone [\d.]+ \+/- [\d.]+, network .*; difference ([-\d.]+) \[",
        script = "scripts/aps_summary.jl", note = "Exact match. High end of the range 32.0-34.6; see aps.rec.table.degree3.excess.low."),
    pub("aps.rec.table.degree4.excess.ci.low", "4.2", "points", "Lower end of the 95% bootstrap CI of the fixed-pressure excess 4.5 points in the 3-D diamond lattice (4 vessels per junction, width CV 0.3), TF 100 um, 200 draws";
        record = "refs/aps_record.md", says = "32.0-34.6 points at degree 3 against 4.5 [4.2, 4.9] and 13.7 [13.0, 14.3] at degree 4", kind = :result,
        backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*3-D, degree 4: diamond\s+alone [\d.]+ \+/- [\d.]+, network .*; difference [-\d.]+ \[([-\d.]+), [-\d.]+\]",
        script = "scripts/aps_summary.jl", note = "Exact match. Also expected/aps_net3d.txt:66 ('100 um: 4.5 [4.2, 4.9]')."),
    pub("aps.rec.table.degree4.excess.ci.high", "4.9", "points", "Upper end of the 95% bootstrap CI of the fixed-pressure excess 4.5 points in the 3-D diamond lattice (4 vessels per junction, width CV 0.3), TF 100 um, 200 draws";
        record = "refs/aps_record.md", says = "32.0-34.6 points at degree 3 against 4.5 [4.2, 4.9] and 13.7 [13.0, 14.3] at degree 4", kind = :result,
        backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*3-D, degree 4: diamond\s+alone [\d.]+ \+/- [\d.]+, network .*; difference [-\d.]+ \[[-\d.]+, ([-\d.]+)\]",
        script = "scripts/aps_summary.jl", note = "Exact match. Same line as aps.rec.table.degree4.excess.ci.low."),
    pub("aps.rec.table.degree4.matched.excess", "13.7", "points", "Fixed-pressure excess over the per-vessel count in the 3-D diamond lattice with the shear spread matched to the degree-3 lattice (4 vessels per junction, width CV 0.38), TF 100 um, 200 draws";
        record = "refs/aps_record.md", says = "32.0-34.6 points at degree 3 against 4.5 [4.2, 4.9] and 13.7 [13.0, 14.3] at degree 4", kind = :result,
        backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*3-D, degree 4: diamond, matched shear spread\s+alone [\d.]+ \+/- [\d.]+, network .*; difference ([-\d.]+) \[",
        script = "scripts/aps_summary.jl",
        note = "Exact match. The abstract rounds it to 14. 'alone 13.7' on the same line is another quantity with the same value; the pattern takes the number after 'difference'. Also expected/aps_net3d.txt:67."),
    pub("aps.rec.table.degree4.matched.excess.ci.low", "13.0", "points", "Lower end of the 95% bootstrap CI of the fixed-pressure excess 13.7 points in the diamond lattice with matched shear spread, TF 100 um, 200 draws";
        record = "refs/aps_record.md", says = "32.0-34.6 points at degree 3 against 4.5 [4.2, 4.9] and 13.7 [13.0, 14.3] at degree 4", kind = :result,
        backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*3-D, degree 4: diamond, matched shear spread\s+alone [\d.]+ \+/- [\d.]+, network .*; difference [-\d.]+ \[([-\d.]+), [-\d.]+\]",
        script = "scripts/aps_summary.jl", note = "Exact match. Same line as aps.rec.table.degree4.matched.excess."),
    pub("aps.rec.table.degree4.matched.excess.ci.high", "14.3", "points", "Upper end of the 95% bootstrap CI of the fixed-pressure excess 13.7 points in the diamond lattice with matched shear spread, TF 100 um, 200 draws";
        record = "refs/aps_record.md", says = "32.0-34.6 points at degree 3 against 4.5 [4.2, 4.9] and 13.7 [13.0, 14.3] at degree 4", kind = :result,
        backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*3-D, degree 4: diamond, matched shear spread\s+alone [\d.]+ \+/- [\d.]+, network .*; difference [-\d.]+ \[[-\d.]+, ([-\d.]+)\]",
        script = "scripts/aps_summary.jl", note = "Exact match. Same line as aps.rec.table.degree4.matched.excess."),
    pub("aps.rec.table.scale.fixedflow.lost.low", "30.1", "% of scored segments", "Smallest share of segments lost at fixed flow (clots together) among the 15 3-D networks of the scale study";
        record = "refs/aps_record.md", says = "fixed flow, clots together | lost 30.1-32.1% against 10.9-12.4% per vessel", kind = :result,
        backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*fixed flow, clots together, every network of every size \(\d+ networks\): lost ([\d.]+)-[\d.]+% against",
        script = "scripts/aps_summary.jl",
        note = "Exact match. The abstract rounds the range to 30-32. Minimum and maximum over the 15 networks of part C (TF 100 um); the single rows are in expected/aps_scale.txt lines 7-21, whose fixed-flow column runs from 30.1 to 32.1 and January column from 10.9 to 12.4."),
    pub("aps.rec.table.scale.fixedflow.lost.high", "32.1", "% of scored segments", "Largest share of segments lost at fixed flow (clots together) among the 15 3-D networks of the scale study";
        record = "refs/aps_record.md", says = "fixed flow, clots together | lost 30.1-32.1% against 10.9-12.4% per vessel", kind = :result,
        backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*fixed flow, clots together, every network of every size \(\d+ networks\): lost [\d.]+-([\d.]+)% against",
        script = "scripts/aps_summary.jl", note = "Exact match. Same line as aps.rec.table.scale.fixedflow.lost.low."),
    pub("aps.rec.table.scale.pervessel.low", "10.9", "% of scored segments", "Smallest per-vessel count (segments below threshold before any clot) among the 15 3-D networks of the scale study";
        record = "refs/aps_record.md", says = "fixed flow, clots together | lost 30.1-32.1% against 10.9-12.4% per vessel", kind = :result,
        backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*fixed flow, clots together, every network of every size \(\d+ networks\): lost [\d.]+-[\d.]+% against ([\d.]+)-[\d.]+% each vessel alone",
        script = "scripts/aps_summary.jl",
        note = "Exact match. The abstract rounds the range to 11-12. Not the abstract's other 10.9 (% of tissue anoxic). Same line as aps.rec.table.scale.fixedflow.lost.low."),
    pub("aps.rec.table.scale.pervessel.high", "12.4", "% of scored segments", "Largest per-vessel count (segments below threshold before any clot) among the 15 3-D networks of the scale study";
        record = "refs/aps_record.md", says = "fixed flow, clots together | lost 30.1-32.1% against 10.9-12.4% per vessel", kind = :result,
        backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*fixed flow, clots together, every network of every size \(\d+ networks\): lost [\d.]+-[\d.]+% against [\d.]+-([\d.]+)% each vessel alone",
        script = "scripts/aps_summary.jl", note = "Exact match. Same line as aps.rec.table.scale.fixedflow.lost.low."),
    pub("aps.rec.table.scale.smallest.segments", "1,332", "segments", "Number of segments of the smallest 3-D network of the scale study (12^3 lattice, 3 vessels per junction), at which the fixed-pressure loss is 45.9%";
        record = "refs/aps_record.md", says = "Fixed-pressure loss grows with size | 45.9% at 1,332 segments to 99.4% at 1,001,275", kind = :setting,
        backing = :output, file = "aps_summary.txt", anchor = r"^\s*12\^3:\s+(\d+) segments, a cube about", script = "scripts/aps_summary.jl",
        note = "Printed without the thousands comma (1332). A property of the lattice (12^3); also expected/aps_scale.txt lines 7-9."),
    pub("aps.rec.table.scale.smallest.pressure.lost", "45.9", "% of scored segments", "Mean share of segments lost at fixed pressure (clots together) in the smallest 3-D network of the scale study (12^3, 1,332 segments; mean of 3 draws), TF 100 um";
        record = "refs/aps_record.md", says = "Fixed-pressure loss grows with size | 45.9% at 1,332 segments to 99.4% at 1,001,275", kind = :result,
        backing = :output, file = "aps_summary.txt", anchor = r"^\s*lost % \(clots together at both drives\): fixed pressure ([\d.]+), fixed flow ",
        context = "12^3:", script = "scripts/aps_summary.jl",
        note = "ANCHOR NOT UNIQUE: take the first match after the context line. After line 58 ('12^3:') the pattern matches the 'lost %' line of every size (59, 62, 65, 68, 71, 74, 77); the rows differ only in their numbers. Exact match on line 59. No other file prints this mean; expected/aps_scale.txt has its three draws (38.9, 41.7, 57.1 on lines 7-9)."),
    pub("aps.rec.table.anoxic.pressure.tf100.sd", "27.6", "% of scored tissue", "Standard deviation between the 64 width draws of the anoxic share of tissue (full model, walls at 60 mmHg) after the cascade at fixed pressure, clots together, TF 100 um (mean 21.6)";
        record = "refs/aps_record.md",
        says = "21.6 +/- 27.6% (TF 100 um, fixed pressure) and 10.9 +/- 11.4% (TF 150 um, fixed flow) against 0.0% per vessel", kind = :result,
        backing = :output, file = "aps_flowo2.txt",
        anchor = r"^\s*after the cascade at fixed pressure \(TF 100 um, clots together\): segments lost [\d.]+%; anoxic tissue with blood-borne oxygen .*, with fixed walls [\d.]+ \+/- ([\d.]+)%",
        script = "scripts/aps_flowo2.jl",
        note = "Exact match. Pinned in the output of aps_flowo2.jl, which reads part D's fixed-wall shares from results/aps_necrosis.csv (its check on line 59). The summary prints it too (expected/aps_summary.txt:118, '21.6 +/- 27.6%'), but the same row text recurs on line 151 for the measured oxygen values, so no pattern selects line 118 alone. expected/aps_necrosis.txt prints the mean only (line 31)."),
    pub("aps.rec.table.anoxic.flow.tf150.sd", "11.4", "% of scored tissue", "Standard deviation between the 64 width draws of the anoxic share of tissue (full model, walls at 60 mmHg) after the cascade at fixed flow, clots one by one, TF 150 um (mean 10.9)";
        record = "refs/aps_record.md",
        says = "21.6 +/- 27.6% (TF 100 um, fixed pressure) and 10.9 +/- 11.4% (TF 150 um, fixed flow) against 0.0% per vessel", kind = :result,
        backing = :output, file = "aps_flowo2.txt",
        anchor = r"^\s*after the cascade at fixed flow \(TF 150 um, clots one by one\): segments lost [\d.]+%; anoxic tissue with blood-borne oxygen .*, with fixed walls [\d.]+ \+/- ([\d.]+)%",
        script = "scripts/aps_flowo2.jl",
        note = "Exact match. As aps.rec.table.anoxic.pressure.tf100.sd: also expected/aps_summary.txt:120 ('10.9 +/- 11.4%'), whose row text recurs on line 153. expected/aps_necrosis.txt prints the mean only (line 35)."),
    pub("aps.rec.table.anoxic.pervessel.tf100", "0.0", "% of scored tissue", "Mean anoxic share of tissue (full model, walls at 60 mmHg, 64 draws) when only the segments counted per vessel at TF 100 um are closed (the January count)";
        record = "refs/aps_record.md",
        says = "21.6 +/- 27.6% (TF 100 um, fixed pressure) and 10.9 +/- 11.4% (TF 150 um, fixed flow) against 0.0% per vessel", kind = :result,
        backing = :output, file = "aps_necrosis.txt",
        anchor = r"^\s*TF 100 um, January count: segments lost [\d.]+%; anoxic tissue: full model ([\d.]+)%", script = "scripts/aps_necrosis.jl",
        note = "Exact match. The record's single '0.0% per vessel' stands for two per-vessel counts (TF 100 and 150 um): one entry each. A mean at one decimal, not an exact zero (expected/aps_summary.txt:116: 0.0% in 254 of 256 cases). The abstract prints 0%."),
    pub("aps.rec.table.anoxic.pervessel.tf150", "0.0", "% of scored tissue", "Mean anoxic share of tissue (full model, walls at 60 mmHg, 64 draws) when only the segments counted per vessel at TF 150 um are closed (the January count)";
        record = "refs/aps_record.md",
        says = "21.6 +/- 27.6% (TF 100 um, fixed pressure) and 10.9 +/- 11.4% (TF 150 um, fixed flow) against 0.0% per vessel", kind = :result,
        backing = :output, file = "aps_necrosis.txt",
        anchor = r"^\s*TF 150 um, January count: segments lost [\d.]+%; anoxic tissue: full model ([\d.]+)%", script = "scripts/aps_necrosis.jl",
        note = "Exact match. See aps.rec.table.anoxic.pervessel.tf100."),
    pub("aps.rec.table.perfusion.own.mean", "3.14", "mL/100 mL/min", "Mean perfusion of the 64 open networks (total blood flow / tissue of the slab, the slice's tissue times 150 um), every segment open";
        record = "refs/aps_record.md", says = "Blood-borne oxygen at the networks' own perfusion (3.14 +/- 0.33 mL/100 mL/min)", kind = :result,
        backing = :output, file = "aps_flowo2_budget.txt",
        anchor = r"^\s*every segment open: total blood flow [\d.]+ nL/min; perfusion ([\d.]+) \+/- [\d.]+ mL/100 mL/min",
        script = "scripts/aps_flowo2_budget.jl",
        note = "Exact match. The abstract rounds it to 3.1. Line 12 prints the same 3.14 +/- 0.33 for the cascade at fixed flow. Not in expected/aps_summary.txt."),
    pub("aps.rec.table.perfusion.own.sd", "0.33", "mL/100 mL/min", "Standard deviation between the 64 draws of the perfusion of the open networks (mean 3.14)";
        record = "refs/aps_record.md", says = "Blood-borne oxygen at the networks' own perfusion (3.14 +/- 0.33 mL/100 mL/min)", kind = :result,
        backing = :output, file = "aps_flowo2_budget.txt",
        anchor = r"^\s*every segment open: total blood flow [\d.]+ nL/min; perfusion [\d.]+ \+/- ([\d.]+) mL/100 mL/min",
        script = "scripts/aps_flowo2_budget.jl", note = "Exact match. Same line as aps.rec.table.perfusion.own.mean."),
    pub("aps.rec.table.bloodborne.pressure.ci.low", "11.3", "points", "Lower end of the 95% bootstrap CI of the 13.1 points that blood-borne oxygen adds to the anoxic share over fixed walls, after the cascade at fixed pressure (TF 100 um, clots together), at the networks' own perfusion, 64 draws";
        record = "refs/aps_record.md", says = "+13.1 points [11.3, 14.7] and +11.1 [10.1, 12.0] over fixed walls", kind = :result, backing = :output,
        file = "aps_flowo2.txt", anchor = r"^\s*blood-borne minus fixed walls \(same perfused segments\): [-\d.]+ points \[([-\d.]+), [-\d.]+\]",
        context = "after the cascade at fixed pressure (TF 100 um, clots together): segments lost", script = "scripts/aps_flowo2.jl",
        note = "ANCHOR NOT UNIQUE: take the first match after the context line. After line 14 the pattern matches lines 15 (wanted) and 18 (fixed flow); the rows differ only in their numbers. Exact match on line 15. Seed 1000 + TF length (scripts/aps_flowo2.jl:265). expected/aps_flowo2_budget.txt:30 recomputes the interval with another seed and also prints 11.3. Not in expected/aps_summary.txt."),
    pub("aps.rec.table.bloodborne.pressure.ci.high", "14.7", "points", "Upper end of the 95% bootstrap CI of the 13.1 points that blood-borne oxygen adds to the anoxic share over fixed walls, after the cascade at fixed pressure (TF 100 um, clots together), at the networks' own perfusion, 64 draws";
        record = "refs/aps_record.md", says = "+13.1 points [11.3, 14.7] and +11.1 [10.1, 12.0] over fixed walls", kind = :result, backing = :output,
        file = "aps_flowo2.txt", anchor = r"^\s*blood-borne minus fixed walls \(same perfused segments\): [-\d.]+ points \[[-\d.]+, ([-\d.]+)\]",
        context = "after the cascade at fixed pressure (TF 100 um, clots together): segments lost", script = "scripts/aps_flowo2.jl",
        note = "ANCHOR NOT UNIQUE: take the first match after the context line. As aps.rec.table.bloodborne.pressure.ci.low (lines 15 and 18 match). Exact match on line 15. TWO FILES DISAGREE: expected/aps_flowo2_budget.txt:30 prints [11.3, 14.8] (seed 4000 + TF length, scripts/aps_flowo2_budget.jl:274). See discrepancies."),
    pub("aps.rec.table.bloodborne.flow.ci.low", "10.1", "points", "Lower end of the 95% bootstrap CI of the 11.1 points that blood-borne oxygen adds to the anoxic share over fixed walls, after the cascade at fixed flow (TF 150 um, clots one by one), at the networks' own perfusion, 64 draws";
        record = "refs/aps_record.md", says = "+13.1 points [11.3, 14.7] and +11.1 [10.1, 12.0] over fixed walls", kind = :result, backing = :output,
        file = "aps_flowo2.txt", anchor = r"^\s*blood-borne minus fixed walls \(same perfused segments\): [-\d.]+ points \[([-\d.]+), [-\d.]+\]",
        context = "after the cascade at fixed flow (TF 150 um, clots one by one): segments lost", script = "scripts/aps_flowo2.jl",
        note = "Exact match; after the context line (17) the pattern matches line 18 only. expected/aps_flowo2_budget.txt:31 recomputes the interval with another seed and also prints 10.1. Not in expected/aps_summary.txt."),
    pub("aps.rec.table.bloodborne.flow.ci.high", "12.0", "points", "Upper end of the 95% bootstrap CI of the 11.1 points that blood-borne oxygen adds to the anoxic share over fixed walls, after the cascade at fixed flow (TF 150 um, clots one by one), at the networks' own perfusion, 64 draws";
        record = "refs/aps_record.md", says = "+13.1 points [11.3, 14.7] and +11.1 [10.1, 12.0] over fixed walls", kind = :result, backing = :output,
        file = "aps_flowo2.txt", anchor = r"^\s*blood-borne minus fixed walls \(same perfused segments\): [-\d.]+ points \[[-\d.]+, ([-\d.]+)\]",
        context = "after the cascade at fixed flow (TF 150 um, clots one by one): segments lost", script = "scripts/aps_flowo2.jl",
        note = "Exact match; after the context line (17) the pattern matches line 18 only. TWO FILES DISAGREE: expected/aps_flowo2_budget.txt:31 prints [10.1, 12.1] (seed 4000 + TF length, scripts/aps_flowo2_budget.jl:274). See discrepancies."),
    pub("aps.rec.table.perfusion.glioma", "36.3", "mL/100 mL/min", "Blood flow measured by PET in the viable part of untreated malignant gliomas (Sasajima 1989), to which each draw's flows are raised in part 5 of the budget script";
        record = "refs/aps_record.md", says = "The same at glioma perfusion (36.3 mL/100 mL/min, clots kept) | +2.1 points [1.7, 2.4] and +1.7",
        kind = :external, backing = :output, file = "aps_flowo2_budget.txt",
        anchor = r"^Part 5\. The perfusion: each draw's flows raised until its open network is perfused at ([\d.]+) mL/100 mL/min",
        script = "scripts/aps_flowo2_budget.jl",
        note = "Exact match. A literature value used as an input: const PET = 36.3, scripts/aps_flowo2_budget.jl:253; also line 13 ('36.3 +/- 13.0 mL/100 mL/min, Sasajima 1989, PMID 2594150'). The abstract rounds it to 36. Not in expected/aps_summary.txt."),
    pub("aps.rec.table.bloodborne.glioma.pressure.ci.low", "1.7", "points", "Lower end of the 95% bootstrap CI of the 2.1 points that blood-borne oxygen adds over fixed walls at glioma perfusion (36.3 mL/100 mL/min, clots kept), after the cascade at fixed pressure (TF 100 um), 64 draws";
        record = "refs/aps_record.md", says = "The same at glioma perfusion (36.3 mL/100 mL/min, clots kept) | +2.1 points [1.7, 2.4] and +1.7",
        kind = :result, backing = :output, file = "aps_flowo2_budget.txt",
        anchor = r"^\s*after the cascade at fixed pressure \(TF 100 um\): anoxic with blood-borne oxygen .*; blood-borne minus fixed walls [-\d.]+ points \[([-\d.]+), [-\d.]+\] at glioma's flow",
        script = "scripts/aps_flowo2_budget.jl",
        note = "Exact match. Not the '+1.7' that ends the same cell of the record (the fixed-flow difference, an abstract number; expected/aps_flowo2_budget.txt:31). Not in expected/aps_summary.txt."),
    pub("aps.rec.table.bloodborne.glioma.pressure.ci.high", "2.4", "points", "Upper end of the 95% bootstrap CI of the 2.1 points that blood-borne oxygen adds over fixed walls at glioma perfusion (36.3 mL/100 mL/min, clots kept), after the cascade at fixed pressure (TF 100 um), 64 draws";
        record = "refs/aps_record.md", says = "The same at glioma perfusion (36.3 mL/100 mL/min, clots kept) | +2.1 points [1.7, 2.4] and +1.7",
        kind = :result, backing = :output, file = "aps_flowo2_budget.txt",
        anchor = r"^\s*after the cascade at fixed pressure \(TF 100 um\): anoxic with blood-borne oxygen .*; blood-borne minus fixed walls [-\d.]+ points \[[-\d.]+, ([-\d.]+)\] at glioma's flow",
        script = "scripts/aps_flowo2_budget.jl",
        note = "Exact match. Not the abstract's 2.4 (the half-threshold excess). Same line as aps.rec.table.bloodborne.glioma.pressure.ci.low."),
    pub("aps.rec.table.grid20.bias", "0.53", "points", "Bland-Altman bias (mean difference in anoxic share, 20-um grid minus full model) on the 256 network cases after the cascade, default oxygen values";
        record = "refs/aps_record.md", says = "bias 0.53 points, limits -0.32 to 1.37, 100% of 256 cases within 5 points, mean Dice 0.976",
        kind = :result, backing = :output, file = "aps_necrosis.txt", anchor = r"^\s*coarse grid minus full model:\s+bias ([-\d.]+) points",
        context = "Part 4. The networks of part A after the cascade", script = "scripts/aps_necrosis.jl",
        note = "Exact match. 256 cases = 64 draws x 4 conditions, default oxygen values. After the context line (26) the pattern matches line 42 only (line 15 is the same row for the vessel arrays). The summary prints the same row (expected/aps_summary.txt:101), where the same row label stands on 10 lines (^\\s*20 um grid\\s+bias), so no pattern selects it alone."),
    pub("aps.rec.table.grid20.loa.low", "-0.32", "points", "Lower 95% limit of agreement (bias - 1.96 SD of the single differences) of the 20-um grid against the full model on the 256 network cases, default oxygen values";
        record = "refs/aps_record.md", says = "bias 0.53 points, limits -0.32 to 1.37, 100% of 256 cases within 5 points, mean Dice 0.976",
        kind = :result, backing = :output, file = "aps_necrosis.txt",
        anchor = r"^\s*coarse grid minus full model:\s+bias [-\d.]+ points \[[-\d.]+, [-\d.]+\], limits of agreement ([-\d.]+) to [-\d.]+;",
        context = "Part 4. The networks of part A after the cascade", script = "scripts/aps_necrosis.jl",
        note = "Exact match. Same line as aps.rec.table.grid20.bias."),
    pub("aps.rec.table.grid20.loa.high", "1.37", "points", "Upper 95% limit of agreement (bias + 1.96 SD of the single differences) of the 20-um grid against the full model on the 256 network cases, default oxygen values";
        record = "refs/aps_record.md", says = "bias 0.53 points, limits -0.32 to 1.37, 100% of 256 cases within 5 points, mean Dice 0.976",
        kind = :result, backing = :output, file = "aps_necrosis.txt",
        anchor = r"^\s*coarse grid minus full model:\s+bias [-\d.]+ points \[[-\d.]+, [-\d.]+\], limits of agreement [-\d.]+ to ([-\d.]+);",
        context = "Part 4. The networks of part A after the cascade", script = "scripts/aps_necrosis.jl",
        note = "Exact match. Same line as aps.rec.table.grid20.bias."),
    pub("aps.rec.table.grid20.within5.share", "100", "% of cases", "Share of the 256 network cases in which the 20-um grid's anoxic share is within 5 points of the full model's, default oxygen values";
        record = "refs/aps_record.md", says = "bias 0.53 points, limits -0.32 to 1.37, 100% of 256 cases within 5 points, mean Dice 0.976",
        kind = :result, backing = :output, file = "aps_necrosis.txt",
        anchor = r"^\s*coarse grid minus full model:\s+bias .*; ([\d.]+)% of \d+ cases within \d+ points",
        context = "Part 4. The networks of part A after the cascade", script = "scripts/aps_necrosis.jl",
        note = "Printed as 100.0; the record prints 100. Same line as aps.rec.table.grid20.bias."),
    pub("aps.rec.table.grid20.cases", "256", "cases", "Number of network cases of the design's test set for the fast rules (64 width draws x 4 conditions after the cascade), default oxygen values";
        record = "refs/aps_record.md", says = "bias 0.53 points, limits -0.32 to 1.37, 100% of 256 cases within 5 points, mean Dice 0.976",
        kind = :setting, backing = :output, file = "aps_necrosis.txt",
        anchor = r"^\s*coarse grid minus full model:\s+bias .*; [\d.]+% of (\d+) cases within \d+ points",
        context = "Part 4. The networks of part A after the cascade", script = "scripts/aps_necrosis.jl",
        note = "Exact match. A count fixed by the design (64 draws x 4 conditions). Same line as aps.rec.table.grid20.bias."),
    pub("aps.rec.table.grid20.dice", "0.976", "", "Mean Dice overlap of the 20-um grid's anoxic map with the full model's, over the 148 network cases where the full model has 5% or more anoxic tissue, default oxygen values";
        record = "refs/aps_record.md", says = "bias 0.53 points, limits -0.32 to 1.37, 100% of 256 cases within 5 points, mean Dice 0.976",
        kind = :result, backing = :output, file = "aps_necrosis.txt",
        anchor = r"^\s*mean Dice overlap where the full model has 5% or more \(\d+ cases\): distance rule [\d.]+, coarse grid ([\d.]+)",
        script = "scripts/aps_necrosis.jl",
        note = "Exact match; the pattern matches this line only (line 17, for the arrays, starts 'Dice overlap of the maps'). Also expected/aps_summary.txt:101 ('mean Dice 0.976')."),
    pub("aps.rec.table.grid20.slab.failure.bias", "-2.46", "points", "Bias of the 20-um grid against the 3-D reference in the slab with the rat-tumour oxygen values (26 mmHg, 10.7 mmHg/s), at the top of its calibration's ring of cells (upper calibration bound): its one test outside the tolerances; 32 cases, 16 draws";
        record = "refs/aps_record.md", says = "3-D slab with rat-tumour values at the top of the calibration ring: bias -2.46 points", kind = :result,
        backing = :output, file = "aps_slab3d.txt", anchor = r"^\s*at the top of its ring: bias ([-\d.]+) points",
        context = "every segment open: 3-D reference", script = "scripts/aps_slab3d.jl",
        note = "Exact match. The abstract rounds it to -2.5. Line 111 is the same row for the default values; the context is the last line of the default-values block (113), after which the pattern matches line 116 only (the heading 'values measured in a rat carcinoma' first occurs on line 7, so it cannot be the context). The line ends '-> outside the tolerances'. Not in expected/aps_summary.txt."),
    pub("aps.rec.table.distance.bias.2d", "+6.55", "points", "Bias of the distance rule against the full model (anoxic share, rule minus model) on the 256 2-D network cases after the cascade, walls at 60 mmHg";
        record = "refs/aps_record.md",
        says = "Distance rule, the three biases quoted | +6.55 points (2-D networks), +5.09 (slab), -4.68 (blood-borne)", kind = :result,
        backing = :output, file = "aps_necrosis.txt",
        anchor = r"^\s*after the cascade \(\d+ cases, the design's test set\): distance rule minus full model: bias ([-\d.]+) points",
        script = "scripts/aps_necrosis.jl",
        note = "Printed without the plus sign. The abstract prints +6.5, a half-way case at the saved precision, which the saved outputs settle: 192 cases at fixed pressure with bias 6.06 and 64 at fixed flow with bias 8.00 (expected/aps_summary.txt:105, :109) give 0.75 x [6.055, 6.065] + 0.25 x [7.995, 8.005] = [6.540, 6.550], and the print 6.55 needs 6.545 or more: the value is in [6.545, 6.550] and rounds to 6.5. Also expected/aps_summary.txt:99, where the row label recurs on 9 other lines."),
    pub("aps.rec.table.distance.bias.slab", "+5.09", "points", "Bias of the distance rule against the 3-D reference in the slab, default oxygen values (60 mmHg at the wall), networks after the cascade; 32 cases, 16 draws";
        record = "refs/aps_record.md",
        says = "Distance rule, the three biases quoted | +6.55 points (2-D networks), +5.09 (slab), -4.68 (blood-borne)", kind = :result,
        backing = :output, file = "aps_slab3d.txt", anchor = r"^\s*distance rule:\s+bias ([-\d.]+) points",
        context = "Part 3. The fast rules against the 3-D reference", script = "scripts/aps_slab3d.jl",
        note = "ANCHOR NOT UNIQUE: take the first match after the context line. After line 108 the pattern matches lines 112 (default values, wanted) and 117 (rat-tumour values, 10.27); the rows differ only in their numbers. Printed without the plus sign. The abstract rounds it to +5.1. Not in expected/aps_summary.txt."),
    pub("aps.rec.table.distance.bias.bloodborne", "-4.68", "points", "Bias of the distance rule (part D's maps, reach set for walls at 60 mmHg) against blood-borne oxygen at the networks' own perfusion, networks after the cascade; 128 cases, 64 draws";
        record = "refs/aps_record.md",
        says = "Distance rule, the three biases quoted | +6.55 points (2-D networks), +5.09 (slab), -4.68 (blood-borne)", kind = :result,
        backing = :output, file = "aps_flowo2.txt", anchor = r"^\s*distance rule \(part D's maps; it cannot see the blood\): bias ([-\d.]+) points",
        script = "scripts/aps_flowo2.jl",
        note = "Exact match. The abstract rounds it to -4.7. Repeated on expected/aps_flowo2_budget.txt:32. Not in expected/aps_summary.txt."),
    pub("aps.rec.limits.histology.count", "Two", "published histology measurements", "Number of published histology measurements compared with the oxygen physics without fitting (Tannock 1968, mouse mammary carcinoma; Thomlinson and Gray 1955, human bronchial carcinoma); a count stated as a word";
        record = "refs/aps_record.md", says = "compared with an experiment on glioblastoma.** Two published histology measurements", kind = :setting,
        backing = :notes,
        note = "Word-form number; no saved output or test prints the count. refs/aps_notes.md:11 states it. The two comparisons are in section E of expected/aps_summary.txt (lines 162-173) and part 5 of expected/aps_necrosis.txt (lines 50-62)."),
    pub("aps.rec.limits.prayson.share.low", "1.1", "% of vessels", "Lowest share of vessels carrying a thrombus among the resected glioblastomas with thrombi in Prayson 2009 (range 1.1-42.9%, mean 10.7%)";
        record = "refs/aps_record.md", says = "is a calibration, not a validation** (Prayson 2009: 1.1-42.9% of vessels", kind = :external,
        backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*\(Prayson NF et al\., .*: in \d+ of \d+ resected glioblastomas with thrombi, ([\d.]+)-[\d.]+% of the vessels carried a thrombus",
        script = "scripts/aps_summary.jl",
        note = "Exact match. A literature value, echoed: literal text of scripts/aps_summary.jl:412; refs/aps_notes.md:511-514 gives the same numbers, 'read from the PubMed abstract'. Also used in the design's admissibility criterion (line 186; scripts/aps_summary.jl:484)."),
    pub("aps.rec.limits.prayson.share.high", "42.9", "% of vessels", "Highest share of vessels carrying a thrombus among the resected glioblastomas with thrombi in Prayson 2009 (range 1.1-42.9%, mean 10.7%)";
        record = "refs/aps_record.md", says = "is a calibration, not a validation** (Prayson 2009: 1.1-42.9% of vessels", kind = :external,
        backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*\(Prayson NF et al\., .*: in \d+ of \d+ resected glioblastomas with thrombi, [\d.]+-([\d.]+)% of the vessels carried a thrombus",
        script = "scripts/aps_summary.jl", note = "Exact match. Same line and source as aps.rec.limits.prayson.share.low."),
    pub("aps.rec.limits.prayson.tumours.withthrombi", "66", "glioblastomas", "Number of the 96 resected glioblastomas of Prayson 2009 in which thrombosed vessels were found (the 1.1-42.9% range is across these)";
        record = "refs/aps_record.md", says = "across 66 of 96 resected glioblastomas, mean 10.7%, counted in non-necrotic areas). The histology",
        kind = :external, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*\(Prayson NF et al\., .*: in (\d+) of \d+ resected glioblastomas with thrombi", script = "scripts/aps_summary.jl",
        note = "Exact match. Same line and source as aps.rec.limits.prayson.share.low."),
    pub("aps.rec.limits.prayson.tumours.total", "96", "glioblastomas", "Number of resected glioblastomas examined in Prayson 2009 (thrombi in 66 of them)";
        record = "refs/aps_record.md", says = "across 66 of 96 resected glioblastomas, mean 10.7%, counted in non-necrotic areas). The histology",
        kind = :external, backing = :output, file = "aps_summary.txt",
        anchor = r"^\s*\(Prayson NF et al\., .*: in \d+ of (\d+) resected glioblastomas with thrombi", script = "scripts/aps_summary.jl",
        note = "Exact match. Same line and source as aps.rec.limits.prayson.share.low."),
    pub("aps.rec.limits.haematocrit.rat", "0.20", "", "Haematocrit of the sensitivity run of the blood-borne oxygen model (part 4 of aps_flowo2.jl; the main runs use 0.45): the median measured in rat-tumour microvessels";
        record = "refs/aps_record.md", says = "haematocrit of 0.20 the anoxic shares are far larger (49.6% with every segment open).",
        kind = :setting, backing = :output, file = "aps_flowo2.txt",
        anchor = r"^\s*default tissue, haematocrit ([\d.]+) \(the median measured in rat-tumour microvessels\):", script = "scripts/aps_flowo2.jl",
        note = "Exact match. An input: BloodO2(hct = 0.20, ...), scripts/aps_flowo2.jl:315; the number in the output is literal text of the run's name (line 314). refs/aps_notes.md:881 gives the measurement behind it as 19%; see discrepancies. Not in expected/aps_summary.txt."),
    pub("aps.rec.limits.haematocrit.anoxic.open", "49.6", "% of scored tissue", "Mean anoxic share of tissue with blood-borne oxygen at a haematocrit of 0.20, every segment open (default tissue values, inflow 60 mmHg, the first 16 draws)";
        record = "refs/aps_record.md", says = "haematocrit of 0.20 the anoxic shares are far larger (49.6% with every segment open).", kind = :result,
        backing = :output, file = "aps_flowo2.txt",
        anchor = r"^\s*every segment open: anoxic with blood-borne oxygen ([\d.]+) \+/- [\d.]+% \(the main set on the same draws",
        context = "(the median measured in rat-tumour microvessels)", script = "scripts/aps_flowo2.jl",
        note = "ANCHOR NOT UNIQUE: take the first match after the context line. After line 29 the pattern matches lines 30 (haematocrit 0.20, wanted) and 34 (blood entering at 95 mmHg); the rows differ only in their numbers. Exact match on line 30. On the first 16 draws, not the 64 of the main set. Not in expected/aps_summary.txt."),
    pub("aps.rec.checks.partd.cases", "512", "cases", "Number of network cases of part D on which a separate program recomputed the detailed oxygen model (the independent check's sample)";
        record = "refs/aps_record.md", says = "the oxygen numbers, and the detailed model on 512 network", kind = :setting, backing = :notes,
        note = "Only the notes state it (refs/aps_notes.md:47; :1328-1331 on how the sample was fixed). The separate program is not in the repository. Not the '512 cases' of expected/aps_summary.txt:112 and expected/aps_necrosis.txt:45, another set of the same size."),
    pub("aps.rec.checks.scriptchecks.passed", "31", "script checks", "Number of script checks (PASS/FAIL lines printed by the eight APS scripts' runs) that passed at submission";
        record = "refs/aps_record.md", says = "31 of 31 script checks and 681 tests passed at submission (724 since the FEDSM work).",
        kind = :derived, backing = :notes,
        note = "refs/aps_notes.md:43. No file prints 31: it is the sum of the last lines of the eight saved APS outputs (^(\\d+) of \\d+ checks passed\$): expected/aps_cascade.txt:194 (7), aps_net3d.txt:70 (3), aps_scale.txt:45 (4), aps_necrosis.txt:64 (4), aps_necrosis_measured.txt:43 (2), aps_flowo2.txt:62 (8), aps_flowo2_budget.txt:38 (2), aps_slab3d.txt:130 (1). The notes state the total (this line and :434)."),
    pub("aps.rec.checks.scriptchecks.total", "31", "script checks", "Total number of script checks in the eight APS scripts' runs (all 31 passed)";
        record = "refs/aps_record.md", says = "31 of 31 script checks and 681 tests passed at submission (724 since the FEDSM work).",
        kind = :derived, backing = :notes,
        note = "refs/aps_notes.md:434. As aps.rec.checks.scriptchecks.passed, with the second number of each last line (^\\d+ of (\\d+) checks passed\$): 7+3+4+4+2+8+2+1 = 31."),
    pub("aps.rec.checks.tests.submission", "681", "tests", "Number of unit tests in test/runtests.jl that passed when the APS abstract was submitted (2 December 2026), before the FEDSM work added 43";
        record = "refs/aps_record.md", says = "31 of 31 script checks and 681 tests passed at submission (724 since the FEDSM work).", kind = :result,
        backing = :notes,
        note = "Only the notes state it (refs/aps_notes.md:10, :43, :412). 724 = 681 + the 43 tests of refs/fedsm_notes.md:77. No saved output holds a test count, and the suite at this commit cannot print 681 again."),
    pub("aps.rec.checks.tests.now", "724", "tests", "Number of unit tests in test/runtests.jl since the FEDSM work (all passing)";
        record = "refs/aps_record.md", says = "31 of 31 script checks and 681 tests passed at submission (724 since the FEDSM work).", kind = :result,
        backing = :script, script = "test/runtests.jl",
        note = "RUN_ON_YOUR_MACHINE.md:164. The suite prints its total on its last lines (test/runtests.jl:2036 at the last commit); the run guide records what to expect (this line; also docs/usage.md:36, docs/verification.md:16, README.md:35, refs/fedsm_notes.md:77). No file in expected/ holds it and no assertion fixes the count. Not rerun. In the working tree the test file is being extended with regression sections, which changes the printed total."),
    pub("aps.rec.checks.step7.draws", "16", "draws", "Number of leading width draws of scripts/aps_cascade.jl that are the 16 draws of step 7 and reproduce its means";
        record = "refs/aps_record.md", says = "The first 16 draws of the cascade script reproduce the seven means of step 7 to the printed digit",
        kind = :setting, backing = :output, file = "aps_cascade.txt",
        anchor = r"^PASS\s+the first (\d+) draws reproduce the seven Step 7 means quoted above to the printed digit",
        script = "scripts/aps_cascade.jl",
        note = "Exact match; a PASS line of part 1 (the seven comparisons are lines 7-13). The Step 7 means are constants in scripts/aps_cascade.jl (from line 135); expected/step7.txt:41, :43 and :46 hold the same seven means."),
    pub("aps.rec.checks.step7.means", "seven", "means", "Number of step 7 means that the first 16 draws of the cascade script reproduce to the printed digit; a count stated as a word";
        record = "refs/aps_record.md", says = "The first 16 draws of the cascade script reproduce the seven means of step 7 to the printed digit",
        kind = :setting, backing = :output, file = "aps_cascade.txt",
        anchor = r"^PASS\s+the first \d+ draws reproduce the (seven) Step 7 means quoted above to the printed digit",
        script = "scripts/aps_cascade.jl",
        note = "Word-form number: the capture group holds the word 'seven', not digits; a check that parses the capture as a number must treat this row as a word. The seven means are lines 7-13, the only lines that match ^\\s+\\d+ um, .*\\(Step 7: [\\d.]+%\\)\$ ."),

    # ---- FEDSM 2027: what build 1 of the pulsatile solver was verified to (refs/fedsm_notes.md)
    pub("fedsm.b1.womersley.series.switch", "4", "Womersley number", "Womersley number alpha up to which womersley_impedance sums a ratio of two power series; above it a continued fraction for J1/J0 is used";
        record = "refs/fedsm_notes.md", says = "For alpha <= 4 a ratio of two power series that starts at Poiseuille's value (no cancellation at",
        kind = :setting, backing = :notes,
        note = "A constant of the solver, stated in the build list above the verification table. The source holds it as alpha squared: alpha2 <= 16 is alpha <= 4 (src/pulsatile.jl:119-122; docstring on line 110). No saved output prints it and no assertion pins it, hence notes_only: the 256-bit reference check only straddles it (3.9 and 4.1 in the tuple of test/runtests.jl:1895, asserted on line 1900; the comment on line 1881 names the switch), so the switch could sit anywhere between 3.9 and 4.1 with the same test results. Repeated in refs/architecture.md:73 and docs/models.md:411-412."),
    pub("fedsm.b1.line.series.threshold", "0.01", "|x^2| = |Z'Y'L^2| (dimensionless)", "Value of |x^2| below which line_admittance uses a power series for x coth x and x / sinh x instead of the closed form, so that short segments (capillaries) do not lose digits";
        record = "refs/fedsm_notes.md", says = "|x^2| < 0.01 so that capillaries do not lose digits.", kind = :setting, backing = :notes,
        note = "A constant of the solver (function _line_factors, src/pulsatile.jl:155-164), stated in the build list above the verification table. Two tests are built around it but neither pins it, hence notes_only: test/runtests.jl:1989 asserts that the capillary case has abs(g^2 * Lc^2) < 1e-2 (its comment: so the series branch is the one tested), a literal of the test's own, and lines 2015-2020 compare the series with the closed form at |x^2| = 0.0099, just inside the threshold, to 1e-13 (@t worst < 1e-13 on line 2020). With the threshold moved up both would run as now; with it moved below 0.0099 the second would compare the closed form with itself."),
    pub("fedsm.b1.tests.new", "43", "tests", "Number of tests added with build 1 of the pulsatile solver: the checks recorded by the five sections of test/runtests.jl whose names start with 'pulsatile:'";
        record = "refs/fedsm_notes.md", says = "Verification (43 new tests; 724 in all, all passing; Julia 1.10.4)", kind = :result, backing = :notes,
        note = "refs/fedsm_notes.md:77. No output prints 43 and no assertion checks it, but it can be counted in test/runtests.jl: the five 'pulsatile:' sections (lines 1873-2032) hold 40 assertion lines (27 @t, 13 @t_throws); the @t on line 1933 runs twice (loop on line 1930) and those on lines 2010 and 2012 run twice (loop on line 2008), so 43 checks are recorded: 10 + 2 + 10 + 6 + 15 by section. Also 724 - 681: refs/aps_record.md:139 says 681 tests passed at the APS submission. Repeated as '43 of the 724' in refs/submissions.md:49 and as 43 tests in docs/usage.md:180-181. False friend: the '43 of 43' of the rate-constant check (scripts/check_sbml.jl; docs/verification.md:35) is another count."),
    pub("fedsm.b1.tests.total", "724", "tests", "Total number of checks in the unit test suite (test/runtests.jl) once build 1 was in, all of them passing";
        record = "refs/fedsm_notes.md", says = "Verification (43 new tests; 724 in all, all passing; Julia 1.10.4)", kind = :result,
        backing = :script, script = "test/runtests.jl",
        note = "test/runtests.jl:2040. The suite prints its count on its last lines and no file in expected/ keeps that output. In the committed file (HEAD 8d2e929) line 2036 prints passed, failed and total. In the uncommitted working tree the regression sections are appended after line 2033 (and were still being edited while this was read), so the printed total is larger and 724 is UNIT_TESTS, the constant on this line, printed as the number of unit tests. The suite was not run here. Static count instead: lines 1-2033 (identical to HEAD) hold 675 assertion lines (564 @t, 111 @t_throws), none inside a function; eleven of them sit in for loops that add 49 runs (line 84: 3; 433-434: 6; 442-443: 8; 1372-1373: 6; 1654: 23; 1933: 1; 2010 and 2012: 2), and 675 + 49 = 724. 'all passing' cannot be confirmed without a run. The expected last lines 'passed: 724   failed: 0   total: 724' are in RUN_ON_YOUR_MACHINE.md:164, docs/verification.md:16 and docs/usage.md:36; 724 is also in README.md:35, refs/architecture.md:91, refs/submissions.md:47-49 and refs/aps_record.md:139."),
    pub("fedsm.b1.julia.version", "1.10.4", "Julia version", "Version of Julia under which the 724 tests (43 of them new) were run and all passed for build 1";
        record = "refs/fedsm_notes.md", says = "Verification (43 new tests; 724 in all, all passing; Julia 1.10.4)", kind = :setting,
        backing = :notes,
        note = "refs/fedsm_notes.md:77. A version label, stated only in notes: here and in refs/cmbe_record.md:79 (the reproduction of 13 December 2026, 'Julia 1.10.4, Linux'). The code asks only for 1.10 or newer (Project.toml:13, the julia entry under [compat]; README.md:29), Manifest.toml is not kept (.gitignore), and no output prints the Julia version, so nothing in the repository can tell a rerun on another version apart."),
    pub("fedsm.b1.bessel.j0.arg1", "1", "", "Argument at which the Bessel function J0 is checked against a reference value: J0(1)";
        record = "refs/fedsm_notes.md", says = "J0(1), J1(1), J0(5), J1(5), ber(1), bei(1) against reference values | to 1e-13 or better",
        kind = :setting, backing = :test, test = "pulsatile: Bessel functions and Womersley's impedance against references",
        note = "Section 'pulsatile: Bessel functions and Womersley's impedance against references' (line 1873). The argument is on line 1875: j0, j1 = bessel_j0j1(1.0). The assertion compares J0(1) with 0.7651976865579666 at rtol = 1e-15, tighter than the published 1e-13."),
    pub("fedsm.b1.bessel.j1.arg1", "1", "", "Argument at which the Bessel function J1 is checked against a reference value: J1(1)";
        record = "refs/fedsm_notes.md", says = "J0(1), J1(1), J0(5), J1(5), ber(1), bei(1) against reference values | to 1e-13 or better",
        kind = :setting, backing = :test, test = "pulsatile: Bessel functions and Womersley's impedance against references",
        note = "Section 'pulsatile: Bessel functions and Womersley's impedance against references' (line 1873). The argument is on line 1875: j0, j1 = bessel_j0j1(1.0). The assertion compares J1(1) with 0.44005058574493355 at rtol = 1e-15, tighter than the published 1e-13."),
    pub("fedsm.b1.bessel.j0.arg5", "5", "", "Argument at which the Bessel function J0 is checked against a reference value: J0(5)";
        record = "refs/fedsm_notes.md", says = "J0(1), J1(1), J0(5), J1(5), ber(1), bei(1) against reference values | to 1e-13 or better",
        kind = :setting, backing = :test, test = "pulsatile: Bessel functions and Womersley's impedance against references",
        note = "Section 'pulsatile: Bessel functions and Womersley's impedance against references' (line 1873). The argument is on line 1877: j0, j1 = bessel_j0j1(5.0). The assertion compares J0(5) with -0.1775967713143383 at rtol = 1e-13, the published bound."),
    pub("fedsm.b1.bessel.j1.arg5", "5", "", "Argument at which the Bessel function J1 is checked against a reference value: J1(5)";
        record = "refs/fedsm_notes.md", says = "J0(1), J1(1), J0(5), J1(5), ber(1), bei(1) against reference values | to 1e-13 or better",
        kind = :setting, backing = :test, test = "pulsatile: Bessel functions and Womersley's impedance against references",
        note = "Section 'pulsatile: Bessel functions and Womersley's impedance against references' (line 1873). The argument is on line 1877: j0, j1 = bessel_j0j1(5.0). The assertion compares J1(5) with -0.3275791375914652 at rtol = 1e-13, the published bound."),
    pub("fedsm.b1.bessel.ber.arg1", "1", "", "Argument at which the Kelvin function ber, the real part of J0(x exp(3 pi i / 4)), is checked against a reference value: ber(1)";
        record = "refs/fedsm_notes.md", says = "J0(1), J1(1), J0(5), J1(5), ber(1), bei(1) against reference values | to 1e-13 or better",
        kind = :setting, backing = :test, test = "pulsatile: Bessel functions and Womersley's impedance against references",
        note = "Section 'pulsatile: Bessel functions and Womersley's impedance against references' (line 1873). The argument is on line 1879: kv = bessel_j0j1(cis(3pi / 4))[1], with the comment ber(1) + i bei(1); cis(3pi / 4) is 1 times exp(3 pi i / 4). The assertion compares the real part with 0.9843817812130869 at rtol = 1e-15, tighter than the published 1e-13."),
    pub("fedsm.b1.bessel.bei.arg1", "1", "", "Argument at which the Kelvin function bei, the imaginary part of J0(x exp(3 pi i / 4)), is checked against a reference value: bei(1)";
        record = "refs/fedsm_notes.md", says = "J0(1), J1(1), J0(5), J1(5), ber(1), bei(1) against reference values | to 1e-13 or better",
        kind = :setting, backing = :test, test = "pulsatile: Bessel functions and Womersley's impedance against references",
        note = "Section 'pulsatile: Bessel functions and Womersley's impedance against references' (line 1873). The argument is on line 1879: kv = bessel_j0j1(cis(3pi / 4))[1], with the comment ber(1) + i bei(1). The assertion compares the imaginary part with 0.2495660400366597 at rtol = 1e-14, tighter than the published 1e-13."),
    pub("fedsm.b1.bessel.accuracy", "1e-13", "relative error", "Accuracy bound ('to 1e-13 or better') of bessel_j0j1 against reference values of J0(1), J1(1), J0(5), J1(5), ber(1) and bei(1)";
        record = "refs/fedsm_notes.md", says = "J0(1), J1(1), J0(5), J1(5), ber(1), bei(1) against reference values | to 1e-13 or better",
        kind = :result, backing = :test, test = "pulsatile: Bessel functions and Womersley's impedance against references",
        note = "Section 'pulsatile: Bessel functions and Womersley's impedance against references' (line 1873). This line is the loosest of three assertions: J0(5) and J1(5) at rtol = 1e-13. 'or better' covers line 1876 (J0(1) and J1(1) at rtol = 1e-15) and line 1880 (ber(1) at 1e-15, bei(1) at 1e-14). The test agrees with the notes. The docstring says the same of the function (src/pulsatile.jl:52-53)."),
    pub("fedsm.b1.womersley.reference.bits", "256", "bits", "Precision of the arithmetic in which the reference for Womersley's impedance (the same ratio of two series, Z'/R0) is summed again";
        record = "refs/fedsm_notes.md",
        says = "Womersley impedance against the same quantity summed in 256-bit arithmetic, alpha 1e-4 to 60 | relative error < 1e-12",
        kind = :setting, backing = :test, test = "pulsatile: Bessel functions and Womersley's impedance against references",
        note = "Section 'pulsatile: Bessel functions and Womersley's impedance against references' (line 1873). The literal is on line 1883: setprecision(BigFloat, 256) do, inside the reference function zref (lines 1882-1892), which sums both series until their terms fall below 1e-60 of the sums. worst, asserted on this line, is the largest relative difference from that reference. A setting of the test: nothing would fail if it were lowered. Repeated in docs/verification.md:45 and RUN_ON_YOUR_MACHINE.md:186."),
    pub("fedsm.b1.womersley.alpha.low", "1e-4", "Womersley number", "Lower end of the range of Womersley numbers alpha over which womersley_impedance is compared with the 256-bit reference";
        record = "refs/fedsm_notes.md",
        says = "Womersley impedance against the same quantity summed in 256-bit arithmetic, alpha 1e-4 to 60 | relative error < 1e-12",
        kind = :setting, backing = :test, test = "pulsatile: Bessel functions and Womersley's impedance against references",
        note = "Section 'pulsatile: Bessel functions and Womersley's impedance against references' (line 1873). The range is the tuple on line 1895: for alpha in (1e-4, 0.01, 0.5, 1.0, 2.0, 3.9, 4.1, 6.0, 10.0, 20.0, 40.0, 60.0). Twelve values, not a continuous sweep; 3.9 and 4.1 straddle the switch from the series to the continued fraction. The test covers the range the notes claim."),
    pub("fedsm.b1.womersley.alpha.high", "60", "Womersley number", "Upper end of the range of Womersley numbers alpha over which womersley_impedance is compared with the 256-bit reference";
        record = "refs/fedsm_notes.md",
        says = "Womersley impedance against the same quantity summed in 256-bit arithmetic, alpha 1e-4 to 60 | relative error < 1e-12",
        kind = :setting, backing = :test, test = "pulsatile: Bessel functions and Womersley's impedance against references",
        note = "Section 'pulsatile: Bessel functions and Womersley's impedance against references' (line 1873). The range is the tuple on line 1895: for alpha in (1e-4, 0.01, 0.5, 1.0, 2.0, 3.9, 4.1, 6.0, 10.0, 20.0, 40.0, 60.0). Twelve values, not a continuous sweep. The test covers the range the notes claim."),
    pub("fedsm.b1.womersley.relative.error", "1e-12", "relative error", "Bound on the relative error of womersley_impedance (as Z'/R0) against the same quantity summed in 256-bit arithmetic, worst over alpha from 1e-4 to 60";
        record = "refs/fedsm_notes.md",
        says = "Womersley impedance against the same quantity summed in 256-bit arithmetic, alpha 1e-4 to 60 | relative error < 1e-12",
        kind = :result, backing = :test, test = "pulsatile: Bessel functions and Womersley's impedance against references",
        note = "Section 'pulsatile: Bessel functions and Womersley's impedance against references' (line 1873). Bound and range match the notes exactly. worst is the largest of abs(womersley_impedance(r, om; rho = rho, viscosity = mu) / R0 - zr) / abs(zr) (line 1898) over the twelve alpha of line 1895, with r = 1e-3, rho = 1050.0, mu = 3.5e-3 (line 1874). The achieved error is not printed anywhere. Repeated in docs/verification.md:45."),
    pub("fedsm.b1.womersley.inertance", "4/3", "times rho / (pi r^2)", "Low-alpha limit of Womersley's impedance: the inertance per unit length is 4/3 of rho / (pi r^2), which the code must reproduce together with Poiseuille's resistance";
        record = "refs/fedsm_notes.md", says = "Low alpha: Poiseuille resistance and the 4/3 inertance; high alpha: inviscid limit | as theory",
        kind = :external, backing = :test, test = "pulsatile: Bessel functions and Womersley's impedance against references",
        note = "Section 'pulsatile: Bessel functions and Womersley's impedance against references' (line 1873). A theory value, not computed: the test writes it as 4rho / (3pi * r^2) and asserts it at alpha = 1e-3 (line 1901) to rtol = 1e-6, with the resistance equal to Poiseuille's R0 to rtol = 1e-12; line 1906 asserts exact equality with R0 at zero frequency. The notes give no accuracy for this row ('as theory'). Its other half, the inviscid limit, is line 1905: within 1% of i omega rho / A at alpha = 400 (the bound in the assertion is 0.01). The source header states the same factor (src/pulsatile.jl:18); docs/models.md:391 repeats it."),
    pub("fedsm.b1.fd.alpha.low", "3", "Womersley number", "Lower of the two Womersley numbers at which a separately written radial finite-difference solution of oscillatory pipe flow is compared with womersley_impedance";
        record = "refs/fedsm_notes.md", says = "Separate radial finite-difference solution of oscillatory pipe flow (alpha 3 and 12)",
        kind = :setting, backing = :test, test = "pulsatile: Womersley's flow against a radial finite-difference solution",
        note = "Section 'pulsatile: Womersley's flow against a radial finite-difference solution' (line 1912). The literal is on line 1930: for alpha in (3.0, 12.0); the assertion runs once for each. alpha 3 takes the series branch of womersley_impedance."),
    pub("fedsm.b1.fd.alpha.high", "12", "Womersley number", "Higher of the two Womersley numbers at which a separately written radial finite-difference solution of oscillatory pipe flow is compared with womersley_impedance";
        record = "refs/fedsm_notes.md", says = "Separate radial finite-difference solution of oscillatory pipe flow (alpha 3 and 12)",
        kind = :setting, backing = :test, test = "pulsatile: Womersley's flow against a radial finite-difference solution",
        note = "Section 'pulsatile: Womersley's flow against a radial finite-difference solution' (line 1912). The literal is on line 1930: for alpha in (3.0, 12.0); the assertion runs once for each. alpha 12 takes the continued-fraction branch of womersley_impedance."),
    pub("fedsm.b1.fd.order", "second", "order of convergence", "Order at which the radial finite-difference solution converges to Womersley's impedance as the grid is refined (word-form number: order 2)";
        record = "refs/fedsm_notes.md",
        says = "converges to Womersley at second order (error ratio 4.0 when the grid is halved; 9e-6 and 2e-5 at 400 intervals)", kind = :result,
        backing = :test, test = "pulsatile: Womersley's flow against a radial finite-difference solution",
        note = "Word-form number. Section 'pulsatile: Womersley's flow against a radial finite-difference solution' (line 1912). Second order means that the error falls by a factor of 4 when the spacing is halved; the assertion accepts a ratio between 3.5 and 4.5 (orders 1.81 to 2.17) for 200 against 400 intervals, at alpha 3 and at alpha 12. See the entry for the ratio 4.0."),
    pub("fedsm.b1.fd.error.ratio", "4.0", "ratio of relative errors", "Ratio of the finite-difference solution's relative error at 200 radial intervals to its error at 400 (the grid halved), at alpha 3 and at alpha 12";
        record = "refs/fedsm_notes.md",
        says = "converges to Womersley at second order (error ratio 4.0 when the grid is halved; 9e-6 and 2e-5 at 400 intervals)", kind = :result,
        backing = :test, test = "pulsatile: Womersley's flow against a radial finite-difference solution",
        note = "Section 'pulsatile: Womersley's flow against a radial finite-difference solution' (line 1912). The test only brackets the ratio (3.5 < e1 / e2 < 4.5) and nothing prints it, so 4.0 is not pinned at the digits published (see discrepancies). An independent recomputation of the test's own formulas (lines 1916-1932; plain Python, HemoOS not loaded) gives 4.0001 at alpha 3 and 4.0002 at alpha 12."),
    pub("fedsm.b1.fd.grid.halved", "halved", "grid spacing", "Refinement step of the convergence check: the radial grid spacing is halved, from 200 to 400 intervals (word-form number: a factor of 2)";
        record = "refs/fedsm_notes.md",
        says = "converges to Womersley at second order (error ratio 4.0 when the grid is halved; 9e-6 and 2e-5 at 400 intervals)", kind = :setting,
        backing = :test, test = "pulsatile: Womersley's flow against a radial finite-difference solution",
        note = "Word-form number. Section 'pulsatile: Womersley's flow against a radial finite-difference solution' (line 1912). The two grids are on line 1932: e1 = abs(zfd(alpha, 200) - Z) / abs(Z); e2 = abs(zfd(alpha, 400) - Z) / abs(Z). The notes print only the finer grid, 400."),
    pub("fedsm.b1.fd.error.alpha3", "9e-6", "relative error", "Relative error of the impedance Z' given by the radial finite-difference solution at 400 intervals against womersley_impedance, at alpha = 3";
        record = "refs/fedsm_notes.md",
        says = "converges to Womersley at second order (error ratio 4.0 when the grid is halved; 9e-6 and 2e-5 at 400 intervals)", kind = :result,
        backing = :test, test = "pulsatile: Womersley's flow against a radial finite-difference solution",
        note = "Section 'pulsatile: Womersley's flow against a radial finite-difference solution' (line 1912). The test asserts only e2 < 1e-3, about 111 times looser than the published value, and nothing prints e2 (see discrepancies). An independent recomputation of the test's own formulas (plain Python, HemoOS not loaded) gives 9.008e-6, which rounds to the published 9e-6."),
    pub("fedsm.b1.fd.error.alpha12", "2e-5", "relative error", "Relative error of the impedance Z' given by the radial finite-difference solution at 400 intervals against womersley_impedance, at alpha = 12";
        record = "refs/fedsm_notes.md",
        says = "converges to Womersley at second order (error ratio 4.0 when the grid is halved; 9e-6 and 2e-5 at 400 intervals)", kind = :result,
        backing = :test, test = "pulsatile: Womersley's flow against a radial finite-difference solution",
        note = "Section 'pulsatile: Womersley's flow against a radial finite-difference solution' (line 1912). The test asserts only e2 < 1e-3, about 47 times looser than the published value, and nothing prints e2 (see discrepancies). An independent recomputation of the test's own formulas (plain Python, HemoOS not loaded) gives 2.110e-5, which rounds to the published 2e-5."),
    pub("fedsm.b1.fd.intervals", "400", "radial intervals", "Number of radial intervals of the finer finite-difference grid, the one at which the errors 9e-6 and 2e-5 are quoted";
        record = "refs/fedsm_notes.md",
        says = "converges to Womersley at second order (error ratio 4.0 when the grid is halved; 9e-6 and 2e-5 at 400 intervals)", kind = :setting,
        backing = :test, test = "pulsatile: Womersley's flow against a radial finite-difference solution",
        note = "Section 'pulsatile: Womersley's flow against a radial finite-difference solution' (line 1912). The literal is on line 1932 (zfd(alpha, 400)), beside the coarser grid of 200. Tube radius 1e-3, rho = 1050.0, mu = 3.5e-3 (line 1913)."),
    pub("fedsm.b1.zerofreq.frequency", "Zero", "rad/s", "Frequency at which harmonic_flow is compared with the steady solver network_flow (word-form number: omega = 0)";
        record = "refs/fedsm_notes.md",
        says = "Zero frequency against `network_flow`, uniform and per-segment viscosity, closed segments | pressures to 1e-12, flows to 1e-10",
        kind = :setting, backing = :test, test = "pulsatile: zero frequency reproduces the steady network solver; a viscosity per segment",
        note = "Word-form number. Section 'pulsatile: zero frequency reproduces the steady network solver; a viscosity per segment' (line 1937). omega = 0.0 is the second argument of harmonic_flow on line 1943 (one viscosity, every segment open) and on line 1950 (a viscosity per segment, segments 3 to 7 closed). Assertions: lines 1944, 1945, 1946 and 1951. The same claim is in the list of corrections to the abstract (refs/fedsm_notes.md:51-52), in refs/architecture.md:83-84 and in docs/verification.md:48."),
    pub("fedsm.b1.zerofreq.pressure", "1e-12", "of the driving pressure", "Bound on the difference between the node pressures of harmonic_flow at zero frequency and those of network_flow, relative to the 2000 Pa drive";
        record = "refs/fedsm_notes.md",
        says = "Zero frequency against `network_flow`, uniform and per-segment viscosity, closed segments | pressures to 1e-12, flows to 1e-10",
        kind = :result, backing = :test, test = "pulsatile: zero frequency reproduces the steady network solver; a viscosity per segment",
        note = "Section 'pulsatile: zero frequency reproduces the steady network solver; a viscosity per segment' (line 1937). Asserted only for one viscosity with every segment open: the largest pressure difference over 2000 is below 1e-12 and the imaginary parts are exactly 0. For the viscosity per segment with closed segments (line 1951) the test compares which nodes are NaN and the flows to 1e-10, not the pressures: narrower than the row of the notes (see discrepancies). Repeated in docs/verification.md:48."),
    pub("fedsm.b1.zerofreq.flow", "1e-10", "of the largest segment flow", "Bound on the difference between the segment flows of harmonic_flow at zero frequency and those of network_flow (one viscosity; a viscosity per segment with closed segments)";
        record = "refs/fedsm_notes.md",
        says = "Zero frequency against `network_flow`, uniform and per-segment viscosity, closed segments | pressures to 1e-12, flows to 1e-10",
        kind = :result, backing = :test, test = "pulsatile: zero frequency reproduces the steady network solver; a viscosity per segment",
        note = "Section 'pulsatile: zero frequency reproduces the steady network solver; a viscosity per segment' (line 1937). The test agrees with the notes. This line is the case of one viscosity; line 1951 asserts the same bound with a viscosity per segment and segments 3 to 7 closed (maximum(abs.(h2.flow_in .- st2.flow)) / maximum(abs.(st2.flow)) < 1e-10). Line 1946 adds the total inflow and the power to rtol = 1e-10 and a flow residual below 1e-10. Network: honeycomb_network(6, 8; side = 150um) with drawn widths, dp = 2000.0 (lines 1940-1943)."),
    pub("fedsm.b1.cg.viscosity", "1e-9", "of the largest segment flow", "Bound on the difference between the segment flows of network_flow_cg and of network_flow when each segment has its own viscosity (and some segments are closed)";
        record = "refs/fedsm_notes.md", says = "`network_flow_cg` with a viscosity per segment against `network_flow` | 1e-9", kind = :result,
        backing = :test, test = "pulsatile: zero frequency reproduces the steady network solver; a viscosity per segment",
        note = "Section 'pulsatile: zero frequency reproduces the steady network solver; a viscosity per segment' (line 1937). The test agrees with the notes. Same network, viscosities (line 1947) and closed segments (line 1948) as the zero-frequency check; flows only. Two more assertions cover the viscosity per segment of network_flow: line 1954 (a filled vector gives exactly the flows of the scalar) and line 1956 (two segments in series split the pressure by resistance, rtol = 1e-12)."),
    pub("fedsm.b1.tube.frequency.low", "1.2", "Hz", "Lower of the two frequencies at which a uniform tube is checked against its exact input impedance";
        record = "refs/fedsm_notes.md", says = "A uniform tube against its exact input impedance (1.2 and 12 Hz; 0.05 and 0.4 m; three loads)",
        kind = :setting, backing = :test, test = "pulsatile: a tube, the same tube in pieces, and a bifurcation against exact input impedances",
        note = "Section 'pulsatile: a tube, the same tube in pieces, and a bifurcation against exact input impedances' (line 1962). The literal is on line 1972: for f in (1.2, 12.0), L in (0.05, 0.4). The same loop feeds the seven-piece check (line 1985) and the matched-end check (line 1986). Tube of diameter 0.02 with a wave speed of 6.0 (line 1970), rho = 1050.0, mu = 3.5e-3 (line 1963)."),
    pub("fedsm.b1.tube.frequency.high", "12", "Hz", "Higher of the two frequencies at which a uniform tube is checked against its exact input impedance";
        record = "refs/fedsm_notes.md", says = "A uniform tube against its exact input impedance (1.2 and 12 Hz; 0.05 and 0.4 m; three loads)",
        kind = :setting, backing = :test, test = "pulsatile: a tube, the same tube in pieces, and a bifurcation against exact input impedances",
        note = "Section 'pulsatile: a tube, the same tube in pieces, and a bifurcation against exact input impedances' (line 1962). The literal is on line 1972: for f in (1.2, 12.0), L in (0.05, 0.4). With the 0.4 m length this is the case the notes quote (|gamma L| = 5.1, 0.8 wavelength)."),
    pub("fedsm.b1.tube.length.short", "0.05", "m", "Shorter of the two lengths of the uniform tube checked against its exact input impedance";
        record = "refs/fedsm_notes.md", says = "A uniform tube against its exact input impedance (1.2 and 12 Hz; 0.05 and 0.4 m; three loads)",
        kind = :setting, backing = :test, test = "pulsatile: a tube, the same tube in pieces, and a bifurcation against exact input impedances",
        note = "Section 'pulsatile: a tube, the same tube in pieces, and a bifurcation against exact input impedances' (line 1962). The literal is on line 1972: for f in (1.2, 12.0), L in (0.05, 0.4)."),
    pub("fedsm.b1.tube.length.long", "0.4", "m", "Longer of the two lengths of the uniform tube checked against its exact input impedance";
        record = "refs/fedsm_notes.md", says = "A uniform tube against its exact input impedance (1.2 and 12 Hz; 0.05 and 0.4 m; three loads)",
        kind = :setting, backing = :test, test = "pulsatile: a tube, the same tube in pieces, and a bifurcation against exact input impedances",
        note = "Section 'pulsatile: a tube, the same tube in pieces, and a bifurcation against exact input impedances' (line 1962). The literal is on line 1972: for f in (1.2, 12.0), L in (0.05, 0.4). With 12 Hz this is the case the notes quote (|gamma L| = 5.1, 0.8 wavelength)."),
    pub("fedsm.b1.tube.loads", "three", "terminal loads", "Number of terminal impedances with which each tube (two frequencies, two lengths) is checked against its exact input impedance (word-form number)";
        record = "refs/fedsm_notes.md", says = "A uniform tube against its exact input impedance (1.2 and 12 Hz; 0.05 and 0.4 m; three loads)",
        kind = :setting, backing = :test, test = "pulsatile: a tube, the same tube in pieces, and a bifurcation against exact input impedances",
        note = "Word-form number. Section 'pulsatile: a tube, the same tube in pieces, and a bifurcation against exact input impedances' (line 1962). The loads are the three members of the tuple on line 1974: for ZT in (Zc, 3Zc, 1e8 + 1e7im), that is a matched load, three times the characteristic impedance and a fixed complex impedance; 2 x 2 x 3 = 12 cases feed worst. A fourth termination, the end held at the outlet pressure, is checked apart (lines 1981-1982, asserted on line 1986)."),
    pub("fedsm.b1.tube.error", "3e-16", "relative error", "Relative error of the inlet pressure per unit inflow of a uniform tube against its exact input impedance, as quoted for the longest case (|gamma L| = 5.1)";
        record = "refs/fedsm_notes.md",
        says = "against its exact input impedance (1.2 and 12 Hz; 0.05 and 0.4 m; three loads) | 3e-16 at |gamma L| = 5.1 (0.8 wavelength)",
        kind = :result, backing = :test, test = "pulsatile: a tube, the same tube in pieces, and a bifurcation against exact input impedances",
        note = "Section 'pulsatile: a tube, the same tube in pieces, and a bifurcation against exact input impedances' (line 1962). The test asserts only worst < 1e-10, about 3e5 times looser than the published value, where worst is the largest abs(h.pressure[1] / zin(Zc, g, L, ZT) - 1) over the 12 cases (line 1976); nothing prints worst (see discrepancies). 3e-16 is about one unit in the last place, so the achieved value can depend on the machine and on the Julia version. docs/verification.md:47 gives this row as '3e-16 to 1e-10'."),
    pub("fedsm.b1.tube.gamma.length", "5.1", "|gamma L| (dimensionless)", "Magnitude of the propagation constant times the length for the longest tube case (12 Hz, 0.4 m), the case at which the error 3e-16 is quoted";
        record = "refs/fedsm_notes.md",
        says = "against its exact input impedance (1.2 and 12 Hz; 0.05 and 0.4 m; three loads) | 3e-16 at |gamma L| = 5.1 (0.8 wavelength)",
        kind = :result, backing = :notes,
        note = "refs/fedsm_notes.md:87. Not printed and not asserted anywhere. It follows from the settings of the test (test/runtests.jl:1963-1973: diameter 0.02, wave speed 6.0, rho = 1050.0, mu = 3.5e-3, f = 12.0, L = 0.4; line 1965: g = sqrt(Zs * im * om * C)). An independent recomputation (plain Python, HemoOS not loaded) gives 5.102; the other three cases give 0.066, 0.527 and 0.638."),
    pub("fedsm.b1.tube.wavelengths", "0.8", "wavelengths", "Length of the longest tube case (12 Hz, 0.4 m) in wavelengths of the pressure wave";
        record = "refs/fedsm_notes.md",
        says = "against its exact input impedance (1.2 and 12 Hz; 0.05 and 0.4 m; three loads) | 3e-16 at |gamma L| = 5.1 (0.8 wavelength)",
        kind = :result, backing = :notes,
        note = "refs/fedsm_notes.md:87. Not printed and not asserted anywhere. It follows from the same settings of the test (test/runtests.jl:1963-1973) as L * imag(gamma) / (2 pi). An independent recomputation (plain Python, HemoOS not loaded) gives 0.812, which rounds to the published 0.8; without viscosity it is 12 Hz * 0.4 m / 6 m/s = 0.80."),
    pub("fedsm.b1.pieces.count", "seven", "pieces", "Number of equal pieces into which the same tube is cut to check that a chain of segments behaves as the one line (word-form number)";
        record = "refs/fedsm_notes.md", says = "The same tube in seven pieces | identical to 1e-10", kind = :setting, backing = :test,
        test = "pulsatile: a tube, the same tube in pieces, and a bifurcation against exact input impedances",
        note = "Word-form number. Section 'pulsatile: a tube, the same tube in pieces, and a bifurcation against exact input impedances' (line 1962). The literal is on line 1977, in tube(d, L, 7). Repeated in docs/verification.md:47 and RUN_ON_YOUR_MACHINE.md:187-188."),
    pub("fedsm.b1.pieces.tolerance", "1e-10", "relative difference", "Bound on the relative difference between the inlet and outlet pressures of the tube solved in seven pieces and solved as one segment";
        record = "refs/fedsm_notes.md", says = "The same tube in seven pieces | identical to 1e-10", kind = :result, backing = :test,
        test = "pulsatile: a tube, the same tube in pieces, and a bifurcation against exact input impedances",
        note = "Section 'pulsatile: a tube, the same tube in pieces, and a bifurcation against exact input impedances' (line 1962). The test agrees with the notes. worst_pieces (line 1978) is the larger of abs(h7.pressure[1] / h.pressure[1] - 1) and abs(h7.pressure[end] / h.pressure[end] - 1) over the 12 cases (two frequencies, two lengths, three loads). 'identical' in the notes means within this bound."),
    pub("fedsm.b1.matched.tolerance", "1e-10", "relative error", "Bound on the relative error of the outlet-to-inlet pressure ratio of a tube with a matched end against exp(-gamma L) (no reflection)";
        record = "refs/fedsm_notes.md", says = "Matched end: no reflection, pressure falls by exp(-gamma L) | to 1e-10", kind = :result,
        backing = :test, test = "pulsatile: a tube, the same tube in pieces, and a bifurcation against exact input impedances",
        note = "Section 'pulsatile: a tube, the same tube in pieces, and a bifurcation against exact input impedances' (line 1962). The test agrees with the notes. worst_match (line 1979) is abs(h.pressure[2] / h.pressure[1] / exp(-g * L) - 1) for the load ZT === Zc, over two frequencies and two lengths. The same assertion also bounds worst_held (the end held: input impedance Zc tanh(gamma L), lines 1981-1982), a check the table of the notes does not list."),
    pub("fedsm.b1.capillary.tolerance", "1e-10", "relative error", "Bound on the relative error of the inlet pressure of a capillary-sized segment, computed on the short-line series branch of the two-port, against the exact input-impedance formula";
        record = "refs/fedsm_notes.md", says = "A capillary on the short-line series against the exact formula | to 1e-10", kind = :result,
        backing = :test, test = "pulsatile: a tube, the same tube in pieces, and a bifurcation against exact input impedances",
        note = "Section 'pulsatile: a tube, the same tube in pieces, and a bifurcation against exact input impedances' (line 1962). The assertion runs over lines 1989-1991 and its tolerance is on line 1991: 1e-12 * zin(Zc, g, Lc, 5e14 + 0im); rtol = 1e-10). The test agrees with the notes. Capillary of line 1987: dc = 10e-6; Lc = 200e-6; Cc = 2e-16; om = 2pi * 1.2, with inflow = 1e-12, outlet_impedance = 5e14 (line 1990). The first clause, on this line, checks that |x^2| is below 1e-2 so that the series is the branch tested (recomputed: 8.6e-4)."),
    pub("fedsm.b1.bifurcation.tolerance", "1e-10", "relative error", "Bound on the relative error of a bifurcation's inlet pressure per unit inflow against its exact input impedance, and of the ratio of the two daughters' flows against the inverse ratio of their input impedances";
        record = "refs/fedsm_notes.md", says = "A bifurcation against its exact input impedance, and the flow split | to 1e-10", kind = :result,
        backing = :test, test = "pulsatile: a tube, the same tube in pieces, and a bifurcation against exact input impedances",
        note = "Section 'pulsatile: a tube, the same tube in pieces, and a bifurcation against exact input impedances' (line 1962). The test agrees with the notes, in two assertions: this line (the input impedance) and line 2001 (the flow split: isapprox(h.flow_in[2] / h.flow_in[3], zi2 / zi1; rtol = 1e-10)). Parent 0.01 wide, daughters 0.007 and 0.006; lengths 0.1, 0.15 and 0.08; 3.6 Hz; wave speed 7.0; loads 2e8 - 3e7im and 5e8 + 1e7im (lines 1992-1995)."),
    pub("fedsm.b1.honeycomb.frequency.low", "1.2", "Hz", "Lower of the two frequencies at which the power balance of a honeycomb network with a viscoelastic wall is checked";
        record = "refs/fedsm_notes.md", says = "A honeycomb network at 1.2 and 30 Hz with a viscoelastic wall", kind = :setting, backing = :test,
        test = "pulsatile: power balance, passivity, the short-segment series, bad arguments",
        note = "Section 'pulsatile: power balance, passivity, the short-segment series, bad arguments' (line 2004). The literal is on line 2008: for om in (2pi * 1.2, 2pi * 30.0); the assertions on lines 2010-2011 and 2012 run once for each. Network: honeycomb_network(5, 6; side = 150um), compliance from a wave speed of 0.5 in a 20 um vessel, wall_time = 0.01 for the viscoelastic wall (a value the notes do not print), lines 2006-2009."),
    pub("fedsm.b1.honeycomb.frequency.high", "30", "Hz", "Higher of the two frequencies at which the power balance of a honeycomb network with a viscoelastic wall is checked";
        record = "refs/fedsm_notes.md", says = "A honeycomb network at 1.2 and 30 Hz with a viscoelastic wall", kind = :setting, backing = :test,
        test = "pulsatile: power balance, passivity, the short-segment series, bad arguments",
        note = "Section 'pulsatile: power balance, passivity, the short-segment series, bad arguments' (line 2004). The literal is on line 2008: for om in (2pi * 1.2, 2pi * 30.0); the assertions on lines 2010-2011 and 2012 run once for each."),
    pub("fedsm.b1.honeycomb.power.balance", "2e-16", "relative difference", "Agreement of the power entering the honeycomb network with the power lost in its segments plus the power leaving it (power in = power lost + power out), at 1.2 and 30 Hz";
        record = "refs/fedsm_notes.md",
        says = "A honeycomb network at 1.2 and 30 Hz with a viscoelastic wall | power in = power lost + power out to 2e-16", kind = :result,
        backing = :test, test = "pulsatile: power balance, passivity, the short-segment series, bad arguments",
        note = "Section 'pulsatile: power balance, passivity, the short-segment series, bad arguments' (line 2004). The first of the two 2e-16 on this row. The test asserts only rtol = 1e-9 (isapprox(h.power_in, sum(h.power) + h.power_out; rtol = 1e-9)), about 5e6 times looser than the published value, and nothing prints the difference (see discrepancies). 2e-16 is one unit in the last place, so the achieved value can depend on the machine and on the Julia version. docs/verification.md:49 repeats it as 'Balance to 2e-16'."),
    pub("fedsm.b1.honeycomb.flow.residual", "2e-16", "of the largest segment flow", "Largest flow residual at a node of the honeycomb network (the flows at a node not adding up to zero) over the largest segment flow, at 1.2 and 30 Hz";
        record = "refs/fedsm_notes.md", says = "power lost + power out to 2e-16; every segment dissipates; flow residual 2e-16", kind = :result,
        backing = :test, test = "pulsatile: power balance, passivity, the short-segment series, bad arguments",
        note = "Section 'pulsatile: power balance, passivity, the short-segment series, bad arguments' (line 2004). The second 2e-16 of the row. Its clause is on line 2011, the continuation of this assertion: h.power_out > 0 && h.imbalance < 1e-10. The test asserts only 1e-10, about 5e5 times looser than the published value, and nothing prints the residual (see discrepancies). imbalance is worst / qmax (src/pulsatile.jl:327). The claim between the two numbers, 'every segment dissipates', is asserted on this line as minimum(h.power) > -1e-12 * maximum(h.power)."),
    pub("fedsm.b1.power.timeaverage.tolerance", "1e-12", "relative error", "Bound on the relative error of the time-averaged power leaving through the outlets against |Q|^2 Re(Z) / 2 summed over the outlets (Z the terminal impedance)";
        record = "refs/fedsm_notes.md", says = "Time-averaged power of a harmonic is |Q|^2 Re(Z) / 2 | to 1e-12", kind = :result, backing = :test,
        test = "pulsatile: power balance, passivity, the short-segment series, bad arguments",
        note = "Section 'pulsatile: power balance, passivity, the short-segment series, bad arguments' (line 2004). The test agrees with the notes. It runs at 1.2 and 30 Hz (loop on line 2008) on the honeycomb, whose outlets end in the impedance 1e12 - 2e11im."),
    pub("fedsm.b1.power.timeaverage.half", "1/2", "factor", "Factor of the time average of a harmonic's power (the mean over a cycle is Re(P conj(Q)) / 2); one of the six things broken in the mutation check";
        record = "refs/fedsm_notes.md", says = "off-diagonal term, the sign of the wall's viscosity, the 1/2 of the time average, a truncated",
        kind = :external, backing = :test, test = "pulsatile: power balance, passivity, the short-segment series, bad arguments",
        note = "A theory factor, not computed. Section 'pulsatile: power balance, passivity, the short-segment series, bad arguments' (line 2004). The table states it as |Q|^2 Re(Z) / 2 (refs/fedsm_notes.md:93) and this assertion checks it to rtol = 1e-12 at 1.2 and 30 Hz. In the code it is half = omega == 0 ? 1.0 : 0.5 (src/pulsatile.jl:309)."),
    pub("fedsm.b1.mutation.versions", "six", "broken versions of the code", "Number of deliberately broken versions of the code tried in the mutation check of the new tests (word-form number)";
        record = "refs/fedsm_notes.md", says = "Mutation check: six deliberately broken versions (a series coefficient, the sign of the",
        kind = :setting, backing = :notes,
        note = "refs/fedsm_notes.md:95. Word-form number. Notes only: the repository holds no script, patch or log of the mutation check, and no other file mentions it. The parenthesis lists six items (lines 95-97): a series coefficient, the sign of the off-diagonal term, the sign of the wall's viscosity, the 1/2 of the time average, a truncated continued fraction, the short-line series."),
    pub("fedsm.b1.mutation.failed.fewest", "1", "new tests failed", "Fewest of the 43 new tests that any one of the six deliberately broken versions fails";
        record = "refs/fedsm_notes.md", says = "continued fraction, the short-line series) each fail between 1 and 10 of the new tests.",
        kind = :result, backing = :notes,
        note = "refs/fedsm_notes.md:97. Notes only: no script, log or saved output of the mutation check is in the repository, so the count cannot be re-derived without building the six broken versions again."),
    pub("fedsm.b1.mutation.failed.most", "10", "new tests failed", "Most of the 43 new tests that any one of the six deliberately broken versions fails";
        record = "refs/fedsm_notes.md", says = "continued fraction, the short-line series) each fail between 1 and 10 of the new tests.",
        kind = :result, backing = :notes,
        note = "refs/fedsm_notes.md:97. Notes only: no script, log or saved output of the mutation check is in the repository, so the count cannot be re-derived without building the six broken versions again."),
]
