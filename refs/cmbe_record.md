# CMBE 2027 record: the abstract as submitted, its figures, its methods, and how each number is reproduced

The one-vessel side of HemoOS (steps 1 to 4, with step 3's vessel arrays). Submitted in November
2026; methods written 1 December 2026 (three pages, kept by the author with the submission). A poster
is planned for early January 2027. Author and affiliation lines are left out of this file on purpose.

## Title and abstract as submitted

A simple rule for when tissue factor starts clotting under flow: toward glioblastoma digital twins

Necrosis, a poor prognostic sign in glioblastoma, is thought to form where tumor-cell tissue factor (TF)
triggers clots that block vessels. Tumor-growth models, to my knowledge, omit clotting chemistry;
simulating it costs seconds per vessel. I sought a rule fast enough for whole-tumor digital twins: given
shear rate and TF-exposing length, does clotting start, and does necrosis follow?

I modeled plasma flowing over a TF patch that releases thrombin, faster once thrombin is present. One
parameter was fitted to Shen et al.'s (2008) flow data for a 200 um patch. I applied the rule to a model
vessel array with shear rates around the human melanoma mean (Fisher et al., 2016), treated clotted
vessels as blocked, and computed tissue oxygen.

Clotting starts when wall shear rate (1/s) is below about 0.14 times TF-exposing length (um); 0.18 in
20 um vessels. At 100 and 300 um the model gives 15 and 41 1/s; a published model, 12 and 42.5
(Bouchnita et al., 2023). The threshold patch at 40 1/s is 290 um; Shen et al. measured about 400. In the
array, 350 um of exposed TF clots half the vessels; necrosis averages 4% of tissue at 140 um spacing,
40% at 240 um.

Checking a million vessels takes milliseconds: twins could compute, not assume, clotting onset. In the
model, necrosis follows clotting mainly where vessels are sparse. Limits: clotting onset is equated with
blockage and low oxygen with necrosis; platelets are absent; the model fails no-flow experiments
(Kastrup et al., 2006).

## The three figures

1. "200 um TF patch": steady thrombin at the wall against wall shear rate (2 to 70 1/s, log axes). It
   jumps from about 18 nM to about 0.2 nM between 28 and 32 1/s; the 2 nM line (K) and Shen et al.'s
   "on" (5 1/s) and "off" (40 1/s) are marked.
2. "Threshold rises with patch length": the model's threshold (14.6, 28.0, 41.4, 54.5 1/s at 100 to
   400 um) with the published model's (12, 27.5, 42.5 at 100 to 300 um) and Shen et al.'s points
   (initiates at 5 1/s and none at 40 1/s for 200 um; at threshold, 40 1/s, for about 400 um).
3. (a) "Clotted where shear rate is below 63 1/s": oxygen in one drawn array with clotted vessels
   crossed, open vessels as dots, the 7 mmHg contour and the necrotic area grey.
   (b) "Necrosis after clotting depends on vessel spacing": necrotic share against the share of vessels
   clotted, for 140, 180, 220 and 240 um apart, under the upper limit.

## What the methods say about the necrosis numbers (read before reusing them; re-run in the last section)

Necrotic share of the scored tissue with 350 um of TF (%):

| Vessel spacing (um) | 140 | 180 | 220 | 240 |
| --- | --- | --- | --- | --- |
| Mean of 16 draws (the abstract) | 3.7 | 15.1 | 32.5 | 39.7 |
| Mean of more draws (160 at 140 um, 88 otherwise) | 1.4 | 12.3 | 32.0 | 39.9 |
| Oxygen values measured in a rat tumor, 16 draws | 35 | 52 | 70 | 76 |

The 4% at 140 um rests on 16 draws, two of them unusually clotted; 160 draws give 1.4%. The 40% at
240 um does not move. With oxygen values measured in a rat tumor (26 mmHg next to flowing vessels,
10.7 mmHg/s; Dewhirst 1992, 1994) one vessel supplies only 88 um, and 37% and 50% of the tissue is
necrotic at 220 and 240 um with no clot at all. The abstract's 4% and 40% illustrate one, probably
favorable, set of oxygen values; they are not estimates for a tumor. A poster must say so.

Other limits stated in the methods: the abstract's thresholds are about 3 to 6% high (finer grids
give 27.5 and 27.2 1/s for the fitted 28); clotting onset is treated as blockage (a first fibrin model
closes 27% to 68% of such vessels); platelets are absent (in platelet-rich plasma Shen's 200 um patch
clots up to about 60 to 70 1/s); the model fails without flow (Kastrup 2006); the array is not a flow
network (the APS work is); nothing was compared with glioblastoma tissue. Shen et al. had already
proposed that the ratio of patch length to shear rate decides onset, and Bouchnita et al. (2023)
already built a fast stand-in (a neural network); Bouchnita's numbers come from a model tuned to the
same experiment, so agreeing with them is not a test against data.

## How each number is reproduced (commands in RUN_ON_YOUR_MACHINE.md)

| Number in the abstract | Script | Saved output |
| --- | --- | --- |
| 14.6, 28.0 (fitted), 41.4 1/s; 290 um at 40 1/s; the comparison with Bouchnita and Shen | scripts/cross_check.jl | expected/step2_cross_check.txt |
| 0.14 and 0.18 1/s per um | scripts/step2.jl, notes in refs/step2_notes.md | refs/step2_notes.md |
| 63.0 1/s at 350 um; 50.7% of vessels clotted; necrosis 3.7% (140 um) and 39.7% (240 um) | scripts/rule_in_array.jl 140, 240 | expected/step3_array_140_cv0.7.txt, expected/step3_array_240_cv0.7.txt |
| Figures 2 and 3 | scripts/abstract_figure.jl, scripts/array_figure.jl | figures/ (not kept in the package) |

Reproduced on 13 December 2026 (Julia 1.10.4, Linux), after the FEDSM build 1 changes: `cross_check.jl`,
`rule_in_array.jl 140` and `rule_in_array.jl 240` wrote files byte-identical to the three saved outputs
above. The steady solvers' change (one viscosity per segment allowed) was also checked bit for bit:
flows and pressures of both solvers on nine networks, and the clot cascades on them, are identical to the
APS version's.

## References cited (with DOIs, as in the methods)

- Shen F, Kastrup CJ, Liu Y, Ismagilov RF. Arterioscler Thromb Vasc Biol 2008;28:2035-2041. doi:10.1161/ATVBAHA.108.173930
- Kastrup CJ, Runyon MK, Shen F, Ismagilov RF. Proc Natl Acad Sci USA 2006;103:15747-15752. doi:10.1073/pnas.0605560103
- Fisher DT et al. Nat Commun 2016;7:10684. doi:10.1038/ncomms10684
- Bouchnita A et al. Axioms 2023;12:873. doi:10.3390/axioms12090873 (values in its Section 3.1)
- Bouchnita A et al. PLoS One 2020;15:e0235392. doi:10.1371/journal.pone.0235392 (Figure 2 caption)
- Beltrami E, Jesty J. Math Biosci 2001;172:1-13. doi:10.1016/S0025-5564(01)00064-5
- Brat DJ et al. Cancer Res 2004;64:920-927. doi:10.1158/0008-5472.CAN-03-2073
- Danforth CM et al. PLoS One 2012;7:e30385. doi:10.1371/journal.pone.0030385
- Dewhirst MW et al. Radiat Res 1992;130:171-182 (PMID 1574573); Cancer Res 1994;54:3333-3336 (PMID 8012945)
- Echeverria-Ferrero M et al. arXiv:2512.12859 (2025). doi:10.48550/arXiv.2512.12859
- Grote J, Susskind R, Vaupel P. Pflugers Arch 1977;372:37-42. doi:10.1007/BF00582204
- Hockin MF et al. J Biol Chem 2002;277:18322-18333. doi:10.1074/jbc.M201173200
- Krogh A. J Physiol 1919;52:409-415. doi:10.1113/jphysiol.1919.sp001839
- Leveque A. Annales des Mines 1928;13:201-299, 305-362, 381-415.
- Martinez-Gonzalez A et al. Bull Math Biol 2012;74:2875-2896. doi:10.1007/s11538-012-9786-1
- Rong Y et al. J Neuropathol Exp Neurol 2006;65:529-539. doi:10.1097/00005072-200606000-00001

## Added after the submission: the commands for the necrosis table, its rows run again, six more runs, and two mapped networks

Nothing in this section was in the abstract or in the methods of 1 December 2026. It is kept apart so
that the sections above read as they did when they were written; the only change made to them is the
pointer to this section in the heading over the necrosis table. The numbers of this section have no
rows in `test/published.jl`.

### The command for each row (added 24 December 2026)

Until now the second and third rows had no command in the repository: `rule_in_array.jl` fixed the
draw count at 16 and always used the default oxygen values. It now takes both, so every number in
the necrosis table comes from one line (the script uses one core; where it was written, 16 draws at
140 um took about 11 min, and the cost grows with the draws):

| Row | Command |
| --- | --- |
| Mean of 16 draws (the abstract) | `julia --project=. scripts/rule_in_array.jl 140` (and 180, 220, 240) |
| Mean of more draws | `julia --project=. scripts/rule_in_array.jl 140 0.7 160` ; `... 180 0.7 88`, `... 220 0.7 88`, `... 240 0.7 88` |
| Oxygen values measured in a rat tumor | `julia --project=. scripts/rule_in_array.jl 140 0.7 16 measured` (and 180, 220, 240) |

The draws come from a fixed seed, 61 values per draw taken one draw after another, so asking for
more draws EXTENDS the sample: draws 1 to 16 of the 160-draw run are the same draws as the 16-draw
run. The two unusually clotted draws are still in the 160, they are simply outweighed.

Three statements inside the script are checked only with the default oxygen values, because they
are claims about that case: that there is no necrosis while every vessel is open, that necrosis
appears only in the territory of a blocked vessel, and that a blocked vessel whose six neighbours
are all open loses no tissue. The measured values (26 mmHg, 10.7 mmHg/s) break each of them at some
spacing used here, so with them the script reports what happened instead of passing or failing
(the first two since 26 December 2026; before that the 180, 220 and 240 um runs would have printed
FAIL).

With the measured values and every vessel open, the share of the scored tissue that is necrotic is
0.0% at 140 and 180 um, 37.2% at 220 um and 50.4% at 240 um (one oxygen solve each, 26 December
2026; the script prints this share at the top of a measured run). The third row of the table is a
total that contains it: set against the 70% and 76% of that row, more than half is there before
any vessel clots.

### The rows run on a second machine (26 and 27 December 2026)

The author ran the commands above, all but those of the first row at 180 and 220 um, on a second
machine (Windows, Julia 1.13.5; the reproduction of 13 December 2026 reported above was made with
Julia 1.10.4 on Linux). Each run was made once, by hand; the script uses one core, and up to four
ran at the same time. Necrotic share of the scored
tissue with 350 um of TF: the mean over the draws and, in brackets, the smallest and largest draw (%):

| Spacing of the vessels (um) | 140 | 180 | 220 | 240 |
| --- | --- | --- | --- | --- |
| 16 draws | 3.7 (0.0-22.0) | not run again | not run again | 39.7 (14.3-75.0) |
| More draws (160 at 140 um, 88 otherwise) | 1.4 (0.0-24.1) | 12.3 (0.0-48.2) | 32.0 (7.4-68.6) | 39.9 (14.3-75.0) |
| Draws with any necrosis, of the more draws | 46 of 160 | 87 of 88 | 88 of 88 | 88 of 88 |
| Measured oxygen values, 16 draws | 34.5 (8.2-71.2) | 52.2 (27.2-85.6) | 70.2 (55.2-90.7) | 75.8 (63.8-92.3) |
| Measured oxygen values, every vessel open | 0.0 | 0.0 | 37.2 | 50.4 |

What was written down before the runs: the second and third rows of the methods' table, which have
been in this file since its first version (13 December 2026), and the shares with every vessel open,
which were put in the subsection above on 26 December 2026, before the runs with the measured values.

What each run was compared with (the commits are named as they have been since 28 December 2026,
when they were issued again with the author's name on them; no file, date or title changed):

- 16 draws at 140 and 240 um (26 December, commit a26bc58): the same, character for character, as
  `expected/step3_array_140_cv0.7.txt` and `expected/step3_array_240_cv0.7.txt` (`test/regress.jl
  compare`). The runs at 180 and 220 um were not made again.
- More draws (26 and 27 December, commit bb58396): the four means are the second row of the methods'
  table to the digit. The 160-draw output is byte-identical to one written on 17 December 2026 with
  Julia 1.10.4 on Linux by the script as it was then, changed only to take the draw count and to name
  its files after it (59 minutes, alone on a four-core machine). For the three 88-draw runs the
  repository held no earlier output, so each of those rests on this one run.
- Measured oxygen values (26 December, commit bb58396): the four means round to the third row of the
  methods' table. That row is in whole per cent and the 34.5 printed at 140 um is itself rounded to
  one decimal, so the output does not say whether 34 or 35 is the nearer whole number. The shares
  with every vessel open are the ones written down before the runs.

What the outputs add to the methods:

- With more draws the mean falls at the two closer spacings (3.7 to 1.4 at 140 um, 15.1 to 12.3 at
  180 um) and moves by about half a point or less at the two wider ones (32.5 to 32.0, 39.7 to 39.9).
  At every spacing the range of the 16 draws lies inside the range of the longer run. At 140 um
  necrosis appears in 46 of the 160 draws; at 220 and 240 um it appears in every draw.
- The measured values change the oxygen and not the clotting: the share of the inner vessels blocked
  at 350 um is 50.7% in the four outputs with the measured values, as in the four 16-draw outputs
  with the default values. The third row of the methods' table differs from the first by the oxygen
  values alone.
- With the measured values, tissue in the territory of an open vessel is necrotic in 0 of the 127
  distinct sets of blocked vessels at 140 um, in 122 of the 123 at 180 um and in all 123 at 220 and
  240 um. That is why the script reports this count with those values and does not check it.
- Every output ends with its checks passed (`7 of 7` at 140 and 180 um and `6 of 6` at 220 and 240 um
  with the default values, `4 of 4` with the measured values) and none prints FAIL.

The eight outputs with more draws and with the measured values are saved as they were written on the
second machine: `expected/step3_array_140_cv0.7_n160.txt`, `expected/step3_array_n88.txt`,
`expected/step3_array_220_cv0.7_n88.txt`, `expected/step3_array_240_cv0.7_n88.txt`,
`expected/step3_array_140_cv0.7_measured.txt`, `expected/step3_array_measured.txt`,
`expected/step3_array_220_cv0.7_measured.txt` and `expected/step3_array_240_cv0.7_measured.txt`.
Only the first has been written on two machines. A later run is compared with these copies by
`julia --project=. test/regress.jl check` followed by those eight names without `expected/` and
`.txt` (the whole line is in `RUN_ON_YOUR_MACHINE.md`).

### Six more runs on the second machine (27 and 28 December 2026)

The author ran six more commands on the second machine (Windows, Julia 1.13.5), each once, by hand:
the array at 78 um with both sets of oxygen values, and the measured oxygen values on the draws of
the more-draws row. What each output was expected to print was written down first, and that note was
committed and pushed before the runs it is about: `refs/array_78um_prediction.md` (commit 3210c9c)
and `refs/array_measured_more_draws_prediction.md` (commit 1e0a707). Neither note is a blind
forecast, and each says how it was arrived at.

| Arguments of `scripts/rule_in_array.jl` | Saved output |
| --- | --- |
| `78 0.7 160` | `expected/step3_array_78_cv0.7_n160.txt` |
| `78 0.7 16 measured` | `expected/step3_array_78_cv0.7_measured.txt` |
| `140 0.7 160 measured` | `expected/step3_array_140_cv0.7_n160_measured.txt` |
| `180 0.7 88 measured` | `expected/step3_array_n88_measured.txt` |
| `220 0.7 88 measured` | `expected/step3_array_220_cv0.7_n88_measured.txt` |
| `240 0.7 88 measured` | `expected/step3_array_240_cv0.7_n88_measured.txt` |

**The array at 78 um.** In the abstract's arrays the vessels are 140 to 240 um apart. According to
PubMed, Yoshii and Sugiyama (Cancer Res 1988; 48: 2938-41, PMID 3359450,
https://pubmed.ncbi.nlm.nih.gov/3359450/) measured a mean intercapillary distance of 77.8 um in the
proliferating area of gliomas of all grades. That is from the abstract; the paper has not been read.
The array is the 61-vessel one used at 140 um and the draws are the same, so the same vessels are
blocked, set for set, as in the saved 140 um run with the same number of draws, and only the
distance between the vessels changes. Necrotic share of the scored tissue: the mean over the draws,
in brackets the smallest and largest draw, then the number of draws with any necrosis (%):

| TF length (um) | 78 um, default values, 160 draws | 140 um, the same draws (saved) | 78 um, measured values, 16 draws | 140 um, the same draws (saved) |
| --- | --- | --- | --- | --- |
| 100 | 0.0 (0.0-0.0), 0 of 160 | 0.0 (0.0-0.0), 0 of 160 | 0.0 (0.0-0.0), 0 of 16 | 0.0 (0.0-0.0), 0 of 16 |
| 200 | 0.0 (0.0-0.0), 0 of 160 | 0.0 (0.0-0.0), 0 of 160 | 0.0 (0.0-0.0), 0 of 16 | 4.5 (0.0-13.6), 12 of 16 |
| 250 | 0.0 (0.0-0.0), 0 of 160 | 0.0 (0.0-2.1), 3 of 160 | 0.0 (0.0-0.0), 0 of 16 | 12.5 (0.0-35.0), 15 of 16 |
| 300 | 0.0 (0.0-0.0), 0 of 160 | 0.2 (0.0-9.4), 13 of 160 | 0.0 (0.0-0.0), 0 of 16 | 23.0 (0.1-56.0), 16 of 16 |
| 350 | 0.0 (0.0-0.0), 0 of 160 | 1.4 (0.0-24.1), 46 of 160 | 0.8 (0.0-7.3), 3 of 16 | 34.5 (8.2-71.2), 16 of 16 |
| 400 | 0.0 (0.0-0.0), 0 of 160 | 4.0 (0.0-44.9), 88 of 160 | 3.4 (0.0-34.9), 3 of 16 | 42.7 (13.3-77.7), 16 of 16 |
| 500 | 0.1 (0.0-13.9), 4 of 160 | 15.9 (0.0-77.1), 153 of 160 | 8.6 (0.0-36.6), 12 of 16 | 56.4 (18.2-88.0), 16 of 16 |
| 600 | 0.7 (0.0-24.0), 17 of 160 | 31.7 (0.7-86.1), 160 of 160 | 22.8 (0.0-78.1), 15 of 16 | 70.0 (41.7-97.7), 16 of 16 |

- With 350 um of TF about half of the scored vessels are blocked (50.9% and 50.7% on average). With
  the default oxygen values none of the 160 draws shows necrosis there; with the measured values 3
  of the 16 do, and the mean is 0.8%.
- With 9 or 10 of the 19 scored vessels blocked the outputs print 0.0% (0.0-0.0) with the default
  values (177 sets) and 0.3% (0.0-5.2) with the measured ones (17 sets). The same sets gave
  0.6% (0.0-12.0) and 33.1% (23.6-41.9) at 140 um.
- A blocked vessel's own territory shows no necrosis in any case with fewer than 6 blocked
  neighbours (default values) or fewer than 4 (measured values).
- With the measured values and every vessel open, 0.0% of the tissue is necrotic and 0.0% hypoxic;
  at 140 um 9.3% is hypoxic.
- The outputs end `7 of 7 checks passed` and `4 of 4 checks passed`, and neither prints FAIL.

Set against the note item by item (`refs/array_78um_working/check_runs.py`; what it printed is
beside it): 63 items, among them the five lines the note said would decide it, every line it
required to be identical to the 140 um outputs and every range it gave. None misses. One sentence of
the note's last section is looser than its own tables: it calls the necrotic share with half the
vessels blocked zero, and with the measured values the output prints 0.3%, which is inside the range
the note gave for that line (0.0 to 0.5).

What these two runs do not show, as the note said beforehand. The spacing is for proliferating
tumor of all grades, not for glioblastoma alone and not for tissue beside necrosis. By the note's
estimate the sets that show necrosis with the default values have most of the buffer blocked too, so
the edge of the array matters there, and the note did not offer those entries as results about
tissue. The run with the measured values has 16 draws. The array has no flow, so a clot does not
change the shear rate of its neighbours. Neither set of oxygen values is human.

**The measured oxygen values on the draws of the more-draws row.** In the methods' table the row
with the measured values rests on 16 draws and the row above it on 160 or 88, so the two were not on
the same draws. These four runs put the measured values on the draws of the row above. Necrotic
share of the scored tissue with 350 um of TF: the mean over the draws and, in brackets, the smallest
and largest draw (%):

| Spacing of the vessels (um) | 140 | 180 | 220 | 240 |
| --- | --- | --- | --- | --- |
| Measured oxygen values, more draws (160 at 140 um, 88 otherwise) | 32.9 (5.3-71.2) | 53.7 (27.2-85.6) | 71.2 (55.2-90.7) | 76.5 (63.8-92.3) |
| The mean the note expected | 32.7 | 53.7 | 71.2 | 76.5 |
| Draws with any necrosis | 160 of 160 | 88 of 88 | 88 of 88 | 88 of 88 |
| Measured oxygen values, 16 draws (from the subsection above) | 34.5 (8.2-71.2) | 52.2 (27.2-85.6) | 70.2 (55.2-90.7) | 75.8 (63.8-92.3) |
| Default oxygen values, the same draws (from the subsection above) | 1.4 (0.0-24.1) | 12.3 (0.0-48.2) | 32.0 (7.4-68.6) | 39.9 (14.3-75.0) |
| Measured oxygen values, every vessel open | 0.0 | 0.0 | 37.2 | 50.4 |

Set against the note item by item (`refs/array_measured_more_draws_working/check_runs.py`; what it
printed is beside it): every line it required to be identical to a saved line is; every mean of its
tables is within the tolerance it set (over the eight TF lengths the largest difference is 0.4 at
140 um, where 1.0 was allowed, and 0.1 at each of the other spacings, where 0.6 was allowed); every
printed range contains the range of the 16 draws; and the lines it called firm read as given.
Nothing misses.

What the outputs add:

- With more draws the mean with the measured values moves by -1.6, +1.5, +1.0 and +0.7 points (at
  140, 180, 220 and 240 um, as printed). The row can now be quoted on the same draws as the row
  above it: 32.9, 53.7, 71.2 and 76.5%.
- On these draws the two rows differ by the oxygen values alone: the share of the scored vessels
  blocked at 350 um is 50.9% with 160 draws and 52.1% with 88, with either set of oxygen values.
- Necrosis in the territory of an open vessel: in 0 of the 1233 distinct sets at 140 um, in 653 of
  the 654 at 180 um and in all 654 at 220 and 240 um.
- Every output ends `4 of 4 checks passed` and none prints FAIL.

What they do not change: the oxygen values are those of a rat carcinoma, and at 220 and 240 um
37.2% and 50.4% of the scored tissue is necrotic before any vessel clots, so those two columns say
little about clotting.

The six outputs are saved in `expected/` under the names in the table at the head of this
subsection. Each copy is the text its run printed, and the script writes those same lines to its
file. None has been written on another machine, so each rests on one run. A later run is compared
with these copies by `julia --project=. test/regress.jl check` followed by the six names without
`expected/` and `.txt` (the whole line is in `RUN_ON_YOUR_MACHINE.md`).

### The rule on two mapped tumor networks, in three dimensions (28 December 2026)

Among the limits the methods state is that the array is not a flow network. On 28 December 2026 the
author ran the same rule and the same oxygen equations on two networks that were mapped in living
tumors, in three dimensions, with the flows that come with the maps (`scripts/rule_in_network3d.jl`,
four runs on the second machine). These runs are not part of the abstract and change none of its
numbers. What they were expected to print was committed and pushed before the runs
(`refs/network3d_prediction.md`, commit 05e72fe). `refs/network3d_results.md` sets what they
printed beside that note: all 1524 items hold.

With 350 um of TF the abstract's rule closes 9 (14.8%) of the 61 vessels of the one network and
43 (14.6%) of the 295 of the other at the flows as written, where the array closes about half of its
vessels (50.7%) by construction. The tissue left necrotic there runs from 0.0% to 89.1% of the
box with the network, the flow level and the oxygen values. Neither network is a glioblastoma: one
is a rat mammary carcinoma and the other a human squamous carcinoma grown in a mouse. The limits of
these runs are in the two notes.

### The same two networks at the shear rate of the abstract's array (29 December 2026)

On 28 December neither network was looked at near the shear rate the abstract assumes: the array's
shear rates are drawn around 77 1/s. On 29 December 2026 the author ran the script four more times
with `median=77`, which multiplies every flow of a network file by the one number that puts the
median wall shear rate of its vessels at 77 1/s. These runs too are not part of the abstract and
change none of its numbers. What they were expected to print was committed and pushed before the
runs (`refs/network3d_median_prediction.md`, commit 29ea16d). `refs/network3d_median_results.md`
sets what they printed beside that note: all 836 items hold.

With 350 um of TF the abstract's rule closes 22 (36.1%) of the 61 vessels of the one network and 117
(39.7%) of the 295 of the other, and the clots leave 14 and 69 more without blood. The tissue left
necrotic is 3.5% and 3.6% of the box with the default oxygen values and 34.2% and 30.9% with the rat
values. That the two networks read alike with 350 um is not agreement between them: with 300 um of
TF they read 2.9% and 0.0% with the default values and 30.8% and 11.5% with the rat values, and with
400 um 6.4% and 17.3%, and 47.8% and 50.9%. Nor is 350 um here the abstract's case of half the
vessels clotted: half is passed between 400 and 500 um of TF, where the second network has 17.3% and
53.7% of its tissue necrotic with the default values and 50.9% and 74.2% with the rat values. In
that network most of the loss comes with the vessels the clots leave without blood, which the array
does not have. The first network's rows from 500 um read 100% for a reason that lies in its file.
The limits of these runs are in the two notes.

### The model's sizes beside human glioblastoma tissue (29 December 2026)

The abstract's limits say that nothing was compared with glioblastoma tissue. On 29 December 2026
published measurements in human glioblastoma were set beside figures the model had already
produced (`refs/tissue_side_by_side.md`). Nothing was run for it and no number of the abstract
changes. It is a comparison of sizes after the fact, not a test. Three things in it bear on the
abstract. Its arrays, 140 to 240 um apart, have 58.9 to 20.0 vessels per mm^2, inside the 11 to
127 counted in three tumours. Its scenario of half the vessels clotted is above the largest share
counted in living tumour, 42.9% (mean 10.7%; both from an abstract). With 10 to 20% of the vessels
blocked the same runs give no necrosis at 140 um and 6.2% at 240 um. And its 60 mmHg at the wall
of a vessel is above what was found beside most vessels in two of three tumours. That note also
fixes, before the look, how the geometry of the arrays will be compared with a published figure.

The look was made the same day, after that note was pushed (`refs/tissue_geometry_result.md`).
By the rule the abstract's arrays are like glioblastoma tissue in part: the tissue falls inside
their range in one measure of three. Going by the line in each box for 11 glioblastomas (Mayer
et al. 2012, figure 5), the mean distance between capillaries is that of a regular array 119 um
apart, closer-set than the abstract's 140 to 240 um. The share of the area more than 80 um from
a vessel is that of an array 194 um apart, inside. The share more than 120 um from a vessel is
that of an array 264 um apart, wider-set. No regular array is all three; tissue has crowded and
empty places and a regular array has neither. Of the arrays that were run the one 180 um apart
is nearest. This compares the geometry that is put in. It does not test the clotting rule, the
oxygen values or the necrosis, and no number of the abstract changes.

### The fibrin model against a flow experiment (29 December 2026)

The abstract's limits say that clotting onset is equated with blockage. Step 4 is the model's
attempt to go beyond that: a fibrin gel that may or may not close the vessel. On 29 December
2026 its fibrin part was run at the twelve conditions of a published flow experiment (Neeves,
Illing and Diamond 2010), with nothing fitted. The rule by which the run would be read was
committed and pushed before the run (`refs/fibrin_experiment_prediction.md`, commit f4177f2), and
`refs/fibrin_experiment_results.md` sets the first run beside it. By that rule the fibrin part
does not agree with the experiment: it has a gel at all 4 conditions where the experiment had
one and also at 5 of the 8 where it had none, and it blocks a channel after 3.9 s where the
experiment took 2 to 3 minutes. Which channels block at the highest release (4 of 4) and the
trend with thrombin and with flow (17 of 17 neighbouring pairs) hold. No number of the abstract
changes, because none uses the fibrin part. What changes is what may be shown from step 4: its
bracket of 27% to 68% of started vessels closing rests on a gel rule that this experiment does
not support, and must be shown with that.

### The same experiment with fibrin forming ten times more slowly (30 December 2026)

The step 4 note had worked out one other case on 15 November, from clinical clotting times:
fibrin that forms ten times more slowly. After the first run pointed to it, that case was run
at the same twelve conditions. This is a calibration and not a test, and it was written down as
one before the run (`refs/fibrin_slower_prediction.md`, commit 81a5d4a, pushed before the run).
`refs/fibrin_slower_results.md` sets the run beside it. The report came out as written
beforehand, line for line. With the slower rate the model's gel and no gel are the experiment's
at 11 of the 12 conditions: 4 of 4 where the experiment had a gel, 7 of 8 where it had none. It
is still wrong about time and about blocking: blocked after 21.3 s where the experiment took 2
to 3 minutes, and open at 50 1/s where the experiment's channel was blocked. One of the eleven
readings is 4.3% short of a gel where the computed channel ends. Shown anywhere, this goes with
the first result: the model as built does not agree. For the abstract it means that its stated
limit stays a limit. In the case this experiment goes with, fibrin alone does not close a
vessel of ordinary length at the model's own thrombin release, so the step from the start of
clotting to a blocked vessel is still an assumption. No number of the abstract changes.

### The rule on vessel layouts with the distances of glioblastoma tissue (30 December 2026)

The abstract's arrays are regular, and no regular array has the three vessel distances read from
sections of glioblastoma (`refs/tissue_geometry_result.md`). `scripts/rule_in_layout.jl` builds 12
random layouts of vessels that have all three, by leaving vessel-free gaps, and applies the rule to
every vessel, once with the default oxygen values and once with those measured in a rat carcinoma.
What the two runs would print was forecast with a second solver on cells twice the size, and the
forecast was committed and pushed before the runs (`refs/layout_prediction.md`, commit d4e93c5).
`refs/layout_results.md` sets the first output of each run beside it. Both came out as written: 1621
of 1621 and 1624 of 1624 items of the check written beforehand, with no necrotic or hypoxic share of
the tissue more than 0.19 points from the forecast where 0.5 was allowed. One number that the check
does not judge is 0.005 points past the margin a sentence of the prediction gives it; the second
solver on the cells of the run gives the run's number there. With every vessel open the layouts
already have 2.3% of their tissue necrotic and 8.5% hypoxic with the default values, where the
regular arrays have none, and 17.1% and 23.4% with the rat values. The mean share of clotted vessels
counted in glioblastoma is 10.7% (Prayson et al. 2009, read as an abstract). In the row that blocks
10.7% of the vessels the rule adds 0.7 points of necrosis with the default values and 1.9 with the
rat values. With half the vessels clotted, the case of the abstract, 8.7% of the tissue is necrotic
with the default values and 35.9% with the rat values; the regular arrays give 1.4% at a spacing of
140 um and 39.9% at 240 um with the default values, 32.9% and 76.5% with the rat values. What the
runs tested is the oxygen solver against a second code. They did not test the clotting rule, and
nothing was compared with necrosis or clots seen in a tumour: the layouts were made to have the
three distances, and a vessel in which coagulation starts is still treated as blocked. This may not
be used as a prediction for a tumour or a patient. No number of the abstract changes.

### The clotting rule against two published flow experiments (1 January 2027)

The rule of step 2 ties a TF length to a shear rate in every later result, and it had been set
beside one flow experiment only, through excerpts of the paper. On 1 January 2027 that paper and a
second one were read in full and the rule was scored against both. How each condition would be
scored, and what would count as agreement, was committed and pushed before either paper was opened
(`refs/rule_experiments_prediction.md`, commit d0b6d6b). `refs/rule_experiments_results.md` gives
the first scoring. No simulation was run for it. In the plasma experiment that the rule was fitted
to (Shen et al. 2008) the mark is "agrees in part". The rule calls all 11 clear conditions that
the fit does not build in, 4 of them at patch lengths that the fit does not touch. It is a factor
of 1.40 from the one threshold that the paper gives for another patch length, about 400 um at 40
1/s where the rule has 286 um: the miss that the abstract states. In the same paper platelet-rich
plasma clots on the 200 um patch up to 70 1/s and not at 80 1/s, which is 2.5 to 2.9 times the
rule's 28 1/s, and the rule is right at 5 of 9 conditions there. That is the methods' limit
"platelets are absent", now with its size. Whole blood was run at two shear rates, too few to
mark. In the second experiment (Onasoga-Jarvis et al. 2014), from another laboratory and with the
TF content given, the mark is "does not agree". On spots of TF-coated beads clotting started at
shear rates up to 84 times higher than 0.14 L, and the rule is right at 6 of 17 conditions. The
directions hold (0 of 48 pairs broken). The threshold rises faster than in proportion to the size
of the spot (a power above 1.93), and much less steeply with the TF content than the model's 3/2
power (between 0.31 and 0.69). On that paper's smooth TF spots the rule's call is right at 3 of 3,
with fibrin as the only sign.

What this changes is what the rule may be called. Its constant 0.14 belongs to the smooth patches
of one laboratory, in plasma without platelets. A TF length quoted with a result is the rule's
length for that case; with platelets the one patch that was run would make it 2.5 to 2.9 times
shorter, and in plasma the experiment needs 1.1 to 1.4 times the rule's length where it was
measured. The model's conversion of a TF content into a TF length is not supported by either
experiment and should not be used. What it does not change: the clotted vessels and the necrosis
of every run belong to a threshold in 1/s and do not depend on the rule's constant or on its
power. A fit of the rule to these experiments would be a calibration with its own note, and none
was made. This is not a test in a vessel or in a tumour. No number of the abstract changes.
