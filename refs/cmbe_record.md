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

## Added after the submission: the commands for the necrosis table, and its rows run again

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
