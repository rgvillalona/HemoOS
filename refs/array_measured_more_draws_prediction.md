# The vessel array with the rat oxygen values and more draws: what is expected, written before the runs

This note was committed before any of the four runs below was made, and was written without any
output of `scripts/rule_in_array.jl` at these settings. The first output of each run is to be
reported whatever it says (CLAUDE.md).

## The four runs

    RUN A   julia --project=. scripts/rule_in_array.jl 140 0.7 160 measured
            writes results/step3_array_140_cv0.7_n160_measured.txt
    RUN B   julia --project=. scripts/rule_in_array.jl 180 0.7 88 measured
            writes results/step3_array_n88_measured.txt
    RUN C   julia --project=. scripts/rule_in_array.jl 220 0.7 88 measured
            writes results/step3_array_220_cv0.7_n88_measured.txt
    RUN D   julia --project=. scripts/rule_in_array.jl 240 0.7 88 measured
            writes results/step3_array_240_cv0.7_n88_measured.txt

**Why.** The necrosis table of the CMBE record (refs/cmbe_record.md) has a row for the default
oxygen values with more draws (160 at 140 um, 88 otherwise) and a row for the oxygen values measured
in a rat tumor with 16 draws. The two rows are not on the same draws. These four runs put the second
row on the draws of the first.

**What changes and what does not.** Nothing in the model changes. The draws are those of the saved
default-values runs with 160 and 88 draws: one seeded generator, 61 values per draw whatever the
array, and thresholds that do not see the oxygen values. The oxygen values are those of the saved
16-draw runs. And the first 16 draws of each run are the saved 16-draw run with the same spacing
and the same oxygen values, set for set, so 16 of the 160 or 88 draws are known already.

Each run is read against two saved outputs:

| run | same draws, default oxygen values | same oxygen values, 16 draws |
|---|---|---|
| A | expected/step3_array_140_cv0.7_n160.txt | expected/step3_array_140_cv0.7_measured.txt |
| B | expected/step3_array_n88.txt | expected/step3_array_measured.txt |
| C | expected/step3_array_220_cv0.7_n88.txt | expected/step3_array_220_cv0.7_measured.txt |
| D | expected/step3_array_240_cv0.7_n88.txt | expected/step3_array_240_cv0.7_measured.txt |

## What decides it

1. Every line of section 1 is identical to the saved line named there.
2. Every mean in the four tables of section 2 is within 1.0 (RUN A) or 0.6 (RUNs B, C and D) of
   the figure given there, and every range contains the range saved with 16 draws.
3. The lines of section 3 marked "firm" read as given.

Anything else is a miss. The rows that carry the test are those where the expected mean differs
from the 16-draw mean by more than the tolerance. The clearest:

| run | TF length, um | saved with 16 draws | expected |
|---|---|---|---|
| A | 350 | 34.5 | 32.7 |
| A | 400 | 42.7 | 41.2 |
| B | 250 | 29.4 | 32.7 |
| B | 500 | 70.5 | 73.5 |
| C | 250 | 56.3 | 58.4 |
| C | 500 | 81.4 | 83.2 |
| D | 250 | 64.8 | 66.5 |
| D | 500 | 84.7 | 86.2 |

## 1. Must be identical to a saved line

These come from the draws alone, or from the oxygen values with every vessel open. A difference in
any of them means the draws, the list of vessels or the oxygen values are not what the code says,
and everything below falls with it.

RUN A, as in `expected/step3_array_140_cv0.7_n160.txt`:
- `the 9760 shear rates drawn: mean 76.9 1/s, coefficient of variation 0.69, range 6.4 to 530.5 1/s`
- column "vessels blocked": 3.1 (0.0-15.8), 19.1 (0.0-42.1), 30.6 (10.5-57.9), 41.3 (15.8-73.7),
  50.9 (21.1-84.2), 58.0 (26.3-84.2), 70.7 (36.8-100.0), 79.4 (57.9-100.0)
- `distinct sets of blocked vessels produced by the rule: 1233`
- column "sets": 114, 105, 135, 145, 173, 176, 286, 99; and `(177 sets)` in the line below the table
- column "cases": 420, 970, 1696, 2225, 2427, 2047, 906

RUN A, as in `expected/step3_array_140_cv0.7_measured.txt`:
- `with no vessel blocked, 0.0% of the scored tissue is necrotic already (below 0.7 mmHg)`
- `with every vessel open, 9.3% of the tissue is hypoxic (below 7.0 mmHg)`

RUNs B, C and D, as in the three saved runs with 88 draws:
- `the 3256 shear rates drawn: mean 76.8 1/s, coefficient of variation 0.7, range 6.5 to 530.5 1/s`
- column "vessels blocked": 3.6 (0.0-15.8), 19.4 (0.0-36.8), 31.9 (10.5-57.9), 42.3 (15.8-73.7),
  52.1 (26.3-84.2), 58.9 (31.6-84.2), 71.7 (36.8-100.0), 80.0 (57.9-100.0)
- `distinct sets of blocked vessels produced by the rule: 654`
- column "sets": 47, 55, 72, 81, 87, 100, 158, 54; and `(96 sets)`
- column "cases": 226, 522, 935, 1173, 1346, 1147, 497

RUNs B, C and D, as in the three saved runs with the rat values and 16 draws:
- B: `with no vessel blocked, 0.0% of the scored tissue is necrotic already (below 0.7 mmHg)` and
  `with every vessel open, 82.7% of the tissue is hypoxic (below 7.0 mmHg)`
- C: 37.2% necrotic already, 52.0% hypoxic
- D: 50.4% necrotic already, 40.7% hypoxic

## 2. Tissue necrotic, % of scored tissue: mean over the draws (range)

"Draws" is the column "draws with any necrosis". In RUNs C and D it reads 88 of 88 in every row,
because tissue is necrotic there before any vessel clots.

RUN A, 140 um, 160 draws. A mean more than 1.0 from the figure is a miss.

| TF length, um | saved with 16 draws | expected with 160 draws | draws |
|---|---|---|---|
| 100 | 0.0 (0.0-0.0), 0 of 16 | 0.2 (0.0-2.9) | 12 to 62 of 160 |
| 200 | 4.5 (0.0-13.6), 12 of 16 | 5.6 (0.0-23.4) | 131 to 156 |
| 250 | 12.5 (0.0-35.0), 15 of 16 | 13.2 (0.0-42.4) | 157 to 159 |
| 300 | 23.0 (0.1-56.0), 16 of 16 | 22.6 (0.1-56.0) | 160 |
| 350 | 34.5 (8.2-71.2), 16 of 16 | 32.7 (5.5-71.2) | 160 |
| 400 | 42.7 (13.3-77.7), 16 of 16 | 41.2 (10.7-77.7) | 160 |
| 500 | 56.4 (18.2-88.0), 16 of 16 | 57.7 (18.2-96.6) | 160 |
| 600 | 70.0 (41.7-97.7), 16 of 16 | 69.9 (41.7-97.7) | 160 |

The lower figure of each count is a bound: it counts the draws in which a scored blocked vessel has
a blocked neighbour, and that lost tissue in every one of the 1009 such cases of the saved run. The
upper figure adds the later draws in which every scored blocked vessel has six open neighbours. The
saved run has 7, 3 and 1 such draws at 100, 200 and 250 um, and none of them lost tissue, so the
counts are expected at or just above the lower figure.

RUN B, 180 um, 88 draws. A mean more than 0.6 from the figure is a miss.

| TF length, um | saved with 16 draws | expected with 88 draws | draws |
|---|---|---|---|
| 100 | 3.3 (0.0-10.7), 12 of 16 | 3.6 (0.0-15.7) | 58 of 88 (47 at least) |
| 200 | 18.7 (0.2-37.7), 16 of 16 | 19.6 (0.2-37.7) | 88 |
| 250 | 29.4 (10.7-59.9), 16 of 16 | 32.7 (10.6-59.9) | 88 |
| 300 | 41.7 (15.9-75.6), 16 of 16 | 43.5 (15.9-75.6) | 88 |
| 350 | 52.2 (27.2-85.6), 16 of 16 | 53.7 (27.2-85.6) | 88 |
| 400 | 59.6 (33.0-86.1), 16 of 16 | 60.7 (33.0-86.1) | 88 |
| 500 | 70.5 (38.6-95.4), 16 of 16 | 73.5 (38.6-100.0) | 88 |
| 600 | 80.9 (60.5-100.0), 16 of 16 | 81.7 (59.5-100.0) | 88 |

At 100 um, 58 draws have a vessel blocked somewhere in the array and 47 of them have a scored
vessel blocked or are among the saved 16. The other 11 have only vessels of the outer ring blocked;
in the saved run each of the 5 such draws lost scored tissue.

RUN C, 220 um, 88 draws. A mean more than 0.6 from the figure is a miss.

| TF length, um | saved with 16 draws | expected with 88 draws |
|---|---|---|
| 100 | 39.4 (37.2-44.6) | 39.6 (37.2-47.7) |
| 200 | 49.6 (37.5-61.7) | 50.2 (37.5-61.7) |
| 250 | 56.3 (44.7-74.9) | 58.4 (44.5-74.9) |
| 300 | 63.9 (48.1-84.5) | 65.0 (48.1-84.5) |
| 350 | 70.2 (55.2-90.7) | 71.2 (55.2-90.7) |
| 400 | 74.7 (58.6-90.8) | 75.4 (58.6-90.8) |
| 500 | 81.4 (61.9-96.9) | 83.2 (61.9-100.0) |
| 600 | 87.8 (75.1-100.0) | 88.3 (74.7-100.0) |

RUN D, 240 um, 88 draws. A mean more than 0.6 from the figure is a miss.

| TF length, um | saved with 16 draws | expected with 88 draws |
|---|---|---|
| 100 | 52.1 (50.4-55.8) | 52.2 (50.4-58.3) |
| 200 | 59.7 (50.4-69.0) | 60.2 (50.4-69.0) |
| 250 | 64.8 (55.8-79.4) | 66.5 (55.8-79.4) |
| 300 | 70.7 (58.5-87.2) | 71.6 (58.5-87.2) |
| 350 | 75.8 (63.8-92.3) | 76.5 (63.8-92.3) |
| 400 | 79.4 (66.4-92.4) | 79.9 (66.4-92.4) |
| 500 | 84.7 (69.0-97.4) | 86.2 (69.0-100.0) |
| 600 | 89.9 (79.5-100.0) | 90.3 (79.4-100.0) |

**Ranges.** No printed range may be narrower than the one saved with 16 draws: those draws are in
the run. Where an expected end lies outside the saved one it comes from a later draw and is an
estimate, good to about 3 in RUN A and about 1 in RUNs B, C and D.

**Not estimated.** The column "tissue hypoxic", and the line that begins `map:`.

## 3. The other tables and lines

Necrosis against the share of vessels blocked, means of the eight rows ("0 to 10" up to
"80 to 100"), and the line for 9 or 10 of the 19 blocked. A mean more than 1.5 (RUN A) or 1.0
(RUNs B, C and D) from the figure is a miss.
- A: 0.1, 2.7, 7.9, 15.6, 25.6, 37.1, 57.0, 79.8; with 9 or 10 blocked (177 sets) 31.4% (21.2-41.9).
  Saved with 16 draws: 0.0, 1.8, 8.8, 15.7, 26.8, 38.3, 58.3, 81.2; 33.1% (23.6-41.9).
- B: 3.7, 13.5, 24.6, 34.9, 46.1, 56.9, 73.2, 88.5; (96 sets) 52.0% (47.9-55.6).
  Saved: 2.4, 13.3, 26.1, 35.1, 46.8, 56.4, 73.5, 90.1; 52.5% (48.7-55.0).
- C: 39.8, 46.3, 53.4, 59.8, 66.5, 73.1, 83.0, 92.6; (96 sets) 70.1% (67.7-71.9).
  Saved: 38.9, 46.3, 54.3, 59.8, 66.8, 72.7, 83.2, 93.6; 70.3% (68.2-71.8).
- D: 52.3, 57.2, 62.6, 67.5, 72.8, 78.0, 86.0, 93.8; (96 sets) 75.6% (74.0-76.9).
  Saved: 51.6, 57.1, 63.3, 67.5, 73.0, 77.7, 86.2, 94.7; 75.8% (74.2-76.8).

A blocked vessel's own territory, by the number of its blocked neighbours (0 to 6):
- A: the saved means, each within 1.5: 0.4, 27.5, 49.4, 67.3, 81.1, 92.3, 100.0. Necrosis in every
  case with 1 to 6 blocked neighbours, and in some of the 420 cases with none (12 of 47 when saved).
- B: the saved means, each within 0.3: 98.6, 99.3, 99.7, 99.9, 100.0, 100.0, 100.0. Necrosis in
  every case.
- C and D, firm: `100.0 (100.0-100.0)` in all seven rows, necrosis in every case. The most
  favourable case for a blocked vessel, every other vessel of the array open, is among the saved
  sets (three of them) and gave 100.0.

Necrosis in the territory of an open vessel:
- A, firm: `necrosis in the territory of an open vessel: in 0 of the 1233 distinct sets`. The
  farthest point of a territory is 80.8 um from its vessel, and one vessel alone supplies 87.9 um
  with these values (88.8 um on the grid, refs/aps_notes.md:714). The saved run found none in 127
  sets, 28 of which hold a scored open vessel with all six neighbours blocked.
- B: `in 653 of the 654 distinct sets`, every set but the one with no vessel blocked. Not firm: it
  holds if one blocked vessel anywhere always costs an open neighbour at least one cell, as it did
  in all 122 such sets of the saved run.
- C and D, firm: `in 654 of the 654 distinct sets`.

All four runs, firm:
- `at this spacing even a blocked vessel with six open neighbours loses tissue`
- `4 of 4 checks passed`

## 4. Said before the run, so that the result cannot be re-read afterwards

1. **How this was arrived at.** By `refs/array_measured_more_draws_working/estimate.jl`, which
   makes no oxygen solve; what it printed is beside it. It rebuilds the sets of blocked vessels
   from the script's generator and thresholds, and the rebuilt sets agree with all twelve saved
   outputs in the line about the shear rates, the column "vessels blocked", the number of sets, the
   sets per row and the cases per row. Section 1 is that rebuilding. For section 2 the necrosis of
   a set is taken as the mean over the 19 scored territories of T(k) for a blocked vessel and U(k)
   for an open one, k being how many of its six neighbours are blocked. T is the neighbour table of
   the saved 16-draw run. U is zero in RUN A; in RUNs B, C and D it is the share necrotic before
   any clot plus two terms in k and k squared fitted to the eight row means of the saved run. Draws
   1 to 16 are taken from the saved run and only draws 17 onward are estimated.
2. **How far the estimate can be trusted.** On the 16 draws it was taken from it returns the saved
   row means to within 0.2 (RUN A), 0.0, 0.1 and 0.0. Where the answer is known, the default oxygen
   values taken from 16 draws to 160 or 88, the same procedure is off by at most 2.7 at 140 um, 0.6
   at 180 um, 0.4 at 220 um and 0.3 at 240 um. It is poor at 140 um with the default values because
   a blocked vessel's fate there depends on more than its six neighbours, and it shows that on its
   own 16 draws too (2.7). With the rat values one vessel supplies less than any spacing used here,
   and the neighbour count carries nearly everything. The tolerances, 1.0 and 0.6, are set above
   the largest error of that test at 220 and 240 um (0.4), where the estimate returned its own 16
   draws about as well as it does here (0.2 and 0.1).
3. **One check that does not use the fit.** An open vessel with all six neighbours blocked should
   lose the part of its territory beyond its own reach: 11.8 to 13.6% at 180 um, 41.2 to 42.4% at
   220 um, 50.7 to 51.7% at 240 um (reach 88.8 or 87.9 um). The fitted U(6) is 13.1, 42.1 and 51.6%.
4. **What kind of test this is.** Not a blind forecast, and not a test of anything new in the
   model: the same solver and the same oxygen values on more draws, 16 of which are saved already.
   A miss in section 1 would point at the draws. A miss in section 2 would point at an effect that
   reaches beyond a vessel's six neighbours, or at a solve that differs between runs. If everything
   holds, the gain is a table on one set of draws, not a finding.
5. **The checks.** Two of the four do not see the oxygen values and passed in the saved runs with
   the same draws. The other two are numerics: every solve converges, and blocking more vessels
   never reduces necrosis.
6. **Time is not part of the prediction.** None of the saved runs with the rat values was timed.
   The default-values run with the draws of RUN A took 58.7 minutes on the Linux machine, one
   thread; the estimates in `test/regress_table.jl` for the draws of RUNs B, C and D are 27, 73 and
   47 minutes. A solve that does not converge stops after 200,000 sweeps and prints
   `FAIL  every oxygen solve converged`.
7. **Keep the first output.** The four file names are new, so a first run overwrites nothing. A
   second run replaces the files without warning, and `results/` is not tracked by git.

## 5. What the result may be used for

If it holds: the rat-values row of the necrosis table can be quoted on the same draws as the
default-values row, with ranges over 160 or 88 draws in place of 16. At a TF length of 350 um that
row is expected to read about 32.7, 53.7, 71.2 and 76.5% at 140, 180, 220 and 240 um, where the
16-draw runs gave 34.5, 52.2, 70.2 and 75.8%. The figures to quote are the ones the runs print.

It does not change what the row means. The oxygen values are from a rat carcinoma, not from human
tissue. At 220 and 240 um they leave 37.2 and 50.4% of the tissue necrotic before any vessel clots,
so those two columns say little about clotting. The array has no flow, so a clot does not change the
shear rate of its neighbours. It is a regular lattice, and nineteen vessels are scored.

If it misses: the output is reported as it is, and the reasoning above is wrong at the place the
miss names.
