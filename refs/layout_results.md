# Vessel layouts with the distances of glioblastoma tissue: what the two runs printed

`refs/layout_prediction.md` says what the two runs were expected to print. That note, the script
`scripts/rule_in_layout.jl` and the check `refs/layout_working/check_runs.py` were committed first
(commit d4e93c5) and were on GitHub from 22:31 UTC on 30 December 2026. The script was in the same
commits, the file that carried them to the author's machine was saved there in the minute of that
push, and a run takes minutes. So no output of a run existed when the note was on GitHub. The text
the two runs printed reached the session that wrote the note at 23:38 UTC, and the two tables of
cases at 00:55 UTC on 31 December. This note sets the first output of each run beside the
prediction. Every table below, and every figure in the text that comes from the runs, from the
forecast or from a check, is put in by `refs/layout_working/results_note.py` from the files named;
none of those is typed.

## In short

1. **Both runs printed what was written down.** All eight lines of section 1 of the prediction hold.
   `check_runs.py`, the check written before the runs, finds 1621 of 1621 items as expected in RUN 1
   and 1624 of 1624 in RUN 2. Every count that needs no oxygen is the forecast's. No necrotic or
   hypoxic share of the tissue is more than 0.19 points from the forecast, where 0.5 was allowed.
   Each run ends `10 of 10 checks passed`.
2. **One number that the check does not judge is 0.005 points past the margin a sentence of the
   prediction gives it.** It is the necrotic share of the tissue 80 to 120 um from a vessel in one
   layout of RUN 2. The second solver, run afterwards on the cells of the run, gives the run's
   number, so the difference is what the size of the cells changes (section 3).
3. **What was tested** is the oxygen solver of HemoOS on cells of 2 um against a second code for the
   same equations on cells of 4 um. The clotting rule was not tested, and nothing was compared with
   a tumour.
4. **What the runs say.** With every vessel open the layouts have 2.3% of their tissue necrotic and
   8.5% hypoxic with the default oxygen values, where the regular arrays of the abstract have none.
   At the mean share of clotted vessels counted in glioblastoma the rule adds 0.7 points of necrosis
   with the default values and 1.9 with the rat values. With half the vessels clotted 8.7% of the
   tissue is necrotic with the default values and 35.9% with the rat values.
5. **No number of the abstract changes.** What the result may be used for, and what it may not, was
   fixed in section 7 of the prediction. It is repeated in section 7 here with the numbers of the
   runs.

## 1. The runs

The author made the two runs on 30 December 2026 on the second machine (Windows, Julia 1.13.5), with
`-t 4`.

| run | command | oxygen values | report | last line |
|---|---|---|---|---|
| RUN 1 | `julia --project=. -t 4 scripts/rule_in_layout.jl` | default | `step3_layout.txt` | `10 of 10 checks passed` |
| RUN 2 | `julia --project=. -t 4 scripts/rule_in_layout.jl measured` | measured in a rat carcinoma | `step3_layout_measured.txt` | `10 of 10 checks passed` |

The reports are in `refs/layout_working/runs/` as the script writes them into `results/`. They were
cut out of the text of the two terminals. That text is the command, the report, and 14 lines that
the script prints in the terminal only: the number of threads, one line when the solves with every
vessel open are done, and one for each layout. The tables of cases, `step3_layout_cases.csv` and
`step3_layout_cases_measured.csv`, are beside the reports as the runs wrote them. A report and a
table of cases belong to one run: `forecast.py` prints Parts 2 to 4 from a table of cases alone, and
from each of the two tables it prints the 76 lines of its report, character for character
(`results_note.py` does this as it assembles the note).

A file in `results/` on the machine that made it can be set beside its copy here, and should give
`same: identical`:

    julia --project=. test/regress.jl compare results/step3_layout.txt refs/layout_working/runs/step3_layout.txt
    julia --project=. test/regress.jl compare results/step3_layout_measured.txt refs/layout_working/runs/step3_layout_measured.txt
    julia --project=. test/regress.jl compare results/step3_layout_cases.csv refs/layout_working/runs/step3_layout_cases.csv
    julia --project=. test/regress.jl compare results/step3_layout_cases_measured.csv refs/layout_working/runs/step3_layout_cases_measured.csv

Each run also wrote a table by TF length (`step3_layout*.csv`), its layouts
(`step3_layout_vessels*.csv`) and five figures. Those are on the machine that made the runs and were
not sent. So the vessels of the runs were not set beside `forecast/vessels.csv`, which section 2 of
the prediction also names. What depends on them is in the tables of cases: how many cells lie how
far from a vessel, and how many vessels the rule blocks. How long the runs took was not recorded.
The two reports are not rows of `test/regress_table.jl`.

## 2. Against the prediction

**The eight lines that decide it** (section 1 of the prediction). In a, b and h anything else is a
miss. In c to g a number more than 0.5 from the one written is a miss.

| | run | line of the report | written beforehand | printed | |
|---|---|---|---|---|---|
| a | both | Part 1, row "mean" | 72.6, 22.9, 12.3, 124.5, 39.6 | 72.6, 22.9, 12.3, 124.5, 39.6 | holds: the same |
| b | both | Part 3, "vessels blocked" at 150 and at 350 um | 10.7 (5.5-15.6) and 51.1 (41.8-60.4) | 10.7 (5.5-15.6) and 51.1 (41.8-60.4) | holds: the same |
| c | 1 | Part 2, row "all" | necrotic 2.3 (1.1-3.6), hypoxic 8.5 (4.7-11.5) | necrotic 2.3 (1.1-3.7), hypoxic 8.5 (4.7-11.5) | holds: at most 0.1 apart |
| d | 1 | Part 3 at 150 um: tissue necrotic; of it, added | 3.0 (1.1-4.5); 0.7 (0.0-1.1) | 3.0 (1.1-4.5); 0.7 (0.0-1.1) | holds: the same |
| e | 1 | Part 3 at 350 um: tissue necrotic; of it, added | 8.7 (3.5-12.1); 6.4 (2.4-9.6) | 8.7 (3.5-12.2); 6.4 (2.5-9.7) | holds: at most 0.1 apart |
| f | 2 | Part 2, row "all" | necrotic 17.1 (9.8-22.7), hypoxic 23.3 (19.7-26.7) | necrotic 17.1 (9.8-22.7), hypoxic 23.4 (19.8-26.9) | holds: at most 0.2 apart |
| g | 2 | Part 3 at 150 and at 350 um: tissue necrotic | 19.0 (10.4-25.1) and 35.8 (23.5-44.9) | 19.0 (10.4-25.2) and 35.9 (23.6-45.1) | holds: at most 0.2 apart |
| h | both | the last line | `10 of 10 checks passed` | `10 of 10 checks passed` | holds: the same |

All eight hold. In c to g the largest difference is 0.2 as printed, so the rounding of a printed
number decides none of them.

**The whole of it: `check_runs.py`.** It sets the table of cases of a run beside the forecast and
works from the counts of cells. What it printed is in `runs/check_runs_default.txt` and
`runs/check_runs_measured.txt`. Differences are in points, the largest of each kind.

| run | items | as expected | exact items that differ | necrotic share, a case | hypoxic share, a case | added by clotting, a case | a mean over the layouts | a distance class, all layouts together | where clotting kills |
|---|---|---|---|---|---|---|---|---|---|
| allowed | | | none | 0.5 | 0.5 | 0.5 | 0.5 | 1.0 | 2.5 |
| RUN 1 | 1621 | 1621 | 0 | 0.18 | 0.12 | 0.15 | 0.14 | 0.18 | 0.3 |
| RUN 2 | 1624 | 1624 | 0 | 0.19 | 0.17 | 0.15 | 0.14 | 0.41 | 0.3 |

The exact items are the ten columns of a table of cases that need no oxygen, in all 120 rows: the
vessels, those scored and those blocked, the scored cells, the cells farther than 80 um and than 120
um from an open vessel, and the tissue by its distance from a vessel. The other items are
percentages from the oxygen solve, set against the second solver on cells of 4 um. In RUN 1 the row
for a TF length of 100 um of the last table is not judged, as the prediction said: clotting adds 0.2
points of necrosis there.

**The reports as printed.** Before the tables of cases were at hand, the two reports were set beside
the forecast number by number (`report_beside_forecast.py`; what it printed is in
`runs/report_beside_forecast_default.txt` and `runs/report_beside_forecast_measured.txt`). Part 1
and the four thresholds of the rule stand in both reports line for line as in `layouts_julia.txt`.
Parts 2 to 4 have 583 numbers a run. With one decimal a printed difference can hide a tenth either
way, so a number is counted as held only if it holds whatever the rounding hid. Leaving aside the 72
numbers a run of section 3, all 508 that are judged in RUN 1 and all 511 in RUN 2 are held.

**Which way the differences go.** The prediction expected the runs a little above the forecast
rather than below it, because finer cells had given slightly more necrosis in all eight cases of the
trial (section 6, item 1). In RUN 1 the necrotic share of the tissue is above the forecast in 120 of
the 120 cases; the run less the forecast is +0.05 points on average, from +0.01 to +0.18. In RUN 2
the necrotic share of the tissue is above the forecast in 120 of the 120 cases; the run less the
forecast is +0.09 points on average, from +0.02 to +0.19. That is the way it was expected to go.

## 3. One number past the margin of its sentence

The table of Part 2 has six columns that `check_runs.py` does not judge: the necrotic and the
hypoxic share of the tissue within each distance class, layout by layout, 72 numbers a run. The
prediction gives them two margins. The sentence over the tables of its sections 3 and 4 allows every
number of those sections 0.5, the row of all layouts together 1.0 and the last table 2.5. Item 1 of
its section 6 gives 0.5 to the shares of the tissue, 1.0 to a share within a distance class and 2.5
to the last table. They are read here by the tighter of the two, 0.5.

| run | numbers | largest difference from the forecast | more than 0.5 | more than 1.0 |
|---|---|---|---|---|
| RUN 1 | 72 | 0.240 (layout 7, necrotic beyond 120 um) | 0 | 0 |
| RUN 2 | 72 | 0.505 (layout 9, necrotic 80 to 120 um) | 1 | 0 |

In RUN 1 none of the 72 is more than 0.240 from the forecast. In RUN 2 one is more than 0.5. With
every vessel open and the rat values, layout 9 has 35.158% of its tissue 80 to 120 um from a vessel
necrotic, 20707 of 58897 cells; the forecast gave 34.653%, 5078 of 14654 cells of 4 um. That is
0.505 points, 0.005 past the sentence. The other 71 are within 0.5, and all 72 are within the 1.0 of
section 6.

It was looked into afterwards (`after/`, solved on 30 December 2026 once the reports had been read):
the second solver with every vessel open on cells of 2 um, the cells of the run, for all 12 layouts
and both sets of oxygen values. On those cells it gives every count of cells of the two runs, in all
24 cases (`compare_cases.py`; what it printed is in `after/compare_default.txt` and
`after/compare_measured.txt`). So the two solvers do not disagree at this number. The 0.505 points
are what the size of the cells changes: the second solver alone moves by 0.505 there between cells
of 4 um and of 2 um. The trial had shown 0.36 for one layout in this class
(`trial/grid_effect.txt`), which left the share of a single layout little room under 0.5. That is
said after the fact and moves no margin.

By section 7 of the prediction an oxygen number that misses its tolerance is reported as it is. This
one is. No sentence of that section rests on these six columns: they use the shares of the tissue,
the rows of all layouts together and the last table, and those all hold.

## 4. What the runs printed

The full tables are in the two reports. These are the parts that section 7 rests on. Percentages are
of the scored tissue. A mean is over the 12 layouts, with the lowest and the highest layout in
brackets.

**Every vessel open** (Part 2). The six columns at the right are for all layouts together: of the
tissue in each distance class, the share that is necrotic and the share that is hypoxic.

| run | tissue necrotic, % | tissue hypoxic, % | necrotic: within 80 um | 80 to 120 um | beyond 120 um | hypoxic: within 80 um | 80 to 120 um | beyond 120 um |
|---|---|---|---|---|---|---|---|---|
| RUN 1 | 2.3 (1.1-3.7) | 8.5 (4.7-11.5) | 0.0 | 0.0 | 18.5 | 0.0 | 3.4 | 64.8 |
| RUN 2 | 17.1 (9.8-22.7) | 23.4 (19.8-26.9) | 0.0 | 42.1 | 99.9 | 22.3 | 57.8 | 0.1 |

**The rule applied to every vessel** (Part 3). The first four columns are the same in both runs. RUN
1, default oxygen values:

      TF length  threshold  expected share   vessels blocked        tissue necrotic        of it, added           tissue hypoxic
      um         1/s        below it, %      % of those scored      % of scored tissue     by clotting            %
      100        19.4       3.1              3.4 (1.2-6.1)          2.5 (1.1-3.9)          0.2 (0.0-0.5)          8.7 (4.8-11.6)
      150        28.2       10.1             10.7 (5.5-15.6)        3.0 (1.1-4.5)          0.7 (0.0-1.1)          9.2 (4.8-12.5)
      200        37.0       19.9             19.5 (11.5-23.3)       3.8 (1.3-6.3)          1.5 (0.2-2.9)          9.9 (5.2-13.6)
      250        45.6       30.4             30.6 (21.8-37.4)       4.9 (1.4-8.2)          2.6 (0.3-4.8)          11.3 (5.9-16.1)
      300        54.3       40.7             40.8 (35.8-48.9)       6.2 (2.1-8.9)          3.9 (1.0-5.5)          13.4 (8.7-18.7)
      350        63.0       49.9             51.1 (41.8-60.4)       8.7 (3.5-12.2)         6.4 (2.5-9.7)          16.0 (8.6-24.6)
      400        71.7       58.0             59.1 (49.3-64.3)       11.9 (4.9-17.4)        9.6 (3.9-14.4)         19.5 (13.9-27.5)
      500        88.8       70.6             71.5 (64.7-76.4)       20.6 (8.1-26.5)        18.3 (7.0-22.8)        25.0 (20.5-31.6)
      600        105.9      79.4             78.6 (73.1-84.1)       30.4 (16.5-39.2)       28.1 (15.5-35.5)       28.3 (25.2-31.5)

RUN 2, oxygen values measured in a rat carcinoma:

      TF length  threshold  expected share   vessels blocked        tissue necrotic        of it, added           tissue hypoxic
      um         1/s        below it, %      % of those scored      % of scored tissue     by clotting            %
      100        19.4       3.1              3.4 (1.2-6.1)          17.7 (10.2-23.5)       0.6 (0.0-1.4)          24.8 (21.6-28.3)
      150        28.2       10.1             10.7 (5.5-15.6)        19.0 (10.4-25.2)       1.9 (0.6-3.0)          27.3 (22.3-30.1)
      200        37.0       19.9             19.5 (11.5-23.3)       21.3 (11.8-28.3)       4.2 (2.0-6.1)          30.6 (24.6-34.8)
      250        45.6       30.4             30.6 (21.8-37.4)       25.1 (14.8-35.0)       8.0 (5.0-12.8)         34.3 (28.6-38.1)
      300        54.3       40.7             40.8 (35.8-48.9)       29.7 (21.8-39.4)       12.6 (9.8-19.4)        36.6 (32.7-40.6)
      350        63.0       49.9             51.1 (41.8-60.4)       35.9 (23.6-45.1)       18.8 (12.7-28.5)       37.4 (34.3-40.5)
      400        71.7       58.0             59.1 (49.3-64.3)       42.1 (30.1-51.7)       25.0 (19.3-32.0)       36.3 (32.5-39.9)
      500        88.8       70.6             71.5 (64.7-76.4)       55.3 (42.3-62.1)       38.2 (31.5-45.5)       31.4 (27.7-39.8)
      600        105.9      79.4             78.6 (73.1-84.1)       64.9 (52.7-71.7)       47.8 (41.5-52.1)       25.7 (21.2-34.6)

**Where the tissue killed by clotting lay** (Part 4), in % of it, by its distance from the nearest
vessel, all layouts together:

| TF length, um | RUN 1: within 80 um | 80 to 120 um | beyond 120 um | RUN 2: within 80 um | 80 to 120 um | beyond 120 um |
|---|---|---|---|---|---|---|
| 100 | 0.0 | 0.0 | 100.0 | 41.6 | 57.7 | 0.7 |
| 150 | 0.1 | 1.2 | 98.7 | 50.3 | 49.3 | 0.4 |
| 200 | 0.9 | 3.4 | 95.7 | 58.8 | 40.9 | 0.2 |
| 250 | 1.2 | 5.7 | 93.1 | 66.7 | 33.2 | 0.2 |
| 300 | 2.8 | 8.0 | 89.1 | 72.2 | 27.7 | 0.1 |
| 350 | 13.1 | 12.7 | 74.2 | 76.7 | 23.2 | 0.1 |
| 400 | 25.3 | 14.6 | 60.2 | 80.3 | 19.7 | 0.1 |
| 500 | 41.9 | 17.1 | 41.1 | 85.4 | 14.6 | 0.0 |
| 600 | 52.8 | 16.7 | 30.6 | 87.6 | 12.4 | 0.0 |

## 5. The readings fixed before the runs, with the numbers of the runs

Section 6 of the prediction fixed how the output would be read. The numbers there were the
forecast's. These are the runs'.

1. **Tissue short of oxygen, beside three markers** (item 2). According to PubMed, Mayer et al. give
   the share of the tumour area positive for three markers of hypoxia in 11 glioblastomas, gross
   necrosis left out: GLUT-1 8.7% (0.5 to 15.9), CA IX 3.3% (0.4 to 11.3), HIF-1 alpha 1.3% (0.1 to
   4.9). With every vessel open the hypoxic share of the layouts is 8.5% with the default values:
   inside the range of GLUT-1 and of CA IX and above that of HIF-1 alpha, as forecast. With the rat
   values it is 23.4%, above all three, as forecast. This sets sizes side by side. It is not a test
   of the clotting rule, which plays no part in it, and not a match level for level: the oxygen
   level at which each marker appears was not looked up.
2. **The share of vessels with a clot** (item 3). According to PubMed, Prayson et al. counted
   thrombi in 1.1 to 42.9% of the vessels, mean 10.7%, in the 66 of 96 resected glioblastomas that
   had any, and found no correlation between that count and the necrotic share of the tumour. The
   row for a TF length of 150 um, where the rule blocks 10.7% of the scored vessels, stands for the
   mean, and the rows from 100 to 300 um (3.4 to 40.8%) for the range. Clotting adds 0.7 points of
   necrosis at 150 um and 0.2 to 3.9 over the range with the default values, and 1.9 and 0.6 to 12.6
   with the rat values. (With the rat values the runs have 1.9 and 0.6 to 12.6 where the forecast
   had 1.9 and 0.6 to 12.5.) So the sentence of the prediction stands with the numbers of the runs:
   in this model the counted shares of clotted vessels move necrosis by less than 4 points with the
   default values and by less than 13 with the rat values. That is in line with a count that found
   no correlation. It does not explain that count.
3. **The checks** (item 4). All ten passed in both runs.
4. **Twelve layouts** (item 5). Lowest and highest are the spread between 12 random layouts with the
   same settings. They are not a range over tumours. At 600 um RUN 1 has 16.5% of the tissue
   necrotic in layout 9 and 39.2% in layout 1.
5. **The maps.** RUN 1 drew layout 2 and RUN 2 layout 4, the two the prediction named.

## 6. What kind of test this was

The one the prediction names (section 6, item 1): a test of the oxygen solver of HemoOS, on cells of
2 um, against a second code written from the same equations and run on cells of 4 um. The layouts,
the vessels the rule blocks and every distance were fixed before the runs and came out the same. The
forecast was known, so the runs could confirm it or miss it, and they confirmed it. It was not a
test of the clotting rule, of the oxygen values, or of whether tissue with these distances behaves
as the model does. Nothing here was compared with necrosis or clots seen in a tumour.

## 7. What may be said, and what may not

Section 7 of the prediction allows the sentences below if its section 2 holds and its sections 3 and
4 hold within their tolerances. Section 2 holds in every item that was sent (the vessels files were
not, section 1). Of sections 3 and 4, everything the check judges holds, and one number outside the
check is 0.005 points past the tighter of its two margins (section 3). The sentences are used with
that said beside them.

- Layouts of vessels with the three distances of glioblastoma tissue can be built, and they need
  vessel-free gaps: vessels placed at random do not have the distances.
- With every vessel open such a layout already has tissue short of oxygen in its gaps: 2.3% necrotic
  and 8.5% hypoxic with the default values, where the regular arrays of the abstract have none. The
  necrotic tissue lies farther than 120 um from any vessel.
- At the mean share of clotted vessels counted in glioblastoma (the row for 150 um) the rule adds
  0.7 points of necrosis with the default values and 1.9 with the rat values.
- With the default values 98.7% of that lies farther than 120 um from any vessel, at the edge of
  tissue already short of oxygen: at that share a clotted vessel does not kill the tissue around it.
  With the rat values 99.9% of the tissue farther than 120 um is necrotic before any clot, and what
  clotting adds lies nearer the vessels: 50.3% of it within 80 um.
- With half the vessels clotted, the case of the abstract, 8.7% of the tissue is necrotic with the
  default values and 35.9% with the rat values. The regular arrays give 1.4% at a spacing of 140 um
  and 39.9% at 240 um with the default values, 32.9% and 76.5% with the rat values.
- With the rat oxygen values the layouts have more tissue short of oxygen with every vessel open,
  23.4% hypoxic and 17.1% necrotic, than any of the 11 tumours showed with any marker (15.9% at
  most).

It may not be used as a prediction for a tumour or a patient, or as a test passed against tissue.
The layouts were made to have the three distances, the fourth is not matched, and the readings of
section 5 above were known before the runs. It explains no pathology finding. It changes no number
of the abstract. Everything in section 5 of the prediction stands beside every sentence above: the
spread of the distance between vessels is not matched, a section shows only the vessels that cross
it, a clot here changes the flow of no other vessel, and a vessel in which coagulation starts is
treated as blocked.

## 8. What weakens it

1. **The forecast was made first and was known.** A run that agrees with a second code says that the
   two codes solve the same equations the same way. It says nothing about the equations.
2. **The gaps are a choice.** Five discs of radius 260 um were taken because they give the three
   distances. Other shapes or numbers of gaps with the same three distances were not tried. They
   could leave another share of the tissue short of oxygen.
3. **Twelve layouts.** With half the vessels clotted the necrotic share runs from 3.5 to 12.2%
   between layouts with the default values and from 23.6 to 45.1% with the rat values.
4. **The two sets of oxygen values give very different answers:** 2.3% and 17.1% of the tissue
   necrotic before any clot. Which is nearer a glioblastoma is not settled here.
5. **What section 5 of the prediction lists,** above all that a vessel in which coagulation starts
   is treated as blocked.
6. **Not checked:** the vessels files of the runs (section 1), and the second solver on the cells of
   the run for the cases with clots.

## 9. For the abstract and the poster

No number of the abstract changes: its array study is as it was. The first figure of the poster,
necrosis against the share of vessels clotted, takes its line for the layouts from the two tables of
cases (`scripts/poster_figures.jl`, `refs/poster_working/`). The title of its second figure is the
first sentence of the list in section 7. Shown anywhere, the layouts go with the sentence that they
were built to have the three distances.

## 10. Check it

From `refs/layout_working/`:

    python3 -I -B check_runs.py runs/step3_layout_cases.csv forecast/geometry_2um.csv forecast/default_*.csv
    python3 -I -B check_runs.py runs/step3_layout_cases_measured.csv forecast/geometry_2um.csv forecast/measured_*.csv
    python3 -I -B report_beside_forecast.py runs/step3_layout.txt forecast/forecast_default.txt layouts_julia.txt
    python3 -I -B report_beside_forecast.py runs/step3_layout_measured.txt forecast/forecast_measured.txt layouts_julia.txt
    python3 -I -B compare_cases.py runs/step3_layout_cases.csv after/open_2um_default.csv
    python3 -I -B compare_cases.py runs/step3_layout_cases_measured.csv after/open_2um_measured.csv
    python3 -I -B results_note.py check

The first two should end `1621 of 1621 items as expected` and `1624 of 1624 items as expected`. The
last assembles this note and its paragraph in `refs/cmbe_record.md` again from the files and says
whether they are as they stand. None of these commands needs numpy; in this folder only `layout.py`,
`geometry_cases.py` and `oxygen.py` do.

## 11. Sources

According to PubMed:

- Mayer A, Schneider F, Vaupel P, Sommer C, Schmidberger H. Differential expression of HIF-1 in
  glioblastoma multiforme and anaplastic astrocytoma. Int J Oncol 2012;41(4):1260-1270. PMID
  22825389. https://doi.org/10.3892/ijo.2012.1555
- Prayson NF, Angelov L, Prayson RA. Microscopic thrombi in glioblastoma multiforme do not predict
  the development of deep venous thrombosis. Ann Diagn Pathol 2009;13(5):291-296. PMID 19751904.
  https://doi.org/10.1016/j.anndiagpath.2009.05.002

Figure 5 of Mayer et al. and its legend were read from Europe PMC (PMC3583842), as recorded in
`refs/tissue_geometry_result.md`; their table II is quoted as in `refs/tissue_side_by_side.md`. Of
Prayson et al. only the abstract was read. The oxygen values are those of `refs/step3_notes.md`
(default) and of `refs/aps_notes.md`, section 4 (rat carcinoma).
