# Vessel layouts with the distances of glioblastoma tissue: what the two runs printed

`refs/layout_prediction.md` says what the two runs were expected to print. That note, the script `scripts/rule_in_layout.jl` and the check `refs/layout_working/check_runs.py` were committed first (commit d4e93c5) and were on GitHub from 22:31 UTC on 30 December 2026. The script was in the same commits, the file that carried them to the author's machine was saved there in the minute of that push, and a run takes minutes. So no output of a run existed when the note was on GitHub. The text the two runs printed reached the session that wrote the note at 23:38 UTC, and the two tables of cases at {{cases_arrived}}. This note sets the first output of each run beside the prediction. Every table below, and every figure in the text that comes from the runs, from the forecast or from a check, is put in by `refs/layout_working/results_note.py` from the files named; none of those is typed.

## In short

1. **Both runs printed what was written down.** All eight lines of section 1 of the prediction hold. `check_runs.py`, the check written before the runs, finds {{items_1}} of {{items_1}} items as expected in RUN 1 and {{items_2}} of {{items_2}} in RUN 2. Every count that needs no oxygen is the forecast's. No necrotic or hypoxic share of the tissue is more than {{worst_share}} points from the forecast, where 0.5 was allowed. Each run ends `10 of 10 checks passed`.
2. **One number that the check does not judge is {{edge_over}} points past the margin a sentence of the prediction gives it.** It is the necrotic share of the tissue 80 to 120 um from a vessel in one layout of RUN 2. The second solver, run afterwards on the cells of the run, gives the run's number, so the difference is what the size of the cells changes (section 3).
3. **What was tested** is the oxygen solver of HemoOS on cells of 2 um against a second code for the same equations on cells of 4 um. The clotting rule was not tested, and nothing was compared with a tumour.
4. **What the runs say.** With every vessel open the layouts have {{open_nec_1}}% of their tissue necrotic and {{open_hyp_1}}% hypoxic with the default oxygen values, where the regular arrays of the abstract have none. At the mean share of clotted vessels counted in glioblastoma the rule adds {{add150_1}} points of necrosis with the default values and {{add150_2}} with the rat values. With half the vessels clotted {{nec350_1}}% of the tissue is necrotic with the default values and {{nec350_2}}% with the rat values.
5. **No number of the abstract changes.** What the result may be used for, and what it may not, was fixed in section 7 of the prediction. It is repeated in section 7 here with the numbers of the runs.

## 1. The runs

The author made the two runs on 30 December 2026 on the second machine (Windows, Julia 1.13.5), with `-t 4`.

{{table_runs}}

The reports are in `refs/layout_working/runs/` as the script writes them into `results/`. They were cut out of the text of the two terminals. That text is the command, the report, and 14 lines that the script prints in the terminal only: the number of threads, one line when the solves with every vessel open are done, and one for each layout. The tables of cases, `step3_layout_cases.csv` and `step3_layout_cases_measured.csv`, are beside the reports as the runs wrote them. A report and a table of cases belong to one run: `forecast.py` prints Parts 2 to 4 from a table of cases alone, and from each of the two tables it prints the {{tie_lines}} lines of its report, character for character (`results_note.py` does this as it assembles the note).

A file in `results/` on the machine that made it can be set beside its copy here, and should give `same: identical`:

    julia --project=. test/regress.jl compare results/step3_layout.txt refs/layout_working/runs/step3_layout.txt
    julia --project=. test/regress.jl compare results/step3_layout_measured.txt refs/layout_working/runs/step3_layout_measured.txt
    julia --project=. test/regress.jl compare results/step3_layout_cases.csv refs/layout_working/runs/step3_layout_cases.csv
    julia --project=. test/regress.jl compare results/step3_layout_cases_measured.csv refs/layout_working/runs/step3_layout_cases_measured.csv

Each run also wrote a table by TF length (`step3_layout*.csv`), its layouts (`step3_layout_vessels*.csv`) and five figures. Those are on the machine that made the runs and were not sent. So the vessels of the runs were not set beside `forecast/vessels.csv`, which section 2 of the prediction also names. What depends on them is in the tables of cases: how many cells lie how far from a vessel, and how many vessels the rule blocks. How long the runs took was not recorded. The two reports are not rows of `test/regress_table.jl`.

## 2. Against the prediction

**The eight lines that decide it** (section 1 of the prediction). In a, b and h anything else is a miss. In c to g a number more than 0.5 from the one written is a miss.

{{table_eight}}

All eight hold. In c to g the largest difference is {{eight_worst}} as printed, so the rounding of a printed number decides none of them.

**The whole of it: `check_runs.py`.** It sets the table of cases of a run beside the forecast and works from the counts of cells. What it printed is in `runs/check_runs_default.txt` and `runs/check_runs_measured.txt`. Differences are in points, the largest of each kind.

{{table_check}}

The exact items are the ten columns of a table of cases that need no oxygen, in all 120 rows: the vessels, those scored and those blocked, the scored cells, the cells farther than 80 um and than 120 um from an open vessel, and the tissue by its distance from a vessel. The other items are percentages from the oxygen solve, set against the second solver on cells of 4 um. In RUN 1 the row for a TF length of 100 um of the last table is not judged, as the prediction said: clotting adds {{add100_1}} points of necrosis there.

**The reports as printed.** Before the tables of cases were at hand, the two reports were set beside the forecast number by number (`report_beside_forecast.py`; what it printed is in `runs/report_beside_forecast_default.txt` and `runs/report_beside_forecast_measured.txt`). Part 1 and the four thresholds of the rule stand in both reports line for line as in `layouts_julia.txt`. Parts 2 to 4 have {{rbf_total}} numbers a run. With one decimal a printed difference can hide a tenth either way, so a number is counted as held only if it holds whatever the rounding hid. Leaving aside the 72 numbers a run of section 3, all {{rbf_held_1}} that are judged in RUN 1 and all {{rbf_held_2}} in RUN 2 are held.

**Which way the differences go.** The prediction expected the runs a little above the forecast rather than below it, because finer cells had given slightly more necrosis in all eight cases of the trial (section 6, item 1). {{direction}}

## 3. One number past the margin of its sentence

The table of Part 2 has six columns that `check_runs.py` does not judge: the necrotic and the hypoxic share of the tissue within each distance class, layout by layout, 72 numbers a run. The prediction gives them two margins. The sentence over the tables of its sections 3 and 4 allows every number of those sections 0.5, the row of all layouts together 1.0 and the last table 2.5. Item 1 of its section 6 gives 0.5 to the shares of the tissue, 1.0 to a share within a distance class and 2.5 to the last table. They are read here by the tighter of the two, 0.5.

{{table_classes}}

{{edge_paragraph}}

It was looked into afterwards (`after/`, solved on 30 December 2026 once the reports had been read): the second solver with every vessel open on cells of 2 um, the cells of the run, for all 12 layouts and both sets of oxygen values. {{fine_sentence}} So the two solvers do not disagree at this number. The {{edge_diff}} points are what the size of the cells changes: the second solver alone moves by {{edge_fine_diff}} there between cells of 4 um and of 2 um. The trial had shown {{trial_class}} for one layout in this class (`trial/grid_effect.txt`), which left the share of a single layout little room under 0.5. That is said after the fact and moves no margin.

By section 7 of the prediction an oxygen number that misses its tolerance is reported as it is. This one is. No sentence of that section rests on these six columns: they use the shares of the tissue, the rows of all layouts together and the last table, and those all hold.

## 4. What the runs printed

The full tables are in the two reports. These are the parts that section 7 rests on. Percentages are of the scored tissue. A mean is over the 12 layouts, with the lowest and the highest layout in brackets.

**Every vessel open** (Part 2). The six columns at the right are for all layouts together: of the tissue in each distance class, the share that is necrotic and the share that is hypoxic.

{{table_open}}

**The rule applied to every vessel** (Part 3). The first four columns are the same in both runs. RUN 1, default oxygen values:

{{block_part3_1}}

RUN 2, oxygen values measured in a rat carcinoma:

{{block_part3_2}}

**Where the tissue killed by clotting lay** (Part 4), in % of it, by its distance from the nearest vessel, all layouts together:

{{table_where}}

## 5. The readings fixed before the runs, with the numbers of the runs

Section 6 of the prediction fixed how the output would be read. The numbers there were the forecast's. These are the runs'.

1. **Tissue short of oxygen, beside three markers** (item 2). According to PubMed, Mayer et al. give the share of the tumour area positive for three markers of hypoxia in 11 glioblastomas, gross necrosis left out: GLUT-1 8.7% (0.5 to 15.9), CA IX 3.3% (0.4 to 11.3), HIF-1 alpha 1.3% (0.1 to 4.9). With every vessel open the hypoxic share of the layouts is {{open_hyp_1}}% with the default values: inside the range of GLUT-1 and of CA IX and above that of HIF-1 alpha, as forecast. With the rat values it is {{open_hyp_2}}%, above all three, as forecast. This sets sizes side by side. It is not a test of the clotting rule, which plays no part in it, and not a match level for level: the oxygen level at which each marker appears was not looked up.
2. **The share of vessels with a clot** (item 3). According to PubMed, Prayson et al. counted thrombi in 1.1 to 42.9% of the vessels, mean 10.7%, in the 66 of 96 resected glioblastomas that had any, and found no correlation between that count and the necrotic share of the tumour. The row for a TF length of 150 um, where the rule blocks {{blocked150}}% of the scored vessels, stands for the mean, and the rows from 100 to 300 um ({{blocked100}} to {{blocked300}}%) for the range. Clotting adds {{add150_1}} points of necrosis at 150 um and {{add100_1}} to {{add300_1}} over the range with the default values, and {{add150_2}} and {{add100_2}} to {{add300_2}} with the rat values. {{range_note}} So the sentence of the prediction stands with the numbers of the runs: in this model the counted shares of clotted vessels move necrosis by less than 4 points with the default values and by less than 13 with the rat values. That is in line with a count that found no correlation. It does not explain that count.
3. **The checks** (item 4). All ten passed in both runs.
4. **Twelve layouts** (item 5). Lowest and highest are the spread between 12 random layouts with the same settings. They are not a range over tumours. At 600 um RUN 1 has {{low600}}% of the tissue necrotic in layout {{low600_p}} and {{high600}}% in layout {{high600_p}}.
5. **The maps.** RUN 1 drew layout {{map_1}} and RUN 2 layout {{map_2}}, the two the prediction named.

## 6. What kind of test this was

The one the prediction names (section 6, item 1): a test of the oxygen solver of HemoOS, on cells of 2 um, against a second code written from the same equations and run on cells of 4 um. The layouts, the vessels the rule blocks and every distance were fixed before the runs and came out the same. The forecast was known, so the runs could confirm it or miss it, and they confirmed it. It was not a test of the clotting rule, of the oxygen values, or of whether tissue with these distances behaves as the model does. Nothing here was compared with necrosis or clots seen in a tumour.

## 7. What may be said, and what may not

Section 7 of the prediction allows the sentences below if its section 2 holds and its sections 3 and 4 hold within their tolerances. Section 2 holds in every item that was sent (the vessels files were not, section 1). Of sections 3 and 4, everything the check judges holds, and one number outside the check is {{edge_over}} points past the tighter of its two margins (section 3). The sentences are used with that said beside them.

- Layouts of vessels with the three distances of glioblastoma tissue can be built, and they need vessel-free gaps: vessels placed at random do not have the distances.
- With every vessel open such a layout already has tissue short of oxygen in its gaps: {{open_nec_1}}% necrotic and {{open_hyp_1}}% hypoxic with the default values, where the regular arrays of the abstract have none. The necrotic tissue lies farther than 120 um from any vessel.
- At the mean share of clotted vessels counted in glioblastoma (the row for 150 um) the rule adds {{add150_1}} points of necrosis with the default values and {{add150_2}} with the rat values.
- With the default values {{where150_far_1}}% of that lies farther than 120 um from any vessel, at the edge of tissue already short of oxygen: at that share a clotted vessel does not kill the tissue around it. With the rat values {{open_far_nec_2}}% of the tissue farther than 120 um is necrotic before any clot, and what clotting adds lies nearer the vessels: {{where150_near_2}}% of it within 80 um.
- With half the vessels clotted, the case of the abstract, {{nec350_1}}% of the tissue is necrotic with the default values and {{nec350_2}}% with the rat values. The regular arrays give 1.4% at a spacing of 140 um and 39.9% at 240 um with the default values, 32.9% and 76.5% with the rat values.
- With the rat oxygen values the layouts have more tissue short of oxygen with every vessel open, {{open_hyp_2}}% hypoxic and {{open_nec_2}}% necrotic, than any of the 11 tumours showed with any marker (15.9% at most).

It may not be used as a prediction for a tumour or a patient, or as a test passed against tissue. The layouts were made to have the three distances, the fourth is not matched, and the readings of section 5 above were known before the runs. It explains no pathology finding. It changes no number of the abstract. Everything in section 5 of the prediction stands beside every sentence above: the spread of the distance between vessels is not matched, a section shows only the vessels that cross it, a clot here changes the flow of no other vessel, and a vessel in which coagulation starts is treated as blocked.

## 8. What weakens it

1. **The forecast was made first and was known.** A run that agrees with a second code says that the two codes solve the same equations the same way. It says nothing about the equations.
2. **The gaps are a choice.** Five discs of radius 260 um were taken because they give the three distances. Other shapes or numbers of gaps with the same three distances were not tried. They could leave another share of the tissue short of oxygen.
3. **Twelve layouts.** With half the vessels clotted the necrotic share runs from {{nec350_lo_1}} to {{nec350_hi_1}}% between layouts with the default values and from {{nec350_lo_2}} to {{nec350_hi_2}}% with the rat values.
4. **The two sets of oxygen values give very different answers:** {{open_nec_1}}% and {{open_nec_2}}% of the tissue necrotic before any clot. Which is nearer a glioblastoma is not settled here.
5. **What section 5 of the prediction lists,** above all that a vessel in which coagulation starts is treated as blocked.
6. **Not checked:** the vessels files of the runs (section 1), and the second solver on the cells of the run for the cases with clots.

## 9. For the abstract and the poster

No number of the abstract changes: its array study is as it was. The first figure of the poster, necrosis against the share of vessels clotted, takes its line for the layouts from the two tables of cases (`scripts/poster_figures.jl`, `refs/poster_working/`). The title of its second figure is the first sentence of the list in section 7. Shown anywhere, the layouts go with the sentence that they were built to have the three distances.

## 10. Check it

From `refs/layout_working/`:

    python3 -I -B check_runs.py runs/step3_layout_cases.csv forecast/geometry_2um.csv forecast/default_*.csv
    python3 -I -B check_runs.py runs/step3_layout_cases_measured.csv forecast/geometry_2um.csv forecast/measured_*.csv
    python3 -I -B report_beside_forecast.py runs/step3_layout.txt forecast/forecast_default.txt layouts_julia.txt
    python3 -I -B report_beside_forecast.py runs/step3_layout_measured.txt forecast/forecast_measured.txt layouts_julia.txt
    python3 -I -B compare_cases.py runs/step3_layout_cases.csv after/open_2um_default.csv
    python3 -I -B compare_cases.py runs/step3_layout_cases_measured.csv after/open_2um_measured.csv
    python3 -I -B results_note.py check

The first two should end `{{items_1}} of {{items_1}} items as expected` and `{{items_2}} of {{items_2}} items as expected`. The last assembles this note and its paragraph in `refs/cmbe_record.md` again from the files and says whether they are as they stand. None of these commands needs numpy; in this folder only `layout.py`, `geometry_cases.py` and `oxygen.py` do.

## 11. Sources

According to PubMed:

- Mayer A, Schneider F, Vaupel P, Sommer C, Schmidberger H. Differential expression of HIF-1 in glioblastoma multiforme and anaplastic astrocytoma. Int J Oncol 2012;41(4):1260-1270. PMID 22825389. https://doi.org/10.3892/ijo.2012.1555
- Prayson NF, Angelov L, Prayson RA. Microscopic thrombi in glioblastoma multiforme do not predict the development of deep venous thrombosis. Ann Diagn Pathol 2009;13(5):291-296. PMID 19751904. https://doi.org/10.1016/j.anndiagpath.2009.05.002

Figure 5 of Mayer et al. and its legend were read from Europe PMC (PMC3583842), as recorded in `refs/tissue_geometry_result.md`; their table II is quoted as in `refs/tissue_side_by_side.md`. Of Prayson et al. only the abstract was read. The oxygen values are those of `refs/step3_notes.md` (default) and of `refs/aps_notes.md`, section 4 (rat carcinoma).
