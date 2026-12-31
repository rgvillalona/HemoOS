# Working material for refs/layout_prediction.md and refs/layout_results.md

Kept so that the prediction and the result can be traced. None of this is part of HemoOS: the
package does not read these files, and the Python here does not read the package. One script
reads from here: `scripts/poster_figures.jl`, which only draws. The Python needs numpy and
nothing else. Run it from this folder with `python3 -I -B`.

## The layouts, built twice

| File | What it is |
|---|---|
| `layout.py` | The layouts of `scripts/rule_in_layout.jl`, built a second time in Python from the same stream of numbers, and the distances of Mayer et al. on them. |
| `layouts_python.txt` | What `python3 -I -B layout.py geometry 12` prints: the 12 layouts of the run on cells of 2 um. |
| `layouts_julia.txt` | What `julia --project=. scripts/rule_in_layout.jl default 12 layouts` prints. That mode builds the layouts and stops; it solves nothing. The twelve rows are the rows of `layouts_python.txt`. |

## How the settings of a layout were chosen: by the distances alone

| File | What it is |
|---|---|
| `settings_search.py` | Tries 32 settings (5 or 6 vessel-free discs, radius 250 to 280 um, 380 to 440 vessel draws) on the 12 layouts of the run, on cells of 4 um, and sorts them by how near the three distances come to the tissue's. No oxygen is computed. |
| `settings_tried.txt` | What it prints. The setting used comes first: 5 discs of radius 260 um and 400 draws. On the cells of the run it gives 22.9%, 12.3% and 124.5 um (`layouts_python.txt`). |
| `no_discs.txt` | The same layouts without the vessel-free discs (`layout.py geometry 12 discs=0 draws=...`), at four numbers of vessels. Vessels placed at random alone do not have the tissue's distances. |

## The forecast: a second solver on the layouts of the run

| File | What it is |
|---|---|
| `oxygen.py` | A second solver for the oxygen equations of `refs/step3_notes.md`, written from the equations. It shares no code with HemoOS. It writes the columns of `results/step3_layout_cases.csv`. |
| `forecast/default_*.csv`, `forecast/measured_*.csv` | Its output on the 12 layouts of the run, on cells of 4 um, for the default oxygen values and for the values measured in a rat carcinoma (`python3 -I -B oxygen.py 20261230 12 4 default 1 3 forecast/default_1_3.csv`, and so on). |
| `forecast/vessels.csv` | The discs, the vessels and the shear rates of the 12 layouts as `oxygen.py` built them: what `results/step3_layout_vessels.csv` should hold. |
| `geometry_cases.py` | The columns that need no oxygen: which vessels the rule blocks, and the tissue by its distance from a vessel and from an open vessel. Whole numbers throughout. |
| `forecast/geometry_2um.csv` | Those columns on the cells of the run. The run must give them exactly. |
| `forecast/geometry_4um.csv` | The same on cells of 4 um. They are the columns of the forecast files, row for row, which were made by another routine. |
| `forecast.py` | Prints Parts 2 to 4 of the report as expected: the oxygen percentages from the forecast files, the rest from `forecast/geometry_2um.csv`. |
| `forecast/forecast_default.txt`, `forecast/forecast_measured.txt` | What it prints (`python3 -I -B forecast.py forecast/geometry_2um.csv forecast/default_*.csv`). The tables of the prediction are these. |
| `check_runs.py` | Sets a run beside the forecast, item by item, with the tolerances of the prediction. Written before the run. |
| `note_tables.py` | Cuts the tables of `refs/layout_prediction.md` from the files above, and says whether each stands in the note as printed (`python3 -I -B note_tables.py check ../layout_prediction.md`). |

## The second solver against HemoOS, on other layouts

The script has a trial mode (`quick`): two layouts from another seed, on cells of 4 um. It shows
nothing of the layouts of the run.

| File | What it is |
|---|---|
| `trial/julia_quick.txt`, `trial/julia_quick_cases.csv`, `trial/julia_quick_vessels.csv` | What `julia --project=. -t 4 scripts/rule_in_layout.jl default 2 quick` wrote (10 of 10 checks). |
| `trial/python_cases.csv`, `trial/python_vessels.csv` | The same two layouts from `oxygen.py` (`python3 -I -B oxygen.py 1 2 4 default 1 2 trial/python_cases.csv trial/python_vessels.csv`). |
| `compare_cases.py`, `trial/compare.txt` | The two side by side: every count of cells is the same in all 20 cases, the vessels are the same, and the shear rates agree to 8 parts in 10^16. |
| `trial/python_2um_default.csv`, `trial/python_2um_measured.csv`, `trial/python_4um_measured.csv` | The first trial layout on cells of 2 um and of 4 um, with every vessel open and at TF lengths of 150, 350 and 600 um. |
| `trial/geometry_4um.csv`, `trial/check_trial.txt` | `check_runs.py` tried on the trial: the columns that need no oxygen for the two trial layouts (`python3 -I -B geometry_cases.py 1 2 4 trial/geometry_4um.csv`), and what the check prints when HemoOS's trial is set beside the second solver's (`python3 -I -B check_runs.py trial/julia_quick_cases.csv trial/geometry_4um.csv trial/python_cases.csv`): 318 of 318 items as expected. |
| `grid_effect.py`, `trial/grid_effect.txt` | What the size of the cells changes there: at most 0.18 points in the necrotic and the hypoxic share of the tissue, 0.36 within a distance class, 0.88 in the shares of the tissue killed by clotting. The tolerances of the prediction (0.5, 1.0 and 2.5) were set from this file. |

## The two runs, and what was made after them

Everything above was committed and pushed before the runs. The author made the two runs on
30 December 2026. Everything in this section came after them; `refs/layout_results.md` sets it
beside the prediction.

| File | What it is |
|---|---|
| `runs/step3_layout.txt`, `runs/step3_layout_measured.txt` | The reports of the two runs, as the script writes them into `results/`. Cut out of the text of the author's terminals. |
| `runs/step3_layout_cases.csv`, `runs/step3_layout_cases_measured.csv` | The tables of cases of the two runs, as the runs wrote them. `scripts/poster_figures.jl` draws its line for the layouts from these. |
| `runs/check_runs_default.txt`, `runs/check_runs_measured.txt` | What `check_runs.py`, written before the runs, prints on those tables. |
| `report_beside_forecast.py`, `runs/report_beside_forecast_default.txt`, `runs/report_beside_forecast_measured.txt` | The two reports beside the forecast, number by number as printed. Written when the reports were at hand and the tables of cases were not yet. A first reading; the check is `check_runs.py`. |
| `after/open_2um_default.csv`, `after/open_2um_measured.csv` | The second solver with every vessel open on cells of 2 um, the cells of the run, for the 12 layouts (`python3 -I -B oxygen.py 20261230 12 2 default 1 3 <file> - 999` and the same for layouts 4 to 6, 7 to 9 and 10 to 12, joined; then with `measured`). Made after the reports had been read, to look into one number. |
| `after/compare_default.txt`, `after/compare_measured.txt` | `compare_cases.py` on the tables of the runs and those files: the 12 cases they share, count by count. |
| `results_text.md`, `record_text.md`, `results_note.py` | The text of `refs/layout_results.md` and of its section in `refs/cmbe_record.md`, and the script that puts every table and figure into them from the files above and tests their sentences on the way (`python3 -I -B results_note.py check`). |

## What is not here

The other files of the two runs: the table by TF length (`step3_layout*.csv`), the layouts
(`step3_layout_vessels*.csv`) and the figures. They are on the machine that made the runs. The
second solver has not been run on cells of 2 um for the cases with clots.
