# Working files for the fibrin test

`refs/fibrin_experiment_prediction.md` is the rule, pushed before the run (commit f4177f2).
`refs/fibrin_experiment_results.md` is what the first run gave. This folder holds what that
note rests on.

| File | What it is |
|---|---|
| `runs/fibrin_experiment.txt` | The report of the run of 29 December 2026, as `scripts/fibrin_experiment.jl` writes it into `results/`. Cut out of the text the run printed in the author's terminal. |
| `runs/terminal_lines.txt` | The fourteen lines the terminal had and the report has not: the number of threads, one line for each condition as it finished, with its seconds of computing, and the line that names the files written. Nothing else of the terminal text is kept. |
| `check_fibrin_run.py` | Counts everything the rule asks for a second time, from the table of the report and from the experiment's table in the prediction note. It shares no code with the Julia script. Part A is the rule. Part B is a second reading of the same table, made after the run; it is no part of the rule. |
| `check_fibrin_run.txt` | What that script printed. Its last line: no line of Part A differs from what the Julia script printed. |
| `tenth_rate_is_tenth_release.jl` | A small made-up channel (not the experiment's): the model with a tenth of the rate constant at one release, beside the model as it is at a tenth of that release. Seconds to run. |
| `tenth_rate_is_tenth_release.txt` | What it printed: the same gel cells and the same times in four cases, fibrin equal to within 1e-14 uM. |

Run again from the top of the repository:

    python3 -I -B refs/fibrin_experiment_working/check_fibrin_run.py refs/fibrin_experiment_prediction.md refs/fibrin_experiment_working/runs/fibrin_experiment.txt
    julia --project=. refs/fibrin_experiment_working/tenth_rate_is_tenth_release.jl

## For the run with fibrin forming ten times more slowly

`refs/fibrin_slower_prediction.md` says what is known of that run before it is made. These
files were written with it, before the run:

| File | What it is |
|---|---|
| `slower10_expected.jl` | Puts together the report that `scripts/fibrin_experiment.jl slower=10` is expected to write. It runs no simulation: eight rows are the first run's rows one release lower, four are "no gel", and the script's own functions do the counting. It first rebuilds the first run's report from its own rows and stops if that differs from the saved file. |
| `slower10_expected.txt` | That expected report. |
| `wall_fibrin_estimate.py` | A separate estimate, in Python, of the fibrin at the walls with no gel (the steady state, marched along the channel). It is not the model's code. It is where "no gel" at the one open row comes from. |
| `wall_fibrin_estimate.txt` | What it printed, with the two lowest releases repeated on a grid twice as fine. |
| `check_slower_run.py` | Sets the report of the slower run beside the first run and the expected report, in the order of section 4 of the note. It takes its reading of a report's rows from `check_fibrin_run.py`. |
| `slower10_expected_check.txt` | What `check_slower_run.py` and `check_fibrin_run.py ... counts` print for the expected report itself: every point holds and no line differs. After the run the same two commands are given the run's report. |

    julia --project=. refs/fibrin_experiment_working/slower10_expected.jl
    python3 -I -B refs/fibrin_experiment_working/wall_fibrin_estimate.py
    python3 -I -B refs/fibrin_experiment_working/wall_fibrin_estimate.py fine
    python3 -I -B refs/fibrin_experiment_working/check_slower_run.py refs/fibrin_experiment_working/runs/fibrin_experiment.txt results/fibrin_experiment_slower10.txt refs/fibrin_experiment_working/slower10_expected.txt
    python3 -I -B refs/fibrin_experiment_working/check_fibrin_run.py refs/fibrin_experiment_prediction.md results/fibrin_experiment_slower10.txt counts

The report on the machine that made the run can be set beside the copy here:

    julia --project=. test/regress.jl compare results/fibrin_experiment.txt refs/fibrin_experiment_working/runs/fibrin_experiment.txt

The script also wrote `results/fibrin_experiment.csv` on that machine. It was first seen on 30
December 2026 and is in `runs/` now (next section).

## The run with fibrin forming ten times more slowly, 30 December 2026

`refs/fibrin_slower_results.md` is what that run gave. It rests on these:

| File | What it is |
|---|---|
| `runs/fibrin_experiment_slower10.txt` | The report of the run, cut out of the text the run printed in the author's terminal. It is `slower10_expected.txt` byte for byte. |
| `runs/terminal_lines_slower10.txt` | The fourteen lines the terminal had and the report has not, as for the first run. |
| `runs/fibrin_experiment_slower10.csv` | The figures of each condition in full, as the script wrote them into `results/` and the author printed them in the terminal. |
| `runs/fibrin_experiment.csv` | The same for the first run, printed at the same time. |
| `slower10_run_check.txt` | What `check_slower_run.py` and `check_fibrin_run.py ... counts` print for the run's report. It differs from `slower10_expected_check.txt` in the heading between its two parts and in nothing else. |
| `check_slower_csv.py` | Written after the run. It reads the two csv files: whether each is the run of its report, whether the eight rows are the same in full figures, how far each run with no gel was from a gel, and how the separate estimate did against the model's own figure. It takes the estimate's functions from `wall_fibrin_estimate.py` and the reading of a report's rows from `check_fibrin_run.py`. |
| `check_slower_csv.txt` | What it printed. |

    python3 -I -B refs/fibrin_experiment_working/check_slower_run.py refs/fibrin_experiment_working/runs/fibrin_experiment.txt refs/fibrin_experiment_working/runs/fibrin_experiment_slower10.txt refs/fibrin_experiment_working/slower10_expected.txt
    python3 -I -B refs/fibrin_experiment_working/check_fibrin_run.py refs/fibrin_experiment_prediction.md refs/fibrin_experiment_working/runs/fibrin_experiment_slower10.txt counts
    python3 -I -B refs/fibrin_experiment_working/check_slower_csv.py
