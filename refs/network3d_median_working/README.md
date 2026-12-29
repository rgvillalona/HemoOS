# Working material behind refs/network3d_median_prediction.md and refs/network3d_median_results.md

Kept so that the prediction and the result can be traced. None of this is part of HemoOS, no test
runs it and nothing in HemoOS reads it. Nobody but its writer has reviewed it.

The network files themselves are not here; `refs/network3d_prediction.md` says where they come
from. Nothing in this folder repeats their geometry: the files hold counts, shares and the
script's reports. It builds on `refs/network3d_working/`, the material of the first four runs.

- `check/n3d_median.py` is the check written apart from the script for the flow level
  `median=<1/s>`. It needs Python with numpy and does not load HemoOS. The reader, the vessels,
  the rule, the resistor network and the oxygen solver are those of
  `refs/network3d_working/check/n3d_check.py`; what it adds is the level, the rows that repeat a
  set of vessels solved on 28 December 2026, where other ways of setting the level would put the
  350 um case, and the vessels of a file that share one wall shear rate.

      python3 -I check/n3d_median.py counts <network.dat> <median, 1/s> <out.json>
      python3 -I check/n3d_median.py oxygen <network.dat> <default|measured> <cell size, um> <median, 1/s> <out.json>
      python3 -I check/n3d_median.py compare <script .csv> <script _sets.csv> <counts.json> [<oxygen.json>]

- `python/` holds what the check wrote: the counts for both networks (`counts_*.json`, and what it
  printed in `counts_*.txt`), its oxygen results with the rat values on cells of 5 um (rat
  network) and 6 um (FaDu), and `compare.txt`, the comparison with the script's trials on the
  same cells.
- `trials/` holds the reports and tables that `scripts/rule_in_network3d.jl` wrote with
  `median=77` on coarser cells (4, 5 and 6 um for the rat network; 5, 6 and 8 um for FaDu), as
  they were written. The `_vessels.csv` of each is left out. A report that ends
  `8 of 9 checks passed` failed the single-vessel check, which coarse cells are meant to fail.
- `grid2um/` holds what the four runs themselves printed on cells of 2 um before each was stopped
  after 105 seconds: the first parts of the report, with the lines the script prints in the
  terminal only. A run writes no file that early.
- `check/n3d_median_note.py` builds the prediction from `check/n3d_median_note_text.md`, the
  folders above and the reports and trials of the first four runs, so that no table in it is
  typed by hand. It also tries, on every cell size both sets of trials have, that the same set of
  vessels gives the same figures in two different runs. From the top of the repository:

      python3 -I refs/network3d_median_working/check/n3d_median_note.py refs/network3d_median_working/trials refs/network3d_median_working/python refs/network3d_median_working/grid2um refs/network3d_working/runs refs/network3d_working/trials refs/network3d_median_prediction.md

- `check_median_runs.py` sets a report of one of the four runs beside the prediction, item by
  item. It reads every expected figure, the stars and both tolerances from the prediction and
  holds none of its own. Reading a report out of a terminal copy is done by
  `refs/network3d_working/check_runs.py`, as for the first four runs.

      python3 -I refs/network3d_median_working/check_median_runs.py refs/network3d_median_prediction.md refs/network3d_median_working <report> ...

  With `--save <folder>` before the prediction it also writes each whole report it read into that
  folder under the name the script gave it, and the lines the script prints in the terminal only
  into `<folder>/terminal_lines/`. `check_median_runs.txt` is what it printed for the four
  reports of 29 December 2026.

- `try_check_median_runs.py` tried that check before any of the four outputs existed, and
  `check_median_runs_tried.txt` is what it printed. It makes a stand-in for each report (the
  finest trial, with the cell size, part 3, part 4 and the figures with a star put in from the
  runs of 28 December), which should hold, and alters the stand-in one thing at a time, which
  should miss there and nowhere else. The stand-ins are not kept: they say nothing about the
  runs.
- `runs/` holds the four reports of 29 December 2026 as the script wrote them into `results/`,
  cut out of the terminal text by `--save`, and `runs/terminal_lines/` the number of threads and
  the line of every oxygen solve. Nothing else of the terminal text is kept, and the tables and
  figures of the runs are not here.
- `check/n3d_median_results.py` builds `refs/network3d_median_results.md` from
  `check/n3d_median_results_text.md`, the four reports, their terminal lines, the reports of
  28 December and the prediction, so that no table in it is typed by hand, and it tests the
  sentences that say more than a figure. Both were written, and tried on stand-ins for the
  reports, before any of the four outputs was seen. Two things were added after the reports had
  been read, and the top of the script names them. From the top of the repository:

      python3 -I refs/network3d_median_working/check/n3d_median_results.py refs/network3d_median_prediction.md refs/network3d_median_working refs/network3d_median_working/runs refs/network3d_working/runs refs/network3d_median_results.md
