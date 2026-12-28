# Working material behind refs/array_78um_prediction.md

Kept so that the prediction can be traced. None of this is part of HemoOS, and none of it has been
reviewed. It was first kept on a side branch, `array-78um-working`, and came into `main` with pull
request 2 on 28 December 2026. No test runs it and nothing in HemoOS reads it.

- `reports/` holds the three readings the prediction was assembled from, as they were returned:
  `derive_mechanics.json` (what the script does at 78 um), `derive_from_saved_runs.json` (distances
  and a counting rule fitted to the saved outputs) and `derive_independent.json` (the second solver).
  Paths in them point at the machine they were written on. Where a report and the prediction
  disagree, the prediction is what was committed before the run.
- `second_solver/` holds the second oxygen solver and what it printed. `o2solver.jl` is the solver,
  `fast.jl` a variant for many sets on one array, `validate140.jl` the comparison with a single-draw
  run of the script at 140 um, `configs78.jl` and `extra78.jl` the hand-chosen sets at 78 um,
  `mc78.jl` random sets at 78 um from its own generator (not the script's draws). It uses the Julia
  standard library only and does not load HemoOS. It was written to estimate the answer before the
  run; it was not written to be kept, and a fourth reading that was to check it was stopped.
- `check_runs.py` sets the two outputs, once they were made, against the prediction item by item,
  and `check_runs.txt` is what it printed: 63 items, none of them a miss. It was written after the
  runs (the prediction was committed before them), reads the saved outputs in `expected/` and needs
  Python only:

      python3 -I refs/array_78um_working/check_runs.py expected
