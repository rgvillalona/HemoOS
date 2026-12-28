# Working material behind refs/array_78um_prediction.md

Kept so that the prediction can be traced. None of this is part of HemoOS, and none of it has been
reviewed. It sits on a side branch and is not meant to be merged.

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
