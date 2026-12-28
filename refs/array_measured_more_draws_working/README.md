# Working material behind refs/array_measured_more_draws_prediction.md

Kept so that the prediction can be traced and repeated. It is not part of HemoOS, no test runs it,
and it has not been reviewed.

- `thresholds.jl` computes the four thresholds of the clotting rule with the call that
  `scripts/rule_in_array.jl` makes, and writes them to `thresholds.txt`. About a minute.
- `estimate.jl` rebuilds the sets of blocked vessels of a run from the script's own generator,
  checks them against the twelve saved outputs in `expected/`, and estimates the necrosis rows of
  the four runs from the saved 16-draw outputs. It makes no oxygen solve and takes about ten seconds:

      julia --project=. refs/array_measured_more_draws_working/estimate.jl

- `estimate.out` is what it printed before any of the four runs was made.
- `check_runs.py` sets the four outputs, once they were made, against the prediction item by item,
  and `check_runs.txt` is what it printed: no item misses. It was written after the runs (the
  prediction was committed before them), reads the saved outputs in `expected/` and needs Python
  only:

      python3 -I refs/array_measured_more_draws_working/check_runs.py expected

Where this material and the prediction disagree, the prediction is what was committed before the run.
