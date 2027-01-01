# Working material behind refs/array_fill_prediction.md

Kept so that the prediction can be traced and repeated. It is not part of HemoOS, no test runs it,
and it has not been reviewed.

- `estimate.jl` rebuilds the sets of blocked vessels of a run from the script's own generator,
  checks them against seven saved outputs in `expected/`, and estimates the necrosis rows of the
  five runs with one length in place of the oxygen solve. It reads the thresholds of the clotting
  rule from `refs/array_measured_more_draws_working/thresholds.txt`, does not load HemoOS, makes no
  oxygen solve and takes about fifteen seconds:

      julia refs/array_fill_working/estimate.jl

- `estimate.out` is what it printed before any of the five runs was made. The two tables at its end
  are the tables of section 2 of the prediction.

Where this material and the prediction disagree, the prediction is what was committed before the
run.
