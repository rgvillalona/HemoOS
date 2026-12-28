# The restructure: why, in what order, and the rule for every stage

December 2026. HemoOS grew one step at a time, each step answering the question in front of it. The
code works and its numbers have been submitted three times, but the seams show: two kinds of vessel
network that do not know about each other, a rule passed from one study to the next through a CSV
file in `results/`, runs whose parameters live only in the shell history. The next thing wanted of it
-- coupling the clotting chemistry to flow, and running combined simulations -- cannot be built on
that without breaking what is already published.

So the work is in stages, and the first stage is not a change to the model at all.

## The rule for every stage

Nothing is merged unless all four hold:

1. `julia --project=. test/runtests.jl` passes.
2. `julia --project=. test/regress.jl run quick` reports every entry the same (minutes).
3. `julia --project=. test/regress.jl run pin` reports every entry the same, or every difference is
   explained in the merge (hours; before a merge, not on every commit).
4. For a stage that may move a number: the prediction is written down and committed **before** the run
   that tests it, and the first run is reported whatever it says.

And one standing rule: **`expected/*.txt` is never rewritten by a tool.** Those files are the record of
what was computed for the submissions and of the later runs that correct it or add to it. If one of them
must change, it is changed by hand and the commit says why. `test/regress.jl pin` refuses them.

## Stage 0 -- the safety net (done; this file is part of it)

Before anything is restructured, the numbers the project has already published are pinned, so that a
later change to them cannot pass unnoticed.

**What it added** (all of it new files beside the code; `src/` and `scripts/` are untouched):

| File | What it is |
| --- | --- |
| `test/published.jl` | every number in the three submissions' records and in `docs/verification.md`, with what in the repository holds it |
| `test/regress.jl` | the regression tool: a comparer, the checker of the published numbers, and a runner |
| `test/regress_table.jl` | one row per output that has a saved copy: how to produce it, what it needs, what in it depends on the machine |
| `expected/quick/*.txt` | the quick modes of the same scripts, pinned at stage 0: a fast alarm |
| `expected/pins/*.txt` | outputs of scripts that had no saved output before stage 0 |
| the end of `test/runtests.jl` | the suite's own tests, and the checks that run in seconds inside every test run |
| `.gitattributes` | the saved outputs keep their bytes on a Windows clone too |

**How to use it**

```
julia --project=. test/runtests.jl                     the unit tests and the fast checks   (~3 min)
julia --project=. test/regress.jl run quick --jobs 4   the fast alarm                       (~15 min)
julia --project=. test/regress.jl run pin --jobs 4     before a merge                       (hours)
julia --project=. test/regress.jl run record --jobs 4  every saved output again             (hours)
julia --project=. test/regress.jl published            only the published numbers           (seconds)
```

`run` gives every entry a folder of its own under `results/regress/`, holding a copy of its script and
copies of only the files its row says it needs. A file left in `results/` by an earlier run can
therefore neither change an output nor hide a change -- which is how the old `results/step7_rule.csv`
handoff used to work, and the reason stage 2 exists.

**What it does not cover.** Figures (no SVG is compared). Anything a script prints that depends on the
machine (run times are left out of comparisons on purpose, and listed by `regress.jl hidden`). Numbers
that exist only in the notes, and numbers nothing in the repository computes -- both are listed as such
in `test/published.jl` rather than quietly left out. Identity has been shown on one four-core Linux
machine only: the saved outputs contain numbers at the level of rounding noise (a power imbalance of
5.3e-10, a drift of 3.8e-15) that another machine's BLAS may round differently. (One exception since:
on 26 and 27 December 2026 three outputs of `scripts/rule_in_array.jl` came out the same on a Windows
machine, and eight more were written there and nowhere else; see the last section of
`refs/cmbe_record.md`.)

## Stage 1 -- one geometry

Two vessel representations exist: `vesselnet.jl` (segments between nodes, flow, the clot cascade) and
the hexagonal array of the step 3 and step 5 scripts (`hex_vessels`, vessels as cylinders in a slice of
tissue). Oxygen, cells and necrosis each take their own view of "a vessel".

`VesselNetwork` becomes the single vessel representation, and oxygen, cells and necrosis take one
shared domain type. The chemistry keeps its one-dimensional channel: it is a different question
(concentrations along a wall), not a different geometry.

Exit test: `runtests`, `run quick` and `run pin` all report the same; the array scripts produce their
saved outputs through the shared type.

## Stage 2 -- kill the CSV handoff

`scripts/step7.jl` writes `results/step7_rule.csv` and every network script reads it, unchecked: an
older file silently gives older numbers. The rule becomes a value that carries its provenance (which
model, which settings, which code version computed it), passed in rather than read from disk.

Exit test: no script reads a rule from `results/`; the saved outputs are unchanged.

## Stage 3 -- runs as data

A run is currently a command line. It becomes a parameter set plus a manifest written beside the
output: code version, parameters, timings, and the versions of what it read. Long runs checkpoint.

Exit test: every entry of `test/regress_table.jl` can be produced from its manifest alone.

## Stage 4 -- new territory

Only now: the Hockin-Mann chemistry coupled to flow, and combined simulations (clotting, flow, oxygen
and cells in one run). Predictions before runs, as in the rule above.

## Open decisions for the author

- The numbers the records state but no script computes (the corrected necrosis table of the CMBE
  record, the all-open array with the oxygen values measured in a rat tumour). Both were reproduced at
  stage 0 from the scripts' own code with a changed draw count and a changed set of oxygen values;
  neither can be reproduced from the committed scripts. One argument added to
  `scripts/rule_in_array.jl` would fix both, and is the smallest change that makes the poster's
  numbers reproducible.
  Decided and done: the script has taken the draw count and the oxygen values since 24 December
  2026, and the eight outputs have been saved in `expected/` since 27 December 2026 (last section
  of `refs/cmbe_record.md`).
- Whether the thresholds that differ by search settings (14.6 against 14.53, 28.0 against 28.06,
  63.0 against 62.93) should be made one number, or stay as they are with the settings written beside
  each.
- Whether `expected/` should hold the result CSVs as well as the text (today `results/` is ignored by
  git and there is no release, so the CSVs behind the figures are kept nowhere).
