# Working rules for HemoOS

## Who runs what

The author runs the simulations, on their own machine. In a Claude session: write the code,
write the prediction, prepare the exact command, and check the result when it comes back --
do not start the long runs here.

What a session may run itself: anything under about two minutes. That is
`julia --project=. test/runtests.jl` (the unit tests and the fast checks),
`julia --project=. test/regress.jl published`, `status`, `compare`, `hidden`, and the few
entries of `test/regress_table.jl` whose `minutes` is under 2.

Everything else -- the quick tier, the pinned tier, the record tier, any sweep -- is the
author's to run. Give the command, say about how long it took on four cores so it can be
scaled, and say what in the output to look at.

## Before a run that may move a published number

Write the prediction and the tolerance down and commit them **before** the run, and report
the first run whatever it says.

## Never

- Rewrite `expected/*.txt` with a tool. Those files are the record of what was submitted and
  of the runs that correct it; `test/regress.jl pin` refuses them. If one must change, change
  it by hand and say why in the commit.
- Tune the Hockin-Mann rate constants. They come from BIOMD0000000335 and are checked
  against it.
- Push to `main`. Work on a `claude/<topic>` branch; the author merges.

## When a number does move

Say what moved, by how much, and what would have to be true for it to be right -- not a
rewritten reference. The suite reports the size of every move; a last-digit difference on a
different machine is expected, a per-cent move is not.
