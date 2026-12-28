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
  of the later runs that correct it or add to it; `test/regress.jl pin` refuses them. If one
  must change, change it by hand and say why in the commit.
- Tune the Hockin-Mann rate constants. They come from BIOMD0000000335 and are checked
  against it.
- Push, to any branch. The author makes every push (next section).

## Commits and pushes

The author makes every push. A session commits in its own copy, on a branch named for the
work, puts the new commits into one file (`git bundle create <name>.bundle origin/main..<branch>`)
and gives the author that file with the commands that load it and push it. A prediction is on
record once the author has pushed it, and that push comes before the run.

Commits carry the author's name and the GitHub no-reply address that is on the first commit
of the repository. They are not signed in a session: a signature made there would not be the
author's. A commit message says what changed and why and ends there, with no co-author line
and no link to the session.

## When a number does move

Say what moved, by how much, and what would have to be true for it to be right -- not a
rewritten reference. The suite reports the size of every move; a last-digit difference on a
different machine is expected, a per-cent move is not.
