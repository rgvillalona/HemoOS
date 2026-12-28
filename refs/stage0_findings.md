# Stage 0: what the safety net found

December 2026. Stage 0 of the restructure (`refs/restructure.md`) added no model code: it pinned what
HemoOS has already published, so that a later change to any of it cannot pass unnoticed. This file is
what that exercise found. Nothing in `src/` or `scripts/` was changed, and no file in `expected/` was
rewritten.

## In one line

Every number in the three submissions' records still stands, and the saved outputs that have been
re-run so far come back identical. Two published numbers are right but cannot be reproduced from the
committed scripts, eleven sentences in the records point at the wrong file or state a number the
repository does not hold, and the suite itself had to be fixed twice before it could be trusted.

Note, 27 December 2026: the two numbers without a command now have one, and a saved output each
(section 6). One of the proposed corrections was wrong and is withdrawn (section 7, item 4).

## 1. The published numbers

`test/regress.jl published` reads every number of the three records and of `docs/verification.md`,
finds it in the file the row names, and compares it at the digits published.

    published numbers, in the records and the saved outputs: 355 of 355 stand

      244  printed by a saved output
       48  enforced by a unit test
       13  printed by a script with no saved output
       42  in the notes only
        8  nothing in the repository holds it

(Since 27 December 2026 the first and fourth lines read 261 and 25: seventeen numbers of the CMBE
record's necrosis table and of the paragraph under it moved from the notes to a saved output. See
section 6.)

The last line is the honest part of the count, so here are all eight: three are publication years in
citations (Fisher 2016, Bouchnita 2023, Kastrup 2006); two are the platelet-rich-plasma range "60 to 70
1/s", which comes from the literature and not from the code; two are the same coefficient, 0.14 1/s per
um, which the CMBE record attributes to `scripts/step2.jl` but which nothing in the repository prints;
and one is the prose "a few thousand nodes" for the size at which the flow solver switches method.

## 2. The saved outputs, re-run

Every script that has a saved output in `expected/` is being run again from a clean folder and compared
line for line. The run is long (the record tier alone is about six hours of computation) and is still
going; what has finished is in the table below. "Identical" means every line, after the run times that
differ on every machine are taken out.

| | |
| --- | --- |
| the quick tier (10 outputs, 15 min) | 10 of 10 identical |
| the record tier (23 outputs) | 10 of 23 identical so far |
| the pinned tier (22 outputs) | 6 of 22 run so far, all identical |

(The record tier has had 31 outputs since 27 December 2026 and 37 since 28 December. The fourteen
added ones were written on a second machine and are not part of this re-run.)

Nothing has moved or broken in any entry that has finished. Of the published numbers, 45 have so far
been read out of an output computed in this run rather than out of the saved copy, and all 45 stand.

## 3. The suite's own tests

The suite is checked by its own tests, which run inside `test/runtests.jl` in seconds: 565 checks of the
comparer, the run-time patterns, the table, the plan, the scheduler, the per-entry folder, and every
published number. Most of them run against a small made-up world in a temporary folder, so they do not
depend on the real outputs. A full test run is now 1,289 checks (724 unit tests and 565 of the suite),
and on an unchanged copy of the repository 1,288 of them pass; the one failure is "every row has its
saved copy", which stands until the long re-run has pinned the last of the pinned tier.

Three of those checks recompute a published result live, in seconds, rather than trusting a file: the
fifteen thresholds of Step 2 (by the bracket they were found in), the smallest network of the scale
table, and the accuracy the pulsatile solver was verified to for FEDSM build 1.

## 4. What the attack on the suite found

The suite was given to independent readers whose instructions were to make it give a wrong answer.
Two of them, working separately, found the same hole, and it was a real one:

**A published number on a line that also holds a run time was dropped from the check of a fresh run.**
The test asked "does this line change when the run-time patterns are applied?" instead of "is this
number one of the characters they replace". On the widest row of the scale table (six run times among
eleven results) and on every per-case line of the slab study, a model result could therefore have moved
by any amount without a word. It is now decided on the exact character ranges the patterns replace, and
the tests assert which numbers are hidden on five real lines taken from the saved outputs themselves.

**A row that was never compared counted as a row that stood.** Two kinds: a run time left out of the
fresh check, and a record that states the number as a word with no range given. The count now reads
"N of M stand, K not compared", and a row whose number is held against nothing is refused outright.
Running the whole 355-row list through the fixed checker found two such rows ("half the scored vessels",
"up to 10^6 segments"); both now carry a range, so both are really checked.

Smaller holes, all fixed and all with a test: a pattern that captured only a piece of a number (a
dropped sign or exponent) was accepted; the rounding comparison accepted Inf and NaN; the minus sign
used in the records (U+2212) did not parse; and `compare` compared two files without the run-time
patterns, so it reported a difference every time.

Before this, a row whose published form is a word ("half", "seven") could not be checked at all: the
checker refused any pattern that did not capture a number, so those rows were dead. Found by running
the full list through the checker before committing it.

## 5. Planted errors: which layer notices

Twelve small changes -- the kind a restructure makes by accident -- are planted one at a time in a
scratch copy, and the layers are run against the saved outputs to see which notices. The list is in
`refs/stage0_mutants.md`. (Running; the results go here when it finishes.)

## 6. Two published numbers with no code path

Both are in the CMBE record, both were reproduced at stage 0, and neither can be produced by the
committed scripts.

- **"37% and 50% of the tissue is necrotic at 220 and 240 um with no clot at all"** (the measured oxygen
  values of a rat tumour). Reproduced: 0.0%, 37.2%, 50.4% at 180, 220 and 240 um. `scripts/rule_in_array.jl`
  builds its tissue with the default oxygen values and has no argument for the measured ones.
- **"the mean of more draws: 1.4 | 12.3 | 32.0 | 39.9"** (160 draws at 140 um, 88 at the others).
  The first number reproduced exactly; the others are still running. `scripts/rule_in_array.jl` fixes
  the draw count at 16.

One argument added to that script would make both reproducible, and is the smallest change that makes
the poster's numbers follow from the committed code. The prediction for each was written down before
the run that tested it.

Note, 27 December 2026: done. `scripts/rule_in_array.jl` has taken the draw count and the oxygen
values since 24 December 2026, and the author ran all eight commands on a second machine on 26 and
27 December. On that machine the three means that were still running here came out as published
(12.3, 32.0, 39.9); this machine has no output of those three, so each rests on that one run. The
160-draw output is byte-identical to the one made at stage 0. The outputs are saved in `expected/`;
the last section of `refs/cmbe_record.md` says what each was compared with.

## 7. Proposed corrections to the records

Found by one reader and confirmed by a second, independently, against the files. Nothing has been
edited: these are for the author to decide.

1. CMBE record line 75: the coefficients "0.14 and 0.18 1/s per um" are attributed to `scripts/step2.jl`
   and `refs/step2_notes.md`; 0.18 is printed only by `scripts/necrosis_chain.jl`, and 0.14 is printed
   nowhere (it is 28.0/200 from `expected/step2_cross_check.txt`).
2. CMBE record line 34: Figure 1's axis is given as "2 to 70 1/s"; the script scans to 80 and sets no
   limit, so the figure as drawn runs 2 to 80.
3. CMBE record lines 52-58: the "more draws" row and the "no clot at all" row have no command (see 6).
   (The "more draws" row has had one since 24 December 2026; the "no clot at all" numbers have been
   printed by a run with the measured values since 26 December 2026. See the note under 6.)
4. CMBE record line 53: the rat-tumour row (35 / 52 / 70 / 76) is a mean over three TF lengths
   (34.5 / 50.7 / 69.3 / 75.1), a different statistic from the rows around it.
   (Withdrawn, 27 December 2026: this was wrong. The row is the 350 um row alone, the same statistic
   as the rows around it: `expected/step3_array*_measured.txt` print 34.5 / 52.2 / 70.2 / 75.8. The
   means over three TF lengths are what `scripts/aps_necrosis.jl measured` prints; at 140 um the two
   agree to one decimal, which is how they came to be taken for each other.)
5. CMBE record line 64: "about 60 to 70 1/s" for platelet-rich plasma is from the literature; the notes
   give the same experiment as "on at 20, off at 80".
6. CMBE record line 57: the one-vessel reach with the measured values, 88 um, is printed as 87.9, 88.2
   and 88.8 by three different solvers.
7. APS record line 98: "every number below is in `expected/aps_summary.txt`" -- nine of them are in
   `aps_flowo2.txt`, `aps_flowo2_budget.txt` and `aps_slab3d.txt` instead.
8. APS record line 87: "2,000 resamples" -- the code uses 100,000 for part A's paired comparisons,
   10,000 by default elsewhere, and 2,000 in some calls.
9. APS record line 22: the range of network sizes starts at 167, but part A also runs an 89-segment
   honeycomb.
10. Two pairs of saved outputs print the same mean with a different last digit of its bootstrap interval
    (14.7 against 14.8, 12.0 against 12.1), because the scripts use different seeds and resample counts.
11. FEDSM notes: the build-1 table quotes achieved errors that no test asserted (the tests allowed 1e-3
    and 1e-10). Six checks now hold them at the quoted digits. The quoted "3e-16" is the best of the
    twelve tube cases; the worst is 1.6e-14.

## 8. What stage 0 does not cover

Figures: no SVG is compared. Numbers that exist only in the notes, and the eight nothing holds (listed
above) -- both are marked as such rather than quietly left out. Run times are left out of every
comparison on purpose; `regress.jl hidden` lists exactly which numbers that is. And identity has been
shown on one four-core Linux machine: the saved outputs contain numbers at the level of rounding noise
that another machine's arithmetic may round differently. (Note, 27 December 2026: three outputs of
`scripts/rule_in_array.jl` have since come out the same on a second machine, and eight more were
written there and nowhere else; see the note under 6.)
