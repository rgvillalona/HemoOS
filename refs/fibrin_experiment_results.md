# The fibrin part of step 4 against a published flow experiment: the first run

29 December 2026. The rule is in `refs/fibrin_experiment_prediction.md`. It was committed and
pushed before the run (commit f4177f2, on GitHub from 16:05:59 UTC). This note sets the first
run beside it. Every count below was worked out a second time, from the table of the report, by
`refs/fibrin_experiment_working/check_fibrin_run.py`, which shares no code with the script. The
tables below are printed by it; none is typed.

Added on 30 December 2026: the run with fibrin forming ten times more slowly has been made, as
a calibration. It is in `refs/fibrin_slower_results.md`. Nothing in this note is changed by it;
three places below point to it, each marked.

## In short

**By the rule written before the run, the fibrin part does not agree with the experiment on
where a three-dimensional gel forms.** The model has a thick gel or a blocked channel at all 4
conditions where the experiment had a gel, and also at 5 of the 8 where the experiment had only
a film or a mat. Every miss is in one direction: the model gels too easily. It is also far too
fast. At 25 1/s and the highest release its channel is blocked after 3.9 s; the experiment's
took 2 to 3 minutes.

Two things hold. Which channels are blocked at the highest release is as in the experiment at
4 of 4 shear rates. And the trend is right at all 17 neighbouring pairs of conditions: more
thrombin never gives less gel, and more flow never gives more.

This is the outcome the writer put down beforehand (section 7 of the prediction note), with one
condition different. Nothing in the model was changed and nothing was run again.

## 1. The run

The author made the run once, on 29 December 2026, on the second machine (Windows, Julia 1.13.5):

    julia --project=. -t 4 scripts\fibrin_experiment.jl

In the terminal the push of f4177f2 stands directly above this command. The text the run
printed reached the session that wrote the rule at 21:35 UTC, complete. All twelve conditions
were computed; no line is marked FAILED.

The report is in `refs/fibrin_experiment_working/runs/fibrin_experiment.txt`, as the script
writes it into `results/`. It was cut out of the terminal text, which is the report with
fourteen lines more: the number of threads, one line for each condition as it finished, and the
line that names the files written. Those fourteen are in `runs/terminal_lines.txt`. The script
also wrote `results/fibrin_experiment.csv`, with the figures of each run in full. That file is
on the machine that made the run and has not been seen here. (Added on 30 December 2026: the
author printed the file, and it is in `runs/fibrin_experiment.csv` now. At every row it is the
run of this report: `refs/fibrin_slower_results.md`, section 4.1.)

A report in `results/` on the machine that made it can be set beside the copy here, and should
give `same: identical`:

    julia --project=. test/regress.jl compare results/fibrin_experiment.txt refs/fibrin_experiment_working/runs/fibrin_experiment.txt

**How long it took.** The twelve conditions cost 3960 s of computing between them, on four
threads. The longest, 100 1/s at the highest release, cost 2517 s (42 minutes) by itself; 100
and 50 1/s at the middle release cost about 500 s each. The prediction note said "a few
minutes, perhaps twenty". That was too low: the run as a whole took at least 42 minutes. A
channel that is narrowed and stays open costs the most, as that note had said; by how much was
not foreseen.

## 2. Against the rule

What the experiment recorded and what the model gave at each condition, experiment / model.
The release is in nmol/um^2/s. "Open": the flow was not blocked. The thickness is the gel on
the wall that releases thrombin, in the window of the rule (0 to 500 um from where thrombin
first enters), in a channel 50 um tall.

| Wall shear rate, 1/s | Release 1e-13 | Release 1e-12 | Release 1e-11 |
|---|---|---|---|
| 10 | Film / gel 22 um, open **(miss)** | Gel / blocked at 7.4 s | Gel / blocked at 3.8 s |
| 25 | Film / no gel | Mat / blocked at 21.3 s **(miss)** | Gel / blocked at 3.9 s |
| 50 | Film / no gel | Mat / gel 19 um, open **(miss)** | Gel / blocked at 4.8 s |
| 100 | Film / no gel | Mat / gel 8 um, open **(miss)** | Mat / gel 31 um, open **(miss)** |

**Question 1, which decides: where did a three-dimensional gel form?** The model has a thick
gel or a blocked channel at 4 of the 4 conditions where the experiment had a gel, and no gel or
a thin one at 3 of the 8 where it had a film or a mat. The marks were at least 3 of 4 and 7 of
8 for "agrees", and at least 2 of 4 and 5 of 8 for "agrees in part". **It does not agree.** The
five misses:

| Wall shear rate, 1/s | Release, nmol/um^2/s | Experiment | Model |
|---|---|---|---|
| 10 | 1e-13 | Film | a gel 22 um thick; flow at the end 98.6% of the start |
| 25 | 1e-12 | Mat | blocked at 21.3 s, with 35 um of gel in the window |
| 50 | 1e-12 | Mat | a gel 19 um thick; flow at the end 99.6% of the start |
| 100 | 1e-12 | Mat | a gel 8 um thick; flow at the end 100.0% of the start |
| 100 | 1e-11 | Mat | a gel 31 um thick; flow at the end 98.4% of the start |

All five are of the kind "the model gels too easily"; none is of the kind "too hard". The two
counts are the same with the gel read over the release stretch alone (4 of 4 and 3 of 8) and
with 5 um in place of 2 um (4 of 4 and 3 of 8), and no open run is within one cell of the 2 um
mark. The verdict does not hang on whether a run was blocked either: each of the five blocked
runs has at least 35 um of gel in the window. Where the model has a gel it is no thin layer:
8 to 50 um in a channel 50 um tall.

**Question 2: was the channel blocked at the highest release?** In the experiment at 10, 25
and 50 1/s and not at 100 1/s. In the model the same, at 4 of 4: **holds**. The times do not.
At 25 1/s the experiment's channel was blocked "within 2-3 min" and the model's after 3.9 s,
which is not within the 60 to 300 s that counted as a factor of two. The paper's time is 31 to
46 times the model's. The model's other two were blocked after 3.8 s (10 1/s) and 4.8 s (50
1/s). At the two lower releases, where the paper reports no blocked channel, the model was
blocked at 2 of 8 conditions: 10 1/s at the middle release after 7.4 s, and 25 1/s at the
middle release after 21.3 s.

**Question 3: the trend.** Not less gel with more thrombin at one shear rate: 8 of 8
neighbouring pairs. Not more gel with more flow at one release: 9 of 9. Together 17 of 17.

**The transport alone.** Thrombin with no gel at the lowest release: 29.6, 21.4, 16.8 and 13.2
nM at the wall at 10, 25, 50 and 100 1/s, the figures that section 6 of the prediction note
gave before the run. The paper's own simulation has 25 to 45 nM. The ratios at the two ends are
1.89 and 1.52, within the factor of two.

## 3. What this result hangs on

1. **Where the blocking happened.** In 10 of the 12 runs gel, or fibrin past the gel point or
   still rising, reaches the end of the computed channel, 500 um after the release stretch.
   Of the five blocked runs, two were blocked in the last cells of that channel (25 1/s at the
   middle release and 50 1/s at the highest), two more past the window of question 1, and one
   inside it. So whether and when a run is blocked can depend on the 500 um computed, as the
   prediction note said (its section 5, point 5). Question 2 is exposed to this, at 50 1/s
   directly. Question 1 is not: it reads a fixed window, and every blocked run has a thick gel
   there as well.
2. **The three runs with no gel** (the lowest release at 25, 50 and 100 1/s) are among those
   ten. For a run with no gel the script's mark means that at the end of the computed channel
   the fibrin along the wall was still rising, or that fibrin away from the wall was past the
   gel point; the report does not say which. "No gel" means none within 750 um of where
   thrombin first enters. The experiment's channel runs on after the crossing for a length the
   paper does not give.
3. **The thrombin of the experiment may be less than the stated releases give** (the
   prediction note, section 5, point 1), by up to three times in this model. That would
   account for part of the misses.
4. **The temperature of the experiment is not stated** (the same section, point 2). The
   model's rate constants are for 37 C. This too would account for part of the misses.
5. **One run.** Nothing was varied: not the length computed, not the assumed length of the
   resistors, not the grid.
6. **The paper was read through a tool**, and its figures and supporting material were not
   read.

Points 3 and 4 were written down before the run as working "for a gel in the model". They may
explain part of a miss of this kind. They are no reason to read the result otherwise: the rule
was fixed with them in view.

## 4. What the writer expected, and what was wrong

Expected (section 7 of the prediction note): 4 of the 4 gels and about 2 of the 8 others, "does
not agree", every miss in the direction "gels too easily". The run: 4 of 4 and 3 of 8, does not
agree, every miss in that direction. One condition differs. At 25 1/s and the lowest release
the writer expected a gel, from an estimate by hand of 4 uM of fibrin at the wall against a gel
point of 1.8 uM. The run has no gel there, so that estimate was more than twice too high. The
time the run would take was underestimated as well (section 1).

## 5. What this changes, and what may be said

The prediction note fixed this beforehand (its section 8): if the model does not agree, say
so, with the direction of the misses; and if it gels too easily at the lowest release, the
closures of step 4, which use that release, rest on a gel rule this experiment does not
support, and anything shown from step 4 must say so.

At the lowest release, which is the full release of the model's own switch, the model gels too
easily at one of the four shear rates (10 1/s: a gel 22 um thick where the experiment had a
film) and reads as the experiment does at the other three. At the next release it gels too
easily at three of four. So that condition is met.

May be said:

- The fibrin part of the model was set against a published flow experiment at twelve
  conditions, with nothing fitted and by a rule fixed before the run. It does not agree on
  where a three-dimensional gel forms: it gels at every condition where the experiment did,
  and at five of the eight where the experiment did not.
- It blocks a channel in seconds where the experiment took minutes.
- It has the experiment's pattern of which channels are blocked at the highest release, and
  the experiment's trend with thrombin and with flow at all 17 neighbouring pairs of
  conditions.
- Its thrombin, with no fibrin, is within a factor of two of the paper's own simulation.
- So the step from "clotting has started" to "the vessel is blocked" (step 4) rests on a gel
  rule that gels too easily in the one experiment it has been set against. The step 4 note had
  said that this might be so (its section 3 and its limitation 4).

May not be said:

- That the fibrin model has been validated, or that it agrees with an experiment.
- Any closing time of step 4, in seconds, as a prediction.
- That a given share of started vessels closes. The bracket of step 4 (27% to 68%) may be
  shown only together with this result.
- That this experiment shows tumour vessels stay open. It has fibrinogen and thrombin in
  buffer, in one channel 50 um tall: no platelets, no plasma, no red cells.
- That the model has been tested in blood or in tissue.

The abstract's own limits say that "clotting onset is equated with blockage" and that
platelets are absent. Step 4 is the model's attempt to go beyond the first of those, and this
is the first check of it against a measurement. It does not pass. No number of the abstract
changes: its necrosis figures equate the start of clotting with blockage and do not use the
fibrin part.

## 6. Read after the run: the same table one release lower

This section is no part of the rule and is not a test. It was seen after the run, in the run's
own table. Nothing was run for it in the experiment's channel.

The misses line up. At each shear rate the model first has a three-dimensional gel at a lower
release than the experiment does (releases in nmol/um^2/s):

| Wall shear rate, 1/s | Experiment | Model |
|---|---|---|
| 10 | 1e-12 | 1e-13 or lower |
| 25 | 1e-11 | 1e-12 |
| 50 | 1e-11 | 1e-12 |
| 100 | none up to 1e-11 | 1e-12 |

The steps of the experiment are a factor of ten apart, so this says "about ten times" and no
better: between one and a hundred times at 25 and 50 1/s, more than ten times at 100 1/s, and
any factor above one at 10 1/s.

In the model this has a plain meaning. Nothing inactivates thrombin in these runs, so thrombin
is in proportion to the release everywhere; and fibrin forms at a rate in proportion to
thrombin times the rate constant kcat. A model with a tenth of the kcat at one release is
therefore the same computation as this model at a tenth of that release: the same fibrin, the
same gel, the same times. This was checked in a small made-up channel, in four cases with and
without gel: the same gel cells, the same times, and fibrin equal to within 1e-14 uM
(`refs/fibrin_experiment_working/tenth_rate_is_tenth_release.jl` and `.txt`). That channel is
not the experiment's. So the columns of this run at the two lower releases are what a model
that forms fibrin ten times more slowly gives at the two higher ones:

| Wall shear rate, 1/s | 1e-12: experiment / model at 1e-13 | 1e-11: experiment / model at 1e-12 |
|---|---|---|
| 10 | Gel / gel 22 um, open | Gel / blocked at 7.4 s |
| 25 | Mat / no gel | Gel / blocked at 21.3 s |
| 50 | Mat / no gel | Gel / gel 19 um, open |
| 100 | Mat / no gel | Mat / gel 8 um, open **(miss)** |

Read so, at the eight conditions it covers: 4 of the 4 gels and 3 of the 4 others, where the
run as made has 4 of 4 and 0 of 4 at the same eight. The channels at the highest release would
be blocked or open as in the experiment at 3 of 4; at 50 1/s the model would have a gel 19 um
thick and an open channel, where the experiment's was blocked. At 25 1/s it would be blocked
after 21.3 s, and the paper's 2 to 3 minutes are still 5.6 to 8.5 times that. The four
conditions at the lowest release are not covered, because the model was not run at 1e-14.

Why this is written down: "ten times slower" was not found here. The step 4 note of 15
November computed that case (its section 5.5, kcat divided by ten), because clinical clotting
times are about 10 to 25 times longer than the model's gel times, and it called that case "the
realistic case rather than a pessimistic one" (its section 3). With it, by that note, a vessel
of ordinary length does not close: at half the threshold shear rate the gel point is reached
3.6 mm after the tissue factor. So two separate lines, the clinical times and now this
experiment, point the same way, and of the cases the step 4 note lays out it is the slower one
they speak for. That is a reading after the fact, with four of the twelve conditions missing
and one miss among the eight. It is not a result.

## 7. What could come next; none of it is started

1. **The four missing conditions of section 6**: this model at a release of 1e-14 at the four
   shear rates, which is the slower model at the experiment's lowest release. With them the
   slower case can be read against all twelve conditions by the same marks. That would be a
   calibration, with its one number taken from the step 4 note, and no longer a test. It needs
   its own note, written and pushed before those runs. (That note was written the same day:
   `refs/fibrin_slower_prediction.md`. It runs the slower model at all twelve conditions,
   which gives the four missing ones and checks the step above in the experiment's channel.
   Added on 30 December 2026: that run has been made. The four conditions have no gel, and the
   step holds: `refs/fibrin_slower_results.md`.)
2. **How far the blocking depends on the length computed** (section 3, point 1): the blocked
   runs again with a longer channel after the release stretch.
3. **The csv file of this run.** It has the fibrin at the wall as a share of the fibrinogen,
   which says how far the three runs with no gel were from the gel point. (Added on 30
   December 2026: 19.14%, 9.30% and 4.52% of the fibrinogen at 25, 50 and 100 1/s, where a gel
   needs 20%. The first is 95.7% of the way there: `refs/fibrin_slower_results.md`,
   section 4.2.)
4. **What would settle the factor**: the paper's figures and supporting material, read by a
   person.

Nobody but the writer has checked this note.

## 8. Source

According to PubMed: Neeves KB, Illing DAR, Diamond SL. Thrombin flux and wall shear rate
regulate fibrin fiber deposition state during polymerization under flow. Biophys J
2010;98(7):1344-1352. PMID 20371335. https://doi.org/10.1016/j.bpj.2009.12.4275

How the paper was read, and what of it was not read, is in section 2 of the prediction note.
