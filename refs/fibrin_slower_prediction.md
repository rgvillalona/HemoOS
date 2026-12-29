# The fibrin test once more, with fibrin forming ten times more slowly: what is known before the run

Written on 29 December 2026, after the first run of the fibrin test
(`refs/fibrin_experiment_results.md`) and before the run described here. The rule of the first
run (`refs/fibrin_experiment_prediction.md`) is not changed by this note, and neither is its
result.

## In short

The first run did not agree with the experiment: the model forms gel too easily. Read after
the fact, its misses fit fibrin forming about ten times more slowly, a case the step 4 note
had worked out on 15 November from clinical clotting times. This note sets that case against
the same twelve conditions.

- **It is a calibration, not a test.** The experiment's table and the first run have both been
  seen, and they are part of why this case was picked. Eleven of the twelve readings of this
  run are known before it is made (section 3). It cannot come out as "does not agree".
- **One reading is still open:** 10 1/s at the lowest release. The writer expects no gel
  there. Then the script prints AGREES for question 1 (4 of the 4 gels, 7 of the 8 others).
  With a thick gel there it prints AGREES IN PART (4 of 4 and 6 of 8).
- **What the run does test** is the step the results note leaned on in its section 6: that a
  tenth of the rate is a tenth of the release. Eight rows must come out as the first run's
  rows one release lower, figure for figure. Until now that was checked only in a small
  made-up channel.
- **The whole expected report is written down** before the run
  (`refs/fibrin_experiment_working/slower10_expected.txt`). The check afterwards is one
  compare command.

## 1. Why ten, and why this is not a test

The ten was not found in this experiment. The step 4 note of 15 November 2026 computed a
"slower gelation" case with kcat divided by ten (its section 5.5), because clinical thrombin
clotting times are about 10 to 25 times longer than the model's gel times (its section 3;
laboratory procedure sheets, grade B; 3 to 9 times if the reagent is diluted to a third in the
plasma, which has not been read). It called that "the realistic case rather than a pessimistic
one".

But the choice to set that case against this experiment was made after the first run, whose
misses pointed to "about ten" (the results note, section 6). So the experiment has been used
twice: once as a test, which the model as it is did not pass, and now to see whether a factor
suggested partly by that same table fits it. A factor picked that way cannot be tested on the
table that suggested it. What this run can show is that the experiment does not speak against
the slower case. That is all "AGREES" means in its report.

The first rule foresaw this step and named it (its section 8): "A later step may fit one
constant of the gel rule to this experiment. That would be a calibration and no longer a test,
and it gets its own note, written before its own runs." This is that note.

Only the factor ten is covered by it. No other factor is to be run and compared before this
result is on record. Trying several and keeping the best would be fitting, and would need its
own note.

## 2. What is run

    julia --project=. -t 4 scripts/fibrin_experiment.jl slower=10

The twelve conditions of the first run in the same channel, on the same grid, read in the same
window by the same marks. One constant is changed: kcat, the rate at which thrombin turns
fibrinogen into fibrin, is 8.4 1/s in place of 84 1/s. Km, the gel point, the diffusivities,
the releases and the flow are as they were. The option `slower=N` was added to the script
after the first run; without it the script does what it did then (section 6).

It writes `results/fibrin_experiment_slower10.txt` and `.csv`, and leaves the first run's two
files alone.

## 3. What is known before the run

### 3.1 Eight rows, exactly

Nothing inactivates thrombin in these runs, so thrombin everywhere is in proportion to the
release; and fibrin forms at a rate in proportion to thrombin times kcat. The time step does
not depend on either. So the model with a tenth of the kcat at one release is the same
computation as the model of the first run at a tenth of that release: the same fibrin, the
same gel, the same flow, the same times.

The first run has the model at 1e-13 and 1e-12. Those eight rows are therefore the rows of
this run at 1e-12 and 1e-11, shear rate for shear rate.

**The mark:** at each of the eight, the same reading, and every printed figure the same or one
step of its last printed digit away (0.1 s, 1 um, 0.1% of the flow, and 5 um, one cell, for
the place of the narrowest opening). One step is allowed because the two computations round
differently in the sixteenth digit, and a gel cell could form one time step earlier or later.
The writer expects every figure the same.

### 3.2 Three rows, by an argument

At the lowest release the first run had no gel at 25, 50 and 100 1/s. With no gel the flow and
the thrombin are the same in the slower model, and where less than a fifth of the fibrinogen
has been used, as at a wall with no gel, a tenth of the rate constant makes less fibrin. So
these three have no gel in this run either. A gel at any of them would mean the argument or
the script is wrong.

### 3.3 One row, by an estimate

At 10 1/s and the lowest release the first run had a gel 22 um thick. Whether the slower model
has one there is the one thing this run can still decide.

The writer's estimate: **no gel.** It comes from a separate calculation in Python that shares
no code with the model (`refs/fibrin_experiment_working/wall_fibrin_estimate.py`, output in
`wall_fibrin_estimate.txt`): the steady state of the same equations with no gel, marched along
the channel on a grid four times finer across. In the model a gel starts where the fibrin in a
cell at a wall reaches 1.8 uM (20% of the fibrinogen).

How the estimate does on what is already known, the model as it is at the lowest release:

| Wall shear rate, 1/s | Window 0 to 500 um, uM | Whole wall to 750 um, uM | Share of the gel point | The first run |
|---|---|---|---|---|
| 10 | 4.10 | 4.38 | 243% | thick gel |
| 25 | 1.65 | 1.72 | 96% | no gel |
| 50 | 0.81 | 0.84 | 47% | no gel |
| 100 | 0.40 | 0.41 | 23% | no gel |

Its thrombin alone is within 1.9% of the four figures the first run printed, and it has gel or
no gel right at these four. At 25 1/s it is close to the line, so that row proves little.

The same for the slower model at the lowest release, which is what this run adds:

| Wall shear rate, 1/s | Window 0 to 500 um, uM | Whole wall to 750 um, uM | Share of the gel point | Expected |
|---|---|---|---|---|
| 10 | 0.47 | 0.51 | 28% | no gel |
| 25 | 0.17 | 0.18 | 10% | no gel |
| 50 | 0.08 | 0.09 | 5% | no gel |
| 100 | 0.04 | 0.04 | 2% | no gel |

At 10 1/s the fibrin at the wall is put at 0.51 uM, 28% of the gel point: a gel would need 3.5
times as much. The same figures came out on a grid twice as fine each way.

If the estimate is right, the csv file of this run has 5.6, 2.0, 0.9 and 0.5 in the column
`wall_fibrin_percent_of_fibrinogen` at the lowest release, for 10, 25, 50 and 100 1/s. No mark
is set on those four figures: how close the estimate comes to the model's own wall fibrin is
not known yet (section 7, point 2).

The writer's estimate by hand before the first run was wrong at one condition (25 1/s at the
lowest release: a gel was expected and none came). This estimate would have had that one
right, narrowly.

### 3.4 The report that follows

With those twelve rows the script's own counting gives, by the marks of the first rule:

| Wall shear rate, 1/s | Release 1e-13 | Release 1e-12 | Release 1e-11 |
|---|---|---|---|
| 10 | Film / no gel | Gel / gel 22 um, open | Gel / blocked at 7.4 s |
| 25 | Film / no gel | Mat / no gel | Gel / blocked at 21.3 s |
| 50 | Film / no gel | Mat / no gel | Gel / gel 19 um, open |
| 100 | Film / no gel | Mat / no gel | Mat / gel 8 um, open **(miss)** |

- **Question 1:** 4 of the 4 gels and 7 of the 8 others: AGREES. One miss, at 100 1/s and the
  highest release: a gel 8 um thick where the experiment had a mat.
- **Question 2:** the same as the experiment at 3 of 4: HOLDS IN PART. At 50 1/s the model's
  channel stays open with a gel 19 um thick, where the experiment's was blocked. At 25 1/s the
  model is blocked at 21.3 s, and the paper's 2 to 3 minutes are 5.6 to 8.5 times that: not
  within a factor of two. No channel is blocked at the two lower releases (the first run: 2).
- **Question 3:** 17 of 17.
- **Thrombin alone:** the four figures of the first run, since no fibrin is in them.

The expected report, line for line, is `refs/fibrin_experiment_working/slower10_expected.txt`.
It was put together by `slower10_expected.jl` in that folder, which runs no simulation: it
takes the eight rows from the saved report of the first run, sets the other four to "no gel",
and passes them through the script's own functions. As a check on itself it first rebuilds the
first run's report from its own twelve rows; that came out the same as the saved file, all 60
lines. The counts above were recounted from the expected report by the separate tally
(`check_fibrin_run.py`, with `counts`): no line differs.

## 4. How the run is read

In this order, by `refs/fibrin_experiment_working/check_slower_run.py`:

1. **The eight rows** against the mark of section 3.1. If they fail it, section 6 of the
   results note is wrong as it stands and is corrected, and nothing more is read from this run
   until the cause is known.
2. **The three rows** of section 3.2. The same if any has a gel.
3. **Thrombin alone** must be the first run's four figures. The same if it is not.
4. **The open row.** No gel or a thin one: question 1 reads AGREES. A thick gel or a blocked
   channel: AGREES IN PART, and the estimate of section 3.3 was wrong by more than three
   times, which is said first.

The first result is reported with this one every time: the model as it is, by the rule fixed
beforehand, does not agree with the experiment.

## 5. What may be said afterwards

If points 1 to 3 hold and the open row has no gel:

- that the fibrin model as built forms gel too easily in this experiment (the first result);
- that with fibrin forming ten times more slowly its gel and no gel are the experiment's at 11
  of the 12 conditions, and that this is a calibration: the factor was written down on 15
  November from clinical clotting times, and was set against this experiment only after the
  first run pointed to it;
- that the slower model is still not right about time or about blocking: blocked in 21 s at 25
  1/s where the experiment took 2 to 3 minutes, an open channel at 50 1/s where the
  experiment's was blocked, a gel 8 um thick at 100 1/s where the experiment had a mat;
- that of the cases the step 4 note lays out, the slower one is the one this experiment goes
  with, and that in it fibrin alone does not close a vessel of ordinary length at the model's
  own thrombin release (that note, section 5.5). So the limit the abstract states, that the
  start of clotting is taken as blockage, stays a limit: the fibrin part does not remove it.

If the open row has a thick gel, "11 of the 12" becomes "10 of the 12", the word is "in part",
and the rest stands.

**Not to be said**, whatever the run gives:

- that the fibrin model is validated, or that it agrees with the experiment, without the word
  calibration and the first result beside it;
- that the true factor is ten: the experiment's releases are a factor of ten apart, and one
  factor was run;
- that it is the rate constant that is wrong. Only the product of the rate constant and the
  thrombin release enters these runs. Less thrombin in the experiment than the stated releases
  give, a temperature below the 37 C of the model's constants, or the time fibrin takes to
  polymerise, which the model does not have, would each do the same (the results note, section
  3, points 3 and 4);
- that tumour vessels stay open: the experiment has no platelets, no plasma and no cells;
- that any number of the abstract changes. None uses the fibrin part.

## 6. What was run before this note was committed

- **The script's self-test**, with and without the option (made-up cases in a small channel,
  not the experiment): without it the two files written and the text printed are the same as
  before the option was added, apart from the seconds of computing; `slower=1` prints the same
  as no option; six wrong ways of giving the option are refused.
- **The first run's report rebuilt** from its own rows by the changed script's functions: the
  same as the saved file, all 60 lines (section 3.4).
- **The estimate** of section 3.3, in Python.
- **The checking script** of section 4, on the expected report (all points hold, no line
  differs) and on five copies of it altered by hand: one figure one step away (holds, to the
  last digit), one figure far away (fails), a changed reading (fails), a gel in one of the
  three rows (flagged), a thick gel in the open row (read as a miss).

The model was not run in the experiment's channel with the slower rate, or at a release of
1e-14, before this note was committed.

## 7. What this cannot settle

1. **One factor, one run.** Which factors the experiment allows has not been worked out.
2. **One of the eleven known readings is close to the line.** At 25 1/s and the middle release
   this run repeats the first run's 25 1/s at the lowest release, where there was no gel. The
   estimate puts the wall fibrin there at 92% of the gel point in the window and 96% at the
   end of the computed wall. A little more channel, release or a different grid could turn it,
   and the count would then be 6 of 8. The first run's csv file has the model's own figure
   (the column `wall_fibrin_percent_of_fibrinogen`; the estimate says 19.1, 9.3 and 4.5 at 25,
   50 and 100 1/s, where a gel needs 20). That file has not been seen.
3. **Blocking still depends on the 500 um computed** (the results note, section 3, point 1).
   Of the two channels expected to be blocked, one is blocked past the window and one in the
   last cells of the computed channel.
4. **The paper was read through a tool**, and its figures and supporting material were not
   read. That is as in the first rule.

Nobody but the writer has checked this note.

## 8. Run it

The order matters. The first result is pushed first, as the first rule asked (its section 9:
nothing is to be run again "before the first result is on record"). Then this note is pushed.
Then:

    julia --project=. -t 4 scripts/fibrin_experiment.jl slower=10

About 10 to 15 minutes on four cores. This estimate rests on measured times: eight of the
twelve runs are computations the first run already made, which took 4, 38, 491 and 502 s and
55, 49, 90 and 181 s there; the other four are expected to have no gel, and the first run's
runs with no gel took 49 to 181 s. The longest single run sets the least time, a little over 8
minutes. The estimate given for the first run was too low; that one had no measured times to
rest on.

Then compare with what was written down:

    julia --project=. test/regress.jl compare results/fibrin_experiment_slower10.txt refs/fibrin_experiment_working/slower10_expected.txt

`same: identical` means every line came out as expected. Anything else is looked at with the
checking script of section 4 before a word is said about it.

## 9. Source

According to PubMed: Neeves KB, Illing DAR, Diamond SL. Thrombin flux and wall shear rate
regulate fibrin fiber deposition state during polymerization under flow. Biophys J
2010;98(7):1344-1352. PMID 20371335. https://doi.org/10.1016/j.bpj.2009.12.4275
