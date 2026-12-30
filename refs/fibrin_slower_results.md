# The fibrin test with fibrin forming ten times more slowly: the run

30 December 2026. What was known of this run before it was made is in
`refs/fibrin_slower_prediction.md`, committed in 81a5d4a and pushed before the run (on GitHub
from 23:23:32 UTC on 29 December 2026). This note sets the run beside it. Every count below was
worked out a second time, from the table of the run's report, by `check_slower_run.py` and
`check_fibrin_run.py` in `refs/fibrin_experiment_working/`. Both were committed before the run
and share no code with the script. The figures of section 4 are from `check_slower_csv.py` in
that folder, written after the run. The tables of sections 2 to 4 are printed by those three;
none of them is typed.

## In short

**The run came out as it was written down before it was made, line for line.** Its report is
the expected one in all 64 lines.

**It is a calibration, not a test, and the first result stands beside it:** the fibrin model
as it is built, read by the rule fixed before its run, does not agree with the experiment. It
forms gel too easily (`refs/fibrin_experiment_results.md`).

- **With fibrin forming ten times more slowly, the model's gel and no gel are the experiment's
  at 11 of the 12 conditions.** It has a thick gel or a blocked channel at 4 of the 4
  conditions where the experiment had a gel, and no gel at 7 of the 8 where it had a film or a
  mat. By the marks of the first rule the script prints AGREES. The factor ten was written
  down on 15 November from clinical clotting times. It was set against this experiment only
  after the first run pointed to it, and eleven of the twelve readings were known before the
  run. That is why this is not a test.
- **The one reading the run could still decide came out as the writer expected:** no gel at
  10 1/s at the lowest release. The fibrin at the wall reaches 5.65% of the fibrinogen there,
  and a gel needs 20%.
- **What the run did test, held.** A tenth of the rate is a tenth of the release, in the
  experiment's channel: eight rows are the first run's rows one release lower, figure for
  figure as printed. In the full figures of the csv files 90 of 96 are the same to the last
  digit, and the other six differ by less than two parts in 10^15.
- **The slower model is still wrong about time and about blocking.** At 25 1/s it is blocked
  after 21.3 s, where the experiment took 2 to 3 minutes. At 50 1/s its channel stays open,
  where the experiment's was blocked. At 100 1/s it has a gel 8 um thick, where the experiment
  had a mat.
- **One of the eleven is close to the line.** At 25 1/s and the middle release the fibrin at
  the wall stands at 95.7% of what a gel needs at the end of the computed channel, and it is
  still rising there. The prediction note said so; the csv file now has the model's own
  figure. If that reading turned, the count would be 6 of 8 and the word "in part".
- **Nothing in the abstract changes.** Of the cases the step 4 note lays out, the slower one
  is the one this experiment goes with, and in it fibrin alone does not close a vessel of
  ordinary length at the model's own thrombin release. So the limit the abstract states, that
  the start of clotting is taken as blockage, stays a limit. The fibrin part does not remove
  it.

## 1. The run

The author made the run once, on the second machine (Windows, Julia 1.13.5):

    julia --project=. -t 4 scripts\fibrin_experiment.jl slower=10

GitHub has the push of 81a5d4a at 23:23:32 UTC on 29 December 2026. The text of the author's
terminal, as it reached the session that wrote the prediction at 01:07 UTC on 30 December,
showed that push and after it no run with `slower=10`. The text of the run reached that session
at 01:52 UTC, complete. So the run came after the push, and it ended before 01:52 UTC. All
twelve conditions were computed; no line is marked FAILED.

What is kept, in `refs/fibrin_experiment_working/runs/`:

| File | What it is |
|---|---|
| `fibrin_experiment_slower10.txt` | The report, as the script writes it into `results/`. Cut out of the terminal text. |
| `terminal_lines_slower10.txt` | The fourteen lines the terminal had and the report has not: the number of threads, one line for each condition as it finished, and the line that names the files written. |
| `fibrin_experiment_slower10.csv` | The figures of each condition in full, as the author printed the file in the terminal. |
| `fibrin_experiment.csv` | The same for the first run. That file had not been seen until now. |

Nothing else of the terminal text is kept.

On the machine that made the run the report was set beside the expected one, and gave `same:
identical`:

    julia --project=. test/regress.jl compare results/fibrin_experiment_slower10.txt refs/fibrin_experiment_working/slower10_expected.txt

The copy kept here is `slower10_expected.txt` byte for byte. Before the run, on the same
machine, the report of the first run had been set beside its saved copy in the same way, and
that gave `same: identical` too.

**How long it took.** The twelve conditions cost 1438 s of computing between them, on four
threads; the first run cost 3960 s. The longest condition took 415 s, just under 7 minutes. The
time of the run as a whole is not in the terminal text. It is at least those 7 minutes, and no
more than about 11 if none of the four threads stood idle while a condition waited. The
prediction note said about 10 to 15 minutes, and "a little over 8 minutes" for the longest
single condition. That second figure was too high. The eight computations the first run had
already made took 40, 45, 68 and 148 s and 4, 31, 415 and 408 s here, against 55, 49, 90 and
181 s and 4, 38, 491 and 502 s then: each as fast or faster, and the first run had its
42-minute condition running beside them. The four new conditions took 15, 40, 68 and 156 s.

## 2. Read in the order fixed beforehand

Section 4 of the prediction note fixed the order, and what happens if a point fails.

**1. The eight rows** that must be the first run's rows one release lower:

| Wall shear rate, 1/s | Release | First run's row at | Reads as | Its figures against that row |
|---|---|---|---|---|
| 10 | 1e-12 | 1e-13 | thick gel | the same, all of them |
| 10 | 1e-11 | 1e-12 | blocked | the same, all of them |
| 25 | 1e-12 | 1e-13 | no gel | the same, all of them |
| 25 | 1e-11 | 1e-12 | blocked | the same, all of them |
| 50 | 1e-12 | 1e-13 | no gel | the same, all of them |
| 50 | 1e-11 | 1e-12 | thick gel | the same, all of them |
| 100 | 1e-12 | 1e-13 | no gel | the same, all of them |
| 100 | 1e-11 | 1e-12 | thick gel | the same, all of them |

Rows with the same reading and every printed figure the same: 8 of 8. The mark allowed one
step of the last printed digit; none was needed.

**2. The three rows** that cannot have a gel, the lowest release at 25, 50 and 100 1/s: no gel
at 3 of 3.

**3. Thrombin alone**, which no rate of fibrin formation touches: 29.6, 21.4, 16.8 and 13.2 nM
at the wall at the lowest release, the four figures of the first run.

**4. The open row**, 10 1/s at the lowest release: no gel. No gel cell at either wall anywhere
in the computed channel, and the flow at the end is 100.0% of the start. The writer expected no
gel, from the separate estimate in Python (section 4.3 here).

**5. Against the report written before the run:** lines that differ, 0 of 64.

Points 1 to 3 hold, so by that section the run may be read.

## 3. The report, by the marks of the first rule

What the experiment recorded and what the slower model gave at each condition, experiment /
model. The release is in nmol/um^2/s. "Open": the flow was not blocked. The thickness is the gel
on the wall that releases thrombin, in the window of the rule (0 to 500 um from where thrombin
first enters), in a channel 50 um tall.

| Wall shear rate, 1/s | Release 1e-13 | Release 1e-12 | Release 1e-11 |
|---|---|---|---|
| 10 | Film / no gel | Gel / gel 22 um, open | Gel / blocked at 7.4 s |
| 25 | Film / no gel | Mat / no gel | Gel / blocked at 21.3 s |
| 50 | Film / no gel | Mat / no gel | Gel / gel 19 um, open |
| 100 | Film / no gel | Mat / no gel | Mat / gel 8 um, open **(miss)** |

**Question 1: where did a three-dimensional gel form?** A thick gel or a blocked channel at 4
of the 4 conditions where the experiment had a gel, and no gel at 7 of the 8 where it had a
film or a mat. By the marks (at least 3 of 4 and 7 of 8) the script prints AGREES. In this
report that word means only that the experiment does not speak against the slower case; the
prediction note fixed that meaning before the run (its section 1). The one miss:

| Wall shear rate, 1/s | Release, nmol/um^2/s | Experiment | Model |
|---|---|---|---|
| 100 | 1e-11 | Mat | a gel 8 um thick; flow at the end 100.0% of the start |

It is of the kind "gels too easily". The two counts are the same with the gel read over the
release stretch alone (4 of 4 and 7 of 8) and with 5 um in place of 2 um (4 of 4 and 7 of 8),
and no open run is within one cell of the 2 um mark. The two blocked runs have at least 35 um
of gel in the window as well, so the count does not hang on whether a run was blocked.

**Question 2: was the channel blocked at the highest release?** In the experiment at 10, 25 and
50 1/s and not at 100 1/s. In the slower model at 10 and 25 1/s and not at 50 or 100 1/s: the
same at 3 of 4, HOLDS IN PART. At 50 1/s the model's channel stays open with a gel 19 um thick
and the flow at the end at 99.6% of the start. At 25 1/s it is blocked after 21.3 s, which is
not within the 60 to 300 s that counted as a factor of two: the paper's 2 to 3 minutes are 5.6
to 8.5 times that. At the two lower releases, where the paper reports no blocked channel, the
slower model is blocked at 0 of 8 conditions. Of its two blocked channels one is blocked 535 um
from the start of the release stretch, past the window, and one at 748 um, in the last cells of
the computed channel.

**Question 3: the trend.** Not less gel with more thrombin at one shear rate: 8 of 8
neighbouring pairs. Not more gel with more flow at one release: 9 of 9. Together 17 of 17.

**The two runs side by side**, in the counts their own reports print:

| | The model as it is built: the test | Fibrin forming ten times more slowly: the calibration |
|---|---|---|
| Thick gel or blocked, where the experiment had a gel | 4 of 4 | 4 of 4 |
| No gel or a thin one, where the experiment had a film or a mat | 3 of 8 | 7 of 8 |
| Question 1, by the marks of the first rule | does not agree | agrees |
| Blocked or open at the highest release as in the experiment | 4 of 4: holds | 3 of 4: holds in part |
| Blocked at 25 1/s and the highest release after (the experiment: 2 to 3 minutes) | 3.9 s | 21.3 s |
| Blocked at the two lower releases, where the paper reports no blocked channel | 2 of 8 | 0 of 8 |
| The trend, neighbouring pairs that hold | 17 of 17 | 17 of 17 |

The slower model loses one thing the model as built had right: the blocked channel at 50 1/s
and the highest release.

## 4. What the csv files add

This section was read after the run, and no mark had been set on any of it. The script writes a
csv file beside each report, with every figure in full. The author printed both files in the
terminal after the run. The one of the first run had not been seen before.

### 4.1 The eight rows in full figures

Each csv file is the run of its report: at 12 of 12 rows the reading is the report's and the
eight figures of the row round to what the report prints, for both runs.

A report prints two to four digits. In the csv files the same eight rows have 12 figures each,
as the computer holds them, with up to 17 digits:

| Wall shear rate, 1/s | Release | First run's row at | Of 12 figures, the same to the last digit | Largest difference in the others |
|---|---|---|---|---|
| 10 | 1e-12 | 1e-13 | 11 | 2.4e-16 of the figure, in `wall_fibrin_percent_of_fibrinogen` |
| 10 | 1e-11 | 1e-12 | 11 | 5.0e-16 of the figure, in `wall_fibrin_percent_of_fibrinogen` |
| 25 | 1e-12 | 1e-13 | 11 | 1.5e-15 of the figure, in `wall_fibrin_percent_of_fibrinogen` |
| 25 | 1e-11 | 1e-12 | 11 | 1.8e-15 of the figure, in `wall_fibrin_percent_of_fibrinogen` |
| 50 | 1e-12 | 1e-13 | 12 | none differ |
| 50 | 1e-11 | 1e-12 | 11 | 6.5e-16 of the figure, in `wall_fibrin_percent_of_fibrinogen` |
| 100 | 1e-12 | 1e-13 | 12 | none differ |
| 100 | 1e-11 | 1e-12 | 11 | 6.5e-16 of the figure, in `wall_fibrin_percent_of_fibrinogen` |

Figures the same to the last digit: 90 of 96. The other six are all in one column, the fibrin
at the wall, and differ by at most 1.8e-15 of the figure, which is the rounding of the
sixteenth digit. The readings are the same at 8 of 8. Thrombin alone is the first run's at the
same release, to the last digit, at 12 of 12 conditions.

So in the experiment's channel the model with a tenth of the rate at one release is the model
as built at a tenth of that release, as far as a computer's arithmetic can show. Section 6 of
the first results note leaned on that step, and until now it had been checked only in a small
made-up channel.

### 4.2 How far each run with no gel was from a gel

A gel starts where the fibrin in a cell reaches 20% of the fibrinogen. The csv files have the
largest fibrin along the releasing wall at the end of each run. The figure means this only in a
run with no gel.

| Run | Wall shear rate, 1/s | Release | Largest fibrin at the releasing wall, % of the fibrinogen | % of what a gel needs | Marked by the script as reaching the end of the computed channel |
|---|---|---|---|---|---|
| first | 25 | 1e-13 | 19.14 | 95.7 | yes |
| first | 50 | 1e-13 | 9.30 | 46.5 | yes |
| first | 100 | 1e-13 | 4.52 | 22.6 | yes |
| slower=10 | 10 | 1e-13 | 5.65 | 28.3 | yes |
| slower=10 | 25 | 1e-13 | 2.01 | 10.0 | yes |
| slower=10 | 50 | 1e-13 | 0.95 | 4.8 | yes |
| slower=10 | 100 | 1e-13 | 0.46 | 2.3 | yes |
| slower=10 | 25 | 1e-12 | 19.14 | 95.7 | yes |
| slower=10 | 50 | 1e-12 | 9.30 | 46.5 | yes |
| slower=10 | 100 | 1e-12 | 4.52 | 22.6 | yes |

Two things stand out.

The four rows this run adds are far from a gel: 28%, 10%, 5% and 2% of what a gel needs. The
open row is the 28%.

One row is close: 25 1/s at the middle release, at 95.7% of what a gel needs. It is the same
computation as the first run's 25 1/s at the lowest release.

Every row of the table is marked by the script as reaching the end of the computed channel. For
a run with no gel that mark means that the fibrin along the wall is largest in the last cell
and still rising there, or that fibrin away from the wall is past the gel point at the end; the
report does not say which. The estimate of section 4.3 does. In it the fibrin at the wall is
largest at the very end of the computed channel in these rows, and the model's figure is the
estimate's figure there. So the fibrin at the wall is still rising where the computed channel
ends, and with more channel computed after the release stretch the close row could pass the
gel point.

A gel past the end of the window does not change how the row is read, unless it blocks the
channel or grows back into the window. Whether it would was not run. If the row turned, the
count of this run would be 6 of 8, which by the marks is "agrees in part". The first run's
count would be 2 of 8 in place of 3 of 8, and its verdict would not change.

### 4.3 The separate estimate against the model's own figure

The prediction note took "no gel" at the open row from a separate calculation in Python
(`wall_fibrin_estimate.py`): the steady state of the same equations with no gel, marched along
the channel in other code on a finer grid. It said what the csv files should show if it was
right, at seven conditions with no gel. No mark was set on those figures.

| Run | Wall shear rate, 1/s | Release | Estimate, as written before the run | The same calculation, more digits | Where along the wall the estimate has it, um | The model, from the csv | Estimate against the model |
|---|---|---|---|---|---|---|---|
| first | 25 | 1e-13 | 19.1 | 19.129 | 750 | 19.140 | -0.06% |
| first | 50 | 1e-13 | 9.3 | 9.291 | 750 | 9.297 | -0.07% |
| first | 100 | 1e-13 | 4.5 | 4.512 | 750 | 4.516 | -0.09% |
| slower=10 | 10 | 1e-13 | 5.6 | 5.646 | 750 | 5.655 | -0.15% |
| slower=10 | 25 | 1e-13 | 2.0 | 2.007 | 750 | 2.008 | -0.07% |
| slower=10 | 50 | 1e-13 | 0.9 | 0.950 | 750 | 0.951 | -0.08% |
| slower=10 | 100 | 1e-13 | 0.5 | 0.456 | 750 | 0.456 | -0.09% |

The estimate was written with one decimal. Rounded to that, the model's figure is the
estimate's at 5 of 7 and one step of that digit away at the other two. Printed with more digits
after the run, the same calculation is within 0.15% of the model at all seven. In the estimate
the fibrin at the wall is largest at the end of the computed channel, 750 um from the start of
the release stretch, at all seven.

That is a check of the arithmetic: where no gel forms, two separate codes solve the same
equations to the same figure, and the model after 300 s is at that steady state to within the
same 0.15%. It says nothing on whether the equations are those of the experiment. One writer
wrote both codes.

## 5. What the writer expected, and what came

| Expected before the run | What came |
|---|---|
| The report, line for line (`slower10_expected.txt`) | The same, 64 of 64 lines |
| The eight rows the first run's rows one release lower, every figure the same | So, 8 of 8 |
| No gel at 25, 50 and 100 1/s at the lowest release | No gel at 3 of 3 |
| No gel at 10 1/s at the lowest release, from the estimate | No gel |
| There, fibrin at the wall 5.6% of the fibrinogen | 5.65% |
| About 10 to 15 minutes; the longest condition a little over 8 minutes | The longest condition 6.9 minutes; the whole run not timed |

Nothing came out against what was written down. With eleven of twelve readings known
beforehand that is not a surprise, and it is not evidence for the slower case. It is evidence
that the script does what the prediction note says it does.

## 6. What this result hangs on

1. **It is a calibration.** The factor was suggested partly by the table it is set against.
   One factor was run, once.
2. **One reading is close to the line** (section 4.2). The "11 of 12" has one condition that
   is 4.3% short of a gel at the end of the computed channel.
3. **Blocking depends on the 500 um computed after the release stretch.** In 11 of the 12 runs
   gel, or fibrin past the gel point or still rising, reaches the end of the computed channel.
   One of the two blocked channels is blocked in its last cells. Question 2 is exposed to
   this; question 1 reads a fixed window.
4. **Only the product of the rate constant and the thrombin release enters these runs.** The
   run cannot tell fibrin that forms ten times more slowly from a tenth of the thrombin: less
   thrombin in the experiment than the stated releases give would make the same table. A
   temperature below the 37 C of the model's constants, or the time fibrin takes to
   polymerise, which the model does not have, would act in the same direction.
5. **The steps of the experiment are a factor of ten apart.** Which factors it allows has not
   been worked out. "Ten" is the one factor that was tried, not a measured one.
6. **The paper was read through a tool**, and its figures and supporting material were not
   read. That is as in the first rule.
7. **One writer.** Nobody but the writer has checked this note.

## 7. What may be said, and what may not

The prediction note fixed this before the run (its section 5), for the case that came: points
1 to 3 hold and the open row has no gel.

May be said:

- The fibrin model as built forms gel too easily in this experiment. That is the first
  result, by a rule fixed before its run, and it stands.
- With fibrin forming ten times more slowly its gel and no gel are the experiment's at 11 of
  the 12 conditions. This is a calibration: the factor was written down on 15 November from
  clinical clotting times, and was set against this experiment only after the first run
  pointed to it.
- The slower model is still not right about time or about blocking: blocked in 21 s at 25 1/s
  where the experiment took 2 to 3 minutes, an open channel at 50 1/s where the experiment's
  was blocked, a gel 8 um thick at 100 1/s where the experiment had a mat.
- Of the cases the step 4 note lays out, the slower one is the one this experiment goes with,
  and in it fibrin alone does not close a vessel of ordinary length at the model's own
  thrombin release. So the limit the abstract states, that the start of clotting is taken as
  blockage, stays a limit: the fibrin part does not remove it.

Added after the run, and so no part of what was fixed beforehand:

- Where no gel forms, a separate calculation of the same equations gives the model's fibrin at
  the wall within 0.2% at seven conditions. That checks the arithmetic and nothing else.

May not be said:

- That the fibrin model is validated, or that it agrees with the experiment, without the word
  calibration and the first result beside it.
- That the true factor is ten.
- That it is the rate constant that is wrong (section 6, point 4).
- That tumour vessels stay open: the experiment has no platelets, no plasma and no cells.
- That any number of the abstract changes. None uses the fibrin part.

## 8. What it means for step 4 and for the abstract

Step 4 asks whether a vessel in which clotting has started is closed by a fibrin gel. Its
closures use the literature's rate for fibrin, the fast one. For the slower rate its own script
has one calculation (the step 4 note, section 5.5; `expected/step4.txt`): in a vessel 20 um
wide with 350 um of exposed tissue factor, the whole patch releasing at the model's rate, the
whole vessel passes the gel point 3617 um after the patch at half the threshold shear rate. At
0.8 of the threshold it does not pass it within the 8000 um computed.

Set beside that, after the fact and with nothing run: the two mapped tumour networks of the
three-dimensional runs have vessels 78.8 and 57.1 um long at the median, and their longest
vessels are 703.3 and 431.3 um (`refs/network3d_median_working/runs/`). The longest is under a
fifth of 3617 um. Blood does not stop at the end of a vessel. It flows on into the next ones,
and where vessels join it mixes with other blood. What happens to the fibrin there is not in
the model.

So in the case this experiment goes with, the step from "clotting has started" to "the vessel
is blocked" is not made by fibrin in plasma, at the model's own thrombin release. Three things
keep that from being a statement about tumour vessels:

- **No platelets.** Under flow platelets build most of a clot. The abstract says they are
  absent.
- **The thrombin release.** The model's release is at the low end of what has been measured.
  With five times as much, the level the release reached in whole blood after 500 s (the step
  4 note, section 3), the fast model closes a vessel that ends 100 um after the tissue factor
  at every shear rate up to the threshold. The slower model was not computed at that release.
- **One experiment**, in buffer, in one channel 50 um tall.

No number of the abstract changes: its necrosis figures equate the start of clotting with
blockage and do not use the fibrin part. What the two fibrin runs add is that this limit has
now been looked at twice, and neither look removes it.

## 9. What could come next; none of it is started

Each would need its own note, pushed before its runs.

1. **Slow fibrin with the whole-blood thrombin release**, in the vessel of step 4. With a
   fixed release, and thrombin inactivated at a fixed rate, that is the model as built at half
   its own release; that step would be checked first. It would say whether a vessel closes
   when both changes the literature suggests are made at once.
2. **Which factors the experiment allows.** By the step of section 4.1 each factor is a shift
   along the release, so a few runs of the model as built at other releases would give a range
   in place of one number.
3. **More channel after the release stretch**, for the row of section 4.2 and for the blocked
   channels.
4. **Platelets**, or a published thrombus model in their place.
5. **The paper's figures and supporting material**, read by a person.

## 10. Check it

From the top of the repository. The first two commands were committed before the run.

    python3 -I -B refs/fibrin_experiment_working/check_slower_run.py refs/fibrin_experiment_working/runs/fibrin_experiment.txt refs/fibrin_experiment_working/runs/fibrin_experiment_slower10.txt refs/fibrin_experiment_working/slower10_expected.txt
    python3 -I -B refs/fibrin_experiment_working/check_fibrin_run.py refs/fibrin_experiment_prediction.md refs/fibrin_experiment_working/runs/fibrin_experiment_slower10.txt counts
    python3 -I -B refs/fibrin_experiment_working/check_slower_csv.py

What they print is in `slower10_run_check.txt` (the first two) and `check_slower_csv.txt` in
that folder. `slower10_run_check.txt` differs from `slower10_expected_check.txt`, which was
saved before the run, in one line: the heading between its two parts.

On the machine that made the runs, the two reports and the two csv files in `results/` can be
set beside the copies here:

    julia --project=. test/regress.jl compare results/fibrin_experiment_slower10.txt refs/fibrin_experiment_working/runs/fibrin_experiment_slower10.txt
    python3 -I -B refs/fibrin_experiment_working/check_slower_csv.py results/fibrin_experiment.csv results/fibrin_experiment_slower10.csv

## 11. Source

According to PubMed: Neeves KB, Illing DAR, Diamond SL. Thrombin flux and wall shear rate
regulate fibrin fiber deposition state during polymerization under flow. Biophys J
2010;98(7):1344-1352. PMID 20371335. https://doi.org/10.1016/j.bpj.2009.12.4275

How the paper was read, and what of it was not read, is in section 2 of
`refs/fibrin_experiment_prediction.md`.
