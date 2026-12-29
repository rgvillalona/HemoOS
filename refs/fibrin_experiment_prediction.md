# The fibrin part of step 4 against a published flow experiment: the rule, written before the run

29 December 2026. Script: `scripts/fibrin_experiment.jl`. Nothing in this note comes from a run
of the fibrin model in the experiment's channel. None has been made; section 6 lists what was run.

## 1. Why

Steps 4, 5 and 6 and the runs on the mapped networks have not been compared with any
measurement. Step 4 asks whether a fibrin gel closes a vessel once clotting has started, and
its answer rests on a gel rule that has never been tested (`refs/step4_notes.md`, section 8,
point 12). Section 9 of that note names an experiment that tests this part alone, and
`scripts/fibrin_flux.jl` was written for it, but the paper's conditions had not been read. They
have now been read. This note fixes, before any run, what will be compared and what will count
as agreement. The first run is reported whatever it says.

The lowest release of the experiment, 1e-13 nmol/um^2/s, is 1e-4 nM*m/s: the full release of the
model's own switch, the one most of step 4 uses. So the four conditions at that release bear on
step 4 directly.

## 2. The experiment, as read

Neeves KB, Illing DAR, Diamond SL. Thrombin flux and wall shear rate regulate fibrin fiber
deposition state during polymerization under flow. Biophys J 2010;98(7):1344-1352.
doi:10.1016/j.bpj.2009.12.4275 (PubMed 20371335; open access as PMC2849060).

**How it was read.** The abstract came from PubMed. The page of the full text was read three
times on 29 December 2026 through a tool that returns the text of a web page and answers
questions about it; the quotations below are as that tool returned them, written in plain
characters (um, x, s-1). The figures and the supporting material could not be read: Document S1
holds Table S1, the constants of the authors' own simulation, and Fig. S2, its geometry.

**The device.** "The membrane microfluidic device consists of a surface-modified polycarbonate
membrane reversibly bonded between two PDMS channels oriented perpendicular to each other."
"Fibrinogen is perfused through the lower channel at a desired wall shear rate." Thrombin comes
from the upper channel through the membrane: "Thrombin is introduced at a constant flux from the
top of the channel from the origin (x = 0 um) to the dotted line", which is at x = 250 um. Of
the lower channel: "the middle fibrin deposition zone (50 um x 250 um) was bracketed on each
side by a fluidic resistor (15 um x 100 um)". No length is given for either. The flows were set
by hydrostatic heads; the wall shear rate was found from the speed of tracer beads.

**The solution.** Fibrinogen "diluted to 9 uM in Tris-buffered saline (TBS; 150 mM NaCl and 50
mM Tris-HCl, pH 7.4)", with "20 mM CaCl2, and 1000x-diluted polystyrene beads". No inhibitor of
thrombin is named. The temperature of the experiment is not stated.

**The conditions.** Wall shear rates of 10, 25, 50 and 100 1/s and releases of 1e-13, 1e-12 and
1e-11 nmol/um^2/s, five minutes each.

**What was recorded** (their Table 1, "Measured morphology"; "Fibrin morphology was measured by
SEM", on the membrane, after the run):

| Wall shear rate, 1/s | 1e-13 | 1e-12 | 1e-11 |
|---|---|---|---|
| 10 | Film | Gel | Gel |
| 25 | Film | Mat | Gel |
| 50 | Film | Mat | Gel |
| 100 | Film | Mat | Mat |

Blocked channels, at the highest release: "an occlusive fibrin gel was observed at all wall
shear rates except 100 s-1"; at 25 1/s "a dense fibrin gel that occluded the channel within 2-3
min" (25 1/s is what the text gives for that series; the caption of its figure, as read, says
50 1/s). "A channel was considered occluded when polystyrene tracer beads stopped flowing." No
blocked channel is reported at the two lower releases. Of some of its runs, which the text as
read does not let this note name, the paper says: "There was no decrease in flow rate in the
lower channel in these experiments, as determined by the velocity of tracer beads."

**Where it was looked at.** The fluorescence "in the area immediately downstream from where the
two channels intersect"; the morphology of Table 1 on the membrane, at a place along the channel
that the text does not give.

**Three things in the paper that do not fit each other, as read.** (a) At 100 1/s and 1e-12 the
text says "no discernable fibers, only a thin film", the table "Mat". (b) Mats or gels are put
at "10 < Daf < 100" in the results and at "10 < Da < 900" in the abstract. (c) The thrombin
solutions were "1000, 100 and 10 nM", and thrombin that only flows in from a solution cannot
pass that solution's strength at the wall; yet the authors' simulation gives a largest thrombin
of 45 nM at the lowest release and, as it appears from the text, 4.5 uM at the highest. Neither
(a) nor (b) touches the comparison below: a film and a mat are read alike, and their two
numbers are not used. (c) is taken up in section 5.

## 3. How the model is set up

`run_clot` with the release set by hand (the keyword `flux`): the fibrin kinetics and the gel
rule of `src/fibrin.jl`, and nothing of the step 2 switch.

| | Value | From |
|---|---|---|
| Channel height | 50 um | the paper's "50 um x 250 um"; see below |
| Stretch of wall that releases thrombin | 250 um | the paper |
| Channel computed before and after it | 100 um and 500 um | this note; the real lengths are not given |
| Fibrinogen | 9 uM | the paper |
| Inactivation of thrombin | none | the paper names no inhibitor |
| Run time | 300 s, or until the flow is blocked | the paper |
| Flow | a fixed pressure head with resistors in series | the paper; see below |
| kcat, Km of thrombin on fibrinogen | 84 1/s, 7.2 uM | `refs/step4_notes.md`, section 3 |
| Gel point | 20% of the fibrinogen converted | same |
| Diffusivities: thrombin, fibrinogen, fibrin | 6.47e-11, 2.47e-11, 1.50e-11 m^2/s | same |
| Grid | 170 by 50 cells of 5 by 1 um | as `scripts/fibrin_flux.jl` |

Every constant of the model is the one step 4 already uses. None was chosen with this
experiment in view.

**Why 50 um is the height.** The paper does not say which of 50 and 250 um it is. Its Table 1
gives the thickness of the thrombin layer as 31, 23 and 18 um at 25, 50 and 100 1/s and as
">50" at 10 1/s, which is what a layer that has filled a channel 50 um tall looks like; and a
formula of the paper uses "the half-height of the channel". The other dimension, 250 um, equals
the length over which thrombin enters, as it would if the two crossing channels were alike.

**The flow.** Per unit length a resistor (15 by 100 um) resists 92.6 times as much as the
deposition zone (50 by 250 um): 250 x 50^3 over 100 x 15^3. So the flow stays nearly fixed
while the channel narrows, and falls only when it is nearly shut. The solver has this case:
`mode = :pressure` with `L_ext`, a length of open channel in series. The lengths of the
resistors are not given. Two millimetres in all is assumed, which counts as 185 mm of open
channel; the flow has then fallen by half when a stretch of 250 um has narrowed to about 5.5 um.
With resistors ten times shorter or longer that opening would be about 12 or 2.6 um.

## 4. How the model is read, and what counts as agreement

The model has no fibres. It cannot tell a film from a mat; both are thinner than one of its
cells. What it can say is whether a gel grows out from the wall.

G is the largest thickness of gel on the wall that releases thrombin, over the release stretch
and as much channel again after it (0 to 500 um from where thrombin first enters), at 300 s or
when the flow is blocked if that comes sooner. Blocked is the solver's own mark: the flow has
fallen below 1% of its starting value.

- thick gel: G above 2 um (more than two cells), or a blocked channel
- thin gel: G of 1 or 2 um
- no gel: G of 0

**Question 1, which decides: where did a three-dimensional gel form?** A thick gel in the model
answers to "Gel" in the table; a thin gel or none answers to "Film" or "Mat". The table has 4
gels and 8 others, so a model that never gels gets 8 of 12 and one that always gels gets 4, and
the plain count of 12 does not decide. The marks:

- **agrees**: at least 3 of the 4 gels and at least 7 of the 8 others
- **agrees in part**: at least 2 of the 4 gels and at least 5 of the 8 others
- **does not agree**: anything else

The direction of the misses is reported: a thick gel where the experiment had a film or a mat
(the model gels too easily), or none where the experiment had a gel (too hard). The same two
counts are printed with G read over the release stretch alone, and with 5 um in place of 2 um.
Open runs whose G is within one cell of the 2 um mark are listed, because there the grid could
decide how a run is read. The window of 0 to 500 um and the mark of 2 um decide.

**Question 2: was the channel blocked at the highest release?** The experiment: yes at 10, 25
and 50 1/s, no at 100 1/s. The model's answer is the same at n of those 4: **holds** with 4,
**holds in part** with 3, **does not hold** otherwise. At 25 1/s the model's time is set beside
the paper's "2-3 min" and counts as within a factor of two between 60 and 300 s; the model's
time at each of the four shear rates is printed. Blocked channels in the model at the two lower
releases are counted and listed.

**Question 3: the trend.** At one shear rate the model should not have less gel with more
thrombin (8 pairs of neighbouring conditions); at one release it should not have more gel with
more flow (9 pairs). Reported as n of 17. A blocked channel has more gel than any open one, one
that was blocked sooner has more than one blocked later, and of two open ones the larger G has
more. A tie holds. This question does not depend on the 2 um mark.

**The transport alone.** With no gel, the largest thrombin at the wall at the lowest release
should be within a factor of two of the paper's own simulation at both ends of its range: "the
maximum thrombin concentration at this flux was between 25 and 45 nM, depending on wall shear
rate". Section 6 gives the result; the script prints it again.

## 5. What is uncertain in the comparison, written before the run

1. **The thrombin.** By section 6 the model has about half the thrombin of the paper's own
   simulation at the same release. That works against a gel in the model. Against that, by
   (c) of section 2 the thrombin at the wall cannot pass the strongest solution, 1000 nM,
   whichever solution went with which release; and if the three solutions went with the three
   releases in order, it cannot pass 10 nM at the lowest release, where the paper's simulation
   has 25 to 45 nM and this model 13 to 30 nM. So the releases as stated may overstate the
   thrombin of the experiment, by up to three times in this model. That works for a gel in
   the model. The twelve conditions are run as the paper states them.
2. **The temperature** is not stated. The model's kcat and Km were measured at 37 C; at room
   temperature fibrin forms more slowly. That works for a gel in the model.
3. **The gel point** of 20% is for clots of plasma. The experiment used purified fibrinogen
   without plasminogen, von Willebrand factor or fibronectin, in 20 mM calcium.
4. **Film, mat and gel are not given in um** in the text that was read. The 2 um mark is this
   note's; the step 4 note said "thicker than a few um" before the paper had been read.
5. **The lengths** of the resistors and of the channel after the crossing are not given. With
   no inactivation the fibrin goes on rising downstream, so whether a run is blocked can depend
   on the 500 um computed. The script lists the runs in which gel, or fibrin past the gel point
   or still rising, reaches the end of the computed channel. Question 1 reads G in a fixed
   window and is less exposed to this than question 2.
6. **The height** of the channel is inferred (section 3).
7. **The model lets gel start only at a wall**, or on gel already there. Fibrin past the gel
   point in the middle of the stream is carried on.
8. **The grid.** Cells are 5 by 1 um and the mark is two cells.
9. **The reading of the paper** went through a tool, and the supporting material was not read.

## 6. What was run before this note was committed

**Thrombin alone**, in the channel of section 3, with the fibrin reaction switched off and no
gel (kcat = 0, `gel = false`), at the lowest release. It checks the geometry and the units and
says nothing about fibrin.

| Wall shear rate, 1/s | 10 | 25 | 50 | 100 |
|---|---|---|---|---|
| Largest thrombin at the wall, nM (the same after 30, 60 and 120 s) | 29.6 | 21.4 | 16.8 | 13.2 |
| The boundary-layer formula for a wall that releases at a fixed rate, at 250 um, nM | 27.9 | 20.5 | 16.3 | 12.9 |

The formula is C = (J/D) (9 D x / shear)^(1/3) / Gamma(2/3). The solver is 2% above it at 100
1/s and 6% above it at 10 1/s, where the layer fills the channel and the formula is no longer
exact. The paper's own simulation gives 25 to 45 nM; it does not say which shear rate gives
which. Taking the smallest with the fastest flow, the ratios of paper to model are 1.9 and 1.5:
within the factor of two of section 4, with the model lower at both ends. The pressure head of
section 3 gives the same four figures as a fixed flow rate, as it must with no gel.

**The script's self-test** (`scripts/fibrin_experiment.jl selftest`): four made-up cases in a
channel 10 um tall with a release stretch of 20 um, at releases of 1e-14 and 1e-10. It
exercises the script's tables and counts. It is not the experiment and its channel is not the
experiment's. It then prints the same tables once more on twelve rows of figures written by hand
into the script in the layout of the experiment, so that every branch of the counting is
exercised. Those figures come from no run, and every line of that part is marked "made-up".

**The rule was written in three steps**, all before any run of the fibrin model in the
experiment's channel. First at 15:04 UTC, before the script existed, from a first read of the
paper. Then at 15:14 UTC, after two more reads and the thrombin check: G is read over the
release stretch and as much again after it, where the first writing had the stretch alone (the
paper looked just downstream of the crossing; both counts are printed); a blocked channel counts
as a thick gel; question 2 got its marks; question 3 got its order. Then at 15:20 UTC, after
the self-test had been run: the flow is driven as in the experiment, where the first writing
held the flow rate fixed; at a fixed flow rate the shear at the gel's surface would rise
without limit as the channel shuts, which the experiment's pressure head does not do.

## 7. What the writer expects

By hand, from the thrombin of section 6 and the model's constants, with no run: at the lowest
release the fibrin at the wall would come to about 11, 4, 2 and 1 uM at 10, 25, 50 and 100 1/s,
against a gel point of 1.8 uM. So the writer expects a gel in the model at the lowest release
at 10 and 25 1/s at least, where the experiment had a film, and thick gels or blocked channels
at the two higher releases at every shear rate, where the experiment had a mat at four
conditions. That would be 4 of the 4 gels and about 2 of the 8 others: "does not agree", with
every miss in the direction "gels too easily". This is an estimate. The run decides.

## 8. What may be said afterwards

- If question 1 **agrees**: the fibrin part of the model, with nothing fitted, puts a gel where
  a flow experiment found one at 12 conditions. Not: that the model has been tested in blood,
  with platelets, or in tissue.
- If it **agrees in part** or **does not agree**: that, with the direction of the misses. If
  the model gels too easily at the lowest release, the closures of step 4, which use that
  release, rest on a gel rule this experiment does not support, and the step 4 note and
  anything shown from step 4 must say so.
- In either case the result is of the fibrin part alone: fibrinogen and thrombin in buffer, no
  platelets, no plasma, one channel.
- A later step may fit one constant of the gel rule to this experiment. That would be a
  calibration and no longer a test, and it gets its own note, written before its own runs.

## 9. Run it

    julia --project=. -t 4 scripts/fibrin_experiment.jl

Twelve runs on four cores. Without gel the twelve cost about three minutes there; a run costs
more while its channel is narrow and less if it is blocked early, so the time is not known
before the first run: a few minutes, perhaps twenty. The script prints a line as each run
finishes, then the table and the counts, and writes `results/fibrin_experiment.txt` and
`results/fibrin_experiment.csv`. If a condition cannot be computed, the script says which one,
keeps the figures of the others in the csv file and counts nothing.

Outside what the script prints, nothing is to be tuned and run again before the first result
is on record.
