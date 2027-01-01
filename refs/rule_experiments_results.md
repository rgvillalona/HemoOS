# The clotting rule against two published flow experiments: the first scoring

1 January 2027. The rule of the scoring is `refs/rule_experiments_prediction.md` (commit
d0b6d6b), called "the rule note" below. The author pushed it at 15:42:05 UTC on 1 January 2027
and gave a session the two papers at 16:12 UTC. Neither paper had been opened before. No
simulation was run: the rule's calls are a formula, and the papers were read. Every count
below was made by `refs/rule_experiments_working/score.py`, which was committed with the rule
note before the papers were read, and a second time by `second_way.py`, which shares no code
with it. The two give the same numbers. The tables of conditions are printed by `tables.py`
from the lists; none of them is typed.

## In short

**Part A, plasma, the experiment that the rule was fitted to (Shen et al. 2008): agrees in
part.** In normal pooled plasma the rule calls all 11 clear conditions that the fit does not
build in, 4 of them at patch lengths that the fit does not touch. The one threshold that the
paper gives for another patch length, about 400 um at 40 1/s, is a factor of 1.40 from the
rule's line: near it, not on it. That is the miss the abstract already states. The clear
outcomes allow powers of the length from 0.21 to 3.10, which holds the rule's 1.

**With platelets, in the same paper, the rule's threshold is 2.5 to 2.9 times too low.**
Platelet-rich plasma clotted on the 200 um patch at every shear rate up to 70 1/s and at none
from 80 1/s; the rule says 28 1/s. The rule is right at 5 of 9 conditions, and the 4 misses
are all one way: the experiment clots where the rule says it does not. This is outside the
mark, because the rule was fitted on plasma without platelets, and it weighs as much: a vessel
carries platelets. The submitted methods already name this limit. Whole blood was run at two
shear rates only, too few to mark.

**Part B, a second laboratory, with the TF content known (Onasoga-Jarvis et al. 2014): does
not agree.** On spots of TF-coated beads clotting started at shear rates up to 84 times higher
than 0.14 L; the rule's call is right at 6 of 17 conditions. The three directions hold (0 of
48 pairs broken). The threshold does not rise in proportion to the size of the spot: the
power is above 1.93 at the one TF content that was run at several sizes. And it rises with
the TF content much less steeply than the model says: a power between 0.31 and 0.69, where the
model has 3/2. No TF content of the fitted patches makes the model's form hold this
experiment.

**On that paper's smooth TF surface, the kind the rule is for, the rule's call is right (3
of 3, with fibrin the only sign) and the model's TF power is not.** No fibrin formed at
20 1/s on a spot of 86 um, where 0.14 L is 12 1/s. But those spots carried 31 to 83 times the
TF that the fitted patches probably had, and with the model's 3/2 power they should have
clotted.

**What does not change:** the abstract's numbers, and the clotted vessels and the necrosis of
every run, which belong to a threshold in 1/s. **What changes** is what the rule may be
called, and what may be said of the TF length quoted with a result (section 8).

The writer's guess beforehand (section 8 of the rule note) was right for Part A and for the
count of B0, and wrong for the mark of Part B, where it expected "not measured".

## 1. The order of events, and how the papers were read

1. The rule note was committed as d0b6d6b and pushed by the author. GitHub lists the push at
   15:42:05 UTC on 1 January 2027.
2. The author gave the session two files at 16:12 UTC. Shen et al.: 18 pages, which are the
   article (7 pages), its supplement (10 pages) and a cover page. Onasoga-Jarvis et al.: 10
   pages, the article. That paper names a supplement (its Fig. S1 to S7 and a film) that was
   not among the files. What stands only there is listed in section 5 as not readable.
3. Each paper was read twice.
   - Reading 1: every page was turned into a picture and looked at, and each figure was
     enlarged (400 to 500 dots per inch). The list is `reading_1_by_eye.csv`.
   - Reading 2: the place of every marker and the height of every lag-time bar were measured
     from the pixels of the figures against the axis ticks, and the sentences and the table
     were taken from the text that a program extracts from the files. The list is
     `reading_2_pixels_and_text.csv`.

   Both readings were made by one session, one after the other. They are two routes and not
   two readers, and the second was made knowing the first.
4. `compare_readings.py` sets the two lists beside the list that is counted
   (`compare_readings_output.txt`). Each has 67 conditions. No outcome differs and no count of
   runs differs. The largest difference in a size is 10% (a marker read as about 50 um by eye
   and as 55 um from the pixels), and in a shear rate 2.0%. Nothing had to be read a third
   time.
5. The list that is counted, `conditions.csv`, has the sizes and shear rates that the authors
   name, or the nearest round value where a value was read from a figure; its `where` column
   has the value as read and says where in the paper the condition stands. `points.csv` has
   the two thresholds that the authors state as a number. The tables below are printed from
   these lists and leave out the channel of most rows; the lists have it.

How closely the figures could be read: a patch size to about 10 um (the pictures in the file
have 150 dots per inch), a shear rate to better than 1 1/s, a clot time or a lag time to about
10 s. No outcome rests on that. A run that did not clot is drawn above a break in the time
axis, and a lag-time bar that means "none" ends on a dotted line.

The rule's call is the formula's: clotting starts if the shear rate is below 0.14 L. The
model's own thresholds (section 2 of the rule note) would make the same call at every one of
the 67 conditions (`second_way_output.txt`, item l), so only one call is shown.

The files of the two papers, their figures and the enlarged pieces are not in this repository:
they belong to their publishers. The lists and the numbers read from them are.

## 2. The first paper: what was done, as far as the comparison needs it

Round silica capillaries 150, 200, 450 and 700 um across, each with a patch of lipid bilayer
that carries TF, in an inert layer. All are 100 um or more across, so 0.14 is the rule's
constant throughout. Plasma, platelet-rich plasma or whole blood flows at 37 C, with an
inhibitor of the contact pathway, so that TF is the only start. The shear rate is the wall
shear rate of the capillary; the six rows of the paper's table satisfy 8 U / d to 0.2 1/s
(`second_way_output.txt`, item j). Initiation is the time at which thrombin bursts, seen with
a fluorescent substrate, and the first fibrin appears. The paper states no one observation
time. One control says that nothing happened "within 600 sec (10 min)", and the plots put the
runs without a clot above a break in the time axis, past its 800 s mark.

**The TF content of the patches is not given as a surface density.** The paper gives the
concentration of TF in the vesicle solution that a patch was made from: 0.4 nM, except 1.6 nM
in the runs that separate shear rate from flow rate (its Fig. 4) and 0.8 nM in one control
with whole blood. Section 6 says what the laboratory's earlier papers give.

Against section 3 of the rule note, which listed what the excerpts said: the figures and the
text have what the excerpts had (5 and 40 1/s, "approximately 25 s-1", about 400 um, 20 and
80 1/s with platelets, "approximately 210 sec"), with one correction. The capillary is 200 um
across in one run only (Fig. 4A). The others are 150, 450 and 700 um, and Fig. 2 does not
say.

## 3. Part A: normal pooled plasma

The 19 conditions in normal pooled plasma. "The rule" is its call, and the column after it
says whether the call is the experiment's outcome.

| | Patch, um | Shear rate, 1/s | Started, of runs | Clot time, s | Outcome | 0.14 L, 1/s | The rule | | Where | Notes |
|---|---|---|---|---|---|---|---|---|---|---|
| A01 | 200 | 5 | 2 of 2 | 88 and 118 | started | 28 | starts | right | Fig. 2B and 2C; text | built in; seen before |
| A02 | 200 | 7.5 | 1 of 1 | 150 | started | 28 | starts | right | Fig. 2C; read from the figure |  |
| A03 | 200 | 10 | 2 of 2 | 89 and 179 | started | 28 | starts | right | Fig. 2C; read from the figure |  |
| A04 | 200 | 15 | 2 of 2 | 89 and 179 | started | 28 | starts | right | Fig. 2C; read from the figure |  |
| A05 | 200 | 20 | 1 of 1 | 150 | started | 28 | starts | right | Fig. 2C; read from the figure |  |
| A06 | 200 | 30 | 0 of 2 | - | did not start | 28 | does not start | right | Fig. 2C; read from the figure |  |
| A07 | 200 | 40 | 0 of 3 | - | did not start | 28 | does not start | right | Fig. 2A 2C and 2D; text | built in; seen before |
| A08 | 50 | 40 | 0 of 1 | - | did not start | 7 | does not start | right | Fig. 2D; marker read at 55 um |  |
| A09 | 250 | 40 | 0 of 1 | - | did not start | 35 | does not start | right | Fig. 2D; marker read at 247 um |  |
| A10 | 400 | 40 | 2 of 3 | 179 and 89 | mixed | 56 | starts | threshold point | Fig. 2D; markers read at 362 (clot) 390 (none) 412 um (clot); text: threshold patch size approximately 400 um | seen before |
| A11 | 800 | 40 | 2 of 2 | 150 and 89 | started | 112 | starts | right | Fig. 2D; markers read at 797 and 824 um |  |
| A12 | 1600 | 40 | 1 of 1 | 119 | started | 224 | starts | right | Fig. 2D; marker read at 1605 um |  |
| A13 | 200 | 114 | runs not stated | - | did not start | 28 | does not start | right | Fig. 4A and 4C; Table; text | built in; TF 1.6 nM; capillary 200 um |
| A14 | 200 | 15 | runs not stated | 110 (by eye) | started | 28 | starts | right | Fig. 4B and 4C; Table; text | TF 1.6 nM; capillary 450 um |
| A15 | 200 | 70 | runs not stated | - | did not start | 28 | does not start | right | Fig. 4D and S3; Table; text | built in; TF 1.6 nM; capillary 150 um |
| A16 | 200 | 15 | runs not stated | 115 (by eye) | started | 28 | starts | right | Fig. 4D and S3; Table; text | TF 1.6 nM; capillary 700 um |
| A17 | 200 | 5 | 1 of 1 | approximately 210 | started | 28 | starts | right | supplement; control experiments for shear force | built in; seen before; after rinsing at 2000 1/s |
| A18 | 200 | 40 | 0 of 1 | - | did not start | 28 | does not start | right | supplement; second control | built in; seen before; watched for 300 s only |
| A19 | 200 | 5 | 1 of 1 | 100 | started | 28 | starts | right | supplement; second control | built in; seen before; after 300 s at 40 1/s |

"Built in": the fit put the switch of a 200 um patch at 28 1/s, between the 5 and the 40 1/s
of this paper. "Seen before": section 3 of the rule note already gave the outcome. The clot
times were read from the figures, "by eye" where the pixels were not measured. For A13 to A16
the paper draws a bar with a range and does not say how many runs it stands for.

**A1, the clear calls.** Not built in: 11 of 11 right, and none of the 11 was seen before. At
patch lengths other than 200 um: 4 of 4 (50 and 250 um do not start at 40 1/s; 800 and 1600
um do). Built in: 7 of 7. No miss, so no direction to give.

**A2, the threshold points.** The authors give two: "approximately 25 s-1" for the 200 um
patch, and a patch of "approximately 400" um at 40 1/s. The second is also the one mixed
condition: of three patches near 400 um two clotted and one did not, and the authors note "a
large variance in the clot times on patches near this threshold size".

| Threshold point | 0.14 L over the shear rate | |
|---|---|---|
| 200 um at 25 1/s | 1.12 | on the line; the fitted point, not counted |
| 400 um at 40 1/s | 1.40 | near the line |

The power through the two points is 0.68. At 400 um the rule's threshold is too high: it
starts clotting at 40 1/s on every patch longer than 286 um, and the experiment needs about
400 um.

**A3, the power.** The clear outcomes allow every power of the length from 0.21 to 3.10 (by
the second way: above 0.208 and below 3.106). 1 is inside, and so is the model's 0.95. A3
holds. The range is wide because every patch length but one was run at one shear rate only.

**The mark: agrees in part.** Every clear call is right and A3 holds, but the one counted
threshold point is near the line and not on it.

**How much of this is a test.** Less than 11 of 11 sounds like.

- Five of the eleven are the 200 um patch between 7.5 and 30 1/s. The fit was set at 28 1/s
  by a writer who had the excerpt "approximately 25 s-1", so a start at 20 1/s and none at 30
  were close to given.
- Two are the 200 um patch at 15 1/s again, in two other capillaries and with four times the
  TF in the vesicle solution. Without the four runs of Fig. 4 the count is 9 of 9, and the 11
  conditions are 9 different pairs of length and shear rate.
- The four at other patch lengths are what the fit does not touch. They say that a patch of
  250 um or less does not start at 40 1/s and that one of 800 um or more does. The rule puts
  the switch at 286 um there, and the paper near 400.

**Shear rate or flow rate.** The outcomes go with the shear rate, as the rule has it. At
15 1/s clotting started in a 450 um capillary at 8.04 uL/min and in a 700 um capillary at
30.3 uL/min. At one velocity, 1.31 mm/s, it started in the 700 um capillary (15 1/s) and not
in the 150 um one (70 1/s). And it did not start at 5.36 uL/min in the 200 um capillary
(114 1/s) though it started at the higher flow rate of 8.04 uL/min in the 450 um one. The
authors conclude the same.

**Times.** Where plasma clotted it took 88 to 179 s at the patch (Fig. 2), about 210 s after
a rinse at 2000 1/s, and 100 s after the shear rate was lowered from 40 to 5 1/s. The model
starts within seconds (`refs/step2_notes.md`, section 9). Times are not scored.

## 4. Part A: platelet-rich plasma and whole blood

Scored in the same way with the same 0.14, each by itself, outside the mark.

The 9 conditions in platelet-rich plasma:

| | Patch, um | Shear rate, 1/s | Started, of runs | Clot time, s | Outcome | 0.14 L, 1/s | The rule | | Where | Notes |
|---|---|---|---|---|---|---|---|---|---|---|
| P01 | 200 | 5 | 1 of 1 | 91 | started | 28 | starts | right | Fig. 5D; read from the figure | capillary 450 um |
| P02 | 200 | 20 | 2 of 2 | 122 and 151 | started | 28 | starts | right | Fig. 5B and 5D; Table; text | seen before; capillary 450 um |
| P03 | 200 | 40 | 1 of 1 | 151 | started | 28 | does not start | **wrong** | Fig. 5D; supplement | capillary 450 um |
| P04 | 200 | 50 | 1 of 1 | 55 | started | 28 | does not start | **wrong** | Fig. 5D; read from the figure | capillary 450 um |
| P05 | 200 | 60 | 2 of 2 | 152 and 211 | started | 28 | does not start | **wrong** | Fig. 5D; read from the figure | capillary 450 um |
| P06 | 200 | 70 | 2 of 2 | 115 and 265 | started | 28 | does not start | **wrong** | Fig. 5D; read from the figure | capillary 450 um |
| P07 | 200 | 80 | 0 of 2 | - | did not start | 28 | does not start | right | Fig. 5A 5D and S1; Table; text | seen before; capillary 450 um |
| P08 | 200 | 100 | 0 of 2 | - | did not start | 28 | does not start | right | Fig. 5D; read from the figure | capillary 450 um |
| P09 | 200 | 120 | 0 of 1 | - | did not start | 28 | does not start | right | Fig. 5D; read from the figure | capillary 450 um |

**Platelet-rich plasma: 5 of 9 right, and the four misses are one way.** On the 200 um patch
it clotted at 5, 20, 40, 50, 60 and 70 1/s and did not at 80, 100 and 120 1/s, with three
donors. The switch is between 70 and 80 1/s: 2.5 to 2.9 times the rule's 28 1/s, and 2.8 to
3.2 times the paper's own 25 1/s for plasma without platelets. For a shear rate of 70 to 80
1/s the rule needs 500 to 571 um of TF, and the patch was 200 um. By the marks of Part A this
would be "does not agree", with fewer than 3 in 4 right. Of the 7 conditions not seen before,
3 are right. One patch length was run, so nothing is learned about the power (A3 is not
measured), and the authors state no number for the threshold, so there is no threshold point.

The submitted methods already say that platelets are absent and that platelet-rich plasma
clots "up to about 60 to 70 1/s" on this patch (`refs/cmbe_record.md`). The figure has it
exactly: up to 70 1/s, and not at 80.

The 4 conditions in whole blood, W with citrate and X without:

| | Patch, um | Shear rate, 1/s | Started, of runs | Clot time, s | Outcome | 0.14 L, 1/s | The rule | | Where | Notes |
|---|---|---|---|---|---|---|---|---|---|---|
| W01 | 200 | 20 | n = 4 | 155 | started | 28 | starts | right | Fig. 5E |  |
| W02 | 200 | 120 | n = 4 | 575 | started | 28 | does not start | **wrong** | Fig. 5E; by the letter of the classes |  |
| X01 | 200 | 20 | n = 2 | 150 (by eye) | started | 28 | starts | right | Fig. S2 | TF 0.8 nM |
| X02 | 200 | 120 | n = 2 | 570 (by eye) | started | 28 | does not start | **wrong** | Fig. S2; by the letter of the classes | TF 0.8 nM |

**Whole blood: two shear rates, too few to mark.** At 20 1/s it clotted in about 155 s, as the
rule calls. At 120 1/s the paper gives a clot time of about 570 s (565 s by eye, 575 s from
the pixels), so by the classes of the rule note it "started" and the rule is wrong there: 1
of 2, and 1 of 2 again in the control without citrate. But the authors write that whole blood
"had short spontaneous clot times of 8 to 10 minutes in our system" and that the threshold
was "difficult to quantify". 570 s is 9.5 minutes. Read that way, which is a reading made
after the look, the patch started nothing at 120 1/s and the rule is right at all four
conditions. The paper cannot decide between the two. There is no threshold point, and one
patch length, so A3 is not measured.

## 5. The second paper: what was done

A channel 1000 um wide and 100 um tall, which is the smallest that the rule note's 0.14 is
for. Plasma is held in its middle by a sheath of buffer on each side. The wall shear rate is
6 Q / (H^2 W): 50, 100, 250, 500 and 1000 1/s, for 10 minutes. Silica beads of 797 nm carry a
lipid bilayer with TF at 0.08, 0.8 or 8 molecules per um^2 of bead, and are laid down in
round spots of 18, 44 and 85 um, 200 um from centre to centre. A spot of 85 um has about 5170
beads that cover 43% of it, and 8 molecules per um^2 of bead is 14.7 per um^2 of spot. The
smooth surface is a bilayer printed on the glass in spots of 86 um. Thrombin is followed by a
fluorescent substrate and fibrin by labelled fibrinogen, as the fluorescence summed over a
spot.

Two things about it matter for the comparison.

- **The readings are from the fifth spot of a row**, 800 um downstream of the first: "After
  the third spot (x = 400 um), thrombin generation and fibrin generation were similar on each
  subsequent downstream spot". So the spot that is read has four like it upstream. The rule
  note said that each patch would be scored by itself (its section 7, item 3), and L is the
  diameter of one spot.
- **What counts as "none"** is the paper's own. In its Fig. 4 a lag-time bar that reaches the
  dotted line at 600 s means that "either no fibrin fibers were observed or there was no
  increase in the thrombin substrate signal over the background over the duration of the
  assay". The text says the same of fibrin in words.

Normal pooled plasma on the bead spots of 85 um, 15 conditions with two signs each. In each
cell: the lag of thrombin / the lag of fibrin, in s.

| TF on the beads, per um^2 | 50 1/s | 100 1/s | 250 1/s | 500 1/s | 1000 1/s |
|---|---|---|---|---|---|
| 8 | 34 / 57 | 126 / 59 | 66 / 87 | 477 / 411 | 537 / 551 |
| 0.8 | 236 / 140 | 333 / 214 | 549 / 479 | none / none | none / none |
| 0.08 | 394 / 193 | 442 / 546 | none / none | none / none | none / none |

"none": the bar is on the 600 s line. The lags were read from the figure. Thrombin and fibrin
give the same outcome at all 15 conditions. At two of them the thrombin bar ends below the
line and its error bar reaches it (8 per um^2 at 1000 1/s, and 0.8 at 250 1/s), so one of the
three replicates that the legend of its Fig. 3 names may have had none. Both are counted as
started, and section 6 gives the TF power without them.

The other five conditions in normal pooled plasma:

| | Surface | Size, um | Shear rate, 1/s | TF, per um^2 | Sign | Outcome | 0.14 L, 1/s | The rule | | Where |
|---|---|---|---|---|---|---|---|---|---|---|
| B31 | bead spot | 18 | 50 | 8 | fibrin | did not start | 2.5 | does not start | right | Fig. 2C and 2F; text |
| B32 | bead spot | 44 | 50 | 8 | fibrin | started | 6.2 | does not start | **wrong** | Fig. 2B and 2E; text |
| B33 | planar | 86 | 20 | 14.7 | fibrin | did not start | 12.0 | does not start | right | Results: no fibrin fibers at shear rates as low as 20 1/s |
| B34 | planar | 86 | 50 | 14.7 | fibrin | did not start | 12.0 | does not start | right | Discussion: little to no fibrin formation at shear rates as low as 50 1/s |
| B35 | planar | 86 | 20 | 40 | fibrin | did not start | 12.0 | does not start | right | Results: none on planar surfaces up to 40 per um^2; shear rate from the sentence before it |

The two smaller spots were run at 50 1/s with 8 molecules per um^2, and the paper gives fibrin
for them and not thrombin. For the planar surface the Results have "no fibrin fibers at shear
rates as low as 20 s-1" and the Discussion "little to no fibrin formation at shear rates as
low as 50 s-1". Both are listed. The paper gives no count of runs for these five.

**Listed and not scored.**

- Plasmas that lack one factor, at 50 1/s on 85 um spots. No fibrin without factor II or X.
  At 8 per um^2 fibrin formed without factor VIII, IX or XI, with a longer lag without IX or
  XI. At 0.8 per um^2 almost none formed without VIII or IX, and less without XI.
- Beads without TF: no fibrin, "even for 30-min assays".
- Without flow, in a plate, the beads started thrombin generation in 202, 101 and 29 s at
  0.08, 0.8 and 8 per um^2, and beads without TF after 35 to 38 minutes. The authors take the
  other pathway (section 7, item 7, of the rule note) to be negligible in the 10 minutes of a
  flow run.
- Not readable, because they stand in the supplement that was not among the files: whole blood
  on the spots (Fig. S4; the text says fibrin on the two larger spots and not on the smallest,
  and gives no shear rate), beads of 300 nm and the planar surface (Fig. S3), the fibrin
  summed over all spots (Fig. S5), and the readings spot by spot along the row (Fig. S6).

## 6. Part B: the questions

The outcome is thrombin where the paper gives it and fibrin otherwise, as the rule note set
it. Thrombin alone and fibrin alone are given beside it.

**B0, the rule with its own constant.** For these spots 0.14 L is 2.5, 6.2 and 11.9 1/s, and
nothing was run below 50 1/s on the beads or below 20 1/s on the planar surface, so the rule
calls "does not start" everywhere. It is right at 6 of 17 bead-spot conditions: the 6 that
did not start. The other 11 started above 0.14 L, by a factor of up to 84 (1000 against
11.9 1/s). On the planar surface it is right at 3 of 3.

**B1, the directions: holds.** 0 of 48 pairs break a statement. A lower shear rate, a larger
spot or more TF never stopped clotting.

**B2, proportional to size: fails.** Several sizes were run at 8 per um^2 only. There the
outcomes allow powers of the size above 1.93 and none below, so 1 is outside. This rests on
two conditions: the 85 um spot still started at 1000 1/s, and the 18 um spot did not start at
50 1/s. A threshold in proportion to the size would give the 18 um spot more than 212 1/s.
Two cautions. The sign for the small spot is fibrin, the weaker one. And what formed on the
large spot at 1000 1/s was little: a lag of 551 s, in a regime where the paper says the fibers
"were limited to the interstitial space" between beads. Without that condition the large spot
still started at 500 1/s, and the power is above 1.48: B2 fails either way. On thrombin alone
B2 is not measured, because thrombin is given for one size.

**B3, the TF content: fails.** With the size to the first power, no power law separates the
outcomes: the two conditions under B2 have one TF content, so no power of it can part them.
The range is empty, 3/2 and 3 are outside it, and by the letter B3 fails. That is B2's
failure once more and not yet a measurement. The measurement is the range with the power of
the size left free: 0.31 to 0.69 (by the second way: above 0.301 and below 0.699). On
thrombin alone, where there is one size, the range with the size to the first power is the
same 0.31 to 0.69: bounded on both sides, with 3/2 and 3 outside. With the two thrombin bars
whose error bar reaches the line left out, it is 0.15 to 0.70. In the paper's own numbers, on
the 85 um spots:

| TF on the beads, per um^2 | Started up to, 1/s | Did not start at, 1/s |
|---|---|---|
| 8 | 1000, the highest that was run | - |
| 0.8 | 250 | 500 |
| 0.08 | 100 | 250 |

A tenfold step in TF moved the threshold by less than 5 times (0.08 to 0.8) and by more than
2 times (0.8 to 8). The 3/2 power says 31.6 times.

**The mark for Part B: does not agree.** B1 holds; B2 and B3 fail. On fibrin alone the same.
On thrombin alone B1 holds (0 of 45 pairs), B2 is not measured and B3 fails: does not agree.

**B4, one curve for both experiments: no.** The bead spots that started need the fitted
patches to have had less than 0.0194 molecules of TF per um^2, and those that did not start
need 1.09 or more (28.5 or more with the planar conditions added). No value does both. The
model's form, 0.14 L (r / r0)^(3/2), cannot hold this experiment. With no allowed range of r0
the rule note's "by a factor of x" cannot be scored as written.

The rule note said that the TF content of the fitted patches would be looked for. Shen et al.
give the vesicle concentration only. Their supplement names an earlier paper of the laboratory
for how the vesicles were made, and names it again beside the 0.4 nM (Kastrup et al. 2006);
their text names another for the effect of the TF density (Kastrup et al. 2007). Both were
read for this through a helper that fetches a page and quotes it: the first 40,000 characters
of each page, which hold the methods. The pages themselves were not seen here. The 2006 paper
gives a calculated "0.08 fmol/cm2", which is 0.48 molecules per um^2. The 2007 paper gives
"between 0.3 and 8 pmol/m2", which is 0.18 to 4.8 molecules per um^2. Neither says what the
patches of the 2008 paper had. So the TF content of the fitted patches is not known; if they
were made as in 2006, it was about 0.48 per um^2, which is inside the range of the beads of
the second paper. With r0 = 0.48, a reading made after the look:

- the model's form would put the thresholds of the 85 um bead spots at 805, 25.5 and 0.8 1/s
  for 8, 0.8 and 0.08 per um^2. The paper has more than 1000, 250 to 500, and 100 to 250;
- it calls 10 of 17 bead-spot conditions right, with misses both ways (it starts clotting
  once where the experiment had none, and 6 times the reverse);
- 0.48 is 25 times above the largest r0 that the conditions that started allow, and 2.3 times
  below the smallest that the others allow (59 times with the planar conditions).

**The smooth surface.** With 14.7 molecules per um^2, which is the TF per area of spot of the
beads at 8, and with up to 40, a planar spot of 86 um gave no fibrin at 20 1/s. The rule with
its own constant says the same: 0.14 L is 12 1/s. So the case that the rule note asked
about, a smooth surface that gave no fibrin where the rule starts clotting, does not occur.
It is a weak agreement: "does not start" is the easy call, and fibrin is the only sign. The
paper's point is that fibrin needs shelter from the flow, which a smooth surface does not
give; it cites an experiment in which no fibrin formed on a smooth surface though thrombin
was there. And the agreement holds only while the TF content is left out. Those spots carried
31 to 83 times 0.48 per um^2. The model's form with r0 = 0.48 starts clotting on them up to
2029 1/s and is wrong at 3 of 3.

## 7. Seen in the papers that the rule note did not ask about

Readings made after the look. None is part of a mark.

1. **The authors of the first paper propose the rule's form themselves.** From how a shear
   flow carries a product off a wall they argue that "the ratio of the patch length, z, and
   shear rate" decides whether clotting starts. They add that their data are consistent with
   it and that more experiments would be needed to test it. Their two thresholds give a ratio
   of 8.0 and 10.0 um s, and the rule's is 7.14. The submitted methods already credit them.
2. **Four times the TF did not raise the threshold much.** The patches of their Fig. 4 were
   made from a vesicle solution with 1.6 nM of TF in place of 0.4 nM, and they still did not
   start at 70 or at 114 1/s. If the TF on the wall followed the solution, the model's 3/2
   power would put their threshold 8 times higher, at 160 to 240 1/s. The outcomes put the
   power below 0.90, or below 0.74 with the authors' 25 1/s. The paper does not say that the
   TF on the wall followed the solution, so this is an indication. It points the same way as
   B3.
3. **The three patches near 400 um, each by its own size.** Read from the figure they are 362
   um (clot), 390 um (none) and 412 um (clot). Counted as three conditions in place of one
   mixed one, A1 is 13 of 14: the rule starts a clot on the 390 um patch, where the experiment
   had none. No power law then separates the outcomes, as must happen when single runs scatter
   around a threshold. The mark stays "agrees in part".
4. **The second paper's own conclusion is about roughness.** At the same TF per area, fibrin
   formed on beads and not on the smooth bilayer, and less of it on smaller beads. Its authors
   conclude that fibrin needs shelter from the flow, which the gaps between beads give. The
   rule has a smooth wall and no such term.

## 8. What may be said, and what changes

As section 10 of the rule note set it.

- **The abstract's numbers stay.**
- **No result moves.** The clotted vessels and the necrosis of every run belong to a threshold
  in 1/s and not to the rule's constant.
- **Part A, agrees in part.** The rule, with one number fitted to one patch, calls every clear
  condition of the plasma experiment that it was fitted to. It is a factor of 1.4 from the one
  threshold that the experiment gives at another patch length, in the direction the abstract
  states: the experiment needs a longer patch than the rule. Not: that it has been tested
  with platelets, in whole blood, in a vessel or in a tumour. This is in `refs/cmbe_record.md`
  from this commit on, and belongs on anything that shows the rule, the poster included.
- **The TF length that goes with a shear rate, both ways.**

  | Shear rate, 1/s | The rule's TF length, um | The experiment's |
  |---|---|---|
  | 25 | 179 | 200 um, plasma |
  | 40 | 286 (the abstract's model: 290) | about 400 um, plasma |
  | 70 to 80 | 500 to 571 | 200 um, platelet-rich plasma |

  In plasma the experiment has no threshold above 40 1/s, and most thresholds of the runs are
  higher: the abstract's 350 um of TF in a 20 um vessel stands for 63.0 1/s. So the TF lengths
  quoted with the results cannot be given the experiment's way. What can be given is the
  direction. Without platelets the experiment's length is 1.1 to 1.4 times the rule's, where
  it was measured (the factors 1.12 and 1.40 of section 3). With platelets it is 2.5 to 2.9
  times shorter, for the one patch that was run; if that held at every length, "350 um of TF"
  would read 122 to 140 um. A TF length quoted with a result is the rule's length for plasma
  without platelets, and should be shown as that.
- **Part B, does not agree.** B1 holds; B2 and B3 fail. With its own constant the rule is
  right at 6 of 17 bead-spot conditions and at 3 of 3 on the smooth surface.
- **The constant 0.14 is tied to the surface that it was fitted to**: the smooth patches of
  one laboratory, whose TF content that paper does not give. A rough surface that carries TF
  started clotting at shear rates up to 84 times higher.
- **The model's statement about the TF content does not stand.** The rule note wrote that in
  the model a TF length L at r times the TF content counts as a length of L r^(3/2). On the
  bead spots the experiment has a power between 0.31 and 0.69. On smooth surfaces nothing
  measures it, and what there is points below the model's (section 7, item 2, and the smooth
  surface of section 6). That conversion should not be used. More TF does start clotting at
  higher shear rates (B1), by how much on a smooth wall is not known, and the TF content of a
  tumour vessel's wall is still an input that the rule needs and that no run here has.
- **A later step** may fit a factor for platelets, or a power for the TF content, to these
  experiments. That is a calibration with its own note. It is not made here.

## 9. The limits of this scoring

- One reader. Section 1 says what was done about that; it is not the same as a second person.
- The first paper's plasma data are few: 12 markers in one plot and 9 in the other, most
  conditions with one or two runs.
- The supplement of the second paper was not read, and B2 rests on fibrin for the smallest
  spot.
- The bead spots are read downstream of four others, and each is scored by itself.
- The two papers of Kastrup et al. were read through a helper, in part, for one number each.
- Where this note quotes a paper, the words were checked against the text extracted from the
  file (for Kastrup et al., against the helper's quotation). A quotation is written in plain
  characters (um, s-1, cm2), and the one reference number that stands inside a quotation,
  after "clot times", is left out. A few words are quoted; nothing else of any paper is
  reproduced here.

## 10. The files

In `refs/rule_experiments_working/`:

| File | What it is |
|---|---|
| `score.py` | the counting, committed with the rule note before the papers were read; unchanged |
| `reading_1_by_eye.csv`, `reading_2_pixels_and_text.csv` | the two readings |
| `compare_readings.py`, `compare_readings_output.txt` | the two readings side by side |
| `conditions.csv`, `points.csv` | what is counted |
| `score_output.txt` | what `score.py` prints for them |
| `second_way.py`, `second_way_output.txt` | the same numbers worked a second way; then the readings made after the look |
| `tables.py`, `tables_output.txt` | the tables of conditions of this note |
| `check_results_note.py` | checks the numbers of this note, and of its section in `refs/cmbe_record.md`, against the files above |

To repeat the counting:

    python3 -I -B refs/rule_experiments_working/score.py refs/rule_experiments_working/conditions.csv refs/rule_experiments_working/points.csv
    python3 -I -B refs/rule_experiments_working/second_way.py
    python3 -I -B refs/rule_experiments_working/compare_readings.py
    python3 -I -B refs/rule_experiments_working/tables.py
    python3 -I -B refs/rule_experiments_working/check_results_note.py

## The papers

- Shen F, Kastrup CJ, Liu Y, Ismagilov RF. Threshold response of initiation of blood
  coagulation by tissue factor in patterned microfluidic capillaries is controlled by shear
  rate. Arterioscler Thromb Vasc Biol 2008;28:2035-2041. doi:10.1161/ATVBAHA.108.173930
- Onasoga-Jarvis AA, Puls TJ, O'Brien SK, Kuang L, Liang HJ, Neeves KB. Thrombin generation
  and fibrin formation under flow on biomimetic tissue factor-rich surfaces. J Thromb Haemost
  2014;12:373-382. doi:10.1111/jth.12491
- Kastrup CJ, Runyon MK, Shen F, Ismagilov RF. Modular chemical mechanism predicts
  spatiotemporal dynamics of initiation in the complex network of hemostasis. Proc Natl Acad
  Sci USA 2006;103:15747-15752. doi:10.1073/pnas.0605560103
- Kastrup CJ, Shen F, Runyon MK, Ismagilov RF. Characterization of the threshold response of
  initiation of blood clotting to stimulus patch size. Biophys J 2007;93:2969-2977.
  doi:10.1529/biophysj.107.109009
