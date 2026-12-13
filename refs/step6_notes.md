# HemoOS research step 6 (first version): low oxygen raises tissue factor, and the loop closes

Written 15 and 16 November 2026. Code: `src/loop.jl`. Scripts: `scripts/step6.jl`,
`scripts/loop_try.jl`. Tests: the last two sections of `test/runtests.jl`. What the literature
says about low oxygen and tissue factor (TF) comes from a reading session of 15 November
(report "HemoOS source check 3", part D): one abstract and two full texts by Rong et al. The
form of the feedback, its strength and its reach are assumptions made here. Nothing in this
step has been compared with an experiment. Section 7 says what was checked independently.

## 1. Summary

- **Why this step.** Steps 2 to 5 run one way: TF on a vessel wall starts clotting, a vessel
  in which clotting starts is counted as blocked, the tissue behind it loses oxygen, and its
  cells may die. Glioma cells short of oxygen also make more TF. That is a way back, and it
  closes a loop: more TF, more clots, less oxygen, more TF. The question of this step is
  whether that loop, once it is in the model, stays small or runs through the tissue.
- **What was built.** A working vessel exposes TF over a length L = L0 (1 + gain h). L0 is the
  length before any feedback. h is the share of the tissue in the vessel's "zone" whose oxygen
  is below 7 mmHg. The zone is the vessel's own territory (the tissue nearer to it than to any
  other vessel) or all tissue within a given distance. A vessel clots when its wall shear rate
  is below the step 2 threshold for its L. Blocked vessels stay blocked. Oxygen map, h, L, new
  clots: that is one round, and rounds repeat until nothing changes. A second version puts
  the cells of step 5 into the loop.
- **What is not known.** The gain (how strongly low oxygen raises TF), the reach of the zone,
  and the oxygen level at which TF rises. No measured value for any of them was found. Every
  result below is therefore a scan, and none is a prediction.
- **What is verified.** That the pieces do what they say (15 of 15 script
  checks, 38 tests): territories, the share of a zone short of oxygen, a small case in
  which the next clots can be worked out by hand, the same oxygen map as the solver of step 3
  when the gain is zero, and a grid check of the base case and of the case with the fewest
  first clots. An independent review traced 339 numbers of an earlier version of these notes to the result files, found two of them wrong and several statements that went too far, and showed that one comparison depended on the grid. All of it is corrected here; the results that changed in the process have not been reviewed again (section 7).
- **What it shows**, with the TF length of the abstract (350 um, so that half the vessels clot
  at first) unless said otherwise:
  1. *If the cells keep using oxygen at the full rate, the loop adds clots, and how many
     depends on the spacing of the vessels.* Vessels 220 um apart, own territory: 51% of the
     vessels are blocked at first, and 57%, 64%, 76% and 90% in the end for gains of 0.5, 1,
     2 and 4. The tissue below 0.7 mmHg goes from 33% to 40%, 49%, 64% and 84%.
  2. *Closely spaced vessels are protected only if the feedback is local.* Vessels 140 um
     apart, own territory: no gain adds a single clot, because a working vessel keeps its own
     territory supplied. If a vessel is affected by all tissue within 200 um, a gain of 4
     blocks 93% of them.
  3. *With a strong feedback there is a tipping point.* Vessels 220 um apart, zone within
     200 um, gain 8: with 100 um of TF at the start 29% of the vessels end blocked, with
     150 um 88%. Without feedback those two lengths give 3% and 11%. At 100 um, 9 of the 16
     draws end with fewer than a quarter of the vessels blocked, 2 with more than three
     quarters and 5 in between; the draws that end low are those with no first clot or
     few.
  4. *Faster flow leaves the loop little to work on, and a lower oxygen level for the rise
     in TF weakens it* (220 um, own territory, gain 2: 76% blocked in the end). With a mean
     shear rate of 150 instead of 77 s^-1: 14.1% blocked at first and 17.8%
     in the end. If TF rises only below 3.5 mmHg: 54.3%.
  5. *With the cells of step 5 in the loop, the answer depends on what TF follows* (vessels
     220 um apart, own territory, 2 days; without cells the loop ends at 76% and 90% blocked
     for gains of 2 and 4). The cells of step 5 switch to a low-oxygen state within about an
     hour and then use a fifth of the oxygen, so the oxygen around the working vessels comes
     back; TF needs 6 to 8 hours to rise. If TF follows the oxygen of the moment in the
     vessel's own territory, the loop all but disappears: with a gain of 4, 52.3% of the
     vessels end blocked, against 50.7% at first. If TF follows the low-oxygen state of
     the cells, which they keep for days, most of the loop is still there: 69.1% and
     83.2%. And if the zone reaches 200 um, the oxygen of the moment keeps the loop
     going as well (77.3% with a gain of 2), because the tissue of the blocked
     vessels stays without oxygen.
  6. *Cells that move carry the loop further.* Cells in the low-oxygen state have ten times
     the motility of the others and take that state into the territory of working vessels. Cells
     that keep the full oxygen use end at 83.2% blocked (gain 2); the same cells held in
     place end at 76.6%, which is the loop without cells (76.0%).
- **What it means.** The loop exists in the model, and it can run away. Whether it does hangs
  on the gain, the reach and the oxygen level, none of which is known, and, once cells are in
  it, on a fourth thing: whether TF stays up with the low-oxygen state of a cell or follows
  the oxygen of the moment (which matters when only the tissue close to a vessel counts). The
  step turns the question "is there a tipping point?" into a list of four measurements
  (section 9).
- **What it does not show.** That the loop runs in a tumour, or how strong it is.

## 2. The model (`src/loop.jl`)

**The static loop** (`tf_loop`). Oxygen is the step 3 field: every point of tissue uses oxygen
at the full rate, for ever.

1. Round 0: every vessel whose wall shear rate is below the threshold for L0 clots (step 3).
2. The oxygen field is computed for the vessels still working.
3. For every working vessel k, h_k is the share of the tissue in its zone below the hypoxia
   level (7 mmHg), and its TF length becomes L_k = L0 (1 + gain h_k).
4. Every working vessel whose shear rate is below the threshold for its L_k clots.
5. Back to 2 until no vessel clots.

**The loop with cells** (`tf_loop_cells`). The tissue holds the cells of step 5. After round
0 the cells live for 8 hours (the time TF needs to rise). Then h_k is measured, the vessels
clot as above, and the cells live for another 8 hours. Two measures of h are offered: the
amount of cells in the low-oxygen state in the zone (the default: TF as part of the cell's
response to low oxygen, which the cell keeps for days), or the share of the zone below 7 mmHg
at that moment. The run has a fixed length, here 2 days.

**The rule.** The threshold shear rate as a function of the TF length is the rule of step 2
for a 20 um vessel, computed at 100, 200, 400 and 800 um of TF (19.4, 37.0, 71.7 and
140.1 s^-1) and read off straight lines between and beyond these points. The feedback can
push L beyond 800 um; `scripts/step6.jl rule` computes the threshold at 1200 and 1600 um
(207.9 and 276.1 s^-1) and finds the straight line within 1% of it (1 of 1 check passed).

**The arrays** are those of step 3 and of the abstract: a regular array of vessels of radius
10 um, the inner 19 scored, wall shear rates drawn from a log-normal distribution with mean
77 s^-1 and coefficient of variation 0.7, the same 16 draws. Grid cells of 4 um, as in
step 5 (step 3 used cells of 2 um).

What is assumed here and not taken from anywhere:

1. **The form of the feedback.** TF length proportional to the share of the zone that is
   short of oxygen. The literature says that low oxygen raises TF in glioma cells; it does not
   say how that reaches the blood of a vessel that still works, whose own wall is well
   supplied. A signal that travels through the tissue, a leaky vessel wall, or the vessel
   passing through poorly supplied tissue further along are all possible; the model takes no
   side and offers the reach as a parameter.
2. **Length instead of density.** Step 2 has a tested rule for the length of wall that exposes
   TF at one surface density. Low oxygen is taken to lengthen that wall, not to raise the
   density on it, because only the first can be fed into the rule.
3. **A sharp level.** Tissue counts as short of oxygen below 7 mmHg and not at all above.
4. **Rounds.** In the static loop a round has no duration. In the loop with cells it lasts
   8 hours.

## 3. Parameters and where they come from

Grades: **A** = read in the source or its abstract by the reading session of 15 November;
**B** = derived here from grade-A values; **C** = assumed or chosen here.

| Quantity | Value | Basis | Grade |
|---|---|---|---|
| Low oxygen raises TF in glioma cells | yes | "Cell exposure to hypoxia (1% O2) markedly increased TF expression"; hypoxic cells clotted plasma faster, and antibodies to TF or plasma without factor VII prevented it (Rong et al., Cancer Res 2005, abstract) | A |
| Time for TF to rise | 6 to 8 h; rounds of 8 h | "hypoxia (1% O2) induces tissue factor expression after 6 to 8 hours" in two glioma cell lines (Rong et al., Cancer Res 2006, citing the 2005 paper) | A |
| Oxygen level | 7 mmHg, the hypoxia level of steps 3 and 5 | the experiments used 1% oxygen, which is 7.6 mmHg; whether TF rises at higher levels was not read | B |
| Gain | scanned, 0.5 to 8 | no number was found: the texts say "markedly", "strongly"; the values are in figures that were not read | C |
| Reach of the zone | own territory, or 100, 200, 300 um | assumed (section 2, point 1) | C |
| TF length at the start L0 | 350 um in parts 2, 4 and 5; 100 to 500 um in part 3 | the abstract's case: half the vessels clot at first | C |
| Rule of step 2, shear rates, array | as steps 2 and 3 | step 2 and step 3 notes | - |
| Cells | as step 5 | step 5 notes | - |

One more sentence of the literature bears on the whole step. Rong et al. (Cancer Res 2009),
on a finding about mutations and TF, write that "it establishes that mutation may be the
first event leading to thrombosis and that the ensuing hypoxia and necrosis may amplify the
effect". That is the loop of this step, stated as a possibility (A).

## 4. Checks

| Check | Result |
|---|---|
| Territories | every tissue cell belongs to exactly one; the 19 scored ones have the same size within 3% |
| Every vessel open: is any scored tissue below 7 mmHg? | none at 140, 180 and 220 um (lowest oxygen 43.9, 29.9 and 13.4 mmHg). At 240 um the lowest is 6.2 mmHg and 10.0% is below 7 mmHg on this grid (4.3 to 15.0% of each vessel's own territory); on a grid twice as fine 7.3 mmHg and 0.0% |
| Gain zero | the oxygen map of the loop is the one that the solver of step 3 gives for the same blocked vessels, within 0.01 mmHg (draw 1 at every spacing). Tissue below 0.7 mmHg: 3.9% (140 um) and 40.6% (240 um), as in step 5 on the same grid; step 3, on cells of 2 um, had 3.7% and 39.7% |
| More gain | never leaves fewer vessels blocked, in any draw, zone or spacing |
| Vessels 140 um apart | in no draw does a working vessel have any of its own territory below 7 mmHg |
| A case worked out by hand (test) | a vessel and its six neighbours; the gain that lifts the neighbours' threshold to their shear rate is computed from their hypoxic share; just above it they all clot in the next round, just below it none does |
| Grid cells of 2 um instead of 4 um (220 um, own territory, gain 2) | 75.3% blocked in the end against 76.0%; with a mean shear rate of 150 s^-1, where first clots are few, 17.4% against 17.8% |
| The same for all four gains (a separate run, not part of the script) | 220 um: 56.6, 63.8, 75.3 and 88.8% on cells of 2 um against 56.6, 64.1, 76.0 and 89.8%. 240 um: 62.2, 71.4, 85.5 and 96.4% against 62.8, 73.4, 87.2 and 96.7% |
| The loop with cells, with cells that keep the full oxygen use and do not move (220 um, own territory, gain 2) | 76.6% against 76.0% in the static loop |

The checks on more gain, on the oxygen level and on faster flow follow from how the model is
built. They guard against coding errors and are not results.

Vessels 240 um apart sit at the edge of the hypoxia level before any clot. On the 4 um grid
every vessel 240 um apart starts with 4.3 to 15.0% of its own territory below
7 mmHg (none on cells of 2 um), so TF is raised a little everywhere before anything has
clotted. With half the vessels blocked at first that moves the result by 2 points or less
(table above). With few first clots it moves it a great deal: the independent review of
section 7 found that with a mean shear rate of 150 s^-1 the 240 um array ended at 48% blocked
on cells of 4 um and at 38% on cells of 2 um. Parts 3 to 5 of the script therefore use
vessels 220 um apart, where the lowest oxygen before any clot is 13.4 mmHg. The 240 um rows of
section 5.1 are kept because 240 um is the spacing of the abstract's array; all of them start
with half the vessels blocked.

## 5. Results

### 5.1 The loop on the arrays of step 3 (cells keep the full oxygen use)

350 um of TF at the start. At first 50.7% of the 19 scored vessels are blocked (26.3 to 84.2%
over the 16 draws) at every spacing. Vessels blocked in the end, % of the 19, mean over the
draws:

| Vessels apart | Zone | gain 0.5 | gain 1 | gain 2 | gain 4 |
|---|---|---|---|---|---|
| 140 um | own territory | 50.7 | 50.7 | 50.7 | 50.7 |
| | within 100 um | 51.3 | 51.3 | 51.3 | 52.6 |
| | within 200 um | 53.0 | 56.2 | 66.8 | 92.8 |
| | within 300 um | 54.3 | 60.5 | 77.6 | 99.0 |
| 180 um | own territory | 53.0 | 53.3 | 54.6 | 56.6 |
| | within 100 um | 53.3 | 53.3 | 55.9 | 60.9 |
| | within 200 um | 59.9 | 69.4 | 83.2 | 98.0 |
| | within 300 um | 61.5 | 73.4 | 89.5 | 99.0 |
| 220 um | own territory | 56.6 | 64.1 | 76.0 | 89.8 |
| | within 100 um | 54.6 | 56.3 | 65.5 | 76.6 |
| | within 200 um | 63.2 | 74.0 | 87.8 | 98.7 |
| | within 300 um | 64.8 | 77.0 | 92.8 | 99.0 |
| 240 um | own territory | 62.8 | 73.4 | 87.2 | 96.7 |
| | within 100 um | 56.9 | 63.5 | 74.7 | 87.5 |
| | within 200 um | 66.1 | 78.9 | 91.8 | 98.7 |
| | within 300 um | 66.8 | 80.6 | 93.1 | 99.0 |

Tissue below 0.7 mmHg (the "necrotic" label of step 3), % of the scored tissue, at first and
in the end for the vessel's own territory:

| Vessels apart | at first | gain 0.5 | gain 1 | gain 2 | gain 4 |
|---|---|---|---|---|---|
| 140 um | 3.9 | 3.9 | 3.9 | 3.9 | 3.9 |
| 180 um | 15.5 | 18.9 | 19.3 | 22.1 | 26.3 |
| 220 um | 33.1 | 39.8 | 48.9 | 64.4 | 84.3 |
| 240 um | 40.6 | 54.1 | 66.2 | 83.5 | 95.9 |

- **The spacing decides whether a local feedback can start.** A working vessel holds its wall
  at 60 mmHg. At 140 um its whole territory stays above 7 mmHg whatever its neighbours do, so
  h is zero and nothing follows. At 220 um the far corners of a territory fall below 7 mmHg
  when neighbours are blocked. (At 240 um they are at that level even before, on this grid:
  section 4.)
- **The reach decides it as much.** A zone of 200 or 300 um takes in the territories of
  blocked neighbours, and then closely spaced vessels are not protected: 140 um apart with a
  gain of 4, 93% and 99% end blocked.
- **The loop needs few rounds:** 5.4 or fewer on average in every row, 11 at most (both in
  the row 140 um, within 200 um, gain 4).
- The spread between draws is wide. With 220 um, own territory and a gain of 1 the 16 draws
  end between 37% and 100% blocked.

### 5.2 Is there a tipping point?

Vessels 220 um apart (well supplied before any clot), the TF length at the start varied.
Vessels blocked in the end, % of the 19 scored, mean over the 16 draws:

Zone: own territory

| TF length at the start | no feedback | gain 1 | gain 2 | gain 4 | gain 8 |
|---|---|---|---|---|---|
| 100 um | 3.3 | 3.3 | 3.3 | 3.6 | 3.9 |
| 150 um | 11.2 | 12.2 | 12.2 | 20.1 | 40.8 |
| 200 um | 18.4 | 23.0 | 30.9 | 45.7 | 70.4 |
| 250 um | 28.6 | 40.1 | 50.0 | 69.7 | 94.1 |
| 300 um | 40.5 | 52.3 | 68.1 | 84.5 | 98.0 |
| 350 um | 50.7 | 64.1 | 76.0 | 89.8 | 99.3 |
| 400 um | 57.9 | 72.7 | 84.2 | 96.7 | 99.7 |
| 500 um | 68.8 | 84.2 | 92.8 | 98.7 | 100.0 |

Zone: within 200 um

| TF length at the start | no feedback | gain 1 | gain 2 | gain 4 | gain 8 |
|---|---|---|---|---|---|
| 100 um | 3.3 | 3.3 | 3.9 | 7.2 | 28.9 |
| 150 um | 11.2 | 12.5 | 22.4 | 46.1 | 87.5 |
| 200 um | 18.4 | 31.2 | 46.1 | 76.6 | 98.7 |
| 250 um | 28.6 | 49.3 | 70.1 | 90.1 | 99.3 |
| 300 um | 40.5 | 65.5 | 81.6 | 97.4 | 100.0 |
| 350 um | 50.7 | 74.0 | 87.8 | 98.7 | 100.0 |
| 400 um | 57.9 | 80.9 | 93.8 | 99.0 | 100.0 |
| 500 um | 68.8 | 91.1 | 97.4 | 100.0 | 100.0 |

- **Without feedback the blocked share rises smoothly** with the TF length: it is the share
  of vessels whose shear rate lies below the threshold. The largest rise for 50 um more TF is
  12 percentage points.
- **Feedback makes the rise steeper.** The largest rise for 50 um more TF is 17, 19, 26 and
  37 points for gains of 1, 2, 4 and 8 (own territory) and 19, 24, 39 and 59 points (within
  200 um).
- **At a gain of 8 and a reach of 200 um the change is abrupt.** With 50 um more TF (100 to
  150 um) the mean goes from 29% to 88%. At 100 um, 9 of the 16 draws end below 25% blocked,
  2 above 75% and 5 in between. At 150 um, 13 of 16 end above 75%.
- **How a draw ends at 100 um goes with how many first clots it has.** First clots among all
  37 vessels, draw by draw: 6 1 2 2 1 0 2 1 0 2 0 2 1 0 1 4. Vessels blocked in the end, of the inner 19:
  19 12 1 1 6 0 12 0 0 1 0 12 0 0 5 19. The draws without a first clot end with none, and the two draws with the most
  first clots are the two that end fully blocked. So the TF length at which the array tips
  depends on its size as well: a larger array holds a first clot at a shorter TF length.
- **At a gain of 1 or 2 there is no tipping point,** only a steeper curve.

### 5.3 One thing changed at a time

Vessels 220 um apart, 350 um of TF, own territory, gain 2: 76.0% of the vessels blocked
in the end (50.7% at first).

| Change | Blocked at first, % | Blocked in the end, % |
|---|---|---|
| none | 50.7 | 76.0 |
| TF rises below 3.5 mmHg instead of 7 | 50.7 | 54.3 |
| TF rises below 14 mmHg | 50.7 | 90.8 |
| mean shear rate 100 s^-1 instead of 77 | 34.2 | 53.0 |
| mean shear rate 150 s^-1 | 14.1 | 17.8 |
| the tissue uses twice the oxygen | 50.7 | 89.8 |
| grid cells of 2 um | 50.7 | 75.3 |
| grid cells of 2 um, mean shear rate 150 s^-1 | 14.1 | 17.4 |

Faster flow means fewer first clots, and then the loop has less to work on: with a mean shear
rate of 150 s^-1, 14.1% of the vessels clot at first and 17.8% end blocked.

### 5.4 The loop with the cells of step 5 in it

Vessels 220 um apart, 350 um of TF, the same 16 draws, rounds of 8 hours for 2 days;
50.7% of the vessels are blocked at first. Every 8 hours TF is set anew, either from the
cells in the low-oxygen state in the vessel's zone ("the cell state") or from the share of the
zone below 7 mmHg at that moment ("the oxygen"). The last column is the latest of the 6 rounds
in which any of the 16 draws added a clot.

| Cells | TF follows | Zone | Gain | Blocked in the end, % | The static loop (5.1), % | Last clot in round |
|---|---|---|---|---|---|---|
| keep the full oxygen use and do not move | the cell state | own territory | 2 | 76.6 (47.4 to 100.0) | 76.0 | 3 |
| keep the full oxygen use | the cell state | own territory | 2 | 83.2 (52.6 to 100.0) | 76.0 | 6 |
| cut their oxygen use to a fifth (step 5) | the cell state | own territory | 2 | 69.1 (36.8 to 100.0) | 76.0 | 6 |
| the same | the cell state | own territory | 4 | 83.2 (47.4 to 100.0) | 89.8 | 6 |
| the same | the oxygen | own territory | 4 | 52.3 (26.3 to 84.2) | 89.8 | 2 |
| the same | the cell state | within 200 um | 2 | 85.2 (52.6 to 100.0) | 87.8 | 4 |
| the same | the oxygen | within 200 um | 2 | 77.3 (42.1 to 100.0) | 87.8 | 6 |

- **Cells that keep the full oxygen use and stay where they are give the static loop back**
  (76.6% against 76.0%). This is the check that the two versions of the loop agree.
- **Cells that move add clots** (83.2%). A cell in the low-oxygen state has ten times
  the motility of a well-oxygenated one (it spreads about three times as far in the same
  time) and needs 96 hours to switch back. Such cells spread from the tissue of blocked
  vessels into the territories of working ones, and there they count towards TF although the
  oxygen around them is not low.
- **The cut in oxygen use takes part of the loop away** (69.1% instead of 83.2%
  with a gain of 2), **and nearly all of it if TF follows the oxygen of the moment in the
  vessel's own territory** (52.3% with a gain of 4, against 83.2% if it follows
  the cell state). The reason is the race of step 5. The cells switch within about an hour
  and then use a fifth of the oxygen, so the oxygen around working vessels comes back before
  TF has risen. In a cluster of 7 blocked vessels among 19, 220 um apart, 9.5% of the
  tissue in the working vessels' territories is below 7 mmHg at first; 8 hours later
  0.0% is, while the cells in the low-oxygen state there amount to 5.2% of the
  starting cells.
- **A wider zone keeps the loop, whatever TF follows** (85.2% for the cell state
  and 77.3% for the oxygen, against 87.8% without cells). It takes in the
  territories of blocked vessels, and there nothing comes back: in the same cluster
  80.8% of the tissue of the blocked vessels is still below 7 mmHg after 8 hours.
- **With cells that move and the own territory as zone, the run has not come to rest after
  2 days** when TF follows the cell state: the last clot is added in round 6,
  6 and 6 of 6 in those three rows. In a separate run of 3 days
  (9 rounds; not part of the script) the cells of step 5 ended at 69.4% and 84.9% blocked for
  gains of 2 and 4 and cells that keep the full oxygen use at 84.2%, with clots still being
  added in the last round. The last row of the table (the oxygen, within 200 um) also adds a
  clot as late as round 6. In the other three rows the run is at rest by round
  4.

## 6. Pictures

`scripts/step6.jl` writes, into `figures/`:

- `step6_map_first.svg`, `step6_map_end.svg`: the oxygen map of one draw (220 um apart, own
  territory, gain 2) with the first clots and after the loop has run: 47.4% of the
  vessels blocked at first and 73.7% in the end, tissue below 0.7 mmHg 21.9%
  and 51.0%.
- `step6_gain.svg`, `step6_gain_reach200.svg`: vessels blocked in the end against the gain,
  one curve per spacing, for the two zones.
- `step6_tipping_own.svg`, `step6_tipping_reach200.svg`: vessels blocked in the end against
  the TF length at the start, one curve per gain (section 5.2).

`scripts/loop_try.jl` writes `loop_try_first.svg` and `loop_try_end.svg` for an array of your
choice.

## 7. Independent checks

An independent reviewer (a separate session that was given only the package, the result files
and the logs of three separate runs) audited these notes and reviewed `src/loop.jl`,
`scripts/step6.jl`, `scripts/loop_try.jl` and the tests of this step on 16 November. It worked
on the version before the changes listed below.

**What it checked.** 339 numbers of the notes were traced to the result files. The 164 entries
of the tables of sections 5.1 and 5.2 were recomputed from the csv files by program, with no
mismatch. Section 2 was compared line by line with the code. It ran experiments of its own
(about 9 minutes of computing): the draws generated again, the 140 um array, the faster-flow
case on two grids, and single runs of the loop with cells. It found no error of logic in
`src/loop.jl`.

**What it found, and what was done about it.**

| Finding | What was done |
|---|---|
| Two numbers were wrong: "5 or fewer rounds on average" (one row has 5.4), and 84% for a value of 83.5% | corrected |
| "At 100 um the 16 draws do not end in the middle" was false: 5 of the 16 end between a quarter and three quarters blocked | corrected in sections 1 and 5.2; the script prints the middle count |
| The faster-flow rows, then computed at 240 um, depended on the grid: 48% blocked in the end on cells of 4 um, 38% on cells of 2 um. At 240 um the 4 um grid leaves part of every territory below 7 mmHg before any clot | part 4 of the script now runs at 220 um and checks the grid for the case with few first clots (17.4% against 17.8%); section 4 and limitation 10 say what the grid does at 240 um; the summary takes its example from 220 um |
| "If TF follows the oxygen of the moment the loop stops" had been run for the own territory only. With a zone of 200 um one draw of the reviewer's went from 6 to 18 of 19 vessels blocked | the case was added for all 16 draws (last row of the table in section 5.4), and the statements name the zone |
| "Which side a draw ends on depends on where its first clots lie" was shown by no run; the outcome goes with the number of first clots | replaced by the first clots draw by draw (section 5.2); limitation 9 says that the TF length at which the array tips depends on its size |
| "The run does not come to rest" held for three rows of the table only | the table of section 5.4 gives the last round with a new clot for every row |
| Three of the script's checks could not fail (two "the loop never unblocks a vessel", and "without gain the loop is step 3") | the first two were removed; the third now compares the oxygen map with the solver of step 3 |
| Smaller points: check labels that said more than they tested; "as in step 3" for values that are step 5's; two docstrings; "ten times faster" for ten times the motility; dead cells and TF; no warning in `loop_try.jl` when the rule is used outside its table | corrected |

**What it did not check.** The literature of section 3 (it had no network access). The
pictures. The 16-draw numbers of the loop with cells, which it compared with the result file
and did not compute again. And everything that changed after the review: the numbers of
sections 5.3 and 5.4, the grid rows of section 4 and the pictures come from the run made after
these changes and have not been looked at by a second party.

## 8. Limitations

1. **The feedback is an assumed form with unknown strength and reach.** Nothing here fixes
   the gain, the reach or the oxygen level; the literature read gives no number for any of
   them. The tables are scans.
2. **How low oxygen in the tissue raises the TF that the blood of a working vessel meets is
   not modelled** (section 2, point 1). With the strictest reading, the vessel's own
   territory, closely spaced vessels are untouched; with a reach of 200 um they are not.
3. **Length stands in for density.** The step 2 rule was tested at one TF surface density.
   Whether a higher density acts like a longer patch is not known.
4. **The rule is used beyond its table.** It was computed up to 800 um of TF and checked up
   to 1600 um; with a gain of 8 the model asks for lengths of up to 4500 um (section 5.2).
5. **Everything upstream is inherited.** The start of clotting is counted as a blocked vessel
   (step 4 showed that this is not settled above half the threshold). The oxygen side is
   step 3's, the cells are step 5's, with their limits.
6. **Blocked vessels stay blocked, and flow does not change.** A blocked vessel should send
   its flow elsewhere and change the shear rates of its neighbours, which could help or hurt
   them. That is step 7.
7. **The static loop has no time and no cells.** It is the loop for cells that keep the full
   oxygen use for ever and do not move. The loop with cells runs for 2 days, on one spacing
   (220 um), with one cell model. In it TF is set every 8 hours from the state of that moment,
   a crude stand-in for a rise that takes 6 to 8 hours, and with cells that move and a local
   zone the run has not come to rest after 2 days (section 5.4). The oxygen level at which TF
   rises (7 mmHg) was not varied in the loop with cells.
8. **Dead cells make no TF in the loop with cells** when TF follows the cell state, and TF
   made earlier does not persist when cells die. When TF follows the oxygen, tissue below the
   level counts whether its cells are alive or dead.
9. **The array is regular and small**, 19 scored vessels among 37 (61 at 140 um) and 16
   draws; the spread between draws is wide. A tipping point in a small array shows as a
   spread between draws, not as a sharp line, and the TF length at which it comes depends on
   the size of the array (section 5.2).
10. **Vessels 240 um apart are at the edge of the hypoxia level** before any clot, and on
    the 4 um grid they are below it in the corners of every territory (section 4). The
    results at that spacing depend on the grid when few vessels are blocked at first. Only
    the rows of section 5.1 use that spacing; they start with half the vessels blocked and
    move by 2 points or less on cells of 2 um. Everything else is at 220 um, 180 um or
    140 um. Whether cells of 2 um are themselves fine enough at 240 um was not tested.
11. **Not compared with any experiment.**

## 9. Measurements that could decide

1. **By what factor low oxygen raises TF on glioma cells, and at what oxygen levels.** The
   gain and the level. The numbers are in the figures of Rong et al. 2005 and 2006, which
   were not read.
2. **How far from a clotted vessel other vessels clot.** The reach. In sections, are
   thrombosed vessels clustered, and over what distance?
3. **How much and how fast glioma cells short of oxygen cut their oxygen use.** The unknown
   of step 5; it decides whether the low oxygen is still there when TF has risen.
4. **Whether TF stays up once a cell has had too little oxygen,** or follows the oxygen of
   the moment.

## 10. What may and may not be said

May be said:

- If low oxygen raises TF, as reported for glioma cells, a model that links clotting, vessel
  blockage and tissue oxygen contains a loop in which clots lead to more clots.
- In this model the loop is weak or absent when vessels are closely spaced and the feedback
  is local, and strong when vessels are far apart or the feedback reaches further; with a
  strong feedback 50 um more TF (100 to 150 um) takes the array from mostly open to mostly
  blocked.
- In this model, cells that cut their oxygen use within an hour of running short (as a
  published cell model assumes) stop the loop only if TF follows the oxygen of the moment and
  only the tissue close to the vessel counts. If TF stays up with the low-oxygen state of the
  cells, or if tissue further away counts, most of the loop remains.

May not be said:

- That tumours have such a tipping point, or where it lies. No strength of the feedback was
  measured or found.
- Any percentage from the tables as a prediction.
- That closely spaced vessels are safe: that holds for one reading of the feedback only.

## 11. Where the project stands on the way from tissue factor to a tumour

| Link | State |
|---|---|
| Tissue factor starts clotting under flow (steps 1 and 2) | built; one fitted parameter; compared with one experiment and one published model |
| Clotting blocks the vessel (step 4) | first version, plasma only; not compared with an experiment; the arrays still count the start of clotting as a blockage |
| A blocked vessel leaves tissue without oxygen (step 3) | built and checked against Krogh's cylinder |
| Tissue without oxygen dies (step 5) | first version; a published cell model; the answer is a range |
| Low oxygen raises tissue factor (this step) | first version; the loop is closed; its strength and reach are unknown and scanned |
| A vessel network in which the flow finds other ways (step 7) | first version (`refs/step7_notes.md`): an idealised honeycomb; the count of vessels one by one does not survive it |

## 12. Reproduce

    julia --project=. test/runtests.jl                    (519 tests)
    julia --project=. -t auto scripts/step6.jl            (15 checks; about 40 minutes on 4 cores; writes results/step6.txt and the pictures)
    julia --project=. scripts/step6.jl rule               (the rule beyond its table; about 5 minutes)
    julia --project=. scripts/loop_try.jl 220 350 2       (one array of your choice, with its two maps)

The output of the first run of `scripts/step6.jl`, as it came out where the code was written,
is in `expected/step6.txt`.
