# HemoOS research step 5 (first version): cells that live, change, move and die on the oxygen map

Written 15 November 2026, and corrected the same day after an independent recomputation, a
code review and an audit of these notes (section 7). Code: `src/cells.jl` (the model) and `src/cellview.jl` (pictures).
Scripts: `scripts/step5.jl`, `scripts/cells_in_array.jl`, `scripts/cells_try.jl`. Tests: the
last eight sections of `test/runtests.jl`. The cell model comes from one paper,
Martinez-Gonzalez, Calvo, Perez Romasanta and Perez-Garcia, Bull Math Biol 2012;74:2875-2896
(PMC3510407). A separate reading session read its full text on 15 November (report "HemoOS
source check 3"). Its equations exist only as pictures and were copied by eye. Nothing in this
step has been compared with an experiment.

## 1. Summary

- **Why this step.** Step 3 put the label "necrotic" on tissue whose oxygen was below 0.7 mmHg.
  No cell died and no time passed (step 3 notes, limitation 3). The 4% and 40% "necrosis" of
  the abstract are that label. This step puts cells on the oxygen map and asks two things: how
  long does dying take, and how much of the labelled tissue dies?
- **What was built.** Every point of tissue holds cells in a well-oxygenated state, cells in a
  low-oxygen state, and dead material. Below 7 mmHg cells switch to the low-oxygen state in
  about an hour. In that state they use a fifth of the oxygen, move ten times faster and
  divide half as fast. Below 0.7 mmHg they die, on average after 48 h. These are the equations
  and values of the paper named above, a published model of necrosis around a blocked vessel
  in glioblastoma. Oxygen is the step 3 field, recomputed at every time step for the cells
  present at that moment. Nothing is fitted.
- **What is verified.** The numerics: with every cell alive the oxygen field equals the step 3
  field digit for digit; dead tissue uses no oxygen (Krogh's formula with a dead shell);
  movement loses no cell and spreads at the stated rate; death without oxygen follows the
  exact curve; halving the time step, tightening the oxygen tolerance or halving the grid
  changes the results little (20 of 20 script checks, 75 tests). A second
  program, written independently, gave the same numbers for the one-dimensional cases and
  distances within 3 um for one vessel alone (section 7). The cluster and array results rest
  on this code alone. The run of the paper's own test case gives its timing within 2 days and
  does **not** reproduce its dead cores (section 5.1). Nothing has been compared with an
  experiment.
- **What it shows.**
  1. *Dying takes days.* With no oxygen at all, half the cells are dead after 34 h. In the
     vessel arrays of the abstract, half of the tissue that ends up dead is dead after about
     a day (1.24 days with vessels 240 um apart, 1.05 days with 140 um; both for cells
     that keep the full oxygen use and neither move nor grow). The 48 h behind this is an
     estimate by the paper's authors, for which the paper gives no measurement.
  2. *If low-oxygen cells keep using oxygen at the full rate, most of the labelled tissue
     dies.* Tissue that is mostly dead after 10 days: 36.8% against a label of
     40.6% (240 um), and 2.4% against 3.9% (140 um). If the cells also
     neither move nor grow: 38.3% and 3.2%.
  3. *If they cut their oxygen use to a fifth, as the paper assumes, most of the labelled
     tissue survives.* Mostly dead after 10 days: 4.7% (240 um) and 0.0%
     (140 um); counted as dead tissue, 5.3% and 0.0%. The reason is a race. The cells switch within about an hour, they then use
     less oxygen, oxygen reaches farther, and the cells that were without oxygen get some
     before they die. In the test cluster the share of tissue below 0.7 mmHg fell from 28.8%
     to 3.2% within 6 hours.
  4. *The same thing as a distance.* Around one working vessel in a large piece of tissue,
     the tissue is mostly dead beyond about 154 um from the vessel centre if the cells keep
     the full oxygen use (and neither move nor grow), and beyond about 262 um with the cut to
     a fifth (170, 194 and 218 um if low-oxygen cells use 0.75, 0.5 and 0.35 of the oxygen).
  5. *What the answer hangs on.* How much less oxygen the low-oxygen cells use (dead tissue
     in the test cluster: 3.4% with a fifth, 16.1% with a half, 26.1% with the full rate; the
     mostly-dead area is 2.7%, 15.8% and 26.1%, and the label 28.8%), how much oxygen the
     tissue uses in the first place (dead tissue 16.0% with twice as much), and how fast the
     cut comes: if anoxia kills cells whether or not they have switched and the switch takes
     24 h instead of 1 h, the dead tissue is 11.4%; with 48 h, 15.4%. The time death takes
     (24 to 96 h), movement, growth and the sharpness of the switches each move the 3.4% by
     about one percentage point or less.
- **What it means for the abstract.** The "necrosis" figures of the abstract count every
  point without oxygen as dead. In every array run made here (tissue full of cells at the
  start, 10 days, with and without movement) the dead area stayed below that label. So for a
  given set of blocked vessels, and if cells die only for lack of oxygen, the abstract's
  figure overstates the death, by an amount that depends on how the cells adapt. This is a
  result of these runs and not a law: on the paper's line, which starts half empty, the dead
  core without the cut (62 um) is wider than the stretch without oxygen at the start (34 um),
  because cells move in and die; and anything that blocks more vessels later, or kills cells
  in another way, would add to the label. The wording "upper bound" should therefore not be
  used without those conditions. The numbers of this step should not go into the abstract:
  they come from one unvalidated cell model and hang on quantities that were not measured
  here.
- **What it does not show.** It does not show that only about 5% of the tissue dies (dead
  tissue 5.3%, mostly-dead area 4.7% at 240 um), or that tumour cells survive a
  blocked vessel. It shows a range. With the cut in oxygen use almost none of the labelled
  tissue dies at 140 um and about a tenth of it at 240 um. Without the cut most of it dies:
  about nine tenths at 240 um and two thirds to four fifths at 140 um. Section 9 names the
  measurements that would decide.

## 2. The model (`src/cells.jl`)

Each grid cell of tissue holds three amounts, as fractions of the largest cell density the
tissue can hold: `n`, cells in the well-oxygenated state ("normoxic"); `g`, cells in the
low-oxygen state ("hypoxic"); `d`, dead material. With T = n + g + d:

    dn/dt = Dn lap(n) + n (1 - T)/tau_n + S_hn g/tau_hn - S_nh n/tau_nh
    dg/dt = Dh lap(g) + g (1 - T)/tau_h - S_hn g/tau_hn + S_nh n/tau_nh - S_hd g/tau_hd
    dd/dt =                                                              S_hd g/tau_hd

    K lap(P) = M0 (n + use_h g) P / (P + Pm),      P = P_blood in open vessels

- **Movement.** Cells of each state spread at random (first term). Dead material does not move.
  Nothing passes into a vessel or out of the tissue.
- **Growth.** Cells multiply while there is room (second term). Dead material takes up room.
  Where the tissue holds more than the largest density, the same term removes cells.
- **Switching.** S_nh is 1 below the hypoxia level (7 mmHg) and 0 above it: cells switch to the
  low-oxygen state in a time tau_nh. S_hn = 1 - S_nh: they switch back in a time tau_hn when
  oxygen returns.
- **Death.** S_hd is 1 below the anoxia level (0.7 mmHg): cells in the low-oxygen state die in
  a mean time tau_hd. Cells in the well-oxygenated state do not die: they must switch first.
- **Oxygen.** The last line is the step 3 equation with the consumption multiplied by the
  cells present. Dead material uses none. With n = 1 and g = 0 everywhere it is exactly step 3.

What is taken from the paper: the three cell equations, the oxygen levels, and every value in
the table of section 3 marked with it. What differs:

1. **Oxygen is steady at every moment.** The paper marches oxygen in time. Here the oxygen
   field is the settled field for the cells of that moment. Oxygen crosses 300 um of tissue in
   under a minute (L^2/D = 51 s), and the cells change over hours.
2. **The vessel wall is held at 60 mmHg**, as in step 3. The paper lets oxygen pass the wall at
   a limited rate (a transfer length of 0.1 cm), which, as that equation was read, supplies
   less (not computed here).
3. **The tissue's oxygen use is the step 3 value** (7.0 mmHg/s for full, well-oxygenated
   tissue). The paper gives a rate per cell and a density per area; its consumption in
   pressure units cannot be recovered from the text.
4. **Two dimensions.** The paper works on a line between two vessels; here the same equations
   run on the slice of step 3. `scripts/step5.jl` also runs the paper's line.
5. **The switches are smooth steps** of width `dP` = 0.1 mmHg (a tanh). The paper calls them
   "step-like" and gives no formula; the width it prints has a unit that cannot be used.
6. **In the array runs every point starts full of living cells** (n = 1). The paper seeds half
   of its line.
7. **One variant is not in the paper.** With `death_needs_switch = false`, anoxia kills cells
   in either state at the same rate. Then the switch time can be made longer without also
   delaying death (section 5.5). The default is the paper's rule.

How it is solved. One step of 300 s: (a) growth, switching and death in every grid cell by a
second-order step with the oxygen held; (b) movement by explicit steps between neighbouring
tissue cells, as many as stability needs; (c) the oxygen field is brought to the settled field
of the new cells, by the same sweeps as step 3, starting from the previous field, until no grid
cell changes by more than 1e-4 mmHg in a sweep. Grid cells are 4 um in the arrays and 2 um on
the line. A step longer than half the shortest of the model's times is refused.

Three measures of death are used, and they are not the same thing:

- **Mostly dead** is the share of the tissue's area where more than half of what is there is
  dead (d > n + g). The pictures draw it in grey. It is the measure to set beside the step 3
  label, which is also a share of area: the tissue below 0.7 mmHg at the moment the vessels
  block.
- **Dead tissue** is the mean of `d` over the tissue, counting at most 1 at any point. It also
  counts cells that have died where most are still alive.
- **Dead material** is the mean of `d` with no limit. Nothing in the equations keeps `d` below
  1: fast-moving cells keep entering a dead zone and dying there. It can therefore exceed the
  dead area and keeps rising where cells still arrive (model B below).

## 3. Parameters and where they come from

Grades: **A** = read in the paper's full text by the reading session of 15 November (verbatim
quotes are in the report "HemoOS source check 3"); **B** = derived here from grade-A values,
or from a search summary; **C** = assumed or chosen here. Grade A says the paper states the
value. It does not say the value was measured: the "basis" column gives what the paper names.

| Quantity | Value | Basis | Grade |
|---|---|---|---|
| Motility of normoxic cells D_n | 6.6e-16 m^2/s | Table 1: "6.6 x 10^-12 cm^2/s", citing Tjia and Moghe 2002 and Wang et al. 2009 | A |
| Motility of hypoxic cells D_h | 10 D_n | Table 1. The paper's text names 29 mm^2/year for these cells, about 140 times the table's value; the two do not agree and the paper does not say which was run. The table's value is used here: with it the far vessel is reached after 8.9 days against the paper's 8, and a motility 140 times larger would bring the cells there far sooner (not run) | A |
| Growth time, normoxic tau_n | 24 h | Table 1 ("doubling time", citing Ke et al. 2000). The equations use 1/tau as the rate, and so does this code | A |
| Growth time, hypoxic tau_h | 48 h | Table 1 (citing Giese et al. 2003; Berens and Giese 1999) | A |
| Switch to the low-oxygen state tau_nh | 1 h | Table 1 (citing Jewell and Gassmann 2001); no sentence in the paper justifies the value | A |
| Switch back tau_hn | 96 h | Table 1: "Estimated". The text mentions 48 to 72 h for one cell line | A |
| Mean time to death in anoxia tau_hd | 48 h | Table 1: "Estimated", with no supporting sentence. No measurement was found (section 8, limitation 1) | A |
| Oxygen use of a hypoxic cell `use_h` | 0.2 of a normoxic cell | Table 1: a fifth, citing Griguer et al. 2008 (U251 glioma cells). Griguer et al. was not read | A |
| Hypoxia level, anoxia level, Pm, vessel pressure | 7, 0.7, 2.5, 60 mmHg | Table 1; as in step 3 | A |
| Oxygen diffusivity, solubility, full consumption M0 | as step 3 | step 3 notes, section 3. M0 is grade C there | - |
| Width of the switches `dP` | 0.1 mmHg | chosen here (section 2, point 5) | C |
| Variant `death_needs_switch = false` | off by default | introduced here | C |
| Time step, oxygen tolerance | 300 s, 1e-4 mmHg | numerical choices, checked in section 4 | C |

## 4. Numerical verification

`scripts/step5.jl`, part 1 and the numerics lines of parts 2 and 4. `test/runtests.jl` repeats
the checks of part 1 on small cases.

| Check | Result |
|---|---|
| Every cell alive: the oxygen field against the step 3 solver | identical, digit for digit |
| Living cells out to 70 um around a vessel, dead beyond (constant consumption): Krogh's formula | 45.77 mmHg at the living edge by the formula; the dead shell holds 45.92 mmHg throughout; largest difference among the living cells 0.32% of the vessel pressure |
| Movement alone for 20 h | share of the cells lost or gained 3e-16; the variance grows by 2 D t (ratio 1.0) |
| No oxygen at all, no growth: normoxic to hypoxic to dead | dead after 3 days 0.77212, exact 0.77212; half are dead after 34.3 h, exact 34.3 h |
| Growth with plenty of oxygen | the logistic curve, within 1e-4 (test) |
| A front of well-supplied cells invading empty tissue | 13.66 um/day between days 6 and 14 and 14.56 um/day between days 14 and 30; on a grid twice as fine (1 um instead of 2 um) 13.64 and 14.53. See below |
| Half the time step, on a line where cells die (300 um, twice the oxygen use) | arrival 7.46 to 7.46 days; dead material 37.715 to 37.711 um |
| Oxygen tolerance 1e-7 instead of 1e-5 on that line | 7.46 days; 37.703 um |
| The cluster of section 5.3, model A, dead tissue after 2 days: oxygen tolerance 1e-6 instead of 1e-4; half the time step | 2.323% against 2.323%; 2.329% |
| Grid cells of 2 um instead of 4 um in that cluster | label 28.2% against 28.8%; dead tissue of model A after 4 days 2.69% against 2.89%, 6.9% of its value apart |
| Without movement and growth no cell is created or lost | living cells and dead material add up to 100% to 1e-9 (cluster) and 1e-7 (every array draw) |

Two of these need a word.

*The front.* Fisher's speed, 2 sqrt(D/tau), is 15.10 um/day for the well-oxygenated cells. A
front that starts from a block of cells does not move at that speed at once. For long times
its position lags by (3/2) sqrt(D tau) ln t (Bramson 1983, a standard result quoted from
memory and not re-read: grade C). That long-time law gives 13.90 and 14.56 um/day for the two
intervals; the measured speeds, refined to convergence by the independent program, are 13.63
and 14.53. The agreement to 2% is a loose check and no more: at these times the next term of
the series is not small and has the opposite sign. What the check establishes is that the
front stays below Fisher's speed, approaches it, and does not depend on the grid.

*The grid.* The dead tissue of model A is a small difference between large numbers, and it
falls by about 7% of its value when the grid cells are halved (the label itself moves by 2%).
The array figures for model A below are on the 4 um grid and carry that uncertainty.

## 5. Results

### 5.1 The paper's own case: a line between two vessels

Cells fill the half of the line next to one vessel. That vessel is blocked at time 0, or stays
open. The paper reports when the far vessel is reached (a cell density of 45% next to it) and
how wide the dead core is. It does not define the edge of the core; here it is the stretch
that is mostly dead after 16 days.

| Vessels apart | | Far vessel reached, vessel blocked | Far vessel reached, both open | Dead core |
|---|---|---|---|---|
| 300 um | the paper | 8 days | 13.5 days | about 30 um |
| | this code | 8.92 days | 11.92 days | 0 um |
| | this code, tissue uses twice the oxygen | 7.46 days | 11.67 days | 30 um |
| 400 um | the paper (it starts with a few cells already at the far vessel) | - | - | about 60 um |
| | this code | 9.88 days | 15.38 days | 22 um |
| | this code, tissue uses twice the oxygen | - | - | 128 um |

- **Timing agrees within 2 days.** A blocked vessel makes the cells reach the far vessel
  sooner, as in the paper: the cells next to it switch to the fast-moving state.
- **The dead cores are not reproduced.** With the step 3 oxygen values the cores are smaller
  than the paper's (0 and 22 um against 30 and 60). With twice the oxygen use the 300 um case
  matches and the 400 um case overshoots (128 um). No single factor gives both. The paper's
  oxygen supply differs from ours in three ways (section 2, points 1 to 3), and its 400 um
  case starts differently, so this was to be expected; it means the comparison tests the
  cell equations loosely and the oxygen side not at all.
- **Without the cut in oxygen use** the cores would be 62 um (300 um apart) and 164 um
  (400 um apart).
- Scaling the tissue's oxygen use by 1, 2, 4 and 8 on the 300 um line gives cores of 0, 30,
  102 and 154 um and arrival after 8.92, 7.46, 6.62 and 6.21 days.

### 5.2 One working vessel alone: how far from it do cells survive?

A vessel of radius 10 um in the middle of a disc of tissue 600 um in radius, every cell alive
at the start, followed for 10 days. The distance is where at least half of a ring of tissue
one grid cell wide is mostly dead.

| Oxygen use of low-oxygen cells | Tissue mostly dead beyond (um from the vessel centre) | The independent program (section 7) |
|---|---|---|
| 0.2 of the full rate (the paper's value) | 262 | 259 |
| 0.35 | 218 | 216 |
| 0.5 | 194 | 192 |
| 0.75 | 170 | 168 |
| full rate, no movement, no growth | 154 | 151 |
| *the step 3 label: oxygen below 0.7 mmHg at the start* | *146* | *145* |

- The distance is the same after 5 and after 10 days in every row, and the same in a disc of
  800 um. This is the plainest form of the result: the cut in oxygen use lets cells live
  about 1.7 times as far from a vessel.
- **It depends on how much tissue lies around the vessel.** In a disc of 350 um the full model
  gives 274 um instead of 262 (independent program: 273 and 259). With less tissue beyond,
  fewer cells draw oxygen while they die. Without the cut the distance is 154 um in both
  discs.
- The numbers are ring midpoints on a 4 um grid, on which the round vessel is a group of 21
  square cells with the area of a circle of radius 10.3 um. The independent program solves
  the same case in the radial coordinate on a grid of 0.5 um; its column above is for that
  radius, and for a vessel of exactly 10 um it gives 258, 215, 191, 167, 150 and 145 um.

### 5.3 A cluster of blocked vessels, followed for ten days

19 vessels 240 um apart, the central 7 blocked at time 0. At that moment 28.8% of the tissue
is below 0.7 mmHg (the step 3 label). Three versions of the model:

- **A**, the full model: low-oxygen cells use a fifth of the oxygen, move and grow.
- **B**, as A, but low-oxygen cells keep using oxygen at the full rate.
- **C**, as B, with no movement and no growth: cells short of oxygen simply die. This is the
  step 3 label with a clock added.

Dead tissue, % of all tissue:

| Day | A | B | C |
|---|---|---|---|
| 0.25 | 0.8 | 2.8 | 2.8 |
| 0.5 | 1.1 | 5.8 | 5.8 |
| 1 | 1.7 | 10.7 | 10.8 |
| 2 | 2.3 | 17.3 | 17.5 |
| 3 | 2.7 | 21.2 | 21.3 |
| 4 | 2.9 | 23.6 | 23.5 |
| 6 | 3.2 | 25.6 | 25.5 |
| 8 | 3.3 | 26.0 | 26.0 |
| 10 | 3.4 | 26.1 | 26.1 |

- After 10 days the tissue that is mostly dead is 2.7% (A), 26.1% (B) and 27.4% (C); the
  label was 28.8%.
- C reaches half of its final dead tissue after 1.29 days.
- B and C end a little below the label. As cells die they stop using oxygen, so oxygen
  reaches slightly farther and the outer edge of the labelled tissue survives.
- In A, within 6 hours the cells in the low-oxygen state are 45.2% of the cells the tissue
  started with, and the share of tissue below 0.7 mmHg has fallen from 28.8% to 3.2%. That
  is the race of the summary: the switch takes an hour and death takes two days.
- The dead material, counted without the limit of 1 per point, is 3.6% (A), 28.3% (B) and
  26.1% (C) after 10 days. In B it is still rising then: cells keep moving into the dead zone
  and dying there. A side run of the code review followed B to day 20: the dead material
  reached 31.2%, while the mostly-dead area and the dead tissue stayed at 26.1 to 26.2%.

### 5.4 The vessel arrays of the abstract

`scripts/cells_in_array.jl` takes the array of step 3 exactly as the abstract uses it: 350 um
of tissue factor on every vessel, coagulation starting below 63.0 s^-1, the same 16 draws of
the shear rates, and so the same vessels blocked (on average 50.7% of the inner 19, between
26.3% and 84.2%). Each blocked set is then run for 10 days with A, B and C. Percent of the
scored tissue, mean over the 16 draws, range in brackets:

| | 240 um apart | 140 um apart |
|---|---|---|
| Step 3 label (below 0.7 mmHg at the start) | 40.6 (15.2-75.9) | 3.9 (0.0-22.5) |
| Mostly dead after 10 days, A (a fifth of the oxygen) | 4.7 | 0.0 |
| Mostly dead after 10 days, B (full oxygen use) | 36.8 | 2.4 |
| Mostly dead after 10 days, C (full use, no movement, no growth) | 38.3 | 3.2 |
| Dead tissue after 10 days, A | 5.3 (0.1-24.6) | 0.0 (0.0-0.1) |
| Dead tissue after 10 days, B | 36.3 (11.9-71.5) | 2.7 (0.0-16.5) |
| Dead tissue after 10 days, C | 35.9 (12.0-70.8) | 2.9 (0.0-16.8) |
| Half of C's dead tissue (all draws together) is there after | 1.24 days | 1.05 days |
| Cells in the low-oxygen state at the end, A, % of the starting cells | 54.4 | 11.3 |

Dead tissue in A at 240 um by day: 2.6, 3.8, 4.7, 5.1 and 5.3% after 1, 2, 4, 7 and 10 days.

- The label on this grid (40.6% and 3.9%) is the abstract's 40% and 4%, which
  step 3 computed on a grid of 2 um (39.7% and 3.7%).
- **Without the cut the label is nearly reached, from below.** In model C the dead tissue
  stays below the label in every draw at both spacings (to within 0.01 percentage points: in
  two 140 um draws the label is exactly zero and a trace of cells, less than 0.00001% of the
  tissue, dies through the smooth switch). At 140 um the mean dead tissue of C (2.9%) is
  about a quarter below the label (3.9%); the mostly-dead area (3.2%) is closer.
- **With the fivefold cut (A)** at 240 um, more than a few percent of the tissue dies only
  when most vessels are blocked: 7.2 to 24.6% dead in the five draws with 63% or more of the
  inner vessels blocked, 0.1 to 5.5% in the other eleven.
- The dead material of B without the limit of 1 per point is 39.2% (240 um) and
  3.1% (140 um) after 10 days and, as in the cluster of section 5.3, presumably still
  rising.
- In B, too, the dead tissue stays below the label in every draw at 240 um.

### 5.5 One assumption changed at a time

The cluster of section 5.3 (label 28.8%). Dead tissue and mostly-dead tissue after 10 days,
% of all tissue:

| Change | Dead tissue | Mostly dead | Dead tissue after 2 days |
|---|---|---|---|
| none (the full model, A) | 3.40 | 2.67 | 2.32 |
| low-oxygen cells use 0.35 of the oxygen | 11.03 | 10.58 | 7.65 |
| low-oxygen cells use 0.5 of the oxygen | 16.07 | 15.84 | 10.91 |
| low-oxygen cells use 0.75 of the oxygen | 21.83 | 21.69 | 14.59 |
| low-oxygen cells use all of it (B) | 26.1 | 26.1 | 17.3 |
| the tissue uses twice the oxygen (the label is then 47.8%) | 16.03 | 15.57 | 10.90 |
| death in anoxia takes 24 h instead of 48 h | 3.71 | 2.61 | 2.98 |
| death in anoxia takes 96 h instead of 48 h | 3.07 | 2.59 | 1.56 |
| the switch takes 6 h instead of 1 h | 4.44 | 1.96 | 3.69 |
| no movement | 3.86 | 3.75 | 2.55 |
| no growth | 3.64 | 2.81 | 2.49 |
| sharp oxygen switches | 2.80 | 2.21 | 2.31 |
| anoxia kills cells in either state, switch 1 h | 3.57 | 2.53 | 2.56 |
| anoxia kills cells in either state, switch 6 h | 5.41 | 1.22 | 5.02 |
| anoxia kills cells in either state, switch 24 h | 11.35 | 9.25 | 11.27 |
| anoxia kills cells in either state, switch 48 h | 15.37 | 17.00 | 14.15 |

- **The size of the cut matters most.** From a fifth to the full rate the dead tissue goes
  from 3.4% to 26.1%.
- **So does the tissue's oxygen use.** It is the least certain number of step 3 (grade C).
- **So does the speed of the cut, once death does not wait for it.** In the paper's model a
  cell cannot die before it has switched, so a slower switch also delays death, and the row
  "the switch takes 6 h" changes little. The last four rows remove that link: anoxia kills
  cells in either state. If the cut then takes a day to arrive, 11.4% dies; with two days,
  15.4%, about half the label.
- **The rest matters little here:** the time to death, movement, growth and the sharpness of
  the switches each move the dead tissue by about one percentage point or less.
- Where death is spread thinly the two measures part. With a switch of 6 h and death in
  either state, 5.4% of the tissue is dead but only 1.2% of the area is mostly dead: many
  points have lost a minority of their cells.

## 6. Pictures

`scripts/step5.jl` writes, into `figures/`:

- `step5_cells.html`: plays the cluster run of section 5.3 (model A) back in a browser: living
  cells with the mostly-dead area in grey, the oxygen map beside it, and the curves of living,
  low-oxygen and dead cells underneath. One file, no internet needed.
- `step5_dead.svg`: dead tissue against time for A, B and C, with the step 3 label as a
  dashed line.
- `step5_cells_start.svg`, `step5_cells_day10.svg`: living cells at the start and after 10
  days (A). `step5_cells_day10_C.svg`: after 10 days without the cut (C).
- `step5_lowoxygen_day1.svg`: cells in the low-oxygen state after one day.

`scripts/cells_try.jl` writes `cells_try.html`, `cells_try_start.svg` and `cells_try_end.svg`
for an array of your choice.

## 7. Independent checks (15 November)

Three checks were made by separate sessions that had not written the code.

**An independent recomputation.** A second program was written from a description of the
model before its author opened this code. Its numerical methods differ: one dimension or the
radial coordinate instead of a square grid, an implicit step for movement, Newton's method
for oxygen. Its time step, its order of operations (cells first, then oxygen) and its smooth
switches are the same, and both programs take the oxygen field as settled at every step, so
this check does not test that assumption. It gave:

| Quantity | This code | The second program |
|---|---|---|
| No oxygen: dead after 3 days; half dead after | 0.77212; 34.3 h | 0.772122; 34.28 h |
| Front speed, days 6 to 14 and 14 to 30, 2 um grid | 13.66; 14.56 um/day | 13.661; 14.566 (13.63 and 14.53 when refined) |
| Line of 300 um: arrival, vessel blocked; both open | 8.92; 11.92 days | 8.92; 11.92 days |
| Line of 300 um: dead core; without the cut | 0; 62 um | 0; 62 um |
| Line of 300 um, twice the oxygen use: core; arrival; both open | 30 um; 7.46; 11.67 days | 30 um; 7.46; 11.67 days |
| Line of 300 um, oxygen use times 4 and 8: core and arrival | 102 um, 6.62 days; 154 um, 6.21 days | the same |
| Line of 400 um: arrival, blocked; both open; core; without the cut; twice the oxygen use | 9.88; 15.38 days; 22; 164; 128 um | the same |
| One vessel, disc of 600 um: section 5.2 | 262, 218, 194, 170, 154; label 146 um | 259, 216, 192, 168, 151; label 145 um |
| One vessel, disc of 350 um: the full model; without the cut | 274; 154 um | 273; 151 um |

- On finer grids and with half the time step the second program's line results move by up
  to 0.2% in the arrival times (on the 400 um line the hourly reading moves by one record,
  from 9.88 to 9.92 days, with half the time step) and by at most 1 um in the cores; its
  single-vessel distance moves by 0.05 um.
- The single-vessel distances of this code are up to 3 um larger. Up to 2 um of that is the
  ring midpoint on the 4 um grid.
- The second program also showed what the 4 um rings cannot: the edge of the dead zone
  around one vessel creeps inward, by about 1 um between day 10 and day 20 in a disc of
  350 um and by about 0.1 um in a disc of 450 um, and more slowly after that. No cell dies
  there any more; living cells next to the dead zone decline where the tissue is overfull.
- Its single-vessel runs for the discs of 600 and 800 um were made afterwards by the author
  of this step with the reviewer's unchanged program (only the disc radius and the end time
  were set); the reviewer's own runs were for discs of 350 and 450 um.
- It did not recompute the cluster, the arrays or section 5.5.

**A code review.** It compared the equations with the header and with the transcription of
the paper, tested conservation, the movement between cells, the oxygen solver against step 3,
the stopping rule, the time stepping, the geometry of the line, the measurements, and whether
results depend on the number of threads (they do not). It confirmed that the blocked vessels
in the array runs are those of step 3, draw by draw. It found one wrong number and several
things that could mislead; all were changed:

| Finding | What was done |
|---|---|
| The half-time of dying at 140 um, 2.2 days, was wrong: a mean over draws in which two draws with a trace of death counted as much as the others | now taken on the dead tissue of all draws together: 1.05 days |
| "Dead tissue" was the mean of `d`, which has no upper limit; model B's figure kept rising (28.3% at day 10, 31.2% at day 20) | dead tissue now counts at most 1 per point, the mostly-dead area is given beside it, and the unlimited figure is called dead material (section 2) |
| The single-vessel distance was given for a disc of 350 um as if it were a constant | section 5.2 now uses a disc of 600 um, shows that 800 um gives the same, and gives the 350 um value beside it. A second effect turned up while fixing this: where the vessel centre falls on the grid changed the vessel's outline between discs; it is now the same for every disc |
| The array script printed distances from that run as a guide; at 140 um the guide was off by more than a factor of two | removed |
| The convergence checks did not test the settings and quantities the results use | section 4: tolerance and time step on a line where cells die and on the cluster; a relative grid check |
| A time step longer than half a model time would create cells (not reached in any run) | such a step is refused |
| The last recorded row was not always the end state | it is now |
| Three checks and three tests were looser than their labels | replaced or tightened |
| "% of the tissue holds cells in the low-oxygen state" was a mean density | reworded |

The review re-ran parts of the array results on a different number of threads and got the
same digits. It did not re-run the rows of section 5.5 other than the first, and did not look
at the pictures.

**An audit of these notes.** A third session checked every number and claim in these notes
and in the run instructions against the result files, the logs, the two checks above and the
reading report on the paper. All table values, quoted output lines and counts matched. It
found wording that was stronger than the numbers, and these places were rewritten: the range
in the summary (almost none of the label dies at 140 um with the cut, and the whole label is
never reached); "the label is nearly the end state" (the figures first quoted were for cells
that also neither move nor grow); "the same numbers" for one vessel (they are within 3 um);
"upper bound" (a result of these runs, not a law); which of the two measures of death each
figure in the summary is; two inexact figures in this section; and three statements about
the paper that went slightly beyond the reading report. It also found one output line that
printed a rounding error in full, which could differ between machines and disturb the
comparison of outputs; the script now prints it as "below 1e-12". The audit did not re-run
the long scripts.

## 8. Limitations

1. **Death needs anoxia, and its timing is a guess.** Cells die only below 0.7 mmHg, with a
   mean time of 48 h that the paper marks "Estimated". No measurement of how fast glioma cells
   die without oxygen but with glucose was found. Two abstracts were read; neither gives a
   time to death. In one, growth of tumour cells was unchanged at 0.5% oxygen (about 4 mmHg)
   and cells died below 0.01% (Papandreou et al., Cancer Res 2005, cells not stated to be
   glioma). In the other, glioma cells kept under hypoxia with too little glucose could not
   recover their energy stores after more than 8 h and died later (Steinbach et al., Cell
   Death Differ 2003): a point of no return under glucose shortage, much shorter than 48 h,
   and not a time to death with glucose present. The model has no glucose and no acidity,
   and both may kill where oxygen alone does not.
2. **The cut in oxygen use is one number from one paper, read second-hand.** The fifth comes
   from Table 1 of the cell model, which cites Griguer et al. 2008; that paper was not read.
   The model applies the cut as soon as a cell has switched, within about an hour. Sections
   5.2 and 5.5 show how much hangs on both.
3. **The oxygen side is step 3's**, with its limits: the tissue's oxygen use is assumed
   (grade C), the vessel wall is held at 60 mmHg, vessels are parallel and independent, the
   array is regular.
4. **Every point starts full of living tumour cells.** A tumour also holds other cells, gaps
   and old necrosis.
5. **Nothing is cleared and nothing regrows.** Dead material stays for ever and keeps taking
   up room. Blocked vessels stay blocked, open vessels stay open, and no new vessels form.
6. **Crowding is limited only by the growth term.** Cells can pile up above the largest
   density where fast-moving cells arrive; the growth term then removes cells, and they
   vanish instead of becoming dead material. Dead material is not limited at all: on the line
   without the cut in oxygen use it reached 2.07 times the largest density (the independent
   program found the same). In a side run of the audit without growth, the living cells in
   the cluster of section 5.3 reached 1.6 times the largest density after 10 days.
7. **The smooth switches let a trace of cells die slightly above 0.7 mmHg** (at 0.8 mmHg at
   12% of the full rate, at 0.9 mmHg at 2%). With sharp switches the cluster gives 2.80%
   dead tissue instead of 3.40%.
8. **Low-oxygen cells that get oxygen back keep the low oxygen use for days** (the switch back
   takes 96 h, an estimate). In model A at 240 um the cells in the low-oxygen state at the end
   are 54.4% of the starting cells, while no tissue is below 0.7 mmHg any more.
9. **The paper's own results are only partly reproduced** (section 5.1): the timing within
   2 days, the dead cores not.
10. **The array runs inherit everything upstream.** Which vessels are blocked comes from the
    rule of step 2 and the draws of step 3, with their limits (step 3 notes, limitations 1, 2,
    6 and 9): the start of clotting is counted as a blocked vessel.
11. **Numerics.** On the 4 um grid the dead tissue of model A is about 7% of its value higher
    than on a 2 um grid (section 4). With vessels 240 um apart the tissue is at the edge of
    the hypoxia level before any vessel is blocked: with every vessel open the lowest oxygen
    in the scored tissue is 7.3 mmHg on a 2 um grid and 6.2 mmHg on the 4 um grid used here,
    where 10.0% of the scored tissue is below 7 mmHg from the start (`scripts/step6.jl`,
    part 1). On this grid some cells in the far corners of working vessels' territories
    therefore switch to the low-oxygen state without any blocked vessel. Distances around one vessel are good to about 3 um. The oxygen field
    is taken as settled at every step.
12. **Not compared with any experiment.**

## 9. Measurements that could decide

1. **How much less oxygen glioma cells use when they are short of it, and after how many
   hours.** This is the quantity behind `use_h` and the switch time. Read Griguer et al. 2008
   first: what was measured, at what oxygen level, after how long.
2. **How far from a perfused vessel necrosis begins in glioblastoma sections.** For one
   vessel in a large piece of tissue the model gives about 154 um without the cut and 262 um
   with it at the step 3 oxygen use, and less if the tissue uses more oxygen (a side run with
   twice the oxygen use, in a disc of 350 um, gave 118 and 198 um). One distance cannot fix
   two unknowns, so it must be read together with the distance at which hypoxia begins, or
   with a measured oxygen use. The step 3 notes (section 6) list what was found so far:
   hypoxia beyond about 100 um from perfused vessels in a glioma xenograft (Rijken et al.
   2000, abstract), and necrosis beyond roughly 180 um in lung tumours (Thomlinson and Gray
   1955, from a search summary, grade B). A short search on 29 December 2026 found no such
   measurement for human glioblastoma (`refs/tissue_side_by_side.md`, sections 3 and 7).
3. **How fast cells die without oxygen when glucose is there.** The 48 h. The cell-death
   papers found so far restrict glucose as well and give their numbers only in figures.

## 10. What may and may not be said

May be said:

- The "necrosis" of the abstract counts every point without oxygen as dead. In a published
  cell model added to the same oxygen map, most of that tissue dies if cells short of oxygen
  keep using it at the full rate (about nine tenths of it at 240 um, two thirds to four
  fifths at 140 um), and it dies over days (half within a day to a day and a half).
- In that model, if cells short of oxygen cut their use to a fifth within an hour, as its
  authors assume, most of the labelled tissue survives (4.7% mostly dead against a
  label of 40.6% at 240 um; none at 140 um).
- The outcome depends on how much and how fast cells cut their oxygen use, and on the
  tissue's oxygen use. None of these was measured here.

May not be said:

- That 5% (or any other share) of tumour tissue dies after vessels block. The step gives a
  range, not a prediction.
- That the abstract's necrosis is an upper bound, without saying under which conditions
  (section 1, "What it means for the abstract").
- That the model was validated against Martinez-Gonzalez et al. Its timing was matched
  within 2 days; its dead cores were not reproduced.
- That the model reproduces pseudopalisades. That was not examined.
- That anything here was compared with tissue or with an experiment.

## 11. Where the project stands on the way from tissue factor to a tumour

| Link | State |
|---|---|
| Tissue factor starts clotting under flow (steps 1 and 2) | built; one fitted parameter; compared with one experiment and one published model |
| Clotting blocks the vessel (step 4) | first version, plasma only; not compared with an experiment; the array still counts the start of clotting as a blockage |
| A blocked vessel leaves tissue without oxygen (step 3) | built and checked against Krogh's cylinder |
| Tissue without oxygen dies (this step) | first version; a published cell model on the step 3 map; the answer is a range |
| Low oxygen raises tissue factor (step 6) | first version (`refs/step6_notes.md`): the gain and the reach of the feedback are unknown and are scanned |
| A vessel network in which the flow finds other ways (step 7) | first version (`refs/step7_notes.md`): an idealised honeycomb; the count of vessels one by one does not survive it |

## 12. Reproduce

    julia --project=. test/runtests.jl                         (519 tests)
    julia --project=. -t auto scripts/step5.jl                 (20 checks; writes results/step5.txt and the pictures)
    julia --project=. -t auto scripts/cells_in_array.jl        (the 240 um array; results/step5_array.txt)
    julia --project=. -t auto scripts/cells_in_array.jl 140    (the 140 um array)
    julia --project=. scripts/cells_try.jl 240 7 10            (one array of your choice, with its playback page)

`-t auto` lets Julia use every processor core. The outputs of these runs, as they came out
where the code was written, are in `expected/`.
