# HemoOS research step 3: oxygen in tissue, and a first chain from tissue factor to necrosis

Written 12 November 2026; sections 5.5 (the rule applied to an array of vessels), 5.6
(cross-checks against published work) and 5.7 (how far thrombin reaches across the vessel) added on 15 November 2026. Code: `src/oxygen.jl`, `src/svgfield.jl`. Scripts: `scripts/step3.jl`,
`scripts/necrosis_chain.jl`, `scripts/rule_in_array.jl`, `scripts/array_figure.jl`,
`scripts/cross_check.jl`, `scripts/lumen_reach.jl`, `scripts/time_rule.jl`. Section 5.5 had an independent check on
15 November; the rest of this step has not yet had an independent review. **Section 5.7 was
corrected later on 15 November:** the code review of step 4 found that its results above about
30 s^-1 depend on the grid (see the box at the top of that section, and limitation 10). The
corrected passages were then audited against the result files.

## 1. Summary

- **What was built.** Oxygen diffusing from vessels into a two-dimensional slice of tissue,
  with consumption by the cells, at steady state. Tissue is labelled hypoxic or necrotic by its
  oxygen level. A rule then connects it to step 2: a vessel that exposes tissue factor (TF) is
  tested with the step 2 surface model at its own wall shear rate, and if coagulation starts the
  vessel is treated as blocked.
- **What is verified.** The oxygen solver matches Krogh's formula within 0.8% of the vessel
  pressure on the working grid (2 um), an independent one-dimensional solver within 1.1% for the
  consumption law the model uses, and a published calculation (Grimes et al. 2014) as closely as
  that paper allows. Oxygen leaving the vessels equals oxygen consumed to 4e-10.
- **What it shows.** (a) With literature parameters and nothing fitted, oxygen falls below the
  hypoxia threshold about 80 um from a vessel and below the necrosis threshold about 145 um from
  it, the range reported for tumours. (b) In a regular array, one closed vessel causes no
  necrosis while vessels are up to 220 um apart, because its neighbours supply its territory;
  a necrotic core appears from about 240 um (146 um wide) and grows with the spacing. (c) In a
  vessel 20 um across, the step 2 model starts coagulation below a wall shear rate of about
  0.18 s^-1 per um of wall exposing TF; at the mean shear rate measured in human melanoma vessels,
  77 s^-1, that is about 430 um of exposed wall. Tuned to the experiments without flow instead,
  the model would need 10 to 17 times more (about 4.5 to 7 mm), but that tuning contradicts the
  flow experiment, so it is not a rival estimate for flowing plasma: it shows that the model is
  not valid without flow (section 5.3). (d) Applied to every vessel of
  an array whose shear rates scatter around that mean, the rule clots half of the vessels once
  about 350 um of wall expose TF. How much necrosis follows depends on how far apart the vessels
  are: 3.7% of the tissue at 140 um, 15.1% at 180 um, 32.5% at 220 um and 39.7% at 240 um, because open
  neighbours supply a clotted vessel's tissue (section 5.5). (e) The rule's thresholds at 100 and
  300 um agree with an independent published model within about 20% (section 5.6). (f) Once
  coagulation has started in a 20 um channel at a shear rate up to about 30 s^-1, thrombin is
  above the initiation level across the whole channel; in the 200 um channel of the experiment
  it stays in a layer at the wall. Above about 30 s^-1 the answer depends on the grid and is not
  settled (section 5.7, corrected). That is a necessary condition for a blocked vessel, not a
  proof of one. Step 4 (`refs/step4_notes.md`) is a first model of the fibrin itself.
- **What it does not show.** Nothing here grows a clot, narrows a vessel, kills a cell or moves
  one. "Coagulation starts" is equated with "vessel blocked", and "low oxygen" with "necrotic".
  Both are assumptions, stated wherever a result depends on them; section 5.7 shows a necessary
  condition for the first in small vessels at shear rates up to about 30 s^-1 and does not prove it. The tumour does not yet raise
  its tissue factor when oxygen falls, so the loop of the research plan is not closed.

## 2. The model

Oxygen partial pressure P (mmHg) in the tissue slice:

    K (P_xx + P_yy) = M(P),     K = D * alpha,     M(P) = M0 P / (P + Pm)

with P = P_blood inside every open vessel and no flux across the edge of the tissue. K is the
Krogh diffusion coefficient (diffusivity times solubility). With Pm = 0 the consumption is
constant where P > 0 and P is held at zero where the supply runs out; that form has Krogh's
closed-form solution and is used for checking.

- **Slice across the vessels.** Each vessel is a disc; an open vessel holds P_blood at its wall.
  Oxygen does not fall along the vessel, and the vessel wall offers no resistance.
- **Steady state only.** Oxygen settles in seconds (distance^2 / D is about 5 s for 100 um);
  clotting takes minutes and cell death hours to days.
- **Labels.** Tissue is hypoxic below P_hypoxia and necrotic below P_necrosis. The model has no
  cells: the labels say what the oxygen level would lead to, with no timing.
- **A closed vessel** supplies nothing; its lumen is inert.
- **The chain** (`coagulation_starts`, `apply_clot_rule`): for a vessel with exposed TF length
  L and wall shear rate g, the step 2 model (`switches_on`) is run in a plane channel as tall as
  the vessel is wide. If the wall thrombin reaches 2 nM the vessel is closed.

Numerics: finite volumes on square cells; a vessel is the set of cells whose centres it covers,
and its wall lies on the faces of those cells (half a cell from the neighbouring tissue
centres). Red-black successive over-relaxation; each cell update solves that cell's nonlinear
equation exactly, so P cannot go negative.

## 3. Parameters

Grades: **A** = read in the source or its abstract on 12 November 2026 (verbatim quotes are in
the report "HemoOS source check 2"); **B** = derived here from grade-A values, or from a search
summary; **C** = assumed.

| Quantity | Value | Source | Grade |
|---|---|---|---|
| Oxygen diffusivity D | 1.75e-9 m^2/s | Measured in tumour tissue (rat DS-carcinosarcoma) at 37 C: "D = 1.75 x 10^-5 cm2/s" (Pfluegers Arch 1977, PMID 563582, abstract). Models often use 1e-9 (Martinez-Gonzalez 2012; Cai 2016) or 2e-9 (Grimes 2014). | A |
| Solubility alpha | 1.06e-3 mol/(m^3 mmHg) | K / D from the same abstract ("K = 1.9 x 10^-5 ml O2/cm-min-atm"), converted here. Cai 2016 use 1.27e-3. | B |
| Consumption M0 | 7.4e-3 mol/(m^3 s) = 7.0 mmHg/s | U251 glioma cells consume 1e-17 mol per cell per second (Martinez-Gonzalez 2012, Table 1, citing Griguer 2008); this value corresponds to 7.4e8 cells/cm^3, a density assumed here. Grimes 2014 simulate 7.5 to 45 mmHg/s for tumours. Treated as an axis: section 6. | C |
| Half-maximal pressure Pm | 2.5 mmHg | Martinez-Gonzalez 2012, Table 1 ("Michaelis Menten oxygen threshold 2.5 mmHg"). Grimes 2014: about 1 mmHg. | A |
| Vessel wall pressure P_blood | 60 mmHg | Martinez-Gonzalez 2012, Table 1 ("Vessel oxygen concentration 60 mmHg"; they note arterial about 95 and venous 30 to 40). | A |
| Hypoxia threshold | 7 mmHg | Martinez-Gonzalez 2012, Table 1 ("Oxygen concentration switch to hypoxia 7 mmHg"). | A |
| Necrosis threshold | 0.7 mmHg | Martinez-Gonzalez 2012, Table 1 ("Oxygen level for anoxia 0.7 mmHg"). They let cells die in anoxia with a mean time of 48 h; this model has no timing. | A |
| Vessel radius | 10 um | Assumed. Human tumour vessels measured 31 +/- 3 um across by intravital microscopy and 14 +/- 1 um by histology (Fisher 2016, melanoma); Cai 2016 use 8 to 16 um across. | C |
| Wall shear rate in tumour vessels | 77 s^-1 | "wall shear rate (77 +/- 5.6 s-1) in human tumours" against 188 +/- 50 in mouse tumours; about half of the vessels showed no flow (Fisher 2016, melanoma, not glioma). | A |
| Vessel spacing | an axis, 140 to 300 um | "standard distances between blood vessels are in the range of 100 to 400 um" (Martinez-Gonzalez 2012), who explore 50 to 700 um. | A |

The values taken from Martinez-Gonzalez et al. are that model's choices, read from its Table 1;
the sources it cites for them were not read.

## 4. Verification (`scripts/step3.jl`, part 1; 37 tests in `test/runtests.jl`)

| Check | Result |
|---|---|
| Krogh's cylinder (constant consumption), two-dimensional solver against the formula, cylinder of radius 91.8 um | largest difference 4.22% / 0.81% / 0.61% of the vessel pressure on grids of 4 / 2 / 1 um |
| One-dimensional (radial) solver against the formula | 5.9e-5% |
| Michaelis-Menten consumption: two-dimensional against one-dimensional solver | 1.07% |
| Oxygen leaving the vessel against oxygen consumed | relative gap 4.1e-10 |
| Edge of the supplied region (constant consumption): grid against the formula | 122.1 um against 122.4 um |
| Published calculation (Grimes et al. 2014: vessel radius 5 um, D = 2e-9 m^2/s, 15.16 mmHg/s) | constant-consumption supply radius 70.2 um at 40 mmHg and 102.3 um at 100 mmHg; they report 81.4 and 113.1 um for hyperbolic consumption and say constant consumption gives about 10 um less (here 11.2 and 10.8 um less) |
| Slab between two walls (constant consumption) | parabola reproduced within 0.2% of the wall pressure |
| Bounds and monotonicity | 0 <= P <= P_blood; closing a vessel never raises P anywhere; two equal vessels give a mirror-symmetric field |

The remaining 0.6 to 0.8% against Krogh's formula comes from drawing circles on square cells
(the vessel and, in this test only, the round edge of the tissue).

## 5. Results

### 5.1 One vessel

Around a single vessel in a wide disc of tissue (Michaelis-Menten consumption), oxygen falls
below 7 mmHg at 80.3 um from the vessel centre and below 0.7 mmHg at 144.6 um. With constant
consumption the supply ends at 122.4 um.

### 5.2 A regular array, and one vessel closed by hand

Nineteen vessels on a triangular lattice; the tissue is the union of their hexagons, so that
with all vessels open each supplies its own hexagon, as in an endless array.

| Spacing (um) | All open: hypoxic % | necrotic % | lowest P (mmHg) | Centre closed: hypoxic % | necrotic % | necrotic core (um^2) | core width (um) |
|---|---|---|---|---|---|---|---|
| 140 | 0 | 0 | 44.5 | 0 | 0 | 0 | 0 |
| 180 | 0 | 0 | 30.6 | 0 | 0 | 0 | 0 |
| 220 | 0 | 0 | 14.3 | 6.2 | 0 | 0 | 0 |
| 240 | 0 | 0 | 7.3 | 9.0 | 1.78 | 16768 | 146.1 |
| 260 | 55.3 | 0 | 3.4 | 55.3 | 3.38 | 37360 | 218.1 |
| 300 | 73.2 | 0 | 0.9 | 68.7 | 5.96 | 87952 | 334.6 |

"Core width" is the diameter of a circle with the area of the necrosis added by closing the
vessel. Percentages are of the whole tissue of 19 hexagons.

- Up to 220 um, the six neighbours keep the closed vessel's territory above the necrosis
  threshold. One closed vessel is not enough.
- A core appears between 220 and 240 um, where the open array is itself close to hypoxia
  (lowest P 14.3 and 7.3 mmHg). In this model a single occlusion causes necrosis only in tissue
  that is already near its oxygen limit.
- At 300 um the hypoxic share falls after the closure (73.2 to 68.7%) because tissue that was
  hypoxic is now counted as necrotic.
- In the map for 240 um (`figures/step3_map_closed.svg`) the 7 mmHg line has six lobes that
  reach out between the neighbours. Two of them join the central region and four are separate
  loops. That difference is the grid, not the tissue: at the six gaps between neighbours the
  oxygen is 6.76 to 6.87 mmHg on the 2 um grid and 6.80 to 6.83 mmHg on a 1 um grid, all within
  0.3 mmHg of the line, so where exactly the line closes there carries no meaning. The centre
  of the closed vessel's territory is at 0.19 mmHg on both grids.

### 5.3 The chain (`scripts/necrosis_chain.jl`)

Array 240 um apart; only the central vessel exposes TF. Step 2's decision in a channel 20 um
tall (the vessel's width):

| TF length (um) | 10 s^-1 | 30 s^-1 | 77 s^-1 | 150 s^-1 | threshold (s^-1) |
|---|---|---|---|---|---|
| 100 | starts | no | no | no | 19.4 |
| 200 | starts | starts | no | no | 37.1 |
| 400 | starts | starts | no | no | 71.9 |
| 800 | starts | starts | starts | no | 139.3 |

Wherever coagulation starts, the vessel is taken as blocked and the necrotic core of the
240 um row above follows: 16768 um^2, 146 um wide, with 9% of the tissue hypoxic around it.
At 77 s^-1, coagulation starts once about 430 um of wall expose TF.

**How much that length rests on step 2's one fitted number.** The source strength `J_tf` was
fitted so that a 200 um patch switches at 28 s^-1, between the two shear rates of Shen et al.
(2008), an experiment with flow. Without flow that value makes the model's threshold patch a
strip 7 to 8 um wide. Kastrup et al. measured round patches: about 100 um across in 2006 (50 um
never clotted, 200 um always) and between 90 and 165 um in 2007 (step 2 notes, section 8).

A strip and a disc are not the same thing. For the same wall concentration at its centre a
disc must be wider than a strip, by a factor that falls as the patch grows:
`scripts/strip_vs_disc.jl` gives 18.6 um for a 7 um strip, and the same formulas (a scratch run
on 15 November) give 89.8 um for a 50 um strip and 158.7 um for a 100.9 um strip. So the
model's no-flow threshold corresponds to a disc about 20 um across: five to eight times smaller
than measured, and ten times if strip and disc are compared at face value.

Tuned so that the no-flow threshold strip is 50 um (a disc of about 90 um, the lower end of
the 2007 range), `J_tf` is 5.352e-8 nM m/s, 10.2 times lower. Tuned to a 100.9 um strip (a disc
of about 159 um, the upper end), it is 2.996e-8, 18.1 times lower. The thresholds in the 20 um
channel become:

| TF length (um) | 200 | 400 | 800 | 1600 | 3200 |
|---|---|---|---|---|---|
| Fitted to flow (default), s^-1 | 37.1 | 71.9 | 139.3 | 277.1 | |
| Tuned to no flow, 50 um strip, s^-1 | 3.9 | 7.2 | 14.1 | 27.7 | 55.3 |
| Tuned to no flow, 100.9 um strip, s^-1 | | | 8.8 | 17.3 | |

At 800 um they are 9.9 and 15.8 times lower, so 77 s^-1 would need about 4.5 mm or about
7.2 mm of exposed wall instead of 430 um (extrapolated; one run near the 3200 um threshold had
not settled after 800 s). Thresholds are found by bisection to 2%.
In the 200 um channel of step 2 the first tuning moves the 200 um patch from 28 to 0.72 s^-1.
Shen et al. saw that patch start coagulation at 5 s^-1, so the model tuned to the no-flow
experiments contradicts the flow experiment. One source strength cannot match both. The two
tunings are therefore not rival estimates for flowing plasma; what the mismatch shows is that
the model is not valid without flow (section 5.6 gives a published reason why a steady-state
model would not be). Earlier versions of these notes said that the TF length was "known only
to within a factor of ten" and asked for both numbers to be quoted together; that put the two
on an equal footing, which the flow experiment does not allow. What holds under any of these
values: coagulation starts first where flow is slow and the exposed length is long.
`scripts/necrosis_chain.jl` prints the 800 and 1600 um rows for both tunings, the ratios of the
TF lengths (10.5 and 16.8), and the 0.72 s^-1. The two tuned
values themselves can be checked with

    julia --project=. -e "using HemoOS; println(HemoOS.static_switch_length(SurfaceClotting(J_tf = 5.352e-8)))"

which prints a threshold strip of 50.0 um (100.9 um for 2.996e-8); each takes a few minutes and
warns that runs next to the threshold had not settled after 800 s.

### 5.4 Step 2 in narrow channels

Step 2 found the threshold shear rate nearly independent of channel height from 100 to 400 um
(about 4%). In channels as narrow as tumour microvessels it rises:

| Channel height (um) | 100 um patch | 200 um patch | 400 um patch |
|---|---|---|---|
| 20 | 19.4 | 37.1 | 71.9 |
| 30 | 17.2 | 32.9 | 63.7 |
| 50 | 15.7 | 30.3 | 58.7 |
| 200 (step 2) | 14.5 | 28.0 | 54.5 |

Threshold shear rates in s^-1 (bisection to 2%; grid rows of 1 um at 20 and 30 um, 2 um
otherwise). At 20 um the threshold is about a third higher than in a tall channel: the
opposite wall is within the thrombin layer, so less is carried away. It stays nearly
proportional to patch length (0.17 to 0.19 s^-1 per um).

### 5.5 The rule applied to every vessel of an array (`scripts/rule_in_array.jl`)

Vessels on the same lattice: a centre and three rings (37 vessels), or four rings (61 vessels)
when they are under 160 um apart (140 um here). The tissue of the inner 19 is scored; the outer
ring, or the outer two of four, is a buffer against the edge. Every vessel carries flow and exposes
the same length of TF, L, which is the quantity varied (100 to 600 um). Each vessel has its own
wall shear rate, and the rule decides it: coagulation starts where the shear rate is below the
threshold for L in a 20 um channel (bisected to 0.2% here: 19.4, 37.0, 71.7, 140.1 s^-1 at
100, 200, 400, 800 um; section 5.3 bisects to 2%; straight lines between the computed lengths).
A vessel in which it starts is closed (limitation 1).

**Shear rates.** Drawn from a log-normal distribution with mean 77 s^-1 (Fisher et al. 2016,
human melanoma) and coefficient of variation 0.7: sixteen draws from one generator written
out in the script, so that every machine draws the same numbers and the draws are independent
of one another. The 592 values drawn for the 37-vessel arrays have mean 76.2 s^-1,
coefficient of variation 0.67 and range 6.5 to 368.4 s^-1. Half of such a
population lies below 63.1 s^-1, which is the threshold for a TF length of 350 um.
The spread is an assumption (grade C). Fisher's Table 1 gives, for each of seven patients, a
mean with its standard error: 17 to 38% of the mean for velocity and 10 to 24% for diameter.
If each is over about eight vessels (the paper reports 8 +/- 1 vessels per field), the spread
between vessels is about 0.5 to 1.0. A cranial-window study of U87 glioma reports a vessel
diameter of 19.8 +/- 8.9 um and a red-cell velocity of 248 +/- 91 um/s (Int J Oncol 2014,
doi 10.3892/ijo.2014.2620; seen in a search excerpt only, and whether the +/- is a standard
deviation was not shown): if it is, the spread of the shear rate is about 0.6.

**Vessels 180 um apart** (means of the 16 draws, range in brackets):

| TF length (um) | Threshold (s^-1) | Share of the distribution below it (%) | Vessels clotted, % of the inner 19 | Tissue necrotic (%) | Tissue hypoxic (%) | Draws with any necrosis |
|---|---|---|---|---|---|---|
| 100 | 19.4 | 3.1 | 3.3 (0.0-10.5) | 0.0 (0.0-0.0) | 0.0 | 0 of 16 |
| 200 | 37.0 | 19.9 | 18.4 (0.0-36.8) | 0.2 (0.0-1.8) | 5.3 | 4 of 16 |
| 250 | 45.6 | 30.4 | 28.6 (10.5-57.9) | 1.2 (0.0-6.0) | 15.8 | 9 of 16 |
| 300 | 54.3 | 40.7 | 40.5 (15.8-73.7) | 6.2 (0.0-30.5) | 24.7 | 14 of 16 |
| 350 | 63.0 | 49.9 | 50.7 (26.3-84.2) | 15.1 (0.2-48.2) | 29.4 | 16 of 16 |
| 400 | 71.7 | 58.0 | 57.9 (31.6-84.2) | 21.4 (0.7-63.0) | 32.6 | 16 of 16 |
| 500 | 88.8 | 70.6 | 68.8 (36.8-94.7) | 36.9 (4.3-74.9) | 30.9 | 16 of 16 |
| 600 | 105.9 | 79.4 | 79.3 (57.9-100.0) | 53.3 (16.2-92.9) | 27.1 | 16 of 16 |

The third column is the exact share of the distribution below the threshold; the fourth is
what the 304 scored vessels gave. The two agree within sampling error at every length (a check
in the script).

**Necrosis against the share of vessels clotted, by spacing** (tissue necrotic, %; the same
draws, so the same vessels clot in every column):

| TF length (um) | Vessels clotted (%) | 140 um apart | 180 um apart | 220 um apart | 240 um apart |
|---|---|---|---|---|---|
| 100 | 3.3 | 0.0 | 0.0 | 0.0 | 1.1 |
| 200 | 18.4 | 0.0 | 0.2 | 4.0 | 9.3 |
| 250 | 28.6 | 0.0 | 1.2 | 11.3 | 17.9 |
| 300 | 40.5 | 0.5 | 6.2 | 21.4 | 28.8 |
| 350 | 50.7 | 3.7 | 15.1 | 32.5 | 39.7 |
| 400 | 57.9 | 7.3 | 21.4 | 40.5 | 47.4 |
| 500 | 68.8 | 17.1 | 36.9 | 54.2 | 60.1 |
| 600 | 79.3 | 32.7 | 53.3 | 68.0 | 72.7 |

Read along a row, this table does not depend on the TF length scale, nor on the spread of the
shear rates: the clotted vessels are a random subset, and only their share matters. With
350 um of exposed TF, at which half of the vessels are expected to clot, necrosis is
3.7% of the tissue at 140 um, 15.1% at 180 um, 32.5% at 220 um and 39.7% at 240 um.
Taking only the sets of clotted vessels with 9 or 10 of the 19 scored vessels clotted:

| Spacing (um) | Sets with 9 or 10 of 19 clotted | Tissue necrotic, % (mean, range) |
|---|---|---|
| 140 | 17 | 1.2 (0.0-9.8) |
| 180 | 16 | 10.8 (0.3-25.5) |
| 220 | 16 | 31.4 (21.1-39.9) |
| 240 | 16 | 39.1 (31.3-45.1) |

**Why: neighbours.** In every run, necrosis appeared only in the territory of a clotted vessel
(the tissue nearer to it than to any other vessel) and never in that of an open one. How much
of that territory is lost depends on how many of the vessel's six neighbours are clotted too
(% of the territory necrotic: mean, range):

| Clotted neighbours (of 6) | Cases | 140 um apart | 180 um apart | 220 um apart | 240 um apart |
|---|---|---|---|---|---|
| 0 | 47 | 0.0 (0.0-0.0) | 0.0 (0.0-0.0) | 1.2 (0.0-6.2) | 36.0 (34.0-38.7) |
| 1 | 78 | 0.0 (0.0-0.0) | 0.0 (0.0-0.0) | 24.0 (20.6-29.5) | 51.9 (50.3-54.5) |
| 2 | 159 | 0.0 (0.0-0.0) | 1.2 (0.0-8.6) | 44.5 (39.0-50.0) | 65.8 (61.4-69.7) |
| 3 | 205 | 0.0 (0.0-0.0) | 13.8 (0.0-28.8) | 62.3 (55.4-69.2) | 77.5 (72.4-83.3) |
| 4 | 220 | 1.7 (0.0-14.4) | 44.8 (31.0-52.2) | 77.0 (72.2-80.7) | 86.7 (83.3-89.3) |
| 5 | 220 | 34.4 (0.0-51.8) | 75.0 (70.6-77.4) | 89.8 (88.8-90.4) | 94.4 (93.9-94.7) |
| 6 | 102 | 96.7 (26.6-100.0) | 100.0 (100.0-100.0) | 100.0 (100.0-100.0) | 100.0 (100.0-100.0) |

**What rests on what.**
- *The share clotted at a given TF length* rests on the rule's coefficient and on the shear
  rates. The coefficient was fitted to plasma without platelets flowing over one kind of TF
  surface (section 5.6); its mean shear rate is from melanoma, and the spread is assumed.
  With other spreads the exact share below the threshold would be (%):

| TF length (um) | Threshold (s^-1) | spread 0.5 | spread 0.7 | spread 1.0 |
|---|---|---|---|---|
| 100 | 19.4 | 0.4 | 3.1 | 10.7 |
| 200 | 37.0 | 9.4 | 19.9 | 32.1 |
| 300 | 54.3 | 30.8 | 40.7 | 49.9 |
| 350 | 63.0 | 42.6 | 49.9 | 57.0 |
| 400 | 71.7 | 53.4 | 58.0 | 63.0 |
| 600 | 105.9 | 81.9 | 79.4 | 78.8 |

  Near 350 um about half of the vessels clot whatever the spread; at short TF lengths the
  share is set by the slow tail of the distribution and changes several-fold.
- *The necrosis at a given share clotted* rests on the oxygen model, on the spacing, and on the
  clotted vessels being scattered at random. In a real network slow vessels are likely to be
  neighbours (they share feeding vessels), which would put clots in clusters and raise the
  necrosis at a given share. That is not modelled, and neither is the change in the other
  vessels' flow when one blocks.
- *The edge.* The edge of the tissue is a mirror, so a clotted vessel in the outermost ring
  acts as if its outer neighbours were clotted too. An independent check (15 November) rebuilt
  the array with one more ring: at 240 um the scored necrosis moved by under 0.3 points and at
  180 um by about 0.3 points (one draw), but at 140 um, where necrosis needs large clusters, a
  single buffer ring let the mirror inflate it (1.05% against 0.65% with a randomly clotted
  extra ring, for the earlier 12 draws at 400 um). The script therefore uses two buffer rings
  at 140 um.

**Checks in the script** (7 at 140 and 180 um, 6 at 220 and 240 um): the threshold
is found at every TF length and rises with it; no vessel blocked gives no necrosis; every
oxygen solve converged; closing more vessels never reduces necrosis; necrosis appears only in
the territory of a blocked vessel; the clotted share of the scored vessels agrees with the
exact share of the distribution within three standard errors at every TF length; and, where
vessels are at most 200 um apart, a blocked vessel with six open neighbours causes no necrosis.

**An independent check of this section** (15 November; four reviewers, each serious finding
challenged by a second one) found no coding error and reproduced the clotted shares and the
necrotic shares of single draws to every printed digit with its own bookkeeping. It also found
that the first version drew its shear rates from generators started at consecutive seeds, which
are correlated between draws, that 12 such draws put the share clotted at 400 um at 52% where the
distribution gives 58%, and that one buffer ring was not enough at 140 um. The script was
changed on all three points and every number in this section is from the changed script.

**Cost** (`scripts/time_rule.jl`, on the machine where this was written): one decision
simulated with the step 2 model took 7 to 14 s in the 200 um channel of Shen's experiment and
0.5 to 1.4 s in a 20 um vessel; the rule decided a million vessels in about 2 ms. The
seconds change from run to run and from machine to machine.

Figures: `figures/step3_array_curve.svg` (shares against TF length), `step3_array_share.svg`
(necrosis against the share clotted, one point per set of clotted vessels),
`step3_array_neighbours.svg` (the neighbour table), `step3_array_map.svg` (one draw at 350 um),
and `figures/abstract_panel_C.svg` from `scripts/array_figure.jl` (the four spacings together).

### 5.6 Cross-checks against published work (`scripts/cross_check.jl`)

Every published number in this section was seen on 15 November 2026 in search-engine excerpts
of the papers, not in the papers themselves (grade B). Read each in its paper before quoting
it. The model numbers are from `scripts/cross_check.jl` (thresholds in the 200 um channel of
step 2, bisected to 1%).

**Threshold against patch length, beside an independent model.** Bouchnita and co-workers
simulated the same experiment with a detailed model and report the shear rate that prevents
initiation as about 27.5 s^-1 for a 0.2 mm TF patch, 12 s^-1 for 0.1 mm and 42.5 s^-1 for
0.3 mm. Which of their two papers carries these sentences (PLoS ONE 2020;15:e0235392 or Axioms
2023;12:873) is not settled; the Axioms paper also gives about 28 s^-1 for a 200 um injury.

| Patch (um) | This model (s^-1) | Published model (s^-1) | Difference |
|---|---|---|---|
| 100 | 14.6 | 12 | +21% |
| 200 | 28.0 (the fitted point) | 27.5 | +2% |
| 300 | 41.4 | 42.5 | -3% |

Both models rise nearly in proportion to patch length. This is one model agreeing with
another, not a test against data.

**The experiment itself (Shen et al. 2008).** For the 200 um patch, two papers that simulate
the experiment give its threshold as 24 to 25 s^-1 (clotting within 200 s below it, none within
800 s above it); the model was fitted to switch at 28.0 s^-1. At a constant 40 s^-1 the
paper's own sentence is "The threshold patch size in this experiment was approximately
400 um", and a review restates it as "must be greater than 400 um"; one secondary source says
"less than about 300 um" failed to clot. The model's threshold patch at 40 s^-1 is about
290 um (289 to 291 um by direct runs in step 2). So the model, and Bouchnita's, rise more
steeply with length than the experiment's two numbers suggest. A third model of the experiment
(Cruts et al., Sci Rep 2026;16:16411) reports a threshold near 25 s^-1 and needs an 800 um
patch for clotting within 800 s.

**The no-flow experiments.** Biscombe, Dower, Muir and Harvie (Biophys J 2020;119:162-181)
simulated both the no-flow patch experiments and the flow experiment with published reaction
schemes and conclude that "there is not a genuine patch size threshold in quiescent plasma -
clotting always occurs given enough time", whereas "the shear rate threshold observed under
flow is a genuine physical limit imposed by flow-mediated washout of active coagulation
factors". If so, a steady-state model such as this one cannot be expected to reproduce the
no-flow threshold, which depends on how long one waits (40 min in Kastrup et al. 2006).

**Platelets and whole blood.** The rule was fitted to plasma without platelets. Bouchnita et
al. (2020) report a threshold that rises in proportion to platelet count and is higher in
platelet-rich plasma. In whole blood over TF-bearing collagen, clots form on a single fibre at
100 s^-1 (Zhu, Tomaiuolo and Diamond, Integr Biol 2016;8:813), far above this rule's
thresholds for such small sites; Shen et al. report that whole blood on their TF patches still
clotted at 120 s^-1, only later than at 20 s^-1. In tumour vessels, which carry whole blood,
the rule therefore probably understates clotting.

**From clotting to a blocked vessel.** No experiment was found that reports whether a
TF-triggered fibrin clot in flowing plasma blocks a channel of 10 to 100 um, or how fast.
Whole-blood work from the Diamond group notes that a clot cannot stop a syringe pump, so
occlusion is not observable under constant flow (Colace et al., Arterioscler Thromb Vasc Biol
2012;32:1466), and finds occlusion graded, growing with TF density and patch length at
100 s^-1 (Govindarajan et al., Biophys J 2018;114:978). Limitation 1 stands.

**Glioblastoma tissue.** Brat et al. (Cancer Res 2004;64:920): pseudopalisades under 100 um
wide usually have no central necrosis, those of 200 to 400 um do, and those over 500 um have
extensive necrosis and nearly always a central vessel; over half of all pseudopalisades have a
central vessel (viable, degenerating or thrombosed) and 20% a thrombosed one, defined as
complete occlusion; by increasing width class the share with a central vessel is 28, 38, 65
and 100% and with a thrombosed one 6, 9, 27 and 44% (the class limits were not shown). Tehrani
et al. (Brain Pathol 2008;18:164): thrombosis in 92% of glioblastoma resections. In glioma
xenografts 20 to 85% of the vessel area is perfused, mostly over 55% (Bernsen et al., Br J
Cancer 1995;71:721). Rijken et al. (Radiat Res 2002;157:626) found the hypoxic distance to
differ between glioma lines, over 300 um in one, which argues against a single oxygen distance
for all tumours. These are consistent in kind with section 5.5 (necrosis around blocked
vessels, more of it where more vessels are thrombosed), not tests of its numbers.

### 5.7 Once coagulation has started, how far across the vessel does thrombin reach? (`scripts/lumen_reach.jl`)

> **Correction, 15 November (after the code review of step 4).** The numbers below were computed
> with cells 5 um long, like the rest of steps 2 and 3. For the question "does coagulation start"
> that is good to a few percent: the threshold falls by about 2% when the cells are halved and
> is settling (limitation 10). For the question of this section it is not. Above about 30 s^-1
> the switch turns on only the downstream part of a patch, and the 5 um cells make that part too
> long. With 350 um of TF at 0.65 of the threshold (41 s^-1) the whole patch is on with 5 um
> cells, 86% of it with 1.25 um cells and 65% with 0.6 um cells, and it has not settled; at half
> the threshold (31.5 s^-1) the whole patch is on on every grid tried, down to 0.6 um
> (`scripts/grid_check.jl`, Part 3; `refs/step4_notes.md`, section 5.2; a side run with 0.3 um
> cells agreed). So every row below with a shear rate above about 30 s^-1 overstates the
> thrombin leaving the patch. **Withdrawn:** the table "the highest shear rate at which thrombin
> still fills the vessel", the counts "17 of the 20 started cases", the phrase "except close to
> the threshold for the longer TF lengths", and the paragraphs "what it shows" and "what this
> means for section 5.5" as first written. **What stands:** the rows at or below about 30 s^-1
> that are also clear of their own threshold: 100 um at 0.5 and 0.8, 200 um at 0.5 and 0.8, and
> 350 um at 0.5 of the threshold (thrombin is above K across the whole channel from the end of
> the patch). Only the 350 um row was repeated on finer grids in this package; side runs of
> the second review and audit of step 4 (their own code, not in this package) found these five
> rows unchanged with cells down to 0.3 um, and the 100 um row at 0.9 of its threshold
> (17.4 s^-1) as well. The 100 um row at 0.95 of its threshold (18.4 s^-1) does not stand: that
> threshold is 19.4 s^-1 here and 18.8 with cells half as long, and in the audit's side run it
> heads for about 18.3 s^-1, so on a fine grid this row does not start at all. Also standing:
> the not-started rows, and the 200 um channel's result, which is an upper limit (less thrombin
> makes the layer thinner, not thicker). The tables are left as computed so that the script's
> output can be compared with them.

Section 5.5 treats a vessel in which coagulation starts as blocked. The model cannot test that:
it has no fibrin and no platelets (limitation 1). It can answer one question about it. After
the patch has switched on, is thrombin above K = 2 nM, the level that defines initiation, only in
a layer at the wall, or across the whole vessel? The script runs the step 2 surface model to its
steady state and reads the thrombin field, with 1 mm of plain wall computed downstream of the
patch.

**Channel 20 um tall** (the stand-in for a tumour vessel), each TF length at 0.5, 0.8, 0.9 and
0.95 of its own threshold shear rate, and at 1.05 of it, where coagulation does not start:

| TF length (um) | Threshold (s^-1) | Shear rate (s^-1) | Share of threshold | Wall thrombin (nM) | Height above K at the patch end (%) | Flow-weighted mean leaving the patch (nM) | Whole height above K |
|---|---|---|---|---|---|---|---|
| 100 | 19.4 | 9.7 | 0.5 | 25.0 | 100 | 14.51 | at the end of the patch |
| 100 | 19.4 | 15.5 | 0.8 | 19.8 | 100 | 9.14 | at the end of the patch |
| 100 | 19.4 | 17.4 | 0.9 | 18.7 | 100 | 8.13 | at the end of the patch |
| 100 | 19.4 | 18.4 | 0.95 | 18.3 | 100 | 7.70 | at the end of the patch |
| 100 | 19.4 | 20.3 | 1.05 | 0.2 | 0 | 0.07 | not started |
| 200 | 37.0 | 18.5 | 0.5 | 26.1 | 100 | 15.27 | at the end of the patch |
| 200 | 37.0 | 29.6 | 0.8 | 20.5 | 100 | 9.60 | at the end of the patch |
| 200 | 37.0 | 33.3 | 0.9 | 19.4 | 100 | 8.53 | at the end of the patch |
| 200 | 37.0 | 35.1 | 0.95 | 19.0 | 100 | 8.08 | at the end of the patch |
| 200 | 37.0 | 38.8 | 1.05 | 0.3 | 0 | 0.08 | not started |
| 350 | 63.0 | 31.5 | 0.5 | 26.7 | 100 | 15.69 | at the end of the patch |
| 350 | 63.0 | 50.4 | 0.8 | 20.2 | 100 | 9.18 | at the end of the patch |
| 350 | 63.0 | 56.7 | 0.9 | 16.1 | 100 | 5.52 | at the end of the patch |
| 350 | 63.0 | 59.8 | 0.95 | 14.0 | 60 | 3.91 | from 65 um downstream |
| 350 | 63.0 | 66.1 | 1.05 | 0.3 | 0 | 0.08 | not started |
| 400 | 71.7 | 35.9 | 0.5 | 26.8 | 100 | 15.74 | at the end of the patch |
| 400 | 71.7 | 57.4 | 0.8 | 17.3 | 100 | 6.45 | at the end of the patch |
| 400 | 71.7 | 64.5 | 0.9 | 12.9 | 50 | 3.18 | from 115 um downstream |
| 400 | 71.7 | 68.1 | 0.95 | 10.8 | 40 | 2.07 | nowhere within 1 mm |
| 400 | 71.7 | 75.3 | 1.05 | 0.3 | 0 | 0.08 | not started |
| 600 | 106.1 | 53.0 | 0.5 | 25.6 | 100 | 14.42 | at the end of the patch |
| 600 | 106.1 | 84.8 | 0.8 | 11.9 | 45 | 2.60 | from 235 um downstream |
| 600 | 106.1 | 95.4 | 0.9 | 8.9 | 30 | 1.25 | nowhere within 1 mm |
| 600 | 106.1 | 100.7 | 0.95 | 6.9 | 20 | 0.70 | nowhere within 1 mm |
| 600 | 106.1 | 111.4 | 1.05 | 0.3 | 0 | 0.08 | not started |

**Channel 200 um tall** (the flow experiment), the cases of the step 2 checks in which
coagulation starts:

| TF length (um) | Shear rate (s^-1) | Wall thrombin (nM) | Height above K at the patch end (%) | Flow-weighted mean leaving the patch (nM) |
|---|---|---|---|---|
| 200 | 5.0 | 30.8 | 15 | 0.55 |
| 200 | 20.0 | 19.8 | 8 | 0.14 |
| 200 | 27.0 | 17.9 | 7 | 0.11 |
| 400 | 40.0 | 19.9 | 8 | 0.14 |

**The highest shear rate at which thrombin still fills the vessel** (WITHDRAWN, see the box; 20 um channel; bisection
to 0.01 of the threshold; "filled" means above K at every height somewhere within the 1 mm
computed). The last two columns say how many vessels of the shear-rate distribution of section
5.5 (log-normal, mean 77 s^-1, spread 0.7) lie between that shear rate and the threshold, where
coagulation has started but thrombin does not fill the vessel:

| TF length (um) | Threshold (s^-1) | Filled up to (s^-1) | Share of threshold | Vessels started but not filled (% of all vessels) | The same as a share of the clotted vessels (%) |
|---|---|---|---|---|---|
| 100 | 19.4 | 19.3 | 0.99 or more | under 0.1 | under 2 |
| 200 | 37.0 | 36.8 | 0.99 or more | under 0.3 | under 2 |
| 350 | 63.0 | 62.7 | 0.99 or more | under 0.4 | under 1 |
| 400 | 71.7 | 68.0 | 0.94 | 3.3 | 6 |
| 600 | 106.1 | 87.5 | 0.82 | 9.7 | 12 |

**What it shows (corrected 15 November; the paragraph as first written is withdrawn).** In the
20 um channel, in the started cases at shear rates up to about 30 s^-1 that are clear of their
threshold, thrombin was above K at every height from the end of the patch to the end of the
1 mm computed (thrombin is inactivated slowly, over about 40 s, while the flow carries it on).
For the started cases above about 30 s^-1 the tables show what the 5 um grid gives, which is
too much thrombin, because that grid switches on more of the patch than finer grids do; whether
thrombin fills the vessel there is not settled. In the 200 um channel thrombin above K never
covered more than 20% of the height, the layer at the wall, and the flow-weighted mean was at
most 0.55 nM: at the same shear rate that channel carries 100 times more plasma past each unit
of wall. With less thrombin that layer is thinner, so this stands as an upper limit.

**What this means for section 5.5 (rewritten 15 November).** In the array at a TF length of
350 um (threshold 63.0 s^-1) the clotted vessels are those below the threshold. For those below
about half the threshold (31.5 s^-1), which is about a quarter of the clotted vessels (27%),
the whole patch is on and thrombin is above the initiation level across the whole vessel. For
those between half and the whole threshold this section cannot say: on the 5 um grid thrombin
fills the vessel in nearly all of them, but that grid overstates the thrombin there. Step 4
takes the question further with a fibrin model and gives an upper and a lower estimate
(`refs/step4_notes.md`, section 5.4).

**What it does and does not show.** Thrombin above K across the vessel is a necessary condition
for fibrin to form across the whole vessel and not only at the wall. It holds in the small
channel at shear rates up to about 30 s^-1 (above that it is not settled: see the box) and
fails in a channel the size of the experiment's, so the assumption "clotted means blocked"
would be wrong there. It is not a sufficient condition: whether the fibrin gels and
stops the flow is not computed, and platelets are absent. Two more cautions. The walls away
from the patch are inert in the model; healthy endothelium binds thrombin (thrombomodulin), and
in a vessel this small it has a large surface for the plasma it holds, which would work against
a vessel-wide thrombin level (this is from memory and was not checked against a source; tumour
endothelium may differ). And a plane channel with TF on one wall stands in for a round vessel;
a round vessel with TF all around has four times more wall per volume of plasma, so there the
result should hold more easily.

**Checks in the script** (5 of 5 passed): every case below its threshold started and reached
a steady state; at 1.05 of the threshold none started and thrombin stayed below K everywhere;
the 200 um cases started and were steady; in every run of the two tables the thrombin released
by the patch equals what leaves through the outlet plus what is inactivated (largest mismatch
0.01%), so the whole field is steady and not only the wall; and the longer channel computed
here leaves the wall thrombin of two step 2 checks unchanged (30.82 nM at 5 s^-1, and 19.92 nM
for 400 um at 40 s^-1).

## 6. How the numbers compare with observations

| Observation | Source | Model |
|---|---|---|
| Hypoxia in a human glioma xenograft: "The largest proportion of hypoxia was found at distances beyond 100 microm from perfused vessels" | Rijken et al. 2000, abstract (A) | below 7 mmHg from 80 um (50 to 107 um over the ranges below) |
| The same data described as "beyond O2 diffusion distances larger than 60 to 80 um from the nearest perfused microvessels" | Mayer et al. 2012 (A). Read in full on 29 December 2026: their methods put the binding as rising beyond about 80 um and highest beyond 100 um, which agrees with the abstract above | same |
| Necrosis beyond roughly 180 um from the blood supply in human lung tumours | Thomlinson and Gray 1955, as described in a search summary (B); the original was not read | below 0.7 mmHg from 145 um (83 to 193 um) |
| "critical O2 supply conditions are to be expected when the intercapillary distance exceeds approximately 120 micrometer" (arterial oxygen, rat carcinosarcoma) | Pfluegers Arch 1977 abstract (A) | the array turns hypoxic between 240 and 260 um; **not reproduced**. That tumour's consumption rate was not available, and the abstract does not say what "critical" means. |
| Necrotic core about 30 um and 60 um for vessels 300 and 400 um apart; pseudopalisade width up to about 200 um | Martinez-Gonzalez et al. 2012, a one-dimensional model with cells (A) | core 146 to 335 um wide for spacings of 240 to 300 um; different geometry, so only the order of magnitude can be compared |
| Vessels in the centre of more than half of 234 pseudopalisades | Brat et al. 2004, abstract (A) | consistent in kind: a closed vessel sits at the centre of the necrotic core |

How the single-vessel distances move with the two least certain parameters:

| Consumption (mmHg/s) | P_blood (mmHg) | supply radius, constant consumption (um) | below 7 mmHg from (um) | below 0.7 mmHg from (um) |
|---|---|---|---|---|
| 3.5 | 60 | 162.2 | 102.6 | 192.5 |
| 7.0 (default) | 60 | 122.4 | 80.3 | 144.6 |
| 14.0 | 60 | 93.1 | 63.3 | 109.3 |
| 27.9 | 60 | 71.4 | 50.4 | 83.2 |
| 7.0 | 40 | 104.2 | 60.8 | 123.3 |
| 7.0 | 95 | 147.4 | 106.8 | 172.8 |

The agreement in the first rows of the comparison is with ranges, using parameters that were
chosen from the literature and not fitted to these distances. It is a plausibility check.

## 7. Limitations

1. **Coagulation starting is not a blocked vessel.** Step 2 stops at thrombin reaching 2 nM at
   the wall. No fibrin, no clot growth, no change in flow. Every necrosis result that follows a
   clot decision rests on this assumption. Section 5.7 shows a necessary condition for it in a
   20 um channel at shear rates up to about 30 s^-1 (thrombin then exceeds 2 nM across the whole
   channel; above that the result depends on the grid) and does not prove it. The walls away
   from the patch are inert: no thrombomodulin. Step 4 adds a first fibrin model
   (`refs/step4_notes.md`).
2. **The clot rule inherits step 2's limits.** One fitted parameter and three chosen; no lag
   phase; plasma without platelets (platelets raise the threshold, section 5.6); one TF surface
   density, that of the experiment's patches; not valid without flow, where its threshold patch
   is several times too small against Kastrup et al. (2006, 2007); a
   plane channel, here 20 um tall, stands in for a round vessel, and that height is outside the
   100 to 400 um range in which step 2 was compared with Shen et al.
3. **Low oxygen is not necrosis.** There are no cells and no time. Anoxia need not kill cells,
   and Martinez-Gonzalez et al. give anoxic cells a mean of 48 h.
4. **A slice.** Vessels are parallel and independent. A real clot closes a vessel along its
   length and everything downstream of it, which this geometry cannot represent; the effect of
   one occlusion is therefore probably underestimated.
5. **A regular array.** Tumour vessels are irregular; glioblastomas show more varied distances
   between capillaries than anaplastic astrocytomas (Mayer et al. 2012, p = 0.02; read on
   29 December 2026, `refs/tissue_side_by_side.md`; compared in `refs/tissue_geometry_result.md`).
6. **The shear rate is from melanoma**, not glioma, and half the vessels in that study had no
   flow at all.
7. **No feedback yet.** Hypoxia does not raise TF, so there is no loop and no tipping point.
8. **Only section 5.5 has had an independent check** (15 November). The rest of step 3,
   sections 5.6 and 5.7 included, has not, unlike step 2. Section 5.7 was corrected on
   15 November when the code review of step 4 found that it depends on the grid.
9. **The array of section 5.5 is not a network.** Shear rates are drawn at random and do not
   change when a neighbour blocks; every vessel exposes the same TF length; the spread of the
   shear rates is assumed; 19 scored vessels and 16 draws are a small sample.

10. **The grid.** Steps 2 and 3 use cells 5 um long. The threshold at which coagulation starts
    from clean plasma falls by about 2% when the cells are halved and by less again when they
    are halved a second time, so it is settling (28.1, 27.5, 27.2 s^-1 with cells 5, 2.5 and 1.25 um
    long for 200 um of TF in the 200 um channel; 63.0, 62.0, 61.4 for 350 um in the 20 um channel;
    14.6, 14.2 with 5 and 2.5 um for 100 um). For a short patch in the small channel the shift
    is larger: 19.4 to 18.8 s^-1 for 100 um of TF in the 20 um channel when the cells are halved
    once, and about 18.3 s^-1 in the end by a side run of the step 4 audit, 5 to 6% lower. So the
    rule, section 5.5 and section 5.6 stand to within a few percent, and a vessel within a few
    percent of its threshold may fall on the other side of it on a finer grid. Two things do not hold on finer grids: how much of a started patch is
    on above about 30 s^-1 (section 5.7), and up to what shear rate a patch that is already on
    stays on (61 s^-1 with 5 um cells, between 40 and 45 s^-1 with 2.5 um cells; step 2 notes).
    The likely cause is the first-order advection scheme, which spreads thrombin along the
    vessel more than diffusion does, together with a switch front only 1 to 2 um long. A
    second-order scheme or finer cells on the patch is owed (`scripts/grid_check.jl`).

## 8. What may and may not be said

May be said: the oxygen solver is verified against Krogh's cylinder; with literature
parameters the hypoxic and necrotic distances fall in the reported ranges; in this model one
closed vessel causes necrosis only where vessels are more than about 220 to 240 um apart; in a
20 um channel the step 2 model starts coagulation below about 0.18 s^-1 per um of exposed TF,
which at the 77 s^-1 measured in human melanoma vessels is about 430 um, for plasma without
platelets and the TF surface of the flow experiment (say so, and say that the model fails the
no-flow experiments); the chain from TF length and shear rate to a necrotic core runs end to
end, with the two assumptions named; applied to a model array of vessels with shear rates
scattered around the measured mean, the rule clots half of them at about 350 um of exposed TF,
and the necrosis that follows a given share of clotted vessels depends on their spacing
(3.7% at 140 um, 39.7% at 240 um), because necrosis appears only around clotted
vessels and open neighbours supply their tissue; the thresholds at 100 and 300 um are within
about 20% of an independent published model (once that has been read in the paper); once
coagulation has started in a 20 um channel at a shear rate up to about 30 s^-1, thrombin
exceeds the initiation level across the whole channel, whereas in the 200 um channel of the
experiment it stays in a layer at the wall; say that this is a necessary condition for a
blocked vessel, with inert walls and no fibrin, not a proof of one, and that above about
30 s^-1 it is not settled.

Do not say: that the model computes vessel occlusion or clot growth, or that section 5.7
shows vessels are blocked (it shows where thrombin is, not fibrin); that thrombin fills the
vessel "except close to the threshold", or any of the fill limits of section 5.7 (they depend
on the grid); that an active patch stays on up to 61 s^-1 (also the grid); that it predicts necrosis
in glioblastoma; that the array is a tumour vessel network, or that its shear rates were
measured vessel by vessel (the mean is measured, the spread is assumed); that half of the
vessels in human tumours are clotted (Fisher et al. found about half without flow; why is not
known); that the 430 um or 240 um figures are measurements or predictions for patients;
that the hypoxic distance was fitted or validated against glioma data (it is a range
comparison); that the loop is closed.

## 9. Reproduce

    julia --project=. test\runtests.jl               (302 tests, with those of step 4)
    julia --project=. scripts\step3.jl               (about 1 minute; 10 checks; four figures)
    julia --project=. scripts\necrosis_chain.jl      (about 3 to 5 minutes; two figures)
    julia --project=. scripts\rule_in_array.jl       (about 10 to 25 minutes; 7 checks; four figures)
    julia --project=. scripts\rule_in_array.jl 140   (the same for vessels 140 um apart; also 220, 240)
    julia --project=. scripts\cross_check.jl         (about 5 to 15 minutes)
    julia --project=. scripts\lumen_reach.jl         (about 4 to 10 minutes; 5 checks)
    julia --project=. scripts\array_figure.jl        (seconds; draws the four spacings together)
    julia --project=. scripts\time_rule.jl           (under a minute)

Sources read on 12 November 2026 (report "HemoOS source check 2"): Martinez-Gonzalez A et al.,
Bull Math Biol 2012;74:2875-2896; Cai Y et al., PLoS ONE 2016;11(3):e0150296; Grimes DR et
al., R Soc Open Sci 2014 (PMC4448765); Pfluegers Arch 1977, PMID 563582 (abstract); Rijken PF
et al., Int J Radiat Oncol Biol Phys 2000, PMID 10974478 (abstract); Mayer A et al., Int J
Oncol 2012 (PMC3583842); Fisher DT et al., Nat Commun 2016 (PMC4757793); Brat DJ et al., Cancer
Res 2004;64:920-927 (abstract). The same report found no occurrence of "coagul", "fibrin",
"tissue factor", "platelet" or "clot" in the text of Cai et al. 2016 or of Fan, Bull and Byrne
(PLoS Comput Biol 2026), and "thromb" only in a reference title of the former: the two closest
tumour models contain no clotting chemistry.
