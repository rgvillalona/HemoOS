# HemoOS research step 7 (first version): a network of vessels, in which the blood finds other ways when a vessel clots

Written 16 November 2026. Code: `src/vesselnet.jl`. Scripts: `scripts/step7.jl`,
`scripts/network_try.jl`. Tests: the last five sections of `test/runtests.jl`. What is said
here about a published model of blood flow in glioblastoma and about the width of clotted
vessels comes from a reading session of 15 November (report "HemoOS source check 3", parts D
and E). The honeycomb, the spread of the vessel widths, what drives the flow and the order in
which clots form are choices made here. Nothing in this step has been compared with an
experiment. Section 7 says what was checked independently.

## 1. Summary

- **Why this step.** In steps 3 to 6, and in the abstract, every vessel has a wall shear rate
  of its own, drawn at random, and keeps it whatever happens to its neighbours. A vessel clots
  if its shear rate is below the threshold of step 2, so the share of vessels that clot is
  simply the share below the threshold. Real vessels are joined. When one clots the blood goes
  another way, and the shear rates of the others change. The question of this step: does the
  count of step 3 survive that?
- **What was built.** A network of vessel segments with Poiseuille flow in each. A honeycomb
  of 167 segments in which every vessel divides in two and joins a neighbour again. A cascade:
  the rule of step 2 is asked, the segments below their threshold clot, the flow is computed
  again, the rule is asked again, until nothing clots. Three ways of driving the flow and two
  orders of clotting. The rule of step 2 for vessels 8 to 40 um wide. The network laid on the
  tissue of step 3, and the way back of step 6.
- **What is not known.** How the vessels of a tumour are joined, how unevenly they are sized,
  what drives the flow through a piece of tumour, and how fast a clot closes a vessel compared
  with how fast the flow changes. Every number below is for one idealised network. It is a
  scan and not a prediction.
- **What is verified.** That the pieces do what they say (19 of 19 script checks,
  104 tests): the flow against cases solved by hand, what goes into every junction comes
  out, a honeycomb without edges has one shear rate everywhere, the share of random cuts that
  severs a honeycomb, the oxygen next to a vessel that lies in the slice against its exact
  curve. An independent reviewer wrote its own program for the flow and the cascade and got the clot table of this step back exactly, in all 864 rows. In an earlier version of these notes it found one false statement and several that went too far; they are corrected here. The part on the way back was redone afterwards and has not been reviewed again (section 7).
- **What it shows**, for a honeycomb whose shear rates vary as much as those of steps 3 to 6
  (mean 77 s^-1, varying by about 70%):
  1. *Joined vessels fail together.* With a fixed pressure difference across the network, far
     more segments are lost than are below their threshold at first. "Lost" or "blocked"
     here means clotted, or left without any flow and counted as clotted. With 100 um of
     tissue factor (TF): 12.8% below the threshold at first, 42.5% lost in the end (14.7
     points fell below their threshold later while blood still flowed, 15.0 points carried
     no blood when they were counted). With 150 um: 20.9% and 84.8%. With the 350 um of the
     abstract: 55.2% and, in every one of the 16 draws, 100%.
  2. *Even without a cascade the count of step 3 misleads in a network.* With 350 um of TF
     the segments below their threshold (55.2%) cut every way through the honeycomb, in all
     16 draws. The rest count as open and carry no blood. A honeycomb loses its last
     way through when about a third of its segments are out at random (34.6, 34.5 and 34.8%
     here, at three sizes).
  3. *What drives the flow matters as much as the TF.* If the total flow is held and clots
     form one by one, each clot pushes the blood through the vessels that are left, their
     shear rates rise, and some that were below the threshold never clot: 39.2% end blocked
     at 150 um of TF and 67.2% at 350 um. The price is the pressure difference, which has to
     rise 3.0-fold on average at 350 um.
  4. *The change is steep, and steeper in a larger network.* Fixed pressure difference, 50 to
     150 um of TF: from 9.4% to 84.8% blocked. At 150 um a honeycomb of 89 segments ends at
     73.5%, one of 167 at 84.8%, one of 358 at 96.2%.
  5. *Even widths and fast flow protect.* Widths that vary by 20% instead of 30%: 8.5% and
     44.0% blocked at 100 and 150 um of TF (instead of 42.5% and 84.8%). A mean shear rate of
     150 s^-1 instead of 77: 8.9% and 23.6%.
  6. *The clots of a network are not scattered, and that costs more tissue.* With 100 um of
     TF, 17.5% of the scored tissue ends below 0.7 mmHg. The same number of clots placed at
     random, with every open segment still supplying oxygen, leaves 4.5%. The vessels of
     step 3, each on its own, leave none.
  7. *The way back of step 6 depends on how far a segment sees, as in step 6.* With 75 um of
     TF, 25.8% of the segments are lost without it. If low oxygen raises TF only
     through a segment's own territory, a gain of 4 leaves it at 25.8%: the tissue
     that a cascade leaves without oxygen lies around segments that are lost already. If a
     segment answers to all scored tissue within 200 um, the same gain gives
     33.2%.
- **What it means.** In every mean over the 16 draws the network loses more vessels than the
  count of steps 3 to 6 says. With a fixed pressure difference and clots that form together
  it loses two fifths of them at a TF length of 100 um and 84.8% at 150 um, well below the
  350 um at which half of the independent vessels clot. Two things decide how far it goes
  that the earlier steps did not need: how the vessels are joined, and what holds the flow
  up when vessels are lost.
- **What it does not show.** That the vessels of a tumour behave like this honeycomb, or at
  what TF length a tumour's vessels would be lost.

## 2. The model (`src/vesselnet.jl`)

**The flow.** A network is a list of nodes and a list of segments, each with a width d and a
length l. In a segment between nodes a and b

    Q = pi d^4 (p_a - p_b) / (128 mu l)        (Poiseuille's law)
    wall shear rate = 32 |Q| / (pi d^3)

and at every inner node the flows add up to zero. The inlets are held at one pressure and the
outlets at zero; the pressures of the inner nodes follow from one set of linear equations,
solved directly. The viscosity mu is one number for the whole network, so it only sets the
scale, and the scale is fixed by asking for a mean wall shear rate. Red cells, their uneven
split at a branch and a viscosity that depends on the vessel width are left out.

**The honeycomb.** 8 zigzag chains of 14 nodes, one behind the other, with the flow along x.
A "stem" segment runs along the flow from one chain to the next. At its end it divides into
two "branch" segments, and each branch joins a branch of the neighbouring stem to form the
next stem. Every node away from the sides has three segments. All segments are 200 um long. Stems are 20 um
wide and branches narrower by the cube root of 2 (15.9 um): in a honeycomb without edges a
branch carries half the flow of a stem, and with this ratio every segment has the same wall
shear rate, so that no pattern of clots comes from the lattice itself. There are 167 segments
(63 stems, 104 branches), 7 inlets on the left and 7 outlets on the right. The 79 segments
whose mid point lies more than two segment lengths from the inlet and outlet ends and more
than one and a half from the sides are scored.

**Uneven widths.** Every width is multiplied by a random factor (log-normal, mean 1). With
factors that vary by 30% the wall shear rates of the inner segments vary by 68% (60 to 78%
over the 16 draws), which is the spread assumed in steps 3 to 6 (70%). The pressure
difference is set so that their mean is 77 s^-1 before any clot.

**The rule.** A segment clots when its wall shear rate is below a threshold that depends on
the length L of wall that exposes TF and on the width d of the vessel:

    threshold(L, d) = (threshold of a 20 um vessel for L) x (factor for d)

Both parts come from the step 2 model (section 3). Every segment exposes TF over the same
length, as every vessel does in steps 3 to 6.

**The cascade** (`clot_cascade`). The flow is computed; the segments below their threshold
clot; the flow is computed again without them; and so on until none clots. A segment that has
lost its flow altogether clots like any other whose shear rate is below its threshold. Clotted
segments stay clotted. Two orders are offered. *Together*: all segments below their threshold
clot before the flow changes. *One by one*: only the segment furthest below its threshold
clots, then the flow is computed again; a segment that was below its threshold may be above it
by then.

**What drives the flow.** One number s between 0 and 1: the share of the driving pressure
taken up by the vessels that feed the network, while every segment is open. The pressure
difference across the network is then

    dp / ((1 - s) + s C / C0)

where C is what the open part of the network lets through per unit of pressure and C0 the
same for the whole network. With s = 0 the pressure difference stays what it was whatever
clots (a small piece of a large bed of vessels). With s = 1 the total flow stays what it was
and the pressure rises as vessels are lost (a piece of tissue fed by one artery that has
nowhere else to send its blood). s = 0.5 lies in between.

**"Vessels alone"** in the tables is the count of steps 3 to 6: every segment below its
threshold before any clot is blocked and the flow is never computed again.

**Oxygen** (`network_layout`, `network_oxygen`). The network is laid in the plane of the
tissue slice of step 3. The lumen of an open segment holds the oxygen pressure of blood, a
clotted one is inert, and all tissue uses oxygen at the full rate. The scored tissue is the
tissue nearer to an inner segment than to any other segment.

**The way back** (`network_loop`, `network_zones`). As in step 6: a working segment exposes TF
over L0 (1 + gain h), where h is the share of its zone below 7 mmHg, and the cascade runs
again until nothing clots. The zone is the segment's own territory or all tissue within a
given distance of it. Only the scored tissue counts: at the ends and sides of the layout the
tissue is supplied from one side only and is short of oxygen before any clot.

What is assumed here and not taken from anywhere:

1. **The honeycomb.** A regular network in a plane in which every junction joins three
   vessels.
2. **The spread of the widths**, chosen to give the spread of shear rates used before.
3. **What drives the flow**, as one number, and the order of the clots.
4. **One TF length for every segment**, even where it is longer than the segment. The patch
   is then thought to continue upstream through the junction. What a junction does to the
   thrombin that the blood carries past it is not modelled.
5. **A segment without flow that exposes TF clots.**

## 3. Parameters and where they come from

Grades: **A** = read in the source by the reading session of 15 November; **B** = derived
here from grade-A values or from earlier steps; **C** = assumed or chosen here; **R** =
recalled from general knowledge and not read again.

| Quantity | Value | Basis | Grade |
|---|---|---|---|
| Flow in a segment | Poiseuille's law | the same law, segment by segment, in a published model of blood flow in glioblastoma: "Poiseuille's law, Darcy's law and Starling's law were used to govern intra-vessel flow resistance, interstitial flow and trans-vessel flow" (Cai et al., PLoS ONE 2016); wall shear stress there from the pressure drop along the segment | A |
| Vessel width | stems 20 um, branches 15.9 um | 20 um as in steps 2 to 6, assumed there. That published model uses 8, 12 and 16 um for its three orders of vessel | C |
| Segment length | 200 um | chosen; that model uses 80, 200 and 320 um | C |
| Branches narrower by the cube root of 2 | Murray's law | chosen so that every segment has the same shear rate when nothing varies | R |
| Spread of the widths | 30% | gives shear rates that vary by 68%, as assumed in steps 3 to 6 | B |
| Mean wall shear rate | 77 s^-1 | as steps 3 to 6 | - |
| Pressure difference | 209 Pa over 2.6 mm (0.6 mmHg per mm) for a viscosity of 3 mPa s | follows from the mean shear rate; the viscosity is assumed and matters for nothing else. The published model sets 3.5 mmHg across 1 mm | B |
| What drives the flow | s = 0, 0.5 and 1 | not known for a tumour | C |
| Order of the clots | together, or one by one | not known | C |
| TF length | 25 to 350 um, the same on every segment | scanned; 350 um is the abstract's case | C |
| Threshold of a 20 um vessel | 5.3, 10.2, 19.4, 37.0, 71.7 and 140.1 s^-1 at 25, 50, 100, 200, 400 and 800 um of TF | the step 2 model, computed here; straight lines between | - |
| Factor for the width | 2.40, 1.80, 1.26, 1, 0.91 and 0.85 for 8, 10, 14, 20, 28 and 40 um | the step 2 model at 350 um of TF, computed here (151.1, 113.6, 79.2, 63.0, 57.0 and 53.6 s^-1); the end values are kept beyond 8 and 40 um | - |
| Share of random cuts that severs an endless honeycomb | 34.7% | percolation theory, recalled; the script finds 34.6, 34.5 and 34.8% for 167, 670 and 2684 segments | R, computed |
| Oxygen | as step 3 | step 3 notes | - |

Two more things from the reading bear on this step.

- In that published model slow vessels are lost too, but by collapse of the wall, not by
  clotting: "a circulated vessel, which is surrounded by the TCs, will collapse with a
  pre-defined probability if the WSS value in the vessel is <1/2 f_0", f_0 being a mean wall
  shear stress (A). No clotting appears in it (step 3 notes).
- The vessels found clotted in glioblastoma are wide: "The diameter of thrombosed vessels
  ranged from 20 to 400 um with a mean +/- SEM of 87.4 +/- 11.4 um" (Tehrani et al., Brain
  Pathol 2008) (A). The 20 um vessels of this model are at the lower end of that range.

## 4. Checks

| Check | Result |
|---|---|
| A bridge of five unequal segments | the two inner pressures agree with the two equations solved by hand to 12 digits |
| One tube | wall shear rate d dp / (4 mu l) |
| Two tubes in a row, two side by side (tests) | flows, pressures and shear rates to 12 digits |
| A honeycomb without edges | every segment has the same wall shear rate, and a branch carries half the flow of a stem |
| Every junction | what flows in flows out, in all 16 draws, to 9 digits; what enters the network leaves it |
| Half the mesh size | the same shear rates, as the equations require: the size of the mesh matters only for the oxygen |
| Segments taken out at random | the last way through goes at 34.6%, 34.5% and 34.8% of the segments (167, 670 and 2684 segments; 200 random orders each), against 34.7% for an endless honeycomb |
| The cascade worked out by hand (tests) | two tubes side by side and two in a row, under a fixed pressure difference, a fixed flow and in between, together and one by one |
| Oxygen next to a vessel in the slice (test) | the exact curve for a wall, P0 - (M0/K)(w x - x^2/2), to 0.05 mmHg |
| The way back worked out by hand (test) | three vessels side by side; just above the gain that lifts the outer vessels' threshold to their shear rate they clot, just below they do not |
| Grid cells of 2 um instead of 4 um (draws 1 to 4, fixed pressure difference) | tissue below 0.7 mmHg 7.1% against 7.1% with 100 um of TF, and 41.0% against 41.0% with 125 um |
| The factor for the width at other TF lengths (`scripts/step7.jl rule`) | for a vessel 10 um wide the factor is 1.82, 1.804 and 1.783 at 150, 350 and 700 um of TF; for 40 um it is 0.846, 0.851 and 0.851. Rows of cells half as tall give 114.2 against 113.6 s^-1 (10 um), rows twice as tall 53.0 against 53.6 s^-1 (40 um) |

## 5. Results

### 5.1 The network before any clot

| Widths vary by | Shear rates of the inner segments vary by, mean (range over 16 draws) | Below the threshold for 350 um of TF |
|---|---|---|
| 10% | 25% (21 to 30) | 38.2% |
| 20% | 49% (43 to 58) | 48.7% |
| 30% | 68% (60 to 78) | 55.2% |
| 40% | 82% (72 to 98) | 62.5% |

Modest differences in width give large differences in shear rate. A segment's flow is set
mostly by its neighbours, so its wall shear rate falls steeply as its own width grows, and
the slow segments are the wide ones: the inner segments below their threshold for 100 um of
TF are 1.21 times their nominal width on average (all inner segments: 1.01). A spread of 30%
reproduces the spread of shear rates assumed since step 3, and with it 55.2% of the segments
are below the threshold for 350 um of TF, close to the half of the abstract's array (50.7%).
The widths drawn run from 5.1 to 58.5 um.

### 5.2 Clots in the network

Segments blocked in the end, % of the 79 inner segments, mean over the 16 draws:

| TF length | Vessels alone | Fixed pressure difference | the same, one by one | Half the drop upstream | Fixed flow | the same, one by one |
|---|---|---|---|---|---|---|
| 25 um | 3.1 | 3.4 | 3.4 | 3.4 | 3.3 | 3.3 |
| 50 um | 6.4 | 9.4 | 8.5 | 9.2 | 8.1 | 7.7 |
| 75 um | 9.7 | 25.8 | 22.8 | 21.8 | 19.5 | 13.7 |
| 100 um | 12.8 | 42.5 | 34.9 | 33.4 | 29.4 | 24.8 |
| 125 um | 16.4 | 66.9 | 53.5 | 48.3 | 37.9 | 31.5 |
| 150 um | 20.9 | 84.8 | 77.0 | 63.6 | 50.0 | 39.2 |
| 200 um | 28.8 | 96.4 | 95.8 | 85.0 | 72.7 | 52.7 |
| 250 um | 37.7 | 100.0 | 99.1 | 96.9 | 94.5 | 57.6 |
| 350 um | 55.2 | 100.0 | 100.0 | 100.0 | 100.0 | 67.2 |

The flow that still passes, % of the flow before any clot (in brackets: in how many of the 16
draws no way through is left):

| TF length | Vessels alone | Fixed pressure difference | Half the drop upstream | Fixed flow |
|---|---|---|---|---|
| 25 um | 99.1 (0) | 99.1 (0) | 99.5 (0) | 100.0 (0) |
| 50 um | 95.4 (0) | 94.5 (0) | 97.1 (0) | 100.0 (0) |
| 75 um | 87.9 (0) | 83.0 (0) | 91.6 (0) | 100.0 (0) |
| 100 um | 79.5 (0) | 63.4 (0) | 84.2 (0) | 100.0 (0) |
| 125 um | 63.6 (0) | 39.8 (1) | 68.1 (0) | 100.0 (0) |
| 150 um | 50.5 (0) | 17.1 (6) | 52.8 (0) | 100.0 (0) |
| 200 um | 21.3 (3) | 4.1 (14) | 23.9 (5) | 81.2 (3) |
| 250 um | 4.0 (13) | 0.0 (16) | 4.6 (14) | 18.8 (13) |
| 350 um | 0.0 (16) | 0.0 (16) | 0.0 (16) | 0.0 (16) |

For "vessels alone" this is the flow through what is left when the segments below their
threshold are taken out, at the pressure difference of the start.

How the segments of the "fixed pressure difference" column were lost, % of the inner segments:

| TF length | Below the threshold at first | Fell below it later, while blood still flowed | Carried no blood when counted |
|---|---|---|---|
| 25 um | 3.1 | 0.3 | 0.0 |
| 50 um | 6.4 | 2.1 | 0.9 |
| 75 um | 9.7 | 8.9 | 7.3 |
| 100 um | 12.8 | 14.7 | 15.0 |
| 125 um | 16.4 | 21.9 | 28.6 |
| 150 um | 20.9 | 22.5 | 41.5 |
| 200 um | 28.8 | 19.5 | 48.2 |
| 250 um | 37.7 | 2.4 | 60.0 |
| 350 um | 55.2 | 0.0 | 44.8 |

The last column are segments that were cut off, had become dead ends, or were left over when
the last way through had gone. The model counts them as clotted (limitation 9).

- **Why joined vessels fail together.** A clot stops the flow in its own segment and takes
  flow from the segments on the ways that ran through it. Some of those fall below their
  threshold and clot in the next round, and so on. Nothing about TF has changed: the clots
  change the flow, and the flow decides the clots. The next clots lie near the first ones
  more often than chance would have it, but not only next to them: of the segments that clot
  in the second round, 62.5% are joined at a node to a clot of the first round with 100 um
  of TF (39.6% of all segments still open are), and 68.0% with 150 um
  (56.7%).
- **A fixed pressure difference gives the blood no push back.** The cascade then runs
  furthest: 42.5% of the segments at 100 um of TF and 84.8% at 150 um, where 12.8% and 20.9%
  were below the threshold at first. At 150 um the flow that still passes is 17.1% of the
  start, and in 6 of the 16 draws no way through is left.
- **A fixed flow pushes back.** As vessels are lost the pressure difference rises, the
  shear rates in the vessels that are left rise with it, and fewer of them clot. How much
  this helps depends on the order. If all segments below their threshold clot together, the
  push comes too late for them: 50.0% blocked at 150 um and 100% at 350 um. If they clot one
  by one, some are saved: of the inner segments below their threshold at first, 16.6% never
  clot at 150 um of TF and 22.6% at 350 um, and 39.2% and 67.2% end blocked. The pressure difference
  across the network ends at 1.5 times the start at 150 um and 3.0 times at 350 um, on
  average (2.1 and 4.8 times in the worst draw).
- **The order matters under both.** One by one, fewer segments are lost than together: under
  a fixed pressure difference 53.5% instead of 66.9% at 125 um of TF, under a fixed flow
  57.6% instead of 94.5% at 250 um. With long TF a fixed pressure difference loses everything
  in either order; a fixed flow does not if the clots form one by one.
- **In every column and every row the network ends, on average, with more segments lost than
  the count of vessels alone.** With clots that form together it cannot be otherwise: the
  first clots are part of every final set. With clots one by one it is a result of these
  runs and not a law: in 11 of the 288 single runs the network ended with fewer, and two
  equal vessels side by side under a fixed flow, both below their threshold, lose only one
  (it is one of the tests).
- **The count of vessels alone hides a second thing.** With 250 um of TF 37.7% of the
  segments are below their threshold; taking them out leaves 4.0% of the flow, and in 13 of
  the 16 draws no way through. With 350 um (55.2%) none is left in any draw. In steps 3 to 6 the vessels
  above the threshold supply oxygen whatever their neighbours do; in a network most of them
  would carry no blood.

### 5.3 One thing changed at a time

Fixed pressure difference, clots together. % of the inner segments, mean over the 16 draws:

| Change | Below the threshold at first: 100 um of TF | 150 um | Blocked in the end: 100 um | 150 um |
|---|---|---|---|---|
| none | 12.8 | 20.9 | 42.5 | 84.8 |
| widths vary by 20% instead of 30% | 4.5 | 10.3 | 8.5 | 44.0 |
| widths vary by 40% | 20.2 | 29.2 | 75.6 | 97.0 |
| the 20 um rule for every width | 11.5 | 18.4 | 46.6 | 87.7 |
| branches as wide as stems | 15.4 | 23.9 | 35.4 | 78.7 |
| mean shear rate 100 s^-1 instead of 77 | 9.7 | 14.7 | 25.9 | 55.1 |
| mean shear rate 150 s^-1 | 6.2 | 9.3 | 8.9 | 23.6 |
| 16 other draws of the widths | 14.6 | 23.3 | 44.3 | 91.1 |
| a smaller honeycomb (89 segments) | 11.9 | 20.5 | 39.2 | 73.5 |
| a larger honeycomb (358 segments) | 12.0 | 20.1 | 50.7 | 96.2 |

- **The spread of the widths and the mean shear rate both move the result strongly.** They
  set how many segments are slow to begin with, and the cascade multiplies them.
- **The width in the rule matters little** (46.6% and 87.7% without it, against 42.5% and
  84.8%).
- **Sixteen other draws of the widths give 44.3% and 91.1%.** The draws differ a good deal
  (the lost share has a standard deviation between draws of 18.2 points at 100 um and 15.9
  at 150 um), so a mean of 16 draws is known to about 4.5 and 4.0 points.
- **The larger the network, the further the cascade runs** at the same TF length. The numbers
  of this step are therefore numbers for a network of this size, and the change from "few
  vessels lost" to "most vessels lost" would be sharper in a larger one.

### 5.4 How much tissue loses its oxygen

The network laid on the tissue of step 3, segments 200 um long, grid cells of 4 um. With every
segment open the lowest oxygen in the scored tissue is 31.6 mmHg. Scored tissue below 0.7 mmHg
(in brackets: below 7 mmHg), %, mean over the 16 draws:

| TF length | Vessels alone | Network, fixed pressure difference | As many clots, scattered | Network, fixed flow, one by one |
|---|---|---|---|---|
| 75 um | 0.0 (0.0) | 5.7 (11.1) | 0.2 (1.4) | 0.1 (1.8) |
| 100 um | 0.0 (0.0) | 17.5 (26.6) | 4.5 (13.5) | 4.6 (9.5) |
| 125 um | 0.0 (0.0) | 48.0 (56.4) | 29.9 (45.3) | 7.9 (14.7) |
| 150 um | 0.0 (0.3) | 73.5 (79.1) | 60.8 (73.0) | 12.8 (22.0) |

Blocked inner segments in the four columns: 9.7, 25.8, 26.7 and 13.7% at 75 um; 12.8, 42.5,
46.4 and 24.8% at 100 um; 16.4, 66.9, 69.8 and 31.5% at 125 um; 20.9, 84.8, 87.4 and 39.2% at
150 um. "As many clots, scattered" places as many clots as the network with a fixed pressure
difference ends with, at random over all segments. That column compares the pattern only:
every open segment is taken to supply oxygen whether or not blood could reach it, and a way
through is left in only 13, 4, 2 and 0 of the 16 scattered patterns (75, 100, 125 and 150 um).

- **The clots of the cascade lie together.** They follow the flow from segment to segment, so
  whole patches of the honeycomb are lost, and the tissue inside a patch has no working
  vessel near it. The same number of clots scattered at random leaves much less tissue
  without oxygen while clots are few (0.2% against 5.7% at 75 um, 4.5% against 17.5% at
  100 um).
- **The vessels of step 3, each on its own, leave almost no tissue without oxygen here** at
  these TF lengths (0.0% on average in every row): their clots are few and scattered, and
  the mesh is well supplied (limitation 10).

### 5.5 The way back of step 6 on the network

Fixed pressure difference, clots together. Segments lost, % of the inner segments, and scored
tissue below 0.7 mmHg, means over the 16 draws:

| A segment sees | TF length at the start | Lost without the way back | Gain 2 | Gain 4 | Tissue below 0.7 mmHg: without | Gain 2 | Gain 4 |
|---|---|---|---|---|---|---|---|
| its own territory | 50 um | 9.4 | 9.4 | 9.4 | 0.3 | 0.3 | 0.3 |
| | 75 um | 25.8 | 25.8 | 25.8 | 5.7 | 5.7 | 5.7 |
| the scored tissue within 200 um | 50 um | 9.4 | 9.4 | 9.9 | 0.3 | 0.3 | 0.6 |
| | 75 um | 25.8 | 28.2 | 33.2 | 5.7 | 7.9 | 14.0 |

- **Through its own territory the way back adds next to nothing in these runs** (the table's
  first two rows). After the first cascade, the territory of a working segment is below
  7 mmHg over 0.04% of its area on average with 75 um of TF, and over
  3.3% at most in any draw. The tissue that a cascade leaves without oxygen lies
  around segments that are lost already.
- **Through a zone of 200 um it adds clots** (33.2% lost instead of 25.8%
  with 75 um of TF and a gain of 4), because such a zone takes in the tissue around lost
  segments (mean share below 7 mmHg 2.44%, largest 100.0%). The reach of
  the zone is as open here as it was in step 6.
- **Only the scored tissue counts.** With every segment open, 16 (in every draw) of the 88 outer
  segments already have tissue below 7 mmHg in their territory, because the tissue beyond the
  network is supplied from one side only. A first version of this part let those
  territories raise TF, and every clot that the way back added started there. The independent
  review found it (section 7).

## 6. Pictures

`scripts/step7.jl` writes, into `figures/`:

- `step7_map_alone.svg`, `step7_map_network.svg`: one draw with 125 um of TF. The first shows
  the clots of vessels that do not know of each other (15.2% of the inner
  segments, no tissue below 0.7 mmHg). The second shows the same draw as a network with a
  fixed pressure difference (69.6% blocked, 48.5% of the scored
  tissue below 0.7 mmHg). Only the scored tissue is coloured.
- `step7_blocked.svg`: segments blocked in the end against the TF length, one curve per way of
  driving the flow (section 5.2).
- `step7_flow.svg`: the flow that still passes against the TF length.

`scripts/network_try.jl` writes `network_try.svg` for a case of your choice.

## 7. Independent checks

An independent reviewer (a separate session that was given only the package, the result files
and the four pictures) checked this step on 16 November. It worked on the version before the
changes listed below.

**What it computed again.** It wrote its own program for the flow and the cascade: its own
assembly of the node equations, its own solver, its own cascade, the rule built again from
`results/step7_rule.csv`, the random generator typed again. From the package it took only the
honeycomb, which it compared with one it built from section 2. Against
`results/step7_clots.csv`, in all 864 rows (9 TF lengths, 6 ways of driving and ordering, 16
draws): the share below the threshold at first, the share lost in the end, whether a way
through is left and the number of rounds are the same in every row, and the flow left agrees
to 13 digits. A second program of its own gave the tables of sections 5.1 and 5.3 as printed.

It also went beyond the script. With 4000 random orders per size the last way through a
honeycomb went at 34.0%, 34.6% and 34.7% of the segments (167, 670 and 2684 segments). With
200 draws of its own, 41.2 +/- 1.2%, 68.0 +/- 1.4% and 86.7 +/- 1.1% of the segments were lost
at 100, 125 and 150 um of TF (this script's 16 draws: 42.5, 66.9 and 84.8%), and the trend
with size held: 78.8, 86.7, 96.6 and 98.1% at 150 um for 89, 167, 358 and 670 segments.

**What it checked in the notes.** 407 numbers were traced to the result files, 230 table
entries of them by program. One quantity was false and several statements said more than the
runs. It found no error in the flow solver or the cascade that changes a reported result.

| Finding | What was done |
|---|---|
| The way back (section 5.5): every clot it added started at an outer segment whose territory is short of oxygen before any clot, and "a gain of 4 lengthens the TF by a few per cent at most" was false | only the scored tissue now counts for the way back; part 7 of the script was run again; section 5.5 was rewritten |
| "The way back adds little" held for a segment's own territory only; with a zone of 200 um the reviewer found 25.8% going to 33.2% at a gain of 4 | the zone of 200 um is now part of the script (33.2%) |
| "Most vessels at 100 to 150 um" said more than the table at the lower end and left out the condition | corrected: 42.5% at 100 um and 84.8% at 150 um, for a fixed pressure difference and clots that form together |
| "Blocked" mixed segments that clotted while blood still flowed with segments that carried no blood when they were counted, a third to a half of the total | the split is printed by the script and tabled in section 5.2; the text says what "lost" means |
| "In every case the network has more clots than vessels alone" was true of the means only: in 11 of 288 single runs with clots one by one it had fewer | corrected |
| Five of the script's checks could not fail in the direction that matters | removed or replaced |
| The scattered clots were scored for oxygen without asking whether blood could reach the open segments | said in section 5.4, with the number of patterns that keep a way through |
| "Because the flow goes with the fourth power of the width" was not the mechanism: the slow segments are the wide ones | corrected, with the number from the script |
| Smaller points: rounding decided whether segments exactly on the limit count as inner; the spread between draws was understated; "the spread of the widths decides most"; two docstrings; the key of one picture lay over a curve; five wordings | corrected |

**What it did not check.** The literature of section 3. The rule itself
(`results/step7_rule.csv`; the step 2 solver was not run). The oxygen numbers of section 5.4
other than one (5.7% at 75 um), which it computed again; the rest it compared with the result
files. And what changed after the review: part 7 of the script, section 5.5 and the lines
added to the output have not been looked at by a second party. For two of the additions the
reviewer's own numbers exist and agree with what the script now prints: the split of the lost
segments (12.8 + 14.7 + 15.0 at 100 um, 20.9 + 22.5 + 41.5 at 150 um) and the 11 single runs.

## 8. Limitations

1. **One idealised network.** A honeycomb in a plane, three vessels at every junction. A
   third of its segments, cut at random, sever it. Networks with more vessels at a junction,
   and networks in three dimensions, should keep a way through for longer (recalled from
   percolation theory; not computed here). How the vessels of a glioblastoma are joined was
   not read.
2. **The numbers depend on the size of the network** (section 5.3).
3. **What drives the flow is not known.** At 150 um of TF the answer runs from 39% to 85%
   blocked between the two ends of the scan.
4. **Clots take time and the flow changes at once.** Whether a vessel in which coagulation
   has started still closes when its flow comes back is not known (step 4 does not settle
   it). "Together" and "one by one" are the two ends.
5. **Blood is a simple fluid here.** One viscosity; no red cells, no uneven split of cells at
   a branch, no vessel that widens, narrows or collapses with pressure, no leak through the
   wall.
6. **One TF length for every segment**, longer than the segment in part of the scan; nothing
   is carried from one segment into the next.
7. **The factor for the width** comes from the plane channel of step 2, as tall as the vessel
   is wide. It was computed at one TF length and is used at all. The end values are used for
   the few segments narrower than 8 um or wider than 40 um.
8. **The start of coagulation is counted as a blocked vessel** (inherited; step 4 showed that
   this is not settled above half the threshold).
9. **A segment that has lost its flow is counted as clotted at once**, and the lumen of a
   clotted segment as inert. Up to half of the lost segments are of this kind (section 5.2).
   Blood that stands still next to tissue factor may well clot, but the model does not show
   it.
10. **The oxygen side is kinder than a tissue would be.** A vessel that lies in the plane of
    a two-dimensional slice is, in three dimensions, a wall and not a tube. Oxygen falls
    below 0.7 mmHg about 210 um from such a wall, against about 135 um from the
    wall of a vessel that crosses the slice. And every open segment holds the oxygen pressure of blood
    however little blood it carries. Both make the tissue around a working segment better
    supplied than it would be.
11. **The vessels found clotted in glioblastoma are wider than these** (20 to 400 um, mean
    87 um; this network: nominal widths of 16 and 20 um, drawn widths from 5.1 to 58.5 um).
12. **16 draws of one network.** The spread between draws is wide, and a mean of 16 is known
    to about 4 to 5 points (section 5.3).
13. **Not compared with any experiment.**

## 9. Measurements that could decide

1. **How the vessels of a glioblastoma are joined**: how many meet at a junction, how long
   the segments are, in three dimensions.
2. **How unevenly they are sized and how unevenly the blood flows** in the same piece of
   tissue (section 5.3).
3. **What happens to the pressure across a piece of tumour when vessels in it clot.** Is the
   pressure held, or the flow?
4. **Whether clotted vessels in a tissue section lie together or scattered.** The cascade
   leaves connected runs of clotted vessels (section 5.4, the pictures); vessels that clot
   independently would be scattered. This is something a section could show.
5. **How fast a clot closes a vessel**, against how fast the flow changes (step 4).

## 10. What may and may not be said

May be said:

- In a network a clot changes the flow in other vessels. With the rule of step 2 and a fixed
  pressure difference, clots then lead to more clots without any change in tissue factor.
- In the honeycomb studied here, with shear rates as uneven as assumed before, a fixed
  pressure difference and clots that form together, 42.5% of the vessels are lost at a TF
  length of 100 um and 84.8% at 150 um (clotted, or left without flow), where vessels alone
  give 12.8% and 20.9%.
- The count of vessels alone, used in steps 3 to 6 and in the abstract, leaves this out. In
  every mean computed here it gives fewer clots than the network.
- If the flow through the network is held up as vessels are lost, part of the network
  protects itself, at the price of a higher pressure.

May not be said:

- That the vessels of a tumour form such a network, or that any percentage here is a
  prediction.
- That the count of vessels alone is a lower limit in general. With clots that form together
  it is one by construction; with clots one by one it was one in every mean and not in every
  single run (section 5.2).
- That the abstract's result is wrong. The abstract states a rule for one vessel and applies
  it to an array of vessels that do not share flow, and says so. This step shows what
  changes when they do.

**For the abstract.** Nothing changes in draft 7b. For the poster this step is the "vessel
network" that the list of open points asked for, in a first, idealised form. One sentence
that the results support: "In a honeycomb network with the same spread of shear rates, the
same rule leaves 85% of the vessels clotted or without flow once tissue factor covers 150 um
of wall, if the pressure difference across the network is fixed."

## 11. Where the project stands on the way from tissue factor to a tumour

| Link | State |
|---|---|
| Tissue factor starts clotting under flow (steps 1 and 2) | built; one fitted parameter; compared with one experiment and one published model |
| Clotting blocks the vessel (step 4) | first version, plasma only; not compared with an experiment; the arrays and the network still count the start of clotting as a blockage |
| A blocked vessel leaves tissue without oxygen (step 3) | built and checked against Krogh's cylinder |
| Tissue without oxygen dies (step 5) | first version; a published cell model; the answer is a range |
| Low oxygen raises tissue factor (step 6) | first version; the loop is closed; its strength and reach are unknown and scanned |
| A vessel network in which the flow finds other ways (this step) | first version; an idealised honeycomb; the count of vessels alone does not survive it |

Every link now exists in a first version. None of the links after step 2 has been compared
with an experiment, and the steps are not yet joined into one run: the network of this step
uses the oxygen of step 3 and the way back of step 6, not the fibrin of step 4 or the cells of
step 5.

## 12. Reproduce

    julia --project=. test/runtests.jl                    (519 tests)
    julia --project=. -t auto scripts/step7.jl            (19 checks; about 20 minutes on 4 cores; writes results/step7.txt and the pictures)
    julia --project=. -t auto scripts/step7.jl quick      (parts 1 to 5 only; seconds once the first run has saved the rule)
    julia --project=. -t auto scripts/step7.jl rule       (the factor for the width at other TF lengths; about 8 minutes)
    julia --project=. scripts/network_try.jl 125 pressure together 7     (one case of your choice, with its map)

The output of the first run of `scripts/step7.jl`, as it came out where the code was written,
is in `expected/step7.txt`.
