# HemoOS for APS 2027: the January rule taken to the scale of a tumour block

Written 29 November 2026 and the night after; parts E and F added on 2 December, after the design and
after the abstract's first version. New code: `src/stats.jl`, `src/vesselnet3d.jl`, `src/bignet.jl`,
`src/necrosis.jl`, `src/oxygen3d.jl`, `src/o2transport.jl` (part E), and a keyword (`solver`) in
`src/vesselnet.jl` whose default leaves step 7 unchanged. Scripts: `scripts/aps_cascade.jl`,
`aps_net3d.jl`, `aps_scale.jl`, `aps_necrosis.jl`, `aps_flowo2.jl` and `aps_flowo2_budget.jl` (part E),
`aps_slab3d.jl` (part F), `aps_summary.jl` (every number of the abstract's parts A-D, recomputed from
the result files) and `aps_figures.jl`. Tests: the last eleven sections of `test/runtests.jl` (162
tests; 681 in all). Nothing in this step has
been compared with an experiment on glioblastoma. Two published measurements of tumour histology are
compared with the oxygen physics, without fitting (section 6.5); both are from carcinomas, not glioma.
Section 8 says what was checked independently.

## 1. Summary

- **The goal, from the January abstract.** A rule fast enough for a digital twin of a whole
  tumour: given the wall shear rate of a vessel and the length of its wall that exposes tissue
  factor (TF), does clotting start, and does necrosis follow? The January abstract gave the first
  half for vessels counted one at a time, each with a shear rate of its own that never changes.
  Its count of the vessels that clot is called here the *January count*.
- **The question of this step.** What a twin needs after that rule, at the scale of a tumour:
  (1) which vessels are lost once clots send the blood elsewhere, and (2) which tissue then
  loses its oxygen. Each is built as a fast rule or algorithm and tested against the detailed
  model. The tolerances for the oxygen rules were set before those comparisons were run; the
  criterion for clot spread was written after a pilot run had shown the effect (section 2).
- **What was built.** Statistics for replicate draws (bootstrap and cluster-bootstrap intervals,
  paired sign-flip tests, Wilson intervals). Networks in three dimensions with 3 or 4 vessels at
  every junction. A sparse flow solver (conjugate gradients) that takes the cascade of step 7 to
  10^6 segments. Two fast rules for the tissue left without oxygen, each with one parameter set on
  a single vessel: the distance to the nearest perfused vessel, and the oxygen equations of step 3
  on cells of 20 um. The same coarse grid in three dimensions.
- **Related work.** That wall shear stress decides which vessels of a network survive, with the
  flow redistributing as they go, is old in models of vascular adaptation and of tumour vessels:
  vessels with low shear stress shrink or are pruned (Pries, Secomb and Gaehtgens, Am J Physiol
  1998, doi:10.1152/ajpheart.1998.275.2.h349; Alarcón, Byrne and Maini, J Theor Biol 2003,
  doi:10.1016/s0022-5193(03)00244-3; Owen, Alarcón, Maini and Byrne, J Math Biol 2009,
  doi:10.1007/s00285-008-0213-z, online 2008; the three DOIs, and those of Prayson, Tannock and
  Thomlinson and Gray below, matched their titles and authors in OpenAlex on 30 November 2026). What is new here is the trigger and the question: the loss is
  the start of clotting by tumour-cell TF, from a rule derived from coagulation chemistry under
  flow (step 2), and the question is how far the per-vessel count a twin would otherwise use is
  off, in vessels and in tissue.
- **What is verified.** That the pieces do what they say: 31 of 31 script checks and 681 tests
  (section 5). The first 16 draws of the new cascade script give the seven means of
  step 7 to the printed digit. The sparse solver gives the step 7 cascade exactly. The fast
  rules' single parameters agree with the one-dimensional radial solver. Independent programs
  recomputed parts A and C, the oxygen numbers, and the detailed model on 512 network cases of part D
  (section 8).
- **What it shows.**
  1. *Counting vessels one at a time underestimates the vessels a network loses; by how much depends
     on how many clot to begin with.* With 100 um of TF, 600 networks lost 44.4 +/- 20.7% of their
     vessels at a fixed pressure difference (clots together) and 22.6 +/- 9.1% at a fixed total flow
     (clots one by one), against 12.3 +/- 3.3% counted one at a time: paired differences 32.2 points
     [30.6, 33.8] and 10.4 [9.8, 11.0]. The second sign is not fixed by construction; it was positive
     in 551 of 600 networks. At the TF lengths that give glioblastoma's 10.7% of thrombosed vessels,
     the network loses 1.6-1.9 times as many vessels as counted alone. If a vessel closes only once
     its shear rate is below half its onset threshold (step 4's lower bracket), the excess at 100 um
     shrinks to 1.4-2.4 points, under the 5-point criterion. At a fixed flow the extra losses are
     mostly vessels left without flow (7.4 of the 10.4 points at 100 um; 3.0 are extra clots).
  2. *How many vessels meet at a junction changed the answer; the dimension made no detectable
     difference.* Three-dimensional networks with 3 vessels per junction against two-dimensional ones
     of the same size: 45.6 against 46.7% lost, difference -1.2 points [-3.0, 0.6] (paired on the
     same width draws). With 4 per
     junction, the excess over the January count fell from 33.3 to 13.7 points (shear rates equally
     uneven; 4.5 points with the same width spread, whose shear rates are less uneven).
  3. *At the scale of a tumour block the excess holds under a fixed flow.* Three-dimensional
     lattices of 1,332 to 1,001,275 segments (up to a block of 1.3 cm^3) lost 30.1-32.1% of their
     vessels at a fixed total flow (clots together), against 10.9-12.4% counted alone, at every size.
     At a fixed pressure difference the losses grew with the size of the block, to 99.4% at 10^6
     segments, the upper bracket. For the 10^6-segment network one flow solve took 7 s, the cascade
     1.7 min at fixed flow and 7.4 min at fixed pressure, on one processor core.
  4. *The cascade, not the January count, leaves the tissue without oxygen (all of it with the default
     oxygen values, most of it with the measured ones); a coarse oxygen grid finds it, distance alone
     does not.* In 64 networks (two dimensions, the default vessel pO2 of 60 mmHg),
     21.6 +/- 27.6% of the scored tissue was below 0.7 mmHg after the cascade at a fixed pressure, clots
     together, with 100 um of TF (median 9.1%) and 10.9 +/- 11.4% at a fixed flow, clots one by one, with 150 um,
     against almost none when the same vessels were counted alone (paired differences 21.6 points
     [15.3, 28.6] and 10.9 [8.3, 13.8]). The 20-um grid met every tolerance fixed before these
     comparisons, at both ends of its calibration's ring of cells: on the January arrays bias +0.79
     [0.67, 0.92] and -0.31 [-0.41, -0.21] (limits of agreement within -1.32 to +2.13), on the
     networks +0.53 [0.46, 0.60] and +0.04 [0.01, 0.08] (within -0.32 to +1.37); the distance rule
     failed on both (+5.51 [5.05, 5.95], limits -2.07 to +13.09; +6.55 [6.02, 7.05], limits -0.31 to
     +13.41). With the oxygen values measured in a tumour (26 mmHg at the
     vessel wall, 10.7 mmHg/s; added after the design): with every segment open the detailed model
     finds no anoxic tissue in any of the 64 networks, where the distance rule calls 11.0% anoxic;
     after the cascade 38.3% (fixed pressure, clots together, 100 um) and 30.6% (fixed flow, one by
     one, 150 um) are anoxic against 4.6% and 10.0% counted alone, higher in all 64 networks; the
     20-um grid again meets every tolerance at both ends of its ring, with Dice read as the mean over
     the cases (bias +1.73 and -0.72 on the networks, +1.10 and -1.81 on the arrays), and the distance
     rule fails again (+8.89 and +2.76). Read by draw, the Dice criterion is missed once: one of the
     64 network draws has a mean Dice of 0.792 at the top of the ring (section 6.4). In three
     dimensions, with every segment open and the measured oxygen values, the distance rule called 9.4%
     of the tissue anoxic where the 3-D grid found none.
  5. *With oxygen values measured in tumours, and without fitting, the oxygen physics is consistent
     with two histological measurements (a weak test)*: tissue above 0.7 mmHg out to 86.9 um from a single vessel (mouse mammary carcinoma:
     85-90 um), and cords fed from their surface that first become anoxic at a radius of 155-171 um
     with an oxygenated rim of 105-119 um (human bronchial carcinoma: 140-190 um and about 100 um).
     The ratio of rim to critical radius is 0.68-0.75 (the distance rule gives 1 by its form), but
     any model with diffusion and consumption passes that test. These comparisons have little power:
     over the measured ranges of the two oxygen values the single-vessel radius spans 49-119 um, and
     the cords agree only for a surface pO2 of 20-26 mmHg, which was not measured (section 6.5).
  6. *With the oxygen carried by the blood (part E, added after the design), more tissue is anoxic
     after the cascade, and the networks' oxygen budget sets how much more.* With human blood entering at 60 mmHg
     (part D's wall value, not a measurement), 34.7 +/- 26.8% of the scored tissue in the 64 networks
     was anoxic after the cascade at fixed pressure (TF 100 um) and 22.0 +/- 13.0% at fixed flow (TF
     150 um), against 0% for the January count with fixed walls (it was not run with blood-borne
     oxygen); 2.1% with every segment open. That is 13.1 [11.3, 14.7]
     and 11.1 [10.1, 12.0] points more than with fixed walls at 60 mmHg, a direction the construction
     fixes, and after the cascade uniform walls at the network's mean vessel pO2 (22-28 mmHg) give 89-95% of that excess, the rest coming from where the low-pO2 vessels sit. The shares hold for these networks only: their perfusion is 3.1 mL/100 mL/min
     (about a tenth of PET values in viable glioma), the blood brings 0.60 of what the 150-um slab would
     use at its full rate, and with the flows raised to glioma's perfusion (9-14 times, the clots kept)
     the excess falls to 2.1 and 1.7 points; the shares also move with the slab, the same knob (a slab of 100 to 200 um: 0.1 to 11.4% with every segment open, 27 to 39% and 20 to 26% after the cascade) and the haematocrit (0.20:
     41-65%) far more than with the inflow pO2 above 60 mmHg. The 20-um grid run with the same blood met
     part D's tolerances (bias +0.70 [0.62, 0.78]; with rat values entering at 35 and 50 mmHg, -0.67 and
     -0.35); the distance rule did not (-4.68 [-5.32, -4.06]; -22.1 and -7.7 with the rat values), its
     error negative here only because its reach was set for 60-mmHg walls (section 6.6). Convective oxygen transport in tumour networks is established
     physics (section 6.6); what is added is its meeting with the clot cascades.
  7. *In a 3-D slab (part F, added after the design), the fast rules behave much as in two
     dimensions, with one narrow miss.* With the 2-D networks of part D lying flat in a slab 140 um
     thick, every segment a cylinder (16 draws, fixed walls), the 20-um grid met part D's tolerances
     against the 3-D oxygen with the default values at both ends of its ring (bias -0.33 and -0.84) and
     with the rat-carcinoma values at the bottom of its ring (-0.58), but not at the top (-2.46 [-2.65,
     -2.26], just outside the bias tolerance of 2); the distance rule failed with both (+5.09 and +10.27),
     and with the rat values and every segment open it called 16.9% anoxic where the reference found
     none. The slab leaves 0.7-1.8 points less tissue anoxic than part D's discs on the same draws.
- **What is not known.** How the vessels of a glioblastoma are joined, what drives the flow through
  a piece of it, how fast a clot closes a vessel against how fast the flow changes, and the oxygen
  values of glioblastoma itself. Every percentage of vessels lost is for idealised lattices and is a
  scan, not a prediction. The fast necrosis rules are tested against the detailed model in two dimensions and in a slab with
  the networks lying flat (part F), not in networks that branch in three dimensions; and the oxygen
  budget of real glioma vessels (their perfusion and the depth of tissue each feeds), which sets part
  E's numbers, is not modelled from data.

## 2. The question, the criteria, what was known when they were written, and what changed

Four designs for this work were written by separate agents (twin-first, validation-first,
mechanism-first, rigor-first) and scored by four judges (a physiologist, a modelling methodologist,
a digital-twin engineer and a feasibility reviewer). Every judge ranked the rigor-first design first
(52, 53.5, 54 and 56 points against 45, 47.5, 51 and 51 for twin-first). The twin-first backbone had
been chosen before any ranking, at about 20:58 UTC on the author's direction (the January abstract's
idea taken to the extreme), and the twin-first design was saved at 21:15 UTC on 29 November 2026
(`refs/aps_design.json`, unchanged). The plan followed after the judges (about 22:20 UTC) kept that
design's question and took the rigor-first design's discipline for what may be claimed. The first
runs of parts B, C and D had started before that plan, between about 20:55 and 21:40 UTC (part B's
before the design was saved).
Several analyses here were added afterwards on the judges' advice: the comparison of the clotted
segments alone with the January count (the split of the lost segments into clotted and left without
flow was in the design), the comparison at TF lengths matched to glioblastoma histology,
the arrays with the measured oxygen values, and the lower bracket of step 4 set beside the main
result. How much of each result was known when its criterion was written:

- *H1 was not a blind prediction.* The designers were given a pilot run of 200 draws (the first set of
  part A), with both drives at 100 and 150 um: vessels alone / fixed pressure / fixed flow one by one,
  12.2 / 44.2 / 22.8% at 100 um and 20.1 / 90.6 / 39.0% at 150 um, and the paired difference at fixed
  pressure, 32.0 points [29.2, 34.9]. The 600-draw run of part A finished at 20:48 UTC, before the
  design was saved. H1 states, with a criterion of 5 points, what the pilot had shown; the 600 draws
  (400 of them new) give the same. This is a re-analysis with a stated criterion, not a prospective
  test.
- *H2 was tested after it was written.* The form-test ratios and the single-vessel radius with the
  measured values were first computed with the package's Michaelis-Menten solvers at about 21:19 UTC,
  after the design was saved; a zero-order estimate of that radius (75 um around a 10-um vessel, a
  scratch calculation at about 20:24 UTC, not in the package) and the design agent's own ratio estimates
  (0.67-0.70) came before it. The comparisons of the fast rules with the detailed model on arrays and networks ran from
  about 21:30 UTC. The designers had rough estimates that pointed the same way (below), so H2 too was
  expected rather than discovered.

**H1 (clot spread).** A clot lowers the wall shear rate of the vessels that share its flow, so the
January count underestimates the vessels a perfused network loses by more than 5 percentage points
at TF lengths of 100 to 150 um, under a fixed pressure difference with clots together and under a
fixed total flow with clots one by one, where the sign is not fixed by construction. Outcome: the
paired difference, network minus January count, on the same 600 draws of the vessel widths. The
January count is an adequate shortcut only if the difference is within 5 points.

**H2 (does necrosis follow).** Oxygen converges into tissue that perfused vessels surround, so a
rule based only on the distance to the nearest perfused vessel, with one parameter set on a single
vessel, overestimates the anoxic tissue against the detailed model on vessel arrays and on networks
after the cascade, and by its form gives a rim-to-critical-radius ratio of 1.0 where human tumour
cords show about 0.6. A 20-um oxygen grid with one parameter set the same way stays inside all
tolerances. A rule is adequate only if all of these hold on both arrays and networks:

| Criterion | Tolerance |
|---|---|
| bias (mean of rule minus detailed model, % of the scored tissue) | within +/-2 points |
| 95% limits of agreement (bias +/- 1.96 SD of single cases) | both within +/-5 points |
| cases within 5 points | at least 90% |
| Dice overlap of the anoxic maps, cases where the detailed model has 5% or more | at least 0.8 (the design: "in draws whose detailed share is >= 5%"; applied here to the mean over those cases, with the lowest case and the lowest mean of a draw given beside it, section 6.4) |

**The form test (Thomlinson and Gray).** A form agrees if the ratio of the oxygenated rim of a large
cord to the critical cord radius lies in 0.40-0.80 at every surface pO2.

**What the design was told beforehand.** The design was written with estimates in hand (pure-Python
calculations of the design agent, not HemoOS runs, not reviewed): a ratio of 0.67-0.70 for the
oxygen label, and a distance rule that puts 4-8 points more tissue below 0.7 mmHg than the step 3
array means. H2 was therefore expected, not discovered. The tolerances were not changed after any
run, but two are read differently from the design's wording: where the design wrote "draws" for the
share within 5 points and for Dice, the verdicts take them over cases (Dice as the mean over the
cases with 5% or more); the readings by draw are printed beside them (section 6.4).

**What changed from the design, and why.**

- The design said the tolerances would be copied into these notes before any run. They were fixed
  in the saved design instead; these notes were written afterwards.
- The detailed references of H2: the design named the 2-um oxygen label and the cell models C and A
  of step 5 on arrays and networks. The cells were compared on the arrays only (the existing day-10
  runs of step 5, 140 and 240 um); on the networks only the oxygen label was used. This is close to
  the design's fallback for late cell runs, without its new cell runs at 140 and 220 um.
- The coarse grid was run at 20 um only (the design also named 10 um).
- The form test used the one-dimensional oxygen solver for the detailed model and the distance rule
  by its form; the coarse grid and the cells were not put on the cords. The design's calibration
  variant (P0 and M0 set to give a critical radius of 169 um) was not run; instead the oxygen
  values measured in a tumour were used without any fitting (section 6.5).
- Timing: one run per size (three draws for the smaller sizes), not the median of five repeats.
- The tumour-scale networks reached 10^6 segments, not 10^7.
- The lower bracket of step 4 (a segment lost only below half its threshold) was run as planned
  (part A, part 7) and is reported beside the main result (section 6.1).
- *Tannock.* The design's test put the cell models of step 5 around one vessel at a wall pO2 of 60
  and 40 mmHg and a consumption of 7.0 and 28.6 mmHg/s (the U251 rate of Griguer et al. at the
  model's cell density), with agreement at 60-120 um. It was not run. In its place the oxygen label
  was computed around one vessel with the values measured by Dewhirst et al. (26 mmHg, 10.7 mmHg/s),
  without fitting. That pair's agreement with Tannock's radius had already been seen in a scratch
  calculation (zero-order, about 20:24 UTC, before the design), so this comparison was not blind. At
  the design's four cases the label gives 121.9 um (40 mmHg, 7.0 mmHg/s) and 143.1 um (60 mmHg,
  7.0 mmHg/s), outside 60-120 um, and 70.3 um (40 mmHg, 28.6 mmHg/s) and 81.6 um (60 mmHg, 28.6 mmHg/s,
  the U251 rate), inside; at the U251 rate and 26 mmHg it gives 59.9 um, just outside.
- *Prayson.* The design's test asked which TF lengths are admissible (the mean share of segments that
  clotted while blood flowed, in tissue the rule calls living, within a factor of 2 of 10.7%, and at
  least 80% of draws within 1.1-42.9%). On a judge's advice after the runs, the TF length at which the
  mean clotted share equals 10.7% is reported, with the losses at that length (section 6.1); after
  the review the design's own criterion is printed too, applied to all scored segments (part A has
  no oxygen, so "in tissue the rule calls living" cannot be applied). The crossing is read on TF
  lengths 1 um apart from 50 to 100 um (part A, part 8), added after the recomputation of part A
  showed that straight lines between the lengths 25 um apart misplaced it.
- *The network test set.* The design's test of the fast rules on networks was the networks after the
  cascade at fixed pressure with 75, 100 and 125 um of TF and at fixed flow, clots one by one, with
  150 um, on cells of 2 um. The first runs left out the fixed-flow case and pooled the January
  count's cases with the cascade's; after the review the fixed-flow case was run and the verdict is on
  the design's set (256 cases), with the January count's cases reported apart, as a secondary set.
  The detailed model on the networks ran on cells of 4 um, not 2 um; 16 of the networks were also
  run on cells of 2 um as a check (section 6.4).
- *The coarse grid's calibration* fixes a ring of cells, not a pressure (section 3.4); the design did
  not say which pressure within the ring to use. After the review the grid is judged at both ends of
  its ring, and its H2 verdict requires the tolerances at both.
- *Holm.* The design asked for Holm's correction across the p values quoted; the first runs gave
  none. Part A now prints Holm-adjusted p values over each part's p values, and the summary over the
  two quoted for H1. The pairing of the 3-D and 2-D lattices on the same width draws (section 6.2) was
  also found by the review.
- *Agreement of the three sets of draws.* The design's wording was "within 2 points"; the script
  checked 3.5 standard errors. Both are printed: the largest difference is 2.04 points (TF 150 um,
  fixed flow, one by one), so the design's wording is narrowly not met.
- *Random cuts.* The design named diamonds of 576 and 1,536 segments with 1,000 orders each, against
  the bond-percolation point; part B first ran one diamond of 612 segments with 200 orders and no
  criterion. After the review it runs diamonds of 612 to 23,200 segments with 1,000 orders each.
- *Part C.* The first run of `aps_scale.jl` had only the fixed-pressure cascade. After it showed losses
  growing with size to 99.4%, the fixed-flow cascade (clots together) and the coarse grid in three
  dimensions were added, and the script was run again (section 6.3).
- *The measured oxygen values* (`aps_necrosis.jl measured`) were added after the design, on the
  arrays first and, after the judges' reviews, on the networks too, and judged by its tolerances.
- *Not run, although the design named them.* The hypoxia profile against the glioma-xenograft marker
  data (the share below 10 mmHg in 50-um bins of distance to the nearest perfused vessel, against
  Rijken et al. 2000; the design's only test against glioma data, with a criterion fixed before
  running). The rule table against the step 2 PDE at 10 held-out (L, d) pairs (|rule - PDE| <= 5%).
  The death clock against the cell model's time course. The scattered-losses control (the cascade's
  number of losses placed at random, flow recomputed) and the perfused-against-open control. The
  controls L0 = 0, unturned three-dimensional chains and uniform widths. The cost of the detailed
  oxygen model and of the cell model, and the extrapolated whole-tumour cost of the detailed model
  (part C times only the flow solve, the cascade and the fast maps). CG against the dense solver on
  all 600 draws x 3 TF lengths x 2 drives and on 200 draws of a 1,184-segment three-dimensional network
  (the tests compare them on 24 draws, section 5). The numerical controls dt 300 against 900 s and an
  oxygen tolerance of 1e-4 against 1e-6, and "none below 7 mmHg" with every vessel open (the all-open
  check here is at 0.7 mmHg). The coarse grid at 10 um (above). The design's fallback put the
  rule-vs-PDE checks second in its cut order; the others were left out for time without a decision
  recorded at the time.

## 3. The model and the code

### 3.1 Networks (`src/vesselnet.jl`, `src/vesselnet3d.jl`)

All networks are lattices of straight segments with Poiseuille flow in each (conductance
proportional to d^4 / length), the vessel widths drawn log-normal with a coefficient of variation
(CV) of 0.3 around widths that follow Murray's law at the junctions, and a pressure difference set
so that the mean wall shear rate of the scored segments is 77 s^-1, as in the January arrays.

- *The honeycomb of step 7*: 167 segments, 79 scored inner segments, every segment 200 um long,
  inlets on one side and outlets on the other, and side edges with no flow across them (not periodic;
  the result files call this "sides open"). Every vessel divides in two and joins a
  neighbour again (3 segments per junction).
- *The same honeycomb, periodic across* (`chain_lattice_network` without turns): 592 segments.
- *A three-dimensional lattice with 3 segments per junction* (`chain_lattice_network`): chains of
  junctions whose stems alternate between two directions. The pattern splits the lattice into two
  interleaved networks that never meet; only the one that holds the first node is kept (found by
  a test of connectedness).
- *A diamond lattice* (`diamond_network`): 4 segments per junction, 612 segments. With the same width
  spread its shear rates are less uneven (CV 0.58 against 0.67); a width CV of 0.38 matches them.
- *Random cuts* (`random_cut_share`): segments taken out at random until no way through is left; the
  share out at that moment, for this network (it depends on the network's shape and its inlets and
  outlets, so only networks of the same shape compare; the bulk bond-percolation point of an endless
  lattice is a different number).

### 3.2 Flow at tumour scale (`src/bignet.jl`)

`network_flow_cg` solves the same equations as `network_flow` (step 7) by conjugate gradients with
a Jacobi preconditioner, on the weighted graph Laplacian stored as compressed rows, to a relative
residual of 1e-12, from the last pressure field when one is given. `clot_cascade` takes
`solver = :cg`; the default (`:direct`) is unchanged. In the one-by-one order, segments whose shear
rate is below the "no flow" level now count as zero when the next clot is chosen, so that ties are
broken the same way by both solvers (step 7's output is identical before and after: checked). The
largest imbalance at an inner node, over all the networks of a run, is printed and checked below 1e-6
of the largest segment flow. The iteration stops on the residual it updates; the true residual is
then computed from the pressures, and the iteration restarts if it is above the tolerance (added
after the review, section 8).

### 3.3 The cascade (step 7, unchanged)

The rule of step 2 is asked of every segment (threshold shear rate for its width and TF length,
read from `results/step7_rule.csv`); the segments below it clot; the flow is computed again; and so
on until nothing clots. *Lost* means clotted, or left without any flow and counted as clotted.
Drives: fixed pressure difference (all of the drop across the network), half the drop upstream, or
fixed total flow. Order: clots together (every segment below its threshold in a round) or one by one
(the lowest relative to its threshold first). The January count is the set below threshold before
any clot, with the flow never recomputed.

### 3.4 Oxygen, the detailed model and the fast rules (`src/necrosis.jl`, `src/oxygen3d.jl`)

- *The detailed model* is the oxygen of step 3: steady diffusion with Michaelis-Menten consumption on
  square cells of 2 um (arrays) or 4 um (networks), every perfused vessel a disc of radius 10 um held
  at the blood's pO2, clotted vessels consuming nothing and supplying nothing, no flux across the
  edges. *Anoxic* is below 0.7 mmHg, the "necrotic" label of step 3.
- *The distance rule* calls a cell anoxic when its centre is farther than a reach R from the centre
  of every perfused vessel. R is the distance at which the detailed model around one vessel falls
  below 0.7 mmHg, averaged over 16 placements of the vessel within a cell (a vessel's lumen on coarse
  cells depends on where it sits): 145.1 um on cells of 2 um, 144.6 um on cells of 4 um (the
  one-dimensional radial solver gives 144.6 um). A first version placed the vessel on a grid node,
  which on cells of 4 um gives the smallest lumen a 10-um vessel can have and a reach of 142.3 um
  (found by the review, section 8).
- *The coarse grid* solves the same equations on cells of 20 um, every perfused vessel the cell that
  holds its centre, held at an effective pO2. One vessel's coarse map changes only when a whole ring
  of cells crosses 0.7 mmHg, so the effective pO2 is set by the ring of cells whose oxygenated area
  is nearest that of one vessel in the one-dimensional radial solver (pi R^2, R where the radial
  solver falls below 0.7 mmHg), at the smallest pressure that gives that ring: 61.44 mmHg in two
  dimensions and 61.47 mmHg in three (161 cells against a target of 164.3; blood 60 mmHg), and
  26.79 and 26.82 mmHg with the measured values (61 cells against 60.6). One vessel's map stays the
  same up to the pressure at which the next ring is added (64.28 and 64.32 mmHg; 29.86 and
  29.91 mmHg with the measured values), but where the fields of several vessels overlap, the results
  still move within that range, so every comparison is also run at the top of the ring (section
  6.4). In three dimensions every perfused segment is the line of cubic cells it crosses, held at the
  three-dimensional value (set on one straight vessel). Two earlier versions were changed after the
  review (section 8): the first matched the anoxic area within two discs of slightly different size
  (64.76 mmHg); the second matched the oxygenated area of the detailed model on cells of 2 um and took
  the first ring at or above it, which gave 64.28 mmHg, but with the measured values 29.86 mmHg, a
  ring 13% above its target where one 0.4% below existed, while the three-dimensional grid, set
  against the radial solver, took 26.82 mmHg. The calibration is for segments along the axes, as in
  every lattice used with it here. The solver is red-black over-relaxation with each cell's equation solved exactly, so
  that the pO2 never goes negative; the three-dimensional version runs layer by layer on all threads,
  and the field does not depend on their number (the review ran a serial copy with the layers in a
  random order and got the same field bit for bit; part C itself ran on one thread).
- *The vessel arrays* are those of the January abstract: vessels on a hexagonal pattern, 140 to 240 um
  apart (61 vessels at 140 um, 37 at 180 to 240 um), the same 16 draws of the shear rates (log-normal,
  mean 77 s^-1, CV 0.7), the central 19 vessels scored, with 250, 350 or 500 um of TF on every
  vessel and each vessel deciding alone whether it clots.
- *Networks for the oxygen* ("crossing-disc layout"). The two-dimensional oxygen model cannot hold a
  segment that lies in the plane, so every segment of a honeycomb (150 um long; 8 by 14 hexagons)
  is drawn as a vessel crossing the slice at its midpoint. The scored tissue is the tissue whose
  nearest midpoint belongs to an inner segment. This is a construct: it keeps the network's pattern
  of lost and perfused vessels and gives the oxygen model one vessel per segment.
- *Tumour histology* (section 6.5): the radial solver around one vessel of radius 9.5 um, and a cord
  of tumour fed from its surface at a pO2 P0 (`cord_rim`): the critical radius is the smallest cord
  whose axis falls below 0.7 mmHg, the rim is the oxygenated depth of a cord 600 um in radius.

### 3.5 Statistics (`src/stats.jl`)

The unit of replication is one draw: one set of vessel widths, or one set of shear rates for the
arrays. Segments and cells of one draw are never resampled. Per condition: n, mean +/- SD between
draws, 95% percentile bootstrap interval of the mean (10,000 resamples unless said otherwise: 100,000
in the paired comparisons of part A, 2,000 for the TF lengths matched to histology; fixed seeds and the
package's own random generator, so that every interval reproduces on any machine), median and
quartiles. Where a script and `aps_summary.jl` both give an interval, these notes quote the summary.
Conditions on the same draws are compared in pairs: mean difference with its bootstrap interval,
the number of draws higher, lower and equal, and a two-sided sign-flip permutation p value where
the sign can go either way (exact for n <= 16). Different networks have different draws; their
means are compared with a bootstrap interval of the difference (`bootstrap_diff_ci`). Shares of
draws (a way through left) get Wilson intervals. Where one draw gives several cases (the arrays: 4
spacings x 3 TF lengths of the same 16 shear draws; the networks: 4 cascade cases of the same 64
width draws, 8 with the January count's cases), the intervals of the bias resample whole draws (a cluster bootstrap);
the limits of agreement describe single cases. Sample sizes: 600 draws for the honeycomb (3 sets of
200 from separate seeds, which are checked against each other), 200 per network in part B, 64 for
the networks of the necrosis test and 16 for the arrays (fixed by the January abstract).

## 4. Parameters and where they come from

| Quantity | Value | Source |
|---|---|---|
| Clotting threshold (20-um vessel) | 5.3, 10.2, 19.4, 37.0, 71.7, 140.1 s^-1 at 25, 50, 100, 200, 400, 800 um of TF; narrower vessels higher | step 2 (one fitted parameter), `results/step7_rule.csv` |
| Mean wall shear rate | 77 s^-1 | the January arrays |
| Vessel widths | 20-um stems, Murray's law at junctions, log-normal CV 0.3 (diamond also 0.38) | choice (step 7) |
| Segment length | 200 um (parts A, B), 150 um (necrosis networks), 100 um (tumour scale) | choice; the flow and the cascade do not depend on it, the oxygen does |
| Blood pO2 at the vessel wall | 60 mmHg (default); 26 mmHg (measured) | step 3 (Martinez-Gonzalez 2012); Dewhirst 1992, tumour periphery, rat mammary carcinoma |
| O2 consumption | 7.0 mmHg/s (default); 10.7 mmHg/s (measured; range 5.8-15.6) | step 3; Dewhirst 1994, rat mammary carcinoma (our conversion of 1.52 +/- 0.51 cm^3 O2/100 g/min) |
| O2 diffusion, solubility, half-saturation | 1.75e-9 m^2/s, 1.06e-3 mol m^-3 mmHg^-1, 2.5 mmHg | step 3 |
| Anoxic | below 0.7 mmHg | step 3 |
| Distance rule reach | 145.1 um (2-um cells), 144.6 um (4-um cells); about 88 um with the measured values | set on one vessel, mean of 16 placements |
| Coarse grid effective pO2 | 61.44 mmHg (2-D), 61.47 mmHg (3-D); 26.79 (2-D) and 26.82 mmHg (3-D) with the measured values; one vessel's map the same up to 64.28/64.32 and 29.86/29.91 mmHg; 20-um cells | set on one vessel: the ring of cells nearest the radial solver's oxygenated area |

Measured values: the perivascular pO2 next to flowing tumour vessels was 26 +/- 5 mmHg at the
tumour periphery and 12 +/- 3 mmHg next to central vessels (Dewhirst MW et al., Radiat Res
1992;130:171-182); the local consumption deduced from pO2 profiles between mapped vessels was 0.83
to 2.22 cm^3 O2/100 g/min (Dewhirst MW et al., Cancer Res 1994;54:3333-3336). Both are from the same
rat mammary carcinoma in a window chamber, read from the PubMed abstracts. The default blood pO2 of
60 mmHg is 2-5 times what was measured next to flowing tumour vessels.

## 5. Checks

**Tests** (`test/runtests.jl`, 681 in 66 sections, 162 of them new, all passing):

- statistics: quantiles, summaries, bootstrap and difference intervals, the exact sign-flip p, the
  Wilson interval and Holm's adjustment against hand calculations;
- three-dimensional networks: 3 or 4 segments at every inner junction, one connected piece, a lattice
  without edges has one shear rate everywhere, what flows into every inner node flows out, a way
  through, the share of random cuts;
- the conjugate-gradient flow against the direct solver (pressures, flows, with and without a warm
  start), and the cascade with either solver giving the same blocked sets, rounds and order on 24
  draws; the same cascade with segments 150 or 200 um long;
- the distance transform against brute force in two and three dimensions; each fast rule's single
  parameter against the radial solver; the coarse grid's calibration takes the ring of cells nearest
  its target (on a toy area with one ring per unit, and with the measured oxygen values); the cord
  against the zero-order theory; the three-dimensional coarse grid against the two-dimensional one for
  parallel straight vessels;
- blood-borne oxygen (part E, 19 tests): the content curve and its inverse; walls of their own giving
  `oxygen_field` exactly when all are equal; flows mixing at a node; a loss larger than the blood brings
  capped; a chain of five segments, each in its own square of tissue with zero-order use, against the
  exact fall of content; the same chain with the blood running out within the third segment, giving
  exactly 1, 1, 0.5, 0 and 0 squares' worth (the physics review's check); a flow a million times faster
  giving fixed walls; perfused segments without blood refused.

**Script checks** (31, all passing):

| Script | Checks |
|---|---|
| `aps_cascade.jl` (7) | the first 16 draws give the seven step 7 means to the printed digit; at 100 um the network loses more than twice the January count; at fixed flow one by one the paired interval is above zero; the three sets of 200 draws agree (largest difference 2.54 standard errors, 3.5 allowed for 27 comparisons; in points 2.04, the design's "within 2 points" narrowly not met, printed beside it); losses at 150 um grow with the size of the honeycomb while the January count stays within 2 points; random cuts take the way through at 30-40%; the TF lengths 1 um apart give part 2's cascades again at 50, 75 and 100 um, draw by draw |
| `aps_net3d.jl` (3) | conservation at every inner node of every draw to 9 digits; the diamond's widths give a shear spread within 0.03 of the periodic honeycomb's; the step 7 honeycomb gives part A's first set |
| `aps_scale.jl` (4) | conservation below 1e-6 of the largest segment flow in every network; at fixed flow, and at fixed pressure, every network loses more than the January count; on the coarse grid the tissue without oxygen after the cascade is never less than the January count's |
| `aps_necrosis.jl` (4) | the distance rule's reach agrees with the radial solver within 4 um on both grids; with every segment open the detailed model leaves under 0.5% of the scored network tissue anoxic; the detailed model on cells of 4 um is within 1 point of cells of 2 um in each of 16 networks; every cord's rim is narrower than its critical radius |
| `aps_necrosis.jl measured` (2) | the same reach check and the same check of the grid, with the measured oxygen values |
| `aps_flowo2.jl` (8; part E) | every coupled solution converged, the full model and the 20-um grid (tissue to 1e-6 mmHg a sweep, walls to 0.01 mmHg), and those of the sensitivity runs; the oxygen entering minus leaving equals what the segments gave, to 1e-9 of the inflow; the tissue took no more than the blood brought (largest shortfall 0.002% of its use); what the segments gave equals what the tissue used, to 1e-4; every wall within 0.05 mmHg of its blood; the fixed-wall shares computed here are part D's to the last digit (20 cases; the other 180 read from part D's file); the 20-um twin with a very fast flow gives part D's 20-um grid |
| `aps_flowo2_budget.jl` (2; part E) | every coupled solution of the depth and perfusion runs converged; at fixed flow the total blood flow after the cascade is the open network's |
| `aps_slab3d.jl` (1; part F) | every 3-D solution converged (the 4-um reference to 1e-6 mmHg a sweep, the 20-um grid to 1e-7) |

The script checks are tests of the machinery, not of the hypotheses; the criteria of section 2 are
applied in `scripts/aps_summary.jl`.

## 6. Results

### 6.1 Clot spread in the honeycomb (part A; 600 draws)

Segments lost in the end, % of the 79 scored segments, mean +/- SD between draws [95% bootstrap
interval of the mean]:

| TF | January count | fixed pressure, together | fixed pressure, one by one | half upstream, together | fixed flow, together | fixed flow, one by one |
|---|---|---|---|---|---|---|
| 75 um | 8.6 +/- 3.0 | 20.7 +/- 11.9 | 17.7 +/- 10.3 | 18.0 +/- 9.3 | 16.6 +/- 8.1 | 13.8 +/- 6.6 |
| 100 um | 12.3 +/- 3.3 [12.0, 12.5] | 44.4 +/- 20.7 [42.8, 46.1] | 36.2 +/- 17.8 | 34.6 +/- 13.8 | 28.4 +/- 10.1 | 22.6 +/- 9.1 [21.9, 23.4] |
| 125 um | 16.2 +/- 3.7 | 70.7 +/- 21.8 | 58.3 +/- 21.7 | 51.4 +/- 17.0 | 40.7 +/- 12.4 | 31.0 +/- 10.7 |
| 150 um | 20.4 +/- 3.9 [20.1, 20.7] | 89.7 +/- 14.1 [88.6, 90.8] | 79.3 +/- 18.7 | 68.6 +/- 16.7 | 52.3 +/- 13.6 | 38.8 +/- 11.3 [37.9, 39.7] |
| 200 um | 29.6 +/- 4.1 | 98.9 +/- 4.5 | 96.4 +/- 8.0 | 89.9 +/- 11.5 | 75.5 +/- 15.7 | 51.5 +/- 11.6 |

Paired on the same draws, network minus January count: at 100 um, 32.2 points [30.6, 33.8] at
fixed pressure (higher in 596 of 600 draws, equal in 4; it cannot be lower) and 10.4 points
[9.8, 11.0] at fixed flow one by one (higher in 551, lower in 27, equal in 22; sign-flip p < 0.0001,
also after Holm's adjustment over the two quoted);
at 150 um, 69.3 [68.2, 70.4] and 18.4 [17.6, 19.2]. **H1 holds** under both drives at both TF
lengths: the lower end of every interval is above 5 points.

- *What the lost segments are* (fixed pressure, together, 100 um): 12.3% below threshold at first,
  15.5% clotted later while blood still flowed, 16.7% left without flow. At 150 um: 20.4 / 26.1 /
  43.2%.
- *A way through.* At 150 um, 47.5% [43.5, 51.5] of the networks at fixed pressure still had a way
  from the inlets to the outlets, against 98.8% [97.6, 99.4] counted one at a time; at fixed flow
  one by one, all of them (by construction the flow must get through).
- *The price of a fixed flow* is pressure: at 100 um the pressure difference across the network ends
  1.23 times its start (median 1.21; largest 2.1), at 150 um 1.52 times.
- *The three sets of 200 draws agree*: no two set means differ by more than 2.54 standard errors (27
  comparisons; 3.5 was allowed). In points the largest difference is 2.04 (TF 150 um, fixed flow, one
  by one: 39.0 / 39.7 / 37.6%), narrowly outside the design's wording, "within 2 points".
- *Size.* At fixed pressure the losses grow with the size of the honeycomb (100 um: 40.2, 44.2,
  49.2, 53.8% for 89, 167, 358 and 670 segments; 150 um: 80.7 to 98.6%), while the January count
  stays at 12.0-12.2% and 20.1-20.5%.
- *Random cuts* take the last way through at 34.4-34.6% of the segments (167 to 2,684 segments;
  the bulk bond-percolation point of an endless honeycomb is 34.7%). The cascade's lost segments are
  not a random set; how they are arranged was not measured, and a control with the same number of
  losses placed at random was not run.
- *Lost is not clotted.* At a fixed total flow with clots one by one, the extra losses are mostly
  segments left without flow. At 100 um, 15.2% of the scored segments clotted and 7.4% were left
  without flow; clotted minus the January count is +3.0 points [2.7, 3.3] (higher in 446 draws, lower
  in 86, equal in 68). At 250 um it is -11.1 [-11.5, -10.8]: fewer segments clot than counted alone,
  because the open ones carry more of the flow. At fixed pressure (clots together): 27.8% clotted,
  16.7% without flow, clotted minus January +15.5 [14.8, 16.2]. So the quantity that grows most is the
  share of vessels without blood, which is what the oxygen depends on: of the 10.4-point excess at a
  fixed flow at 100 um, 7.4 points are segments left without flow and 3.0 are extra clots (at 150 um
  17.0 and 1.4); "lost" is the measure, not "more clots". (In results/aps_cascade.csv, first_pct in the one-by-one modes is
  the share below threshold at the start, not the share that clotted; clotted = blocked - no_flow,
  computed on whole segment counts: a difference of two rounded percentages is not exactly zero when
  the counts are equal.)
- *The lower bracket of step 4* (`aps_cascade.jl` part 7, the same 600 draws): a segment is lost only
  once its shear rate is below half its threshold. At 100 um: 7.4 +/- 4.6% at fixed pressure and
  6.4 +/- 3.7% at fixed flow one by one, against 5.0 +/- 2.4% alone; paired differences +2.4 [2.2, 2.7]
  and +1.4 [1.2, 1.6] points. At 150 um: 18.0 and 12.6 against 8.1%; +9.9 [9.2, 10.7] and +4.5
  [4.1, 4.9] (the summary's intervals; part A prints [4.1, 5.0] for the second, from its own seed
  and 100,000 resamples). Under this bracket H1's 5-point criterion fails at 100 um under both drives and at
  150 um under a fixed flow. The network still loses more in every condition, but where few vessels
  clot to begin with, the excess is small. H1 as stated rests on "clotting onset closes the vessel",
  the assumption of the January abstract and of step 7.
- *Anchored to glioblastoma histology* (a calibration, not a validation). In 66 of 96 resected
  glioblastomas with thrombi, a mean of 10.7% of the vessels carried one (range 1.1-42.9%, counted in
  non-necrotic areas; Prayson NF, Angelov L, Prayson RA, Ann Diagn Pathol 2009;13:291-296,
  doi:10.1016/j.anndiagpath.2009.05.002, read from the PubMed abstract). The model's share of segments
  that clotted reaches 10.7% at 90.0 um [88.4, 91.9] of TF counted alone, at 74.8 um [73.0, 76.9] in
  the network at fixed flow one by one, and at 61.6 um [60.5, 62.7] at fixed pressure (read on TF
  lengths 1 um apart, part A's part 8). At those lengths the network loses 13.8% (fixed flow) and
  12.8% (fixed pressure) of its vessels, against 8.6% and 6.9% counted alone at the same length: 1.61
  [1.56, 1.66] and 1.86 [1.81, 1.92] times as many. (The first version read the crossings on straight
  lines between part A's lengths, 25 um apart, which put the fixed-pressure crossing at 59.9 um and
  its ratio at 1.98; found by the recomputation, section 8.) The design's own criterion (a TF length
  is admissible if the mean share is within a factor of 2 of 10.7% and at least 80% of the draws lie
  in 1.1-42.9%), applied to all scored segments, admits 50-150 um counted alone, 50-125 um for the
  network's clotted share at fixed flow and 50-86 um at fixed pressure, and 50-96 um for the vessels
  lost at fixed flow (among the lengths run, which start at 50 um in that range).
  Biases: the histology counts non-necrotic areas of tumours that had thrombi, in two-dimensional
  sections, and thrombi can lyse; the model counts the onset of clotting as a thrombus. The 350 um of
  the January abstract clots about half of the vessels counted alone (56.9% here), more than the
  highest share found in any of those tumours (42.9%).
- *The step 7 reviewer's own draws.* The reviewer of step 7, with its own program and 200 draws of
  its own, found 41.2 +/- 1.2, 68.0 +/- 1.4 and 86.7 +/- 1.1% lost at 100, 125 and 150 um (fixed
  pressure, together). Part A's 600 draws give 44.4, 70.7 and 89.7%: 2.7-3.2 points higher, 1.6-2.4
  standard errors of the difference (taking the reviewer's +/- as standard errors). Its draws were
  made from the description in the step 7 notes, not from the script's generator. The recomputation
  of part A (section 8) found a candidate explanation: setting the mean shear rate of 77 1/s over all
  167 segments instead of the 79 scored ones gives 41.0, 68.0 and 87.8%, which matches that reviewer
  within its standard errors. The normalisation is a choice worth about 3 points at 100 um; no number
  here depends on the reviewer's draws.

### 6.2 Two and three dimensions, 3 or 4 vessels per junction (part B; 200 draws per network)

At 100 um of TF, fixed pressure, clots together (% of the scored segments; network [95% CI]):

| Network | segments | random cut takes the way through at | January count | network | difference (paired) | ratio |
|---|---|---|---|---|---|---|
| honeycomb of step 7 | 167 | 34.7% | 12.2 +/- 3.3 | 44.2 +/- 21.8 [41.2, 47.3] | 32.0 [29.2, 35.0] | 3.62 |
| 2-D, periodic across | 592 | 38.6% | 12.1 +/- 1.5 | 46.7 +/- 13.2 [45.0, 48.6] | 34.6 [32.9, 36.4] | 3.85 |
| 3-D, 3 per junction | 592 | 40.6% | 12.3 +/- 1.6 | 45.6 +/- 11.3 [44.0, 47.1] | 33.3 [31.8, 34.7] | 3.71 |
| 3-D, 4 per junction (diamond) | 612 | 58.8% | 8.9 +/- 1.5 | 13.4 +/- 3.1 [13.0, 13.9] | 4.5 [4.2, 4.9] | 1.51 |
| diamond, shear rates as uneven (width CV 0.38) | 612 | 58.5% | 13.7 +/- 1.8 | 27.4 +/- 5.5 [26.6, 28.2] | 13.7 [13.0, 14.3] | 1.99 |

Three dimensions minus two, both with 3 per junction and 592 segments: part B draws every network's
widths from one seed, so draw p gives these two networks the same multipliers, and they are compared
draw by draw: -1.2 points [-3.0, 0.6] (higher in 95 draws, lower in 103, equal in 2), no detectable
difference; at every TF length and drive (21 paired comparisons, Holm-adjusted) none either (the
smallest adjusted p is 0.13; the differences run from -1.2 to +1.0 points). (The first version
compared them as if unpaired, [-3.6, 1.2]; found by the review.) Between networks whose draws are not
matched (bootstrap interval of the difference of means): 4 per junction minus 3 (three dimensions,
shear rates equally uneven), -18.2 points [-19.9, -16.5]. At 150 um the 592-segment
networks with 3 per junction lost 96.1-96.5%, the diamond 33.4% (63.0% with matched shear rates). At fixed
flow one by one, 100 um: 22.8-23.6% with 3 per junction, 10.8% (18.9%) with 4. The excess over the
January count at fixed flow one by one, 100 um (paired): 10.5 [9.5, 11.7] to 11.3 [10.8, 11.8] points
with 3 per junction, 1.8 [1.7, 2.1] in the diamond and 5.1 [4.8, 5.5] with matched shear rates. So
H1's 5-point criterion is missed in the diamond: under both drives with the same width spread (4.5
and 1.8 points) and at fixed flow with matched shear rates (lower end 4.8); it holds there only at
fixed pressure with matched shear rates (13.7).

So the dimension made no detectable difference here and the number of vessels per junction did: with
4, a clot's flow has more ways to go, and a network has to lose more of its segments before the last
way through goes (59% against 39-41% at random). As a check that the diamond is built right, random
cuts on diamonds of 612, 1,536, 4,896, 11,776 and 23,200 segments (1,000 orders each) take the way
through at 58.6, 59.0, 59.9, 60.3 and 60.4%, towards the 61.2% of an endless diamond lattice (bond
percolation at 0.388, recalled): within the design's 2 points at the largest size.

### 6.3 At the scale of a tumour block (part C)

Three-dimensional lattices with 3 segments per junction, segments 100 um long (about 75 mm of
vessel per mm^3), widths drawn as in parts A and B, 100 um of TF on every segment; one thread of a
shared 4-core machine; one run per size (results/aps_scale.txt, the final run). Both drives here have
clots together.

| lattice | segments | cube | draws | lost, fixed pressure | lost, fixed flow | January count | flow solve, s (iterations) | cascade at fixed pressure, s (rounds) | at fixed flow, s |
|---|---|---|---|---|---|---|---|---|---|
| 12^3 | 1,332 | 1.2 mm | 3 | 38.9 / 41.7 / 57.1 | 31.2 / 30.3 / 31.9 | 10.9 / 11.2 / 12.4 | < 0.01 (180-200) | 0.01-2.2 (6-11) | 0.01 |
| 20^3 | 6,100 | 2.0 mm | 3 | 50.3 / 48.9 / 54.4 | 30.4 / 31.5 / 32.1 | 11.9 / 12.1 / 12.4 | 0.01 (269-289) | 0.08-0.19 (10-19) | 0.06-0.10 |
| 30^3 | 20,475 | 3.0 mm | 3 | 48.1 / 61.9 / 50.3 | 30.1 / 30.5 / 30.6 | 11.9 / 11.7 / 12.1 | 0.03-0.04 (381-403) | 0.5-1.0 (13-34) | 0.35-0.37 |
| 40^3 | 48,400 | 4.0 mm | 3 | 55.0 / 55.5 / 51.8 | 30.3 / 31.2 / 31.0 | 12.3 / 12.3 / 12.2 | 0.11-0.12 (490-496) | 2.5-3.3 (19-25) | 1.1-1.6 |
| 60^3 | 162,900 | 6.0 mm | 1 | 57.7 | 30.6 | 12.1 | 0.55 (693) | 34.4 (49) | 9.8 |
| 80^3 | 385,600 | 8.0 mm | 1 | 75.9 | 30.2 | 12.1 | 1.96 (867) | 172.4 (116) | 22.2 |
| 110^3 | 1,001,275 | 11.0 mm | 1 | 99.4 | 30.7 | 12.2 | 6.71 (1141) | 442.4 (130) | 101.2 |

(The first network's cascade time includes compiling the code. The shares lost are the same in
every digit as in the run before the review's fixes; only the timings differ.)

- *At a fixed total flow* (clots together: one by one would take one flow solve per clot, hundreds
  of thousands at this size) every network of every size lost 30.1-32.1% of its scored segments,
  against 10.9-12.4% counted one at a time: an excess of 18-20 points at every size. This is the
  result that holds at scale. (In the 2-D honeycomb of part A at 100 um, fixed flow with clots
  together loses 28.4% and one by one 22.6%; one by one was not run at scale.)
- *At a fixed pressure difference* the losses grow with the size of the block, to 99.4% at 10^6
  segments. With the whole pressure drop held across a block of tissue, the cascade has more room to
  run the larger the block; how a real tumour's pressure behaves when its vessels clot is not known
  (section 9), so this column is the upper bracket, not a prediction.
- *Cost.* From 6,100 segments up, one flow solve grows as N^1.34, the cascade at fixed pressure as
  N^1.69 (its rounds as N^0.49). For the 1,001,275-segment network, on one thread: one flow solve
  6.7 s, the cascade 442.4 s (7.4 min) at fixed pressure and 101.2 s (1.7 min) at fixed flow, the
  January count 15.8 s, one anoxic map by distance 0.55 s. A twin's three stages for one drive (flow,
  cascade, one map) took 449.6 s (7.5 min) at fixed pressure and 108.4 s (1.8 min) at fixed flow. The
  block is 1.3 cm^3. Extrapolated, not run: 10^7 segments (about 13 cm^3 at this vessel density)
  about 6 h of cascade at fixed pressure on one thread; a whole tumour would need a faster cascade or
  many threads.
- *Conservation.* The largest imbalance at an inner node was 1.49e-9 of the largest segment flow.
  The first run of this script checked it against 1e-9 and failed (its log prints only FAIL; the
  value, about 1.5e-9 on the largest network, is from the second run). This is a check of the
  numerics, not a result, so the criterion was set at 1e-6; the fixed-flow cascade and the coarse grid
  in three dimensions were added at the same time, after the first run had shown the fixed-pressure
  losses growing to 99.4%, and the whole script was run again. On networks small enough for the
  direct solver, the conjugate-gradient cascade gives the direct solver's blocked sets exactly
  (tests; and the recomputation of part C, section 8, at every size).
- *Anoxic tissue by distance* (200,000 random points in the scored box, lumens included, about 2%;
  standard error at most 0.11 points): with the default oxygen values, 0.0% with every segment open,
  0.8-98.0% after the cascade at fixed pressure, 0.1-1.1% after the cascade at fixed flow, 0.0% with
  the January count. With the measured values the reach is 87.9 um and the lattice leaves 9.3-9.5% of
  the box beyond it even with every segment open; after the cascade 23.9-99.1% (fixed pressure) and
  16.0-21.3% (fixed flow), January count 9.8-10.0%.
- *The coarse grid in three dimensions* (first draw; cubic cells of 20 um; effective pO2 61.47 mmHg
  default and 26.82 mmHg measured, the bottoms of their rings, section 3.4; networks of 6,100, 20,475
  and 48,400 segments, 1.1 to 8.5 million cells, 9-141 s per map). With every segment open it finds
  0.0% anoxic with both parameter sets, where the distance rule gives 9.3-9.4% with the measured
  values; with the January count, 0.0% (distance: 0.0% and 9.8-10.0%). After the cascade at fixed
  pressure it finds 2.9, 2.8 and 7.3% (default) and 27.8, 28.1 and 36.1% (measured), against 6.9,
  7.2 and 12.5% and 35.2, 35.4 and 42.4% by distance; after the cascade at fixed flow, 0.0% (default)
  and 9.3, 9.1 and 9.5% (measured), against 0.6-0.8% and 20.0-20.4% by distance. At the top of the
  rings (64.32 and 29.91 mmHg; 6,100 segments only) the shares after the cascade are 2.5 and 0.0%
  (default) and 25.0 and 7.5% (measured). So in three dimensions too, distance alone calls tissue
  anoxic that surrounding vessels keep supplied, and it is the cascade, not the January count, that
  leaves tissue without oxygen. One draw per size and no interval: a description, not a test; the
  three-dimensional grid has no detailed three-dimensional reference (section 9).

### 6.4 Does necrosis follow? The fast rules against the detailed model (part D)

What is tested here is a fast map of the tissue below 0.7 mmHg, the label of step 3, against the
detailed solution of the same equations. For the coarse grid this is a numerical check of a fast
surrogate: the same physics on cells 10 times larger, with one effective pO2 for the vessels. For the
distance rule it is a test of a different form: no diffusion between vessels at all. Neither is a
test of whether the tissue dies.

**The vessel arrays of the January abstract** (cells of 2 um; 16 shear draws x 4 spacings x 3 TF
lengths = 192 cases; % of the scored tissue below 0.7 mmHg):

| spacing | detailed model | distance rule | 20-um grid |
|---|---|---|---|
| 140 um | 6.9 | 12.5 | 7.5 |
| 180 um | 17.7 | 25.8 | 18.4 |
| 220 um | 32.7 | 37.8 | 33.9 |
| 240 um | 39.2 | 42.5 | 39.9 |

| rule minus detailed model | bias [95% CI, whole draws resampled] | limits of agreement | cases within 5 points | Dice (133 cases with 5% or more) | criteria |
|---|---|---|---|---|---|
| distance rule | +5.51 [5.05, 5.95] | -2.07 to +13.09 | 50.0% | 0.872 | not met (bias, upper limit, share within 5 points) |
| 20-um grid, bottom of its ring (61.44 mmHg) | +0.79 [0.67, 0.92] | -0.55 to +2.13 | 100% | 0.953 | met |
| 20-um grid, top of its ring (64.28 mmHg) | -0.31 [-0.41, -0.21] | -1.32 to +0.69 | 100% | 0.956 | met |

**The networks after the cascade** (crossing-disc layout, section 3.4; cells of 4 um; 64 width draws;
the design's test set: the cascade at fixed pressure, clots together, with 75, 100 and 125 um of TF,
and at fixed flow, clots one by one, with 150 um, 256 cases; on the same draws, the January count; %
of the scored tissue below 0.7 mmHg, mean +/- SD):

| TF, drive | segments lost: cascade / January count | anoxic, detailed model: cascade / January count | paired difference [95% CI] (higher / lower / equal) |
|---|---|---|---|
| 75 um, fixed pressure | 22.7 / 9.1 | 3.2 / 0.0 | 3.2 [1.8, 5.0] (39 / 0 / 25) |
| 100 um, fixed pressure | 45.1 / 12.6 | 21.6 +/- 27.6 / 0.0 | 21.6 [15.3, 28.6] (58 / 0 / 6) |
| 125 um, fixed pressure | 67.0 / 16.1 | 46.0 / 0.0 | 46.0 [38.3, 53.9] (63 / 0 / 1) |
| 150 um, fixed flow, one by one | 38.3 / 20.5 | 10.9 / 0.0 | 10.9 [8.3, 13.8] (63 / 0 / 1) |

The anoxic shares are skewed (the SD is above the mean except at 125 um): after the cascade the medians [IQR] are 0.6
[0.0-3.1], 9.1 [2.1-32.3], 44.4 [16.5-70.1] and 7.3 [2.2-16.5]%, above 0 in 39, 58, 63 and 63 of the
64 networks. The January count's cases are 0.0% in 254 of 256 (the other two, at 150 um, 0.24 and
0.16%).

With every segment open the detailed model leaves no scored tissue below 0.7 mmHg in any of the 64
draws (the control). The January count's scattered losses leave almost no tissue without oxygen here: a
lost segment has perfused neighbours close enough. The cascade loses far more segments (45%
against 13% at 100 um, fixed pressure; 38% against 21% at 150 um, fixed flow), and the tissue among
them goes without. Whether the arrangement of the losses matters beyond their number was not tested
(no control with as many losses placed at random was run).

| rule minus detailed model (the design's 256 cases, 64 draws) | bias [95% CI] | limits of agreement | cases within 5 points | Dice (148 cases with 5% or more) | criteria |
|---|---|---|---|---|---|
| distance rule | +6.55 [6.02, 7.05] | -0.31 to +13.41 | 34.8% | 0.820 | not met (bias, upper limit, share within 5 points) |
| 20-um grid, bottom of its ring | +0.53 [0.46, 0.60] | -0.32 to +1.37 | 100% | 0.976 | met |
| 20-um grid, top of its ring | +0.04 [0.01, 0.08] | -0.32 to +0.41 | 100% | 0.979 | met |

With the January count's cases added (512 cases, secondary): distance rule +3.36 [3.10, 3.62],
limits -4.57 to +11.29, 67.4% within 5 points; 20-um grid +0.26 [0.23, 0.30], limits -0.53 to +1.05.
The pooled numbers are diluted: nearly every January case is 0.0% for the detailed model.

**The detailed model's grid.** The same 16 networks (TF 100 um, fixed pressure, after the cascade)
were also run on cells of 2 um: the share on cells of 4 um minus the share on cells of 2 um is 0.00
points on average and 0.04 at most (16.8% anoxic on average; mean Dice of the two maps 0.996). The
reference on 4-um cells stands in for the design's 2-um label without a difference that matters.

**H2 holds for its agreement tolerances** (the grid was not put on the cords, section 2): the 20-um
grid is inside every tolerance on both test sets, at both ends of its calibration's ring of cells,
with Dice read over the cases or by draw (every case has a Dice of 0.863 or more on the arrays and
0.929 or more on the networks); the distance rule is outside three of the four on both (all four by
draw: one of 16 array draws and 28 of 60 network draws have a mean Dice below 0.8). Read with
the share within 5 points taken over draws (by the mean of each draw's cases) instead of cases, the
verdicts are the same (within 5 points by draw means: distance rule 31.2% of the 16 array draws and 23.4% of the 64
network draws; 20-um grid 100% of both).

**With the oxygen values measured in a tumour** (`aps_necrosis.jl measured`: 26 mmHg at the vessel
wall, 10.7 mmHg/s; test sets added after the design and judged by the same tolerances). The reach set
on one vessel is 88.8 um on cells of 2 um and 88.2 um on cells of 4 um (radial solver 87.9 um); the
coarse grid's ring of 61 cells runs from 26.79 to 29.86 mmHg.

- *Arrays* (192 cases): the detailed model leaves 57.4% of the scored tissue below 0.7 mmHg on average
  (34.5% with vessels 140 um apart to 75.1% at 240 um). The 20-um grid meets every tolerance at both
  ends of its ring: bias +1.10 [0.99, 1.20] (limits of agreement -0.07 to +2.27) at the bottom and
  -1.81 [-1.98, -1.64] (limits -4.11 to +0.49) at the top, every case within 5 points, Dice 0.958
  (0.955 at the top, where one case of 189 is below 0.8, at 0.788; every draw's mean is 0.923 or more).
  Across the ring the bias falls steadily, by about 0.94 points per mmHg (the oxygen recomputation,
  section 8): the calibration's step, not the coarseness of 20-um cells against the gradient, sets
  where in that range it lies. The distance rule fails: +2.76 [2.35, 3.17], limits -3.48 to +9.00,
  73.4% of cases within 5 points (Dice 0.949).
- *Networks* (the design's 256 network cases, with these values): with every segment open the detailed
  model and the 20-um grid find no anoxic tissue in any of the 64 draws, where the distance rule calls
  11.0% anoxic: a single vessel's reach (88.2 um) is shorter than the 129.9 um from the centre of a
  hexagon to its sides, and in the detailed model the vessels around that tissue add their oxygen. The
  January count now leaves some tissue without oxygen (2.8, 4.6, 6.8 and 10.0% at 75, 100, 125 um at
  fixed pressure and 150 um at fixed flow), the cascade much more (15.4, 38.3, 62.2 and 30.6%): paired
  differences +12.6 [10.4, 15.0], +33.8 [28.0, 40.1], +55.4 [49.2, 61.5] and +20.5 [17.4, 23.7] points,
  higher in every one of the 64 networks in each. The 20-um grid meets every tolerance at both ends of
  its ring: +1.73 [1.63, 1.83] (limits +0.45 to +3.01) at the bottom and -0.72 [-0.81, -0.63] (limits
  -1.78 to +0.34) at the top, every case within 5 points, Dice 0.940 (0.944 at the top). Read by
  draw, the Dice criterion is missed at the top of the ring: one of the 64 draws (draw 1, with two
  cases of 5% or more) has a mean Dice of 0.792. Over the cases, 4 of the 247 at the bottom of the
  ring and 3 at the top have a Dice below 0.8 (lowest 0.720 and 0.656), all with 5.2-6.5% of their
  tissue anoxic, where a few cells move the overlap a long way. Taken by drive, the fixed-flow
  cases alone have a bias of +2.04 [1.94, 2.14] at the bottom of the ring, just outside 2 points
  (-0.82 at the top), the fixed-pressure cases +1.63 and -0.68; the verdict is on the design's set as
  a whole. The distance rule fails:
  +8.89 [8.31, 9.45], limits +1.38 to +16.40, 17.2% of cases within 5 points (Dice 0.832). With the
  January count's cases added (512 cases, secondary), the grid's bias is +1.97 and -0.93 at the two
  ends of the ring and its mean Dice 0.885 and 0.882, but 84 and 98 of the 388 cases with 5% or more
  have a Dice below 0.8 (4 and 3 of them cascade cases): the coarse map overlaps least with the
  scattered patches the January count leaves (in those 256 cases alone its bias is +2.21 and -1.13
  points and its mean Dice 0.788 and 0.773 over the 141 with 5% or more; computed from the result
  file, not printed by the summary). The detailed model's grid with these values: the same 16 networks on cells of 2 um
  differ from cells of 4 um by -0.01 points on average and 0.14 at most (35.1% anoxic on average; mean
  Dice 0.989).

**The cells of step 5** (arrays at 140 and 240 um, TF 350 um, day 10, cells of 4 um; 16 draws x 2
spacings, clustered by draw): the distance rule, with its reach set on one vessel from the cells' own
dead radius (154.0 um with full oxygen use, 262.0 um with the fivefold cut), against the share of
tissue mostly dead: bias +3.31 points [2.24, 4.44] (limits -5.32 to +11.95) with full oxygen use,
+1.95 [1.11, 2.86] (limits -4.49 to +8.39) with the fivefold cut; 78.1% of the cases within 5 points
in both. The two spacings tell different stories. With full use the rule passes at 240 um (bias
+1.45, limits -0.98 to +3.88) and fails at 140 um (+5.18, limits -5.75 to +16.12). With the fivefold
cut both are 0.0% at 140 um, so that comparison rests on the 240-um row alone, which fails: +3.90
points (limits -3.49 to +11.29; 56% of its 16 cases within 5 points); and the 240-um cells on 4-um
cells depend on the grid (step 5 notes). These are indications, not verdicts.

### 6.5 Against tumour histology, without fitting (consistent with it, a weak test)

- *One vessel.* With the oxygen values measured in a tumour (26 mmHg at the wall, 10.7 mmHg/s), the
  tissue around one vessel of radius 9.5 um stays above 0.7 mmHg out to 86.9 um from its axis. In a
  mouse mammary carcinoma whose living tissue forms cords around single axial vessels of radius
  9.5 +/- 1.3 um, the cords are 85 and 90 um in radius on average in two groups of tumours, most of
  them 60-120 um (Tannock IF, Br J Cancer 1968;22:258-273). With the default values the model gives
  143.3 um. The test is weak: over the measured ranges of the two values (wall pO2 9-31 mmHg,
  consumption 5.8-15.6 mmHg/s) the radius spans 48.8-118.7 um, nearly the whole of 60-120 um; and this
  pair's agreement with Tannock had been seen in a scratch calculation before the design (section 2),
  which planned the U251 rate instead (59.9 um at 26 mmHg, 81.6 um at 60 mmHg).
- *Cords fed from their surface.* With the measured consumption and a surface pO2 of 20 or 26 mmHg,
  the axis first falls below 0.7 mmHg at a cord radius of 154.6 or 171.3 um, and a large cord keeps
  an oxygenated rim of 104.8 or 118.8 um. In human bronchial squamous carcinoma (about 160 cords),
  no cord below 160 um in radius had central necrosis and every cord above 200 um had it (five
  plotted critical radii, 140-190 um); the living sheath was never wider than 180 um and about 100 um
  around large necroses (Thomlinson RH, Gray LH, Br J Cancer 1955;9:539-549). The surface pO2 of
  those cords was not measured. The agreement holds only for 20-26 mmHg, perivascular values of a
  rat tumour's periphery used here for stroma: at 40 mmHg, the value Thomlinson and Gray assumed, the
  model gives 203.1 and 145.6 um, outside their range.
- *The form test.* With a zero threshold and zero-order consumption, the rim of a cord much wider than
  its rim, over the cord's critical radius, is 1/sqrt(2) whatever the consumption or the surface pO2
  (in a flat slab the two are equal: a ratio of 1). With the 0.7-mmHg label
  and a cord's curvature the ratio varies with the surface pO2 even in zero order (0.61-0.68 at 20 to
  60 mmHg, the package's zero-order cord, which matches the exact formulas). With Michaelis-Menten
  consumption it stays between 0.694 and 0.749 for both parameter sets at 26, 40 and 60 mmHg (0.678
  and 0.685 at 20 mmHg), inside the band of 0.40-0.80 and near the histology's 0.6 (100 um over about 169). The
  distance rule calls the rim and the critical radius both R: a ratio of 1, outside. This test can
  only separate a rule without diffusion from a model with it: any diffusion-consumption model passes
  it, and the band was set after a design-time estimate of 0.67-0.70.

None of these tumours is a glioma, both are fixed in histology (shrinkage), the surface pO2 of the
cords is unknown, and the measured oxygen values are from a third tumour (rat mammary carcinoma).
What this tests is the oxygen physics of step 3 and the measured values together, not a glioma.

### 6.6 Oxygen carried by the blood (part E; added after the design, 2 December)

**Why.** Through part D every perfused segment held one oxygen pressure at its wall, whatever its
flow (section 9: "oxygen supply is all or nothing"). So the anoxia came only from segments that
clotted or lost their flow, and the oxygen half of the work could not see the flow changes that
part A is about. The physiologist of the final audit named this the model's main gap.

**Model** (`src/o2transport.jl`, `scripts/aps_flowo2.jl`). Blood enters the network through the
inlets at an inflow pO2 and carries oxygen bound to haemoglobin and dissolved in plasma:

    C(P) = H C0 S(P) + a P,   S(P) = P^n / (P^n + P50^n)

Along a segment its content falls by what the segment gives the tissue (|Q| dC/ds = -q); at a node
the blood flowing in mixes (flow-weighted). In the 2-D tissue of part D each segment is a disc at its
midpoint, and that cross-section stands for the whole segment, as in Krogh's cylinder: the segment
gives the tissue q L, q being the oxygen leaving its disc per unit depth of the slice, and its wall
holds the pO2 of its blood at the midpoint (the content falls linearly along the segment). Where the
blood runs out within a segment, which one wall pressure cannot follow, the segment gives all its
blood brings and no more. The tissue and the blood are solved in turn until every wall is within
0.01 mmHg of what its blood gives it (and the tissue to 1e-6 mmHg a sweep): each round solves every
segment's wall implicitly, down the flow, with its disc's flux taken as linear in its own wall
pressure, with a fixed share of the slope it has when the cells next to the wall are held (a tenth;
0.4 on the 20-um grid, where a vessel is one cell). The share sets only how fast the walls settle,
not where: the stop rule checks every wall against its blood. The flows are those of part A's
cascades: at fixed pressure the same driving pressure, at fixed flow the pressure at which the total
flow is kept. The model's wall pressures are intravascular values: there is no resistance to oxygen
between the blood and the tissue.

**What the 2-D slice stands for, and the oxygen budget that follows** (`scripts/aps_flowo2_budget.jl`,
added after the physics review). Because each disc stands for its whole segment, each segment feeds
its area of the slice along its own length, 150 um, as a Krogh cylinder does; the slice stands for a
slab one segment thick. That sets the tissue each vessel feeds: each inner segment feeds 19,157 um^2 of the slice, 2.87 nL of tissue, which is 52.2 mm of vessel per mm^3 of tissue and a vascular volume of 1.6% (a Krogh radius of 79 um). With the blood entering on one side
only, at part D's mean wall shear rate of 77 1/s, and crossing at least 17 segments in series, it also
sets the oxygen budget: a perfusion of 3.14 +/- 0.33 mL/100 mL/min with every segment open (2.52-3.88 over the 64 draws; the slice's tissue times 150 um, margins included) and 1.95 +/- 0.87 after the cascade at fixed pressure, about a tenth of the blood flow that PET measured in the viable part of 8 untreated malignant gliomas (36.3 +/- 13.0 mL/100 mL/min; Sasajima et al. 1989, No Shinkei Geka 17:1005, PMID 2594150, abstract). The blood brings 0.60 (0.48-0.74) of the oxygen the slab would use at its full rate with every segment open and 0.37 after the cascade at fixed pressure, and it leaves with 8% of what it brought, where the same PET study measured an oxygen extraction fraction of 0.36 +/- 0.16 in glioma. So the anoxic shares of part E are those of networks that the
blood cannot fully supply, and how much blood-borne oxygen adds to the clots' anoxia moves with that budget. Across the 64 draws the anoxic share falls as the ratio of delivery to full use rises (Spearman -0.63 with every segment open; -0.88 after the cascade at fixed pressure, where the clots cut the flow, so that the ratio and the share of segments lost move together and the two cannot be told apart; only -0.14 at fixed flow, where the total delivery is that of the open network and it is which vessels are lost that decides). The physics review's reading that the anoxia follows this ratio draw by draw (four draws) is therefore confounded with the clots at fixed pressure and does not hold at fixed flow; what holds is that the size of the excess over fixed walls follows the budget (part 5 below). The clots still make most of the anoxia: fixed walls (the clots alone) give 21.6 of the 34.7% and 10.9 of the 22.0%.
The depth a segment feeds enters the coupling only through depth / flow (a verifier of the physics
review ran a 200-um depth and every flow times 0.75 and got the same walls to 6.5e-12 mmHg), while the
vessel density the tissue sees is fixed by the spacing of the discs; so a thinner or thicker slab
(part 3 of the budget script, below) is a change of perfusion, and choosing the depth cannot give the
model another vessel density. Raising the flows to glioma's perfusion (part 5) shrinks the excess of
blood-borne over fixed walls to about 2 points (2.1 and 1.7 after the cascade, 0 with every segment open; part 5); a lower haematocrit (part 4 of `aps_flowo2.jl`) raises it.
Glioma's perfusion with the clot rule's shear rate of 77 1/s would need shorter paths from inflow to
outflow (inflow and outflow stems interleaved), not faster flow; with faster flow the cascades would
change, so part 5 keeps their clots as they were. That network was not built.

**Left out**, with what the physics review measured where it tried them (one or two networks each):
- the resistance of the vessel wall and of the cell-free layer to oxygen (Secomb's models include it:
  K = 0.935 mmHg um s/um^3 at 20 um, GreensV4). At full use of an inner segment's tissue it puts the
  tissue side 3.0 mmHg (default values) or 4.6 mmHg (rat values) below the blood. It changed the anoxic
  share by -4.1 to +0.4 points (draws 2 and 4, the rat set's draw 1), mostly down, because it throttles
  extraction upstream and leaves more oxygen for the segments downstream;
- the uneven split of red cells at branches (phase separation), and with it the dependence of blood
  viscosity on haematocrit and width. The reviewer's split alone, on the model's flows, raised the open
  network of draw 4 from 13.1 to 17.3% anoxic. Its verifier found the constants right (Pries-Secomb law)
  but the test half-coupled: with the viscosity following the haematocrit (the in vivo law), as network
  models do, the split lowered the share instead (draw 4 open 13.05 to 12.31%, draw 2 open 2.01 to
  1.51%), and after the cascade it moved draws 1-4 by -0.24 to +0.06 points (the clots have already
  removed the slow segments it would starve). Its direction is not established and its size is about a
  point; the diameter-dependent viscosity alone raised draw 4 open by 2.7 points at the same total flow
  (one network). In R3230AC tumours 9% of vessels carried plasma with almost no red cells (Dewhirst 1996b);
- any change of haematocrit along the network;
- the 160-um margins of part D's slice: their tissue is unscored, but with blood-borne oxygen its use is
  charged to the edge segments' blood, the inlet stems included (each feeds 2.97 times an inner
  segment's tissue; they spend 9-13% of the entering oxygen), so the blood-borne shares are biased up.
  A verifier closed the slice as the continued lattice would (each edge segment feeding exactly an inner
  segment's share) on draws 1-16: the share fell by 0.65 points with every segment open, 0.76 at fixed
  pressure and 0.50 at fixed flow, never rose, and by at most 2.7 points in one case; the excess over
  fixed walls would be about 12.4 and 10.7 points instead of 13.1 and 11.1, and about 1.5 instead of 2.1
  with every segment open. Over the network's own 3.20 mm^2 of tissue, without the margins, the
  perfusion would be about 4.1 mL/100 mL/min instead of 3.1 (the 3.1 is over all the tissue the model's
  blood feeds, margins included). Trimming the margins to 65 um removes about half of the bias;
- the fall of pO2 within a segment beyond its midpoint value (1.3-7 mmHg along a segment at full use;
  where the blood runs out within a segment, resolving it could add at most 0.05 points here), and the
  Hill curve's shape at low saturation (the Severinghaus curve instead: -0.3 points in one case).

**Parameters** (none fitted; sources checked in aps/research/r6_blood_o2.json and its verification):

| | value | source |
| --- | --- | --- |
| Human blood: Hill curve | P50 26.8 mmHg, n 2.7 | Dash and Bassingthwaighte 2010 (Ann Biomed Eng 38:1683), standard conditions; the Severinghaus 1979 curve gives 26.9 and a slope of 2.66 at P50 |
| Red cells' binding capacity | C0 20.7 mol/m3 (haemoglobin 5.18 mM in red cells, four sites; the theoretical 1.39 mL O2/g) | Dash and Bassingthwaighte 2010. The measured capacity of adult blood, 1.306-1.331 mL/g (Gregory 1974, abstract), would make the content about 5% lower, as a haematocrit of 0.43 would |
| Oxygen solubility in plasma | 1.37e-3 mol/(m3 mmHg) (3.1e-5 mL/mL/mmHg) | Dash and Bassingthwaighte 2010; Secomb's models use the same |
| Haematocrit (discharge) | 0.45 (systemic, human); 0.20 in part 4 | 0.45: Dash and Bassingthwaighte 2010. 0.20: the median microvascular haematocrit measured in R3230 window-chamber tumours (19%, Brizel 1993, abstract), probably a tube value and so a low bound for the discharge haematocrit the model uses |
| Inflow pO2 | 60 mmHg; 95 mmHg in part 4 | 60: part D's wall value used as the inflow, not a measurement (in its source a capillary value between arterial and venous; Welter 2016's inlet rule gives 63-65 mmHg for inlet radii of 8-10 um, an inference). 95: arterial, an upper bound, since blood loses oxygen before it reaches a tumour's network |
| Rat blood (part 4) | P50 36 mmHg, n 2.7; haematocrit 0.40 | Cartheuser 1993: 36.0, 2.60; Quatrini 1993: 34.7, 2.88 (abstracts); Goldman 2008 review: 37, 2.7. The haematocrit is a model input, the value of Secomb's GreensV4 R3230Ac network file; no measured systemic value for the rat was found |
| Inflow pO2, rat set (part 4) | 35 and 50 mmHg | Within the perivascular pO2 measured next to arterioles in rat window chambers: 30-50% of the systemic 97 mmHg, i.e. 29-49 mmHg, tumour and normal arterioles pooled (Dewhirst 1996, PMID 8763889, abstract); tumour arterioles averaged over 32 mmHg and were lower than comparable normal ones (Dewhirst 1999); 50 mmHg, the top of the pooled range, is also the input of Secomb's R3230Ac file. The low end was not run: at 29 mmHg a verifier of the physics review found 75.5% anoxic with every segment open (draws 1-4), against 62.0% at 35 mmHg |
| Tissue | as in part D | 7.0 mmHg/s by default; 10.7 mmHg/s in the rat set (Dewhirst 1994). The rat set's flow (77 1/s), networks and slab are part D's, not rat measurements: only its consumption, Hill values and inflow range come from rat data |

**Results** (64 width draws; the sensitivity runs on the first 16).

The default values (tissue 7.0 mmHg/s; human blood, haematocrit 0.45, entering at 60 mmHg), 64 draws,
paired with part D's fixed walls (60 mmHg) on the same perfused segments:

| | segments lost | anoxic, blood-borne | anoxic, fixed walls | blood-borne minus fixed walls | January count (fixed walls) |
| --- | --- | --- | --- | --- | --- |
| every segment open | 0 | 2.1 +/- 2.6% (median 1.1) | 0.0% | +2.1 [1.5, 2.8]; higher in 61, equal in 3 | - |
| TF 100 um, fixed pressure, clots together | 45.1% | 34.7 +/- 26.8% (median 23.7) | 21.6 +/- 27.6% | +13.1 [11.3, 14.7]; higher in 60, equal in 4 | 0.0% (blood-borne minus it: +34.7 [28.2, 41.4], 64/64) |
| TF 150 um, fixed flow, clots one by one | 38.3% | 22.0 +/- 13.0% (median 19.5) | 10.9 +/- 11.4% | +11.1 [10.1, 12.0]; higher in 64 | 0.0% (+22.0 [19.0, 25.3], 64/64) |

That the blood-borne share is the larger is all but fixed by construction: the blood enters at the
fixed walls' 60 mmHg and only loses oxygen, so no wall is above 60 mmHg. The size of the difference is
the result, and it is set by the oxygen budget above. The January count was run with fixed walls only;
with blood-borne oxygen its share would not be 0 (blood-borne oxygen leaves 2.1% anoxic even with every
segment open), so the last column compares two oxygen models and only the fixed-wall comparison is like
for like.

- The wall pO2 of the inner segments falls along the network: with every segment open the draws'
  lowest walls average 2.1 mmHg and their highest 39.4, mean 21.5 mmHg, and the blood leaves with 8% of
  the oxygen it brought. After the cascade the survivors' mean is 22.8 (fixed pressure) and 28.4 mmHg
  (fixed flow): at a fixed pressure the flow left in surviving segments falls, at a fixed flow it rises
  (the blood leaves with 10% and 29% of its oxygen). These means are of the same order as the pO2
  measured next to flowing vessels in a rat mammary carcinoma (12 +/- 3 mmHg next to central vessels,
  26 +/- 5 at the periphery; Dewhirst 1992, PMID 1574573, abstract). That is not a test: the model's
  values are intravascular and the measured ones perivascular, the tumour's blood and consumption
  differ, the model's means span 0-49 mmHg within a network, and they move with the depth each segment feeds,
  which is the flow by another name (in draw 4 with every segment open, 24.1 mmHg for a 100-um depth
  and 12.4 for a 200-um one).
- **The network's mean against the placement of its low vessels** (part 4 of the budget script). Fixed
  walls held at each case's mean inner wall pO2 with blood-borne oxygen (the first 16 draws) give 30.0%
  after the cascade at fixed pressure (mean wall 22.3 mmHg) and 22.1% at fixed flow (28.5 mmHg), against
  31.6% and 22.6% with blood-borne oxygen and 16.8% and 12.0% with fixed walls at 60 mmHg: uniform walls
  at the mean give 89% and 95% of the excess over fixed walls at 60 mmHg (case by case 57-129%;
  blood-borne minus uniform -2.1 to +7.7 points, below zero in 8 of 32 cases). This does not split the
  excess into "the level" and "the fall along the flow": the lower mean is that fall, averaged over the
  network. What the comparison separates is the network's mean vessel pO2 from where its low-pO2 vessels
  sit. After the cascade the mean carries most of the excess; with every segment open, uniform walls at
  the mean (21.9 mmHg) leave nothing anoxic, so the 2.3% there is placement alone (a verifier of the
  physics review gave the same inner wall values to the inner segments at random and removed 77-96% of
  that anoxia in three draws). The mean is not the open network's: at fixed flow the cascade raised the
  inner mean wall in all 64 draws (+6.9 mmHg, 2.5 to 13.9; the survivors carry more of the flow), and at
  fixed pressure it moved +1.3 mmHg on average (-7.9 to +7.0).
- Four of the 64 draws at fixed pressure (38, 51, 56, 60) lose every inner segment: all their scored
  tissue is anoxic with either model (the "equal in 4"). Every one of the 192 coupled solutions
  converged, every wall within 0.01 mmHg of what its blood gives it, and the oxygen balanced: entering
  minus leaving equals what the segments gave, to 1e-9 of the inflow (8 of 8 script checks).
- **The depth each segment feeds, which is the flow by another name** (part 3 of the budget script). With each segment feeding 100, 150 or 200 um of tissue depth (the first 16 draws; the networks and flows unchanged; the same as every flow times 1.5, 1 and 0.75), the blood-borne share is 0.1, 2.3 and 11.4% with every segment open, 27.3, 31.6 and 38.9% after the cascade at fixed pressure and 20.1, 22.6 and 25.9% at fixed flow; fixed walls at 60 mmHg give 0.0, 16.8 and 12.0% whatever the depth. The ordering (blood-borne above fixed walls above the January count) holds at every depth; the size of the excess does not.
- **Glioma's perfusion** (part 5 of the budget script). With each draw's flows raised until its open network is perfused at 36.3 mL/100 mL/min (9.3 to 14.4 times; the cascades' clots kept as they were, since faster flow would change them), the excess of blood-borne over fixed walls falls from 13.1 to 2.1 points [1.7, 2.4] after the cascade at fixed pressure, from 11.1 to 1.7 [1.5, 1.9] at fixed flow and from 2.1 to 0.0 with every segment open (64 draws; anoxic 23.7% and 12.6% against fixed walls' 21.6% and 10.9%; higher in 57 and 63 of 64). The mean inner wall is then 50-53 mmHg and the blood leaves with 88-92% of its oxygen, an extraction of 8-12% where PET measured 0.36 in glioma: the model's tissue uses 1.0 mL O2/100 mL/min, PET measured 1.66 in viable glioma (Sasajima 1989), so at glioma's flow and glioma's use the excess would be somewhat larger. Matching glioma's oxygen extraction (0.36) rather than its flow needs flows about 4 times part E's, and there a verifier of the physics review found an excess of 4.9 and 4.0 points (draws 1-8; aps/review/flowo2_physics_verify/). So at glioma-like oxygen delivery blood-borne oxygen moves part D's answer by about 2-5 points; at these networks' own flow, by 11-13.
- **Fast rules against blood-borne oxygen** (128 cases after the cascade, the tolerances of part D): the
  20-um grid run with the same blood (each perfused segment one cell held at 1.024 times its wall
  pressure, part D's calibration factor; 1.07 at the top of the ring) has bias +0.70 [0.62, 0.78],
  limits -0.11 to 1.51, all within 5 points (top of ring +0.33): within the tolerances. The distance
  rule (part D's maps, which cannot see the blood) has bias -4.68 [-5.32, -4.06], limits -11.8 to 2.44,
  62.5% within 5: outside, and here on the low side. The low side is a mismatch of level, not a new
  failure: the rule's reach was set for walls at 60 mmHg, while at these networks' perfusion the blood
  holds 22-28 mmHg on average. A verifier of the physics review (aps/review/flowo2_physics_verify/
  distance_sign/) set the reach at each case's mean blood pO2 and found the rule +7.7 [6.9, 8.6] above
  the blood-borne model (+8.8 with each segment's reach at its own blood pO2; 16 draws), about its
  fixed-wall error; and against the blood-borne shares at glioma's perfusion (part 5 of the budget
  script) part D's rule is +5.52 [5.05, 5.98] (128 cases, higher in 123); the verifier found the sign
  changes at about 6 mL/100 mL/min (draws 1-8). So the
  convergence of oxygen that H2 names still makes the rule call too much anoxic once its reach matches
  the vessels' pO2; against blood-borne oxygen it fails in either direction. With every segment open:
  blood-borne 2.12%, 20-um grid 1.99%, distance rule 0.0%.

Part 4 of `aps_flowo2.jl` (the first 16 draws each; anoxic share of the scored tissue, blood-borne; the
main set on the same 16 draws: 2.3, 31.6 and 22.6%):

| | every segment open | fixed pressure, TF 100 um | fixed flow, TF 150 um | mean inner wall (open / FP / FF) |
| --- | --- | --- | --- | --- |
| default tissue, haematocrit 0.20 | 49.6 +/- 10.0% | 65.2 +/- 17.8% | 40.7 +/- 10.3% | 8.0 / 8.3 / 15.9 mmHg |
| default tissue, inflow 95 mmHg | 1.6 +/- 2.7% | 30.3 +/- 20.3% | 21.5 +/- 11.4% | 24.0 / 24.1 / 31.1 mmHg |
| rat values (10.7 mmHg/s, rat blood), inflow 35 mmHg | 63.0 +/- 8.2% | 74.9 +/- 13.3% | 54.6 +/- 8.5% | 6.6 / 7.4 / 14.4 mmHg |
| rat values, inflow 50 mmHg | 43.5 +/- 10.3% | 60.8 +/- 18.5% | 39.9 +/- 10.7% | 11.9 / 13.2 / 22.2 mmHg |

With fixed walls the rat values (26 mmHg at the wall) give 0.0, 35.1 and 31.2% and the January count
4.6 and 10.5% after the cascade (part D). So:
- The oxygen the blood carries, not its inflow pO2, decides: haematocrit 0.20 (content 3.8 instead of
  8.45 mol/m3) turns 2% into 50% with every segment open, while entering at 95 instead of 60 mmHg (+8%
  content, as the curve is nearly flat there) moves the shares by about 1 point.
- With the rat values the networks are starved even with every segment open (43-63%), because the
  tissue uses 1.5 times as much oxygen and the blood brings half as much. The rat set is not a model of
  that tumour: its networks, flow and slab are part D's.
- The fast rules against blood-borne oxygen with the rat values (32 cases after the cascade, 16 draws):
  the 20-um grid within the tolerances at both inflows and both ends of its ring (bias -0.67 [-0.94,
  -0.38] and +0.74 at 35 mmHg; -0.35 [-0.57, -0.11] and +0.65 at 50 mmHg; every case within 5 points);
  the distance rule far outside and low (-22.1 [-25.3, -18.8] at 35 mmHg, -7.7 [-10.7, -5.0] at 50).
  Every coupled solution converged (both checks of part 4 passed).

**What was already known.** That a fixed vessel pO2 hides tumour hypoxia or necrosis is not new, and
part E does not claim it. Lagerlof, Kindblom and Bernhardt (Med Phys 2014;41:044101,
doi:10.1118/1.4866887, abstract) found no necrosis at any tumour size with a constant vessel pO2 but
0-97% necrotic once vessel oxygen fell along the flow path, and faster blood lowered it; Dewhirst and
colleagues measured the fall along tumour vessels and called theirs "the first direct demonstration
that longitudinal oxygen gradients actually lead to hypoxia in tumours" (Br J Cancer 1999;79:1717,
doi:10.1038/sj.bjc.6690273); with the measured perivascular pO2, Krogh models predicted central
hypoxia unless consumption was below 0.6 mL/100 g/min (Dewhirst 1992, PMID 1574573). Secomb, Hsu,
Dewhirst and colleagues modelled convective oxygen transport in mapped R3230AC networks (Secomb 1993,
doi:10.1016/0360-3016(93)90070-c; 1995, doi:10.3109/02841869509093981; Kimura 1996, PMID 8968110) and
found that delivery controls hypoxia (30% of tissue below 3 mmHg in the control state, removed only by a
4-fold rise in flow, an 11-fold rise in arterial pO2 or a 30% cut in consumption; Secomb 1995,
abstract). What part E adds is that physics on the clot cascades of part A, against the per-vessel
count, and the test of the twin's fast rules against it; no study was found that combines clot spread
with blood-borne oxygen (a search result, not proof). Lagerlof 2016 is not evidence for the point above
and is not cited for it.

**Independent recomputation** (aps/review/flowo2_recompute/, workflow wf_be08ec9e-9b9). A separate program,
written without any of `src/o2transport.jl`, solved the same six cases (draws 1 and 2; every segment
open, fixed pressure TF 100 um, fixed flow TF 150 um): the tissue by Newton's method with sparse Cholesky
solves (residual below 1e-11 mmHg), its own Hill content and inverse, the network visited in a
topological order of the flow graph (Kahn's algorithm, not by node pressure), the same two-state wall
condition, and all wall pressures solved at once by a semismooth Newton method with the exact Jacobian
(its tissue part a discrete Dirichlet-to-Neumann map). It agrees with `flow_oxygen` at the script's
tolerances: the anoxic shares identical (no scored cell classed differently), every wall within 1.1e-3
mmHg, every tissue cell within 1.1e-3 mmHg, the oxygen leaving through the outlets to 1e-6 of the
inflow; at tighter tolerances the package comes within 7e-7 mmHg. Restarted from walls of 5 mmHg, 90 mmHg
and random values, it reached the same solution to 1e-11 mmHg. A skeptic re-read the program, confirmed
that it is independent and implements the stated model, and reran a case. One note: where the blood
runs out, the package's stop test divides by a tenth of the held-neighbour slope, while the true slope
is 0.059 to 0.072 of it, so that test is about 1.5 times looser than its 0.01 mmHg suggests; it is still
met by orders of magnitude.

**Code and physics reviews** (aps/review/flowo2_code, flowo2_physics; workflow wf_ce2d4e9a-64c). A code
reviewer found six problems, each checked by a separate verifier: a crash when a cascade leaves no inner
segment perfused (fixed before the full run, which completed), stale quick-run files written by the
pre-fix 20-um twin (deleted), a comment that called the fixed slope "learnt" (corrected), the missing notes (this
section), and two that the verifiers found already fixed (the exit code and a filter in part 4). A physicist reviewer found thirteen: (1) the networks' oxygen budget, not the clots, sets most of the anoxia (perfusion about a tenth of glioma flow): adopted in the corrected form its verifier gave (the clots make most of the anoxia; the budget sets how much blood-borne oxygen adds to it), with the budget script reporting the perfusion and the oxygen brought against full use for every case, and the abstract giving the shares only with the perfusion (the review's reading that the share follows the budget draw by draw is confounded with the clots at fixed pressure and does not hold at fixed flow); (2) the slice stands for a 150-um slab, which no measurement fixes: stated, and shown at 100 and 200 um on 16 draws; its verifier showed that the depth enters only as depth / flow, so it is reported as a change of perfusion, with part 5 at glioma's flow; (3) the 20-um twin did not converge with the discs' slope share: fixed before the full run (a share of 0.4 for one-cell vessels), every solve converged; (4) most of the excess after the cascade is the lower mean vessel pO2: confirmed on 16 draws (uniform walls at the mean give 89-95%), with the naming corrected by its verifier (the lower mean is the fall along the flow, averaged; the rest is where the low-pO2 vessels sit); (5) the comparison of the model's wall pO2 with perivascular pO2 in a rat carcinoma is not like for like: worded as of order only, and taken out of the abstract; (6) that a fixed vessel pO2 hides hypoxia is published: cited, with no claim of novelty beyond the combination with clot spread, as a search result; (7) the inflow values were labelled as more than they are: relabelled (60 mmHg part D's wall value, not measured; 35 and 50 mmHg within the pooled perivascular arteriolar range of 29-49 mmHg, whose low end was not run; 95 mmHg an arterial upper bound), in the notes and in the script's header; (8) with blood-borne oxygen the distance rule underestimates: true at the networks' own perfusion, but its verifier showed it is a mismatch between the rule's 60-mmHg reach and the blood's lower pO2, which reverses at about 6 mL/100 mL/min and with a matched reach; the abstract gives the number without calling it an underestimate, and the notes say why; (9) the uneven split of red cells at branches, (10) the 160-um margins and (11) the resistance between blood and tissue are left out: stated above with the review's numbers; (12) labels of the haematocrits and of C0: corrected in the table; (13) a comment and the missing notes: corrected, and this section written. Each finding was also sent to a separate verifier: (1) real, in the corrected form above; (2) real, with the depth shown to be the flow by another name; (3) not real for the code that produced the results (fixed before the full run); (4) partly real, the split renamed (the network's mean against where its low-pO2 vessels sit); (5) real as a claim, already corrected; (6) not a defect (the prior work was already acknowledged, and Lagerlof 2016 had not been used for the point); (7) partly real: the script's header still overstated the source of the rat inflows and the notes' first relabelling ("bracket") was itself wrong, both corrected; (8) partly real: the negative bias holds only at these networks' perfusion and comes from the rule's 60-mmHg reach, as said above. (9) not real as stated: the split was tested on flows that ignore it, and with the viscosity following the haematocrit it lowered the share instead, its direction not established (about a point), as said above; (10) real: the margins bias the blood-borne shares up by about 0.5-0.8 points, and the perfusion over the network's own tissue is about 4.1 rather than 3.1 mL/100 mL/min, as said above. Findings (11) to (13) were still with their verifiers when this was written; the numbers above for the resistance between blood and tissue are the reviewer's own, from one or two networks, and are labelled so.

### 6.7 The fast rules in three dimensions (part F; added after the design, 2 December)

**Why.** Part D tests the fast rules in a 2-D slice in which every segment of the honeycomb is a
disc at its midpoint, a construct (section 9 listed it as a limitation: "the fast necrosis rules
were tested in two dimensions only"). Here the same networks lie flat in a slab of tissue and every segment is a
cylinder along its whole length, junctions included.

**Model** (`scripts/aps_slab3d.jl`). The networks, width draws, driving pressures and cascades of
part D. The slab is part D's slice (2.12 by 2.02 mm) by 140 um, with the network in its middle plane
and no flux through its faces, which is the same as a stack of identical networks 140 um apart; the
length of vessel per volume of tissue is then within about 7% of the disc construct's (one 150-um
segment per 19,500 um^2 of slice there; 0.0077 per um of network plane over 140 um here). The
reference: the oxygen equations of step 3 in 3-D on cubic cells of 4 um (530 x 505 x 35, 9.4 million),
every perfused segment's lumen (the cells within 10 um of its centre line) held at the wall pressure,
solved from the 20-um field as a start (to 1e-6 mmHg a sweep). The fast rules, set as in part D on
one straight vessel: the 20-um grid (106 x 101 x 7 cubic cells; every perfused segment the line of
cells it passes through, held at the effective pressure of `calibrate_coarse_3d`, at both ends of its
ring) and the distance rule (tissue farther than the reach R of one vessel from every perfused
segment's centre line). Scored: the tissue whose nearest segment (in the plane) is one of part D's
inner segments, lumens left out. Fixed walls (60 mmHg / 7.0 mmHg/s and 26 mmHg / 10.7 mmHg/s), as
in the test of part D; the blood-borne oxygen of part E is not carried into 3-D here.

Two differences from part D's discs: a clotted segment's lumen is tissue here (in part D it was
inert), and two thirds of the honeycomb's segments run at 60 degrees to the grid, so on the 20-um
grid they are staircases of cells, while `calibrate_coarse_3d` is set on a segment along an axis.

**Results** (16 width draws; every segment open, TF 100 um at fixed pressure, TF 150 um at fixed
flow; both oxygen value sets; 96 cases; `results/aps_slab3d.txt`). Against the 3-D reference, after the
cascade (32 cases per value set; part D's tolerances: bias within 2 points, limits of agreement within 5):

| | 20-um grid (bottom of its ring) | 20-um grid, top of its ring | distance rule |
| --- | --- | --- | --- |
| default values (60 mmHg, 7.0 mmHg/s) | bias -0.33 [-0.44, -0.22], limits -0.85 to +0.19, all within 5: within | -0.84 [-1.03, -0.64], limits -1.75 to +0.06: within | +5.09 [3.98, 6.19], limits +0.43 to +9.75, 46.9% within 5: outside |
| rat-carcinoma values (26 mmHg, 10.7 mmHg/s) | -0.58 [-0.72, -0.43], limits -1.20 to +0.04: within | -2.46 [-2.65, -2.26], limits -3.38 to -1.54, all within 5: outside (bias) | +10.27 [8.86, 11.66], limits +3.90 to +16.63, 12.5% within 5: outside |

- With every segment open: with the default values the 3-D reference, the 20-um grid and the distance rule all find 0.0% anoxic; with the rat-carcinoma values the reference and the grid 0.0%, the distance rule 16.9%.
- The 3-D slab against part D's 2-D discs on the same draws (a comparison, not a test: the geometry and
  the scored tissue differ): with the default values 0.0 against 0.0% with every segment open, 16.0 against 16.8% after the cascade at fixed pressure and 11.3 against 12.0% at fixed flow; with the rat-carcinoma values 0.0 against 0.0%, 33.4 against 35.1% and 29.4 against 31.2%. The slab leaves slightly less tissue anoxic than the discs, by 0.7-1.8 points.
- Every 3-D solution converged (1 of 1 check). The first full run was stopped by a time limit of the
  machine after 78 of its 96 cases, before it wrote its files; it was run again from the start, and the
  78 cases it had finished came out the same to every printed digit.

So in three dimensions the 20-um grid holds at the bottom of its calibration's ring of cells with both
value sets, and at the top of the ring with the default values; with the rat-carcinoma values its top
of the ring calls too little tissue anoxic, bias -2.46 [-2.65, -2.26] with every case within 5 points, just outside the bias tolerance: the only
time in parts D to F that the grid misses the bias or limit tolerances (part D's reading of Dice draw by
draw aside, section 6.4). Probably because two things differ from its calibration: two thirds of the
segments run at 60 degrees to the grid and become staircases of cells, while `calibrate_coarse_3d` is set
on a segment along an axis; and with the rat values a vessel's reach (88 um) is short, so the stairs
matter more. This was not tested further. The grid's verdict in part D required the tolerances at both ends of the ring
(section 2), so in 3-D the grid passes with the default values and misses, narrowly, at one end with the
rat values. The distance rule fails with both, far more with the rat values, and with every segment open
it calls tissue anoxic that the 3-D reference finds oxygenated.

## 7. Pictures

`figures/aps_figure.svg` is the abstract's figure, drawn by `scripts/aps_figures.jl` from the result
files:

- **A.** Vessels lost against the length of vessel wall exposing TF, in the 600 honeycombs: each
  vessel counted alone (grey, the control), the network at a fixed flow with clots one by one
  (orange) and at a fixed pressure difference (blue). Line: mean; band: 95% bootstrap interval of the
  mean, narrow at n = 600.
- **B.** Vessels lost at 100 um of TF against the number of segments of a three-dimensional lattice
  (1,332 to 1,001,275), one point per network and a line through the means, at a fixed pressure
  (blue) and a fixed flow, clots together (green), against each vessel alone (grey), with the time the
  cascade of the largest network took at each drive.
- **C.** The anoxic share of the scored tissue by each fast rule against the detailed model, one point
  per case: the distance rule (violet) and the 20-um grid (aqua, at the bottom of its calibration's
  ring of cells); circles the vessel arrays (192 cases), triangles the networks after the cascade
  (the design's 256 cases), default oxygen values. Added after the design: squares, the same networks
  after the cascade with the oxygen carried by the blood (part E, 128 cases; the reference is then the
  blood-borne model, against which the distance rule falls below the line), and diamonds, the networks
  lying flat in a 3-D slab (part F, 32 cases, default oxygen values; the reference is the 3-D model). The dashed line is
  agreement.

`figures/aps_panel_a.svg` to `aps_panel_c.svg` are the same panels alone, `aps_panel_d.svg` the cost
of one flow solve and of the cascade at each drive against the size (both axes logarithmic), and
`aps_panel_e.svg` (part E) the anoxic share after the cascade counted per vessel, with fixed walls at
60 mmHg and with blood-borne oxygen, mean and 95% bootstrap interval over the 64 networks, with the
condition it holds under (human blood entering at 60 mmHg, assumed; the networks' perfusion), for the
poster. The
colours were checked for colour-blind separation (blue and orange as neighbours on a line chart; aqua
and violet as every pair of a scatter); grey is kept for the control. Every curve is named in a key
and next to its end; no text is coloured. The figures say "clot spread" where these notes say "the
cascade" (the abstract's readers would take "cascade" for the coagulation cascade).

## 8. Independent checks

The new code and results were reviewed on 29 and 30 November by agents that had not written them:
three code reviews (the solvers and networks; the oxygen rules; the statistics and the scripts),
four independent recomputations with their own programs (part A; the oxygen numbers; part C; and,
in the final audit, the detailed model on the networks of part D), skeptics for the findings, audits
of the abstract and of these notes against the result files, and checks against the APS rules.

**The oxygen rules** (`src/necrosis.jl`, `src/oxygen3d.jl`). Checked and found correct: the distance
transform (exact against brute force on 1,428 random masks in two and three dimensions); the distance
rule's conventions; the cord solver (against an independent shooting solver: critical radius within
0.01 um, rim within 0.1 um, for both parameter sets at 20-60 mmHg, and against the exact zero-order
formulas); the three-dimensional solver (each cell's update is the positive root of its equation, the
same as in two dimensions; against an independent sparse Newton solve to 9e-13 mmHg; the threads
cannot race, and a serial copy with the layers in random order gives the same field bit for bit); its
stopping rule. Recomputed and agreeing: both reaches, both effective pO2 values, all 192 coarse-grid
shares of the arrays, the cords and the radial label radius. Found and fixed:

- *The coarse grid's calibration compared two discs of different area* (173,072 against 174,800 um^2
  of tissue), so the matched anoxic area carried the difference, and the effective pO2 came out on the
  next ring of cells: 64.76 instead of 64.28 mmHg. It was changed to match the oxygenated area, which
  does not depend on the disc. The recomputation of the oxygen numbers then found that taking the
  first ring at or above the target overshoots by almost a ring where the target lies just above a
  ring: with the measured values the two-dimensional grid took 69 cells (13% over a target of 61.2)
  where 61 cells (0.4% under) were available, at 29.86 mmHg, while the three-dimensional grid, whose
  target came from the radial solver, took 26.82 mmHg; and that inside a ring the arrays' results
  still move (the coarse grid's bias on the arrays with the measured values goes from +1.1 to -1.8
  points across the 61-cell ring, every value within the tolerances). Both grids now take the ring
  nearest one target, the radial solver's (section 3.4), and every comparison is reported at both
  ends of the ring. This moved the default value to the 161-cell ring (61.44 mmHg; 64.28 mmHg is now
  its top).
- *The reach on cells of 4 um was set with the vessel on a grid node*, the smallest lumen a 10-um
  vessel can have there (16 cells, against 16-21 for vessels placed anywhere), so it was 2.3 um short.
  It is now the mean over 16 placements (144.6 um on cells of 4 um, 145.1 um on cells of 2 um).
- *In the three-dimensional grid of part C every node lay exactly on a cell face*, and rounding sent
  four of the slabs to the other side (rings 80 and 120 um apart instead of 100). The grid now starts
  half a segment before the first node.
- *A sentence of these notes was wrong*: the rim-to-critical-radius ratio is independent of the
  consumption and the surface pO2 only for a zero threshold and a cord much wider than its rim (in a slab
  the ratio is 1; section 6.5).
- *Documented*: one vessel's coarse map changes in whole rings of cells, so an effective pO2 stands
  for its ring (with several vessels the results still move within it, and the grid is judged at
  both ends, section 3.4); the three-dimensional grid is calibrated for segments along the axes, and
  `segment_cells` can miss cells an oblique segment clips.

**The solvers and networks** (`src/bignet.jl`, `src/vesselnet3d.jl`, the changes to
`src/vesselnet.jl`). Checked and found correct: the conjugate-gradient flow against the direct solver
on 360 random sets of open segments over six networks (113 of them with no way through) and in hand
cases; the assembly of the sparse matrix; the cascade with conjugate gradients against a replica with
every flow solved exactly by sparse Cholesky, with the same blocked sets, rounds and losses at every
size from 12^3 to 110^3 and in every draw (so the growth of the fixed-pressure losses with size is not
a solver artefact); the 10^6-segment flow (true relative residual 9.705e-13; flows within 7.5e-10 of
the largest of the exact solve); the share by distance against brute force; the lattices' degrees and
connectedness; the random cuts (a uniform shuffle; the bisection equals taking segments out one at a
time). Found and fixed:

- *The scored segments of a lattice* were decided by exact comparisons of floating-point midpoints on
  the boundary, which let a boundary layer in at one end for some sizes (for an 8 x 4 x 4 lattice, 48
  scored instead of 44). No size used by the scripts was affected. Now with a tolerance, and tested.
- *The conjugate-gradient iteration stopped on the residual it updates*, which can drift from the true
  residual after a start far from the solution (a start at 10^6 times the solution reported 9.9e-13
  where the true residual was 2.6e-9). It now computes the true residual and restarts.
- *The check that a network has a way through* compared a number at rounding level with zero, so the
  error was raised or not at random for a network cut in two (no script builds one). It is now
  structural.
- *Documented*: the share by distance is a share of the box, lumens (about 2%) included; with conjugate
  gradients on 10^5 segments or more, `no_flow` can miss a few stagnant segments (no reported number
  depends on it); the header of `src/bignet.jl` named a function that does not exist; these notes
  called the random cut "the bond-percolation point".

**The statistics and the scripts** (`src/stats.jl`; `scripts/aps_*.jl`). Checked and found correct:
the quantiles (type 7, against an independent formula), `describe`, the Wilson interval (against the
closed form for every k up to n = 60), the exact sign-flip p (against brute force on 65 random vectors
and hand cases) and its random branch, the bootstrap (its coverage is 0.95 over 400 normal samples);
in the scripts, the 79 scored segments, "lost" (clotted or left without flow), the split
first + later + left without flow = lost as whole counts in every draw, the independence of the three
sets of draws, the cluster bootstrap of the necrosis rules (whole draws resampled), the January count
(`redistribute = false`) and the scored box at scale. Found and fixed (none changed a verdict):

- *The 2-D and the 3-D lattice were compared as if their draws were independent.* Both have 592
  segments and part B draws every network's widths from one seed, so draw p gives both the same
  multipliers (their losses correlate, r = 0.46). The comparison is now paired: -1.2 points
  [-3.0, 0.6], where the unpaired interval was [-3.6, 1.2]; and the words "no detectable difference"
  now follow from the interval instead of being printed whatever it shows. At every TF length and
  drive (21 paired comparisons, Holm-adjusted) none either (smallest adjusted p 0.13).
- *The necrosis rules' network test pooled the January count's cases with the cascade's* (the
  January cases are 0% for the full model, so the pooled bias was diluted: distance rule +3.3 pooled,
  +6.4 after the cascade alone, in the first runs). The design's test set is the networks after the cascade, and it also
  named a fixed-flow case (clots one by one, TF 150 um) that had not been run; it is now run, and the
  verdict is on the design's set of 256 cases; the pooled numbers are reported as secondary.
- *Labels at scale*: "fixed flow" there means clots together (part A's headline fixed flow is one by
  one), and the 7.8 min quoted for the largest network was the flow solve and the fixed-PRESSURE
  cascade with three maps. Both are now labelled, and each drive's three stages are timed apart.
- *A fixed sentence contradicted the numbers above it*: at a fixed total flow the excess over the
  January count is mostly segments left without flow, but not only (at 100 um, 7.4 of the 10.4 points
  are left without flow and 3.0 are more clots). The summary now prints the split from the data.
- *p values and the design's Holm correction*: the summary's sign-flip p used 10,000 resamples (its
  floor, 1/10,001, was printed as "< 0.0001") and no p value was adjusted. For the H1 comparisons the
  summary now uses the seeds and the 100,000 resamples of part A (so those intervals are part A's; its
  lower-bracket comparisons keep their own seed and 10,000 resamples, which moves one end by 0.1 point,
  section 6.1), and Holm-adjusted p values are printed in part A (over the p values of each part) and
  in the summary.
- *The criteria count mixed criteria written at different times.* Each verdict is now labelled: set
  before the comparisons, written after the pilot (H1), or added after the design (the measured
  oxygen values; the Tannock check, whose design test used the cell models at 40 and 60 mmHg).
- *Part 4's agreement of the three sets* was checked in standard errors; the design's wording was
  "within 2 points". Both are now printed: the largest difference is 2.04 points (TF 150 um, fixed
  flow, one by one), so the design's wording is narrowly not met, while 2.54 standard errors is
  within the 3.5 allowed.
- *Random cuts of the diamond* were not checked against the design's criterion; they are now run on
  diamonds of 612 to 23,200 segments: 58.6, 59.0, 59.9, 60.3 and 60.4%, within the design's 2 points at the largest size (the endless lattice: 61.2%).
- *Smaller items*: the cell-reference seeds of the summary differed from part D's (the same bias had
  two intervals); the within-5-points shares had no Wilson interval; the Prayson criterion as written
  (the admissible TF lengths per counting) was not printed; part A's random shuffle lacked the guard
  against a uniform draw of exactly 1.0 (probability about 3e-10 over the part); all fixed.
- *Stale numbers*: the necrosis results had been run before the calibration fixes, and the scale run
  before the script that writes its coarse-grid file. Every script was run again (section 13).

**Recomputation of part A**, with an independent program (own sparse-Cholesky flow, own cascade loop,
a graph test for "left without flow", own width generator and threshold, which equals the script's at
all 901,800 evaluations): all 36,000 rows of the result file agree in every count (blocked, first,
later, left without flow, way through, rounds), and the flows and pressure rises to 3e-13; every
number of section 6.1 reproduces. Found: *the Prayson calibration at fixed pressure was misplaced by
the straight line drawn between TF 50 and 75 um*, where the mean curves bend: the crossing is at
61.7 um, not 59.9, and the matched ratio 1.86 [1.81, 1.92], not 1.98. Part A now also runs TF lengths
1 um apart from 50 to 100 um (part 8) and the summary reads the crossings on that grid: the fixed-pressure crossing at 61.6 um [60.5, 62.7] and its ratio 1.86 [1.81, 1.92]; the fixed-flow
ratio stays 1.61 [1.56, 1.66].
The recomputation also traced the 2.7-3.2-point gap to the step 7 reviewer's own draws: setting the
77 1/s mean over all 167 segments instead of the 79 scored ones gives 41.0 / 68.0 / 87.8% at 100 /
125 / 150 um, which matches that reviewer within its standard error; the normalisation is a choice
worth about 3 points at 100 um.

**Recomputation of the oxygen numbers**, with independent programs (a one-dimensional shooting
solver; a two-dimensional finite-volume solver with Newton steps and a sparse LU factorisation, with
the package's cell conventions; the arrays' geometry, draws and distances rebuilt): the single-vessel
radii (143.2 and 86.8 um at the crossing, 143.3 and 86.9 by the package's convention of the first
ring's centre, which reads up to 0.1 um high), the cords (every critical radius and rim to 0.1 um),
the ratios, both reaches on both grids at one and at 16 placements (to 1e-13), every distance-rule
share and every coarse-grid share of the 384 array cases, and the detailed model's share in four
array cases (identical cell counts). Found, besides the calibration above: the notes explained the
coarse grid's bias with the measured values (-1.81 points) by the grid being coarse against the
gradient, which the data do not support (it is set by where the effective pO2 sits inside its ring,
about -0.94 points per mmHg), and said the maps were the same across a ring, which holds for one
vessel only; both are corrected (section 3.4). A sentence of these notes, of the summary and of a
test comment put 1/sqrt(2) in a slab, where it belongs to a cord much wider than its rim (in a slab
the ratio is 1); corrected.

**Recomputation of part C**, with independent programs (sparse Cholesky flows; an own cascade with
an exact test for a way through; for the fixed-pressure cascade at 10^6 segments, a solver that
prunes dead ends and merges chains in series, checked against the plain solve to 1e-13; brute-force
distances; for the anoxic shares, an independent distance test on the script's own points, and
independent points and a 4-um grid on the first draw): the segment counts at
every size (n^2(3n+1)/4, from the construction; 1,001,275 at n = 110), three segments at every
junction and one connected network at every size, the scored set (828 and 4,700 segments at n = 12
and 20), the conjugate-gradient flows (7.6e-11 of the largest flow at n = 20, 7.5e-10 at n = 110,
with the same January decisions), every lost share and every round count of all 15 networks at both
drives and for the January count (the 10^6-segment fixed-pressure cascade: 99.363871% in 130 rounds,
a way through left), all 18 anoxic shares at n = 12 (by the distance test; the six of the first draw
also on independent points and the 4-um grid), and the arithmetic of the cost slopes and the
extrapolations, on the timings of the run before the final one (cascade N^1.72 and 403 min, where
the final run gives N^1.69 and 363 min). Found:
the script's header told to run it with `-t auto`, which would time the coarse grid's maps on all
threads (the results reported were run on one); and the docstring of the scored set described it
wrongly (the set itself is right). Both are corrected. Not checked: the coarse grid in three
dimensions and the timings themselves.

**The skeptics.** Each finding sent on, and every disagreement between a recomputed and a reported
number, went to a separate agent told to refute it by reading the code and running a minimal case.
Of the code reviews: the oxygen rules' two (the disc areas of the first calibration; the ratio of rim
to critical radius) were confirmed; of the solvers', three were confirmed for the code as reviewed but
already fixed when checked (the scored set at a boundary, a sentence about random cuts, a scored
count), and one was confirmed and judged negligible (with conjugate gradients at 162,900 segments
`no_flow` misses 2 of 37,305 stagnant segments; no reported number uses it); all fifteen of the
statistics-and-scripts review were confirmed (they are the list above). Of the recomputations: the
Prayson calibration at fixed pressure was confirmed with its two numbers (the range of ratios is
1.6-1.9, not 1.6-2.0), and so were all five sent on from the oxygen recomputation (the explanation of
the measured-value bias, the claim that the maps are the same across a ring, and three numbers of the
earlier runs that the final runs replace). Not sent to a skeptic, and fixed or corrected directly:
the solvers' review's drift of the conjugate-gradient residual and its rounding in the way-through
check (both now tested), the oxygen recomputation's choice of ring (69 against 61 cells) and its
1/sqrt(2) sentence, and the part C recomputation's two findings (the `-t auto` header and the
docstring of the scored set), which are documentation; that recomputation found no disagreement in
any number.

**The final audit** (30 November, after the final runs), by agents that had not written the code,
these notes or the abstract: an audit of every number and claim of the abstract against the result
files; an audit of these notes against the result files and the design; a check of the abstract
against the APS rules and the January abstract; three reviewers who scored it (a physiologist, a
methodologist and a digital-twin engineer: 43.5, 45.5 and 48 of 60, all three would accept); a new
independent recomputation of the detailed model on the networks of part D, with a skeptic; and a
last check of the abstract as revised.

- *The abstract.* Every number traced to a line of the result files and recomputed from the CSVs to
  the printed digit. Fixed: the fast rules' bias ranges had pooled the January arrays into a sentence
  about networks (-1.8 to +1.7 and +2.8 to +8.9; on the networks, -0.7 to +1.7 and +6.5 to +8.9); the
  anoxia numbers now name their oxygen values and drive, and the measured values are marked as added
  after the design; the pilot is named as 200 of the 600 draws; the conclusion is limited to two
  dimensions and lists network size and the oxygen values among what sets the answer; the scale
  result gives its number of networks, its volume and the cost at both drives; the disc layout and its
  spacing are named; the junction result is given both ways (14 points with shear rates as uneven, 4.5
  with the same width spread); the word "cascade", which a reader takes for the coagulation cascade,
  is no longer used (in the figure either). The deliverable's count had been of the paragraphs run
  together; it now counts what is pasted (the title and the body as one paragraph) and the bytes. The
  APS check found every required part, every abbreviation spelled out at first use, standard units,
  and no sentence the same as or close to one of the January abstract. The last check of the revised
  text found no wrong number; from its first-time reader: the match to glioblastoma's 10.7% is on the
  network's clotted share (not on the vessels counted alone, which would give other ratios), the
  junction result names which spread each number holds equal, and the oxygen sentence is split in two;
  from its fact check: the bias ranges are marked as pooled over the four network conditions (by
  drive, the grid's fixed-flow bias with the measured values is +2.04 at the bottom of the ring) and
  the pilot as the first 200 draws. The text submitted is 3,175 characters, 3,195 bytes, under 3,200
  however the form counts.
- *These notes.* Corrected: two stale intervals (6.4); the diamond's excess, which misses H1's
  criterion under both drives with the same width spread (6.2, 11); what was known when H2 was
  written, and when the twin-first backbone was chosen (section 2); the analyses the design named but
  that were not run, now listed (section 2); the Dice criterion, which the design wrote per draw and
  the verdicts read as a mean over the cases (the summary now prints both; read by draw, the networks
  with the measured values miss it once, section 6.4); the 240-um row of the cell comparison; the
  skeptics' accounting and the scope of the part C recomputation (above); the biological variables,
  now named per source and checked against Tannock's full text and Prayson's abstract (section 12);
  the limits of the oxygen supply (section 9); and smaller wordings.
- *The detailed model on the networks of part D*, recomputed with an independent program: its own
  4-um cells, discs, scored mask and label, and the Michaelis-Menten diffusion solved by Newton's
  method with a sparse direct solve to a residual of about 1e-13 mmHg; the networks, the widths, the
  threshold and the cascade came from the package, and every rebuilt lost share equals the result
  file's (also in all 576 network rows of each file, rebuilt without an oxygen solve). The sample of
  512 cases was fixed before any reported share was read: every condition but the January count at 75
  and 125 um on 16 draws per value set, and the abstract's cascade cases (and, with the measured values,
  its January counts) on all 64 draws. 511 cases equal the result file cell for cell; the last differs
  by one cell (0.001 points), because the package's oxygen solver stops one cell short of the
  converged answer there (its own rerun gives the file's value), which moves that mean by 2e-5 points.
  The six headline means reproduce exactly: 21.60, 10.93, 38.35, 30.55, 4.57 and 10.03%. The default
  January counts and the open networks were recomputed on 16 draws, not 64. A skeptic with a third
  solver of its own reran 6 of these cases bit for bit, and 8 the sample had left out (the January
  counts at 75 and 125 um among them) equal to the result file; it found only slips in the report.
  This check uses the package's discretisation, so it shows that the files hold what the model gives,
  not that the model is right: the 2-um check (section 6.4) covers the grid, and section 9 the
  modelling choices.

**Parts E and F** (2 December, after the design; agents that had not written the code).
- *Independent recomputation of part E* (workflow wf_be08ec9e-9b9): a separate program, written without
  `src/o2transport.jl`, solved six cases (draws 1 and 2; every segment open, fixed pressure TF 100 um,
  fixed flow TF 150 um) with its own tissue solver (Newton with sparse Cholesky), its own Hill curve,
  its own order through the network and all walls at once by a semismooth Newton method. The anoxic
  shares agree exactly and every wall and tissue cell within 1.1e-3 mmHg; restarted from other walls it
  reaches the same solution (section 6.6).
- *Code review of part E* (six findings, each sent to a verifier): a crash when a cascade leaves no inner
  segment perfused (fixed before the full run), stale quick-run files from before a fix (removed), a
  comment calling a fixed slope "learnt" (corrected), the missing notes (this section and 6.6), and two
  that the verifiers found already fixed.
- *Physics review of part E* (thirteen findings, each sent to a verifier; aps/review/flowo2_physics/
  FINDINGS.md): how each was handled is at the end of section 6.6. The largest: the networks' perfusion
  is about a tenth of glioma's, which sets most of part E's anoxia; part E's numbers are therefore
  quoted only with it, and the budget script shows how they move with it.
- *Audit of the abstract* (workflow wf_a880fdee-2f9): a fact checker, an APS-rules reader and a cold
  physiologist reader, each finding checked by a verifier. It reported 22 findings on draft 9, and six were verified before the audit was stopped, the text having moved on: the 150-um slab missing beside the perfusion (real), distance-rule biases quoted from value sets the draft no longer named (real), part F's verdicts stated before its run had finished (real), '10.7% of vessels' without 'network' (real), the junction sentence without its drive and spread (real), and 'oxygen supply set the level' (judged defensible). The real ones, and most of the others (standard deviation spelled out, the slab's networks named as 2-D, 'perfused-vessel', the count in bytes), went into the final text, which a second check then read. The final text was then read by a fact checker, a reader for these rules and a physiologist (workflow wf_bf91dbce-e82). None found a wrong number. All three asked for the same three clarifications, which the submitted text has: part F's test named 'slab', since the abstract's '3-D' means the lattices; 'clots kept' with the numbers at glioma's flow; and part E's 150 um called a depth, not a slab. Also applied: the distance rule's biases labelled with their oxygen values (60 mmHg), and its figure at glioma's flow left out of the sentence that sets it against the 20-um grid, which was not run there; the consumption labelled as O2 use; the 26-mmHg values labelled as rat-tumour values; and the fixed-flow runs at scale marked post hoc (section 2). The first verifier confirmed the 'slab' point; the other verifications were still running when the package was built.
- *Part F* had no review of its own: its reference is the 3-D solver of part C, checked against an
  independent sparse Newton solve (above), and the final check of the abstract read its numbers. Its
  first full run was stopped by a time limit of the machine after 78 of its 96 cases, before it wrote
  its files; the rerun gave those 78 cases again to every printed digit.

## 9. Limitations

- **Idealised networks.** Honeycombs, a lattice of chains and a diamond, with log-normal widths.
  Real tumour vessels have their own pattern of junctions, lengths and widths, and arteriolar inputs
  at a few points. The percentages of vessels lost are for these lattices.
- **The drive is unknown.** A fixed pressure difference across a whole block, half of it upstream,
  or a fixed total flow; they bracket the answer, and at fixed pressure the answer grows with the size
  of the block (sections 6.1 and 6.3).
- **Onset counted as blockage**, as in step 7 and the January abstract. Step 4 suggests a vessel
  with the whole patch on closes within seconds, but the rule is for plasma, without platelets.
- **Clot timing** (together or one by one) brackets how fast a clot closes against how fast the flow
  changes.
- **The fast necrosis rules were tested in two dimensions and in a slab**, against the oxygen of step 3
  on 2- or 4-um cells: in two dimensions on networks laid out as crossing discs (part D), and, after the
  design, with the same networks lying flat in a 3-D slab of tissue as cylinders (part F, section 6.7).
  They were not tested in a network that branches in three dimensions: the three-dimensional coarse grid
  of part C is the same method calibrated on one vessel, without a detailed three-dimensional reference
  on those networks.
- **Oxygen supply is all or nothing in parts A-D.** Every perfused vessel holds the same wall pO2
  whatever its flow, and a vessel without flow supplies none: there is no oxygen carried along a vessel,
  no haematocrit and no fall of pO2 from inlet to outlet. So the anoxia there comes only from vessels
  switching off. Part E (section 6.6, added after the design) carries the oxygen in the blood; see the
  next item for what that brings in. In the necrosis networks every
  disc is 10 um in radius at its segment's midpoint whatever the segment's drawn width, so narrow
  segments supply as much as wide ones. The spacing of the discs (130 um between neighbours) against
  the oxygen reach of one vessel (145 um with the default values, 88 um with the measured ones) is
  what decides whether tissue goes anoxic.
- **The oxygen budget of part E is set by choices, not measurements.** With oxygen carried by the blood
  the anoxic share follows how much oxygen the blood brings against what the tissue would use, and in
  the disc construct that rests on the networks' flow (part D's 77 1/s, entering on one side and crossing
  at least 17 segments in series) and on the depth of tissue each segment feeds (the slice stands for a
  slab one segment long, 150 um). The perfusion is then 3.1 mL/100 mL/min, about a tenth of PET
  values in viable glioma, and the blood brings 0.60 of the slab's full use. With the flows raised to glioma's perfusion (9-14 times, the cascades' clots kept) the excess of blood-borne over fixed walls falls from 13.1 and 11.1 to 2.1 and 1.7 points. The shares move with
  the slab, which enters only as depth / flow (100 to 200 um: 0.1 to 11.4% with every segment open, 27 to 39% and 20 to 26% after the cascade), and with the haematocrit (0.20 instead of 0.45: 41-65% after the cascade,
  50% with every segment open) far more than with the inflow pO2 above 60 mmHg (about 1 point). The
  inflow of 60 mmHg is part D's wall value, not a measurement. Left out: the resistance between blood
  and tissue (-4.1 to +0.4 points where tried), the uneven split of red cells at branches (about a point,
  direction not established once viscosity follows the haematocrit), the 160-um margins charged to the
  edge segments' blood (the shares about 0.5-0.8 points too high on average; the perfusion over the
  network's own tissue about 4.1 rather than 3.1 mL/100 mL/min); section 6.6 gives the runs.
- **Anoxic is not necrotic.** The label of step 3 (0.7 mmHg) stands for necrosis; the cells of step 5
  showed that how much of that tissue dies depends on how much cells short of oxygen cut their use.
- **The measured oxygen values and the histology are not from glioma**, and the cords' surface pO2 is
  unknown.
- **One run per size** for the timings, on one thread of a shared machine.

## 10. Measurements that could decide

1. How the vessels of a glioblastoma are joined: segments per junction, lengths, widths, in three
   dimensions (from imaging of the vessels of resected tissue or of animal models).
2. Whether the pressure or the flow is held when vessels in a tumour clot.
3. Whether clotted vessels in a section lie in connected runs (the cascade) or scattered (the January
   count).
4. Vessel-wall pO2 and oxygen consumption in glioblastoma.
5. The width of the living rim around necroses in glioblastoma, against the distance to the nearest
   perfused vessel.

## 11. What may and may not be said

May be said:

- In these networks, with the rule of step 2, shear rates as uneven as in the January arrays and
  clotting onset counted as the loss of the vessel, the January count underestimates the vessels
  lost by more than 5 points at TF lengths of 100 and 150 um under every drive and order tested in
  the honeycombs and the lattices with 3 vessels per junction; at 100 um, 44.4% against 12.3% at
  fixed pressure and 22.6% at fixed flow (600 networks). With 4 per junction (the diamond) the
  excess at 100 um is 4.5 [4.2, 4.9] points at fixed pressure and 1.8 [1.7, 2.1] at fixed flow one
  by one with the same width spread, and 13.7 [13.0, 14.3] and 5.1 [4.8, 5.5] with shear rates as
  uneven: H1's criterion holds there only at fixed pressure with shear rates as uneven (section 6.2).
- The network loses more than the January count in every condition tested, including the lower
  bracket of step 4; how much more depends on how many vessels clot to begin with (TF length, and
  whether onset closes a vessel). At the TF lengths that give glioblastoma's 10.7% of thrombosed
  vessels, 1.6-1.9 times as many.
- How many vessels meet at a junction changes the answer more than the dimension does; three
  dimensions against two made no detectable difference (-1.2 points [-3.0, 0.6], paired on the same
  width draws).
- At a fixed total flow (clots together) the excess was similar in every network from 1,332 to
  1,001,275 segments (18-20 points, one to three draws per size);
  the cascade of the largest network took 1.7 min at fixed flow and 7.4 min at fixed pressure on one
  processor core (with the flow solve and one anoxic map, 1.8 and 7.5 min).
- In these networks the tissue left without oxygen comes from the cascade (all of it with the default
  oxygen values, most of it with the measured ones): with 100 um of TF at a
  fixed pressure (clots together), 21.6% of the scored tissue against none for the January count on
  the same 64 draws, and with 150 um at a fixed flow (clots one by one), 10.9% against none
  (detailed oxygen model with the default vessel pO2 of 60 mmHg, two dimensions, crossing-disc
  layout). With the oxygen values measured in a tumour (26 mmHg at the wall, 10.7 mmHg/s; added
  after the design): 38.3% against 4.6% at fixed pressure, clots together, with 100 um, and 30.6%
  against 10.0% at fixed flow, clots one by one, with 150 um, higher in every one of the 64 networks.
- The oxygen equations on 20-um cells, with one effective vessel pO2 set on a single vessel, reproduce
  the detailed model's tissue below 0.7 mmHg within the tolerances fixed before the comparison, in
  two dimensions, on arrays and on networks, at both ends of its calibration's ring of cells (and with
  the measured oxygen values, a test added after the design, with Dice read as the mean over the
  cases; read by draw, one of the 64 network draws falls to 0.792 at the top of the ring); the
  distance to the nearest perfused vessel does not, because it ignores oxygen that converges from
  several vessels.
- With oxygen carried by the blood (added after the design; human blood entering at 60 mmHg, part D's
  wall value, not measured), in these networks, whose perfusion is about 3.1 mL/100 mL/min (a
  tenth of PET values in viable glioma) on a 150-um slab: 34.7% of the scored tissue anoxic after the
  cascade at fixed pressure (TF 100 um, clots together) and 22.0% at fixed flow (TF 150 um, one by
  one), against 0% for the January count with fixed walls on the same 64 draws (the January count was
  not run with blood-borne oxygen), and 2.1% with every segment open; 13.1
  [11.3, 14.7] and 11.1 [10.1, 12.0] points more than with fixed walls at 60 mmHg, which is the
  direction the construction fixes (no wall can be above the inflow); after the cascade uniform walls at the network's mean vessel pO2 (22-28 mmHg) give 89-95% of that excess (the first 16 draws), so it comes mostly from the lower mean, which is the fall along the flow averaged, and little from where the low vessels sit. Always with the
  perfusion and the slab: these shares follow the oxygen budget (haematocrit 0.20: 41-65%), and with
  the flows raised to glioma's perfusion (clots kept) the excess over fixed walls is 2.1 and 1.7 points.
- The 20-um grid, run with the same blood, met part D's tolerances against blood-borne oxygen with the
  default values (64 draws) and with the rat values at 35 and 50 mmHg (16 draws), at both ends of its
  ring; the distance rule did not (-4.7 points with the default values, -7.7 and -22.1 with the rat
  values, at the networks' own perfusion). Its error is negative there because its reach was set for
  60-mmHg walls and the blood holds less; with its reach matched to the blood, or at glioma's perfusion,
  it calls too much anoxic again (section 6.6).
- In a 3-D slab with the 2-D networks lying flat in it (added after the design; fixed walls; 16 draws), the 20-um grid met part D's tolerances against the 3-D oxygen with the default values at both ends of its ring and with the rat-carcinoma values at the bottom of its ring, and missed the bias tolerance at the top of its ring with the rat values (-2.46 against 2); the distance rule failed with both (+5.09 and +10.27), and with every segment open and the rat values it called 16.9% anoxic where the 3-D reference found none.
- With oxygen values measured in a rat tumour and no fitting, the oxygen physics of step 3 is
  consistent with two histological studies of carcinomas: the radius of living cords around single
  vessels, and, for a surface pO2 of 20-26 mmHg (not measured), the critical radius and rim of cords
  fed from their surface. These comparisons have little power and were not blind (section 6.5).

May not be said:

- That the vessels of a glioblastoma form such networks, or that any percentage of lost vessels is a
  prediction for a patient.
- That a whole tumour was simulated: the largest network is a block of about 1.3 cm^3. Nor that
  "the whole chain" ran at that scale: the anoxia attached to the 10^6-segment network is the distance
  rule, which failed its test; the coarse grid ran in three dimensions up to 48,400 segments.
- That the excess at a fixed flow is mostly extra clots: it is mostly vessels left without flow (at
  100 um, 7.4 of the 10.4 points; 3.0 are extra clots), and at 250 um fewer vessels clot than counted
  alone.
- That the January count is wrong by a fixed factor: the factor depends on TF length, drive, network
  size (at fixed pressure), junction degree and whether onset closes a vessel: from barely more at 25 um of TF (2.8 against 2.5%) to more
  than four times at 150 um under a fixed pressure (89.7 against 20.4%).
- That the fast rules were validated against experiments: they were tested against the detailed
  model, in two dimensions and in a slab with the networks lying flat.
- That the oxygen physics was validated in glioma.
- That a fixed vessel pO2 hiding hypoxia or necrosis is new (Lagerlof 2014; Dewhirst 1999), or that
  part E's model is new: convective oxygen transport in tumour networks is established (Secomb 1993,
  1995). At most the combination with clot spread, as a search result ("no study was found").
- That part E's anoxic shares are predictions for a tumour: they are for networks perfused at about a
  tenth of glioma values, a 150-um slab and an assumed inflow of 60 mmHg; without those conditions the
  percentages must not be quoted.
- That the model's vessel pO2 agrees with, or is validated by, measurements: the comparison with
  perivascular pO2 in a rat carcinoma is of order only (intravascular against perivascular; other blood
  and consumption); it is not a test.
- That the distance rule underestimates anoxia with blood-borne oxygen: its -4.7 points come from a
  reach set for 60-mmHg walls against blood that holds 22-28 mmHg; with the reach matched, or at
  glioma's perfusion, it overestimates again.
- That the runs with rat values model the rat tumour: only the consumption, the Hill values and the
  inflow range come from rat data.
- That the fast rules were tested in three-dimensional networks: part F's networks are 2-D honeycombs
  lying flat in a 3-D slab, with fixed walls.

## 12. APS presentation rigor: where each item is met

| Item | Where |
|---|---|
| Transparency, raw data | every case in `results/aps_*.csv`; every printed number in `results/aps_*.txt` |
| Reproducibility | section 13; fixed seeds and the package's own random generator; `expected/aps_*.txt` |
| Rigor, bias measures | tolerances for the oxygen rules set before those comparisons, and a criterion for clot spread written after a pilot, both stated with what was known (section 2); the design saved with its time, and what it named but was not run listed (section 2); paired comparisons on common draws; the January count as the control on the same draws; scoring by script, all draws reported. Blinding: none. The reviewers did not write the code, but their instructions quoted the values they were to check; agreement from separate programs is the safeguard (section 8) |
| Statistics | section 3.5: mean +/- SD, 95% bootstrap and cluster-bootstrap intervals, sign-flip tests with Holm's adjustment, Wilson intervals, Bland-Altman limits |
| Added after the design | parts E and F (section 6.6, 6.7; 2 December, after the abstract's first version): no new criteria; part D's tolerances applied unchanged to the fast rules against blood-borne oxygen and against the 3-D slab. Part E's sensitivity runs (haematocrit, inflow, rat values, depth, perfusion) were added as the reviews asked; all are reported |
| Sample sizes and replication | 600 draws (3 sets of 200 from separate seeds; they agree within 3.5 standard errors, at most 2.04 points, so the design's "within 2 points" is narrowly missed), 200 per network, 64 networks, 16 arrays |
| Controls | the January count; every segment open (no anoxia); TF lengths down to 25 um (almost no clots); random cuts; the step 7 means reproduced; the sparse solver against the direct one; the detailed model on 2-um against 4-um cells |
| Biological variables | none in the simulations; named per source: the clotting rule fitted to normal pooled platelet-poor human plasma (Shen 2008, step 2); the mean shear rate from vessels of human melanomas (Fisher 2016, step 3); the measured oxygen values from a rat mammary carcinoma in a window chamber (Dewhirst 1992, 1994); cords in a transplanted mouse mammary adenocarcinoma (BICR/SA1) in female Strong A mice aged 6-12 weeks (Tannock 1968, checked in the full text); human bronchial carcinoma resections (Thomlinson and Gray 1955); thrombi in resected glioblastomas of 96 patients, 53 men and 43 women aged 21-92 years (Prayson 2009, checked in the PubMed abstract). Sex and age enter no calculation |
| Error bars | panel A: means with 95% intervals; panel B: every network as a point (1-3 draws per size, no interval) with a line through the means; panel C: every case |

## 13. Reproduce

From the package folder (Windows PowerShell: the same commands with `scripts\` for `scripts/`):

    julia --project=. test/runtests.jl                         (662 tests; about 4 minutes)
    julia --project=. -t auto scripts/aps_cascade.jl           (part A, 7 checks; about 4 minutes; results/aps_cascade.txt, .csv and _fine.csv)
    julia --project=. -t auto scripts/aps_net3d.jl             (part B, 3 checks; about 22 minutes on 3 threads of a 4-core machine)
    julia --project=. scripts/aps_scale.jl                     (part C, 4 checks; about 41 minutes on one core and 1 GB of memory; no -t)
    julia --project=. -t auto scripts/aps_necrosis.jl          (part D, 4 checks; about 41 minutes on 3 threads of a 4-core machine shared with part C)
    julia --project=. -t auto scripts/aps_necrosis.jl measured (part D with the measured oxygen values, arrays and networks, 2 checks; about 39 minutes)
    julia --project=. -t auto scripts/aps_flowo2.jl            (part E, 8 checks; about 1 hour on 4 threads; results/aps_flowo2.txt, .csv and _sensitivity.csv)
    julia --project=. -t auto scripts/aps_flowo2_budget.jl     (part E's oxygen budget, 2 checks; about 20 minutes; reads results/aps_flowo2.csv)
    julia --project=. -t auto scripts/aps_slab3d.jl            (part F, 1 checks; 72 minutes on 4 threads; about 1.5 GB of memory)
    julia --project=. scripts/aps_summary.jl                   (seconds: every number of the abstract and the criteria; results/aps_summary.txt)
    julia --project=. scripts/aps_figures.jl                   (seconds: figures/aps_figure.svg and the panels)

Every script has a quick mode (`quick` after the script's name) that runs in a few minutes. The
scripts need `results/step7_rule.csv`, which `scripts/step7.jl` writes the first time it runs (its
quick mode is enough); part 3 of `aps_necrosis.jl` needs the cell results of step 5
(`scripts/step5.jl` and `scripts/cells_in_array.jl`) and leaves itself out without them. The
output of the runs reported here, as they came out where the code was written (the final runs of
29-30 November, after the review's fixes), is in `expected/aps_*.txt`. Every random draw comes from
the package's own generator with fixed seeds, so the numbers should come out the same on any
machine; the timings will not.
