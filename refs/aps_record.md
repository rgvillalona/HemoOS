# APS 2027 record: the abstract as submitted, its methods, its results, and how each number is reproduced

The networks side of HemoOS. American Physiology Summit (Denver, 1-3 April 2027); abstract submitted
2 December 2026, within a 3,200-character limit counting the title. The text below is the submitted
abstract transliterated to ASCII (micro sign to "um", plus-minus to "+/-", superscript to "^"); nothing
else was changed. The research notes behind it are
`refs/aps_notes.md` (long; this file is the short record). Author and affiliation lines are left out
of this file on purpose.

## Title and abstract as submitted

Per-vessel counting underestimates clot-driven vessel loss and anoxia in model microvessel networks:
rules for glioblastoma digital twins

Microthrombi started by tumor-cell tissue factor (TF) may cause glioblastoma necrosis; my earlier rule
gives clotting onset in one vessel from wall shear rate and TF-exposing length. Objective: for a digital
twin, find vessels lost as clots redistribute flow and tissue left anoxic. Hypotheses: clots lower shear
in vessels sharing their flow, so per-vessel counting underestimates loss; converging oxygen makes a
perfused-vessel distance rule overestimate anoxia.

Methods: Poiseuille flow in two- and three-dimensional (2-D, 3-D) lattices with 3 or 4 vessels per
junction (167-1,001,275 segments; mean shear 77/s). The rule was applied and flow recomputed until
nothing clotted, at fixed pressure (clots together) or total flow; lost: clotted or without flow.
Reference: 2-D oxygen diffusion with Michaelis-Menten consumption on 2-4-um grids, segments as discs
130 um apart (anoxic <0.7 mmHg); added after the design: 2-D networks in a 3-D slab; oxygen carried by
human blood (inflow 60 mmHg, assumed). Fast rules, each with one parameter set on one vessel: the
distance rule; the same equations on a 20-um grid. Tolerances (bias +/-2, 95% limits of agreement +/-5
percentage points) were set before the comparisons, the clot-spread criterion (>5 points) after a pilot
(first 200 draws). Replicate: one width draw; mean +/- standard deviation, paired 95% bootstrap
confidence interval (CI).

Results: With 100 um of TF, 600 2-D networks lost 22.6 +/- 9.1% of vessels at fixed flow (clots one by
one) and 44.4 +/- 20.7% at fixed pressure, vs 12.3 +/- 3.3% counted per vessel (paired excess 10.4
points, CI 9.8-11.0, higher in 551/600; 32.2, 30.6-33.8). If 10.7% of network vessels clotted, as in
glioblastoma, loss was 1.6-1.9 times the per-vessel count; if closure needed shear below half the
threshold, the excess at 100 um fell to 1.4-2.4. 3-D vs 2-D: no detectable difference (-1.2, CI -3.0 to
0.6); 4 per junction cut the fixed-pressure excess from 33 to 4.5-14 points. At fixed flow (clots
together, post hoc) 15 3-D networks up to 10^6 segments lost 30-32 vs 11-12%; fixed-pressure loss grew
with size, to 99.4%. In 64 2-D networks (O2 use 7.0 mmHg/s), clot spread at fixed pressure (TF 100 um)
and fixed flow (one by one, TF 150 um) left 21.6% and 10.9% of tissue anoxic with walls at 60 mmHg, vs
0% counted per vessel; blood-borne oxygen added 13.1 and 11.1 points at the networks' perfusion (3.1
mL/100 mL/min, 150-um depth) but 2.1 and 1.7 at glioma flow (36, clots kept). The 20-um grid met the
tolerances in every test but one (slab, rat-tumor 26 mmHg, 10.7 mmHg/s, upper calibration bound: bias
-2.5); the distance rule in none (60 mmHg: 2-D +6.5; slab +5.1; blood-borne -4.7).

Conclusions: In these networks per-vessel counting underestimated loss in every condition and missed
most anoxia. A twin should recompute flow and oxygen delivery as vessels clot and map anoxia by oxygen
transport (tested in 2-D and a slab), not distance; TF length, drive, size, junction degree, closure,
perfusion and oxygen values set its answers.

Funding: none.

## Methods

**The question.** The CMBE rule decides clotting onset for one vessel from its wall shear rate and the
length of wall exposing tissue factor. It assumes every vessel keeps the shear rate it was drawn, so a
clot changes nothing elsewhere. This study asks what a digital twin gets wrong by that assumption, in
vessels lost and in tissue left without oxygen.

**Flow and the cascade** (`src/vesselnet.jl`, `src/vesselnet3d.jl`, `src/bignet.jl`). Each segment
carries Poiseuille flow for its width and length; the flows into every inner node sum to zero; wall
shear rate follows from the flow. The rule is applied, the flow recomputed, and the rule asked again,
until nothing new clots. Two drives bracket a real network, which lies between them:

- **fixed pressure difference** across the network (`upstream_share = 0`): a clot takes flow away and
  nothing gives it back; clots are taken together in each round;
- **fixed total flow** (`upstream_share = 1`): the blood a clot turns away is pushed through what is
  left; clots are taken one at a time, the segment furthest below its threshold first.

A segment is **lost** if it clots or if it is left with no flow. Networks: the 2-D honeycomb of step 7
(167 segments, 79 scored), the same honeycomb periodic across, 3-D lattices with 3 vessels per junction
(up to 1,001,275 segments) and a diamond lattice with 4. Vessel widths are drawn at random; the driving
pressure is set so the mean wall shear rate over the scored segments is 77/s (human melanoma vessels,
Fisher 2016). A direct solver is used up to a few thousand nodes and a preconditioned conjugate-gradient
solver above that, each cascade round starting from the pressures of the one before.

**Oxygen** (`src/oxygen.jl`, `src/oxygen3d.jl`, `src/necrosis.jl`, `src/o2transport.jl`). The reference
is steady diffusion with Michaelis-Menten consumption on 2-4 um cells, each perfused segment a disc held
at its wall value; tissue below 0.7 mmHg is labelled anoxic. Two fast rules are tested against it, each
with a single parameter calibrated on one vessel: the **distance rule** (anoxic beyond a fixed distance
from the nearest perfused segment) and the **20-um grid** (the same equations on cells of 20 um). Added
after the design: the same 2-D networks laid in a **3-D slab** 140 um thick with each segment a
cylinder, and **blood-borne oxygen**, where the blood carries a finite amount, gives it up along each
segment (oxyhaemoglobin saturation curve) and so sets each wall value instead of a fixed 60 mmHg.

**Statistics** (`src/stats.jl`). One random width draw is the replicate. Means with standard deviations,
paired bootstrap confidence intervals over draws (2,000 resamples), sign-flip tests with Holm
adjustment, Wilson intervals for proportions, and Bland-Altman bias with 95% limits of agreement for the
fast rules. Tolerances for the oxygen rules (bias within 2 points, both limits within 5 points, at least
90% of cases within 5 points, mean Dice at least 0.8) were fixed **before** those comparisons were run.
The clot-spread criterion (a paired difference above 5 points) was written **after** a 200-draw pilot
had shown the effect, so it confirms rather than tests. Each criterion in `expected/aps_summary.txt`
carries the label of when it was written: 3 of 6 set before the comparisons were met, 4 of 4 written
after the pilot, 3 of 5 added after the design.

## Results, and where each is reproduced

Every number below is in `expected/aps_summary.txt`, which recomputes the abstract from the result files.

| Claim in the abstract | Value as computed | Script |
| --- | --- | --- |
| Vessels lost at TF 100 um, 600 draws: per vessel / fixed flow / fixed pressure | 12.3 +/- 3.3% / 22.6 +/- 9.1% / 44.4 +/- 20.7% | `aps_cascade.jl` |
| Paired excess over per-vessel counting | 10.4 points [9.8, 11.0], higher in 551 of 600; 32.2 [30.6, 33.8], higher in 596 | `aps_cascade.jl` |
| What the extra losses are (fixed flow, TF 100 um) | 7.4 points left without flow, 3.0 extra clots | `aps_cascade.jl` |
| At glioblastoma's 10.7% thrombosed vessels | loss 1.61x [1.56, 1.66] (fixed flow, TF 74.8 um) and 1.86x [1.81, 1.92] (fixed pressure, TF 61.6 um) | `aps_cascade.jl` |
| Closure only below half the threshold | excess 1.4 [1.2, 1.6] and 2.4 [2.2, 2.7] points at TF 100 um | `aps_cascade.jl` part 7 |
| 3-D minus 2-D, 3 vessels per junction | -1.2 points [-3.0, 0.6]; smallest Holm-adjusted p = 0.13 over 21 comparisons | `aps_net3d.jl` |
| 4 vessels per junction (fixed-pressure excess) | 32.0-34.6 points at degree 3 against 4.5 [4.2, 4.9] and 13.7 [13.0, 14.3] at degree 4 | `aps_net3d.jl` |
| 15 3-D networks up to 10^6 segments, fixed flow, clots together | lost 30.1-32.1% against 10.9-12.4% per vessel | `aps_scale.jl` |
| Fixed-pressure loss grows with size | 45.9% at 1,332 segments to 99.4% at 1,001,275 | `aps_scale.jl` |
| Anoxic tissue after the cascade (walls at 60 mmHg) | 21.6 +/- 27.6% (TF 100 um, fixed pressure) and 10.9 +/- 11.4% (TF 150 um, fixed flow) against 0.0% per vessel | `aps_necrosis.jl` |
| Blood-borne oxygen at the networks' own perfusion (3.14 +/- 0.33 mL/100 mL/min) | +13.1 points [11.3, 14.7] and +11.1 [10.1, 12.0] over fixed walls | `aps_flowo2.jl`, `aps_flowo2_budget.jl` |
| The same at glioma perfusion (36.3 mL/100 mL/min, clots kept) | +2.1 points [1.7, 2.4] and +1.7 | `aps_flowo2_budget.jl` part 5 |
| 20-um grid against the full model | bias 0.53 points, limits -0.32 to 1.37, 100% of 256 cases within 5 points, mean Dice 0.976 | `aps_necrosis.jl` |
| Its one failure | 3-D slab with rat-tumour values at the top of the calibration ring: bias -2.46 points | `aps_slab3d.jl` |
| Distance rule, the three biases quoted | +6.55 points (2-D networks), +5.09 (slab), -4.68 (blood-borne) | `aps_necrosis.jl`, `aps_slab3d.jl`, `aps_flowo2.jl` |

`scripts/aps_summary.jl` rebuilds `expected/aps_summary.txt` from the result files, so the whole table
can be checked at once. `RUN_ON_YOUR_MACHINE.md` gives the command and run time for each script.

## Limits stated in the notes (read before reusing these numbers)

- **Nothing here was compared with an experiment on glioblastoma.** Two published histology measurements
  are compared with the oxygen physics without fitting, and both are carcinomas, not glioma.
- **The 10.7% thrombosed share is a calibration, not a validation** (Prayson 2009: 1.1-42.9% of vessels
  across 66 of 96 resected glioblastomas, mean 10.7%, counted in non-necrotic areas). The histology
  counts thrombi in 2-D sections; the model counts the onset of clotting as a thrombus.
- **The clot-spread criterion was written after a pilot**, so it confirms an effect already seen.
- **Clotting onset is still treated as blockage**, as in CMBE; the lower bracket (closure only below half
  the threshold) is reported alongside.
- **The two drives bracket a real network**; neither is a tumour.
- **Blood-borne oxygen assumes an inflow of 60 mmHg** and a haematocrit; at a measured rat-tumour
  haematocrit of 0.20 the anoxic shares are far larger (49.6% with every segment open).
- **The lattices are regular**, not tumour vasculature, and vessel widths are drawn, not measured.

## Independent checks (section 8 of `refs/aps_notes.md`)

Separate programs recomputed parts A and C, the oxygen numbers, and the detailed model on 512 network
cases of part D. 31 of 31 script checks and 681 tests passed at submission (724 since the FEDSM work).
The first 16 draws of the cascade script reproduce the seven means of step 7 to the printed digit, and
the sparse solver reproduces the step 7 cascade exactly.

## References cited in the abstract and the notes

- Fisher DT et al. Nat Commun 2016;7:10684. doi:10.1038/ncomms10684 (shear rates in human tumour vessels)
- Prayson NF et al. Ann Diagn Pathol 2009;13:291-296 (thrombosed vessels in resected glioblastoma)
- Dewhirst MW et al. Radiat Res 1992;130:171-182 (PMID 1574573); Cancer Res 1994;54:3333-3336 (PMID 8012945) (measured tumour oxygen)
- Tannock IF. Br J Cancer 1968;22:258-273 (oxygenated cord width); Thomlinson RH, Gray LH. Br J Cancer 1955;9:539-549 (critical radius and rim)
- Grote J, Susskind R, Vaupel P. Pflugers Arch 1977;372:37-42. doi:10.1007/BF00582204 (oxygen diffusivity in tumour tissue)
- Martinez-Gonzalez A et al. Bull Math Biol 2012;74:2875-2896. doi:10.1007/s11538-012-9786-1 (glioblastoma oxygen model)
- Sasajima T et al. No Shinkei Geka 1989;17:1005-1013 (PMID 2594150) (blood flow in viable glioma by PET)
- Griguer CE et al. (U251 oxygen consumption in culture), as cited in `refs/aps_notes.md`
- Pries AR, Secomb TW, Gaehtgens P. Am J Physiol 1998. doi:10.1152/ajpheart.1998.275.2.h349; Alarcon T, Byrne HM, Maini PK. J Theor Biol 2003. doi:10.1016/s0022-5193(03)00244-3; Owen MR et al. J Math Biol 2009. doi:10.1007/s00285-008-0213-z (shear-driven pruning in network models: the related work this study is new against)
