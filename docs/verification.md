# What has been checked, and what has not

Two different questions, and this page keeps them apart:

- **Verification: does the code solve its equations correctly?** Answered well, by exact solutions,
  separately written solvers and reproducible runs.
- **Validation: do those equations describe a real vessel?** Barely begun. Almost everything here is
  verification.

A model can pass every check on this page and still be wrong about biology. The failures are listed as
prominently as the passes, because a verification record that only lists passes is not evidence.

## The test suite

```
julia --project=. test/runtests.jl     →     passed: 724   failed: 0   total: 724
```

About two and a half minutes, and it exits non-zero on any failure. It is not a smoke test: most of it
compares against something computed independently of the code under test.

What it covers, in the run guide's own words: number formatting; the stiff solver (an exact solution,
an order-5 test, the Robertson benchmark); the analytic Jacobian; mass conservation in the clotting
network; the SBML reader, including a **deliberately planted wrong constant**; the transport solver
(exact solutions and an exact mass budget); the step 2 models; the oxygen solver (Krogh's cylinder, a
one-dimensional solver, a published calculation, conservation); the chain from a clot decision to an
oxygen map; the fibrin gel; the cell model (including the speed of an invading front and a published
line between two vessels); the feedback loop; the vessel network; the APS pieces; and the FEDSM
pieces.

## What each solver is checked against

| Solver | Checked against | Result |
| --- | --- | --- |
| Coagulation table (43 entries, 42 distinct constants; k25 serves two reactions) | The published BioModels file, entry by entry | `43 of 43` agree within 1% |
| Stiff ODE solver | An exact solution, an order test, the Robertson benchmark | Order 5 confirmed |
| Transport | An exact cosine-mode decay; an exact discrete mass budget; the advection speed of a band | 2%; 1e-10 relative; 5% |
| Transport, against theory | Lévêque's boundary-layer solution (the switch's amplification and clearance turned off) | Within 2.2% |
| Oxygen field | Krogh's cylinder; a one-dimensional radial solver; a published calculation | Within 0.8% |
| Network flow | A bridge of five unequal segments solved by hand; two tubes in series and in parallel; a honeycomb where every segment must carry the same shear | Agreement to 12 digits |
| Network conservation | What flows into each junction leaves it, in all 16 draws | 9 digits |
| Network lattice spacing | Halving the honeycomb's segment length must give the same shear rates | Confirmed (the lattice spacing matters only for the oxygen, not the flow) |
| Large-network solver | The direct solver on 360 random open-segment sets over six networks; a replica using sparse Cholesky | Identical clot sets, rounds and losses at every size up to 10⁶ segments |
| 10⁶-segment solve | True relative residual, and flows against an exact solve | 9.7e-13; within 7.5e-10 of the largest flow |
| Womersley impedance | Reference values and the same quantity summed in 256-bit arithmetic | Relative error below 1e-12, alpha 1e-4 to 60 |
| Oscillatory pipe flow | A **separately written** radial finite-difference solver | Converges to Womersley at second order |
| Transmission line | Exact input impedance of a tube, the same tube in seven pieces, and a loaded bifurcation | 3e-16 to 1e-10 |
| Zero-frequency limit | The pulsatile solver must reproduce the steady solver exactly | Pressures to 1e-12, flows to 1e-10 |
| Network power | Power in = power lost + power out, and no segment may create energy | Balance to 2e-16 |

## Independent recomputation

Several results were recomputed by **separate sessions given only the package, the result files and the
figures** — not the reasoning that produced them.

- **The network step.** A reviewer wrote its own node-equation assembly, its own solver, its own
  cascade, and rebuilt the rule from the saved table. Across all 864 rows of the results (9 tissue-factor
  lengths × 6 drive-and-order combinations × 16 draws): the share below threshold, the share lost, whether a
  way through survived and the number of rounds **matched in every row**, with the remaining flow agreeing
  to 13 digits. It found no error **in the flow solver or the cascade** that changed a reported result,
  but did find one false quantity and several overstatements, which were corrected.
- **The tumour-scale step.** An independent recomputation with its own sparse-Cholesky flows and its
  own cascade reproduced every lost share and round count of all 15 networks at both drives, including
  the million-segment run (99.363871% lost in 130 rounds). It found no disagreement in any number.
- **The oxygen work.** Independent programs recomputed the detailed model on 512 network cases.

What those reviews explicitly did **not** cover is recorded too: the literature, the rule itself, and
whatever was changed after the review.

## Reproducibility

- Eighteen of the 40 study scripts have their output saved in `expected/` — every script behind a
  published number. Reruns are compared byte for byte.
- **Checked on 13 December 2026**, after the pulsatile work was added: `cross_check.jl`,
  `rule_in_array.jl 140` and `rule_in_array.jl 240` reproduced their saved outputs **byte for byte**.
- The same day, allowing one viscosity per segment was checked not to disturb anything: flows,
  pressures and clot cascades on nine networks were **bit-for-bit identical** to the previous version.
- **Checked on 26 and 27 December 2026 on a second machine** (Windows, Julia 1.13.5 in place of Linux,
  Julia 1.10.4): `rule_in_array.jl 140` and `rule_in_array.jl 240` reproduced their saved outputs
  character for character, and the 160-draw run at 140 µm came out **byte for byte** as it had on
  Linux. The eight outputs behind the corrected necrosis numbers (more draws; the oxygen values
  measured in a rat tumour) were written there and are saved in `expected/`; seven of them rest on
  that one run each. See the last section of `refs/cmbe_record.md`.
- **On 27 and 28 December 2026 six more outputs were written on that second machine** and saved in
  `expected/`: the array at 78 µm with both sets of oxygen values, and the measured oxygen values on
  the draws of the more-draws runs. What each was expected to print had been committed before the
  run; set against those notes item by item, nothing misses. Each of the six rests on that one run.
- **On 28 December 2026 the rule was run on two mapped tumour networks in three dimensions** on that
  second machine (`rule_in_network3d.jl`, four runs, cells of 2 µm). What each was expected to print
  had been committed before the runs; set against that note item by item, nothing misses. The
  expected oxygen figures came from the same script on coarser cells, so this checks the cell size
  and the second machine, not the model. The network files are not in the repository and no test
  reruns these four; their reports are in `refs/network3d_working/runs/`. See
  `refs/network3d_results.md`.
- **On 29 December 2026 the same two networks were run at the shear rate the abstract's array is drawn
  around** on that second machine (`rule_in_network3d.jl` with `median=77`, four runs, cells of 2 µm).
  What each was expected to print had been committed and pushed before the runs; set against that note
  item by item, nothing misses. Some of the expected figures were fixed by the runs of 28 December and
  the others came from the same script on coarser cells, so this checks that the script repeats itself
  and the cell size, not the model. Their reports are in `refs/network3d_median_working/runs/`. See
  `refs/network3d_median_results.md`.
- **By 29 December 2026 steps 4, 5 and 6 had been run again on that second machine** (`step4.jl`,
  `step5.jl` and `step6.jl`), each ending with all its checks passed (18, 20 and 15).
  `test/regress.jl check` found the outputs of steps 4 and 5 the same as their saved copies, character
  for character (line endings apart), and the text step 6 printed in the terminal is its saved copy
  line for line (blanks at the ends of lines apart; `check` was not run on its output). Until then
  the three had been checked on the Linux machine only.
- `scripts/aps_summary.jl` rebuilds every number of the APS abstract from the result files, so the whole
  set can be re-derived in seconds.

## Criteria set in advance

The oxygen work fixed its tolerances **before** running the comparisons: bias within 2 percentage
points, both 95% limits of agreement within 5 points, at least 90% of cases within 5 points, and a mean
Dice overlap of at least 0.8. The results carry the label of when each criterion was written:

| | Met |
| --- | --- |
| Criteria set before the comparisons | **3 of 6** |
| Criteria written after a pilot (so a confirmation, not a test) | 4 of 4 |
| Criteria added after the design | 3 of 5 |

Three of six is reported as it stands. A record that passed everything it set itself would be less
informative, not more.

## What failed

- **The distance rule failed the composite criterion everywhere it was tested** — in two dimensions,
  in a slab and against blood-borne oxygen (biases +6.55, +5.09 and −4.68 points). It missed on bias,
  on the limits of agreement and on the share of cases within 5 points in every setting; it did meet
  the overlap bar in some. It is kept in the package as the thing the better rule had to beat.
- **The 20 µm grid missed one tolerance**: in the three-dimensional slab with rat-tumour oxygen values,
  at the top of its calibration range, bias −2.46 points against a limit of 2.
- **The clotting model fails the no-flow experiments.** It switches on for patches of 7-8 µm, where
  the published experiments found that patches of 165 µm and above clotted and 90 µm and below did
  not — a threshold the notes place at about 128 µm, so the model is out by a factor of roughly 17.
  No single value of the fitted parameter fits both the flow and the no-flow data, so the rule applies
  to flowing plasma only.
- **The one flow measurement the fit does not fix is missed by 28%**: the model's threshold patch at
  40 /s is 290 µm, where the experiment measured about 400.
- **Some step 4 results were withdrawn before submission** because they used the clotting switch close
  to its threshold and turned out to depend on the grid.
- **A bug was found in the conjugate-gradient solver** by independent review: it stopped on the residual
  it updates, which can drift from the true residual after a poor start. It now computes the true
  residual and restarts.
- **A known limitation was documented rather than fixed**: with the iterative solver above about 10⁵
  segments, the count of stagnant segments can miss a few (2 of 37,305 in the case measured). No
  reported number depends on it.

## Validation: what has been compared with measurements

Very little, and never by fitting.

| Comparison | Outcome |
| --- | --- |
| Oxygenated cord width against histology (Tannock 1968) | Model 86.9 µm with measured tumour parameters, against 85-90 µm measured. **But** the measured parameter ranges give 48.8-118.7 µm, so the comparison has little power to reject |
| Rim-to-critical-radius ratio (Thomlinson & Gray 1955) | Model 0.69-0.75 against about 0.6. Passed a band set in advance — which any diffusion-consumption model would pass |
| Thrombosed vessel share in resected glioblastoma (Prayson 2009) | Used as a **calibration**, not a validation |
| Agreement with another model's thresholds (Bouchnita 2023) | **Not an independent test**: that model was tuned to the same experiment |
| The model's sizes beside published measurements in human glioblastoma (six papers, three read in full) | **A comparison of sizes after the fact**, not a test: `refs/tissue_side_by_side.md` |
| The geometry of the abstract's regular arrays against one published figure of 11 glioblastomas (Mayer 2012), by a rule committed before the figure was looked at | **Like the tissue in part.** Going by the middle line of each box in the figure, the tissue falls inside the range of the arrays' spacings in its share of area more than 80 µm from a vessel. It is closer-set than the arrays in its mean distance between capillaries and wider-set in its share of area more than 120 µm from a vessel. A regular array cannot be all three. It compares what is put in, not what comes out. `refs/tissue_geometry_result.md` |
| The fibrin gel model against a published flow experiment at 12 conditions (Neeves 2010), by a rule committed before the run | **Does not agree.** A gel at all 4 conditions where the experiment had one, and also at 5 of the 8 where it had none: the model gels too easily, and blocks in seconds where the experiment took minutes. Which channels block at the highest release (4 of 4) and the trend (17 of 17 pairs) hold. `refs/fibrin_experiment_results.md` |
| The same experiment with fibrin forming ten times more slowly, run after the first result pointed to that case; what was known of the run was committed before it | **A calibration, not a test.** The report came out as written beforehand, line for line. The model's gel and no gel are then the experiment's at 11 of 12 conditions (4 of 4 and 7 of 8). It still blocks after 21 s where the experiment took 2 to 3 minutes, and stays open at 50 /s where the experiment's channel blocked. One of the eleven is 4.3% short of a gel where the computed channel ends. `refs/fibrin_slower_results.md` |

**No prediction has been tested against glioblastoma tissue.** The two histology comparisons are
both carcinomas, not glioma. On 29 December 2026 the model's sizes were set beside published
measurements in human glioblastoma (`refs/tissue_side_by_side.md`). The vessel spacings of the
arrays are inside the range counted in three tumours. The scenario with half the vessels blocked
is above the largest share counted in living tumour (43%, from an abstract). The default oxygen
level at a vessel is above what was found beside most vessels in two of three tumours. One study
saw no link between the number of clots and the necrotic share. That note also set up one
comparison of the arrays' geometry with a published figure, with its rule fixed before the look.
It was made the same day (`refs/tissue_geometry_result.md`): the arrays are like glioblastoma
tissue in part. By the mean distance between capillaries the tissue is closer-set than the
arrays, and by its share of area far from any vessel it is as wide as them or wider. That
compares the geometry that is put into the model. It tests no prediction of the model.

**The one test against a flow experiment did not pass.** On 29 December 2026 the fibrin gel
model, which stands between "clotting has started" and "the vessel is blocked", was run at the
twelve conditions of a published experiment, with nothing fitted and a rule pushed before the
run. It gels too easily and too fast (`refs/fibrin_experiment_results.md`). The published
numbers do not use that model: they equate the start of clotting with blockage, which the
abstract states as a limit. On 30 December the same twelve conditions were run with fibrin
forming ten times more slowly, a case the step 4 notes had worked out from clinical clotting
times. The model's gel and no gel are then the experiment's at 11 of 12 conditions. **That is a
calibration, not a test:** the factor was set against this experiment only after the first run
pointed to it, and eleven of the twelve readings were known before the run. The slower model is
still wrong about time and about blocking, and in that case fibrin alone does not close a vessel
of ordinary length at the model's own thrombin release (`refs/fibrin_slower_results.md`). So the
limit stays a limit.

## What has never been checked

- **The equations themselves against a real vessel.** That is the whole validation gap above.
- **The assumed parameters.** The cell density behind the consumption rate, the shear-rate spread, the
  vessel radius, blood density and viscosity in the pulsatile solver. Results that depend on them are
  swept, not trusted.
- **Independence of the tests from the code.** The tests and the code were written by the same author,
  which shared blind spots will survive. The strongest fix is a tester who sees only the equations, and
  that has not been done yet. (The independent recomputations above are the nearest thing, and they are
  why some claims were corrected.)
- **Tolerances chosen after seeing results.** The APS work fixed its tolerances in advance and labels
  the ones it did not. Earlier work does not carry those labels.
- **The pulsatile solver beyond its own mathematics.** Build 1 is verified; nothing in it has been
  compared with a measurement. The published benchmark and the MRI comparison are items 7 and 8 of the
  eight-step build plan, so they come last, not next.

## How to extend this record

1. **Write down the prediction and the tolerance before running the comparison**, and commit it. Git's
   timestamps then prove the order.
2. **Report misses as plainly as matches.** The 28% miss is more informative than the agreements.
3. **Prefer other people's benchmarks** to checks written alongside the code.
4. **Test relationships, not only values**: doubling the viscosity must halve the flow; splitting a
   segment in two must change nothing.
