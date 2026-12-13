# HemoOS Step 2: a tissue-factor patch under flow

Status, November 2026: built, one parameter fitted, checked against the flow experiments of
Shen et al. (2008). With the same parameters it does **not** reproduce the no-flow threshold of
Kastrup et al. (section 8). Revised twice: after an independent review (refs/step2_review.md;
it refers to the previous version of these notes and to runs on older code, so its section
numbers and values are superseded except where quoted here as "(review)"), and after a second
check of every number, claim and citation.

Where the numbers come from. Model numbers come from logged runs of the commands in section 13,
or from stated computations on those numbers. Edits made after some of those runs changed
comments, docstrings and printed labels, added outputs and runs (time to K, steady flags, patch
cells on, the shear ramp, the jump at the switch, the bracket-end peaks of the ignition scans),
and made a run land exactly on its end time; none changes a number, and re-runs of validate
parts a, c, e, f and h reproduce the earlier logs. Literature values are cited; target IDs
(T1-T13), grades and the details found in the November 2026 citation check are in
refs/step2_targets.md (A = confirmed in snippets of the source and survived an adversarial
check; B = a single source, or secondhand but consistent). Numbers marked "(review)" come from
the review's runs on older code.

> **Correction, 15 November 2026: what depends on the grid.** Except where another grid is
> stated (section 3: part d, part h and the no-flow bracket of part c), everything in these
> notes was computed with cells 5 um long (and 2 um tall in the 200 um channel). A check on
> finer grids, made after the code review of step 4, shows three things.
>
> 1. **The switch-on threshold from clean plasma holds.** With cells 5 um and 2.5 um long:
>    200 um of TF in the 200 um channel: 28.03 and 27.53 s^-1 (1.8% lower);
>    100 um: 14.57 and 14.19 s^-1 (2.6% lower);
>    300 um: 41.32 and 40.68 s^-1 (1.5% lower);
>    350 um of TF in the 20 um channel: 62.93 and 62.08 s^-1 (1.4% lower);
>    100 um in the 20 um channel: 19.39 and 18.81 s^-1 (3.0% lower).
>    With cells 1.25 um long the 200 um threshold is 27.25 s^-1: the second change is about half the first, so the threshold is settling, about 4% below its value on the usual grid for the cell length alone (about 3% when the cell height is refined as well, which moves it the other way: section 3).
>    The fit of J_tf, the rule, and the comparisons with Shen et al. and with Bouchnita et al.
>    are affected at that level only. (`scripts/grid_check.jl` reproduces three of these
>    cases with its own search brackets, in s^-1: 28.06, 27.49, 27.22 for 200 um of TF with cells 5, 2.5 and 1.25 um long, 14.57, 14.20 for 100 um, 63.04, 62.03, 61.40 for 350 um in the 20 um channel.
>    The two sets agree within the tolerance of the searches.) For a short patch in the small
>    channel the shift is larger: a side run of the step 4 audit, with its own port of this
>    solver, puts the 100 um threshold in the 20 um channel near 18.3 s^-1 on fine grids, 5 to
>    6% below the 19.39 s^-1 of the usual grid. A vessel within a few percent of its threshold
>    may therefore fall on the other side of it on a finer grid.
> 2. **The upper end of the hysteresis does not hold.** A 200 um patch that is already on stays
>    on up to 61.4 s^-1 with 5 um cells, but only up to between 40 and 45 s^-1 with 2.5 um cells,
>    and that has not settled. Whether any gap is left between the two thresholds on a fine grid
>    is not known. Do not quote 61 s^-1. (At 40 s^-1 an active start still stays on with 2.5 um
>    cells, at 14.6 nM, so the check "hysteresis at 40 s^-1" passes on both grids.)
> 3. **How much of a started patch is on does not hold above about 30 s^-1** (see
>    `refs/step3_notes.md`, section 5.7, and `refs/step4_notes.md`).
>
> The cause: the advection scheme is first order and spreads thrombin along the vessel more
> than diffusion does, and the edge of the switched-on region is only about 2 um long
> (D / (J_amp / K) = 1.3 um), shorter than a cell. A second-order scheme, or finer cells on the
> patch, is owed. The abstract's Figure 1 now shows the clean start only. Passages this affects
> are marked "(grid)" below.

## 1. Summary

**The model.** Thrombin flows down a plane channel over a tissue-factor (TF) patch on the wall.
The patch makes thrombin at a basal rate, and makes more once thrombin at the wall is present.
That amplification is phenomenological and **assumed** to be anchored to the patch and
cooperative (Hill exponent n = 2). Antithrombin clears thrombin at the rate k41 * [ATIII], taken
from Step 1's verified Hockin-Mann table.

**Fitted (calibration, not evidence).** One parameter, the basal TF production J_tf, set so that
a 200 um patch switches at 28 s^-1. For a 200 um patch of normal pooled plasma, Shen et al.
report initiation at 5 s^-1 and none at 40 s^-1, and give the threshold as about 25 s^-1 (their
Fig. 2C, seen only in search-engine snippets of the paper: grade B until the figure is read).
The 28 s^-1 target was chosen before that value was found and is 12% above it (section 4). The
outcomes "on at 5 s^-1", "off at 40 s^-1", and "a 400 um patch on at 40 s^-1" are therefore built
in by the calibration. The amplification strength J_amp, its midpoint K and n are chosen, not
fitted.

**Not fitted (what the model gives once J_tf is set).**
- The switch is controlled by wall shear rate, not flow rate: 28.79 / 28.02 / 27.77 s^-1 in
  vessels 100 / 200 / 400 um tall, a spread of about 4% (2.7-4.5% given the 1% tolerance of
  each bisection) over a 16-fold range of flow rate. This is Shen's main finding (grade A).
- The switch shear rises with patch length, nearly in proportion: 14.53 / 28.02 / 54.52 s^-1
  for 100 / 200 / 400 um patches (exponent about 0.95). Shen's results imply the direction
  (grade B), though taken at face value a weaker rise (exponent about 0.7; section 10).
  Near-proportionality is what Leveque mass transfer (the classical solution for transfer from
  a wall strip in shear flow, section 6 item 5) gives for any threshold set at a fixed
  mass-transfer coefficient.

**What the switch is, within this model.** With n = 2 and the chosen amplification the
threshold is a fold (a saddle-node:
below a critical shear the off steady state no longer exists, so the patch must jump to on).
Between 25 and 32 s^-1 the wall thrombin falls about ninetyfold; the jump at the switch itself
is about 46-fold (section 6). There is hysteresis: a 200 um patch switches on from clean
plasma below 28 s^-1, but once on it stays on up to 61.4 s^-1 (grid: with cells 2.5 um long,
only up to between 40 and 45 s^-1; see the correction above). With n = 1 there is one steady
state at every shear rate tested (5-80 s^-1), with no jump and no hysteresis. The fold needs both
the assumed cooperativity and an amplification that is strong compared with the basal
production, as chosen here (section 6 item 3); it is not a finding about blood.

**What failed or is missing.**
- No-flow threshold: with the Shen-fitted J_tf, a patch switches on without flow once it is
  8 um long (7 um stays off), about 17 times smaller than Kastrup et al. measured (patches of
  165 um or more clotted, 90 um or less did not). One J_tf cannot fit both (section 8).
- Timing: under flow the wall crossed K within 3-4 s in the spot checks, but only after 98 s
  just below the switch, where the approach to the fold slows down. Experiments report
  initiation after about 100-300 s under flow (section 9). The model has no biochemical lag
  phase; its delays come from transport and antithrombin clearance and are longest near
  threshold (section 8 for no flow).
- The 40 s^-1 "off" result holds for steady flow at full shear from t = 0. Holding the plasma
  still over the patch for 1.5 s before the flow starts turns it on; so does ramping the shear
  up to 40 s^-1 over 5 s, while a 2 s ramp does not (section 6).
- The full Hockin-Mann network (34 species, 42 rate constants) is **not** run under flow. Step 1
  enters Step 2 only through the antithrombin rate k41 * [ATIII].

## 2. The model (src/surface.jl)

Thrombin A (nM) in a plane channel of height H, with Poiseuille flow u(y) = shear*y*(1 - y/H):

    dA/dt + u dA/dx = D (A_xx + A_yy) - kinh A                        (plasma)
    -D dA/dy = J(A_wall) = J_tf + J_amp * A_wall^n / (K^n + A_wall^n)  (on the patch)

| Parameter | Value | Source |
|---|---|---|
| D, thrombin diffusivity | 6.47e-11 m^2/s (6.47e-7 cm^2/s) | arXiv:2512.12859 (Echeverria-Ferrero, Moreno & Ellero, preprint 2025), Table C3, via refs/step2_targets.md (grade B; details in its section 5): an estimate from molecular mass (the Young et al. 1980 correlation) used in earlier coagulation models, not a measurement |
| kinh, antithrombin clearance | 0.02414 s^-1 = k41 * [ATIII] | Step 1 table, verified against BIOMD0000000335 |
| J_tf, basal TF production | 5.434e-7 nM*m/s | **fitted** (section 4) |
| J_amp, surface amplification | 1.0e-4 nM*m/s | chosen |
| K, switch midpoint | 2 nM | chosen: the thrombin level the Mann group equates with clot time (e.g. Danforth et al., PLoS One 2012;7:e30385); a readout convention, not a kinetic constant |
| n, cooperativity | 2 | chosen: the smallest whole-number Hill exponent that can give a fold (with n = 1 production is concave in A and the wall balance has one solution) |

The surface term stands for the enzyme complexes (tenase, prothrombinase) that assemble on the
patch and speed up thrombin production once thrombin is present. Anchoring that feedback to the
wall is an assumption of this model class (as in Beltrami & Jesty 2001 and Kuharsky & Fogelson
2001; section 11), not something Step 2 derives.

J_amp, K and n are choices, not measurements. J_amp = 1e-4 keeps the switch resolvable on a
2 um grid (section 3) with about ninetyfold on/off contrast between 25 and 32 s^-1 (section 6).
Only the combination J_tf * J_amp / K^2 is pinned by the switch shear (section 6), so the
fitted J_tf depends on the chosen J_amp and K.

**Initiation** means that the largest thrombin concentration at the wall over the patch
(reconstructed at the wall itself, section 3) reaches K at steady state, starting from clean
plasma with steady flow at full shear from t = 0. Steady means that value changed by at most
1e-7 (relative) over the last 30 s, after at least 60 s. Under flow, the spot checks reached K
within 3-4 s when they switched on and were steady within 50 s (validate part c); running the
full 800 s window that refs/step2_targets.md uses (an in-silico precedent, e.g. Bouchnita et
al. 2020; targets section 5, grade B; not a number from Shen) changes nothing. Without flow the
runs passed the steady test at 525-659 s (validate part c), which mostly reflects the slow
clearance by antithrombin (1/kinh = 41 s), not the time to initiation (section 8).

Every run whose steadiness was recorded ended steady: validate parts a, c, e, f, i and j print
it for the runs they report (part c's hysteresis run is the same run as part f's active start);
`switches_on`, and so every bisection except part i's, warns when a run is not steady, and no
log shows a warning; and the dissolved-switch scans report "all runs steady". It was not
recorded for the 32 s^-1 run of the quick check and the tests, for most of the Figure 1 runs of
scripts/step2.jl (including 28 s^-1 from clean plasma and 60 s^-1 already on, both near a
fold), or for part h's pair at 1.3 times the switch. The grade-C criterion in
refs/step2_targets.md (clot height 20% of the channel) cannot be used: the model has thrombin
only, no clot.

## 3. Numerics and verification

- **Transport** (src/transport.jl): finite volumes; explicit first-order upwind advection and
  x-diffusion, implicit y-diffusion. Tested against an exact cosine-mode decay (tolerance 2%),
  an exact discrete mass budget with flow and a wall source (tolerance 1e-10, relative), and
  the advection speed of a band in plug flow (tolerance 5%).
- **Wall value.** The switch reads the concentration at the wall itself, reconstructed from the
  first cell and the wall flux: A_wall = A_cell + J * dy / (2D). Reading the first cell's
  average instead (an earlier version) made the switch shear depend on the grid by 16-19% at
  J_amp = 1e-4 (review). The reconstruction is well posed only when dy/(2D) * max dJ/dA < 1;
  `run_surface` refuses a grid with this above 0.9 rather than return a wrong answer. The
  fitted J_tf depends on this wall rule.
- **Patch.** `surface_vessel` sizes the grid so the patch covers whole cells: the patch is
  exactly its nominal length on every grid. Grid spacings below are nominal: the row count is
  ceil(H/dy), and rounding adds a row when H/dy is a whole number, so the default "dy = 2 um"
  grid has 101 rows of 1.98 um. That moves the switch shear by under 0.01 s^-1: in part d's dy
  series it moves 0.23-0.34 s^-1 per um of dy, and these rows are 0.02 um thinner.
- **Grid convergence** of the 200 um switch shear (validate part d):

  | dx (um) | dy (um) | switch shear (s^-1) |
  |---|---|---|
  | 10 | 2 | 29.13 |
  | 5 | 2 | 28.08 (default grid) |
  | 2.5 | 2 | 27.52 |
  | 5 | 3 | 27.74 |
  | 5 | 1 | 28.31 |

  The default-grid row reads 28.08 s^-1; part a and the calibration check read the same switch
  as 28.02 and 28.04 s^-1. The bisections stop at different tolerances (1% in part a, 0.5% in
  the calibration check and part g, 0.3% in part d) and agree within them.

  Refining dx converges at first order (observed order 0.9), as upwind advection should.
  Extrapolating in dx gives about 26.9 s^-1 at dy = 2 um. Refining dy moves it the other way
  (27.74 / 28.08 / 28.31 s^-1 at dy = 3 / 2 / 1 um), toward about 28.4. Adding the two
  corrections gives a continuum value of about 27.2 s^-1, so the default grid reads about 3%
  high. The calibration absorbs this: J_tf is fitted on the default grid, and the other
  surface-model numbers are computed on the same grid, except where another grid is stated
  (the no-flow bracket of part c, dx = 1 um; part h, dx = 4 um and dy = 0.8 um; part d itself).
- **Tests:** 177 for steps 1 and 2 in test/runtests.jl (302 with those of steps 3 and 4), including the Shen spot checks, the jump, the
  hysteresis, the n = 1 control, the link to the Step 1 constant k41, and the comparison model.

## 4. Calibration: one fitted parameter

- Shen's grade-A result (T3): a 200 um patch of normal pooled plasma initiates at 5 s^-1 and
  not at 40 s^-1.
- Shen's stated threshold for that patch: about 25 s^-1 (Fig. 2C, according to search-engine
  snippets of the Results; grade B until the figure is read). This was found after the
  calibration.
- Shen's patch-size result (T5, grade B): at a constant 40 s^-1 the threshold patch was about
  400 um, with widely varying clot times near it (Fig. 2D). A 400 um patch is therefore at
  threshold at 40 s^-1, not safely above it. With the model's exponent 0.95, a 400 um threshold
  at 40 s^-1 corresponds to a 200 um switch near 40 / 2^0.95 = 21 s^-1.

T3 bounds the 200 um switch shear to 5-40 s^-1; T5 taken at face value points to about
21 s^-1, and Shen's own value is near 25 (grade B). The fit sets it to 28 s^-1, above both of
these estimates, a choice made before Shen's value was found. The switch shear goes as
J_tf^(3/2) (section 6), so recalibrating to 25 s^-1 would lower J_tf by about 7% and scale every
switch shear by about 0.89, and recalibrating to 21 s^-1 would lower J_tf by about 17%. Neither
changes a conclusion below. Even fitted to 25 s^-1, the model's threshold patch at 40 s^-1
would be about 330 um, not 400: with its exponent of 0.95 the model cannot match both of Shen's
numbers, which together imply an exponent of about 0.7 (section 10).

To recalibrate, for example to 25 s^-1, run `julia --project=. scripts\calibrate_step2.jl 25`.
It only prints a new J_tf and changes nothing by itself: copy the printed value, unrounded, into
the default `J_tf` in src\surface.jl (every script and test builds the model with
`SurfaceClotting()`). Then move the "on at 25 s^-1, off at 32 s^-1" pair in scripts\step2.jl
and test\runtests.jl, and the 25 s^-1 spot check in validate part c, clear of the new switch,
and re-run the tests and checks. Most surface-model numbers in these notes would change (not
those of section 7, of scripts/strip_vs_disc.jl, or of part e's Kastrup-tuned runs).

`scripts/calibrate_step2.jl` bisects J_tf. Result: J_tf = 5.434e-7 nM*m/s; check, a 200 um
patch switches at 28.04 s^-1.

## 5. Results against Shen 2008 (scripts/step2.jl, scripts/validate_step2.jl)

| Check | Target | Model | Independent of the fit? |
|---|---|---|---|
| 200 um patch at 5 s^-1 | initiates (A) | on, 30.82 nM at the wall | no: built in by the calibration |
| 200 um patch at 40 s^-1 | no initiation (A) | off, 0.145 nM | no: built in |
| 400 um patch at 40 s^-1 | at threshold (B: threshold patch about 400 um at 40 s^-1) | on, 19.92 nM | no: built in |
| threshold patch at 40 s^-1 | about 400 um (B) | 289-291 um (validate part a) | no: set by the choice of 28 s^-1; 400 um at face value needs about 21 s^-1, and a fit to Shen's 25 s^-1 would still give about 330 um (the model's exponent 0.95 against about 0.7 from Shen's two results) |
| switch shear, 100 / 200 / 400 um patch | rises with length (B, implied by Shen's 200 and 400 um results) | 14.53 / 28.02 / 54.52 s^-1 | yes, except the 200 um point |
| vessel 100 / 200 / 400 um tall, 200 um patch | shear rate, not flow rate, controls it (A) | 28.79 / 28.02 / 27.77 s^-1 | yes |
| same flow rate: 200 um tall at 10 s^-1, 100 um tall at 40 s^-1 | different outcomes (follows from T2 and T3, grade A, if the threshold is above 10 s^-1; the pairing itself is the model's design, targets section 3 item 3) | on, off | partly: "on" at 10 s^-1 is built in; "off" at the same flow rate in the 100 um vessel follows from shear-rate control |
| no flow | Kastrup 2007: clot at 165 um or more, none at 90 um or less | switches between 7 and 8 um | yes: **fails**, section 8 |

All runs: steady flow at full shear from t = 0, 200 um tall vessel unless stated.

## 6. The threshold is a switch, within the model

1. **Jump.** Between 25 and 32 s^-1 the wall thrombin falls about ninetyfold (x92), partly
   through the smooth decline on either side of the switch; in Figure 1
   (figures/step2_switch_curve.svg) it is 17.7 nM at 28 s^-1 and 0.20 nM at 32 s^-1. At the
   switch itself (validate part a, bisected to 0.2%) clean plasma gives 17.70 nM at
   28.055 s^-1 and 0.388 nM at 28.093 s^-1: a jump of x45.6 within 0.14% of shear. Just below
   the switch the wall takes 98 s to reach K, because the approach slows down near a fold; away
   from the switch (the spot checks of part c) it takes 3-4 s.
2. **Hysteresis.** At 40 s^-1 clean plasma stays off (0.145 nM) while an active start stays on
   (15.67 nM): stable off and on states at the same shear rate. The on state is not unique on
   this grid: the starts that switch it on part-way (a 1.5 or 2 s
   still start, a 5 s ramp, a x2 or x2.5 push; item 4) settle at 15.543 nM with 39 of the 40
   patch cells on, while an active start or a 5 s still start settles at 15.67 nM with all 40
   on (validate part f). Part f prints only how many patch cells are on, not which; the cell
   that stays off is most likely the upstream one, where the wall concentration is lowest. The
   peaks also differ slightly (15.543 against 15.67 nM, 0.8%), so the difference is probably
   grid-scale. For a 200 um patch the bistable window runs from the switch-on shear, 28.0 s^-1, to a washout shear between 61.4 and 61.7 s^-1, above which even an active
   patch shuts off (validate part i: the fully-on state at 40 s^-1, stepped up in shear). In
   Figure 1 the "already on" curve is on at 60 s^-1 (9.0 nM) and off at 64 s^-1. (Grid: with
   cells 2.5 um long an active patch is still on at 40 s^-1 but off at 45 s^-1, so the upper end
   of this window is not established. The curve was taken out of the abstract's Figure 1 on
   15 November. Figure 1 of these notes, figures/step2_switch_curve.svg from scripts/step2.jl,
   still shows it; read it with this caution.)
3. **Cooperativity is needed for the fold.** With n = 1 and everything else the same, clean and
   active starts end in the same state at every shear rate tested, and the wall thrombin falls
   smoothly (28.67, 22.67, 16.33, 13.66, 10.33 nM at 5, 10, 25, 40, 80 s^-1; validate part j).
   There is no jump and no hysteresis; the patch stays above K at every shear rate tested.
   Cooperativity is not enough on its own: in the lumped picture of item 5 the fold also needs
   J_amp > 8 J_tf (a computation, not a run); here J_amp = 184 J_tf, and with the product
   J_tf * J_amp fixed by the fit the fold would vanish for J_amp below about 2.1e-5.
4. **The off state is stable, but its basin is limited** (the basin is the set of starting
   fields that end in that state; validate part f). Scaling the whole steady off-state field at
   40 s^-1 by 1.5 or 1.7 leaves it off; by 2 or 2.5 turns it on. Holding the plasma still over
   the patch before the flow starts also matters: 0.5 or 1.0 s still, then 40 s^-1, stays off;
   1.5, 2 or 5 s still turns on. Ramping the shear from 0 to 40 s^-1 over 2 s leaves it off;
   over 5 s turns it on. After 1.5 s still the wall reads only 0.137 nM, below the 0.145 nM
   steady off value, yet the thrombin built up above the patch is enough to switch it.
5. **Scaling.** A lumped fold argument (the patch treated as one well-mixed spot that loses
   thrombin through a single mass-transfer coefficient k_m), J_tf ~ k_m^2 K^2 / (4 J_amp) at the
   switch, with the Leveque mass-transfer coefficient k_m ~ (shear D^2 / L)^(1/3) (Leveque 1928), gives

       switch shear ~ (J_tf * J_amp / K^2)^(3/2) * L / D^2.

   This is a scaling argument, not an exact result. Validate part g tests it on the 200 um
   patch (base switch shear 28.08 s^-1 in this run):

   | Change | Switch shear (s^-1) | Ratio to base | Predicted ratio |
   |---|---|---|---|
   | J_tf / 4 | 3.42 | 0.122 | 0.125 |
   | J_tf / 2 | 9.95 | 0.354 | 0.354 |
   | J_tf x 2 | 76.98 | 2.74 | 2.83 |
   | J_amp / 2 | 9.67 | 0.344 | 0.354 |
   | K x sqrt(2) | 9.86 | 0.351 | 0.354 |

   Each factor of 2 in J_tf moves the switch shear by 2.74-2.91 (theory 2^1.5 = 2.83). Halving
   J_tf, halving J_amp and raising K by sqrt(2) all halve J_tf * J_amp / K^2, and give switch
   shears within 3% of one another (9.95, 9.67, 9.86 s^-1): the switch shear pins only that
   combination, not the three parameters separately. The same lumped picture does not describe
   the washout (section 10).
6. **Robustness to the amplification strength.** With J_amp four times larger and J_tf four
   times smaller (the same product), on a grid fine enough for the steeper switch (dx = 4 um,
   dy = 0.8 um; validate part h): the 200 um switch shear is 28.7 s^-1, against
   28.02-28.08 s^-1 for the base model on the default grid (parts a, d and g; the base model was
   not run on the finer grid, and in part d refining dx alone from 5 to 2.5 um moves the switch
   by 2%). At 1.3 times that shear, clean plasma stays off (0.04 nM) while an active start
   stays on (65.5 nM), so on this grid the hysteresis remains (grid: cells 4 um long, about
   12 times this variant's switch front; not checked on a finer grid, see the correction at the
   top). A 100 um tall vessel switches at
   29.42 s^-1, 2.5% above the 200 um vessel, as in the base model (2.7%). The washout
   shear was not measured at this J_amp.

## 7. Comparison: the switch dissolved in the plasma

The first Step 2 model (src/reduced.jl, kept for comparison) puts a bistable reaction in the
flowing plasma, fed by a constant source J on the patch:
R(A) = krate * a * (a - alpha) * (1 - a) * A0, with a = A/A0, a plateau A0 = 100 nM and an
unstable middle state at alpha * A0 = 25 nM. It is not the Step 2 model, and it differs from it
in more than where the feedback sits: it has no antithrombin term (its only sink is the
reaction, which returns A below 25 nM to zero, initially at krate * alpha, 3.75 s^-1 at
krate 15, against kinh = 0.024 s^-1); its patch source (2e-4 to 4e-4 nM*m/s) is 2-4 times the
surface model's fully-on flux J_tf + J_amp (about 1e-4); and its switch level is 25 nM rather
than K = 2 nM. Differences between the two models are therefore not due to anchoring alone.

`scripts/compare_dissolved_switch.jl` scans it from clean plasma and from an active layer along
the whole wall, each run to steady state (peak and total amount unchanged to 1e-6 over 30 s).
200 um patch, shear 0.5-40 s^-1.

| krate (s^-1) | J (nM*m/s) | from clean plasma | clean vs active start |
|---|---|---|---|
| 0.5 | 2e-4 | peak falls smoothly, 120.9 to 26.2 nM (largest step between neighbouring shear rates x1.18) | same at every shear |
| 2 | 2e-4 | smooth, 114.3 to 28.3 nM (x1.30) | same |
| 5 | 2e-4 | smooth but steeper, 109.6 to 26.8 nM; steepest logged step 81.0 to 51.5 nM between 10 and 14 s^-1 (x1.57; nothing sampled in between) | same |
| 15 | 2e-4 | stays low: peak 17.2-18.8 nM | **different** at 0.5-4 s^-1: an active start stays active (peak 105.8 nM); same from 5 s^-1 up |
| 15 | 2.25e-4 | falls steeply but continuously, from 101.2 nM at 10 s^-1 to 31.3 nM at 14 s^-1: 91.3 nM at 11.5, then 89.9 / 87.8 / 83.8 / 79.5 / 66.4 / 53.5 / 50.7 nM at 11.6 / 11.7 / 11.8 / 11.85 / 11.9 / 11.95 / 12 s^-1 (largest step between points 0.05 s^-1 apart x1.24, at 11.9-11.95 s^-1; 12 to 12.5 s^-1, sampled only at its ends, drops x1.30) | same at every shear |
| 15 | 4e-4 | high at every shear: peak 104.4-111.1 nM | same |

With no patch source at all (J = 0), an active start survives at 0.5 and 1 s^-1 (peak 100 nM;
at 0.5 s^-1 its total, 4.35e6 nM*um^2, is about 83% of 100 nM over the 262 x 200 um computed
channel, so its extent is set by the computed domain, not by the patch) but dies at 2 and 4 s^-1. So at 2-4 s^-1 the second state in the
J = 2e-4 row is held by the patch.

At krate 15, bisecting the source J at which the clean-start peak first exceeds A0/2 = 50 nM
(`compare_dissolved_switch.jl ignite`; each bracket 1.3-1.4% wide, with the peak printed at both
ends) gives:

| Shear (s^-1) | Patch (um) | J where the peak passes 50 nM (nM*m/s) | Peak at the bracket ends (nM) | Kind |
|---|---|---|---|---|
| 1 | 200 | 2.10e-4 | 21.5 / 106.1 | jump: all or nothing |
| 5 | 200 | 2.12e-4 | 23.0 / 106.2 | jump: all or nothing |
| 20 | 200 | 2.40e-4 | 39.6 / 50.4 | steep crossing, not all or nothing (a contour: both ends far below the active level of about 106-110 nM) |
| 40 | 200 | 2.82e-4 | 46.7 / 50.8 | gentle crossing (a contour) |
| 20 | 100 | 2.86e-4 | 49.1 / 54.2 | gentle crossing (a contour) |
| 20 | 400 | 2.21e-4 | 33.2 / 87.0 | steep (a jump or close to one) |

At 1 and 5 s^-1 the peak jumps across the bracket, so those values are ignition thresholds.
At 40 s^-1 and for the 100 um patch it rises gently through 50 nM (9-10% across the bracket),
and for the 200 um patch at 20 s^-1 more steeply (27%) without reaching the active level, so
the bisection finds a 50 nM contour, not a threshold. For the 400 um patch at 20 s^-1 the peak
rises from 33.2 to 87.0 nM across the bracket: a jump or close to one, not run from an active
start, so whether it is a fold is open. The values depend roughly on shear divided by patch
length: a 100 um patch at 20 s^-1 sits about where a 200 um patch sits at 40 s^-1 (2.86e-4
against 2.82e-4), the same Leveque combination that sets the surface model's switch. A 34% rise
in J (2.10e-4 to 2.82e-4) moves the 50 nM contour from 1 to 40 s^-1; in the surface model an
eightfold range of J_tf (J_tf/4 to J_tf x 2) moves the 200 um switch from 3.4 to 77 s^-1.

What this shows, and what it does not:
- At slow dissolved kinetics (krate 0.5-5 s^-1) the response to shear is graded at the shear
  rates sampled, with no hysteresis (at krate 5 the x1.57 step between 10 and 14 s^-1 was not
  sampled in between).
- At fast dissolved kinetics (krate 15 s^-1) with J = 2e-4 the model is bistable at low shear
  (clean plasma 18.8 nM, active start 105.8 nM, at 0.5-4 s^-1), and at 1 and 5 s^-1 clean plasma
  ignites all or nothing once J passes about 2.1e-4. For the 200 um patch at 10-40 s^-1 no J
  scanned gave hysteresis. Only with J = 2.25e-4 does the steady peak change steeply there, near
  12 s^-1: it falls from 101.2 nM at 10 s^-1 to 31.3 nM at 14 s^-1 through every intermediate
  value sampled, down to 0.05 s^-1 steps, the same from both starts; with J = 2e-4 and 4e-4 it
  barely moves (18.7 to 17.2 nM and 111.1 to 104.4 nM).
- So the comparison does **not** show that a threshold or bistability needs a feedback anchored
  to the surface. For the 200 um patch, in the cases scanned, the dissolved switch showed no
  hysteresis at 10-40 s^-1, where the surface model's fold lies; a 400 um patch at 20 s^-1
  ignites steeply (33.2 to 87.0 nM across a 1.4% bracket in J, a jump or close to one) and was
  not checked for hysteresis. Its steep, transport-controlled response is in line with Shen's
  and Kastrup's own explanation (section 11).
- On/off contrast: x3.2 across the steep step at 10-14 s^-1 and x5.6 between the two low-shear
  states for the dissolved model; about ninetyfold between 25 and 32 s^-1 for the surface
  model. Both depend on chosen parameters.
- Not scanned: krate 50 s^-1 (asked for by the review), other rates near 15 s^-1, other alpha,
  shear scans of other patch lengths, and whether faster dissolved kinetics would move the
  bistable range up to Shen's shear rates.
  "Hysteresis tells the two apart" holds only for the cases scanned.

An earlier "critical shear" quoted for the dissolved model was only where its smooth curve
crossed an arbitrary 90 nM cut-off; it was withdrawn. The ignition bisection above has the same
weakness wherever the peak rises smoothly through 50 nM, which is why the bracket-end peaks are
printed.

## 8. The no-flow threshold: one J_tf cannot fit Shen and Kastrup

Without flow, Kastrup et al. found that circular TF patches 165 um or more across clotted and
patches 90 um or less did not (Biophys J 2007). In their earlier study (PNAS 2006), patches of
200 um or more clotted and patches of 50 um or less did not in all 14 experiments, while 100 um
patches clotted in only 4 of 14, after 12-19 min: a threshold of about 100 um. Set against
Shen's threshold patch of about 400 um at 40 s^-1, the flow threshold is about 2-4 times the
static one (targets T10: 400/165 = 2.4 to 400/100 = 4).

- With the Shen-fitted J_tf, a patch switches on without flow between 7 and 8 um (validate
  part c, on a 1 um grid along the wall, the same at dy = 2 and 1 um). That is about 17 times
  too small (128 um, the middle of 90-165 um, against 7.5 um), and the flow threshold at
  40 s^-1 (289-291 um, validate part a) is about 40 times the static one, not 2-4.
- Tuned instead to a 128 um no-flow threshold, J_tf is 21.3 times smaller (2.548e-8; 2.531e-8
  stays off), and the 200 um and 400 um patches then switch at 0.121 and 0.297 s^-1 (validate
  part e), about two orders of magnitude below Shen's 5-40 s^-1.

The model does not reconcile the two data sets with one J_tf. Candidate explanations, none
tested here:
1. **Different TF surfaces.** Shen's TF surface density could not be retrieved. Both papers come
   from the same lab, which makes a large difference less likely, but does not rule it out.
2. **Geometry.** The model's 2-D patch is a strip across the wall; Kastrup's patches are
   circular (PNAS 2006 gives patch size as the diameter of a circular patch). Without flow a
   disc must be about 2.6-2.7 times wider than a strip (x2.65 at 7 um, x2.58 at 8 um) to give
   the same basal (linear) wall concentration at the patch centre (scripts/strip_vs_disc.jl, an
   estimate without the switch: a 7 um strip matches an 18.6 um disc). That brings the gap from
   about 17x to about 6.5x, but does not close it.
3. **Timing and model class.** The model has no biochemical lag phase and reports steady
   states. Without flow every logged run that switched on took 25 s or more to reach K, against
   3-4 s in the spot checks under flow, and within each J_tf the slowest were nearest
   threshold, where the state lingers near the fold: with the fitted J_tf an 8 um patch, just
   above the 7-8 um threshold, reaches K after 117 s (155 s at dy = 1 um) and a 10 um patch
   after 25-27 s (validate part c); with the J_tf tuned to Kastrup (21.3 times lower), 200 and
   160 um patches, 56% and 25% above its 128 um threshold, take 146 and 208 s, and the 128 um
   patch, at the threshold by construction, 1976 s, about 33 min (validate part e). A finite
   observation window therefore barely moves this model's no-flow threshold and cannot close
   the gap. Kastrup's static threshold is stochastic (4 of 14 runs at 100 um, after 12-19 min);
   a model with a biochemical lag phase could behave differently within a finite window.

Targets section 4 (refs/step2_targets.md) is only partly met. It asked for the threshold to
collapse toward the static bracket as flow goes to zero: **not met**. It also assumed the full
Hockin-Mann network under flow: **not met** either (only k41 * [ATIII] enters Step 2). The 5 and
40 s^-1 outcomes are met, and so is section 4's bracket for the threshold patch at 40 s^-1
(200-400 um; the model gives 289-291 um), all built in by the calibration, although T5 as
corrected puts that threshold near 400 um, which the model would give only with a switch near
21 s^-1 (sections 4 and 5). Control by shear rate rather than flow rate is met, but not
invariance "to within the solver's resolution": the switch moves by about 4% (2.7-4.5%) over a
16-fold range of flow rate, more than the 1% bisection tolerance, and the shift persists on
part h's finer grid. A threshold patch that grows with shear is also met.

## 9. Limitations

- **Geometry.** Plane 2-D channel with a strip patch. Shen used circular capillaries; Kastrup's
  patches are circular. Near the wall both channels are shear flows, which is why wall shear
  rate controls the result, but absolute numbers would shift.
- **Phenomenological switch.** J_amp, K and n are chosen, J_tf is fitted, and the fold comes
  from the assumed n = 2 together with the chosen amplification strength (section 6).
- **One species.** Thrombin only: no fibrin, no platelets, no depletion of prothrombin or other
  zymogens. The Shen results used here are for normal pooled platelet-poor plasma; Shen also
  reports platelet-rich plasma (on at 20, off at 80 s^-1, targets T4) and whole blood behaving
  similarly, which the model does not address.
- **No lag phase.** Under flow the model reaches K within seconds away from the switch (3-4 s
  in the spot checks), and after about 100 s just below it (98 s at 28.055 s^-1, section 6);
  without flow it took 25 s to 33 min in the runs logged, longer, for a given J_tf, the closer
  the patch is to threshold (section 8). These delays come from transport and antithrombin
  clearance and are longest near the fold; none comes from a biochemical lag phase. Experiments
  report initiation after about 100-300 s under flow (a citing paper's summary of Shen 2008,
  refs/step2_targets.md section 2, grade B), with widely varying times near threshold; without
  flow, the near-threshold 100 um patches that clotted (4 of 14, Kastrup 2006) took 12-19 min.
- **Start-up.** Results assume steady flow at full shear from t = 0; a 1.5 s still start flips
  the 40 s^-1 result, and so does a 5 s ramp of the shear up to 40 s^-1, while a 2 s ramp does
  not (section 6).
- **Static limit fails** (section 8).
- **Calibration.** Fitted to 28 s^-1, 12% above Shen's stated 25 s^-1, not to Shen's figure
  itself. The default grid reads the switch shear about 3% high; the fit absorbs this.
- **Comparison model.** The dissolved-switch model differs from the surface model in more than
  anchoring (section 7).

## 10. Testable predictions

1. **Switch shear nearly proportional to patch length** (exponent about 0.95 with the
   Shen-fitted J_tf; about 1.3 with the J_tf tuned to Kastrup, where the switch shears are far
   lower, 0.121 and 0.297 s^-1 for 200 and 400 um, validate part e). Shen's results already
   imply that the critical shear rate rises with patch size (about 25 s^-1 for a 200 um patch; a
   threshold patch of about 400 um at 40 s^-1), as Kastrup et al. (2006) expected for faster
   removal of activator by flow. Taken at face value, those two results give a rise of only x1.6
   per doubling of patch length (exponent about 0.7), against the model's x1.95, so Shen's data
   do not support the near-proportionality and may contradict it (both values are grade B, and
   the 400 um patch is at threshold, with widely varying clot times). Near-proportionality is
   what Leveque mass transfer gives
   for any threshold set at a fixed mass-transfer coefficient (section 6, item 5; the dissolved
   model scales roughly the same way, section 7), so it tests transport control rather than the
   switch mechanism.
2. **Two thresholds (hysteresis).** If the surface amplification is cooperative and strong
   enough (n = 2 here, an assumption; with n = 1 there is no hysteresis, section 6), a patch
   that has initiated stays active when the shear is raised past the initiation threshold, and
   washes out only at a second, higher shear rate: for a 200 um patch, 61.4-61.7 s^-1 against
   28 s^-1 for initiation (grid: between 40 and 45 s^-1 with cells 2.5 um long, so the size of
   the gap is not established). The washout shear depends on the unmeasured J_amp and K, and so does
   whether there is a gap at all (given n = 2, it needs an amplification strong compared with
   the basal production, as chosen here); its size depends on the chosen parameters. (The
   lumped fold picture of section 6 would end the window where the patch's mass-transfer
   coefficient reaches J_amp / (2K), near 1100 s^-1 with section 6's scaling, far above the
   model's washout shear on either grid (61.5 s^-1 with 5 um cells, 40 to 45 s^-1 with 2.5 um
   cells), so it does not predict the washout.) To test it, read thrombin itself (a
   fluorogenic substrate, or fibrin polymerisation blocked with the peptide GPRP): fibrin
   deposited during the active phase could persist after thrombin production stops. In the
   dissolved-switch comparison (section 7) the response of a 200 um patch at 10-40 s^-1 showed
   no hysteresis, but that model is bistable at low shear, so this measurement tests for a fold
   at Shen's shear rates rather than for surface anchoring as such.
3. **Critical shear rises with TF density** as (TF density)^(3/2), if J_tf is proportional to TF
   density and J_amp and K do not depend on it (assumptions; if the surface amplification also
   scaled with TF density the exponent would be 3). Equivalently, the TF density needed at a
   given shear rises as shear^(2/3): x2.9 for 5x the shear, x4.6 for 10x. Okorie et al. (Blood
   2008) measured surface TF thresholds (EC50 for platelet and fibrin deposition after 5 min of
   whole blood, treated with corn trypsin inhibitor to block contact activation, over collagen/TF
   microarrays) at 100, 500 and 1000 s^-1: 3.6, 8.4 and 10.2 molecules/um^2 (targets T13 and
   section 5, grade B), a rise of x2.3 and x2.8. The
   measured rise is slower than the model's under these assumptions; if J_amp also scaled with
   TF density the model's rise would be shear^(1/3), x1.7 and x2.2, slower than measured. That
   experiment is outside the model's scope (whole blood, platelets, arterial shear), so this is
   a comparison, not a test.

## 11. Prior work and what is new

- **Surface autocatalytic switch with patch-size and flow thresholds:** Beltrami E, Jesty J. The
  role of membrane patch size and flow in regulating a proteolytic feedback threshold on a
  membrane: possible application in blood coagulation. Math Biosci 2001;172:1-13. The
  mechanistic idea of Step 2's model is not new.
- **Thresholds modulated by membrane binding-site density:** Fogelson AL, Kuharsky AL. J Theor
  Biol 1998;193:1-18.
- **Surface-mediated control of coagulation under flow:** Kuharsky AL, Fogelson AL. Biophys J
  2001;80:1050-1074 (flow enters through a well-mixed near-wall layer whose thickness depends on
  flow).
- **Wall-bound feedback (factor VII activation by factor Xa) and flow washout set the onset:**
  Shibeko AM, Lobanova ES, Panteleev MA, Ataullakhanov FI. BMC Syst Biol 2010;4:5.
- **TF-patch thresholds against injury size and shear rate under venous flow, with platelet
  count:** Bouchnita A, Terekhov K, Nony P, Vassilevski Y, Volpert V. PLoS One
  2020;15:e0235392.
- **Threshold in TF density on activated, intact endothelium under slow venous flow (no
  injury):** Elizondo P, Fogelson AL. Biophys J 2016;111:2722-2734.
- **The experimenters' own explanation:** Kastrup CJ, Runyon MK, Shen F, Ismagilov RF. PNAS
  2006;103:15747-15752, explain the no-flow patch-size threshold with a modular mechanism
  (autocatalytic production of activators, their linear consumption, clotting above a threshold
  concentration). The threshold patch size is set by a Damkohler number (reaction speed against
  transport speed): activators are made at the patch and removed by diffusion. Their
  illustrative simulations make activator at the patch surface and autocatalytically in
  solution, and their chemical analogue runs entirely in solution. Kastrup CJ, Shen F, Runyon
  MK, Ismagilov RF. Biophys J 2007;93:2969-2977, characterise the no-flow threshold. Shen F,
  Kastrup CJ, Liu Y, Ismagilov RF. Arterioscler Thromb Vasc Biol 2008;28:2035-2041, explain the
  shear threshold in the same terms: a high shear rate prevents initiation by removing activated
  coagulation factors from the patch. Section 7 is in line with a transport-controlled dissolved
  response; for a 200 um patch it showed no hysteresis at Shen's shear rates, and a steep case
  (a 400 um patch at 20 s^-1) was not checked for one.
- **Surface TF thresholds at venous and arterial shear:** Okorie UM, Denney WS, Chatterjee MS,
  Neeves KB, Diamond SL. Blood 2008;111:3507-3513.
- **The clotting chemistry of Step 1:** Hockin MF, Jones KC, Everse SJ, Mann KG. J Biol Chem
  2002;277:18322-18333; SBML: BioModels BIOMD0000000335.
- **Mass transfer from a wall strip in shear flow:** Leveque A. Annales des Mines 1928;13.

What Step 2 adds is narrow: a minimal model with one fitted parameter and three chosen ones
(J_amp, K, n) that sits between Shen's 5 and 40 s^-1 results for a 200 um patch; control by
wall shear rate rather than flow rate, shown directly; a lumped fold scaling, switch shear ~
(J_tf * J_amp / K^2)^(3/2) * L / D^2, checked numerically; a hysteresis between switching on
and washing out (given n = 2 and the chosen amplification; seen at 40 s^-1 with 5 um and with
2.5 um cells, but how far it extends, and whether any gap is left on a fine grid, is not
established: see the correction at the top); and the explicit finding that the same parameters do not
fit Kastrup's static threshold.

## 12. Abstract-safe statement

> We coupled a phenomenological, wall-anchored, cooperative (Hill exponent 2) coagulation switch
> to advection-diffusion in a plane channel, with antithrombin clearance (k41 * [ATIII]) taken
> from a verified Hockin-Mann implementation, in the spirit of earlier surface-switch models
> (Beltrami & Jesty 2001). One parameter, the basal tissue-factor production, was fitted so that
> a 200 um patch switches at 28 s^-1, between the 5 s^-1 (initiation) and 40 s^-1 (no
> initiation) that Shen et al. (2008) report for a 200 um patch (their stated threshold is
> about 25 s^-1); the amplification strength, its midpoint and the Hill exponent were chosen,
> not fitted. Without further fitting, and for steady flow from the start, the switch was set by
> wall shear rate rather than flow rate (about 4% spread over a 16-fold range of flow rate) and
> its shear rose nearly in proportion to patch length, as Leveque mass transfer predicts. With
> the assumed cooperativity and the chosen amplification strength, the threshold is a fold with
> hysteresis on the grid used. How far the hysteresis extends depends on the grid (61 s^-1
> with 5 um cells, 40 to 45 s^-1 with 2.5 um cells) and on the chosen amplification parameters,
> so no value should be quoted for it. With the same parameters the no-flow
> threshold of the model's 2-D strip patch is about 17 times smaller than Kastrup et al.
> measured (about 6.5 times after a strip-to-disc geometry estimate), and the model has no
> biochemical lag phase: under flow, away from the switch, it initiates within seconds.

Before submitting, confirm Shen's "about 25 s^-1" in the paper itself (the Results text and
Fig. 2C): it is grade B, seen only in search-engine snippets (refs/step2_targets.md, section 3
item 1); if it cannot be confirmed, drop that parenthesis from the statement. Check Kastrup et
al. (Biophys J 2007) too: the 90-165 um bracket behind "17 times" is grade B (targets T7), and
"6.5 times" assumes their patches were circular, which refs/step2_targets.md records only for
PNAS 2006 (T8). Do not say that the full Hockin-Mann network was simulated under flow; that the
model reproduces Shen's 5 and 40 s^-1 results without fitting; that the 28 s^-1 switch matches
Shen's stated threshold (it is 12% above it); that the near-proportionality to patch length
agrees with Shen's data (their two numbers suggest a weaker rise, section 10); or that surface
anchoring is required for a threshold.

## 13. Reproduce

Each command runs from the HemoOS folder in PowerShell; the line above it says what it does.
Times are rough guides from runs on a 4-core server, mostly with other jobs running at the same
time. Parts b, d, g and i ran only under heavier load (13.5, 16, 25 and 3 min); the times given
for them below allow for the 1.3-2.3x slow-down that this load caused for parts c and h. A
laptop may be faster or slower.

    # all tests (302 with those of steps 3 and 4; about 4 min)
    julia --project=. test\runtests.jl
    # the six quick checks: three built into the calibration, the jump, the hysteresis, and
    # the same-flow-rate pair (about 1-2 min)
    julia --project=. scripts\step2.jl quick
    # all checks and both figures (about 15-20 min)
    julia --project=. scripts\step2.jl
    # find J_tf for a target shear (about 3 min); add e.g. 25 to refit. It only prints the value:
    # see section 4 for how to use it
    julia --project=. scripts\calibrate_step2.jl
    # validation, one part at a time (c about 20-25 min; g 10-20 min; h 10-15 min; a and b
    # 5-10 min; d 5-12 min; e about 5 min; f, i, j 1-2 min)
    julia --project=. scripts\validate_step2.jl a
    #   a  switch shear against patch length; threshold patch at 40 s^-1; the jump at the switch
    #   b  shear rate against flow rate (vessels 100 and 400 um tall; 200 um is part a)
    #   c  the spot checks over the full 800 s window; time to K; the no-flow bracket
    #   d  grid convergence
    #   e  J_tf tuned to Kastrup's no-flow threshold; the flow switch it gives; time to K
    #   f  a still start, a ramp of the shear, and a uniform push, at 40 s^-1
    #   g  scaling with J_tf, J_amp and K
    #   h  J_amp x4 on a finer grid
    #   i  the washout shear (the upper end of the hysteresis)
    #   j  the n = 1 control
    # the dissolved-switch comparison (section 7); about 2-30 min per line: the default scan
    # about 15 min, "15:2.25e-4 15:4e-4" and "ignite 15 1 5 20 40" about 30 min each
    julia --project=. scripts\compare_dissolved_switch.jl
    julia --project=. scripts\compare_dissolved_switch.jl 15:2.25e-4 15:4e-4
    julia --project=. scripts\compare_dissolved_switch.jl 15:2.25e-4 S10,11,11.5,12,12.5,13,14
    julia --project=. scripts\compare_dissolved_switch.jl 15:2.25e-4 S11.6,11.7,11.8,11.85,11.9,11.95
    julia --project=. scripts\compare_dissolved_switch.jl 15:0 S0.5,1,2,4
    julia --project=. scripts\compare_dissolved_switch.jl ignite 15 1 5 20 40
    julia --project=. scripts\compare_dissolved_switch.jl ignite 15 20 L100
    julia --project=. scripts\compare_dissolved_switch.jl ignite 15 20 L400
    # strip versus disc patch without flow (seconds)
    julia --project=. scripts\strip_vs_disc.jl
