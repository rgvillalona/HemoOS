# HemoOS research step 4 (first version): from the start of clotting to a fibrin gel that closes the vessel

Written 15 November 2026, and rewritten twice the same day: after an independent recomputation
and a first code review, and again after a second code review and an audit of every claim in
these notes (section 7). The first review changed what this step may claim: results that used
the step 2 switch close to its threshold turned out to depend on the grid, and were withdrawn.
What is left rests on cases that hold on finer grids. Code: `src/fibrin.jl` (the model) and
`src/clotview.jl` (pictures). Scripts: `scripts/step4.jl`, `scripts/grid_check.jl`,
`scripts/clot_try.jl`, `scripts/fibrin_flux.jl`. Tests: the last nine sections of
`test/runtests.jl`. Every literature value used here was seen only in search-engine excerpts of
the papers, not in the papers themselves (grade B), unless it says otherwise. Read each in its
paper before quoting it.

## 1. Summary

- **Why this step.** Step 2 decides whether clotting starts on a patch of tissue factor (TF).
  The array calculation of step 3 then treats the vessel as blocked. That was an assumption
  (step 3 notes, limitation 1). This step puts a first model between "clotting starts" and
  "vessel blocked".
- **What was built.** Thrombin converts the plasma's fibrinogen to fibrin, at the rate measured
  for that reaction. Where fibrin next to a wall or next to gel reaches the gel point, the plasma
  there becomes gel. The gel narrows the vessel and the flow is recomputed, either at a fixed
  flow rate (a pump) or at a fixed pressure drop (a vessel inside a network), in which case the
  flow can stop. Nothing is fitted. Plasma only: no platelets and no red cells.
- **What is verified.** The numerics: the flow field is free of divergence and carries the same
  flow through every cross-section, a uniform field stays uniform around the gel, the budget of
  one step is exact, without gel the solver reproduces the step 2 solver, and at steady state
  what goes in comes out (18 of 18 script checks, 88 tests). For a fixed thrombin release an
  independent solver, written from a description of the model, gave the same numbers
  (section 7). On 29 December 2026 the fibrin part was set against a flow experiment at 12
  conditions, by a rule fixed before the run. It does NOT agree with it: the model gels too
  easily (section 9). On 30 December it was run there once more with fibrin forming ten times
  more slowly, as a calibration and not a test: its gel and no gel are then the experiment's
  at 11 of the 12 conditions (section 9).
- **What it shows**, for a channel 20 um tall with 350 um of exposed TF (threshold 63.0 s^-1,
  so half the threshold is about 30 s^-1):
  1. *With the literature's kinetics fibrin forms fast.* If the patch is switched on along its
     whole length, the plasma next to the lower wall reaches the gel point on the patch at half the
     threshold shear rate, and 294 and 584 um after the patch at 0.8 and 0.95 of it. A vessel
     that runs on a little farther than that closes at fixed pressure within 6 to 18 s (at 0.8
     of the threshold a vessel ending 350 um after the patch closed and one ending 300 um after it
     did not); one that ends sooner forms no gel. With the flow rate held fixed, a short vessel
     only gets a layer of gel on its wall and stays open; a longer one closes as well.
  2. *Whether the whole patch is on is the open point.* At half the threshold it is, on every
     grid tried, and the step 2 switch then closes a vessel that ends only 50 um after the patch
     in 18 s. Nearer the threshold only the downstream part of the patch switches on. How much
     depends on the grid, and the usual grid overstates it. With only the downstream part on,
     the gel point is reached 1210 um after the patch at 0.65 of the threshold and not within
     3 mm at 0.8 or above.
  3. *So*, with the model's own thrombin release and the literature's kinetics, "clotting
     starts" becomes "vessel blocked" up to about half the threshold shear rate. Between half
     and the whole threshold it is not settled. For the
     array of step 3: of the vessels in which clotting starts, between 27% and 68% would
     also close if vessels run on 250 um after the TF (27% to 64% if closing needs 50 um more
     than the gel point's distance).
  4. *Two things the model does not pin down matter more than all of that.* The thrombin
     release: with five times more (the level a TF surface in whole blood reached after 500 s)
     the switch is strong enough to hold the whole patch on right up to the threshold, and a
     vessel that ends 100 um after the patch closes at 0.8 and 0.95 of the threshold, 6.6 and 7.3 s
     after the flow starts. And how fast fibrin gels: clinical clotting times are
     ten or more times longer than the model's gel time at the same thrombin, and with gelation
     ten times slower the gel point at half the threshold is reached 3.6 mm after the patch,
     so a vessel of ordinary length would not close.
- **What it does not show.** That vessels in a tumour are blocked, or that they are not. Blood
  has platelets, which build most of a clot under flow, and red cells; a real vessel ends at a
  junction; the gel is assumed to stick to the wall and to hold against the pressure. Section 8
  lists the limits.

## 2. The model (`src/fibrin.jl`)

A plane channel of height H with a TF patch on its lower wall, as in step 2. Three fields:

    thrombin A (nM):    dA/dt + u.grad A = D_A lap A - k_inh A,   released on the patch
    fibrinogen F (uM):  dF/dt + u.grad F = D_F lap F - r
    fibrin P (uM):      dP/dt + u.grad P = D_P lap P + r
    r = kcat * [thrombin] * F / (Km + F)

Plasma enters with F = F0 and no thrombin or fibrin. **Gel.** A cell becomes gel when its fibrin
reaches the gel point, theta * F0, and it touches a wall or a gel cell directly below or above
it in its column. So gel grows from the walls inward, column by column; it does not spread
sideways from one column to the next, and fibrin above the gel point in the middle of the
stream, touching nothing, is carried on. In gel there is no flow and the fibrin stays where it
is; thrombin and fibrinogen still diffuse through gel and react there, so the fibrin locked in
gel goes on rising. **Flow.** At each position along the channel the plasma has a parabolic
profile across the gap that is open (the lubrication approximation, exact for a slowly varying
gap), with the same flow rate through every cross-section. `mode = :flow` keeps that flow rate
fixed. `mode = :pressure` keeps the pressure drop over the computed stretch fixed: each passage
between two neighbouring columns resists in proportion to 1/(its opening)^3, so the flow falls
as the gap narrows. Either way the flow is zero once the vessel is closed: a column filled with
gel, or two neighbouring columns whose openings no longer overlap. A fixed pressure drop is the
reasonable condition for one small vessel in a network, where the blood can go another way; a
fixed flow rate is what a syringe pump imposes in a flow chamber.

Two times are reported besides the first gel: when the smallest opening is first narrower than
3 um (too narrow for a red cell, so no more oxygen is carried through) and when the flow has
fallen below 1% of its starting value.

**Where the thrombin comes from.** Either the step 2 switch (`SurfaceClotting`), so that
clotting has to start by itself, or, with the keyword `flux`, a fixed release over the patch
(as in a membrane experiment, section 9). Most of section 5 uses a fixed release of the
switch's own full rate, J_amp = 1e-4 nM*m/s, because with the release given the fields are
smooth and the grid matters little (section 4), while the switch is not resolved close to its
threshold (section 5.2).

## 3. Parameters and where they come from

| Quantity | Value | Source | Grade |
|---|---|---|---|
| Fibrinogen in plasma, F0 | 8.8 uM (3 g/L at 340 kDa) | textbook range 2 to 4 g/L | C (from memory) |
| kcat, thrombin releasing fibrinopeptide A | 84 s^-1 | Higgins, Lewis and Shafer, J Biol Chem 1983;258:9276 (PubMed 6409903): "kcat = 84 +/- 4 s^-1 and Km = 7.2 +/- 0.9 uM", pH 7.4, 37 C | B |
| Km | 7.2 uM | same | B |
| Gel point, theta | 0.2 | Weisel and Litvinov, Blood 2013;121:1712: "The gel point occurs relatively early in polymerization, when only about 15% to 20% of the fibrinogen has been incorporated into the gel" | B |
| D of fibrinogen, of fibrin | 2.47e-11, 1.50e-11 m^2/s | `refs/step2_targets.md` (arXiv:2512.12859, Table C3) | B |
| Thrombin: D, inactivation, release | as step 2 | `refs/step2_notes.md` | - |
| Opening too narrow for a red cell | 3 um | red cells pass capillaries of about that width | C (from memory) |

**The thrombin release is one weak point.** In step 2 only the product J_tf * J_amp / K^2 is
pinned by the flow experiment; the amplified release J_amp = 1e-4 nM*m/s was chosen. In the units
of the experimental literature that is 1e-13 nmol/um^2/s (1 nM*m/s = 1e-9 nmol/um^2/s). The
literature (all grade B): a membrane experiment used thrombin releases of 1e-13 to 1e-11
nmol/um^2/s (Neeves, Illing and Diamond, Biophys J 2010;98:1344); in whole blood on collagen with
TF "the thrombin wall flux increased linearly with time to about 0.5 x 10^-12 nmol/um^2 sec during
the first 500 seconds of clotting" (Zhu et al., J Biol Chem 2016, PMC5087723); and the same
paper says that "under venous shear condition, a wall thrombin flux of 10^-11 nmol/um^2-s is
required for platelet-free plasma to form a three-dimensional fibrin network". So the model's
release sits at the low end of the measured range, and section 5.5 repeats the calculation with
five times more. Note that the last quotation asks for a hundred times the model's release
before plasma forms a fibrin network under venous flow (in a flow chamber, not in a 20 um
vessel). Whether this model gels too easily is what the experiment of section 9 can test.

**The gel time is the other, and it points the other way.** The model's still plasma reaches
the gel point in 20.0 s at 2.0 nM, 8.0 s at 5.0 nM, 4.0 s at 10.0 nM, 2.0 s at 20.0 nM of thrombin. Clinical thrombin clotting times are
14 to 25 s with reagents of 1.5 to 7.5 NIH units/mL (laboratory procedure sheets, grade B;
1 unit/mL is about 10 nM, from memory). At 15 to 75 nM the model gels in 2.7 to 0.5 s, so the
clinical times are about 10 to 25 times longer than the model's at the reagent's thrombin
level. If the reagent is diluted in the plasma the factor is smaller (diluted to a third: 3 to
9 times); that dilution has not been read. Part of the difference is the time fibrin takes to
polymerise, which the model does not have, and part is how a clot is detected. Section 5.5
repeats the calculation with a tenfold slower gelation, which by these numbers is the
realistic case rather than a pessimistic one.

## 4. Numerical verification

Tests (`test/runtests.jl`, 88 in nine sections): the conversion rate and the exact gel time of
still plasma; the flow field on an uneven gel (the same flow through every cross-section,
divergence of every cell zero to rounding, no flow through any face of a gel cell, Poiseuille
cell by cell when open, flow proportional to gap cubed at fixed pressure and exactly unchanged
without gel, zero when a column is closed); a passage between two columns that narrows to one
cell and then closes (all the flow goes through the one cell, a field marched through it stays
between zero and its inflow value, and there is no flow anywhere once the openings no longer
overlap); a uniform field stays uniform to 1e-12 around gel, and fibrin stays out of gel; the
budget of one transport step is exact (inflow, outflow, inlet diffusion, wall source); the gel
rule converts only cells that touch a wall or gel; without gel the solver gives the step 2
solver's wall thrombin within 1.5%, and with equal diffusivities fibrinogen plus fibrin stays
at F0 everywhere; a strong fixed release closes a small channel; the record starts at time
zero, holds the end state once and follows the interval asked for; the run stops when the flow
does, or a set time later; a vessel in series slows the closing; a run without gel, and a run
whose gel stops growing with the vessel open, are found steady; the pictures use the same
colour bands in the still and in the playback page.

Script checks (18 of 18 passed): steady states reached; at the steady state the thrombin released
equals what is carried out plus what is inactivated (largest mismatch 0.01%) and the fibrinogen
entering equals fibrinogen plus fibrin leaving (0.0%); distances grow and conversion falls
with the shear rate; at half the threshold the switch has the whole patch on at the full rate
on three grids, and agrees with the fixed release (thrombin leaving the patch 15.7 against
15.93 nM, whole vessel past the gel point from 118 against 113 um); at 1.05 of the threshold
nothing happens (0.2% of the fibrinogen converted at most); short vessels form no gel and long
ones close, in the right order of events; the shortest closing vessel is within 100 um of the
predicted distance; the two cases with five times the release; and the grid check below.
One check is marked "known limit, still present" (and 2 more in `scripts/grid_check.jl`): they
pass as long as the grid dependence of section 5.2 is there, and will fail, as a reminder to
revise these notes, once the solver is improved.

**Grid, for a fixed release** (the whole patch on at 0.8 of the threshold, flow held fixed, no gel):

| Grid | Thrombin leaving the patch (nM) | Gel point at the lower wall (um after the patch) | Across the whole vessel (um) |
|---|---|---|---|
| cells 5 by 1 um (as used) | 10.11 | 294 | 532 |
| cells half as tall | 10.11 | 293 | 531 |
| cells half as long | 10.11 | 297 | 534 |

With the thrombin release given, thrombin and the gel-point distances change by at most about
2% (3 to 7 um) on finer grids: the fields are smooth. The independent solver of section 7
agrees on a grid 4 times finer along the vessel and 8 times finer across it. The closure runs
with gel are not repeated on a finer grid by the script. The second review repeated two of
them (its own runs, section 7): with the whole patch on at 0.8 of the threshold the 800 um
vessel closed at 6.38, 6.35, 6.39 and 6.34 s on cells of 5 x 1, 2.5 x 1, 5 x 0.5 and
2.5 x 0.5 um, and the 350 um vessel, the shortest that closes, at 14.0, 14.7, 13.4 and 13.8 s;
halving the time step changed these by under 0.4%.

## 5. Results (`scripts/step4.jl`; channel 20 um tall, 350 um of TF, threshold 63.0 s^-1)

### 5.1 Flow held fixed, no gel allowed: where the plasma passes the gel point

Steady state, 3000 um computed after the patch. Distances in um after the END of the patch.

**(a) The patch switched on along its whole length** (a fixed release of 1e-4 nM*m/s, the
switch's full rate, everywhere on the patch):

| Share of threshold | Shear rate (s^-1) | Thrombin leaving the patch (nM) | Gel time of still plasma at that level (s) | Lower wall | Upper wall | Whole vessel | Fibrinogen converted at the outlet (%) |
|---|---|---|---|---|---|---|---|
| 0.5 | 31.5 | 15.9 | 2.5 | on the patch | 75 | 113 | 95 |
| 0.65 | 40.9 | 12.4 | 3.2 | 39 | 235 | 296 | 81 |
| 0.8 | 50.4 | 10.1 | 4.0 | 294 | 441 | 532 | 65 |
| 0.9 | 56.7 | 9.0 | 4.4 | 483 | 606 | 718 | 56 |
| 0.95 | 59.8 | 8.6 | 4.7 | 584 | 698 | 820 | 52 |
| 1.0 (the threshold itself) | 63.0 | 8.1 | 4.9 | 691 | 795 | 929 | 48 |

Fibrin builds up along the vessel, fastest next to the walls where the plasma is slowest, so the
gel point is reached first at the lower wall, then at the upper wall, then across the vessel.

**(b) Only the downstream part of the patch switched on.** Section 5.2 explains why this case
is needed: at a share f of the threshold, a fine grid should show the switch on from a point
about f of the way along the patch at the latest. So here the last (1 - f) of the patch
releases at the full rate and the rest does not. (At 0.5 itself the whole patch is on; the 0.5
row is the limit for shear rates just above it.)

| Share of threshold | Shear rate (s^-1) | Length switched on (um) | Thrombin leaving the patch (nM) | Lower wall | Upper wall | Whole vessel | Fibrinogen converted at the outlet (%) |
|---|---|---|---|---|---|---|---|
| 0.5 | 31.5 | 175.0 | 8.11 | 342 | 395 | 462 | 70 |
| 0.55 | 34.6 | 157.5 | 6.66 | 552 | 584 | 667 | 58 |
| 0.6 | 37.8 | 140.0 | 5.44 | 829 | 845 | 943 | 47 |
| 0.65 | 40.9 | 122.5 | 4.41 | 1210 | 1216 | 1328 | 37 |
| 0.8 | 50.4 | 70.0 | 2.05 | not within 3000 | not within 3000 | not within 3000 | 16 |
| 0.9 | 56.7 | 35.0 | 0.91 | not within 3000 | not within 3000 | not within 3000 | 6 |
| 0.95 | 59.8 | 17.5 | 0.43 | not within 3000 | not within 3000 | not within 3000 | 3 |

The two cases bracket what the step 2 switch does between half and the whole threshold. They
differ a great deal: at 0.8 of the threshold the gel point is reached 294 um after the patch
in one and not within 3 mm in the other.

### 5.2 How much of the patch the step 2 switch turns on, and what depends on the grid

The step 2 switch, from clean plasma, in the step 2 solver (the patch and its surroundings
only), with cells 5, 2.5 and 1.25 um long and 1 um tall:

| Share of threshold | Shear rate (s^-1) | Cell length (um) | Share of the patch switched on (%) | Mean release (% of the full rate) | Thrombin leaving the patch (nM) |
|---|---|---|---|---|---|
| 0.5 | 31.5 | 5 | 100 | 99 | 15.69 |
| 0.5 | 31.5 | 2.5 | 100 | 98 | 15.66 |
| 0.5 | 31.5 | 1.25 | 100 | 98 | 15.63 |
| 0.65 | 40.9 | 5 | 100 | 98 | 12.12 |
| 0.65 | 40.9 | 2.5 | 99 | 98 | 12.07 |
| 0.65 | 40.9 | 1.25 | 86 | 85 | 10.50 |
| 0.8 | 50.4 | 5 | 93 | 91 | 9.18 |
| 0.8 | 50.4 | 2.5 | 60 | 58 | 5.92 |
| 0.8 | 50.4 | 1.25 | 32 | 32 | 3.23 |

At half the threshold the whole patch is on and releases at the full rate, on every grid: case
(a) of section 5.1 is the model's answer there. At 0.65 and 0.8 of the threshold the usual
5 um grid shows nearly the whole patch on, and finer grids show less and less. **The 5 um
numbers overstate the thrombin released there** (at 0.8 of the threshold: 9.2 nM leaving the
patch with 5 um cells, 5.9 with 2.5 um, 3.2 with 1.25 um), and the answer has not settled.

`scripts/grid_check.jl` (7 of 7 checks) takes this further, with cells down to 0.625 um long and 0.5 um tall:

| Share of threshold | Shear rate (s^-1) | Cells, long x tall (um) | Share of the patch switched on (%) | Thrombin leaving the patch (nM) |
|---|---|---|---|---|
| 0.3 | 18.9 | 5 x 1.0 | 100 | 25.62 |
| 0.3 | 18.9 | 2.5 x 1.0 | 100 | 25.60 |
| 0.3 | 18.9 | 1.25 x 1.0 | 100 | 25.59 |
| 0.3 | 18.9 | 0.625 x 1.0 | 100 | 25.58 |
| 0.3 | 18.9 | 1.25 x 0.5 | 100 | 25.61 |
| 0.3 | 18.9 | 0.625 x 0.5 | 100 | 25.60 |
| 0.5 | 31.5 | 5 x 1.0 | 100 | 15.68 |
| 0.5 | 31.5 | 2.5 x 1.0 | 100 | 15.65 |
| 0.5 | 31.5 | 1.25 x 1.0 | 100 | 15.63 |
| 0.5 | 31.5 | 0.625 x 1.0 | 99 | 15.61 |
| 0.5 | 31.5 | 1.25 x 0.5 | 100 | 15.64 |
| 0.5 | 31.5 | 0.625 x 0.5 | 99 | 15.63 |
| 0.65 | 41.0 | 5 x 1.0 | 100 | 12.11 |
| 0.65 | 41.0 | 2.5 x 1.0 | 99 | 12.06 |
| 0.65 | 41.0 | 1.25 x 1.0 | 86 | 10.48 |
| 0.65 | 41.0 | 0.625 x 1.0 | 65 | 7.96 |
| 0.65 | 41.0 | 1.25 x 0.5 | 94 | 11.37 |
| 0.65 | 41.0 | 0.625 x 0.5 | 74 | 9.07 |

At 0.3 and 0.5 of the threshold the whole patch stays on however fine the grid. At 0.65 less of
it is on as the cells get shorter, and more again when they are made less tall: the answer there
has not settled in either direction.

**This limit is a shear rate, not a share of the threshold.** All of the above is for 350 um of
TF, where half the threshold is 31.5 s^-1. Whether the switched-on state can spread upstream
depends on the flow next to the wall, not on the patch's length. The second review ran other
lengths (its own runs, not in this package): a 100 um patch was fully on at 0.5, 0.8 and 0.95
of its threshold (9.7 to 18.4 s^-1) with cells down to 1.25 um, and a 200 um patch was 98 to
100% on at 29.6, 33.3 and 35.1 s^-1 with cells down to 0.625 um. So the limit lies between
about 35 and 41 s^-1; these notes and the scripts use "about 30 s^-1" (32 in the scripts) as the
safe side of it. For a longer patch, half of its threshold is above that limit.

**What else does and does not hold on finer grids** (`scripts/grid_check.jl`, Parts 1 and 2).
The threshold at which clotting starts from clean plasma:

| Channel (um) | TF length (um) | Cells 5 um long (s^-1) | 2.5 um (s^-1) | Change (%) | 1.25 um (s^-1) | Change (%) |
|---|---|---|---|---|---|---|
| 200 | 100 | 14.57 | 14.20 | -2.5 | - | - |
| 200 | 200 | 28.06 | 27.49 | -2.0 | 27.22 | -1.0 |
| 20 | 350 | 63.04 | 62.03 | -1.6 | 61.40 | -1.0 |

It falls by about 2% when the cells are halved, and by 0.49 and 0.62 times as much again when they
are halved a second time, so it is settling: about 4 to 5% below its value on the usual grid
for the cell length alone, and about 3% when the cell height is refined as well, which moves it
the other way (step 2 notes, section 3). So the rule of step 2, the array of step 3 and the
abstract's numbers stand to within that. The fitted parameter absorbs most of it: refitted so
that 200 um of TF again gives 28.1 s^-1, the grid with cells half as long gives 14.5 s^-1 at
100 um where the usual grid gives 14.6 (the abstract prints 15).

The upper end of the hysteresis of step 2 does not hold: a 200 um patch that is already on
stays on up to 60.0 s^-1 with cells 5 um long (off at 62.0) and only up to 40.0 s^-1 with cells
2.5 um long (off at 45.0).

**Why.** Before a patch switches on, the thrombin made by the tissue factor alone builds up
along the patch. Where it has built up enough, the switch turns on, and from there to the end
of the patch the release is about 180 times larger. At a share f of the threshold shear rate
that point lies about f of the way along the patch (the threshold is nearly proportional to
the patch's length, so a patch f times as long would be exactly at its own threshold).
Upstream of that point the patch can only be on if the switched-on state spreads upstream
against the flow, along the wall, where the flow is slow. At low shear rates it does: at
31.5 s^-1 the whole patch is on however fine the grid. At 41 s^-1 the finer grids show that it
no longer reaches the start of the patch. The likely reason the coarse grid shows otherwise:
the edge of the switched-on region is only 1 to 2 um long (D / (J_amp / K) = 1.3 um; 2.0 um
with the steepest slope of the switch, 0.65 J_amp / K), and the solver's cells are 5 um long
with a first-order advection scheme, which spreads thrombin along the vessel as an extra
diffusion of (flow speed) x (cell length) / 2 would. That artificial spreading lets the
switched-on state creep upstream where real diffusion would not carry it. A second-order
scheme, or cells well under 1 um on the patch, is owed in both solvers before the switch can
be used close to its threshold.

**A number that sorts these cases.** J_amp / (K sqrt(D shear)) compares how fast a switched-on
surface makes thrombin with how fast shear and diffusion carry it off. For the model's switch
it is 1.11 at half the threshold (31.5 s^-1), where the whole patch is on, and 0.97 at 0.65 of the
threshold (41 s^-1), where only part is; for a switch five times as strong it is 4.02 at 0.95 of
the threshold, and the whole patch is on (section 5.5). In these runs the whole patch is on
when the number is above about 1, which for the model's switch means a shear rate below about
(J_amp / K)^2 / D = 39 s^-1. This is an observation from a handful of runs, not a derived law.

**What was withdrawn.** The draft of this step before the first review used the switch on the
5 um grid at 0.8 and 0.95 of the threshold. Its numbers there (gel point 385 and 1997 um after
the patch; "of the vessels in which clotting starts, 48 to 94% close") are withdrawn, and so
are the fill limits of section 5.7 of the step 3 notes.

### 5.3 Gel allowed: does the vessel close?

| Thrombin from | Share of threshold | Vessel after the patch (um) | Held fixed | First gel (s) | Too narrow for red cells (s) | Flow below 1% (s) | Outcome |
|---|---|---|---|---|---|---|---|
| the step 2 switch | 0.5 | 50 | pressure drop | 12.2 | 17.7 | 17.7 | closed |
| the step 2 switch | 0.5 | 400 | pressure drop | 9.7 | 10.4 | 10.4 | closed |
| the step 2 switch | 0.5 | 50 | flow rate | 12.2 | - | - | gel on the wall only; opening 12 um, flow 100% |
| the step 2 switch | 0.5 | 400 | flow rate | 9.7 | 10.8 | 11.1 | closed |
| whole patch on (fixed release) | 0.8 | 150 | pressure drop | - | - | - | no gel |
| whole patch on (fixed release) | 0.8 | 800 | pressure drop | 5.8 | 6.4 | 6.4 | closed |
| whole patch on (fixed release) | 0.95 | 450 | pressure drop | - | - | - | no gel |
| whole patch on (fixed release) | 0.95 | 1100 | pressure drop | 6.8 | 7.2 | 7.2 | closed |
| whole patch on (fixed release) | 0.8 | 200 | pressure drop | - | - | - | no gel |
| whole patch on (fixed release) | 0.8 | 250 | pressure drop | - | - | - | no gel |
| whole patch on (fixed release) | 0.8 | 300 | pressure drop | 7.0 | - | - | gel on the wall only; opening 19 um, flow 100% |
| whole patch on (fixed release) | 0.8 | 350 | pressure drop | 5.9 | 14.0 | 14.0 | closed |

"Closed" means the flow is below 1% and, five seconds later, gel spans the vessel from wall to
wall. With the step 2 switch at half the threshold, clotting starts by itself after 2.8 s, the
first gel forms at 12 s and a vessel that ends 50 um after the patch is closed at 18 s; one
that ends 400 um after it closes at 10 s.

**How long a vessel must be.** With the whole patch on at 0.8 of the threshold, a vessel that
ends 300 um after the patch stays open (the gel point at the lower wall is reached 294 um
after the patch, so a thin layer forms at its very end) and the shortest that closes ends
350 um after the patch, where closing takes 8 s from the first gel. So closing needs a few tens
of um more than the gel-point distance of section 5.1(a). A vessel that runs on past the
whole-vessel distance of section 5.1(a) closes abruptly: 0.6 s and 0.4 s pass between the first
gel and no flow in the 800 um and 1100 um vessels, because when the wall layer forms the whole
cross-section is already near the gel point. A vessel that ends before the gel point is reached
at its lower wall forms no gel in this model.

**Fixed pressure or fixed flow.** At half the threshold the whole vessel passes the gel point
113 um after the patch. A vessel that ends 50 um after the patch, shorter than that, closes at a
fixed pressure drop (the flow slows as the wall layer grows, which gives the fibrin more time)
but at a fixed flow rate only gets a layer of gel, with an opening of 12 um left, and reaches
a steady state. A vessel that ends 400 um after the patch closes either way (11.1 s at fixed
flow, 10.4 s at fixed pressure).

The plug forms at the downstream end of the vessel, where the plasma has been in thrombin
longest, and once the flow has stopped the gel fills the vessel back past the start of the
patch within about twenty seconds (`figures/step4_after.svg`; `figures/step4_clot.html` plays
the run for the switch at half the threshold).

### 5.4 What this means for the vessel array of step 3

In the array, clotting starts in the 49.9% of vessels whose shear rate is below the threshold.
Here a vessel is counted as closing if the gel point is reached at its lower wall before the
vessel ends; by section 5.3 closing needs a few tens of um more than that.
**Upper estimate:** every patch that starts is on along its whole length (section 5.1a).
**Lower estimate:** that holds only up to half the threshold, where the finer grids confirm
it; above that only the downstream part of the patch is on (section 5.1b). With straight lines
between the computed shear rates:

| Vessel after the patch (um) | Upper estimate: closes below (s^-1) | Upper estimate: share of the started vessels (%) | Lower estimate: closes below (s^-1) | Lower estimate: share of the started vessels (%) |
|---|---|---|---|---|
| 50 | 41.3 | 50 | 31.5 | 27 |
| 100 | 43.2 | 55 | 31.5 | 27 |
| 250 | 48.8 | 68 | 31.5 | 27 |
| 500 | 57.2 | 88 | 33.9 | 33 |
| 1000 | 63.0 (all) | 100 | 39.2 | 45 |
| 2000 | 63.0 (all) | 100 | 40.9 or more | 49 or more |

If closing needs 50 um more than the gel point's distance, the 250 um row reads 64% and
27% instead of 68% and 27%. So with the model's own thrombin release and the literature's
kinetics, at least about a quarter of the vessels in which clotting starts also close, even if
they end only 50 um after the TF (those below half the threshold); how many of the rest do is
not settled, and depends on how far vessels run on after the TF. The curve of step 3's
Figure 3b (necrosis against the share of vessels blocked) does not change; what changes is how
many vessels a given TF length blocks. All of this is for 350 um of TF and falls with the two
uncertainties of section 5.5.

### 5.5 What the answer depends on

**More thrombin.** Five times the model's release, 5e-4 nM*m/s (5e-13 nmol/um^2/s), from the
start; that is the level the release in whole blood reached after 500 s (section 3), so "in
under 3 s" below means 3 s of that release, not 3 s after blood first meets the TF. Flow held
fixed and 1000 um computed after the patch for the distances; then a vessel that ends 100 um
after the patch at fixed pressure:

| Patch switched on | Share of threshold | Thrombin leaving the patch (nM) | Lower wall | Upper wall | Whole vessel | A vessel ending 100 um after the patch, fixed pressure |
|---|---|---|---|---|---|---|
| the whole patch | 0.5 | 79.6 | on the patch | on the patch | on the patch | flow below 1% at 2.5 s |
| the whole patch | 0.8 | 50.6 | on the patch | on the patch | 24 | flow below 1% at 2.6 s |
| the whole patch | 0.95 | 42.8 | on the patch | 56 | 97 | flow below 1% at 2.7 s |
| what-if: only the last 122.5 um | 0.65 | 22.0 | on the patch | 192 | 234 | flow below 1% at 5.3 s |
| what-if: only the last 70 um | 0.8 | 10.3 | 439 | 579 | 671 | no gel |
| what-if: only the last 17.5 um | 0.95 | 2.1 | not within 1000 | not within 1000 | not within 1000 | no gel |

With the whole patch on the vessel closes on the spot at every shear rate tried. Is the whole
patch on at this release? The script answers with a switch five times as strong (J_amp x 5 and
J_tf / 5, which leaves the threshold where it is; cells 0.5 um tall, which this steeper switch
needs), in which clotting has to start by itself. At 0.8 and 0.95 of the threshold it has 100% and
100% of the patch on with cells 5 um long and 100% and 100% with 1.25 um; 50.5 and 42.7 nM leave the
patch, as with the fixed release; and the vessel that ends 100 um after the patch closes at
6.6 and 7.3 s, after starting at 2.8 and 3.2 s. So with five times the release the open point of
section 5.2 goes away: the stronger switch holds the whole patch on right up to the threshold
(section 5.2, "a number that sorts these cases"). The rows marked "what-if" are not a state
this stronger switch stays in; they show only that a strong release on a short stretch would
not be enough at 0.8 of the threshold or above.

**Slower gelation.** With kcat divided by ten and the whole patch on at the model's rate:

| Share of threshold | Lower wall | Whole vessel | Fibrinogen converted at the outlet (%) |
|---|---|---|---|
| 0.5 | 3530 | 3617 | 24 |
| 0.8 | not within 8000 | not within 8000 | 15 |

At half the threshold the whole vessel then passes the gel point 32 times farther downstream
than with the literature's rate, 3.6 mm after the patch, and at 0.8 of the threshold the gel
point is not reached within the 8 mm computed. By section 3 this slower gelation is about what
clinical clotting times suggest.

**In short:** with the model's own (low) thrombin release and the literature's (fast) kinetics,
a started vessel closes if the whole patch is on and the vessel is long enough; with the
release measured in whole blood it closes on the spot at every shear rate up to the threshold;
with tenfold slower gelation a vessel of ordinary length does not close at all. The model cannot say which
of these holds in a tumour vessel. It says what has to be known: how much thrombin an active
TF surface releases, how fast fibrin gels at that level, and how far a vessel runs before it
joins another.

## 6. Pictures

`figures/step4_before.svg`, `step4_closed.svg`, `step4_after.svg`: thrombin, fibrin and gel in
the channel just before the first gel, when the flow has stopped, and twenty seconds later (the
step 2 switch at half the threshold, a vessel that ends 400 um after the patch).
`figures/step4_flow.svg`: the flow against time for three of the runs of section 5.3.
`figures/step4_clot.html`: one page that plays the run back (123 frames), with a play button and a
time slider; open it in a browser. `scripts/clot_try.jl` runs one vessel of your choice (TF
length, shear rate, vessel length after the TF, what is held fixed, and optionally a thrombin
release set by hand) and writes the same kind of page for it, `figures/clot_try.html`. It
prints a caution when it uses the switch above 32 s^-1 (section 5.2).

## 7. Independent checks (15 November)

Four checks were made, two of the draft before the first review and two of this rewritten
version. The checkers' own code and reports are not part of this package; their numbers are
quoted here as they reported them.

**Recomputation with other code (first round).** One checker was given only a written
description of the model with a fixed thrombin release, and no code. It wrote its own solver: a
direct solution of the steady two-dimensional equations (second-order differences, sparse
matrices, Newton iteration for the Michaelis-Menten term) on grids down to 1.25 um by 0.125 um,
cross-checked by a second method that marches along the channel. Its numbers beside this
package's (cells of 5 um by 1 um; from `results/step4_reach.csv`, section 5.1a), for 350 um of
wall releasing 1e-4 nM*m/s in a 20 um channel:

| Quantity | 31.5 s^-1, package | 31.5 s^-1, independent | 50.4 s^-1, package | 50.4 s^-1, independent |
|---|---|---|---|---|
| Thrombin leaving the patch (nM) | 15.93 | 15.92 | 10.11 | 10.11 |
| Gel point at the lower wall (um after the end of the patch) | -72 | -67 | 294 | 301 |
| Gel point at the upper wall | 75 | 80 | 441 | 445 |
| Gel point across the whole vessel | 113 | 117 | 532 | 536 |
| Fibrinogen converted 3000 um downstream (%) | 94.98 | 95.00 | 65.10 | 65.08 |

Thrombin and conversion agree to three or four digits (the checker also compared the largest
thrombin in the first um above the wall: 26.22 against 26.27 nM and 20.46 against 20.51 nM).
The package's column is at the script's shear rates, 31.49 and 50.38 s^-1, which differ from
the checker's 31.5 and 50.4 in the fourth digit; that accounts for a difference in the last
digit of some entries. The independent column is not reproduced by anything in this package.
In the second round a skeptic set to refute this table wrote a third solver, in another
language, and reproduced all twelve independent entries (the lower-wall distance at 50.4 s^-1
to 300.9 against 301 um).
The package's distances are 4 to 7 um shorter: its cells are 5 um long and its first-order
advection smooths a little. The independent solver's own grid study moved its numbers by under
0.2 um. It also pointed out that these distances are where a slowly rising curve crosses a
level, so they are sensitive: a 1% change in the gel point moves them by 2 to 3 um at the lower
shear rate and by 7 to 10 um at the higher. This checks the transport and the fibrin kinetics.
It does not check the gel rule or the flow around the gel, which the tests of section 4 cover,
and it does not check the model against nature.

**Code review (first round).** A second checker read the code and ran test scripts of its own
against it. It reported eleven findings. All have been acted on.

1. **Serious: results with the step 2 switch near its threshold were not converged in the cell
   length.** With cells 5, 2.5 and 1.25 um long, thrombin leaving the patch at 0.8 of the
   threshold was 9.3, 6.1 and 3.3 nM in the reviewer's runs (9.2, 5.9 and 3.2 nM in this
   package's, section 5.2), and the draft's grid check had halved only the cell height. The
   draft reported the 5 um numbers as results. They are withdrawn; section 5 now rests on a
   fixed release and on the switch at half the threshold, which is the same on every grid, and
   section 5.2 shows the grid dependence. The same finding led to corrections in the step 2 and
   step 3 notes and in the abstract (the sentence that thrombin spans the vessel near the
   threshold, and the "already on" curve of Figure 1, were removed).
2. **The draft's summary said a vessel closes only if it runs on as far as the gel point across
   the whole vessel.** What decides it is the gel point at the lower wall: a vessel that ends
   before that point forms no gel, and one that runs on a few tens of um past it closes
   (section 5.3).
3. **Flow through gel in one case.** When the openings of two neighbouring columns did not
   overlap, the flow was not stopped and plasma could pass through gel and the upper wall. Now
   the flow is zero then, each passage between two columns adds its own resistance, and a test
   covers a passage that narrows to one cell and closes.
4. **`fibrin_flux.jl` inactivated thrombin at the plasma rate**, although a solution of purified
   fibrinogen has no antithrombin. The rate is now an argument, zero by default.
5. Smaller points, all fixed: a run stops when the flow does, without waiting for the red-cell
   mark; the record and the pictures start at time zero and do not repeat the last state; with
   a fixed release the start of clotting is judged at the wall itself; the playback page uses
   exactly the colour bands of the still pictures; the outcome column says "closed" only when
   the gel spans the vessel; the header of `src/fibrin.jl` says how gel spreads; a printed
   length in `fibrin_flux.jl` was wrong for some inputs.

**Second code review and claims audit (of this rewritten version).** Two reviewers read the
changed code with different questions and ran their own tests (random gel shapes, thousands of
single steps, 524 whole runs, 34 deliberate errors planted in copies of the solver), and two
auditors traced the claims of these notes, of the corrections in the step 2 and step 3 notes,
of the run instructions and of the abstract to the result files (240 claims in these notes
alone). No error was found in the solver's flow, transport or conservation, and no table value
disagreed with its result file. What they did find, and what was done:

1. **"With five times the thrombin every started vessel closes within 100 um" had been shown
   only for a fixed release over the whole patch.** One reviewer ran the downstream-part case
   and found the vessel open at 0.8 of the threshold and above. A skeptic set to refute that
   then showed that a switch five times as strong does not stay in the downstream-part state:
   it has the whole patch on at every shear rate up to the threshold, on grids down to
   0.3 um. The script now runs that stronger switch, and the what-if rows, itself
   (section 5.5).
2. **The upper estimate stopped at 0.95 of the threshold** and so read 94% where its own
   assumption gives 100%; the lower estimate had no points between 0.5 and 0.65 of the
   threshold and so read 27% where its own assumption gives 33% and 45% at 500 and 1000 um.
   Both cases now have the missing points (section 5.4).
3. **A vessel was said to close if it runs on as far as the gel point at the lower wall.** The
   runs show it needs a few tens of um more; the text and the summary now say so, and
   section 5.4 gives the estimate both ways.
4. **Clinical clotting times were called "several times" longer than the model's gel time;**
   by the notes' own numbers they are 10 to 25 times longer, which makes the slow-gelation
   case the realistic one (sections 3 and 5.5).
5. **"Half the threshold" was used as if it were general.** It is the limit for 350 um of TF;
   the limit is a shear rate (section 5.2).
6. **The solver's steady-state test could never pass once gel was present,** because fibrin
   locked in gel keeps rising; it now looks at the plasma only. A helper function made every
   step three to five times slower than needed without changing any value; fixed. With a fixed
   pressure drop and no gel the flow was unchanged only to rounding; it is now exactly
   unchanged. Twelve tests were added for behaviour the planted errors showed to be unguarded.
7. Smaller points, all fixed: the "fixed flow" contrast holds for a short vessel only (a long
   one closes at fixed flow too); `fibrin_flux.jl` now warns when the gel reaches the end of
   the computed channel and takes that length as an argument; the playback page shows a closed
   passage as closed when it averages columns; `clot_try.jl` no longer prints its caution at
   31.5 s^-1; several loose phrases in these notes ("about 200 times", "never reached", "about
   a second", the pressure drop) were replaced by the numbers.

What none of the checks covers: whether the model is right about blood. That needs the
experiment of section 9.

## 8. Limitations

1. **No platelets.** In flowing blood platelets stick to a TF-bearing or damaged wall and build
   most of the clot; fibrin holds it together. This model has fibrin only. Platelets would close
   a vessel that this model leaves open, and they also raise thrombin production.
2. **No red cells.** They fill 40% of blood, change the flow in a 20 um vessel and push
   platelets to the wall.
3. **The thrombin release is not pinned down** (section 3). It sets every distance in section 5.
4. **The gel point is a threshold with no polymerisation time, and the model gels about ten
   times faster than clinical clotting times suggest** (section 3). With gelation ten times
   slower the closing of section 5.3 does not happen in a vessel of ordinary length. The flow
   experiment of section 9 points the same way: set against it, the model gels too easily.
5. **The step 2 switch is not resolved close to its threshold** (section 5.2). Above about
   30 s^-1 the model's own answer is known only as a bracket, and everything here is for one
   TF length, 350 um.
6. **The patch keeps releasing thrombin under the gel.** In blood the clotting factors must
   reach the TF through the gel, which limits it (Leiderman and Fogelson studied this; from
   memory, not read).
7. **The gel is assumed to stick to the wall and to hold.** The pressure drop over these
   vessels is small (2 to 12 Pa for a plane channel and a plasma viscosity of 1.2 mPa*s, from
   the shear rates and lengths of section 5.3), but a gel that has only just passed its gel
   point has almost no stiffness, so the first thin plug could be pushed along or torn. Nothing
   here deforms, tears or carries gel away. This is an untested assumption, and it matters most
   for short vessels.
8. **One straight vessel that does not branch.** A real vessel joins others after a short
   distance; there the stream is diluted. Where the model says "no gel in a short vessel", the
   plasma leaving it still carries thrombin and fibrin into the next vessel, which this model
   does not follow. The clot may form downstream, in a vessel that exposes no TF itself.
9. **A fixed pressure drop** is an idealisation of a network, and a plane channel stands in for
   a round vessel.
10. **Walls away from the patch are inert.** No thrombomodulin (step 3 notes, section 5.7).
11. **Lubrication flow.** At a sharp step in the gel the true flow is not a local parabola.
12. **Grade B sources.** The one comparison with an experiment (section 9, 29 December 2026)
    did not agree.

## 9. An experiment that can test the fibrin part

Neeves, Illing and Diamond (Biophys J 2010;98:1344; open access, PMC2849060) let thrombin
through a membrane into flowing fibrinogen at a controlled release of 1e-13 to 1e-11
nmol/um^2/s and wall shear rates of 10 to 100 s^-1, and recorded at 12 conditions whether a thin
film, a mat of fibres or a three-dimensional gel formed; two numbers (a Peclet and a Damkohler
number) sort the outcomes. A conference abstract of the same work gives: only thin films for
Da < 10, mats or gels for 10 < Da < 100 depending on Pe, gels for Da > 900 and Pe < 100. That is
this model's fibrin part with the thrombin release set by hand, so it tests the kinetics and
the gel rule with nothing fitted, and it does not involve the switch or its grid problem. It
would also show whether the model gels too easily (section 3).

`scripts/fibrin_flux.jl` runs exactly that: channel height, length of the releasing stretch,
shear rate, release, fibrinogen concentration, run time, the rate at which thrombin is
inactivated in the solution (zero by default: purified fibrinogen has no antithrombin), and how
much channel is computed after the stretch (the script says when the gel reaches the end of it,
because the outcome then depends on that length). **What has not been read**, and is needed
before the comparison means anything: the channel's height and length, the length of the
membrane stretch, the fibrinogen concentration, whether the solution contained anything that
inactivates thrombin, how long each run lasted, the outcome at each of the 12 conditions, and
how they define Da and Pe. Read them in the paper, run the 12 conditions, and compare "gel
thicker than a few um" with their "three-dimensional gel".

**29 December 2026.** The paper has been read. Its channel, its solution, its conditions and
the outcome at each of the 12 are in `refs/fibrin_experiment_prediction.md`, with the rule by
which the model will be read and the marks that count as agreement, written before any run.
`scripts/fibrin_experiment.jl` runs the 12 conditions. The lowest release of the experiment,
1e-13 nmol/um^2/s, is J_amp, the release most of section 5 uses.

**The result, 29 December 2026** (`refs/fibrin_experiment_results.md`; the rule was pushed
before the run, and this is the first run). By that rule the fibrin part does not agree with
the experiment on where a three-dimensional gel forms. It has a thick gel or a blocked channel
at all 4 conditions where the experiment had a gel, and also at 5 of the 8 where the experiment
had a film or a mat; every miss is of the kind "gels too easily". At the release this step
uses it gels too easily at one of four shear rates (10 s^-1), and at ten times that release at
three of four. It is also too fast: at 25 s^-1 and the highest release its channel is blocked
after 3.9 s, where the experiment took 2 to 3 minutes. Two things hold: which channels are
blocked at the highest release (4 of 4), and the trend with thrombin and with flow (17 of 17
neighbouring pairs). So the closures of section 5 rest on a gel rule that this experiment does
not support. Read after the fact, and not as a test, the misses fit fibrin that forms about ten
times more slowly, which is the "slower gelation" case of section 5.5; with it a vessel of
ordinary length does not close. That reading has its own section in the results note, with its
limits.

**The slower case, 30 December 2026** (`refs/fibrin_slower_results.md`; what was known of the
run was pushed before it, in `refs/fibrin_slower_prediction.md`). The twelve conditions were run
once more with thrombin making fibrin ten times more slowly, the case of section 5.5. This is a
calibration and not a test: the factor was set against this experiment only after the first run
pointed to it, and eleven of the twelve readings were known before the run. The report came out
as written beforehand, line for line. With the slower rate the model has a thick gel or a
blocked channel at 4 of the 4 conditions where the experiment had a gel, and no gel at 7 of the
8 where it had a film or a mat. It is still wrong about time and about blocking: at 25 s^-1 and
the highest release it is blocked after 21.3 s where the experiment took 2 to 3 minutes, at
50 s^-1 its channel stays open where the experiment's was blocked, and at 100 s^-1 it has a gel
8 um thick where the experiment had a mat. One of the eleven is close to the line: at 25 s^-1
and the middle release the fibrin at the wall is 4.3% short of a gel where the computed channel
ends, and still rising. The run also showed, in the experiment's channel, that a tenth of the
rate is a tenth of the release, figure for figure. So of the cases section 5.5 lays out, the
slower one is the one this experiment goes with, and in it fibrin alone does not close a vessel
of ordinary length at this step's thrombin release. The first result stands beside this one
every time it is shown.

## 10. What may and may not be said

May be said: a first fibrin model has been added between the start of clotting and a blocked
vessel, with kinetics from the literature and nothing fitted; in it, in plasma, with 350 um of
exposed TF in a 20 um vessel (threshold 63 s^-1), a vessel whose TF patch is on along its whole
length closes within a minute at fixed pressure if it runs on somewhat farther than the point
where the gel point is reached at the lower wall (that point is on the patch at half the threshold
shear rate, 294 um after the patch at 0.8 of it and 584 um at 0.95; at 0.8 a vessel ending
300 um after the patch stayed open and one ending 350 um after it closed), and forms no gel if it
ends before that point; that at half the threshold, about 30 s^-1, the model's own switch has
the whole patch on and closes the vessel; that between there and the threshold the model's
answer is not settled, because the switch is not resolved there, and that other TF lengths
were not computed on fine grids; that the outcome depends on the thrombin release, on how fast
fibrin gels and on the length of the vessel, none of which the model pins down: with five times
the release a vessel that ends 100 um after the TF closes at every shear rate up to the
threshold, and with gelation ten times slower, which clinical clotting times suggest, a vessel
of ordinary length does not close; that there are no platelets; and, from 29 December 2026,
that the fibrin part was set against a published flow experiment by a rule fixed beforehand and
gels too easily there, so that every closure named above rests on a gel rule that experiment
does not support (section 9); and, from 30 December 2026, that with fibrin forming ten times
more slowly its gel and no gel are that experiment's at 11 of the 12 conditions, said as a
calibration and with the first result beside it, and that in that case fibrin alone does not
close a vessel of ordinary length at this step's thrombin release (section 9). Anything shown
from this step must say so.

Do not say: that the model shows tumour vessels are blocked; that "clotted vessels close in
6 to 18 s" without the conditions; that a given share of started vessels closes (only the
bracket of section 5.4 may be given, as a bracket, with its conditions and with the result of
section 9); any number of the draft before the first review that used the switch at 0.8 or
0.95 of the threshold (gel point 385 and 1997 um; 48 to 94%); that the fibrin model agrees
with an experiment, or has been validated (set against one, it gels too easily, and the
slower case that fits it is a calibration: section 9); that fibrin forms ten times more slowly
than the literature's rate (one factor was run, and a tenth of the thrombin would give the
same table); that the experiment shows tumour vessels stay open (it has no platelets and no
plasma); that the distances are measurements; that platelets would not change the answer (they
would, towards more blockage).

## 11. Where the project stands on the way from tissue factor to a tumour

| Link in the chain | State | Where |
|---|---|---|
| Clotting chemistry (34 species) | built, verified against the published model | step 1 |
| Clotting starts on a TF patch under flow (the rule) | built, one parameter fitted to one flow experiment; the threshold holds on finer grids to a few percent | step 2 |
| The clot blocks the vessel | first model (this step): fibrin gel in plasma. Whether a started vessel closes depends on the thrombin release, on how fast fibrin gels and on the vessel's length; set against one flow experiment on 29 December 2026, where it gels too easily; with fibrin forming ten times more slowly, a calibration, it fits that experiment at 11 of 12 conditions, and then fibrin alone does not close a vessel of ordinary length at this step's thrombin release (section 9); no platelets | step 4 |
| Oxygen falls in the tissue | built, verified against Krogh's cylinder | step 3 |
| Low oxygen kills cells (necrosis) | assumed: a threshold, no cells, no time | not started |
| Tumour cells that grow, die and move | not started | - |
| Hypoxia raises tissue factor (closes the loop) | not started | - |
| A real vessel network with flow that redistributes | not started | - |

Towards necrosis: three of five links are computed (chemistry, onset, oxygen), one has a first
model (blockage) and one is assumed (cell death). Towards a tumour: nothing is built yet. The
next steps, in order: a second-order advection scheme, so that the switch can be used close to
its threshold; test the fibrin part against the membrane experiment (section 9; done on 29
December 2026, and it does not agree; the slower gelation of section 5.5 was set against the
same experiment on 30 December, as a calibration: `refs/fibrin_slower_results.md`); platelets,
or a published thrombus model in their place; cells with oxygen-dependent death and growth, which
turns "below 0.7 mmHg" into necrosis over time; hypoxia raising TF, which closes the loop;
then a vessel network.

## 12. Reproduce

    julia --project=. test\runtests.jl               (302 tests, about 4 minutes)
    julia --project=. scripts\step4.jl               (about 5 to 15 minutes; 18 checks; five pictures)
    julia --project=. scripts\grid_check.jl          (about 45 to 90 minutes; what depends on the grid)
    julia --project=. scripts\clot_try.jl 350 30 300   (one vessel of your choice and its playback page)
    julia --project=. scripts\fibrin_flux.jl 100 250 10 1e-12     (the membrane experiment; a few minutes)
    julia --project=. -t 4 scripts\fibrin_experiment.jl          (its twelve conditions; about 45 minutes on four cores)
    julia --project=. -t 4 scripts\fibrin_experiment.jl slower=10   (the same with the slower gelation of 5.5; 10 to 15 minutes)
    start figures\step4_clot.html                    (plays the run back in the browser)
