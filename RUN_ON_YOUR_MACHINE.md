# HemoOS: how to run it on your machine

Target folder: `D:\Projects\Simulators\HemoOS`
Shell: Windows PowerShell. Everything below is typed at a `PS ...>` prompt unless the
step says "in the Julia REPL", which means the `julia>` prompt.

**No packages to install.** HemoOS uses one standard library module, LinearAlgebra. Nothing
is downloaded from the package registry.

Approved dependency set for this project: **LinearAlgebra, Statistics, Random** (standard
library, built in). Statistics and Random go into Project.toml the first time a module uses
them. Nothing else is used anywhere: number formatting and the test harness are written
against Base rather than pulling in Printf and Test.

Where things stand:

- **Research step 1** (the clotting core): done and verified. All 43 rate-constant entries
  match BioModels BIOMD0000000335 (43 reactions using 42 distinct constants; k25 serves two
  reactions).
- **Research step 2** (a tissue-factor patch under flow): built, one parameter fitted,
  reviewed, re-validated. Read `refs\step2_notes.md` before writing anything about it.
- **Research step 3** (oxygen in tissue, and a first chain from tissue factor to necrosis):
  built and checked against Krogh's cylinder, not yet independently reviewed. Read
  `refs\step3_notes.md` before writing anything about it.
- **The rule applied to an array of vessels** (15 November): part of research step 3,
  `scripts\rule_in_array.jl`, notes section 5.5. It had an independent check the same day, and
  the script was changed where the check asked for it (notes, end of section 5.5).
- **How far thrombin reaches across the vessel once clotting has started** (15 November):
  `scripts\lumen_reach.jl`, notes section 5.7. Corrected the same day: its results above about
  30 s^-1 depend on the grid (see "What depends on the grid" below).
- **Research step 4, first version** (15 November): from the start of clotting to a fibrin gel
  that closes the vessel. `scripts\step4.jl`, `refs\step4_notes.md`. Plasma only, no platelets;
  nothing fitted; not yet compared with an experiment. It had an independent recomputation, two
  code reviews and an audit of its notes; the first review changed what it may claim. Read the
  notes before using a number.
- **Research step 5, first version** (15 November): cells on the oxygen map. They switch to a
  low-oxygen state, use less oxygen in it, move, and die when they stay without oxygen (a
  published cell model; nothing fitted; not compared with an experiment). `scripts\step5.jl`,
  `scripts\cells_in_array.jl`, `refs\step5_notes.md`. Its answer is a range, not a number: how
  much of the tissue that step 3 labels "necrotic" dies depends on how much and how fast cells
  short of oxygen cut their oxygen use. It had an independent recomputation, a code review and an audit of its notes the same day; the review changed one number and several definitions (notes, section 7). Read the notes before using a number.
- **Research step 6, first version** (16 November): low oxygen raises tissue factor, which
  closes the loop from clot to low oxygen and back. `scripts\step6.jl`, `refs\step6_notes.md`.
  How strongly low oxygen raises tissue factor, and how far around a vessel the tissue that
  matters lies, are not known; every result is a scan over both. With the cells of step 5 in
  the loop, the answer depends on whether tissue factor follows the oxygen of the moment or the
  low-oxygen state of the cells. Not compared with an experiment. An independent review found two wrong numbers, several statements that went too far and one comparison that depended on the grid; they are corrected, and the results that changed in the process have not been reviewed again. Read the notes before using a
  number.
- **Research step 7, first version** (16 November): a network of vessels in which the blood
  finds other ways when a vessel clots. `scripts\step7.jl`, `refs\step7_notes.md`. In a
  honeycomb network with a fixed pressure difference across it, many more vessels are lost
  than are below the threshold of step 2 at first, because a clot takes flow from the vessels
  on the ways that ran through it. The network, the spread of the vessel widths and what
  drives the flow are choices, so the results are scans. Not compared with an experiment. An independent reviewer's own program gave the clot table back exactly (864 rows); what it found in the notes is corrected, and the part redone afterwards has not been reviewed again. Read the notes
  before using a number.
- **APS 2027** (29-30 November): the January rule taken to the scale of a tumour block. The clot
  cascade of step 7 in networks of two and three dimensions with 600 draws and confidence
  intervals, up to a million segments; two fast rules for the tissue that then has no oxygen,
  tested against the detailed oxygen model; the oxygen physics against tumour histology.
  `scripts\aps_*.jl`, `refs\aps_notes.md`. The networks are idealised lattices and nothing was
  compared with an experiment on glioblastoma. It had three code reviews, four independent
  recomputations (the last of the detailed oxygen model on 512 network cases), audits of the
  abstract and the notes, checks against the APS rules and three scoring reviewers; what they found
  is corrected and every script was run again (notes, section 8). Read the notes before using a
  number. Added on 2 December, after the design: part E, the oxygen carried by the blood, with the
  networks' perfusion (about a tenth of glioma's) and how far the answers move with it; part F, the
  fast rules with the networks lying flat in a 3-D slab (notes, 6.6-6.7; part E had its own reviews, section 8).
- **Correction of 15 November: what depends on the grid.** The threshold at which clotting
  starts holds on finer grids (it falls by about 2% when the cells are halved, and is
  settling). Two things do not: up to what shear rate a
  patch that is already on stays on (the hysteresis of step 2), and how much of a started patch
  is on above about 30 s^-1. `scripts\grid_check.jl` shows both. The section "What depends on
  the grid" below says what this changes in the earlier steps.

---

## Updating a folder you already have

Use this when a new zip arrives. It replaces the code and notes and keeps anything that is
only on your machine, such as `refs\BIOMD0000000335_url.xml` and your own `results\` and
`figures\`. Put the name of the zip you just downloaded in the first line (the update with the
APS 2027 work is `HemoOS_APS2027.zip`; it contains everything that `HemoOS_step7.zip` did).

```powershell
$zip = "$env:USERPROFILE\Downloads\HemoOS_APS2027.zip"
cd D:\Projects\Simulators
Expand-Archive -Path $zip -DestinationPath .\HemoOS_update -Force
Copy-Item -Path .\HemoOS_update\HemoOS.jl\* -Destination .\HemoOS -Recurse -Force
Remove-Item -Recurse -Force .\HemoOS_update
cd .\HemoOS
(Get-ChildItem src).Count; (Get-ChildItem scripts).Count
```

The last line should print 25 and then 36 (files in `src` and in `scripts`). If it prints
smaller numbers, the wrong zip was unpacked: check the name in the first line. On the laptop the
folder is `D:\Projects\HemoOS`: use `cd D:\Projects` in the second line and the rest is the
same.

Then run the tests (setup Step 4 below) and the newest research step (further down). The zip also
brings a folder `expected\` with the output of the new scripts as they ran where they were
written, for comparing with yours.

---

## Setting up from scratch

Only needed on a new machine.

### Setup step 1. Put the files in place

Unzip the zip you were sent and move the contents of its `HemoOS.jl` folder into
`D:\Projects\Simulators\HemoOS`, so that the folder looks like this:

```
D:\Projects\Simulators\HemoOS\
    Project.toml
    RUN_ON_YOUR_MACHINE.md
    src\        HemoOS.jl  fmt.jl  network.jl  radau.jl  hockin_mann.jl  sbml.jl
                transport.jl  surface.jl  reduced.jl  svg.jl  oxygen.jl  svgfield.jl
                fibrin.jl  clotview.jl  cells.jl  cellview.jl  loop.jl  vesselnet.jl
    test\       runtests.jl  fixtures\ (two .xml files)
    scripts\    step1.jl  check_sbml.jl  step2.jl  calibrate_step2.jl  validate_step2.jl
                compare_dissolved_switch.jl  strip_vs_disc.jl  abstract_figure.jl
                verify_components.jl  step3.jl  necrosis_chain.jl  rule_in_array.jl  rule_in_layout.jl
                array_figure.jl  cross_check.jl  lumen_reach.jl  time_rule.jl  poster_figures.jl
                step4.jl  grid_check.jl  fibrin_flux.jl  fibrin_experiment.jl  clot_try.jl
                step5.jl  cells_in_array.jl  cells_try.jl  step6.jl  loop_try.jl
                step7.jl  network_try.jl
    refs\       step2_notes.md  step2_review.md  step2_targets.md  novelty_report.md
                step3_notes.md  step4_notes.md  step5_notes.md  step6_notes.md
                step7_notes.md
    expected\   (the output of the newer scripts where they were written, for comparison)
    results\    figures\        (empty; the scripts fill them)
```

### Setup step 2. Check Julia

```powershell
julia --version
```

Anything 1.10 or newer is fine. To update: `juliaup update` (at the `PS` prompt, not inside
Julia).

### Setup step 3. Set up the project

```powershell
cd D:\Projects\Simulators\HemoOS
julia --project=. -e "using Pkg; Pkg.resolve(); Pkg.status()"
```

Expected: a short list showing `HemoOS v0.1.0` and LinearAlgebra. No downloads. If it asks to
install a package, say no and tell me.

### Setup step 4. Run the test suite (724 tests, about 5 minutes)

```powershell
julia --project=. test\runtests.jl
```

Expected last lines:

```
passed: 724   failed: 0   total: 724
all tests passed
```

It exits with status 1 if anything fails. It checks the number formatting, the stiff solver
(exact solution, order 5, Robertson benchmark), the analytic Jacobian, mass conservation in
the clotting network, the SBML reader (including a planted wrong constant), the transport
solver (exact solutions and an exact mass budget), the step 2 models (the Shen checks,
the jump, the hysteresis, the n = 1 control, and the dissolved-switch comparison), the oxygen
solver of step 3 (Krogh's cylinder, a one-dimensional solver, a published calculation,
conservation), the chain from a clot decision to an oxygen map, the fibrin gel model of
step 4 (flow around the gel, exact budgets, the gel rule, agreement with the step 2 solver),
and the cell model of step 5 (the oxygen field against step 3, Krogh's formula with a dead
shell, conservation, exact curves for death and growth, the speed of an invading front, and the
published line between two vessels), the loop of step 6 (the rule as a table, the tissue a
vessel sees, a case in which the next clots can be worked out by hand, and the loop with cells),
the network of step 7 (the flow against cases solved by hand, the honeycomb, clots under a
fixed pressure and a fixed flow, the oxygen next to a vessel that lies in the slice), and the APS
pieces (the statistics against hand values, the lattices in three dimensions, the conjugate-gradient
flow against the direct solver, the distance transform against brute force, the fast rules'
calibration, the three-dimensional oxygen grid against the two-dimensional one, blood-borne
oxygen), and the first FEDSM pieces (Bessel functions and Womersley's impedance against reference
values and 256-bit sums, a separate radial finite-difference solution converging to it at second
order, zero frequency against the steady solvers, a viscosity per segment, a tube, the same tube in
seven pieces and a bifurcation against exact input impedances, and the power balance of a network).

**Paste the whole output back if anything fails.**

### Setup step 5. Run the clotting core

```powershell
julia --project=. scripts\step1.jl
```

Prints a table and writes `results\step1_summary.txt`, CSVs, and two SVG figures in
`figures\`. Open the SVGs in a browser.

### Setup step 6. Verify the rate constants against BioModels

Already done on your machine: 43 of 43 entries agree. To repeat it on a new machine,
download the SBML file **`BIOMD0000000335_url.xml`** from
<https://www.ebi.ac.uk/biomodels/BIOMD0000000335> (under **Files**), save it in `refs\`, and
run:

```powershell
julia --project=. scripts\check_sbml.jl refs\BIOMD0000000335_url.xml
```

Expected: `agree (within 1%): 43 of 43` and `RESULT: the table matches the published model.`

---

## The regression suite: one command instead of every `Compare-Object`

Added December 2026 (stage 0). Every `Compare-Object` step further down is now done for you.
The suite knows which saved output belongs to which script, which files that script needs, and
which numbers in an output are run times that differ on every machine and must be left out of
the comparison.

Run these four, in this order, the first time:

```
PS D:\Projects\Simulators\HemoOS> julia --project=. test\runtests.jl
```

About three minutes. 1,289 checks: 724 unit tests and 565 of the suite itself. Three of them
recompute a published result from scratch rather than reading it from a file -- the fifteen
Step 2 thresholds, the smallest network of the APS scale table, and the accuracy the pulsatile
solver was verified to. The last line reads `passed: ... failed: ... total: ...`.

```
PS ...> julia --project=. test\regress.jl published
```

Seconds. Takes all 355 numbers of the three submissions' records and of `docs\verification.md`,
finds each one in the file its row names, and compares it at the digits published. It should say
`355 of 355 stand`, then the breakdown of what holds each number.

```
PS ...> julia --project=. test\regress.jl run quick --jobs 4
```

About fifteen minutes of computation. `--jobs 4` runs four entries at once -- set it to your core
count. Each entry runs in a folder of its own under `results\regress\NAME\`, holding a copy of
its script and only the files its row says it needs, so nothing left in `results\` by an earlier
run can change an answer or hide a change. When it finishes it prints one line per entry.

```
PS ...> julia --project=. test\regress.jl status
```

Seconds. Says where every entry stands without running anything.

### What the first run on a new machine should say

`runtests.jl` reports **one** failure today, and it is expected: "every row has its saved copy".
The pinned tier was still being filled in when the work was paused, so some rows have no saved
copy yet. Anything else that fails is news -- most of those numbers have only ever been checked on
one four-core Linux machine. The exception is the vessel arrays of step 3: from 26 to 28 December
2026 sixteen of their eighteen runs were made on a Windows machine with a newer Julia (1.13.5 against
1.10.4) -- all but the 16-draw runs with the default oxygen values at 180 and 220 um -- and the
three of those sixteen that had a saved copy came out the same to the character. Steps 4, 5 and 6
were run there too by 29 December 2026, and what each printed is the same as its saved copy.

`published` reads files only, so it should say `355 of 355 stand` anywhere.

### What the words in the right-hand column mean

| | |
| --- | --- |
| `same` | every line identical, after the run times are left out |
| `MOVED` | the same lines, but a number changed -- it prints which, and by how much |
| `BROKEN` | lines appeared or disappeared, or the shape of the output changed |
| `FAILED` | the script stopped; `stderr.txt` in its folder says why |
| `STALE` | it ran, but the code or its row has changed since |
| `not run` | no run of this code to compare |
| `no copy` | it ran, but nothing is saved to compare it with yet |

A `MOVED` line gives the size of the move as a percentage. A change in the last digit is what a
different machine's arithmetic does and is expected; a move of a per cent is not.

### Other commands

Type these one at a time. Nothing after the command is part of it -- what each one does is in
the right-hand column, not on the line you type.

| Command (all after `julia --project=.`) | What it does |
| --- | --- |
| `test\regress.jl check` | compares what a script you ran by hand left in `results\` |
| `test\regress.jl list` | every row of the table and what it needs |
| `test\regress.jl hidden NAME` | which numbers are left out of that comparison, and why |
| `test\regress.jl compare NEW OLD` | two files by hand, with the same numbers left out |
| `test\regress.jl run NAME1 NAME2` | named entries, and whatever they need, in order |
| `test\regress.jl run pin --jobs 4` | the slow tier: hours. Before a merge, not every day |

`check` is the bridge to the old way of working: run a script by hand as the sections below
describe, then `check` compares whatever it wrote into `results\` with the saved copy, with the
same run times left out. It replaces the `Compare-Object` line in every section.

`pin` saves a new reference for an entry, and refuses to touch `expected\*.txt`: those are the record
of what was submitted and of later runs that correct or add to it, and are only ever changed by hand.

### Windows

Nothing special to do about line endings -- the comparer normalises them before comparing, so a
clone that checked out CRLF still compares equal. `.gitattributes` also tells git to leave
`expected\**` alone on future clones.

### What to paste back

Only the last lines: the `passed:/failed:` line of `runtests.jl`, the counts line of `published`,
and the one-line-per-entry block at the end of a `run`. If something says `MOVED` or `BROKEN`,
paste its indented lines too -- they name the numbers.

## Research step 2: a tissue-factor patch under flow

Research step 2 (the flow step of the HemoOS plan, not setup step 2) puts a clotting switch
on a tissue-factor patch on the wall of a flowing vessel and checks it against Shen et al.
(2008): coagulation starts only below a critical wall shear rate. Same folder, no new
packages.

### Quick check (about 1-2 minutes)

```powershell
cd D:\Projects\Simulators\HemoOS
julia --project=. scripts\step2.jl quick
```

Expected: six PASS lines, then `6 of 6 checks passed` (also saved to
`results\step2_checks_quick.txt`):

```
PASS  on at 5 s^-1           (wall thrombin 30.82 nM)
PASS  off at 40 s^-1         (wall thrombin 0.145 nM)
PASS  400 um patch on at 40 s^-1 (wall thrombin 19.92 nM)
PASS  on at 25 s^-1, off at 32 s^-1, wall thrombin drops x92
PASS  hysteresis: a patch already on stays on at 40 s^-1 (15.67 nM)
PASS  same flow rate, two vessels: 200 um tall at 10 s^-1 on, 100 um tall at 40 s^-1 off
```

The first three are built into the calibration (the one fitted parameter was chosen inside
the bracket they define), so they check the calibration, not the model. The jump and the
hysteresis come from the assumed cooperativity (n = 2) together with the chosen amplification
strength. The last check is only partly independent of the fit: "on" for the 200 um tall
vessel at 10 s^-1 is built in, but "off" for the 100 um tall vessel at 40 s^-1, at the same
flow rate, follows from control by shear rate, which was not fitted.

**Paste the whole output back.**

### Full run with figures (about 15-20 minutes)

```powershell
julia --project=. scripts\step2.jl
```

It prints progress as it goes, adds three more checks (9 in all), and writes:

- `figures\step2_switch_curve.svg`: thrombin at the wall against shear rate, from clean plasma
  and from a patch that is already on. The jump and the gap between the two curves are the
  switch and its hysteresis. (Correction of 15 November: how far the "already on" curve stays
  on depends on the grid, 61 s^-1 here and 40 to 45 s^-1 with cells half as long. Do not quote
  it. The curve from clean plasma and the threshold hold.)
- `figures\step2_switch_shear.svg`: the critical shear rate against patch length, with Shen's
  two observations marked.
- `results\step2_switch_curve.csv`, `results\step2_switch_shear.csv`, `results\step2_checks.txt`.

Open the SVGs in Chrome or Edge. **Paste the summary back.**

### Validation battery (optional, long)

Most model numbers in `refs\step2_notes.md` come from these parts; the others come from
`scripts\step2.jl`, `scripts\calibrate_step2.jl`, `test\runtests.jl` and the two scripts below
(literature values are cited, and numbers marked "(review)" come from the review's own runs).
Section 13 of the notes lists every command. Run one part at a time; part c takes about
20-25 minutes, g 10-20 minutes, h 10-15 minutes, a and b 5-10 minutes, d 5-12 minutes, e about
5 minutes, and f, i and j 1-2 minutes (rough guides from a 4-core server).

```powershell
julia --project=. scripts\validate_step2.jl a
```

| Part | What it checks |
|---|---|
| a | switch shear against patch length; threshold patch at 40 s^-1; the jump at the switch itself |
| b | shear rate, not flow rate, sets the switch (vessels 100 and 400 um tall; 200 um is part a), and the same-flow-rate pair |
| c | the spot checks over the full 800 s window and time to K; hysteresis; the no-flow threshold and its time to K |
| d | grid convergence |
| e | J_tf tuned to Kastrup's no-flow threshold, the flow switch that then follows, and its time to K without flow |
| f | a still start, a ramp of the shear, and a uniform push, at 40 s^-1 |
| g | scaling of the switch shear with J_tf, J_amp and K |
| h | four times the amplification on a finer grid |
| i | washout: the shear at which a patch that is already on shuts off |
| j | control with no cooperativity (n = 1) |

Also: `scripts\compare_dissolved_switch.jl` (the comparison model with the switch dissolved in
the plasma; no arguments runs the J = 2e-4 scans, and the other runs need the arguments listed
in section 13 of the notes) and `scripts\strip_vs_disc.jl` (strip versus disc patch without
flow).

### What research step 2 does and does not claim

Read `refs\step2_notes.md` before writing anything about it. In short:

- One parameter (the basal tissue-factor production) is fitted, so that a 200 um patch switches
  at 28 s^-1, between Shen's 5 s^-1 (on) and 40 s^-1 (off). Shen's text gives the threshold as
  about 25 s^-1 (so far seen only in search-engine snippets of the paper; check it in the paper
  before quoting it), so the fit is 12% above it. Refitting to 25 takes one command plus edits:
  the script only prints a new J_tf, which you copy into `src\surface.jl`, and the 25/32 s^-1
  checks must then be moved (notes, section 4). The amplification strength, its midpoint and
  its cooperativity (n = 2) are chosen. The threshold being a fold with hysteresis comes from
  the assumed n = 2 together with the chosen amplification strength. How far the hysteresis
  extends also depends on the grid, so no value should be quoted for it (notes, the correction
  at the top).
- Not fitted: control by wall shear rate rather than flow rate, and a switch shear that rises
  nearly in proportion to patch length (which Leveque mass transfer gives for any threshold of
  this kind).
- With the same parameters the model does **not** reproduce Kastrup's no-flow threshold (it is
  about 17 times too small, or about 6.5 times after a strip-to-disc geometry estimate), and it
  has no biochemical lag phase: under flow, away from the switch, it initiates within seconds.
- The full Hockin-Mann network (34 species, 42 rate constants) is **not** run under flow; step 1
  enters step 2 through the antithrombin clearance rate k41 x [ATIII].
- The comparison model with the switch dissolved in the plasma does **not** show that surface
  anchoring is required for a threshold. With fast kinetics (krate 15 s^-1) and a patch source
  J = 2e-4 it is bistable at 0.5-4 s^-1, and at 1 and 5 s^-1 clean plasma ignites all or nothing
  once J passes about 2.1e-4. For a 200 um patch at 10-40 s^-1 no hysteresis was found (with
  J = 2.25e-4 the peak falls steeply but continuously near 12 s^-1); a 400 um patch at 20 s^-1
  ignites steeply and was not checked for hysteresis.

---

## Component checks (one script, about 2 minutes)

```powershell
julia --project=. scripts\verify_components.jl
```

Each piece is tested on its own before the pieces are combined. Part 1 compares the rate table
with the BioModels file and prints the largest difference (it needs
`refs\BIOMD0000000335_url.xml`, so run it on the machine that has that file; elsewhere it prints
SKIPPED). Part 2 compares the thrombin curves with an independent implementation: expect a
largest relative difference in peak thrombin near `8.3e-10`. Part 3: conservation drift near
`3.8e-15`. Part 4 compares the flow solver with Leveque's analytical solution: expect a largest
difference on the default grid of `2.2%`. It writes `results\verify_components.txt`.

---

## Research step 3: oxygen in tissue, and a first chain to necrosis

Read `refs\step3_notes.md` first: it says what is assumed.

### The oxygen step (about 1 minute)

```powershell
julia --project=. scripts\step3.jl
```

Part 1 checks the oxygen solver against Krogh's cylinder. Expect these lines:

```
    grid 2.0 um: largest difference 0.81% of the vessel pressure (1934 sweeps)
PASS  supply radius on the grid 122.1 um, from the formula 122.4 um
```

(The sweep count may differ by a few on another machine; the percentage should not.)

Part 2 is a regular array of 19 vessels with the central one closed by hand. Expect the row

```
  240      |           0.0      0.0       7.3       |                9.0      1.78       16768 (146.1)
```

and at the end `10 of 10 checks passed`. It writes `results\step3_checks.txt`,
`results\step3_spacing.csv` and four figures; open the two maps with
`start figures\step3_map_open.svg` and `start figures\step3_map_closed.svg`.

### The chain (about 3 to 5 minutes)

```powershell
julia --project=. scripts\necrosis_chain.jl
```

One vessel of the array exposes tissue factor. Research step 2 decides whether coagulation
starts there, from the exposed length and the wall shear rate; if it starts, the vessel is
treated as blocked (an assumption), and step 3 computes the oxygen that is left. Expect

```
  400          | starts          | starts          | no              | no              
  TF length 400  um: 71.9 1/s  (0.18 1/s per um)
PASS  the table agrees with the thresholds
```

and a line saying that at 77 1/s coagulation starts once about 430 um of wall expose TF.

The last part repeats the rule with the source strength tuned to the experiments without flow
instead of the one with flow, once for the lower end of what was measured there and once for
the upper end. Expect

```
  so these tunings would need 10.5 to 16.8 times more exposed TF at tumor shear rates
  but with the first tuning a 200 um patch in the 200 um channel starts coagulation only below 0.72 1/s,
```

So tuned to the no-flow experiments the model would need 10 to 17 times more exposed TF, but it
would then contradict the flow experiment, in which that patch started clotting at 5 1/s. The
two tunings are not rival estimates for flowing plasma: the mismatch shows that the model is
not valid without flow (notes, sections 5.3 and 5.6). It writes `results\step3_chain.txt`,
`figures\step3_chain_rule.svg` and `figures\step3_chain_map.svg`. To compare with the zip's copy
(nothing printed means identical):

```powershell
Compare-Object (Get-Content results\step3_chain.txt) (Get-Content expected\step3_chain.txt)
```

### The rule applied to an array of vessels (about 10 to 25 minutes)

```powershell
julia --project=. scripts\rule_in_array.jl
```

Thirty-seven vessels 180 um apart, each with its own wall shear rate (scattered around the
77 1/s measured in human melanoma vessels), all exposing the same length of tissue factor. The
rule decides vessel by vessel whether coagulation starts; where it starts the vessel is treated
as blocked (an assumption), and step 3 computes the oxygen that is left. The TF length runs
from 100 to 600 um, with 16 draws of the shear rates. Expect

```
half of such a population is below 63.1 1/s, the threshold for a TF length of 350 um
  350        63.0       49.9             50.7 (26.3-84.2)       15.1 (0.2-48.2)        29.4            16 of 16
with 9 or 10 of the 19 scored vessels blocked (16 sets): tissue necrotic 10.8% (0.3-25.5)
  3                    205     13.8 (0.0-28.8)                          183
```

The row reads: TF length, threshold shear rate, the share of vessels expected below it, the
share clotted among the 19 scored vessels, the tissue necrotic, the tissue hypoxic, and how
many of the 16 draws had any necrosis. The last line says how much of its own tissue a clotted
vessel with three clotted neighbours loses. At the end expect `7 of 7 checks passed`. To compare the
whole output with the one in the zip:

```powershell
Compare-Object (Get-Content results\step3_array.txt) (Get-Content expected\step3_array.txt)
```

Nothing printed means the two are identical. If lines are printed, paste them.

It writes `results\step3_array.txt`, two CSV files and four figures. Look at
`start figures\step3_array_map.svg` (one draw at 350 um of TF: clotted vessels are crossed, the
grey area is necrotic) and `start figures\step3_array_share.svg`.

**The other spacings** (needed for the abstract's numbers and its Figure 3b; 10 to 40 minutes
each, the widest spacing being the slowest). They can run one after another in one window, or
each in its own PowerShell window at the same time (`cd` to the HemoOS folder in each window
first):

```powershell
julia --project=. scripts\rule_in_array.jl 140
julia --project=. scripts\rule_in_array.jl 220
julia --project=. scripts\rule_in_array.jl 240
```

The 140 um run uses 61 vessels (two buffer rings). Expect, in the row for a TF length of
350 um, a necrotic share of `3.7 (0.0-22.0)` at 140 um, `32.5 (7.4-68.6)` at 220 um and
`39.7 (14.3-75.0)` at 240 um, and `7 of 7 checks passed`, `6 of 6 checks passed` and `6 of 6 checks passed`.
Compare all three with the zip's copies:

```powershell
foreach ($t in "_140_cv0.7", "_220_cv0.7", "_240_cv0.7") { Compare-Object (Get-Content "results\step3_array$t.txt") (Get-Content "expected\step3_array$t.txt") }
```

Then draw the four spacings together (a few seconds):

```powershell
julia --project=. scripts\array_figure.jl
start figures\abstract_panel_C.svg
```

**The same picture for the poster** (a few seconds; nothing is computed, so no run has to come
first). It is drawn from the outputs saved in `expected\`: the five spacings from 78 to 240 um,
with the default oxygen values and with the values measured in a rat carcinoma, the share of
vessels with a clot counted in glioblastoma marked on it, and the points with half the vessels
clotted ringed, their values beside each line:

```powershell
julia --project=. scripts\poster_figures.jl
start figures\poster_necrosis_both.svg
```

It writes `poster_necrosis.svg` (default values), `poster_necrosis_rat.svg` (rat values) and
`poster_necrosis_both.svg` (the two side by side) into `figures\`, and prints every number it
draws with the file it was read from. The line of the layouts is drawn from the two runs of
`scripts\rule_in_layout.jl` that are saved in `refs\layout_working\runs\`.

The same command writes a second figure, `poster_distances.svg`: three distances between tissue
and its nearest vessel (the mean distance between vessels, and the share of the area farther
than 80 um and farther than 120 um from a vessel), as measured in sections of 11 glioblastomas,
in the five regular arrays, and in random layouts of vessels without and with vessel-free gaps.
It shows why the layouts of `scripts\rule_in_layout.jl` were built: no regular array has all
three distances of the tissue, and the layouts with gaps were made to have them. It needs no run
either, because the layouts are fixed by the seed of that script:

```powershell
start figures\poster_distances.svg
```

The same command writes a third figure, `poster_lookup.svg`: the same saved runs set out as a
table that a digital twin could look up for one pixel of a perfusion scan. Across stands the blood
volume of the tissue before any clot (the area of the vessels as a share of the slice, worked out
from how far apart the vessels are), down the share of vessels the rule clots, and in each cell the
share of the tissue that is necrotic, once for each set of oxygen values. The layouts with
vessel-free gaps have a column of their own. No number in a cell is new, and no patient scan has
been put through the table:

```powershell
start figures\poster_lookup.svg
```

A check written in Python reads the five files back, mark by mark, and sets them beside the
saved tables (it should end `1511 of 1511 items as drawn`):

```powershell
python -I -B refs\poster_working\check_figures.py .
```

**The corrected rows of the necrosis table** (not needed for the abstract's numbers: these are the
second and third rows of the table in `refs\cmbe_record.md`, the ones the poster uses). After the
spacing and the spread the script takes two more arguments: the number of draws, and `measured` for
the oxygen values measured in a rat tumor. With the measured values (about as long as the 16-draw
runs above):

```powershell
julia --project=. scripts\rule_in_array.jl 140 0.7 16 measured
julia --project=. scripts\rule_in_array.jl 180 0.7 16 measured
julia --project=. scripts\rule_in_array.jl 220 0.7 16 measured
julia --project=. scripts\rule_in_array.jl 240 0.7 16 measured
```

Expect, in the row for a TF length of 350 um, a necrotic share of `34.5 (8.2-71.2)`,
`52.2 (27.2-85.6)`, `70.2 (55.2-90.7)` and `75.8 (63.8-92.3)`, and `4 of 4 checks passed` at the end
of each. Near the top, the 220 and 240 um runs say that 37.2% and 50.4% of the scored tissue is
necrotic with no vessel blocked at all: the numbers of the row are totals that contain that share.

With more draws (longer: the first took 59 minutes where the code was written; the other three were
not timed there and should take between half an hour and an hour and a quarter each):

```powershell
julia --project=. scripts\rule_in_array.jl 140 0.7 160
julia --project=. scripts\rule_in_array.jl 180 0.7 88
julia --project=. scripts\rule_in_array.jl 220 0.7 88
julia --project=. scripts\rule_in_array.jl 240 0.7 88
```

Expect `1.4 (0.0-24.1)`, `12.3 (0.0-48.2)`, `32.0 (7.4-68.6)` and `39.9 (14.3-75.0)`, and
`7 of 7`, `7 of 7`, `6 of 6` and `6 of 6 checks passed`.

Each run uses one core, so several can run at the same time, each in its own PowerShell window.
Compare all eight with the saved copies (seconds; it runs nothing):

```powershell
julia --project=. test\regress.jl check step3_array_140_cv0.7_n160 step3_array_n88 step3_array_220_cv0.7_n88 step3_array_240_cv0.7_n88 step3_array_140_cv0.7_measured step3_array_measured step3_array_220_cv0.7_measured step3_array_240_cv0.7_measured
```

Expect eight lines that read `same     identical` and, at the end, `8 same`. A line that reads
`STALE` means a file of the code is newer than the result file -- switching branches in git does
that to the script -- and says nothing about the numbers; running the script again clears it.

**Six more runs, added on 27 and 28 December 2026** (not needed for the abstract's numbers): the
array at 78 um, the spacing reported for proliferating glioma, with both sets of oxygen values, and
the measured oxygen values on the draws of the runs with more draws. What each was expected to print
was written down and committed before it was run (`refs\array_78um_prediction.md` and
`refs\array_measured_more_draws_prediction.md`); the last section of `refs\cmbe_record.md` says how
the outputs compare with those notes.

```powershell
julia --project=. scripts\rule_in_array.jl 78 0.7 160
julia --project=. scripts\rule_in_array.jl 78 0.7 16 measured
julia --project=. scripts\rule_in_array.jl 140 0.7 160 measured
julia --project=. scripts\rule_in_array.jl 180 0.7 88 measured
julia --project=. scripts\rule_in_array.jl 220 0.7 88 measured
julia --project=. scripts\rule_in_array.jl 240 0.7 88 measured
```

Expect, in the row for a TF length of 350 um, a necrotic share of `0.0 (0.0-0.0)` and
`0.8 (0.0-7.3)` at 78 um, then `32.9 (5.3-71.2)`, `53.7 (27.2-85.6)`, `71.2 (55.2-90.7)` and
`76.5 (63.8-92.3)`; and `7 of 7 checks passed` at the end of the first, `4 of 4 checks passed` at the
end of the other five. None of the six was timed. The note for the two at 78 um estimated about 17
and 3 minutes on a four-core Linux machine; the other four make as many oxygen solves as the runs
with more draws above. Compare all six with the saved copies:

```powershell
julia --project=. test\regress.jl check step3_array_78_cv0.7_n160 step3_array_78_cv0.7_measured step3_array_140_cv0.7_n160_measured step3_array_n88_measured step3_array_220_cv0.7_n88_measured step3_array_240_cv0.7_n88_measured
```

Expect six lines that read `same     identical` and, at the end, `6 same`.

### The rule on two mapped tumor networks, in three dimensions (four runs; 12 to 99 minutes of oxygen solves each)

The array above is a regular lattice, and its shear rates are drawn from an assumed distribution.
These runs put the same rule and the same oxygen equations on two networks that were mapped in
living tumors, with the flows that come with the maps: a rat mammary carcinoma (61 vessels) and a
human squamous carcinoma grown in a mouse (295 vessels). Neither is a glioblastoma. The two network
files are not in this folder and are not part of HemoOS. They come with T. W. Secomb's Green's
function programs, which may be used non-commercially with acknowledgement. Fetch them once, beside
the HemoOS folder:

```powershell
cd ..
git clone https://github.com/secomb/GreensV4
cd HemoOS
```

Then one run for each network and each set of oxygen values:

```powershell
julia --project=. -t 4 scripts\rule_in_network3d.jl ..\GreensV4\Tumor1998\network.dat
julia --project=. -t 4 scripts\rule_in_network3d.jl ..\GreensV4\Tumor1998\network.dat measured
julia --project=. -t 4 scripts\rule_in_network3d.jl ..\GreensV4\Tumor_FaDu1012\network.dat
julia --project=. -t 4 scripts\rule_in_network3d.jl ..\GreensV4\Tumor_FaDu1012\network.dat measured
```

Each ends `9 of 9 checks passed`. In the first table of part 5 (the abstract's rule at the flows as
written in the file) the rows for a TF length of 350 um read, in the order of the commands:

```
    350         63.0        9 (14.8%)     16.7       2         6.8             23.5             1.5         0.0              9.1         0.0
    350         63.0        9 (14.8%)     16.7       2         6.8             23.5             21.2        12.6             39.0        15.2
    350         63.0        43 (14.6%)    16.1       20        8.8             24.9             0.0         0.0              0.0         0.0
    350         63.0        43 (14.6%)    16.1       20        8.8             24.9             0.6         0.0              20.0        0.1
```

The columns are the TF length, the threshold, the vessels clotted and their share of the vessel
length, the vessels the clots leave without blood and their share, the length without supply, the
tissue necrotic in the whole box and away from its sides, the tissue hypoxic, and the tissue
necrotic with the clotted vessels alone.

What the four were expected to print was written down and committed before the first was run
(`refs\network3d_prediction.md`); `refs\network3d_results.md` sets what they printed on
28 December 2026 beside it. On the Windows machine with `-t 4` the oxygen solves took about 26,
12, 99 and 41 minutes, in the order of the commands; the runs were not timed as a whole.
The third was made beside a second copy of itself, which slowed it (the results note says how).
The prediction puts the two runs on the larger network at about 15 million cells and 1 GB each.

These four are not part of `test\regress.jl check`, whose rows are run from this folder alone. To
set a report beside its saved copy:

```powershell
julia --project=. test\regress.jl compare results\network3d_tumor1998.txt refs\network3d_working\runs\network3d_tumor1998.txt
julia --project=. test\regress.jl compare results\network3d_tumor1998_measured.txt refs\network3d_working\runs\network3d_tumor1998_measured.txt
julia --project=. test\regress.jl compare results\network3d_tumor_fadu1012.txt refs\network3d_working\runs\network3d_tumor_fadu1012.txt
julia --project=. test\regress.jl compare results\network3d_tumor_fadu1012_measured.txt refs\network3d_working\runs\network3d_tumor_fadu1012_measured.txt
```

Expect `same: identical` each time.

**The same two networks at the shear rate of the abstract's array (four more runs).** The shear
rates of the array above are drawn around 77 1/s. With `median=77` every flow of a network file
is multiplied by the one number that puts the median wall shear rate of its vessels at 77 1/s,
and the tables are given at that one level:

```powershell
julia --project=. -t 4 scripts\rule_in_network3d.jl ..\GreensV4\Tumor1998\network.dat median=77
julia --project=. -t 4 scripts\rule_in_network3d.jl ..\GreensV4\Tumor1998\network.dat measured median=77
julia --project=. -t 4 scripts\rule_in_network3d.jl ..\GreensV4\Tumor_FaDu1012\network.dat median=77
julia --project=. -t 4 scripts\rule_in_network3d.jl ..\GreensV4\Tumor_FaDu1012\network.dat measured median=77
```

What each was expected to print was written down and committed before any of them was run
(`refs\network3d_median_prediction.md`); `refs\network3d_median_results.md` sets what they printed
on 29 December 2026 beside it. Each ends `9 of 9 checks passed`. In the first table of part 5 (the
abstract's rule) the rows for a TF length of 350 um read, in the order of the commands:

```
    350         63.0        22 (36.1%)    36.6       14        22.1            58.7             3.5         0.7              12.8        2.2
    350         63.0        22 (36.1%)    36.6       14        22.1            58.7             34.2        23.0             49.3        23.5
    350         63.0        117 (39.7%)   41.6       69        27.8            69.4             3.6         1.5              15.0        0.0
    350         63.0        117 (39.7%)   41.6       69        27.8            69.4             30.9        28.1             40.1        5.1
```

The columns are those of the rows of 28 December above. The reports go into `results\` under names
that carry `_median77`, so the files of 28 December are not touched. A second run replaces the first
output without a warning. On the Windows machine with `-t 4` the oxygen solves took about 40, 23, 66
and 41 minutes, in the order of the commands, with the four runs going at once; the runs were not
timed as a whole.

To set a report beside its saved copy:

```powershell
julia --project=. test\regress.jl compare results\network3d_tumor1998_median77.txt refs\network3d_median_working\runs\network3d_tumor1998_median77.txt
julia --project=. test\regress.jl compare results\network3d_tumor1998_measured_median77.txt refs\network3d_median_working\runs\network3d_tumor1998_measured_median77.txt
julia --project=. test\regress.jl compare results\network3d_tumor_fadu1012_median77.txt refs\network3d_median_working\runs\network3d_tumor_fadu1012_median77.txt
julia --project=. test\regress.jl compare results\network3d_tumor_fadu1012_measured_median77.txt refs\network3d_median_working\runs\network3d_tumor_fadu1012_measured_median77.txt
```

Expect `same: identical` each time.

### The rule on slices of tissue with the distances of glioblastoma (two runs; about 15 and 11 minutes on four threads, estimated)

The arrays above are regular: every vessel has six neighbours at one distance. In sections of
glioblastoma the vessels are not. Measured there are the distance between vessels and the share of
the tissue farther than 80 um and than 120 um from the nearest vessel, and no regular array has
all three (`refs\tissue_geometry_result.md`). `scripts\rule_in_layout.jl` builds 12 slices of
tissue that have them on average: vessels placed at random around a few vessel-free gaps. Every
vessel gets a shear rate as in the arrays, and the rule and the oxygen model are the same.

```powershell
julia --project=. -t 4 scripts\rule_in_layout.jl
julia --project=. -t 4 scripts\rule_in_layout.jl measured
```

The first uses the default oxygen values, the second the values measured in a rat carcinoma. The
two can run at the same time in two windows. Each prints four parts (the layouts beside the
distances of the tissue; every vessel open; the rule at nine TF lengths; what a section cannot
show, and where clotting kills) and ends `10 of 10 checks passed`. The reports go to
`results\step3_layout.txt` and `results\step3_layout_measured.txt`, with three tables each
(`step3_layout*.csv`, `step3_layout_cases*.csv`, `step3_layout_vessels*.csv`), and five figures
each go to `figures\`: `step3_layout_map_open`, `step3_layout_map_150`, `step3_layout_map_350`,
`step3_layout_share` and `step3_layout_curve`. A second run replaces the first output without a
warning.

What the two were expected to print was written down, committed and pushed before either was
made (`refs\layout_prediction.md`). Both were made on 30 December 2026 on a second machine, and
`refs\layout_results.md` sets the first output of each beside that note. Their reports and their
tables of cases are saved in `refs\layout_working\runs\`. The times above are still estimates
from single solves: how long the two runs took was not recorded. They are not part of
`test\regress.jl check`. To set your own output beside the saved one:

```powershell
julia --project=. test\regress.jl compare results\step3_layout.txt refs\layout_working\runs\step3_layout.txt
julia --project=. test\regress.jl compare results\step3_layout_measured.txt refs\layout_working\runs\step3_layout_measured.txt
julia --project=. test\regress.jl compare results\step3_layout_cases.csv refs\layout_working\runs\step3_layout_cases.csv
julia --project=. test\regress.jl compare results\step3_layout_cases_measured.csv refs\layout_working\runs\step3_layout_cases_measured.csv
```

On the machine that made the runs each prints `same: identical`.

To see the layouts alone (a few seconds, nothing is solved), or to try the script on two other
layouts with larger cells (about two minutes; these are not the layouts of the run):

```powershell
julia --project=. scripts\rule_in_layout.jl default 12 layouts
julia --project=. -t 4 scripts\rule_in_layout.jl default 2 quick
```

### Cross-check against published numbers (about 5 to 15 minutes)

```powershell
julia --project=. scripts\cross_check.jl
Compare-Object (Get-Content results\step2_cross_check.txt) (Get-Content expected\step2_cross_check.txt)
```

It computes the model's threshold for patches of 100, 200 and 300 um and prints them beside the
thresholds of a published model of the same experiment and the two numbers reported for the
experiment. Expect

```
  100        14.6         12.0              +21%
  300        41.4         42.5              -3%
  at 40 1/s: reported threshold patch about 400 um; the model's is about 290 um (-28%)
```

The published numbers in that table were seen only in search-engine excerpts. Read them in the
papers (notes, section 5.6) before quoting them.

### How far thrombin reaches across the vessel (about 5 to 10 minutes)

```powershell
julia --project=. scripts\lumen_reach.jl
Compare-Object (Get-Content results\step2_lumen_reach.txt) (Get-Content expected\step2_lumen_reach.txt)
```

The array calculation treats a vessel in which coagulation starts as blocked. The model cannot
test that (it has no fibrin and no platelets), but it can say where the thrombin is once the
patch has switched on: only in a layer at the wall, or across the whole vessel. The script reads
that from the thrombin field, in a channel 20 um tall (the stand-in for a tumor vessel) and in
the 200 um channel of the flow experiment. Expect, among the lines it prints:

```
  350        63.0       31.5    0.5           26.7      100                15.69                0 (and to the end of the 1040 um computed)
  200        5.0     30.8      15                 20                         0.55
  What stands: of the 5 started cases up to 32.0 1/s and at most 0.8 of their threshold, thrombin is above K at every height in 5;
```

The first row reads: TF length, threshold, the shear rate of this run, that shear rate as a
share of the threshold, thrombin at the wall, the share of the vessel height above the
initiation level K at the end of the patch, the flow-weighted mean thrombin leaving the patch,
and where thrombin is above K at every height. The second is the experiment's channel: thrombin
at the wall, then the share of the height above K at the end of the patch (a layer at the
wall), the largest such share anywhere, and the flow-weighted mean. At the end expect
`5 of 5 checks passed`.

**What to take from it (corrected 15 November).** Up to about 30 s^-1, and clear of its own
threshold, a started patch in the small vessel puts thrombin above the initiation level across
the whole vessel; in the experiment's channel it never does. Above about 30 s^-1 this script overstates the thrombin,
because of the grid, and its table of "highest shear rates at which thrombin still fills the
vessel" must not be quoted; the script now says so at the end of its output (the third line
above). Even where it holds it is a necessary condition for a blocked vessel, not a proof of
one: nothing forms fibrin here, and the walls away from the patch are inert (notes, section
5.7). Research step 4 models the fibrin.

**Optional.** `julia --project=. scripts\time_rule.jl` (under a minute) times one simulated
clotting decision against the rule; the seconds depend on the machine.
`julia --project=. scripts\abstract_figure.jl shen400 published` redraws the abstract's
Figures 1 and 2 (it needs the CSV files of the full step 2 run and of the cross-check). Since
15 November Figure 1 shows the start from clean plasma only; add the word `hysteresis` to the
command to see the "already on" curve as well, which depends on the grid.

### What research step 3 does and does not claim

- The oxygen solver is verified. The parameters are taken from the literature and nothing is
  fitted.
- "Coagulation starts" is treated as "vessel blocked", and "low oxygen" as "necrotic". Neither
  is computed in step 3: nothing grows a clot, and there are no cells. For the first, step 3
  shows only a necessary condition, and only up to about 30 s^-1: thrombin then exceeds the
  initiation level across the whole of a 20 um channel (notes, section 5.7, corrected).
  Research step 4 is a first model of the clot itself.
- The tumour does not yet raise its tissue factor when oxygen falls, so the loop is not closed.
- The array is not a tumour vessel network: the shear rates are drawn at random around a
  measured mean with an assumed spread, they do not change when a neighbour blocks, and every
  vessel exposes the same TF length. What it shows is how much necrosis follows a given share
  of blocked vessels, and that this depends on how far apart the vessels are.

---

## Research step 4 (first version): from the start of clotting to a blocked vessel

Read `refs\step4_notes.md` first. Step 2 says whether clotting starts; the array of step 3
then treats the vessel as blocked. This step puts a first model in between: thrombin turns the
plasma's fibrinogen into fibrin, fibrin gels where enough has formed next to a wall, the gel
narrows the vessel, and the flow is recomputed. Plasma only (no platelets), nothing fitted, and
not yet compared with an experiment.

### Run it (about 5 to 15 minutes)

```powershell
julia --project=. scripts\step4.jl
Compare-Object (Get-Content results\step4.txt) (Get-Content expected\step4.txt)
```

`Compare-Object` prints nothing when your output is the same as mine. Expect, among the lines:

```
threshold shear rate of Step 2 for this patch and channel: 63.0 1/s (clotting starts below it)
  0.8        50.4    10.11              4.0                  294             441             532                  65
  0.65       40.9    122.5             4.41               1210            1216            1328                 37
  0.8         5.0           92.9                 90.7                 9.18
  0.8         2.5           60.0                 58.1                 5.92
  0.8         1.25          32.5                 31.6                 3.23
  switch          0.5        50               12.2        17.7                17.7          closed: the gel spans the vessel
  switch          0.5        50 (fixed flow)  12.2        -                   -             gel on the wall, up to 8 um thick; flow 100% after 50 s (steady)
  switch          0.5        400 (fixed flow) 9.7         10.8                11.1          closed: the gel spans the vessel
  whole patch on  0.8        150              -           -                   -             no gel (steady after 30 s)
  whole patch on  0.8        800              5.8         6.4                 6.4           closed: the gel spans the vessel
      downstream     0.8        10.3               439             579             671                  no gel
  250              48.8                68                       31.5                27
```

Line 1 is the step 2 threshold for 350 um of tissue factor in a 20 um channel. Line 2 is Part
2(a), the patch switched on along its whole length, at 0.8 of that threshold: shear rate,
thrombin leaving the patch, the time still plasma would need to gel at that level, and how far
after the END of the patch the fibrin gel point is reached at the lower wall, at the upper wall
and across the whole vessel. Line 3 is Part 2(b), only the downstream part of the patch on, at
0.65 of the threshold: the gel point is then reached more than a millimetre downstream. Lines 4
to 6 are Part 3: how much of the patch the step 2 switch itself turns on at 0.8 of the
threshold with cells 5, 2.5 and 1.25 um long. The share falls as the grid gets finer, which is
why Part 2 gives two cases and not one. Lines 7 to 11 are Part 4. At half the threshold and a
fixed pressure drop the switch closes a vessel that ends 50 um after the patch. With the flow
rate held fixed, as a pump would, that vessel gets a layer of gel and stays open, while one
that ends 400 um after the patch closes as well. With the whole patch on at 0.8 of the
threshold a vessel that ends 150 um after the patch forms no gel, and one that runs on 800 um
closes. Line 12 is Part 5: with five times the thrombin release but only the downstream part
of the patch on, a vessel that ends 100 um after the patch forms no gel at 0.8 of the
threshold. The last line is Part 6: if vessels run on 250 um after the tissue factor, the
share of the vessels in which clotting starts that would also close, as an upper and a lower
estimate. At the end expect `18 of 18 checks passed`.

### Look at it

```powershell
start figures\step4_clot.html
start figures\step4_closed.svg
start figures\step4_flow.svg
```

`step4_clot.html` opens in your browser and plays one run back (the step 2 switch at half the
threshold): thrombin and fibrin in the vessel (the height is drawn stretched), the gel in grey,
the tissue-factor patch in orange, and the flow against time underneath. Press Play, or drag
the slider. It is one file with everything in it: it needs no internet and can be copied
anywhere. `step4_before.svg`, `step4_closed.svg` and `step4_after.svg` are three stills of the
same run; `step4_flow.svg` shows the flow stopping in three of the runs.

### Try a vessel of your own (a few seconds to two minutes per run)

```powershell
julia --project=. scripts\clot_try.jl 350 30 300
start figures\clot_try.html
```

The three numbers are the length of wall exposing tissue factor (um), the wall shear rate of the
vessel before any clot (1/s), and how far the vessel runs on after the tissue factor (um). The
script says whether clotting starts, whether a fibrin gel forms and whether it closes the vessel,
and writes the playback page for that vessel. Change one number at a time and watch what
happens. Expect for the example:

```
  clotting started at 2.8 s
  first fibrin gel at 9.2 s
  flow below 1% of its starting value at 10.3 s: the gel spans the vessel, which is closed
```

Then try

```powershell
julia --project=. scripts\clot_try.jl 350 30 100 flow
julia --project=. scripts\clot_try.jl 200 80 300
julia --project=. scripts\clot_try.jl 350 55 300 pressure 5
julia --project=. scripts\clot_try.jl 350 55 300
```

The first holds the flow rate fixed and ends with gel on the wall and an open vessel
(`the vessel stayed open: gel up to 12.0 um thick on the walls, smallest opening 8.0 um, flow 100% of its starting value (steady: the gel has stopped growing)`).
In the second the flow is too fast for clotting to start at all. The third gives the patch five
times the model's thrombin release from the start and closes in under 3 s. The fourth uses the
step 2 switch at 55 1/s: clotting starts and no gel forms, and the script prints a caution,
because above about 30 1/s the switch on this grid may overstate the thrombin (next section). A fourth
argument `pressure` or `flow` chooses what is held fixed; a fifth sets the thrombin release by
hand, in multiples of the model's own, and then the grid does not matter.

### The membrane experiment (optional, a few minutes per run)

```powershell
julia --project=. scripts\fibrin_flux.jl 100 250 10 1e-12
```

Thrombin enters flowing fibrinogen through a stretch of wall at a fixed rate, as in the
experiment of Neeves, Illing and Diamond (2010): channel height (um), length of the releasing
stretch (um), wall shear rate (1/s), thrombin release (nmol per um^2 per s). Optional further
arguments: fibrinogen (mg/mL), run time (s), the rate at which thrombin is inactivated in the
solution (1/s; zero by default, because purified fibrinogen has no antithrombin), and how much
channel to compute after the stretch (um). If the gel reaches the end of the computed channel
the script prints a NOTE: the outcome then depends on that length, so run again with a longer
one. Each run adds a line to `results\fibrin_flux_runs.csv`. The
numbers in the example are placeholders. The paper's conditions were read on 29 December 2026,
and the script under the next heading runs the twelve of them.

### The membrane experiment, all twelve conditions (about 45 minutes on four cores)

```powershell
julia --project=. -t 4 scripts\fibrin_experiment.jl
```

The twelve conditions of the experiment, with the channel, the solution and the flow as the
paper gives them, and the model's gel set beside what the experiment recorded. What is compared
and what counts as agreement was written down before the first run:
`refs\fibrin_experiment_prediction.md`. The script prints a line as each run finishes, then a
table and the counts, and writes `results\fibrin_experiment.txt` and
`results\fibrin_experiment.csv`. With `selftest` after the script's name it runs four made-up
cases in a few seconds, to show that the script works; that is not the experiment.

The first run was made on 29 December 2026 and is set beside the rule in
`refs\fibrin_experiment_results.md`: by that rule the fibrin part does not agree with the
experiment. It gels too easily. The longest of the twelve conditions took 42 minutes by itself.
Your report should be the same as the one kept from that run:

```powershell
julia --project=. test\regress.jl compare results\fibrin_experiment.txt refs\fibrin_experiment_working\runs\fibrin_experiment.txt
```

### The same with fibrin forming ten times more slowly (about 10 to 15 minutes on four cores)

```powershell
julia --project=. -t 4 scripts\fibrin_experiment.jl slower=10
```

The same twelve conditions with one constant changed: thrombin makes fibrin ten times more
slowly. This is a calibration, not a test, because the experiment had been seen when the case
was picked. What is known of the run before it is made, and what may be said of it, is in
`refs\fibrin_slower_prediction.md`; make the run only after that note and the first result are
pushed. It writes `results\fibrin_experiment_slower10.txt` and `.csv` and leaves the files of
the first run alone. The report expected was written down beforehand, so compare:

```powershell
julia --project=. test\regress.jl compare results\fibrin_experiment_slower10.txt refs\fibrin_experiment_working\slower10_expected.txt
```

`same: identical` means every line came out as expected.

The run was made on 30 December 2026 and is set beside that note in
`refs\fibrin_slower_results.md`. It came out as expected, line for line. With fibrin forming
ten times more slowly the model's gel and no gel are the experiment's at 11 of the 12
conditions. That is a calibration, and the first result stands beside it: the model as built
does not agree. The longest of the twelve conditions took 7 minutes. The report kept from that
run is `refs\fibrin_experiment_working\runs\fibrin_experiment_slower10.txt`, and it is the
expected one byte for byte.

### What research step 4 does and does not claim

- In this model, in plasma, with 350 um of tissue factor in a 20 um vessel, a vessel whose
  patch is on along its whole length closes within a minute at fixed pressure if it runs on a
  little farther than the point where fibrin reaches the gel point at its wall, and forms no gel
  if it ends before that point. How far that is depends on the shear rate.
- At half the threshold shear rate (about 30 1/s for this length of tissue factor) the model's
  own switch has the whole patch on, on every grid, and closes the vessel. Between there and
  the threshold the answer is not settled: only a bracket can be given (notes, section 5.4).
- The answer depends strongly on how much thrombin an active patch releases and on how fast
  fibrin gels. Neither is pinned down. With five times the release and the whole patch on the
  vessel closes on the spot. With gelation ten times slower, which is about what clinical
  clotting times suggest, a vessel of ordinary length does not close at all.
- There are no platelets, and platelets build most of a clot under flow. It does not show
  that tumor vessels are blocked, or that they are not.
- Set against a published flow experiment on 29 December 2026, by a rule fixed before the run,
  the fibrin part does not agree: it forms a gel too easily and too fast
  (`refs\fibrin_experiment_results.md`). Every closing named above rests on that gel rule.
- Run there once more on 30 December 2026 with gelation ten times slower, its gel and no gel
  are that experiment's at 11 of 12 conditions (`refs\fibrin_slower_results.md`). That is a
  calibration, not a test: the factor was set against the experiment after the first run
  pointed to it. The slower model still blocks after 21 s where the experiment took 2 to 3
  minutes. Of the cases above it is the one this experiment goes with, and in it a vessel of
  ordinary length does not close.

## Research step 5 (first version): do the cells die, and how fast?

Read `refs\step5_notes.md` first. Step 3 calls tissue "necrotic" where the oxygen is below
0.7 mmHg; no cell dies and no time passes. This step puts cells on the oxygen map. They switch
to a low-oxygen state when oxygen is short, use less oxygen in that state, move, and die if
they stay without oxygen. The equations and values are those of a published cell model
(Martinez-Gonzalez et al. 2012). Nothing is fitted, and nothing has been compared with an
experiment.

### Run it (about 10 to 25 minutes)

```powershell
julia --project=. -t auto scripts\step5.jl
Compare-Object (Get-Content results\step5.txt) (Get-Content expected\step5.txt)
```

`-t auto` lets Julia use every processor core for the parts that run several cases side by
side. Without it the script prints the same numbers, more slowly. `Compare-Object` prints
nothing when your output is the same as mine. Expect, among the lines:

```
PASS  with every cell present the oxygen field is the Step 3 field, digit for digit (largest difference 0.0 mmHg)
  vessels 300.0 um apart: the far vessel is reached (cell density 0.45 next to it) after 8.92 days with the block and 11.92 days without;
    low-oxygen cells use 0.2 of the oxygen (the full model)    262.0   262.0
    full oxygen use, no movement, no growth                    154.0   154.0
    10.0   3.4             26.1                 26.1
  model A: within 6 hours the cells in the low-oxygen state are 45.2% of the cells the tissue started with, and the share of tissue below 0.7 mmHg has fallen from 28.8% to 3.2%
    low-oxygen cells use 0.5 of the oxygen                         16.07  (10.91 after 2 days; mostly dead 15.84; label 28.8)
    anoxia kills cells in either state, switch 24 h                11.35  (11.27 after 2 days; mostly dead 9.25; label 28.8)
```

Line 1: with every cell alive the oxygen field is exactly the field of step 3. Line 2 is the
test case of the cell model's own paper, a line between two vessels: a blocked vessel makes the
cells reach the other vessel sooner (the paper reports 8 and 13.5 days). Lines 3 and 4 are one
working vessel alone in a large disc of tissue: the distance from its centre beyond which the
tissue is mostly dead, after 5 and after 10 days, if cells short of oxygen use a fifth of the
oxygen (the model's value), and if they keep the full rate and neither move nor grow. Line 5 is a cluster of 7 blocked vessels after 10 days:
dead tissue in percent for the full model (A), for full oxygen use (B), and for full use with
no movement and no growth (C); the step 3 label for this cluster is 28.8%. "Dead tissue" counts
dead material up to what a point of tissue can hold; "mostly dead" is the share of the tissue's
area where more than half of what is there is dead (notes, section 2). Line 6 says why A
is so low: within 6 hours the cells have switched and the tissue without oxygen has shrunk.
Lines 7 and 8 change one assumption each: cells short of oxygen use half of it instead of a
fifth; and the switch takes a day while cells die whether or not they have switched. At the
end expect `20 of 20 checks passed`.

For a first look that takes about two minutes, `julia --project=. scripts\step5.jl quick` runs
parts 1 and 2 only and should end with `9 of 9 checks passed`.

### Look at it

```powershell
start figures\step5_cells.html
start figures\step5_dead.svg
start figures\step5_cells_day10.svg
start figures\step5_cells_day10_C.svg
```

`step5_cells.html` opens in your browser and plays the cluster run back: the living cells on
the left with the mostly-dead tissue in grey, the oxygen map on the right, and underneath the
share of living cells, of cells in the low-oxygen state and of dead tissue against time. Press
Play, or drag the slider. It is one file with everything in it and needs no internet.
`step5_dead.svg` shows dead tissue against time for A, B and C with the step 3 label as a
dashed line. The other two are the tissue after 10 days with the cut in oxygen use (A) and
without it (C).

### The vessel arrays of the abstract (about 20 to 60 minutes, and 10 to 25 minutes)

```powershell
julia --project=. -t auto scripts\cells_in_array.jl
Compare-Object (Get-Content results\step5_array.txt) (Get-Content expected\step5_array.txt)
julia --project=. -t auto scripts\cells_in_array.jl 140
Compare-Object (Get-Content results\step5_array_140_tf350_d10_h4.0.txt) (Get-Content expected\step5_array_140_tf350_d10_h4.0.txt)
```

These take the arrays of step 3 exactly as the abstract uses them (350 um of tissue factor,
the same 16 draws, the same vessels blocked) and run each for 10 days with A, B and C. The
first run is vessels 240 um apart, the second 140 um. Expect for 240 um, among the lines:

```
Step 3 label on this grid: tissue below 0.7 mmHg at the moment the vessels block: mean 40.6% of scored tissue (15.2-75.9)
  A  full model (low-oxygen cells use a fifth of the oxygen)     2.6 (0.1-11.4)        3.8 (0.1-17.4)        4.7 (0.1-21.9)        5.1 (0.1-23.8)        5.3 (0.1-24.6)        
  B  low-oxygen cells keep the full oxygen use                   15.2 (5.5-28.6)       24.5 (8.6-46.6)       33.1 (11.3-63.8)      36.0 (11.9-70.6)      36.3 (11.9-71.5)      
  C  as B, no movement, no growth                                15.2 (5.6-28.6)       24.5 (8.8-46.6)       32.7 (11.2-63.3)      35.4 (11.9-69.8)      35.9 (12.0-70.8)      
after 10.0 days: tissue where most of what is there is dead: model A 4.7%, model B 36.8%, model C 38.3%; the Step 3 label was 40.6%
model C: half of the dead tissue of the 16 draws together is there after 1.24 days
```

and for 140 um:

```
Step 3 label on this grid: tissue below 0.7 mmHg at the moment the vessels block: mean 3.9% of scored tissue (0.0-22.5)
  A  full model (low-oxygen cells use a fifth of the oxygen)     0.0 (0.0-0.1)         0.0 (0.0-0.1)         0.0 (0.0-0.1)         0.0 (0.0-0.1)         0.0 (0.0-0.1)         
  B  low-oxygen cells keep the full oxygen use                   1.3 (0.0-8.0)         2.0 (0.0-12.3)        2.6 (0.0-15.6)        2.7 (0.0-16.4)        2.7 (0.0-16.5)        
  C  as B, no movement, no growth                                1.4 (0.0-8.2)         2.1 (0.0-12.7)        2.7 (0.0-15.7)        2.8 (0.0-16.5)        2.9 (0.0-16.8)        
after 10.0 days: tissue where most of what is there is dead: model A 0.0%, model B 2.4%, model C 3.2%; the Step 3 label was 3.9%
model C: half of the dead tissue of the 16 draws together is there after 1.05 days
```

The first line of each block is the step 3 label on this grid, the abstract's 40% and 4%. The
three table rows give dead tissue after 1, 2, 4, 7 and 10 days. The next line is the measure to
set beside the label: the share of the tissue's area that is mostly dead after 10 days. The
last says when half of the dead tissue is there. Each run should end with
`4 of 4 checks passed`. The script also prints the number of threads and the run time on the
screen; those two lines are not in the result file, so they do not disturb the comparison.

### Try an array of your own (half a minute to two minutes per run)

```powershell
julia --project=. scripts\cells_try.jl
start figures\cells_try.html
```

Without numbers this is the cluster of the script above: 19 vessels 240 um apart, the central
7 blocked, 10 days. Expect, among the lines:

```
at the moment the vessels block: 28.8% of the tissue is below 0.7 mmHg (the Step 3 "necrotic" label), 61.2% below 7.0 mmHg
  0.25   99.2       45.2                        0.8      0.0                    3.2
  10.0   95.2       39.8                        3.4      2.7                    0.0
after 10.0 days 3.4% of the tissue is dead; the Step 3 label said 28.8%
```

The columns of the two table rows are the day, living cells, cells in the low-oxygen state,
dead tissue, mostly-dead tissue and tissue below 0.7 mmHg, in percent. Then try

```powershell
julia --project=. scripts\cells_try.jl 240 7 10 1.0
julia --project=. scripts\cells_try.jl 240 7 10 0.5
julia --project=. scripts\cells_try.jl 240 7 10 0.2 24
julia --project=. scripts\cells_try.jl 300 7 10
julia --project=. scripts\cells_try.jl 240 1 10
```

The numbers are the vessel spacing (um), how many of the 19 vessels are blocked, the days to
run, and how much oxygen a cell in the low-oxygen state uses (1.0 = the full rate; the model's
value is 0.2). A fifth number makes the switch to the low-oxygen state take that many hours
and lets anoxia kill cells in either state. The five runs should end with 26.1%, 16.1%,
11.4%, 12.3% and 0.0% of the tissue dead (the step 3 label says 28.8% for the first three,
39.3% for the fourth and 2.1% for the last). Each run adds a line to
`results\cells_try_runs.csv` and rewrites `figures\cells_try.html`.

### What research step 5 does and does not claim

- In a published cell model placed on the oxygen map of step 3, tissue left without oxygen
  dies over days. Half of what dies is dead after a day to a day and a half. The 48 hours
  behind this are an estimate of that model's authors; the paper gives no measurement for it.
- If cells short of oxygen keep using it at the full rate, most of the tissue that step 3
  labels "necrotic" dies (about nine tenths at 240 um, two thirds to four fifths at 140 um).
  If they cut their use to a fifth within an hour, as the cell model assumes, most of it
  survives (about a tenth of the label dies at 240 um, almost none at 140 um).
- In every array run made here the dead area stayed below the abstract's "necrosis". How far
  below depends on how much and how fast cells cut their oxygen use, and on how much oxygen
  the tissue uses. None of these was measured here. This is a result of these runs, not a
  law: more vessels blocking later, or cells dying in another way, would add to it.
- It does not predict how much of a tumour dies. It has not been compared with tissue or with
  an experiment. It gives the timing of the published model's own test case within 2 days and
  does not reproduce its dead cores.

## Research step 6 (first version): low oxygen raises tissue factor, and the loop closes

Read `refs\step6_notes.md` first. Steps 2 to 5 run one way: tissue factor starts clotting, a
clotted vessel is counted as blocked, the tissue behind it loses oxygen. Tumour cells short of
oxygen also make more tissue factor, which is the way back. This step adds that link in its
simplest form: a working vessel exposes tissue factor over a length that grows with the share
of the tissue around it that is short of oxygen. How strongly (the gain) and how far around
the vessel (the reach) are not known, so every table is a scan over both. Nothing has been
compared with an experiment.

### Run it (about 40 minutes on 4 processor cores)

```powershell
julia --project=. -t auto scripts\step6.jl
Compare-Object (Get-Content results\step6.txt) (Get-Content expected\step6.txt)
```

Expect, among the lines:

```
the rule of Step 2 (20 um vessel): coagulation starts below 19.4 1/s at 100 um, 37.0 1/s at 200 um, 71.7 1/s at 400 um, 140.1 1/s at 800 um of TF;
    vessels 220.0 um apart: lowest oxygen in the scored tissue 13.4 mmHg; below 7.0 mmHg: 0.0% of it
    vessels 240.0 um apart: lowest oxygen in the scored tissue 6.2 mmHg; below 7.0 mmHg: 10.0% of it
  vessels 140.0 um apart: blocked at first 50.7% of the inner 19; tissue below 0.7 mmHg then 3.9%
    own territory    4.0    50.7 (26.3-84.2)        3.9 (0.0-22.5)                 0.0 (0)
    within 200 um    4.0    92.8 (47.4-100.0)       81.8 (0.0-100.0)               5.4 (11)
  vessels 220.0 um apart: blocked at first 50.7% of the inner 19; tissue below 0.7 mmHg then 33.1%
    own territory    1.0    64.1 (36.8-100.0)       48.9 (16.3-92.8)               1.4 (2)
    own territory    4.0    89.8 (52.6-100.0)       84.3 (40.4-100.0)              2.9 (5)
  faster flow, mean shear rate 100 1/s instead of 77: blocked at first 34.2%, in the end 53.0%; 150 1/s: 14.1% and 17.8%
    cells keep the full oxygen use and do not move   the cell state   own territory   2.0    76.6 (47.4-100.0)       76.0                     3
    cells cut their oxygen use to a fifth (step 5)   the cell state   own territory   2.0    69.1 (36.8-100.0)       76.0                     6
    the same                                         the oxygen       own territory   4.0    52.3 (26.3-84.2)        89.8                     2
    the same                                         the oxygen       within 200 um   2.0    77.3 (42.1-100.0)       87.8                     6
```

The first line is the rule of step 2, computed again at four lengths of tissue factor. The
next two say how well the tissue is supplied before any clot: vessels 220 um apart leave the
lowest oxygen at 13.4 mmHg; vessels 240 um apart are already at the edge of the low-oxygen
level on this grid, which is why everything after part 2 uses 220 um. Then vessels 140 um
apart: half the vessels clot at first; if a vessel only "sees" its own territory, no gain adds
a single clot; if it sees all tissue within 200 um, a gain of 4 blocks most of the array. Then
vessels 220 um apart, own territory, with a gain of 1 and of 4. The columns are the zone, the
gain, the vessels blocked in the end, the tissue below 0.7 mmHg in the end (both as mean and
range over the 16 draws) and the number of rounds. The "faster flow" line: with fewer first
clots the loop has less to work on. The last four lines put the cells of step 5 into the loop
(the columns are the cells, what tissue factor follows, the zone, the gain, the vessels
blocked in the end, the same without cells, and the last round in which a clot was added).
Cells that keep the full oxygen use and stay in place give the loop without cells back. The
cells of step 5, which cut their oxygen use to a fifth within an hour, leave most of the loop
standing if tissue factor follows their low-oxygen state. If it follows the oxygen of the
moment, almost nothing is left of the loop when only the vessel's own territory counts, and
most of it when tissue within 200 um counts. At the end expect
`15 of 15 checks passed`.

For a first look that takes a few minutes, `julia --project=. scripts\step6.jl quick` runs
parts 1 and 2 for vessels 220 um apart only and should end with `3 of 3 checks passed`.

### Look at it

```powershell
start figures\step6_map_first.svg
start figures\step6_map_end.svg
start figures\step6_gain.svg
start figures\step6_tipping_reach200.svg
```

The first two are the oxygen map of one draw (vessels 220 um apart) with the first clots, and
after the loop has run with a gain of 2. `step6_gain.svg` shows the vessels blocked in the end
against the gain for the four vessel spacings. `step6_tipping_reach200.svg` shows them against
the length of tissue factor at the start, one curve per gain.

### Try one array yourself (a few seconds per run)

```powershell
julia --project=. scripts\loop_try.jl
start figures\loop_try_end.svg
```

Without numbers this is vessels 220 um apart, 350 um of tissue factor, a gain of 2, the
vessel's own territory, and draw 7 of the 16. Expect:

```
coagulation starts below 63.0 1/s at the start; the shear rates of this draw run from 13.3 to 306.8 1/s
  0       19                         62.8                    34.3
  1       27                         80.6                    63.1
  2       28                         83.6                    66.1
of the 19 scored vessels 52.6% were blocked at first and 78.9% in the end, after 2 more rounds
scored tissue below 0.7 mmHg: 35.1% at first, 67.4% in the end
```

The table has one row per round: the vessels blocked (of all 37, including the outer ring) and
the tissue below 7 and below 0.7 mmHg. Then try

```powershell
julia --project=. scripts\loop_try.jl 220 350 0
julia --project=. scripts\loop_try.jl 220 350 4
julia --project=. scripts\loop_try.jl 140 350 4
julia --project=. scripts\loop_try.jl 140 350 4 200
julia --project=. scripts\loop_try.jl 220 150 8 200 3
```

The numbers are the vessel spacing (um), the length of tissue factor at the start (um), the
gain, the reach of a vessel's zone in um (0 or nothing = its own territory) and which of the 16
draws to use. The fourth of these should end with
`of the 19 scored vessels 52.6% were blocked at first and 100.0% in the end, after 5 more rounds`.
Each run adds a line to `results\loop_try_runs.csv` and rewrites the two maps. The script
reads the rule of step 2 from `results\step6_rule.csv`, which `scripts\step6.jl` writes (the
quick run too); without that file it computes the rule first, which takes a minute or two.

### What research step 6 does and does not claim

- If low oxygen raises tissue factor, clots can beget clots. In this model how far that goes
  depends on four things that were not measured here: how strongly low oxygen raises tissue
  factor, how far from a vessel the tissue that matters lies, at what oxygen level it happens,
  and whether tissue factor stays up with the low-oxygen state of a cell or follows the oxygen
  of the moment.
- With the tissue-factor length of the abstract, vessels 220 um apart and cells that keep
  using oxygen at the full rate, a gain of 2 takes the blocked vessels from 51% to 76%.
  Vessels 140 um apart are untouched if only a vessel's own territory counts, and not if
  tissue within 200 um counts.
- With the cells of step 5 in the loop the answer depends on what tissue factor follows. Those
  cells cut their oxygen use within an hour, so the oxygen around working vessels comes back
  before tissue factor has risen. If tissue factor follows the oxygen of the moment and only
  the vessel's own territory counts, the loop all but disappears. If it stays up with the
  cells' low-oxygen state, which they keep for days, or if tissue further away counts, most
  of the loop remains.
- It does not show that this loop runs in a tumour, or how strong it is. It has not been
  compared with tissue or with an experiment. Flow does not yet change when a vessel blocks.

## Research step 7 (first version): a network of vessels, in which the blood finds other ways

Read `refs\step7_notes.md` first. In steps 3 to 6, and in the abstract, every vessel has a wall
shear rate of its own and keeps it whatever happens to its neighbours. Here the vessels are the
segments of a honeycomb network. Blood is driven through it, every segment carries what its
width allows, and when a segment clots the blood goes another way: some segments gain flow and
some lose it, and the rule of step 2 is asked again until nothing clots. The network, the spread
of the vessel widths and what drives the flow are choices made here, so every table is a scan.
Nothing has been compared with an experiment.

### Run it (about 20 minutes on 4 processor cores)

```powershell
julia --project=. -t auto scripts\step7.jl
Compare-Object (Get-Content results\step7.txt) (Get-Content expected\step7.txt)
```

Expect, among the lines:

```
  the network: a honeycomb of 167 segments, each 200.0 um long (63 stems 20.0 um wide, 104 branches 15.9 um wide), 7 inlets and 7 outlets; the 79 inner segments are scored
    167 segments: 34.6% (18.0-55.7)
  with 350 um of TF: 151.1 1/s in a vessel 8 um wide, 113.6 1/s in a vessel 10 um wide, 79.2 1/s in a vessel 14 um wide, 63.0 1/s in a vessel 20 um wide, 57.0 1/s in a vessel 28 um wide, 53.6 1/s in a vessel 40 um wide
    TF, um   vessels alone*   fixed pressure   (one by one)   half upstream   fixed flow   (one by one)
    50.0     6.4              9.4              8.5            9.2             8.1          7.7
    100.0    12.8             42.5             34.9           33.4            29.4         24.8
    150.0    20.9             84.8             77.0           63.6            50.0         39.2
    350.0    55.2             100.0            100.0          100.0           100.0        67.2
    TF, um   vessels alone**   fixed pressure   half upstream   fixed flow
    150.0    50.5 (0)          17.1 (6)         52.8 (0)        100.0 (0)
    350.0    0.0 (16)          0.0 (16)         0.0 (16)        0.0 (16)
    TF, um   vessels alone    network, fixed pressure   as many clots, scattered***   network, fixed flow, one by one
    100.0    0.0 (0.0)        17.5 (26.6)               4.5 (13.5)                    4.6 (9.5)
```

Line 1 is the network. Line 2: segments taken out at random cut a honeycomb through when about
a third of them are out. Line 3 is the rule of step 2 for vessels of six widths: a narrow vessel
clots at a higher shear rate. Lines 4 to 8 are the main table, the segments blocked in the end
for 50, 100, 150 and 350 um of tissue factor. "Vessels alone" is the count of steps 3 to 6 (the
segments below their threshold before any clot). The other columns are the network: with a
fixed pressure difference across it (clots forming together, then one by one), with half the
pressure drop in the vessels that feed it, and with a fixed total flow (together, then one by
one). With 150 um of tissue factor 20.9% of the segments are below their threshold, and 84.8%
end blocked if the pressure difference is fixed ("blocked" means clotted, or left without any
flow and counted as clotted). Lines 9 to 11 are the flow that still passes, with, in brackets,
in how many of the 16 draws no way through is left. Lines 12 and 13 are the tissue below
0.7 mmHg (in brackets below 7 mmHg) with 100 um of tissue factor: none for vessels alone,
17.5% for the network, and 4.5% for as many clots scattered at random (a comparison of the
pattern only). At the end expect `19 of 19 checks passed`.

The first run computes the rule of step 2 for twelve cases (a few minutes) and saves it in
`results\step7_rule.csv`; later runs read it from there. For a first look,
`julia --project=. -t auto scripts\step7.jl quick` runs parts 1 to 5 only, without the oxygen
maps, and should end with `15 of 15 checks passed`. `julia --project=. -t auto scripts\step7.jl rule`
checks that the factor for the vessel width is the same at other lengths of tissue factor
(about 8 minutes, `2 of 2 checks passed`).

### Look at it

```powershell
start figures\step7_map_alone.svg
start figures\step7_map_network.svg
start figures\step7_blocked.svg
start figures\step7_flow.svg
```

The first two are the same draw with 125 um of tissue factor: the clots of vessels that do not
know of each other, and the clots of the network with a fixed pressure difference, each on its
oxygen map (orange segments are open, black ones clotted, grey tissue is below 0.7 mmHg).
`step7_blocked.svg` shows the segments blocked in the end against the length of tissue factor,
one curve per way of driving the flow. `step7_flow.svg` shows what is left of the flow.

### Try one case yourself (a few seconds per run)

```powershell
julia --project=. scripts\network_try.jl
start figures\network_try.svg
```

Without anything after the name this is 125 um of tissue factor, a fixed pressure difference,
clots that form together, and draw 7 of the 16. Expect:

```
HemoOS Step 7: a honeycomb of 167 segments (79 inner ones scored), 125.0 um of TF on every segment, draw 7
what drives the flow: a fixed pressure difference; the clots form together
before any clot the wall shear rates of the inner segments run from 1.9 to 221.2 1/s (mean 77.0)
  round   segments that clot   blocked so far (of 167)
  0       27                   27
  1       61                   88
  2       39                   127
of the 79 inner segments 15.2% were below their threshold at first and 69.6% are blocked in the end
the flow that still passes: 25.0% of the flow before any clot; a way through is left
scored tissue below 0.7 mmHg: 48.5%; below 7.0 mmHg: 57.9%
```

Then try

```powershell
julia --project=. scripts\network_try.jl 125 alone
julia --project=. scripts\network_try.jl 125 flow one
julia --project=. scripts\network_try.jl 100 flow one 3
julia --project=. scripts\network_try.jl 350 pressure
julia --project=. scripts\network_try.jl 350 flow one
```

After the name come the length of tissue factor (um), what drives the flow (`pressure`, `flow`,
`half`, a number between 0 and 1 for the share of the pressure drop that the feeding vessels
take, or `alone` for vessels that do not know of each other), the order of the clots
(`together` or `one`) and which of the 16 draws to use. The third of these should print
`before any clot the wall shear rates of the inner segments run from 0.2 to 229.5 1/s (mean 77.0)`.
Each run adds a line to `results\network_try_runs.csv` and rewrites the map. The script reads
the rule of step 2 from `results\step7_rule.csv`, which `scripts\step7.jl` writes (the quick
run too); without that file it computes the rule first, which takes a few minutes.

### What research step 7 does and does not claim

- In a network a clot changes the flow in other vessels. With the rule of step 2 and a fixed
  pressure difference across the network, clots then lead to more clots without any change in
  tissue factor.
- In the honeycomb studied here, with shear rates as uneven as assumed in the earlier steps, a
  fixed pressure difference and clots that form together, 42.5% of the vessels are lost with
  100 um of tissue factor and 84.8% with 150 um (clotted, or left without flow and counted as
  clotted), where vessels counted alone give 12.8% and 20.9%. With the 350 um of the abstract
  every vessel is lost.
- The count of vessels alone, used in steps 3 to 6 and in the abstract, leaves this out. In
  every mean computed here it gives fewer clots than the network. With clots that form one by
  one that is a result of these runs and not a law.
- What drives the flow matters. If the flow through the network is held up as vessels are
  lost, part of the network protects itself, at the price of a higher pressure.
- Low oxygen raising tissue factor (step 6) adds clots on top only if a segment answers to
  tissue beyond its own territory.
- It does not show that the vessels of a tumour form such a network, and no percentage here is
  a prediction. It has not been compared with tissue or with an experiment. The abstract
  (draft 7b) does not change: it states a rule for one vessel and applies it to vessels that
  do not share flow, and says so.

---

## APS 2027: the January rule at the scale of a tumour block (parts A to F)

Read `refs\aps_notes.md` first. The January abstract counted the vessels that start to clot one at
a time, each with a shear rate that never changes. This work asks what a digital twin needs next:
which vessels are lost once clots send the blood other ways (parts A to C, from a honeycomb of 167
segments to a three-dimensional lattice of a million), and which tissue then has no oxygen, computed
fast enough for a twin (part D: two fast rules against the detailed oxygen model of step 3, with the
default oxygen values and with values measured in tumours, and the oxygen physics against tumour
histology). `scripts\aps_summary.jl` recomputes every number of the abstract from the result files
and marks each criterion as met or not, with when it was written. The networks are idealised
lattices and nothing here was compared with an experiment on glioblastoma.

### Run it (about two and a half hours in all on 4 cores; each script can run on its own)

```powershell
julia --project=. -t auto scripts\aps_cascade.jl
julia --project=. -t auto scripts\aps_net3d.jl
julia --project=. scripts\aps_scale.jl
julia --project=. -t auto scripts\aps_necrosis.jl
julia --project=. -t auto scripts\aps_necrosis.jl measured
julia --project=. scripts\aps_summary.jl
julia --project=. scripts\aps_figures.jl
foreach ($f in "aps_cascade", "aps_net3d", "aps_scale", "aps_necrosis", "aps_necrosis_measured", "aps_summary") {
  "$f"; Compare-Object (Get-Content "results\$f.txt") (Get-Content "expected\$f.txt") }
```

Where this was written (a shared machine with 4 cores; 3 threads for the threaded scripts) the runs took: `aps_cascade.jl` 4 minutes,
`aps_net3d.jl` 22 minutes, `aps_scale.jl` 41 minutes on one core, `aps_necrosis.jl` 41 minutes,
`aps_necrosis.jl measured` 39 minutes, the summary and the figures a few seconds each. Each
script ends with its checks; the expected last lines are:

```
aps_cascade.jl             7 of 7 checks passed
aps_net3d.jl               3 of 3 checks passed
aps_scale.jl               4 of 4 checks passed
aps_necrosis.jl            4 of 4 checks passed
aps_necrosis.jl measured   2 of 2 checks passed
aps_summary.jl             Criteria set before the comparisons: 3 of 6 met
                           Criteria written after a pilot: 4 of 4 met
                           Criteria added after the design: 3 of 5 met
```

The `Compare-Object` loop should print the six names and, under `aps_scale` and `aps_summary`, only
the lines with timings (and the cost slopes and extrapolations made from them): every random draw
comes from the package's own generator with fixed seeds, so the numbers should come out the same on
any machine, while the seconds will not.

Every script has a quick mode (`quick` after its name, a few minutes) for a first look; the
summary and the figures then read the quick result files with `quick` after their names too.

`aps_scale.jl` builds a network of a million segments and needs about 1 GB of memory and 40 minutes
to an hour on one processor core; give it no `-t auto` (its timings are for one core). The scripts need
`results\step7_rule.csv`, which `scripts\step7.jl` writes the first time it runs (run its quick mode
if the file is missing). Part 3 of `aps_necrosis.jl` uses the cell results of step 5
(`results\step5_vessel.csv`, `results\step5_array.csv` and the 140 um array file); without them it
leaves that part out and says so. `aps_cascade.jl` also writes `results\aps_cascade_fine.csv` (TF
lengths 1 um apart), which the summary reads for the calibration against histology.

### Look at it

```powershell
start figures\aps_figure.svg
notepad results\aps_summary.txt
```

`aps_figure.svg` is the abstract's figure: (A) vessels lost against the length of wall exposing
tissue factor, network against vessels counted alone; (B) the same at 100 um for networks of 10^3 to
10^6 segments; (C) the two fast rules for the tissue without oxygen against the detailed model.
`aps_panel_a.svg` to `aps_panel_d.svg` are the panels alone for a poster (D: what the calculation
costs). `aps_summary.txt` lists the abstract's numbers with their n and intervals, and the criteria.

### What it does and does not claim

- It shows, for these idealised networks and with clotting onset counted as the loss of the vessel,
  that counting vessels one at a time underestimates the vessels lost, in every condition run; by how
  much depends on the length of tissue factor, on what drives the flow, on the size of the network
  (at a fixed pressure), on how many vessels meet at a junction and on whether onset closes a vessel
  (`refs\aps_notes.md`, section 6.1, with the lower bracket of step 4).
- It shows that the tissue without oxygen comes from the cascade (all of it with the default oxygen
  values, most of it with the measured ones), and that the oxygen equations on
  20 um cells reproduce the detailed model within the tolerances set before the comparison, where the
  distance to the nearest perfused vessel does not (section 6.4). This is a fast map of tissue below
  0.7 mmHg, not of death, and it was tested in two dimensions (and, in part F, in a slab with the
  networks lying flat).
- With oxygen values measured in a rat carcinoma, and no fitting, the oxygen physics of step 3 is
  consistent with the histology of a mouse and a human carcinoma (section 6.5), a weak test. None of
  it is glioma.
- It does not simulate a whole tumour (the largest network is a block of 1.3 cm^3), and the
  percentages of vessels lost are not predictions for a patient (section 11).

### Parts E and F (added 2 December, after the design): oxygen carried by the blood, and the fast rules in a 3-D slab

Part E (`refs\aps_notes.md`, section 6.6) lets the blood carry the oxygen: it enters the network at an
inflow pO2, on haemoglobin and in plasma, and gives it to the tissue along every segment, so segments
far downstream, or slowed by the clots around them, hold less (`src\o2transport.jl`). Part F (section
6.7) lays the same networks flat in a slab of tissue 140 um thick, every segment a cylinder, and tests
the two fast rules against the oxygen solved in three dimensions.

```powershell
julia --project=. -t auto scripts\aps_flowo2.jl
julia --project=. -t auto scripts\aps_flowo2_budget.jl
julia --project=. -t auto scripts\aps_slab3d.jl
foreach ($f in "aps_flowo2", "aps_flowo2_budget", "aps_slab3d") {
  "$f"; Compare-Object (Get-Content "results\$f.txt") (Get-Content "expected\$f.txt") }
```

`aps_flowo2_budget.jl` reads `results\aps_flowo2.csv`, so run it after `aps_flowo2.jl`. Where this was
written (4 cores, 4 threads, the machine shared with other runs) they took 55 minutes,
16 minutes and 72 minutes. The expected last lines are:

```
aps_flowo2.jl          8 of 8 checks passed
aps_flowo2_budget.jl   2 of 2 checks passed
aps_slab3d.jl          1 of 1 checks passed
```

The `Compare-Object` loop should print only the lines with timings ("cases in ... s", and in
`aps_slab3d` the seconds of each case). Each script has a quick mode (`quick`; 2 to 4 networks).
`aps_slab3d.jl` solves 9.4 million cells for each of its 96 cases and needs about 1.5 GB of memory.

What they add, and what they do not:

- Part E: with the blood carrying the oxygen, more tissue is anoxic after the cascade than with fixed
  walls at 60 mmHg (13.1 and 11.1 points more), and the January count still finds none. How much more
  is set by the networks' oxygen budget, which rests on choices, not measurements: their perfusion is
  about 3.1 mL/100 mL/min, a tenth of what PET measures in viable glioma, with the 2-D slice standing
  for a slab 150 um thick. `aps_flowo2_budget.jl` states both and shows how far the answers move: with
  the flows raised to glioma's perfusion the excess falls to about 2 points. The 20-um grid, run with
  the same blood, tracks the blood-borne model within the tolerances; the distance rule misses (on the
  low side at these networks' flow, where its 60-mmHg reach overstates the blood's pO2).
- Part F: in a slab 140 um thick, with the 2-D networks lying flat and every segment a cylinder,
  the 20-um grid meets part D's tolerances against the 3-D oxygen with the default values at both ends
  of its calibration ring and with the rat-carcinoma values at the bottom of the ring; at the top of the
  ring with the rat values it misses the bias tolerance narrowly (-2.46 against 2). The distance rule
  fails with both value sets. If a run is stopped, it must start again from the beginning: it writes its
  files only at the end.
- Neither part is a test against experiment. Convective oxygen transport in tumour networks is
  established physics (Secomb and colleagues; Lagerlof 2014); part E applies it to the clot cascades.

---

## What depends on the grid (correction of 15 November)

Steps 2 and 3 compute on cells 5 um long. The code review of step 4 found that some results
change when the cells are made shorter. This script shows which (about 45 to 90 minutes):

```powershell
julia --project=. scripts\grid_check.jl
Compare-Object (Get-Content results\grid_check.txt) (Get-Content expected\grid_check.txt)
```

Expect, among the lines it prints:

```
  200 um    200 um      28.06     27.49     -2.0%     27.22     -1.0%
  stays on up to 60.0 1/s with cells 5 um long (off at 62.0), up to 40.0 1/s with cells 2.5 um long (off at 45.0)
  0.5         31.5    0.625 x 0.5        99.5                 1.9                     15.63
  0.65        41.0    0.625 x 1.0        65.2                 121.9                   7.96
```

Line 1: the threshold for 200 um of tissue factor in the 200 um channel with cells 5, 2.5 and
1.25 um long, with the change at each halving; the second change is about half the first, so
the threshold is settling. Line 2: up to what shear rate a patch that is already on stays on,
for two grids. Lines 3 and 4: how much of a 350 um patch in the 20 um channel is switched on at
half the threshold (all of it, on the finest grid tried) and at 0.65 of it (less and less as
the cells get shorter). At the end expect `7 of 7 checks passed`; the checks marked "known
limit, still present" pass as long as the grid dependence is there.

Adding `quick` runs the last part only (allow 10 to 15 minutes). It then writes
`results\grid_check_quick.txt` and `grid_check_quick.csv`, prints only lines 3 and 4 of the
block above and ends with `3 of 3 checks passed`; the `Compare-Object` line and the count
above apply to the full run only.

What this changes, and what it does not:

- **Holds:** the threshold at which clotting starts (it falls by about 2% when the cells are
  halved once and by about half as much again when they are halved a second time, so it is
  settling, a few percent below its value on the usual grid), and with it the rule, the fit to
  Shen et al., the comparison with the published model, the vessel array and the necrosis
  numbers. The abstract rests on these.
- **Does not hold:** "an active patch stays on up to 61 s^-1" (step 2). With cells half as long
  it is between 40 and 45 s^-1. The abstract's Figure 1 no longer shows the "already on" curve,
  and `scripts\abstract_figure.jl` no longer draws it unless asked.
- **Does not hold:** "once clotting has started, thrombin is above the initiation level across
  the whole vessel, except close to the threshold" (step 3, section 5.7). That stands only up to
  about 30 s^-1. The sentence was taken out of the abstract.
- The notes of steps 2 and 3 carry a dated correction where this applies. The cause and the
  repair that is owed (a second-order advection scheme, or finer cells on the patch) are in
  `refs\step4_notes.md`, section 5.2.

---

## Looking at results: where the pictures are

Every script writes its pictures into `figures\` and its tables into `results\`. Pictures are
`.svg` files (and four `.html` pages); open them with `start`, which uses your browser:

| Step | Command that makes them | Pictures to open |
|---|---|---|
| 1, clotting chemistry | `scripts\step1.jl` | `step1_tf_titration.svg`, `step1_inhibitors.svg` |
| 2, clotting under flow | `scripts\step2.jl` | `step2_switch_curve.svg`, `step2_switch_shear.svg` |
| 3, oxygen | `scripts\step3.jl` | `step3_map_open.svg`, `step3_map_closed.svg`, `step3_krogh.svg`, `step3_spacing.svg` |
| 3, the chain | `scripts\necrosis_chain.jl` | `step3_chain_rule.svg`, `step3_chain_map.svg` |
| 3, the vessel array | `scripts\rule_in_array.jl`, then `scripts\array_figure.jl` | `step3_array_map.svg`, `step3_array_share.svg`, `abstract_panel_C.svg` |
| 3, the vessel array, for the poster | `scripts\poster_figures.jl` (reads `expected\` and `refs\`; no run needed) | `poster_necrosis.svg`, `poster_necrosis_rat.svg`, `poster_necrosis_both.svg`, `poster_distances.svg`, `poster_lookup.svg` |
| 3, slices of tissue with the distances of glioblastoma | `scripts\rule_in_layout.jl` | `step3_layout_map_open.svg`, `step3_layout_map_150.svg`, `step3_layout_map_350.svg`, `step3_layout_share.svg`, `step3_layout_curve.svg` |
| 4, fibrin gel | `scripts\step4.jl` | `step4_clot.html` (plays the run), `step4_closed.svg`, `step4_flow.svg` |
| 4, one vessel of your own | `scripts\clot_try.jl 350 30 300` | `clot_try.html` (plays the run), `clot_try.svg` |
| 5, cells | `scripts\step5.jl` | `step5_cells.html` (plays the run), `step5_dead.svg`, `step5_cells_day10.svg`, `step5_cells_day10_C.svg`, `step5_lowoxygen_day1.svg` |
| 5, an array of your own | `scripts\cells_try.jl` | `cells_try.html` (plays the run), `cells_try_start.svg`, `cells_try_end.svg` |
| 6, the loop | `scripts\step6.jl` | `step6_map_first.svg`, `step6_map_end.svg`, `step6_gain.svg`, `step6_gain_reach200.svg`, `step6_tipping_own.svg`, `step6_tipping_reach200.svg` |
| 6, one array of your own | `scripts\loop_try.jl` | `loop_try_first.svg`, `loop_try_end.svg` |
| 7, the network | `scripts\step7.jl` | `step7_map_alone.svg`, `step7_map_network.svg`, `step7_blocked.svg`, `step7_flow.svg` |
| 7, one case of your own | `scripts\network_try.jl` | `network_try.svg` |
| APS 2027 | `scripts\aps_figures.jl` (after the `aps_*.jl` runs) | `aps_figure.svg` (the abstract's figure), `aps_panel_a.svg` to `aps_panel_d.svg` (for a poster) |

For example:

```powershell
start figures\step3_array_map.svg
start figures\step4_clot.html
start figures\step5_cells.html
```

To open the whole folder and click through it: `start figures`. The tables are plain text and
CSV: `notepad results\step4.txt`, or open a `.csv` in Excel.

---

## What to paste back

1. The test summary (the last lines of setup Step 4)
2. The whole output of `scripts\step2.jl quick`
3. If you run the full step 2: the summary it prints at the end
4. For step 3: the whole output of `scripts\step3.jl` and of `scripts\necrosis_chain.jl`
5. For the array: the whole output of `scripts\rule_in_array.jl` (the 180 um run), whatever the
   `Compare-Object` lines print (nothing is the good answer), and the output of
   `scripts\array_figure.jl`, of `scripts\cross_check.jl` and of `scripts\lumen_reach.jl`
6. For step 4: the whole output of `scripts\step4.jl` and what its `Compare-Object` line prints;
   and, if you run it, the same for `scripts\grid_check.jl`
7. For step 5: the whole output of `scripts\step5.jl` and what its `Compare-Object` line prints;
   and, if you run them, the same for the two runs of `scripts\cells_in_array.jl`
8. For step 6: the whole output of `scripts\step6.jl` and what its `Compare-Object` line prints
9. For step 7: the whole output of `scripts\step7.jl` and what its `Compare-Object` line prints
10. For APS 2027: the last lines of each `aps_*.jl` run and what the `Compare-Object` loop prints

---

## Troubleshooting

**`julia` is not recognised.** Install or update with `juliaup update`. If juliaup itself
is missing, `winget install julia -s msstore`.

**A "Bad Image" dialog, or precompilation fails with a `.dll` error.** That is probably Windows
Smart App Control blocking Julia's compiled package cache. Delete the cache once, then add
`--pkgimages=no` to every `julia` command you run (here and in section 13 of the notes),
because the flag only applies to the command it is on (for example
`julia --pkgimages=no --project=. scripts\step2.jl quick`):

```powershell
Remove-Item -Recurse -Force "$env:USERPROFILE\.julia\compiled\v1.12" -ErrorAction SilentlyContinue
julia --pkgimages=no --project=. test\runtests.jl
```

Use the version number that matches your Julia (`v1.12`, `v1.13`, ...).

**`ERROR: ParseError` right after a shell command.** You typed a PowerShell command at the
`julia>` prompt. Type `exit()` first, then run it at `PS`.

**Julia code pasted at `PS` gives "is not recognized as the name of a cmdlet".** Opposite
mistake: start Julia first.

**`Package ... is required but does not seem to be installed`.** Run setup Step 3 again. If
it persists, delete `Manifest.toml` and re-run setup Step 3 (`Remove-Item Manifest.toml`).

**The prompt turns into `>>`.** PowerShell is waiting for more input. Press Ctrl+C and
retype the line.

**Figures look empty.** Open the `.svg` files in a browser (Chrome/Edge), not in an image
viewer.

---

## What the pieces are

| File | What it is |
|---|---|
| `src\network.jl` | A mass-action reaction network. Builds the stoichiometry matrix, the rate vector, and an analytic Jacobian. |
| `src\radau.jl` | A 3-stage Radau IIA stiff solver, order 5, written here so there is no dependency on DifferentialEquations.jl. Error control by step doubling. |
| `src\hockin_mann.jl` | The 34 species and 42 rate constants of Hockin-Mann 2002, plus the 9 conserved groups used as a correctness check. Verified against BIOMD0000000335 (setup Step 6). |
| `src\sbml.jl` | A small SBML reader for BioModels files, and the table comparison used in setup Step 6. |
| `src\svg.jl` | Writes SVG line plots directly, so no plotting package is needed. |
| `src\fmt.jl` | Number formatting using Base only, standing in for Printf. |
| `src\transport.jl` | Research step 2 transport: flow down a vessel, finite volumes, verified against exact solutions and an exact mass budget. |
| `src\surface.jl` | The research step 2 model: thrombin under flow over a TF patch, with a switch anchored to the patch surface. |
| `src\reduced.jl` | The comparison model: the switch dissolved in the plasma. |
| `src\oxygen.jl` | The research step 3 model: oxygen around vessels in a slice of tissue, the hypoxic and necrotic labels, Krogh's formula and a one-dimensional solver for checking, a regular vessel array, and the rule that lets research step 2 close a vessel. |
| `src\svgfield.jl` | Writes a map of a quantity on a grid as SVG (the oxygen maps). |
| `src\fibrin.jl` | The research step 4 model: thrombin, fibrinogen and fibrin in a channel, a fibrin gel that grows from the walls, and the flow around it at fixed flow rate or fixed pressure drop. |
| `src\clotview.jl` | Pictures of a step 4 run: a still of the channel (SVG) and a page that plays the run back (HTML). |
| `src\cells.jl` | The research step 5 model: cells in a well-oxygenated state, cells in a low-oxygen state and dead material on the oxygen map of step 3; they switch, move, grow and die, and the oxygen field follows them. |
| `src\cellview.jl` | Pictures of a step 5 run: a map of the living cells with the dead area (SVG) and a page that plays the run back (HTML). |
| `src\loop.jl` | The research step 6 model: the tissue each vessel "sees", the share of it that is short of oxygen, the tissue-factor length that follows, and the loop of clots and low oxygen run to its end, with or without the cells of step 5. |
| `src\vesselnet.jl` | The research step 7 model: a network of vessel segments, the flow and the wall shear rate in each, clots that change the flow until nothing clots, a honeycomb to try it on, and the network laid on the tissue of step 3. |
| `src\stats.jl` | Statistics for runs repeated over random draws, with the standard library only: summaries, a percentile bootstrap interval, a bootstrap interval for the difference of two means, paired comparisons with a sign-flip p, the Wilson interval for a share, and Holm's adjustment. Its own random generator, so every interval reproduces on any machine. |
| `src\vesselnet3d.jl` | Networks in three dimensions: a lattice with three segments at every junction, and the diamond lattice (four); the segments that are scored; whether a network still has a way through; the share of segments taken out at random when the last way goes. |
| `src\bignet.jl` | Flow in networks of up to a million segments (conjugate gradients on a sparse matrix, with a check of the true residual), and the share of the tissue farther than a vessel's oxygen reach from every perfused segment. |
| `src\necrosis.jl` | The fast rules for the tissue without oxygen: the exact distance to the nearest perfused vessel, the coarse oxygen grid, the one number each takes from a single vessel, and the cords fed from their surface. |
| `src\oxygen3d.jl` | The oxygen equations of step 3 on a three-dimensional grid (the coarse grid at tumour scale), with the segments of a network drawn into it. |
| `scripts\step1.jl` | Research step 1: the clotting core. |
| `scripts\check_sbml.jl` | Setup Step 6: verifies the table against the published model. |
| `scripts\step2.jl` | Research step 2 checks and figures. |
| `scripts\calibrate_step2.jl` | Prints a refitted value of the one fitted parameter of research step 2 for a target shear; copy it into `src\surface.jl` to use it (notes, section 4). |
| `scripts\validate_step2.jl` | The research step 2 validation battery (parts a-j). |
| `scripts\compare_dissolved_switch.jl` | Scans the comparison model. |
| `scripts\strip_vs_disc.jl` | Strip versus disc patch without flow (a geometry estimate). |
| `scripts\abstract_figure.jl` | Two compact figure panels for a one-page abstract, drawn from the CSV files of the full research step 2 run. |
| `scripts\verify_components.jl` | Component checks: the rate table against BioModels, thrombin curves against an independent implementation, conservation, and the flow solver against Leveque's solution. |
| `scripts\step3.jl` | Research step 3: checks of the oxygen solver, the vessel array, and one vessel closed by hand. |
| `scripts\necrosis_chain.jl` | The chain: research step 2 decides whether a vessel clots, research step 3 computes the oxygen and the necrotic core. |
| `scripts\rule_in_array.jl` | The rule applied to every vessel of an array, each with its own shear rate; the necrosis that follows, by TF length, by share of vessels clotted and by number of clotted neighbours. |
| `scripts\array_figure.jl` | One figure panel from the array runs: necrosis against the share of vessels clotted, one curve per vessel spacing. |
| `scripts\poster_figures.jl` | The poster's version of that panel, drawn from the saved outputs in `expected\` and from the saved runs of `rule_in_layout.jl`: five spacings, both sets of oxygen values, the clot counts of glioblastoma marked. With it a second figure: three vessel distances measured in glioblastoma tissue beside those of the regular arrays and of the random layouts. And a third: the same runs as a table of necrosis by blood volume and by the share of vessels clotted, for a digital twin to look up. `refs\poster_working\check_figures.py` checks the drawings against the tables. |
| `scripts\rule_in_layout.jl` | The rule applied to every vessel of slices of tissue that have the distances measured in glioblastoma sections (vessels at random around vessel-free gaps); the necrosis and the hypoxia that follow, by TF length and by distance from a vessel. |
| `scripts\time_rule.jl` | Times one simulated clotting decision against the rule. |
| `scripts\cross_check.jl` | The model's thresholds at 100, 200 and 300 um beside a published model of the same experiment and the numbers reported for the experiment. |
| `scripts\lumen_reach.jl` | Once coagulation has started: how far across the vessel thrombin exceeds the initiation level, in a 20 um channel and in the 200 um channel of the experiment. |
| `scripts\step4.jl` | Research step 4: where plasma passes the fibrin gel point, how much of the patch the switch turns on, whether the gel closes the vessel, what that depends on, and the pictures. |
| `scripts\grid_check.jl` | What depends on the size of the grid's cells: the threshold (holds), the hysteresis and how much of a started patch is on (do not). |
| `scripts\fibrin_flux.jl` | The fibrin part alone with a fixed thrombin release, as in a membrane flow experiment. |
| `scripts\fibrin_experiment.jl` | The fibrin part against the twelve conditions of a published membrane flow experiment, read by a rule written down before the run. |
| `scripts\clot_try.jl` | One vessel of your choice (tissue-factor length, shear rate, vessel length) with the step 4 model, and its playback page. |
| `scripts\step5.jl` | Research step 5: checks of the cell solver, the published line between two vessels, how far from one working vessel cells survive, a cluster of blocked vessels followed for ten days, what the answer depends on, and the pictures. |
| `scripts\cells_in_array.jl` | The vessel arrays of step 3 with the same vessels blocked, run forward with the cell model: how much of the tissue labelled "necrotic" dies, and how fast. |
| `scripts\cells_try.jl` | An array of your choice (spacing, number of blocked vessels, days, oxygen use of low-oxygen cells) with the step 5 model, and its playback page. |
| `scripts\step6.jl` | Research step 6: checks of the pieces, the loop on the vessel arrays of step 3, a scan for a tipping point, what the answer depends on, the loop with the cells of step 5, and the pictures. |
| `scripts\loop_try.jl` | One array of your choice (spacing, tissue-factor length, gain, reach, draw) with the step 6 loop, and its two oxygen maps. |
| `scripts\step7.jl` | Research step 7: checks of the flow solver, the rule of step 2 for other vessel widths, clots in a honeycomb network under three ways of driving the flow, what the answer depends on, the tissue that loses its oxygen, the way back of step 6, and the pictures. |
| `scripts\network_try.jl` | One case of your choice (tissue-factor length, what drives the flow, order of the clots, draw) on the step 7 network, with its oxygen map. |
| `scripts\aps_cascade.jl` | APS part A: the clot cascade in the honeycomb of step 7 with 600 draws of the widths, every comparison paired, the three sets of draws against each other, the size of the network, random cuts, the lower bracket of step 4, and TF lengths 1 um apart for the calibration against histology. |
| `scripts\aps_net3d.jl` | APS part B: the cascade in two and three dimensions, with three or four segments per junction, and random cuts on diamonds of growing size. |
| `scripts\aps_scale.jl` | APS part C: the twin's calculation from about a thousand to a million segments, timed on one processor core, with the anoxic tissue by distance and by the coarse grid in three dimensions. |
| `scripts\aps_necrosis.jl` | APS part D: the two fast rules against the detailed oxygen model on the vessel arrays and on the networks after the cascade, against the cells of step 5, and the oxygen physics against tumour histology; `measured` repeats the arrays and the networks with the oxygen values measured in tumours. |
| `scripts\aps_summary.jl` | Every number of the APS abstract computed again from the result files, and every criterion marked as met or not, with when it was written. |
| `scripts\aps_figures.jl` | The APS abstract's figure (three panels) and the four panels alone for a poster. |
| `expected\` | The output of the array runs, the chain, the cross-check, the lumen-reach script, step 4, the grid check, steps 5, 6 and 7 and the APS scripts where they were written, for comparison with yours. The fourteen array outputs with more draws, with the measured oxygen values or at 78 um were written on the Windows machine instead (26 to 28 December 2026). |
| `refs\step2_notes.md` | Research step 2: model, calibration, evidence, limitations, and the abstract-safe wording. |
| `refs\step2_review.md` | The independent review of research step 2 and the actions it asked for. It refers to the previous version of the notes and to runs on older code; its section numbers and values are superseded. |
| `refs\step2_targets.md` | The literature numbers research step 2 is judged against. |
| `refs\step3_notes.md` | Research step 3: model, parameters and their sources, checks, results, limitations, and what may be said. |
| `refs\step4_notes.md` | Research step 4 (first version): model, parameters and their sources, checks, results, what depends on the grid, limitations, the experiment that could test it, and where the project stands. |
| `refs\step5_notes.md` | Research step 5 (first version): the cell model and where it comes from, parameters, checks, results, limitations, the measurements that could decide, and what may be said. |
| `refs\step6_notes.md` | Research step 6 (first version): the loop from low oxygen back to tissue factor, what is assumed, results as scans over the unknowns, the loop with the cells of step 5, limitations, and what may be said. |
| `refs\step7_notes.md` | Research step 7 (first version): the network model, what is assumed, the rule of step 2 for other vessel widths, clots in a network against vessels counted one by one, limitations, and what may be said. |
| `refs\aps_notes.md` | APS 2027: the question, the criteria and what was known when they were written, the model, the checks, the results with their n and intervals, the independent checks, the limitations, and what may and may not be said. Read it before using a number. |
| `refs\aps_design.json` | The design the APS work followed, as saved before its runs (its file time is the record of when). |
| `refs\novelty_report.md` | The literature check on whether the closed loop is already published. Read this before writing an abstract: it changes the gap statement. Its abstract-ready wording describes the planned closed loop (Hockin-Mann kinetics coupled to a tumour-growth model), which is not built yet; for what research step 2 shows, `refs\step2_notes.md` section 12 takes precedence. |
