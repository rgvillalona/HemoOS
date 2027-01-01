# Using HemoOS

Everything here was checked against the source and `RUN_ON_YOUR_MACHINE.md`, which is the long-form
guide written for a Windows machine. This page is the short form and uses forward slashes; on Windows
PowerShell write `test\runtests.jl` instead of `test/runtests.jl`.

## What you need

**Julia 1.10 or newer. Nothing else.** The package uses one standard-library module, LinearAlgebra.
Nothing is downloaded from the package registry: the number formatting is written against Base rather
than Printf, and the test suite has its own harness rather than the Test standard library.

`Project.toml` records the policy: the approved dependency set is LinearAlgebra, Statistics and Random,
all standard library. Anything outside that set is a decision to be made deliberately, not a convenience.

## Setting up

```
cd /path/to/HemoOS
julia --version                                            # 1.10 or newer
julia --project=. -e "using Pkg; Pkg.resolve(); Pkg.status()"
```

The status list should show `HemoOS v0.1.0` and LinearAlgebra, with no downloads. **If Julia offers to
install a package, something is wrong — say no.**

## Running the tests

```
julia --project=. test/runtests.jl
```

Expected last lines:

```
passed: 724   failed: 0   total: 724
all tests passed
```

It takes about two and a half minutes and exits with status 1 if anything fails, so it can be used in a
check script. What it covers is listed in `docs/verification.md`.

## Using it from Julia

This block was run as written; the printed values below are what it produced.

```julia
using HemoOS

# A network, and the flow through it. The driving pressure is chosen so the
# mean wall shear rate over the segments is 77 1/s.
hc = honeycomb_network(8, 14; side = 200e-6).net      # 167 segments
dp = pressure_for_mean_shear(hc, 77.0; viscosity = 3.5e-3)   # 207.0 Pa
f  = network_flow(hc; dp = dp, viscosity = 3.5e-3)
f.flow, f.shear, f.pressure       # per segment, per segment, per node

# Let the clots spread: apply the rule, recompute the flow, repeat.
# `threshold(L, d)` is the step 2 rule. The calibrated version is read from
# results/step7_rule.csv with `rule_from_table`; this stand-in is the rule's
# coefficient for a 20 um vessel, about 0.18 1/s per um of tissue factor.
rule(L, d) = 0.18 * L * 1e6

c = clot_cascade(hc, rule; L = 350e-6, dp = dp, viscosity = 3.5e-3)
count(c.blocked), c.rounds        # 167 of 167, in 8 rounds

# The same thing at a fixed total flow, clots taken one at a time:
c2 = clot_cascade(hc, rule; L = 350e-6, dp = dp, viscosity = 3.5e-3,
                  upstream_share = 1.0, order = :one_by_one)
count(c2.blocked)                 # 50 of 167

# One harmonic of a pulse through the same network (the FEDSM work).
h = harmonic_flow(hc, 2pi * 1.2; compliance = 1e-13, inflow = 1e-12)
h.pressure, h.power               # complex amplitudes; time-averaged power lost
```

The contrast in the middle is the APS result in miniature: under a fixed pressure difference the
cascade takes the whole network, while at a fixed total flow it takes under a third of it. (These
numbers use the simplified rule above, not the calibrated table, so they are an illustration, not
the published figures.)

To get the rule itself rather than a stand-in, `switch_shear(p, patch_len; H = 20e-6)` solves for the
threshold shear rate, where `p` is a `SurfaceClotting()`. Note the default channel height is 200 µm,
Shen's experimental geometry, so a microvessel needs `H` given explicitly.

`docs/models.md` gives the full signatures, their units and what each returns. `src/HemoOS.jl` lists
every exported name in one place.

## The study scripts

Thirty-seven scripts in `scripts/` produce the results. Most write to `results/` (eight only print, or
write figures), and **18 of the 37 have a saved copy of their output in `expected/`** — every script
behind a published number does. **A rerun should match its saved output; a difference is something to
explain, not to accept.**

```
julia --project=. scripts/step3.jl                 # run one
diff results/step3_chain.txt expected/step3_chain.txt
```

Run times below are from a four-core machine, and several differ from the figure in the script's own
header; where they disagree the run guide's value is given here. Nine scripts use threads and should
be run as `julia -t auto --project=. scripts/<name>.jl`: `step5`, `step6`, `step7`, and every
`aps_*` script except `aps_scale` (which asks for a single core). Fourteen accept a `quick` argument
that takes a few minutes, including all nine APS scripts.

### The clotting chemistry and the rule (steps 1 and 2)

| Script | What it does | Time | Compare with |
| --- | --- | --- | --- |
| `step1.jl` | The coagulation core: thrombin against tissue factor and inhibitors | not stated | — |
| `check_sbml.jl refs/BIOMD0000000335_url.xml` | Checks the rate constants against the published BioModels file; expects `43 of 43` | not stated | — |
| `step2.jl quick` / `step2.jl` | The switch under flow: the jump, hysteresis, the shear threshold | 1-2 min / 15-20 min | — |
| `calibrate_step2.jl [target]` | Refits the one fitted parameter and prints the new value | not stated | — |
| `validate_step2.jl <a..j>` | Ten separate validation runs | 1-25 min each | — |
| `compare_dissolved_switch.jl` | The wall-anchored switch against the dissolved comparison model | not stated | — |
| `strip_vs_disc.jl` | Strip against disc geometry | not stated | — |
| `cross_check.jl` | **The threshold against patch length, beside published numbers** | 5-15 min | `expected/step2_cross_check.txt` |
| `lumen_reach.jl` | How far into the lumen the switch reaches | 5-10 min | `expected/step2_lumen_reach.txt` |
| `time_rule.jl` | How long the rule takes to decide | under a min | — |
| `verify_components.jl` | Cross-checks of the solver pieces | ~2 min | — |
| `abstract_figure.jl` | The CMBE figure panels A and B | seconds | — |

### Oxygen, arrays and necrosis (step 3)

| Script | What it does | Time | Compare with |
| --- | --- | --- | --- |
| `step3.jl` | The oxygen solver and its checks (Krogh, conservation) | ~1 min | — |
| `necrosis_chain.jl` | From a clot decision to an oxygen map | 3-5 min | `expected/step3_chain.txt` |
| `rule_in_array.jl [spacing] [spread] [draws] [oxygen]` | **The rule applied to a vessel array; the CMBE necrosis numbers.** Run with 140, 180, 220, 240. For the corrected rows add `0.7 160` (at 140) or `0.7 88` for more draws, and `0.7 16 measured` for the oxygen values measured in a rat tumour; `measured` after the larger draw counts, and the spacing `78` with `0.7 160` or `0.7 16 measured`, have saved outputs too | 10-25 min each with 16 draws; about an hour with more | `expected/step3_array*.txt` |
| `array_figure.jl` | The CMBE figure panel C | seconds | — |
| `poster_figures.jl [forecast]` | The CMBE poster figures, drawn from the saved outputs with nothing computed: necrosis against the share of vessels clotted, for five vessel spacings and both sets of oxygen values; three vessel distances measured in glioblastoma tissue beside those of the regular arrays and of random vessel layouts; and the same runs as a table of necrosis by blood volume and by the share of vessels clotted, for a digital twin to look up. `refs/poster_working/check_figures.py` reads the drawings back and sets them beside the tables | seconds | — |
| `rule_in_network3d.jl <network.dat> [oxygen] [cell size] [quick] [median=<1/s>]` | The rule applied to every vessel of a mapped tumor network in three dimensions, and the oxygen around it. The network file is not in the repository; the head of the script says where it comes from. `refs/network3d_prediction.md` says what the four runs were expected to print and `refs/network3d_results.md` what they printed. With `median=77` the flows are taken at one level, the one that puts the median wall shear rate of the vessels at 77 1/s; `refs/network3d_median_prediction.md` says what those four runs were expected to print and `refs/network3d_median_results.md` what they printed | not timed as a whole; the oxygen solves took 12 to 99 min a run with `-t 4` on the second machine, the longest beside a second copy of itself, and 23 to 66 min a run with `median=77` | `refs/network3d_working/runs/*.txt` and `refs/network3d_median_working/runs/*.txt`, with `test/regress.jl compare` |
| `rule_in_layout.jl [oxygen] [layouts] [quick or layouts]` | The rule applied to every vessel of slices of tissue that have the distances measured in glioblastoma sections: vessels at random around vessel-free gaps, and the oxygen around them. `refs/layout_prediction.md` says what the two runs were expected to print and was committed before they were made; `refs/layout_results.md` sets the first output of each beside it. With `layouts` as the third word it prints the layouts and stops | about 15 min and 11 min with `-t 4`, estimated before the runs | — |

### The fibrin gel (step 4)

| Script | What it does | Time | Compare with |
| --- | --- | --- | --- |
| `step4.jl` | Whether the gel closes the vessel | 5-30 min | `expected/step4.txt` |
| `grid_check.jl [quick]` | Grid convergence for step 4 | 45-90 min (10-15 quick) | `expected/grid_check.txt` |
| `fibrin_flux.jl <args>` | One gel run with chosen inputs | minutes per run | — |
| `fibrin_experiment.jl [selftest] [slower=10]` | The fibrin part against the 12 conditions of a published flow experiment (`refs/fibrin_experiment_prediction.md`; the first run is in `refs/fibrin_experiment_results.md`). With `slower=10`: the same with fibrin forming ten times more slowly, a calibration (`refs/fibrin_slower_prediction.md`; that run is in `refs/fibrin_slower_results.md`) | about 45 min on four cores (10-15 with `slower=10`) | `refs/fibrin_experiment_working/runs/fibrin_experiment.txt` (with `slower=10`: `fibrin_experiment_slower10.txt` beside it, which is `slower10_expected.txt` one folder up, byte for byte) |
| `clot_try.jl <args>` | One clot run, with pictures | seconds to 2 min | — |

### Cells and the feedback loop (steps 5 and 6)

| Script | What it does | Time | Compare with |
| --- | --- | --- | --- |
| `step5.jl [quick]` | Cells living and dying on the oxygen map | 10-25 min (~2 quick) | `expected/step5.txt` |
| `cells_in_array.jl [spacing]` | Cells in the vessel array | 10-60 min | `expected/step5_array*.txt` |
| `cells_try.jl <args>` | One cell run | 0.5-2 min | — |
| `step6.jl [quick\|rule]` | Low oxygen raises tissue factor: the loop closes | ~40 min (minutes quick) | `expected/step6.txt` |
| `loop_try.jl <args>` | One loop run | seconds | — |

### Networks (step 7)

| Script | What it does | Time | Compare with |
| --- | --- | --- | --- |
| `step7.jl [quick\|rule]` | **Flow in a network and the first clot cascades** | ~20 min | `expected/step7.txt` |
| `network_try.jl <args>` | One network run | seconds | — |

### The APS study (about five hours in all)

All but `aps_summary.jl` and `aps_figures.jl` need `results/step7_rule.csv` first, which `step7.jl`
writes (its `quick` mode will do). Parts A to D are about two and a half hours; parts E and F
(`aps_flowo2`, `aps_flowo2_budget`, `aps_slab3d`) add about another two and a half.

| Script | What it does | Time | Compare with |
| --- | --- | --- | --- |
| `aps_cascade.jl` | **Clot spread in 600 networks: the headline result** | 4 min | `expected/aps_cascade.txt` |
| `aps_net3d.jl` | Two against three dimensions, 3 or 4 vessels per junction | 22 min | `expected/aps_net3d.txt` |
| `aps_scale.jl` | Up to a million segments (~1 GB memory, one core) | 41 min | `expected/aps_scale.txt` |
| `aps_necrosis.jl [measured]` | The fast rules against the full oxygen model | 41 / 39 min | `expected/aps_necrosis*.txt` |
| `aps_flowo2.jl` | Oxygen carried by the blood | 55 min | `expected/aps_flowo2.txt` |
| `aps_flowo2_budget.jl` | The oxygen budget and perfusion (needs `aps_flowo2.jl` first) | 16 min | `expected/aps_flowo2_budget.txt` |
| `aps_slab3d.jl` | The networks in a 3-D slab (~1.5 GB; writes only at the end, so a stopped run starts over) | 72 min | `expected/aps_slab3d.txt` |
| `aps_summary.jl` | **Rebuilds every number of the APS abstract from the result files** | seconds | `expected/aps_summary.txt` |
| `aps_figures.jl` | The APS figure panels | seconds | — |

### Not yet scripted

The pulsatile solver (`src/pulsatile.jl`, the FEDSM work) exports seven functions and is covered by 43
tests, but **has no study script and no section in the run guide yet**. It is used from Julia directly,
as in the example above. No script is scheduled for it in the current build plan.

## If something goes wrong

- **A test fails.** Paste the whole output. The suite names the section and the expression that failed.
- **A script's output differs from `expected/`.** Timing lines are expected to differ; anything else is
  a finding. `RUN_ON_YOUR_MACHINE.md` says for each script which lines differ only in timings.
- **Julia offers to install a package.** Say no and check `Project.toml` has not been edited.
- **Windows "Bad Image" or a `.dll` error** when starting Julia: delete the compiled cache under
  `%USERPROFILE%\.julia\compiled\<version>` once, and add `--pkgimages=no` to every `julia` command.

## Known gaps in the run guide

Found while compiling this page, and worth fixing in `RUN_ON_YOUR_MACHINE.md`:

- **Its folder tree predates the APS and FEDSM work**: `necrosis.jl`, `vesselnet3d.jl`, `bignet.jl`,
  `oxygen3d.jl`, `o2transport.jl`, `stats.jl` and `pulsatile.jl` are missing from its `src/` list, and
  all nine `aps_*.jl` scripts from its `scripts/` list.
- **Its "what the pieces are" table** is nearer complete: only `o2transport.jl`, `pulsatile.jl`,
  `aps_flowo2.jl`, `aps_flowo2_budget.jl` and `aps_slab3d.jl` are missing from it.
- **Six run times disagree with the scripts' own headers**: `step4` (guide 5-15 min, header 10-30),
  `aps_net3d` (22 vs 5-10), `aps_scale` (41 min vs about an hour), `aps_necrosis` (41 min vs about an
  hour), `aps_flowo2` (55 min vs about an hour), `aps_flowo2_budget` (16 vs about 30). The tables
  above use the guide's figures.
- **The test suite takes about 2.5 minutes**, not the 5 the guide quotes.
- The file counts it quoted were stale and have been corrected to 25 and 36.
