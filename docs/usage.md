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

```julia
using HemoOS

# Does a clot start? The one-line rule: the threshold shear rate (1/s)
# for a vessel exposing 350 um of tissue factor, in a 20 um channel.
switch_shear(350e-6)

# Flow through a honeycomb network, with the driving pressure chosen
# so the mean wall shear rate over the segments is 77 1/s.
hc  = honeycomb_network(8, 14; side = 200e-6).net
dp  = pressure_for_mean_shear(hc, 77.0; viscosity = 3.5e-3)
f   = network_flow(hc; dp = dp, viscosity = 3.5e-3)
f.flow, f.shear, f.pressure      # per segment, per segment, per node

# Let the clots spread: apply the rule, recompute the flow, repeat.
c = clot_cascade(hc, rule; L = 100e-6, dp = dp, viscosity = 3.5e-3)
c.blocked, c.rounds              # which segments went, how many rounds it took

# One harmonic of a pulse through the same network (the FEDSM work).
h = harmonic_flow(hc, 2pi * 1.2; compliance = 1e-13, inflow = 1e-12)
h.pressure, h.power              # complex amplitudes; time-averaged power lost
```

`docs/models.md` gives the full signatures, their units and what each returns. `src/HemoOS.jl` lists
every exported name in one place.

## The study scripts

Thirty-six scripts in `scripts/` produce the results. Each writes to `results/`, and most have a saved
copy of their output in `expected/` to compare against. **A rerun should match its saved output; a
difference is something to explain, not to accept.**

```
julia --project=. scripts/step3.jl                 # run one
diff results/step3_chain.txt expected/step3_chain.txt
```

Run times below are from a four-core machine. Scripts marked `-t auto` use threads: run them as
`julia -t auto --project=. scripts/<name>.jl`. Most have a `quick` mode that takes a few minutes.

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
| `rule_in_array.jl [spacing]` | **The rule applied to a vessel array; the CMBE necrosis numbers.** Run with 140, 180, 220, 240 | 10-40 min each | `expected/step3_array*.txt` |
| `array_figure.jl` | The CMBE figure panel C | seconds | — |

### The fibrin gel (step 4)

| Script | What it does | Time | Compare with |
| --- | --- | --- | --- |
| `step4.jl` | Whether the gel closes the vessel | 5-30 min | `expected/step4.txt` |
| `grid_check.jl [quick]` | Grid convergence for step 4 | 45-90 min (10-15 quick) | `expected/grid_check.txt` |
| `fibrin_flux.jl <args>` | One gel run with chosen inputs | minutes per run | — |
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

### The APS study (about two and a half hours in all)

Every one needs `results/step7_rule.csv` first, which `step7.jl` writes (its `quick` mode will do).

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
as in the example above. That gap closes with the next build.

## If something goes wrong

- **A test fails.** Paste the whole output. The suite names the section and the expression that failed.
- **A script's output differs from `expected/`.** Timing lines are expected to differ; anything else is
  a finding. The APS scripts say in their own output which lines are timings.
- **Julia offers to install a package.** Say no and check `Project.toml` has not been edited.
- **Windows "Bad Image" or a `.dll` error** when starting Julia: delete the compiled cache under
  `%USERPROFILE%\.julia\compiled\<version>` once, and add `--pkgimages=no` to every `julia` command.

## Known gaps in the run guide

Found while compiling this page, and worth fixing in `RUN_ON_YOUR_MACHINE.md`:

- Its folder tree and "what the pieces are" table predate the APS and FEDSM work: `necrosis.jl`,
  `vesselnet3d.jl`, `bignet.jl`, `oxygen3d.jl`, `o2transport.jl`, `stats.jl` and `pulsatile.jl` are
  missing from the `src/` list, and the nine `aps_*.jl` scripts from the `scripts/` list.
- The run time it gives for `step4.jl` (5 to 15 minutes) disagrees with that script's own header
  (10 to 30 minutes).
- The file counts it quotes were stale and have been corrected to 25 and 36.
