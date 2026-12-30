# The source: what each file holds and how the pieces connect

25 files, 6,477 lines of Julia, standard library only (LinearAlgebra, Statistics, Random).
Nothing to install. Every file opens with a header in plain language saying what it models, what it
leaves out, and where its equations come from.

## The layers

```
  chemistry            Hockin-Mann coagulation  ->  radau.jl (stiff solver)  ->  sbml.jl (check vs BioModels)
      |
      v
  one vessel           transport.jl + surface.jl  ->  THE RULE: clotting starts below a shear rate
      |                 (reduced.jl is the comparison model; fibrin.jl asks whether the gel closes it)
      v
  many vessels         vesselnet.jl  ->  flow in a network, and the clot cascade when the rule is applied
      |                 vesselnet3d.jl (3-D lattices)   bignet.jl (up to 10^6 segments)
      v
  the tissue           oxygen.jl (the reference)  ->  necrosis.jl, oxygen3d.jl (fast rules)
      |                 o2transport.jl (oxygen carried by the blood)   cells.jl, loop.jl (cells, feedback)
      v
  the pulse            pulsatile.jl  ->  the same network, solved one cardiac harmonic at a time
```

## File by file

**Shared foundations**

| File | Lines | What it holds |
| --- | --- | --- |
| `HemoOS.jl` | 68 | The module: includes every file and exports the public names |
| `radau.jl` | 205 | Three-stage Radau IIA (order 5), written here; checked against exact solutions, an order test and the Robertson benchmark |
| `stats.jl` | 202 | Quantiles, bootstrap and paired bootstrap intervals, sign-flip tests, Wilson intervals, Holm adjustment |
| `fmt.jl` | 74 | Number formatting without Printf |
| `svg.jl`, `svgfield.jl` | 331 | Line plots and field maps written straight to SVG, so figures need no plotting package |
| `clotview.jl`, `cellview.jl` | 603 | Pictures and playback pages for the step 4 and step 5 runs |

**The chemistry, and the one-vessel rule (the CMBE side)**

| File | Lines | What it holds |
| --- | --- | --- |
| `network.jl` | 94 | `Reaction`, `ReactionNetwork`: rates, right-hand sides and an analytic Jacobian |
| `hockin_mann.jl` | 148 | The Hockin-Mann (2002) coagulation model: species, rate constants, plasma concentrations |
| `sbml.jl` | 363 | A minimal SBML level 2 reader, so the chemistry can be compared with the BioModels file in `refs/` |
| `transport.jl` | 165 | Species carried by Poiseuille flow in a straight vessel, with diffusion |
| `surface.jl` | 217 | Thrombin released by a tissue-factor patch, with feedback at the wall. **`switch_shear` and `static_switch_length` are the rule** |
| `reduced.jl` | 114 | The comparison model: the same switch dissolved in the plasma instead of anchored to the wall |
| `fibrin.jl` | 510 | Step 4: from clotting onset to a fibrin gel, and whether the gel closes the vessel |

**The tissue**

| File | Lines | What it holds |
| --- | --- | --- |
| `oxygen.jl` | 385 | **The reference model**: steady diffusion with Michaelis-Menten consumption on a fine grid, vessels as discs; Krogh's cylinder for calibration |
| `necrosis.jl` | 314 | The two fast rules: the distance transform, and the same equations on a 20-um grid, each with one calibrated parameter |
| `oxygen3d.jl` | 165 | The coarse grid in three dimensions, for tissue around a 3-D network |
| `o2transport.jl` | 521 | Oxygen carried by the blood: the saturation curve, the march along each segment, and the coupled solve where the blood sets each wall value |
| `cells.jl` | 428 | Step 5: cells that live, divide, move and die on the oxygen map |
| `loop.jl` | 231 | Step 6: low oxygen raises tissue factor, closing the loop back to the rule |

**The networks (the APS side)**

| File | Lines | What it holds |
| --- | --- | --- |
| `vesselnet.jl` | 541 | **The hub.** `VesselNetwork`, `network_flow` (direct solve), `pressure_for_mean_shear`, `clot_cascade` (the two drives), the honeycomb generator, layouts and `network_oxygen` |
| `vesselnet3d.jl` | 202 | 3-D lattices: `chain_lattice_network` (3 vessels per junction), `diamond_network` (4), and whether a way through survives |
| `bignet.jl` | 266 | `network_flow_cg`: the same equations by preconditioned conjugate gradients, to 10^6 segments; `anoxic_share_3d` |

**The pulse (the FEDSM side, build 1)**

| File | Lines | What it holds |
| --- | --- | --- |
| `pulsatile.jl` | 330 | `womersley_impedance` (series below alpha 4, continued fraction above), `line_admittance` (the exact two-port of a compliant line), `harmonic_flow` (one cardiac harmonic through a network with loops), and the wall-compliance helpers |

## How they fit together

- **`vesselnet.jl` is the centre.** The APS cascades, the 3-D lattices, the large-network solver and the
  oxygen work all run on its `VesselNetwork` and `network_flow`.
- **The rule connects the sides.** `surface.jl` produces the shear-rate threshold; `clot_cascade` asks it
  of every segment, recomputes the flow, and asks again.
- **The fast rules exist to be checked.** `necrosis.jl` and `oxygen3d.jl` are only worth using because
  they were measured against `oxygen.jl` on hundreds of cases, with tolerances fixed beforehand.
- **`pulsatile.jl` generalizes the flow solver.** At zero frequency its network equations are exactly
  `network_flow`'s, and a test checks that. Both now take one viscosity per segment, which the pulsatile
  work needs for a diameter-dependent law.

## Around the source

| Folder | What is in it |
| --- | --- |
| `test/runtests.jl` | 724 tests in one file, with a small harness instead of the Test standard library. Exits non-zero on any failure |
| `scripts/` | 39 study scripts, one per result: `step1.jl` to `step7.jl`, the `aps_*.jl` set, the figure scripts, the cross-checks, `rule_in_network3d.jl` and `rule_in_layout.jl` |
| `expected/` | The saved output of each script. A rerun should match byte for byte |
| `refs/` | The notes for each step, the submission records, and the BioModels file |
| `results/`, `figures/` | Written by the scripts; not tracked by git |
| `RUN_ON_YOUR_MACHINE.md` | Every command, its run time, and what to compare against |

## Rules this code follows

- **Standard library only.** The approved set is LinearAlgebra, Statistics and Random, stated in
  `Project.toml`. Nothing else is to be added without a decision.
- **Every solver is checked against something outside itself**: an exact solution, a separately written
  solver, or a published value. The notes record what each check found.
- **Scripts write to `results/` and are compared with `expected/`.** A changed number has to be explained,
  not accepted.
- **Headers say what is left out.** Red cells, platelets, vessel growth and time-dependence are absent in
  most of the model, and each file says so where it matters.
