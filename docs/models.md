# The models: equations, parameters and sources

Every model in HemoOS, with the equations as the source files give them, every physical parameter with
its value and where it came from, and the functions you call to use it.

**Provenance marks.** Each parameter carries one:

| Mark | Meaning |
| --- | --- |
| **FITTED** | Chosen so the model reproduces a measurement. **There is exactly one in the whole package.** |
| **CITED** | Taken from a published paper, named with it |
| **DERIVED** | Computed from cited values (a unit conversion, a ratio) |
| **ASSUMED** | Chosen by us. Where a result depends on one, it is swept rather than trusted |

Where a file does not state a value's source, this page says so rather than guessing. The finest
detail lives in the source headers and in `refs/step*_notes.md`; this page is the reference, not a
replacement for reading them.

---

## 1. The coagulation chemistry (`src/network.jl`, `src/hockin_mann.jl`, `src/sbml.jl`)

**What it computes.** The Hockin-Mann tissue-factor-initiated coagulation cascade as a mass-action
network: **34 species and 43 reaction entries using 42 distinct rate constants.** `network.jl` is the
chemistry-agnostic machinery (stoichiometry, rates, an analytic Jacobian); `hockin_mann.jl` holds the
table, the plasma concentrations and the conserved groups; `sbml.jl` reads the published model file so
the table can be checked against it.

**Equations.**

```
dc/dt = S·v(c),     v_j = k_j · prod_i c_i^(R_ij)
```

`c` concentrations, `S` the stoichiometry matrix, `v_j` the rate of reaction `j`, `k_j` its constant
(M⁻¹s⁻¹ for two reactants, s⁻¹ for one), `R_ij` the order of species `i` in reaction `j`.

Thrombin is reported as Hockin et al. plot it: **`IIa + 1.2·mIIa`**.

**How the table is checked.** Two independent guards:

1. **Conserved groups.** Each group's total must not drift. The file's own comment: a table error
   usually breaks one of them.
2. **The published model.** `scripts/check_sbml.jl` compares every constant against the BioModels
   file `BIOMD0000000335`, and expects `agree (within 1%): 43 of 43`. The source file explicitly defers
   authority to that comparison rather than claiming the transcription is right. That posture is more
   necessary than it sounds: the file's header records that the table was written down **from the paper
   as remembered**, not transcribed from the page. The SBML comparison is what makes it trustworthy.

**Solver.** Three-stage Radau IIA (order 5), written in the package, with relative tolerance 1e-8 and
absolute 1e-18 by default.

**Left out.** Platelets, flow (this full network is never run under flow), and any spatial extent.

---

## 2. When clotting starts under flow — the rule (`src/transport.jl`, `src/surface.jl`, `src/reduced.jl`)

**What it computes.** The question the whole project turns on: a patch of vessel wall exposes tissue
factor, blood flows past it, and thrombin is both produced at the patch and swept away. Does a clot
start? The answer is a **threshold shear rate** for a given patch length, which is the rule everything
downstream uses.

**Equations.** Transport in a plane channel with Poiseuille flow `u(y) = shear·y·(1 - y/H)`:

```
dA/dt + u(y)·dA/dx = D(A_xx + A_yy) - kinh·A              in the plasma
-D·dA/dy|wall = J(A_wall) = J_tf + J_amp·A_wall^n / (K^n + A_wall^n)   on the patch
```

`A` is thrombin (nM), `kinh` its clearance by antithrombin, and `J` the production at the wall: a basal
tissue-factor term plus a **cooperative amplification that switches on once wall thrombin approaches
`K`**. The wall value is reconstructed from the first cell to second-order accuracy.

Numerically, advection and streamwise diffusion are explicit and cross-stream diffusion implicit (a
tridiagonal solve per column), because the concentration boundary layer at the wall is thin — about
9-29 µm for the conditions of interest, which a 2 µm grid resolves. The Lévêque thickness
`(9·D·x/shear)^(1/3)` is in the code for exactly that check.

**Parameters** (`SurfaceClotting`; concentrations nM, lengths m, time s):

| Name | Value | Unit | Source | Mark |
| --- | --- | --- | --- | --- |
| `D` | 6.47e-11 | m²/s | Thrombin diffusivity. Taken from a 2025 preprint's table, which itself gives **an estimate from molecular mass, not a measurement** | CITED, with that caveat |
| `kinh` | 0.02414 | 1/s | `k41 × [ATIII]` = 7.1e3 M⁻¹s⁻¹ × 3.4e-6 M, both from the verified Hockin-Mann table | DERIVED |
| `J_tf` | **5.434e-7** | nM·m/s | **The one fitted parameter in HemoOS.** Calibrated so a 200 µm patch switches at 28 /s | **FITTED** |
| `J_amp` | 1.0e-4 | nM·m/s | Chosen to keep the switch resolvable on a 2 µm grid | ASSUMED |
| `K` | 2.0 | nM | The thrombin level the Mann group equates with clot time (Danforth 2012). A readout convention, not a kinetic constant | ASSUMED |
| `n` | 2.0 | — | The smallest whole-number Hill exponent that can give a fold; with `n = 1` there is no jump | ASSUMED |

The header says it plainly: **the surface switch is phenomenological.** `J_tf`, `J_amp`, `K` and `n`
are not taken from the kinetics.

**Why there is a threshold at all.** With `n = 2` the patch can have two steady states at the same
shear rate, off and on. Below a critical shear the off state disappears and clean plasma switches on —
a fold. A patch already on stays on up to a higher washout shear, so the model has hysteresis. With
`n = 1` there is one steady state and no jump.

**Is the wall-anchoring doing the work?** `reduced.jl` is the *earlier* step 2 model, kept for
comparison: a bistable cubic (Nagumo-type) reaction dissolved in the flowing plasma rather than
anchored to the wall. It is **not a controlled test of anchoring**, and the notes are explicit about
why: it differs in more than where the feedback sits — no antithrombin term, a patch source two to
four times larger, and a switch level of 25 nM against `K = 2` nM. Differences between the two models
therefore cannot be put down to anchoring alone. What the comparison does support is weaker and still
useful: a threshold and bistability do not *require* feedback anchored to the surface. Anchoring
remains an assumption of this model.

**Entry points.** `switch_shear(p, patch_len)` — the critical shear rate by geometric bisection, and
**the rule itself**; `static_switch_length(p)` — the shortest patch that switches on with no flow;
`switches_on`, `run_surface`, `surface_vessel`, `wall_flux`, `wall_value`, `inhibition_length`,
`max_flux_slope`, `KINH_ATIII`.

**Guards worth knowing.** `run_surface` refuses a grid too coarse for the switch (it checks that the
wall fixed-point iteration is a contraction) and refuses a patch that covers no cell. `switch_shear`
returns `NaN` with a note rather than a number when the bracket fails. `switches_on` warns when a run
hit its time window without reaching a steady state, because the answer then depends on how long you
watched.

**Left out.** One species only: the full coagulation network is not carried under flow. No platelets,
no red cells, no lag phase, and the channel is two-dimensional.

---

## 3. From a clot to a closed vessel (`src/fibrin.jl`)

**What it computes.** What happens after clotting starts. Thrombin converts fibrinogen to fibrin,
fibrin is carried and diffuses, and where it reaches the gel point next to a wall or next to existing
gel it becomes gel. Gel narrows the channel, the flow is recomputed, and the run reports when gel
first forms, when the gap is too narrow for a red cell, and when flow stops.

This matters because the array and network work **assumes clotting onset means blockage**. This file
is the test of that assumption, and it does not fully support it.

**Equations.** Three fields (thrombin nM, fibrinogen µM, fibrin µM) advected and diffusing, coupled by

```
rate = kcat · [thrombin] · F / (Km + F)
```

with the well-mixed gel time available in closed form: `Km·ln(F0/F) + (F0 - F) = kcat·[thrombin]·t`.

The gel grows **from the walls inward, column by column**; it does not spread sideways. Flow is
recomputed in the lubrication approximation, either at fixed flow rate (a syringe pump, as in the
experiments) or at fixed pressure drop (a vessel inside a network), and the stream function is built
so the discrete flow field is divergence-free in every cell.

**Parameters** (`FibrinModel`):

| Name | Value | Unit | Source | Mark |
| --- | --- | --- | --- | --- |
| `F0` | 8.8 | µM | Plasma fibrinogen (3 g/L at 340 kDa), from a textbook range of 2-4 g/L | ASSUMED |
| `kcat` | 84.0 | 1/s | Higgins, Lewis & Shafer 1983 (PMID 6409903), 84 ± 4 | CITED |
| `Km` | 7.2 | µM | Same source, 7.2 ± 0.9 | CITED |
| `theta` | 0.2 | — | The gel point: Weisel & Litvinov 2013 give 15-20% of fibrinogen incorporated; 20% chosen | CITED (the top of the quoted range) |
| `D_F`, `D_P` | 2.47e-11, 1.50e-11 | m²/s | Fibrinogen and pre-gel fibrin diffusivities, from the same preprint table as `D` above | CITED |

**What it found, and what was withdrawn.** With 350 µm of tissue factor and 250 µm of vessel beyond
the patch, the gel closes between **27% and 68%** of the vessels in which clotting starts — and the
range is strongly condition-dependent: 27-50% at 50 µm of vessel beyond the patch, 45-100% at 1000 µm.
Under plausible changes to its inputs the answer runs from none to all. Results that used the step 2
switch close to its threshold **depended on the grid and were withdrawn** before submission. **Set against a flow experiment the gel forms too easily**
(`refs/fibrin_experiment_results.md`). With fibrin ten times slower, as a calibration, it fits 11 of 12 conditions (`refs/fibrin_slower_results.md`).

**A provenance note from the step 4 notes, quoted because it applies to this whole section:** every
literature value used there was seen only in search-engine excerpts of the papers, not in the papers
themselves, unless stated otherwise.

---

## 4. Oxygen in tissue (`src/oxygen.jl`)

**What it computes.** The steady oxygen field in a slice of tissue around vessels: diffusion from
each open vessel, consumption by the cells between them, and the regions left hypoxic or anoxic. It
is the reference model that the fast rules are measured against.

**Equations**, as the header gives them:

```
K (P_xx + P_yy) = M(P)      in the tissue
P = P_blood                 inside every open vessel
no flux                     across the outer edge of the slice
```

- `P` — oxygen partial pressure (mmHg)
- `K = D·alpha` — Krogh diffusion coefficient, so `K·grad(P)` is an oxygen flux
- `M(P)` — consumption, either Michaelis-Menten `M0·P/(P + Pm)`, or zero order (`M = M0` where
  `P > 0`, held at zero where the supply runs out, which leaves an anoxic region)

Solved cell by cell on a square grid. A neighbouring cell counts once, **a supplying neighbour counts
twice**, because the vessel wall sits on the shared face, half a cell from the centre. For
Michaelis-Menten tissue each cell solves a quadratic for the positive root rather than iterating.

The file also carries Krogh's cylinder in closed form, used for calibration and tests:

```
P(r) = P_blood + (q/4)(r² - Rc²) - (q·Rt²/2)·ln(r/Rc),   q = M0/K
```

and `krogh_supply_radius`, the largest radius one vessel can keep supplied, the root of
`(R²/2)·ln(R/Rc) - (R² - Rc²)/4 = P_blood·K/M0`.

**Parameters** (`OxygenTissue`; pressures mmHg, lengths m, time s, amounts mol):

| Field | Default | Unit | Source | Mark |
| --- | --- | --- | --- | --- |
| `D` | 1.75e-9 | m²/s | Measured in rat tumour tissue at 37 °C (Grote, Süsskind & Vaupel 1977, PMID 563582) | CITED |
| `alpha` | 1.06e-3 | mol/(m³·mmHg) | `K/D` from the same paper, converted here | DERIVED |
| `M0` | 7.4e-3 | mol/(m³·s) (= 7.0 mmHg/s) | U251 glioma cells consume 1e-17 mol/cell/s (Martínez-González 2012, citing Griguer 2008); this value assumes **7.4e8 cells/cm³** | ASSUMED (the density) |
| `Pm` | 2.5 | mmHg (0 = zero order) | Martínez-González 2012, Table 1 | CITED |
| `P_blood` | 60.0 | mmHg | Martínez-González 2012, Table 1 | CITED |
| `P_hypoxia` | 7.0 | mmHg | Martínez-González 2012, Table 1 | CITED |
| `P_necrosis` | 0.7 | mmHg | Martínez-González 2012, Table 1 (anoxia level) | CITED |

A caveat recorded in the notes: the values taken from Martínez-González are **that model's choices**,
read from its Table 1; the papers it cites for them were not read.

`MicroVessel`: `radius` 10 µm (ASSUMED; human tumour vessels measured 31 ± 3 µm across by intravital
microscopy and 14 ± 1 µm by histology, Fisher 2016), `shear` 77 /s (CITED, Fisher 2016 human melanoma;
about half the vessels there carried no flow), `tf_length` (the input the clotting rule needs).

**The alternative "measured" set**, used throughout the APS work as a second parameter set:

| Quantity | Default | Measured in a rat tumour | Source |
| --- | --- | --- | --- |
| Oxygen at the vessel wall | 60 mmHg | **26 mmHg** | Dewhirst 1992, tumour periphery (12 ± 3 mmHg next to central vessels) |
| Consumption | 7.0 mmHg/s | **10.7 mmHg/s** (range 5.8-15.6) | Dewhirst 1994, converted here |

The notes state the consequence plainly: *the default 60 mmHg is two to five times what was measured
next to flowing tumour vessels.* This is why every oxygen result is reported for both sets.

**Entry points.** `oxygen_field(p, slice, vessels; tol)` returns the oxygen field with its
convergence record and a supply-and-demand budget; `tissue_state` is the separate function that turns
a field into the hypoxic and necrotic masks and their areas. Also `krogh_profile`, `krogh_supply_radius`, `radial_profile`, `hex_vessels`,
`coagulation_starts`, `apply_clot_rule`.

**Left out.** Time (it is a steady state), oxygen carried by the blood (added separately in
`o2transport.jl`), and any cell that is not a consumption term.

---

## 5. The fast rules for anoxic tissue (`src/necrosis.jl`, `src/oxygen3d.jl`)

**What they compute.** Two cheap stand-ins for the oxygen solver, for use when a twin has more tissue
than a fine grid can handle. Each has **one parameter, calibrated on a single vessel**:

- **The distance rule.** Tissue is anoxic beyond a fixed distance from the nearest perfused vessel.
  `calibrate_reach` sets that distance by running the **full two-dimensional solver** around a single
  vessel and measuring how far its oxygenated area reaches (about 145 µm with the default values,
  about 88 µm with the measured tumour set).
- **The coarse grid.** The same diffusion-consumption equations on cells of 20 µm instead of 2-4 µm,
  with the vessel's effective wall value adjusted by `calibrate_coarse` (about 61.4 mmHg where the
  true wall is 60). Its default target is the **one-dimensional radial solver's** oxygenated area,
  which is the setting the APS runs used; `from = :fine` matches the full solver instead.

Neither number is a **FITTED** parameter in the sense of the table at the top of this page: each is
set against another model in the package, not against a measurement.

`oxygen3d.jl` is the coarse grid in three dimensions, with `segment_cells` marking the **line of cells
a segment's axis passes through**, sampled every quarter cell — so an oblique segment can clip the
corner of a cell between samples and miss it.

**Why both exist.** They were built to be tested, not trusted: see `docs/verification.md`. The
distance rule failed every tolerance set in advance; the coarse grid passed all but one.

**Entry points.** `distance_map`, `distance_rule`, `beyond_reach`, `calibrate_reach`, `coarse_field`,
`calibrate_coarse`, `cord_profile`, `cord_rim`; `oxygen_field_3d`, `segment_cells`,
`calibrate_coarse_3d`; `anoxic_share_3d` (in `bignet.jl`) counts points farther than a given distance
from every perfused segment.

---

## 6. Oxygen carried by the blood (`src/o2transport.jl`)

**What it computes.** In the models above, every open vessel wall is held at the same pressure. Here
the blood carries a finite amount of oxygen, gives it up as it flows along each segment, and so each
wall gets **its own** value, which falls along the path. The tissue field and the blood are solved
together until they agree.

This matters because it removes an assumption that flatters the result: a network whose flow has been
cut by clots cannot keep supplying 60 mmHg at every wall.

**Entry points.** `BloodO2`, `o2_saturation`, `o2_content`, `o2_pressure`, `oxygen_field_walls`,
`blood_oxygen`, `flow_oxygen`.

**What the APS study found with it.** **After the clot cascade**, at the networks' own perfusion
(3.1 mL/100 mL/min), blood-borne oxygen **added 13.1 and 11.1 percentage points** of anoxic tissue
over fixed walls (tissue factor 100 µm at fixed pressure, and 150 µm at fixed flow). With every
segment open the excess is only 2.1 points, and at the perfusion measured in viable glioma by PET
(36.3 mL/100 mL/min, the clots kept) it falls to 2.1 and 1.7. The assumed inflow
is 60 mmHg; at a haematocrit of 0.20, the median measured in rat tumour microvessels, half the tissue
is anoxic with every segment open.

---

## 7. Cells and the feedback loop (`src/cells.jl`, `src/loop.jl`)

**What they compute.** `cells.jl` puts cells on the oxygen map: they live, divide, move and die
according to the oxygen they sit in, and their consumption feeds back into the field. `loop.jl`
closes the circle of the whole project: low oxygen raises tissue factor, which **raises the
threshold shear rate** at which clotting starts, so more vessels fall below it and clot, which lowers
the oxygen further.

**Entry points.** `CellModel`, `CellGrid`, `TissueCells`, `cell_grid`, `tissue_cells`,
`oxygen_with_cells!`, `step_cells!`, `advance!`, `cell_summary`, `fisher_speed`; `rule_from_table`,
`vessel_zones`, `hypoxic_share`, `tf_loop`, `tf_loop_cells`.

**Status.** Both are built and tested (step 5: 20 script checks and 75 tests; step 6: 15 checks and
38 tests), but neither has been used in a submitted study. They are the part of the package nearest to
a tumour-growth model, and the least exercised.

---

## 8. Flow in a vessel network (`src/vesselnet.jl`, `src/vesselnet3d.jl`, `src/bignet.jl`)

**What it computes.** Steady flow through a network of segments, and what happens as segments clot:
the blood reroutes, the shear rates change, and more segments cross the clotting threshold.

**Equations**, as the header gives them:

```
flow in a segment          Q = pi d⁴ (p_a - p_b) / (128 mu l)
wall shear rate            gamma = 32 |Q| / (pi d³)
at every inner node        the flows add up to zero
```

Inlets are held at the driving pressure, outlets at zero, and the inner-node pressures follow from one
linear system. The matrix is the weighted graph Laplacian, symmetric and positive definite, solved by
a dense Cholesky factorisation; every conductance is divided by the largest one before assembly, so
the whole system is scaled to order one. Nodes that no open path
joins to a boundary keep `NaN`.

`bignet.jl` solves the same equations by preconditioned conjugate gradients, storing only the
segments, which takes the same cascade to **a million segments** (about 1 GB of memory and 6.7 seconds
for one flow solve at that size).

**The clot cascade.** `threshold(L, d)` is supplied by the caller — the wall shear rate below which
clotting starts in a segment of width `d` exposing tissue factor over length `L`, which is the rule
from step 2. Each round computes the flow through the open segments and clots those below their
threshold, either **all together** or **one at a time** (the one furthest below its threshold first,
recomputing the flow after each). A segment left with no flow clots like any other. Clotted segments
stay clotted. A segment exposing no tissue factor has threshold zero and never clots.

**The two drives.** `upstream_share` (`s`) is the share of the driving pressure taken up by the
vessels feeding the network while everything is open. The pressure across the network is
`dp / ((1 - s) + s·C/C0)`, with `C` the flow the open network passes per unit pressure and `C0` that of
the whole network:

| `s` | Meaning | The notes' gloss |
| --- | --- | --- |
| **0** | Fixed pressure difference: a clot takes flow away and nothing gives it back | "a small piece of a large bed of vessels" |
| **1** | Fixed total flow: the blood a clot turns away is pushed through what is left | "a piece of tissue fed by one artery that has nowhere else to send its blood" |

A real network lies between them, which is why every APS result is reported at both.

**Parameters.** No physical constant is baked in: viscosity (one value or one per segment), the
driving pressure, the widths and lengths are all supplied. Defaults are a honeycomb side of 150 µm and
a diameter of 20 µm, with Murray's law dividing the daughter widths. Numerical choices: a segment
carrying less than 1e-9 of the largest initial shear counts as having no blood; `network_loop` caps at
200 rounds.

**Generators.** `honeycomb_network` (2-D, three vessels per junction, optionally periodic),
`chain_lattice_network` (3-D, three per junction), `diamond_network` (3-D, four per junction, needs at
least eight layers).

**Entry points.** `VesselNetwork`, `network_flow`, `network_flow_cg`, `pressure_for_mean_shear`,
`clot_cascade`, `with_diameters`, `rule_with_width`, `network_layout`, `network_zones`,
`network_oxygen`, `network_loop`, `has_way_through`, `random_cut_share`.

**Left out**, stated in the header: red cells, their uneven splitting at a branch, and a viscosity
that depends on vessel width. Viscosity is one number for the whole network unless one per segment is
given (added for the pulsatile work), and for a fixed pattern of clots the flows simply scale as 1/mu.

---

## 9. Pulsatile flow (`src/pulsatile.jl`)

**What it computes.** The same network, but with a beating inflow. A periodic flow is a sum of
harmonics of the heart rate, and because every equation is linear each harmonic is solved on its own
and added back afterwards.

**Equations.** Along each segment, with `P` and `Q` complex amplitudes (the signal is
`Re(P·exp(i·omega·t))`):

```
dP/dx = -Z' Q     Z' = series impedance per unit length (the blood's viscosity and inertia)
dQ/dx = -Y' P     Y' = i omega C' / (1 + i omega tau)   (wall compliance; tau > 0 is a Voigt wall)
```

`Z'` is **Womersley's**: `Z' = i·omega·rho / (A(1 - F10))`, with `F10 = 2·J1(z)/(z·J0(z))` and
`z = alpha·exp(3πi/4)`, where `alpha` is the Womersley number `r·sqrt(omega·rho/mu)`. At zero
frequency it is Poiseuille's `128·mu/(pi·d⁴)`; at low frequency it adds the inertance `4·rho/(3·pi·r²)`;
at high frequency it tends to the inviscid `i·omega·rho/A`.

A segment of length `L` is then **exactly a two-port**. With `x² = Z'·Y'·L²`:

```
Q_a = y1 P_a - y2 P_b,   Q_b = y2 P_a - y1 P_b
y1 = (x coth x)/(Z' L),  y2 = (x / sinh x)/(Z' L)
```

Both factors depend on `x²` only, so the square root's sign never matters, and at zero frequency
`y1 = y2 = 1/(Z'L)`, the Poiseuille conductance — **so the whole system reduces exactly to the steady
solver.** That is a design constraint and a test.

The network matrix is assembled as in `network_flow`, but is complex symmetric rather than Hermitian
and is solved by dense LU. Boundary nodes take a held pressure, a prescribed inflow, or a terminal
impedance to a reference pressure. Nothing depends on flow direction, so loops are fine.

**Why the Womersley number matters.** The header gives the range: about **0.005 in a capillary**, where
a segment is a resistance with some compliance, against **10 to 20 in the aorta**, where inertia
dominates. One formula has to cover both, which is why it is summed as a ratio of two series below
alpha 4 (no cancellation at small alpha) and from a continued fraction above (no overflow at large).

**Parameters.**

| Name | Default | Unit | Note |
| --- | --- | --- | --- |
| `rho` | 1050.0 | kg/m³ | Blood density. **No source stated in the file** |
| `viscosity` | 3.5e-3 | Pa·s | Blood viscosity. **No source stated in the file** |
| `compliance` | required | m²/Pa | Per unit length. Use `compliance_from_wave_speed(d, c0)` = `A/(rho·c0²)` or `wall_compliance(d, E, h)` = `2·pi·r³(1-nu²)/(E·h)` |
| `wall_time` | 0.0 | s | The Voigt wall's relaxation time; 0 is purely elastic |
| `inlet_pressure` **or** `inflow` | — | — | Exactly one. A prescribed **inflow** is what lets aortic stiffening change the pressure pulse |
| `outlet_impedance` | none | Pa·s/m³ | Outlets are held at a pressure, or joined to it through this |

**Entry points.** `harmonic_flow(net, omega; compliance, ...)` returns complex pressures, the flows
entering and leaving each segment, the inflow and outflow, the time-averaged power lost in each
segment, and the flow residual. Also `womersley_impedance`, `womersley_number`, `line_admittance`,
`bessel_j0j1`, `compliance_from_wave_speed`, `wall_compliance`.

**Left out.** The nonlinear terms of the one-dimensional equations (convection and a pressure-dependent
area), red-cell effects beyond a viscosity per segment, and energy lost at junctions. Measuring the
first of those against a published benchmark is part of the FEDSM plan.

---

## 10. The numerical methods written here

Because the package takes no outside dependency, the methods it needs are written in it and tested.

| Method | Where | What it is |
| --- | --- | --- |
| Stiff ODE solver | `radau.jl` | Three-stage Radau IIA, order 5 (Hairer & Wanner, *Solving ODEs II*, §IV.8), written from the tableau, with a simplified Newton iteration on the stage equations and step-doubling error control |
| Sparse linear solver | `bignet.jl` | Preconditioned conjugate gradients on the graph Laplacian, storing only segments |
| Bessel functions | `pulsatile.jl` | `J0` and `J1` by power series, and `J1/J0` by a backward continued fraction |
| Statistics | `stats.jl` | Quantiles, bootstrap and paired bootstrap intervals, sign-flip tests, Wilson intervals, Holm adjustment |
| Figures | `svg.jl`, `svgfield.jl` | Line plots and field maps written directly as SVG |
| Number formatting | `fmt.jl` | Fixed, scientific and general formats with Base only, in place of Printf; checked against hand-written expected strings |

---

## 11. Every parameter by provenance

The single most important line in this document:

> **One parameter in HemoOS is fitted to experimental data.** `J_tf = 5.434e-7` nM·m/s in
> `src/surface.jl`, chosen so that a 200 µm tissue-factor patch switches at 28 /s.

Two further constants are **calibrated, but against other models in this package rather than against
data**: the distance rule's reach (about 145 µm) and the coarse grid's effective wall pressure (about
61.4 mmHg), both set on a single vessel. They are not fitted in the sense above, and they are not
cited, derived or assumed either; they are consequences of the reference model.

One caveat on the fitted number itself: only the combination `J_tf · J_amp / K²` is pinned by the
switch shear rate, so `J_tf`'s value depends on the chosen `J_amp` and `K`. It is one fitted
parameter, but it rests on two assumed ones.

**Cited from measurements**: the oxygen diffusivity and solubility (Grote 1977); the consumption
threshold, vessel oxygen, hypoxia and anoxia levels (Martínez-González 2012, that model's own
choices); the wall shear rate of 77 /s (Fisher 2016, human melanoma); the range of vessel spacings,
140-300 µm (Martínez-González 2012); the measured tumour oxygen set, 26 mmHg and 10.7 mmHg/s
(Dewhirst 1992, 1994); the share of thrombosed
vessels in resected glioblastoma (Prayson 2009); the rate constants of the coagulation network
(Hockin 2002, checked against the published BioModels file).

**Assumed, and swept**: the cell density behind the consumption rate; the vessel radius (10 µm, which
matches neither of the two values Fisher measured); the spread of shear rates (a log-normal with
coefficient of variation 0.7); the length of exposed tissue factor, which is the main axis of every
study; the blood inflow oxygen; and the switch's shape, `J_amp`, `K` and `n`, which the source calls
phenomenological.

**Assumed and not yet swept**: blood density and viscosity in the pulsatile solver. They carry no
stated source, and because no study script uses that solver yet, nothing has tested what they change.
They need a citation before the FEDSM paper.

**A note on what that means.** A result that depends on an assumed parameter is not a prediction. It
is a statement of the form "if this quantity has that value, then …", and the honest way to report it
is with the sweep attached. That is what the APS and CMBE records do, and it is why the CMBE necrosis
numbers change so much when the oxygen set changes.
