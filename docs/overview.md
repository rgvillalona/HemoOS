# HemoOS: what it is

> **Research use only.** HemoOS is a research prototype. It is not a medical device, has not been
> validated for clinical use, and must not be used to diagnose, treat or make decisions about any
> patient.

## The problem

Blood vessels fail in ways that are hard to watch and hard to measure. In a tumour, clots started by
the tumour's own tissue factor block microvessels, and the tissue behind them dies. In the brain, the
pulse from a stiffening aorta reaches the smallest vessels and is thought to damage them over years.
In both cases the quantities that matter — the shear rate inside a 20-micrometre vessel, the oxygen
10 micrometres from its wall, the pressure pulse in a capillary — cannot be measured in a person.

Models can compute them. The difficulty is that the honest ones are slow. Simulating the chemistry of
clotting in a single vessel takes seconds; a tumour has millions of vessels. So tumour models that do
represent vessel occlusion do it without coagulation chemistry, and models of the brain's circulation
stop at the arteries, well short of the capillaries.

## What HemoOS does about it

HemoOS is simulation software for blood flow, clotting and oxygen delivery in vascular networks. Its
approach throughout is the same: **work out the expensive physics once, in one vessel, reduce it to a
rule or a fast solver, and check that reduction against the physics it came from.**

That pattern has been applied three times so far.

- **One vessel.** Solve the coagulation chemistry under flow, and extract a one-line rule: clotting
  starts when the wall shear rate falls below about 0.14 times the length of wall exposing tissue
  factor — 0.18 in a 20 µm microvessel, which is the geometry the rest of the work uses. The
  chemistry takes seconds per vessel; the rule checks a million vessels in milliseconds.
- **A network.** Put that rule in a network where the blood reroutes when a vessel closes. Clots
  spread, because a clot lowers the shear rate in the vessels that shared its flow, which pushes them
  past the same threshold. Counting vessels one at a time, as a fast model would, underestimates the
  loss badly.
- **The pulse.** Generalize the same network solver from steady flow to a beating one, so the
  heartbeat can be followed from the aorta into the capillaries. This part is under construction.

## What it computes today

| | |
| --- | --- |
| **Coagulation chemistry** | The Hockin-Mann reaction network, solved with a stiff solver written in the package and checked against the published model |
| **Clotting onset under flow** | Thrombin released by a tissue-factor patch, carried by flow: does a clot start, and at what shear rate |
| **Whether a clot closes a vessel** | A fibrin gel model: flow around the growing gel, and whether it bridges the lumen |
| **Flow in vessel networks** | Poiseuille flow in 2-D and 3-D networks, from a few hundred to a million segments |
| **Clot cascades** | The rule applied repeatedly as the flow redistributes, under either a fixed pressure difference or a fixed total flow |
| **Oxygen in tissue** | Diffusion with Michaelis-Menten consumption around vessels, and the tissue left below a chosen threshold |
| **Oxygen carried by blood** | The blood gives up oxygen along each segment, so each vessel wall gets its own value instead of an assumed one |
| **Cells** | Cells that live, divide, move and die on the oxygen map, and a feedback loop where low oxygen raises tissue factor |
| **Pulsatile flow** | Each vessel as a compliant transmission line with Womersley's impedance, solved one cardiac harmonic at a time (build 1 of several) |

## How it is built

Julia 1.10 or newer, **standard library only** — and in practice only LinearAlgebra. Nothing to
install, no package that can break the build later, and every numerical method in the package is one
that can be read and checked: the stiff solver, the conjugate-gradient solver, the Bessel functions,
the statistics and even the figure drawing are written here. Even the random numbers come from a
small generator written in the package, so that every confidence interval reproduces exactly on any
machine and any version of Julia.

About 6,500 lines across 25 source files, with 724 tests in one suite that runs in about two and a
half minutes. The tests are not only "does it run": each solver is checked against an exact solution,
a separately written solver, or a published value.

Thirty-seven study scripts produce the results, and 18 of them have their output saved in
`expected/` — every script behind a published number does. A rerun that does not reproduce its saved
output byte for byte is a problem to explain, not to accept.

## What it is not

- **Not validated against glioblastoma tissue.** Tests so far are against published measurements
  in other tumours, and they are made without fitting. Sizes have been set beside measurements in
  human glioblastoma, after the fact (`refs/tissue_side_by_side.md`). The geometry of the regular
  arrays was compared with one published figure by a rule fixed before the look, and is like the
  tissue in part (`refs/tissue_geometry_result.md`).
- **Not shown that a clot blocks the vessel.** The published numbers treat the start of clotting as
  blockage. The fibrin gel model that goes further was set against a flow experiment and forms its
  gel too easily there (`refs/fibrin_experiment_results.md`). With fibrin forming ten times more
  slowly, which is a calibration and not a test, it fits that experiment at 11 of 12 conditions,
  and then fibrin alone does not close a vessel of ordinary length at the model's own thrombin
  release (`refs/fibrin_slower_results.md`).
- **Not a patient model.** Nothing in it is specific to a person. Vessel geometries are regular
  lattices with randomly drawn widths, not anyone's anatomy.
- **Not complete physiology.** Red cells, platelets, vessel growth, immune response and time-dependent
  chemistry are absent from most of the model. Each file says what it leaves out.
- **Not a package for other people's code yet.** It is organized as a Julia project because that is
  how Julia code is tested and loaded, but the goal is standalone software, not a library.

## Where to go next

| You want | Read |
| --- | --- |
| The equations, parameters and sources | `docs/models.md` |
| How to install, test and run a study | `docs/usage.md` |
| What has been checked, and what failed | `docs/verification.md` |
| What it has been used for, and where it is aimed | `docs/applications.md` |
| Which source file holds what | `refs/architecture.md` |
| The conference submissions | `refs/submissions.md` |
