# HemoOS

Simulation software for blood flow, clotting and oxygen delivery in vascular networks, toward digital
twins of the vascular system.

> **Research use only.** HemoOS is a research prototype. It is not a medical device, has not been
> validated for clinical use, and must not be used to diagnose, treat or make decisions about any
> patient.

## What it does today

HemoOS is written in Julia using only the standard library. Its parts, each with its own tests and
notes:

- **Clotting chemistry.** The Hockin-Mann (2002) coagulation network and a stiff ODE solver (Radau IIA,
  order 5) written and verified here; an SBML reader to check the model against BioModels.
- **When clotting starts under flow.** Thrombin released by a tissue-factor patch, carried by flow
  and removed by antithrombin; a one-line rule for clotting onset from wall shear rate and the length
  of exposed tissue factor.
- **Oxygen in tissue.** Diffusion with Michaelis-Menten consumption around vessels; the tissue left
  without oxygen when vessels clot; cells that live, die and move on the oxygen map.
- **Vessel networks.** Steady Poiseuille flow in 2-D and 3-D networks (direct and conjugate-gradient
  solvers, up to a million segments); clot cascades as flow redistributes; oxygen carried by the blood.
- **Pulsatile flow (in progress).** Each vessel a compliant transmission line with Womersley's
  impedance; the heartbeat solved harmonic by harmonic through networks with loops.

## Quick start

Requires Julia 1.10 or newer. Nothing else to install.

```
julia --project=. test/runtests.jl
```

The suite (724 tests) ends with `all tests passed`. `RUN_ON_YOUR_MACHINE.md` gives every step and
how to rerun each study script and compare its output with `expected/`.

## Layout

| Folder | Contents |
| --- | --- |
| `src/` | The engine: one file per model or solver |
| `test/` | The test suite (`runtests.jl`) and its fixtures |
| `scripts/` | The study scripts that produce each result |
| `expected/` | Saved outputs the scripts are checked against |
| `refs/` | Notes for each step, the conference records and sources |
| `results/`, `figures/` | Written by the scripts; not kept in the repository |

## Documentation

Start with **`docs/overview.md`**.

| File | What it holds |
| --- | --- |
| `docs/overview.md` | What HemoOS is, the problem it addresses and what it computes today |
| `docs/models.md` | Every model: the equations, every parameter with its source, and the functions to call |
| `docs/usage.md` | Install, test, and run any study script |
| `docs/verification.md` | Every check and its result, the failures included, and what has never been checked |
| `docs/applications.md` | What it has been used for, and where it is aimed (kept separate) |

### Records

| File | What it holds |
| --- | --- |
| `refs/submissions.md` | The three submissions at a glance: what was sent where, the dates ahead, what is built and what is owed |
| `refs/architecture.md` | What each source file holds and how the pieces connect |
| `refs/cmbe_record.md` | CMBE 2027: the abstract as submitted, its figures, its methods, the corrected numbers, and how each is reproduced |
| `refs/aps_record.md` | APS 2027: the same for the networks side |
| `refs/fedsm_notes.md` | FEDSM 2027: the abstract as submitted, the reviewed corrections for the full paper, and the build plan |
| `refs/step2_notes.md` to `step7_notes.md`, `aps_notes.md` | The long research notes behind each step |

## Verification

Every solver is checked against exact solutions, separately written solvers or published values
(for example Krogh's cylinder, Leveque's solution, Womersley's oscillatory flow, exact
transmission-line impedances), and the study scripts reproduce their saved outputs exactly.
`docs/verification.md` lists every check and its result, including the checks that failed and the
things that have never been checked.

## License

GNU Affero General Public License v3.0 or later. See `LICENSE`.
