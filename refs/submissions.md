# Submissions: what has been sent where, and where each record lives

Three abstracts, each a different side of HemoOS, each with its own record file. This page is the
index: the status of each, what it claims, what backs the claim, and what is still owed.

| | CMBE 2027 | APS 2027 | FEDSM 2027 |
| --- | --- | --- | --- |
| **Side** | One vessel: when clotting starts | Networks: clots reroute flow | The pulse: a beating flow |
| **Meeting** | BMES Cellular and Molecular Bioengineering Conference (CMBE), San Diego | American Physiology Summit, Denver | ASME Fluids Engineering Division Summer Meeting, Orlando |
| **When** | Poster, early January 2027 | 1-3 April 2027 | 1-4 August 2027 |
| **Submitted** | 16 November 2026 | 2 December 2026 | 8 December 2026 (finalized 9 December) |
| **Reference** | - | - | FEDSM2027-208583, Track 4, Topic 4.4 |
| **Kind** | Abstract (and poster) | Abstract | Technical Paper Publication: a full paper of at most 10 pages is required |
| **Limit** | 250 words | 3,200 characters with the title | 200-650 words |
| **Status** | Accepted as a poster; poster to build | Submitted | Abstract accepted; full paper due 2 February 2027 |
| **Results exist?** | Yes, all computed before submitting | Yes, all computed before submitting | **No.** The abstract describes planned work |
| **Record** | `refs/cmbe_record.md` | `refs/aps_record.md` | `refs/fedsm_notes.md` |
| **Research notes** | `refs/step2_notes.md`, `step3_notes.md`, `step4_notes.md` | `refs/aps_notes.md` | `refs/fedsm_notes.md` |

## What each one claims

**CMBE, the one-vessel side.** *A simple rule for when tissue factor starts clotting under flow.*
Thrombin released by a tissue-factor patch, carried by flow and removed by antithrombin, gives a
threshold: clotting starts when wall shear rate falls below about 0.14 times the length of exposed
tissue factor (0.18 in a 20 um vessel). Applied to a vessel array with clotted vessels treated as
blocked, 350 um of tissue factor clots half the vessels, and the necrosis that follows depends on how
far apart the vessels are. One parameter is fitted to one published experiment; checking a million
vessels takes milliseconds.

**APS, the networks side.** *Per-vessel counting underestimates clot-driven vessel loss and anoxia.*
Put that rule in a network where blood reroutes when a vessel clots, and clots spread: 600 networks
lost 22.6% (fixed flow) or 44.4% (fixed pressure) of their vessels against 12.3% counted one at a
time, and tissue went anoxic where per-vessel counting predicted none. A distance-based rule for
anoxia failed every tolerance; the same oxygen equations on a 20-um grid passed all but one.

**FEDSM, the pulse side.** *Modeling pulse transmission from a stiffening aorta into brain capillary
networks.* The first side that is not about cancer, and the first with a beating flow. Each vessel is a
compliant transmission line with Womersley's impedance; the network from the aorta to the capillaries
is solved one cardiac harmonic at a time, down two routes (deep perforators into the basal ganglia, the
pial tree into cortex and white matter), to ask how much pressure pulse and pulsatile energy reach the
capillaries, and whether aortic stiffness or aorta-carotid reflection decides it.

## What is built, and what is owed

| | Code | Tests | Results | Still owed |
| --- | --- | --- | --- | --- |
| CMBE | `src/surface.jl`, `transport.jl`, `oxygen.jl`, `fibrin.jl` and the chemistry | In the 724 | `expected/step2_cross_check.txt`, `step3_array_*.txt` | The poster. Use the corrected necrosis numbers of `refs/cmbe_record.md`, not the abstract's |
| APS | `src/vesselnet*.jl`, `bignet.jl`, `necrosis.jl`, `oxygen3d.jl`, `o2transport.jl`, `stats.jl` | In the 724 | `expected/aps_*.txt` | Nothing; the work was finished before submitting |
| FEDSM | `src/pulsatile.jl` (build 1 only) | 43 of the 724 | None yet | Everything: waveforms, viscosity law, the arterial path, the two routes, intracranial pressure, the benchmark, the sweeps, the MRI comparison. Full paper due **2 February 2027** |

## The dates that matter next

| Date | What |
| --- | --- |
| Early January 2027 | CMBE poster |
| 22 December 2026 | FEDSM acceptance notice |
| **2 February 2027** | FEDSM full paper for review (at most 10 pages) |
| 16 March 2027 | FEDSM paper acceptance |
| 31 March 2027 | FEDSM presentation-only or poster abstracts: the fallback if the paper slips |
| 1-3 April 2027 | APS, Denver |
| 4 May 2027 | FEDSM final paper and presenting-author registration |
| 1-4 August 2027 | FEDSM, Orlando |

ASME's rule: a paper not presented at the conference by one of its authors is not published in the
proceedings and may not be cited as published.

## What is true of all three

- **No prediction has been tested against glioblastoma tissue**, and nothing is specific to a
  patient. The CMBE and APS work compares against published measurements in other tumours, without
  fitting. Sizes were set beside measurements in human glioblastoma later, on 29 December 2026
  (`refs/tissue_side_by_side.md`), and the geometry of the regular arrays beside one published
  figure by a rule fixed before the look: like the tissue in part
  (`refs/tissue_geometry_result.md`).
- **Clotting onset is treated as blockage**, and tissue below 0.7 mmHg is labelled necrotic. Both are
  stated as limits in the abstracts.
- **One parameter is fitted**, to one published flow experiment (Shen 2008). Everything else is taken
  from published values or assumed and swept.
- **Agreement with another model is not a test against data** when that model was tuned to the same
  experiment, which is the case for the comparison with Bouchnita.
- **Each record lists what failed**, not only what passed: the no-flow experiments the clotting model
  misses, the necrosis numbers that move with more random draws or other oxygen values, the criteria
  written after a pilot, the tolerance the 20-um grid misses in the slab.
- **The software is research code.** The README's research-use-only notice applies to every number here.
