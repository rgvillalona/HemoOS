# Applications

Two parts, deliberately kept apart. **Part 1 is work that has been submitted**: the first two studies
were run and checked before submission; the third is an abstract describing planned work, whose
results do not exist yet, and its own section says so. **Part 2 is where the project is aimed**: none of it is built, and nothing in it should be
quoted as a capability.

---

# Part 1. What HemoOS has been used for

Three studies, each a different side of the software, each submitted to a conference. Full records
with the submitted text, the methods and a map from every number to the script that produces it are in
`refs/cmbe_record.md`, `refs/aps_record.md` and `refs/fedsm_notes.md`; `refs/submissions.md` compares
them side by side.

## 1.1 A rule for when clotting starts (CMBE 2027)

**The question.** Tumour-cell tissue factor is thought to start the clots that block glioblastoma
vessels, and the tissue behind them becomes necrotic. Models of tumour growth leave the clotting
chemistry out because it costs seconds per vessel. Can a rule be found that is fast enough for a model
of a whole tumour?

**What was done.** Thrombin released by a tissue-factor patch, carried by Poiseuille flow in a channel
and removed by antithrombin, with feedback at the wall. One parameter was fitted, to one published
flow experiment. The resulting threshold was applied to an array of vessels, clotted vessels were
treated as blocked, and the tissue oxygen computed.

**What came out.**
- Clotting starts when the wall shear rate falls below about **0.14 times the length of exposed tissue
  factor** in a 200-micrometre channel, and 0.18 in a 20-micrometre vessel. The threshold rises nearly
  in proportion to the patch length, which is why one coefficient describes it.
- At 100 and 300 micrometres the model gives 15 and 41 per second, against 12 and 42.5 from an
  independently published model (tuned to the same experiment, so this is agreement, not a test).
- The one measurement the fit does not fix is missed by 28%: the model's threshold patch at 40 per
  second is 290 micrometres, where the experiment measured about 400.
- In the vessel array, 350 micrometres of exposed tissue factor clots half the vessels, and the
  necrosis that follows depends strongly on how far apart the vessels are.
- **Checking a million vessels takes about two milliseconds**, against seconds for one simulated vessel.

**The honest part.** The necrosis numbers in the abstract rest on 16 random draws; with 160 draws the
4% at the closest spacing becomes 1.4%. With oxygen values measured in a rat tumour instead of the
model's defaults, the same numbers become 35% at the closest spacing and 76% at the widest — and at
the two widest spacings, 37% and 50% of the tissue is necrotic with no clot at all. The model also fails the no-flow experiments outright. All of this is written down in
the methods document and in `refs/cmbe_record.md`.

## 1.2 Clots spread, and counting vessels one at a time misses it (APS 2027)

**The question.** A digital twin that uses the rule above would apply it to each vessel once. But a
clot changes the flow in its neighbours. How wrong is the one-at-a-time count?

**What was done.** The rule was put in networks where the blood reroutes: Poiseuille flow, the rule
applied, the flow recomputed, the rule asked again, until nothing new clots. Two drives bracket a real
network — a fixed pressure difference across it and a fixed total flow through it. Networks ranged
from 167 segments to just over a million, in two and three dimensions, with three or four vessels at
each junction. The oxygen left in the tissue was computed with a full diffusion solver and with two
fast rules intended for use at scale.

**What came out.**
- With 100 micrometres of tissue factor, 600 networks lost **22.6% of their vessels at a fixed flow and
  44.4% at a fixed pressure, against 12.3% counted one at a time.** The paired excess was 10.4 and 32.2
  percentage points. At a fixed flow most of that excess is vessels left with no flow rather than
  extra clots (7.4 points of the 10.4); at a fixed pressure the two causes are nearer even.
- At the tissue-factor length that reproduces the share of thrombosed vessels reported in resected
  glioblastomas, the network loses **1.6 to 1.9 times** as many vessels as the one-at-a-time count.
- Dimension made no detectable difference; the **number of vessels meeting at a junction did**, cutting
  the excess from about 33 points to between 4.5 and 14.
- Tissue went anoxic where the one-at-a-time count predicted none at all: 21.6% and 10.9% of the
  tissue against 0.0%.
- Of the two fast rules for anoxia, the **distance-based one failed every tolerance** set in advance,
  while the same oxygen equations on a coarse 20-micrometre grid passed all but one.

**The honest part.** The criterion for clot spread was written after a 200-draw pilot had already shown
the effect, so it confirms rather than tests; the criteria are labelled by when they were written, and
3 of the 6 set before the comparisons were met. The match to glioblastoma histology is a calibration,
not a validation.

## 1.3 The pulse from a stiffening aorta (FEDSM 2027, in progress)

**The question.** Aortic stiffness predicts cardiovascular death, and the pulse it sends is thought to
damage the brain's small vessels. How much of the pulse reaches the capillaries, and by which route —
the short deep arteries into the basal ganglia, or the long branching surface tree over the cortex?

**What is being done.** Each vessel becomes a compliant transmission line carrying waves, using
Womersley's solution for oscillatory flow. The network from the aorta to the capillaries is solved one
cardiac harmonic at a time. At zero frequency the equations reduce exactly to the steady solver the
earlier work used, which is both a design constraint and a test.

**Status.** The solver and its verification exist: Womersley's impedance against reference values and
a separately written radial solver, exact transmission-line solutions for a tube and a branching
point, and the zero-frequency match. The arterial path, the two routes, intracranial pressure, the
waveform reconstruction, the published benchmark and the comparison with MRI measurements are **not
built**. The full paper is due 2 February 2027.

**Why it matters beyond this project.** It is the first side that is not about cancer, the first with a
beating flow, and the first where the content is mechanical engineering — wave propagation, impedance,
reflection and energy dissipation — rather than biochemistry.

---

# Part 2. Where the project is aimed

**None of this is built.** It is the stated direction, written down so the gap between it and Part 1
stays visible.

## 2.1 The goal

Simulation software for the vascular system, and eventually digital twins: a model of a particular
person's vessels, kept in step with measurements, used to answer questions that cannot be measured
directly. For a tumour that might be where the tissue is dying and why; for a brain, how much
mechanical load its small vessels take.

## 2.2 What stands between here and there

| Gap | What it means |
| --- | --- |
| **Validation, not just verification** | Everything checked so far shows the code solves its equations correctly. Almost nothing shows the equations describe a real vessel. That needs comparison with measurements the model was not built from. |
| **Real geometry** | The networks are regular lattices with drawn widths. Real vasculature is irregular and would have to be imaged, segmented and meshed. |
| **Patient data** | A twin needs inputs from a person and a way to update as new measurements arrive. None of that machinery exists. |
| **Uncertainty** | Results are reported with intervals over random draws, which is spread within the model, not uncertainty about the model. Parameters whose values are assumed would need their influence quantified. |
| **The missing physiology** | Red cells and their uneven splitting at branches, platelets, vessel growth and remodelling, the immune response, and time: most of the model is steady state. |
| **Credibility evidence** | Computational models used in medical decisions are judged by frameworks such as ASME V&V 40, which grades the evidence a model needs against how much the decision relies on it. The verification records this project keeps are the start of that evidence, not the whole of it. |
| **Regulation, law and ownership** | A model that informs care is regulated, and the rules differ by country. University policy may also claim rights in software written with university resources. Both need professional advice, early, not at the end. |

## 2.3 Nearer uses that do not require any of that

These are plausible next steps, in rough order of difficulty.

- **A research tool for other people.** Someone else's clotting or oxygen study could use the solvers
  as they stand. That mainly needs documentation, an interface and a public release.
- **Hypothesis generation.** The clot-cascade result is a prediction an experiment could test: that
  vessel loss after thrombosis exceeds the count of thrombosed vessels, and by how much depends on how
  many vessels meet at a junction.
- **Checking other models.** The fast rules were kept or rejected by measurement against the full
  physics. The same harness could test anyone's shortcut.
- **Teaching.** Every method is written out and checked, with no library to hide behind.
- **Drug delivery.** The pulse and network solvers compute the transport that delivery depends on; the
  fluid leaving the vessels, which was drafted and set aside, is the missing piece.

## 2.4 What would make the biggest difference next

1. **One real validation.** A comparison with a measurement the model was not fitted to, reported
   whether it matches or not. The FEDSM plan contains one: predicted pulse damping against MRI.
2. **A finished peer-reviewed paper.** The FEDSM full paper, due 2 February 2027, would be the first.
3. **An independent test.** Someone who has not seen the code writing tests from the equations alone.
4. **A public, citable release.** A tagged version with a DOI, so the software itself can be cited.
