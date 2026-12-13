# HemoOS Step 2 — Validation Targets and Build Parameters

Corrections, November 2026 (after a citation check of refs/step2_notes.md): T5, T6 and T8 and §3 items 1 and 5 were corrected, and §5 records what the citation check found; see refs/step2_notes.md for how they are used.

Grades: **A** = snippet-confirmed and survived adversarial challenge; **B** = single source or secondhand-but-consistent; **C** = recollection/inference only. Nothing below is invented; items the adversarial pass marked *unverifiable* are moved to §3.

## 1. TARGETS — what Step 2 must reproduce

| # | Target | Value | Units | Conditions | Source | Grade |
|---|---|---|---|---|---|---|
| T1 | Direction of shear effect | initiation **only below** a critical wall shear rate | — | TF patch on wall, flowing plasma/blood | Shen 2008 abstract | **A** |
| T2 | Controlling variable | threshold set by **shear rate**, *not* volumetric flow rate or flow velocity | — | normal pooled plasma (NPP) | Shen 2008 abstract | **A** |
| T3 | NPP, 200 µm patch | **no** initiation at 40; initiation at 5 | s⁻¹ | NPP, Fig 2A/2B ⇒ γ_crit ∈ (5, 40) s⁻¹ | Shen 2008 text | **A** |
| T4 | PRP, 200 µm patch | **no** initiation at 80; initiation at 20 | s⁻¹ | platelet-rich plasma | Shen 2008 text (adversarial pass) | **B** |
| T5 | Patch-size threshold under flow | ≈ **400** (a patch of this size is *at* threshold: clot times vary widely near it) | µm | NPP, constant γ = 40 s⁻¹ (Fig 2D; pairing seen in snippets of the paper and in citing papers) | Shen 2008 text + citing papers | **B** |
| T6 | Coupling direction | threshold patch size **increases** with shear rate; γ_crit increases with patch size | — | implied by combining T3/§3 item 1 (200 µm: threshold ≈25 s⁻¹) with T5 (≈400 µm at 40 s⁻¹); not stated as a measured trend | Shen 2008 + citing review | **B** |
| T7 | Static (no-flow) bracket | clot at ≥ **165**; none at ≤ **90** | µm | plasma, static, 37/24 °C not pinned | Kastrup Biophys J 2007 | **B** |
| T8 | Static bracket, second sample | clot at ≥ **200**, none at ≤ **50** (all 14 runs); p_tr ≈ **100** | µm | human plasma, static, circular patches (p = diameter) | Kastrup PNAS 2006 | **B** |
| T9 | Threshold is stochastic | 100 µm patches clotted in **4/14** runs, 12–19 min | µm; min | static plasma | Kastrup PNAS 2006 | **B** |
| T10 | Flow vs static | flow threshold ≈ 2–4× the static threshold | — | same TF chemistry | derived from T5 vs T7/T8 | **B** |
| T11 | Scaling law | p_tr ∝ (D·t_r)^½; Da = t_D/t_r, t_D ~ p²/D | — | no prefactor published; exponent not exactly ½ in pooled PPP | Kastrup Biophys J 2007 | **B** |
| T12 | Model cross-check (not data) | γ_crit = 12 (δ=0.1 mm), 42.5 (δ=0.3 mm) | s⁻¹ | 2-D CFD, venous | Bouchnita *Axioms* 2023;12:873 | **B** |
| T13 | Surface-TF threshold rises with shear | EC50 3.6 / 8.4 / 10.2 at 100 / 500 / 1000 s⁻¹ | TF·µm⁻² | whole blood, TF microarrays | Okorie *Blood* 2008 | **B** |

Known counter-evidence to carry: at venous shear whole blood coagulates on a **single collagen fibre** presenting TF + vWF (no patch threshold), while at 1000 s⁻¹ nothing deposits on 20 µm zones (Integr Biol 2016;8:813) — different surface chemistry, same shear direction. One modelling re-analysis argues no *genuine* static patch threshold exists (clotting always occurs eventually), so **any static threshold must be reported with its observation window**.

## 2. PARAMETERS — build the model with these

| Quantity | Value | Units | Source | Grade |
|---|---|---|---|---|
| Channel geometry | **circular** capillary (not rectangular); 200 µm ID in the 200 µm-patch runs | µm | Shen 2008 | **B** |
| Patch axial length sweep | 100, 200, 400, 800 | µm | T5/T7/T8 | **B** |
| Wall shear sweep | 5, 20, 40, 80, 120 (bracketed by experiment) | s⁻¹ | Shen 2008 | **A/B** |
| Physiological context | veins 15–200; arteries 300–800 | s⁻¹ | *Blood* review table (Kroll) | **B** |
| Plasma viscosity (37 °C) | 1.10–1.30 (one study 1.36–1.39) | mPa·s, Newtonian | clinical hemorheology | **B** |
| Water ref. (37 °C) | 0.6913 cP, 0.9933 g/cm³ | — | HyperPhysics | **B** |
| Whole-blood density | 1050–1064 | kg/m³ | two sources | **B** |
| D(thrombin) | 6.47e-7 | cm²/s | arXiv:2512.12859 Table C3 | **B** |
| D(fibrinogen) / D(fibrin) | 2.47e-7 / 1.50e-7 | cm²/s | same table | **B** |
| D(factor X, free) | 5e-7 (intra-thrombus 2.5e-7, tortuosity 2) | cm²/s | PMC3640668 T1 | **B** |
| Observation window | 800 (and 100–300 s for first detectable activation) | s | in-silico precedent; citing review | **B** |
| Initiation criterion | clot height = 20 % of channel height | — | unattributed CFD paper | **C** |

## 3. WHAT COULD NOT BE PINNED DOWN

Needs journal access (ahajournals, PubMed/PMC and the Caltech lab PDF are all network-blocked here):

1. **Shen 2008's numeric critical shear rate.** Not in the abstract. Update (November 2026 citation check): search-engine snippets of the paper's Results, matched as an exact phrase on the journal page, read "The threshold shear rate in these experiments was approximately 25 s⁻¹ (Figure 2C)" for a 200 µm patch of NPP — **grade B** until Fig 2C itself is read. Other secondary figures (50, "20–70" s⁻¹) remain unconfirmed.
2. **TF surface density on Shen's patches** (molecules·µm⁻²). Only a secondhand "<~50" guess exists. Without it the boundary condition is unconstrained.
3. **Capillary diameters used** and which variable was clamped in the Q-invariance control (the "fixed Q, varied diameter" design is *our inference*, unsourced).
4. **Patch geometry**: axial stripe length vs disc diameter — matters directly for a 2-D channel.
5. **Fibrin/clot detection endpoint.** (The γ paired with the ~400 µm threshold, 40 s⁻¹, is now taken from snippets of the paper and of citing papers: T5, **grade B** until Fig 2D itself is read.)
6. **Dropped as unverifiable:** the ~27.5 s⁻¹ figure for a 0.2 mm patch, and the Bouchnita 2020 geometry (0.2 mm patch, 2 mm from inlet, 8 mm × 1 mm vessel, 0.009 mm wall cell). Use the last only as an unsourced placeholder.

## 4. Statement of reproduction (abstract-ready)

> We consider Shen *et al.* (2008) reproduced if the simulated channel, carrying the verified 43-reaction Hockin–Mann chemistry under advection–diffusion over a wall-bound tissue-factor patch, exhibits a sharp initiation/no-initiation boundary in wall shear rate rather than in volumetric flow rate: specifically, if a 200 µm patch in normal-plasma composition initiates thrombin burst at 5 s⁻¹ and fails to initiate at 40 s⁻¹ within an 800 s observation window; if that boundary is invariant (to within the solver's resolution) when the same wall shear rate is produced by different volumetric flow rates in channels of different diameter; if, at a fixed 40 s⁻¹, the threshold patch length falls between 200 and 400 µm; and if the threshold patch length increases monotonically with wall shear rate while collapsing toward the static 90–165 µm bracket as flow goes to zero. Agreement is assessed on the sign and the bracketing of these transitions, not on a single critical shear-rate value, which is not available from the published abstract.

## 5. CITATION CHECK, November 2026

Two independent checks against search-engine snippets of abstracts, PMC text and supplements
(journal full texts were not reachable from here). Everything in this section is **grade B**
until the papers themselves are read.

- **Shen F, Kastrup CJ, Liu Y, Ismagilov RF.** Arterioscler Thromb Vasc Biol 2008;28:2035–2041.
  doi:10.1161/ATVBAHA.108.173930. Results (exact-phrase snippet): the threshold shear rate for a
  200 µm patch of NPP was "approximately 25 s⁻¹ (Figure 2C)". Fig 2D: at a constant 40 s⁻¹ the
  threshold patch was approximately 400 µm, with a large variance in clot times near it. NPP is
  normal pooled platelet-poor plasma; platelet-rich plasma and whole blood behaved similarly.
  Their explanation: a high shear rate prevents initiation by removing activated coagulation
  factors from the patch. A supplement snippet gives about 210 s to initiation on a 200 µm patch
  at 5 s⁻¹ (sample not stated).
- **Kastrup CJ, Runyon MK, Shen F, Ismagilov RF.** PNAS 2006;103:15747–15752.
  doi:10.1073/pnas.0605560103. Patches ≥ 200 µm clotted and ≤ 50 µm did not in all 14
  experiments; 100 µm patches clotted in 4 of 14 (12–19 min); p_tr ≈ 100 µm; p is the diameter
  of a circular patch. Modular mechanism (autocatalytic production of activators, their linear
  consumption, clotting above a threshold concentration); threshold patch size set by a
  Damköhler number; their chemical analogue runs entirely in solution.
- **Kastrup CJ, Shen F, Runyon MK, Ismagilov RF.** Biophys J 2007;93:2969–2977.
  doi:10.1529/biophysj.107.109009. Clotting on patches ≥ 165 µm, not on ≤ 90 µm.
- **Okorie UM, Denney WS, Chatterjee MS, Neeves KB, Diamond SL.** Blood 2008;111:3507–3513.
  doi:10.1182/blood-2007-08-106229. EC50 of 3.6, 8.4 and 10.2 molecules-TF/µm² at 100, 500 and
  1000 s⁻¹, from platelet (GPIbα) and fibrin(ogen) staining after 5 min of whole blood, treated
  with corn trypsin inhibitor, over collagen/lipidated-TF microarrays.
- **D(thrombin) = 6.47e-7 cm²/s:** arXiv:2512.12859 (Echeverría-Ferrero, Moreno & Ellero,
  preprint, December 2025), Table C3 (D_IIa). An estimate from molecular mass (Young, Carroad &
  Bell, Biotechnol Bioeng 1980;22:947–955), used in earlier coagulation models; not a
  measurement.
- **800 s window:** used as the simulation reference by Bouchnita et al., PLoS One
  2020;15:e0235392 ("coagulation is initiated at an early time before t = 800 s").
- **2 nM thrombin as clot time:** Danforth CM et al., PLoS One 2012;7:e30385.
- **Prior models:** Beltrami & Jesty, Math Biosci 2001;172:1–13; Fogelson & Kuharsky, J Theor
  Biol 1998;193:1–18; Kuharsky & Fogelson, Biophys J 2001;80:1050–1074; Shibeko et al., BMC Syst
  Biol 2010;4:5; Bouchnita et al., PLoS One 2020;15:e0235392; Elizondo & Fogelson, Biophys J
  2016;111:2722–2734 (TF density on activated, intact endothelium; not a patch-size study).
- **Hockin MF, Jones KC, Everse SJ, Mann KG.** J Biol Chem 2002;277:18322–18333 (34 species,
  42 rate constants); SBML: BioModels BIOMD0000000335.
