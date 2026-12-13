# FEDSM 2027 notes: pulsatile flow from a stiffening aorta into brain capillaries

ASME Fluids Engineering Division Summer Meeting (FEDSM2027), Orlando, 1-4 August 2027.
Technical Paper Publication; Track 4 (Biomedical and Bio-Inspired Fluid Mechanics); Topic 4.4
(Microcirculatory Transport; 4.3 Cerebrovascular was the intended topic but 4.4 stayed selected).
Submission FEDSM2027-208583, started 8 December 2026 and finalized 9 December 2026 7:37 pm (site time;
the posted deadline was 8 December 11:59 pm ET; the site accepted the edit). One co-author is listed
on the form; check that this is intended. Form limits: 200-650 words. Acceptance notice 22 December 2026; full paper for review (at most 10 pages)
2 February 2027; paper acceptance 16 March 2027; final paper 4 May 2027. Fallback if the paper
slips: withdraw, or a presentation-only abstract by 31 March 2027.

This is a new side of HemoOS: the first that is not about tumours and the first with pulsatile
flow. CMBE was the one-vessel side (the clotting-onset rule); APS was the networks side (clot
cascades, anoxia, blood-borne oxygen). The abstract describes planned work; everything it
promises has to exist, verified, by 2 February.

## The abstract as submitted (FEDSM2027-208583, 539 words)

Submission FEDSM2027-208583, Track 4, Topic 4.4, Technical Paper Publication; status Complete
(submission record checked on 13 December 2026). This is the backup draft given at about 7:35 pm on
8 December, not the reviewed version below; it was left as submitted.

Title: Modeling Pulse Transmission From a Stiffening Aorta Into Brain Capillary Networks Along
Lenticulostriate and Pial Routes

Aortic stiffness predicts cardiovascular death: in a meta-analysis of 17 longitudinal studies, adjusted risk rose about 15% per 1 m/s of aortic pulse wave velocity. The brain receives high flow at low impedance, so a stiff aorta's pulse is thought to reach its microvessels and contribute to cerebral small vessel disease, a major cause of stroke and dementia. In a cohort of older adults, carotid flow pulsatility was inversely related to wave reflection at the aorta-carotid interface, and carotid pulsatility and aortic stiffness were associated with silent subcortical infarcts, white-matter damage and poorer memory. At 7 T, MRI now measures flow in perforating arteries wider than about 80 micrometers: their pulsatility is raised after lacunar stroke, and weaker damping of pulsatility from the middle cerebral artery into the lenticulostriate arteries is associated with more perivascular spaces in the basal ganglia.

The capillaries remain out of reach. No human imaging resolves how much of the pulse arrives there, or by which route. The closest model carried the pulse from the aorta into lenticulostriate and cortical arteriolar trees: deep arterioles sat at far higher pressure than cortical ones, yet with nearly equal flow pulsatility, and both trees ended in resistors before the capillaries. The mechanics also cut both ways: by transmission-line theory, wave reflection promotes pressure transmission but impedes hydraulic-energy transmission. Whether the weaker aorta-carotid reflection of a stiff aorta exposes capillaries to a larger pressure pulse or to more pulsatile energy is unresolved.

We extend HemoOS, our steady-flow microvascular network solver, to pulsatile flow. As in classical arterial-tree models, each vessel is a linear one-dimensional transmission line: Womersley impedance with a viscoelastic wall in the large arteries, and a distributed resistance-compliance line with diameter-dependent blood viscosity in small vessels, where inertia is negligible. At each cardiac harmonic, the network from a prescribed aortic inflow through capillary loops to a venous outflow is one sparse complex admittance system whose zero-frequency limit is HemoOS's Poiseuille solver. From the middle cerebral artery, two routes reach representative three-dimensional capillary lattices: lenticulostriate perforators into the basal ganglia, and the pial tree with penetrating arterioles and long medullary arteries into cortex and white matter. Microvessel transmural pressure is referenced to a pulsatile intracranial pressure.

Aortic stiffness, carotid stiffness and microvessel compliance are varied independently, so that the aorta-carotid reflection coefficient and aortic pulse wave velocity are decoupled. For each route and vessel class we compute the pressure pulse amplitude, the flow pulsatility index and the cycle-averaged oscillatory power dissipated, and, because the model is linear, transfer functions from aortic inflow to each capillary bed.

Womersley's exact solution for a single tube and a bifurcation with an analytic terminal load verifies the solver. A published one-dimensional benchmark measures the linearization error against nonlinear solutions and the model error against in vitro measurements in a silicone model of the arterial tree. Predicted damping is compared with phase-contrast MRI along the cerebral arteries of young and elderly adults and with 7-T MRI damping into lenticulostriate perforators.

The study will show where along each route the pulse is damped, whether pressure pulse or pulsatile energy reaches deep-brain capillaries more than cortical ones, and which measurable arterial property best predicts the pulsatile load on the microvessels that small vessel disease damages.

## The reviewed version (not submitted; carry its corrections into the full paper)

A review of the draft (nine reviewers, skeptic checks, final fact-check) changed, among smaller things:
- "their pulsatility is raised after lacunar stroke" -> "Their pulsatility was higher in patients with
  lacunar stroke than in controls" (Geurts 2019 compared groups once; "raised after" implies a change).
- "MRI now measures flow" -> "measures blood velocity" (7-T phase contrast measures velocity).
- "No human imaging resolves..." now opens with "Voxel-level MRI maps microvascular pulsatility, but the
  capillaries remain out of reach" (Federau 2013 and later voxel-level methods; a reviewer would raise it).
- "The closest model" -> "The closest model we found"; "resistors before the capillaries" -> "instead of
  capillaries"; "wave reflection promotes" -> "positive wave reflection promotes".
- The either/or "a larger pressure pulse or more pulsatile energy" was rewritten: with a stiff aorta the
  incident pulse grows while aorta-carotid reflection weakens; how much pressure pulse and pulsatile
  energy then reach capillaries along each route is the question.
- The zero-frequency claim: since build 1, HemoOS's steady solver takes one viscosity per segment, and
  a test checks that the pulsatile solver at zero frequency equals it; the submitted sentence now holds.
- Intracranial pressure: its pulse computed with a lumped craniospinal compliance.
- "so that the reflection coefficient and PWV are decoupled": it is the aortic and carotid stiffness that
  decouple them; microvessel compliance is a separate sweep.
- Verification wording: "Womersley's single-tube solution and an exact bifurcation solution"; MRI
  comparisons with each study's own definitions, including white-matter perforators (Geurts 2019).
Reviewed title (not used): Modeling Pulsatile Pressure and Energy Transmission from a Stiffening Aorta
to Brain Capillaries Along Lenticulostriate and Pial Routes.

## Build 1 (13 December 2026): the pulsatile network solver

New file `src/pulsatile.jl`; `network_flow` and `network_flow_cg` take one viscosity per segment.

- `womersley_impedance(r, omega; rho, viscosity)`: Womersley's series impedance per unit length.
  For alpha <= 4 a ratio of two power series that starts at Poiseuille's value (no cancellation at
  small alpha); above, a continued fraction for J1/J0 (no overflow at large alpha).
- `line_admittance(Zs, Ys, L)`: the exact two-port of a uniform line, `y1 = (x coth x)/(Z' L)`,
  `y2 = (x / sinh x)/(Z' L)`, x^2 = Z'Y'L^2 (even in x, so no branch question); a series for
  |x^2| < 0.01 so that capillaries do not lose digits.
- `harmonic_flow(net, omega; compliance, rho, viscosity, wall_time, open, inlet_pressure | inflow,
  outlet_pressure, outlet_impedance)`: one harmonic through a network with loops; complex dense LU;
  pressures, end flows, inflow and outflow, time-averaged power per segment, power balance.
- `compliance_from_wave_speed`, `wall_compliance` (thin wall), `womersley_number`, `bessel_j0j1`.
- Viscoelastic wall: Voigt, `Y' = i omega C' / (1 + i omega tau)`.

### Verification (43 new tests; 724 in all, all passing; Julia 1.10.4)

| Check | Result |
| --- | --- |
| J0(1), J1(1), J0(5), J1(5), ber(1), bei(1) against reference values | to 1e-13 or better |
| Womersley impedance against the same quantity summed in 256-bit arithmetic, alpha 1e-4 to 60 | relative error < 1e-12 |
| Low alpha: Poiseuille resistance and the 4/3 inertance; high alpha: inviscid limit | as theory |
| Separate radial finite-difference solution of oscillatory pipe flow (alpha 3 and 12) | converges to Womersley at second order (error ratio 4.0 when the grid is halved; 9e-6 and 2e-5 at 400 intervals) |
| Zero frequency against `network_flow`, uniform and per-segment viscosity, closed segments | pressures to 1e-12, flows to 1e-10 |
| `network_flow_cg` with a viscosity per segment against `network_flow` | 1e-9 |
| A uniform tube against its exact input impedance (1.2 and 12 Hz; 0.05 and 0.4 m; three loads) | 3e-16 at |gamma L| = 5.1 (0.8 wavelength) |
| The same tube in seven pieces | identical to 1e-10 |
| Matched end: no reflection, pressure falls by exp(-gamma L) | to 1e-10 |
| A capillary on the short-line series against the exact formula | to 1e-10 |
| A bifurcation against its exact input impedance, and the flow split | to 1e-10 |
| A honeycomb network at 1.2 and 30 Hz with a viscoelastic wall | power in = power lost + power out to 2e-16; every segment dissipates; flow residual 2e-16 |
| Time-averaged power of a harmonic is |Q|^2 Re(Z) / 2 | to 1e-12 |

Mutation check: six deliberately broken versions (a series coefficient, the sign of the
off-diagonal term, the sign of the wall's viscosity, the 1/2 of the time average, a truncated
continued fraction, the short-line series) each fail between 1 and 10 of the new tests.

## Still to build, in order (with what to cut if time runs short)

1. Time-domain synthesis: Fourier coefficients of a periodic inflow, waveforms at any node,
   pulsatility index, pulse amplitude, cycle-averaged oscillatory power by vessel class.
2. Diameter-dependent viscosity law (Pries and Secomb type). The formula must be copied from the
   primary source and checked against its published values before use.
3. The arterial path: aorta to carotid to middle cerebral artery from a published one-dimensional
   model whose parameters are openly available; prescribed aortic inflow; terminal impedances.
4. The two routes: lenticulostriate perforators off the M1 trunk; an idealized pial tree with
   penetrating arterioles and long medullary arteries; identical 3-D capillary lattices (the APS
   generators, rescaled to brain capillaries); venous outflow.
5. Intracranial pressure from a lumped craniospinal compliance (cut: prescribe its pulse instead).
6. A solver for large complex symmetric systems (COCG or nested reduction of each capillary bed to
   its two-port, which is exact for a linear model) if dense LU becomes too slow.
7. Benchmark (Boileau 2015) with its own wall and friction laws: linearization and model error
   (cut: one case instead of several).
8. Stiffness sweeps; MRI comparisons as trends with each study's definitions.

## Sources checked (PubMed unless noted)

- Vlachopoulos 2010, J Am Coll Cardiol 55:1318, doi:10.1016/j.jacc.2009.10.061 (PWV meta-analysis: +1 m/s, adjusted +15% CV mortality)
- O'Rourke & Safar 2005, Hypertension 46:200, doi:10.1161/01.HYP.0000168052.00426.65
- Mitchell 2011, Brain 134:3398, doi:10.1093/brain/awr253 (AGES-Reykjavik; carotid PI vs aorta-carotid reflection coefficient R = -0.66; check the coefficient's definition in its Methods before comparing)
- Geurts 2019, Stroke 50:62, doi:10.1161/STROKEAHA.118.022516 (7-T perforator PI; lacunar infarction vs controls)
- Bouvy 2016, NMR Biomed 29:1295, doi:10.1002/nbm.3306 (7-T perforator velocity and PI; vessels above 80 um; PI defined differently from Geurts)
- van den Kerkhof 2023, J Cereb Blood Flow Metab 43:937, doi:10.1177/0271678X231153374 (MCA to lenticulostriate damping factor vs perivascular spaces)
- Zarrinkoob 2016, J Cereb Blood Flow Metab 36:1519, doi:10.1177/0271678X16629486 (phase-contrast MRI damping, young vs elderly; aortic PWV not correlated with cerebral PI)
- Blanco, Mueller & Spence 2017, Stroke Vasc Neurol 2:108, doi:10.1136/svn-2017-000087 (full text read: lenticulostriate 8040 and posterior parietal 24040 vessels; terminals purely resistive; 30-50 um arterioles 91/58 vs 59/38 mmHg; arteriolar PI 0.433 vs 0.424)
- Kondiboyina 2020, Am J Physiol Heart Circ Physiol 319:H66, doi:10.1152/ajpheart.00733.2019 (reflection promotes pressure, impedes energy transmission)
- Aghilinejad 2020, Sci Rep 10:8784, doi:10.1038/s41598-020-65616-7; 2023, Am J Physiol Heart Circ Physiol 325:H1193, doi:10.1152/ajpheart.00314.2023 (aortic stiffening and pulsatile energy to a lumped brain)
- Federau 2013, PLoS One 8:e72856, doi:10.1371/journal.pone.0072856 (cardiac-gated IVIM: microvascular pulsatility in the human brain)
- Boileau 2015, Int J Numer Method Biomed Eng 31:e02732, doi:10.1002/cnm.2732; Matthys 2007, J Biomech 40:3476, doi:10.1016/j.jbiomech.2007.05.027
- Wardlaw 2019, Lancet Neurol 18:684, doi:10.1016/S1474-4422(19)30079-1
- Prior models to cite (OpenAlex): Zilves 2025 PLoS Comput Biol doi:10.1371/journal.pcbi.1013459; Zhao 2026 Microcirculation doi:10.1111/micc.70049; Pan 2014 J Biomech Eng doi:10.1115/1.4025879; Pan 2022 Microvasc Res doi:10.1016/j.mvr.2021.104259; Frasch 1996 Am J Physiol doi:10.1152/ajpheart.1996.270.1.h376
- Found by reviewers, not yet checked here: Rundfeldt et al., ISMRM 2024 abstract 2204 (pulsatile 1-D synthetic cortical network with capillaries, not coupled to the aorta); Perdikaris 2015 Ann Biomed Eng doi:10.1007/s10439-014-1221-3 (fractal-tree closures).
