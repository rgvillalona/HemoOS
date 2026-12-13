# HemoOS Step 2 review: actions

## 1. MUST FIX (major)

1. **The abstract (§10) presents fitted results as reproduced.** The 5/40 s⁻¹ bracket is the calibration target (calibrate_step2.jl bisects J_tf to 28 s⁻¹), and the (19, 40) bracket already assumes linear scaling. Rewrite §10 as: one fitted parameter plus three chosen ones (J_amp, K, n). What the model gives without fitting: control by wall shear rate rather than flow rate (28.79/28.02/27.77 s⁻¹ over 16× in Q), and a switch shear that rises with patch length. Drop "linearly" from the list of Shen results. Shen gives the direction only (T6).

2. **The fold and hysteresis come from the assumed n=2.** A control run with n=1 gave one steady state from both starts: Aw 22.8 / 16.4 / 13.7 nM at 10/25/40 s⁻¹. Change §1 and the §6 heading to "within the model, with assumed cooperative amplification". Add the n=1 result to §6. Optionally add an n=1 row to the tests.

3. **"Surface anchoring is required" (§7, §10) rests on one dissolved model at krate=0.5.** Reviewer runs at faster krate disagree with each other:
   - At k=5, the transition is steep (91→50 nM between 3.75 and 4.0 s⁻¹), continuous, and shows no hysteresis.
   - At k=15, area above A0/2 falls from 725 to 0 between 14 and 20 s⁻¹.
   - Another reviewer reports no jump at k=2, 5 and 20.

   The residence-time argument in §7 fails at k=5. Also, the 10× peak-drop test in compare_dissolved_switch.jl cannot pass by construction: the on/off ratio is at most about 1/α.

   Action:
   - Add a krate scan (0.5, 2, 5, 15, 50 s⁻¹) to compare_dissolved_switch.jl. Use an area metric and a test started from the on state.
   - Consider adding kinh to reduced.jl.
   - Rewrite §7 and §10 as: "at krate 0.5 the dissolved feedback gives a graded decline with no hysteresis; anchoring adds bistability". Delete "required" and "needs".
   - Fix the dead reference to `hysteresis_step2.jl` (line 3).

4. **The static-limit criterion fails and §1, §8 and §10 omit it.** Targets §4 and T10 require a flow/static ratio of 2–4×. The model gives 6–8 µm with no flow (effective 7–9 µm) against Kastrup's 90–165 µm: about 15× off, and a ratio of about 40×. Add a Limitations bullet. Scope §10 to Shen's flow experiments. State that targets §4 is only partly met; the 43-reaction premise is not met either.

5. **§7's "imply different TF densities" is unsupported.**
   - The two papers come from the same lab, and T10 assumes the same chemistry.
   - The 2-D strip geometry inflates the gap. A disc needs about 2.65× the strip width at a=3.5 µm, which brings 15× down to about 6×.
   - The model has no lag phase, while Kastrup's threshold is stochastic and depends on the observation window (T9).

   Change the heading to "one J_tf cannot fit both". List (a) TF density, (b) strip vs disc, (c) model class / no lag as candidate explanations. Drop "and in plain mass-transfer theory", or add it as a script. Drop "does not hinge on this model". Add strip-vs-disc to §8.

6. **The 40 s⁻¹ "off" result depends on the start-up protocol.** A no-flow interval of ≥1.5 s or a 5 s ramp switches a 200 µm patch on. A 1 s interval or a 2 s ramp does not. In §2, §5 and §10, state "steady flow at full shear from t=0" and add these robustness numbers. Do not describe the off-state basin as tiny: the off state survives a uniform 1.7× perturbation and flips at 2×.

7. **The model has no initiation time scale.** It crosses K within about 5 s and is steady within 20–85 s under flow. Experiments report 100–300 s, and 12–19 min for static patches. Add this to §8. Rewrite the end of §2, and say in §7 that the comparison with Kastrup is steady state vs time-limited. Optionally log the time to reach K.

8. **"Every run reached steady state well inside 800 s" is false.**
   - No-flow calibrated runs: 550–610 s.
   - Kastrup-tuned runs: up to about 3600 s; several stop with `reason=window`.

   No reported number changes: 21× stays (threshold between J0/21 and J0/21.5); 0.13 and 0.31 s⁻¹ hold to steady state. Rewrite the sentence with these times. Make `switches_on`, `switch_shear` and `static_switch_length` return or warn on `reason=="window"`, or re-run with a longer t_end.

9. **The grid-convergence claim "±1%" (§3) is wrong.** Upwind in x is first-order:
   - dx 10/5/2.5 µm at dy=2: 28.70 / 27.66 / 27.11 s⁻¹ (order ≈0.9).
   - dy 2→1 µm: +0.9%.
   - Continuum estimate: about 26.5–27 s⁻¹, so the default grid is 3–5% high (still inside 19–40).

   The patch also rounds to an odd number of cells: 199.8 / 203.3 / 201.8 µm on the three grids. Report the separate dx and dy refinements on a face-aligned patch. Align the patch to cell faces in `surface_vessel`, or weight wall flux by cell overlap.

10. **"Both J_amp values" (§2, lines 40–42) is overstated.** The 4e-4 runs used the old cell-average wall rule. The validate2 runs were killed, and patch length and height have two points or one each. The current code rejects J_amp=4e-4 at dy=2 µm (c·slope≈2.0). The washout shear differs: 56–80 s⁻¹ at 1e-4, still on at 120 s⁻¹ at 4e-4. Restate the claim with these qualifiers, or re-run at dy≈0.8 µm.

11. **Literature context is missing** (see §5 below). Cite the prior work and narrow the novelty claim to: a minimal one-parameter calibration, control by wall shear rate, the Leveque fold scaling, and the predicted washout window.

## 2. SHOULD FIX (minor)

- **Logs:**
  - validate3/c.txt is stale: it crashed in the old `static_switch_length`.
  - There is no part-e log.
  - surface.jl changed after all validate3 logs. d.txt still reproduces; the others are unchecked.

  Re-run parts c and e and save the logs. Add a dy=1 µm check for the no-flow bracket.
- **§6.3 "×3.0":** this came from the old J_amp=4e-4 scan with wide brackets. Replace it with the current numbers: J_tf/2 → 9.90, ×2 → 76.0, /4 → 3.40 s⁻¹, ratios 2.74–2.91 against a theoretical 2.83. Give the full scaling γ_c ∝ (J_tf·J_amp/K²)^{3/2}·L/D². Only that product is identified: halving J_amp → 9.62, K×√2 → 9.79. Add the assumption to prediction 3.
- **"Proportional to L":** the exponent is 0.93, and 2.38 per doubling in the Kastrup-tuned regime. Say "nearly linear".
- **Lumped fold formula:** present it as a scaling argument only.
- **Calibration target:** "19" should be 20–20.7. Say the 28 s⁻¹ target is a choice within (≈21, 40). Taking T5 at face value gives ≈21 s⁻¹ and moves the no-flow bracket by about 10% only.
- **Prediction 2:** the washout shear depends on J_amp and K (exists while k_m < J_amp/2K). Add a fibrin-readout caveat (use a fluorogenic substrate or GPRP). Optionally narrow the washout bracket to 56–68 s⁻¹ (verified by a shear step).
- **validate_step2.jl part_c comment:** `steady_rtol=0.0` does not disable early stopping. Fix the comment or add a flag.
- **18%→1% comparison:** it mixes J_amp values. Cite the like-for-like 16–19% at 1e-4, and note that the fitted J_tf depends on the wall rule.
- **§3 accuracy figures:** these are test tolerances (2%, 5%, 1e-10). 2.6e-14 has no source.
- **Citations:**
  - Kastrup 2007 gives 90–165 µm; Kastrup 2006 gives 100–200 µm.
  - Check the "43-reaction" count against Step 1 / BIOMD0000000335.

## 3. REFUTED (do not re-raise)

- The upper fold is not unreported: §6.2 and §9 give 56–80 s⁻¹.
- Hysteresis is not an artifact of the starting condition: a step from the 20 s⁻¹ on state gives an identical 15.76 / 13.33 nM.
- The 800 s window does not flip any reported number.
- d.txt is not stale in its results: the current code reproduces 27.77 / 28.11.
- The notes did not invent the 200–400 µm bracket: targets line 55 sets it.
- The off-state basin is not "40% above off": it holds to 1.7×.
- The static length does not scale as J_tf^-1/2; it scales roughly as J^-1.
- The flow/static mass-transfer gap is about 7×, not 26×, because of kinh.
- The Kastrup 2007 abstract neither supports nor refutes the TF-density hypothesis.
- Re-running no-flow with an 800 s window tests nothing.
- The dissolved-model calib logs do exist (calib/k1.0, k2.0, calib_flow), though the script that made them is missing.
- The fine scans of the dissolved model at krate=0.5 are smooth, and clean-start and on-start runs agree.

## 4. CHECKED AND FINE

- Fold condition and Leveque scaling algebra; the A≪K approximation is valid (A*/K=0.073).
- Wall reconstruction: sign, units, and contraction (c·slope=0.50).
- `max_flux_slope` (3√3/8·J_amp/K).
- CFL condition, wall-source dt limit, Lie splitting.
- Inlet and outlet boundary conditions; margins of 3 inhibition lengths.
- The steady-state detector does not stop early near the fold.
- Bisection is monotone.
- kinh = 0.02414 s⁻¹ and an inhibition length of 52 µm.
- All §5 spot values: 30.99 / 0.144 / 19.97 / 15.76 nM; 14.93 / 28.02 / 54.03 s⁻¹; ~292 µm; ×93 jump; H check 3.6%.
- Same-flow-rate pairing.
- No-flow 6 µm off / 8 µm on (reproduced).
- The dissolved-model series 124…47 nM.
- Residence time ≈0.7–2.9 s.
- The citations for Shen 2008, Kastrup 2006/2007, Okorie 2008 and Hockin 2002.

## 5. LITERATURE (cite, don't claim)

- **Surface/membrane autocatalytic switch with a patch-size and flow threshold:** Beltrami & Jesty, Math Biosci 2001;172:1–13.
- **Threshold depends on binding-site density:** Fogelson & Kuharsky, J Theor Biol 1998.
- **Surface-mediated control under flow:** Kuharsky & Fogelson, Biophys J 2001;80:1050.
- **Wall-bound feedback (FVIIa by FXa) plus flow washout sets onset:** Shibeko et al., BMC Syst Biol 2010;4:5.
- **TF-patch thresholds vs injury size and shear:** Bouchnita et al., PLOS ONE 2020;15:e0235392 (where its feedback acts is unverified). Also Elizondo & Fogelson, Biophys J 2016.
- **The groups' own explanation:** Shen 2008 and Kastrup 2006 propose a modular, Damköhler-type mechanism. Reconcile the dissolved-switch claim with it.
- **Prediction 3** has in effect already been tested: Okorie, Blood 2008;111:3507. EC50 rises 2.3× and 2.8× against the model's 2.9× and 4.6×. Frame it as a comparison with that data.
- **Prediction 1:** Shen 2008 already reports γ_crit rising with patch size. Only the "linear" part is new.