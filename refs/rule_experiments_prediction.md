# The clotting rule against two published flow experiments: the scoring, written before the papers are read

1 January 2027. No simulation is run for this note and none is needed to score it: the rule's
calls are a formula, and the two papers are read. This note is committed and pushed before
either paper is opened. Section 3 lists everything of the two papers that has been seen so far.

## 1. Why

Every later number stands on the rule of step 2: it decides which vessels clot in the arrays,
in the layouts and in the two mapped networks. The rule has been set beside one flow
experiment, Shen et al. (2008), and only through search-engine excerpts of that paper
(`refs/step2_targets.md`, sections 3 and 5): the paper itself has never been read. One number
of the model was fitted to one of its results. A second experiment from another laboratory,
Onasoga-Jarvis et al. (2014), varies the size of a TF surface, its TF content and the shear
rate in flowing plasma. It has never been set beside the rule. This note fixes, before either
paper is read, what will be read, how each condition will be scored and what will count as
agreement. The first scoring is reported whatever it says.

Not part of this note: the experiments without flow, which the model is known to fail
(`refs/step2_notes.md`, section 8), and Okorie et al. (2008), whole blood on collagen with TF,
which `refs/step2_notes.md`, section 10, sets beside the model from excerpts.

## 2. What is scored

The rule as the abstract states it (`refs/cmbe_record.md`): "Clotting starts when wall shear
rate (1/s) is below about 0.14 times TF-exposing length (um); 0.18 in 20 um vessels."

**The rule's call.** For a stretch of wall L um long that exposes TF, under a wall shear rate
of g 1/s: clotting starts if g is below 0.14 L, and does not start otherwise. L is measured
along the flow. 0.14 is for a channel 100 um or more across, which both experiments are
expected to have. If a channel turns out smaller, the result gives the call with 0.14 and with
0.18, and the call with 0.14 is the one counted.

**The model's own numbers behind it.** None is new.

| TF length, um | 100 | 200 | 300 | 400 |
|---|---|---|---|---|
| Threshold in a channel 200 um tall, 1/s | 14.6 | 28.0 | 41.4 | 54.5 |
| 0.14 L, 1/s | 14 | 28 | 42 | 56 |

The first three thresholds are in `expected/step2_cross_check.txt`; 54.52 is in
`refs/step2_notes.md`, section 1. In channels 100, 200 and 400 um tall a 200 um patch switches
at 28.79, 28.02 and 27.77 1/s (the same note, section 5). In a vessel 20 um wide the thresholds
are 19.4, 37.0, 71.7 and 140.1 1/s for 100, 200, 400 and 800 um of TF
(`expected/step3_array_140_cv0.7.txt`).

**What was fitted.** One number, the basal production of thrombin on the patch, so that a
200 um patch switches at 28 1/s: between the 5 1/s (starts) and the 40 1/s (does not start) of
Shen et al. for that patch. Those two outcomes are therefore built in.

**What the rule and the model say beyond the fit.** This is what the note tests.

1. The threshold shear rate is proportional to the TF length (the rule), or nearly so (a power
   of 0.95 in the model).
2. The wall shear rate decides, and not the flow rate.
3. The model, not the rule: the threshold shear rate rises as the 3/2 power of the TF content
   of the surface, if the basal production is proportional to the TF content and the
   amplification does not depend on it. If the amplification rose with it as well, the power
   would be 3. Both are in `refs/step2_notes.md`, section 10, item 3, written in November 2026.

The counts below score the formula. Where the model's own threshold would make another call
than the formula's, both calls are shown and the formula's is counted.

The abstract already gives the one place where the rule is known to be off: "The threshold
patch at 40 1/s is 290 um; Shen et al. measured about 400."

## 3. What has been seen of the two papers so far

**Shen F, Kastrup CJ, Liu Y, Ismagilov RF.** Threshold response of initiation of blood
coagulation by tissue factor in patterned microfluidic capillaries is controlled by shear
rate. Arterioscler Thromb Vasc Biol 2008;28:2035-2041. doi:10.1161/ATVBAHA.108.173930 (PubMed
18703776; not in PubMed Central; listed as free to read at the journal).

Seen: the abstract (PubMed), and search-engine excerpts of the text and of papers that cite it,
recorded in November 2026 in `refs/step2_targets.md`:

- normal pooled plasma on a 200 um patch: initiation at 5 1/s and none at 40 1/s (its Fig. 2A
  and 2B);
- "The threshold shear rate in these experiments was approximately 25 s-1 (Figure 2C)", for
  that patch;
- at a constant 40 1/s the threshold patch was about 400 um, with clot times that vary widely
  near it (its Fig. 2D);
- platelet-rich plasma on a 200 um patch: initiation at 20 1/s and none at 80 1/s;
- whole blood and platelet-rich plasma "showed similar behavior" (the abstract);
- the capillaries are round, and 200 um across in the runs with the 200 um patch;
- about 210 s to initiation on a 200 um patch at 5 1/s (an excerpt of the supplement), and
  about 100 to 300 s under flow (a citing paper's summary);
- the authors' explanation: a high shear rate removes activated factors from the patch.

Not seen: the text as a whole, any figure, any table, the supplement. Not known: which patch
lengths and shear rates were run and how many times each, the sizes of the capillaries, the TF
content of the patches, the observation time, how initiation was detected.

**Onasoga-Jarvis AA, Puls TJ, O'Brien SK, Kuang L, Liang HJ, Neeves KB.** Thrombin generation
and fibrin formation under flow on biomimetic tissue factor-rich surfaces. J Thromb Haemost
2014;12:373-382. doi:10.1111/jth.12491 (PubMed 24345079; not in PubMed Central; listed as free
to read at the journal).

Seen: the abstract (PubMed, 1 January 2027), and nothing else. It says that silica beads of
about 800 nm coated with TF were patterned into spots of 18 to 85 um; that normal pooled plasma
and plasmas deficient in factor VIII, IX or XI were perfused over beads with 0.08, 0.8 and 8
molecules of TF per um^2, at shear rates of 50 to 1000 1/s; and that fibrin deposition and
thrombin generation were measured by fluorescence microscopy. Fibrin was deposited on bead
spots "but not planar TF substrates at the same surface TF concentration". "There was a
threshold spot size and a shear rate dependent TF concentration that was necessary to support
fibrin polymerization." Factors VIII and IX mattered little at 8 molecules per um^2 and were
essential at 0.8; factor XI mattered at both.

Not seen: which spot sizes, TF contents and shear rates gave fibrin or thrombin and which did
not; the size of the channel; the observation time.

Nothing else of either paper has been read for this project.

## 4. How the papers will be read

1. After this note is pushed, the author downloads each paper's file from its journal, with
   the supplement if there is one, and gives it to a session.
2. The whole paper is read: the text, the tables, the captions, and the figures as pictures.
3. Every condition found is listed: the fluid, the TF surface (its kind, its length along the
   flow, its TF content if given), the wall shear rate as the paper gives it, the channel, the
   number of runs and how many of them initiated if given, the outcome, the time if given, and
   where in the paper it stands.
   A value printed in the text or in a table is taken as printed. A value read off a figure is
   marked "read from the figure", with how closely it could be read.
4. The list is made twice, in two separate readings, and the two lists are compared before
   anything is counted. Where they differ the paper is read again and the difference is
   reported.
5. No condition is left out after its outcome has been seen. A condition that cannot be read
   well enough to put it in a class is listed as "not readable" and is not counted. The result
   says which figure it is in, so that the author can look.
6. If the data of a paper do not fit a question as it is written here, the result says "cannot
   be scored as written", and why. The question is not rewritten after the look. Another
   reading may be put beside it, marked as made after the look.

## 5. Part A: Shen et al. 2008

**The outcome of a condition**, by the paper's own criterion for initiation and within its own
observation time:

- started: every run reported for it initiated, or a clot time is given and no failure is
  reported;
- did not start: no run initiated;
- mixed: some runs did and some did not, or the authors call the condition the threshold;
- not readable.

**Built in by the fit:** normal pooled plasma on a 200 um patch at 5 1/s or less, or at
40 1/s or more. Every other condition is "not built in". A condition whose outcome section 3
already gives is marked "seen before", and every count is given twice: with those and without.

**Question A1, the clear calls.** For every condition of normal pooled plasma that started or
did not start: is the rule's call the same? It is counted as n of m over the conditions that
are not built in. The built-in ones are counted apart. The count is also given for the patch
lengths other than 200 um alone: the fit does not touch those at all. The direction of each
miss is given: the rule starts clotting where the experiment had none (its threshold is too
high there), or the reverse.

**Question A2, the threshold points.** A threshold point is a condition that was mixed, or a
threshold that the authors state as a number: a shear rate for a patch, or a patch length at a
shear rate. A point given both ways is one point. For each, the factor between the rule's
threshold and the point is given: 0.14 L over the shear rate, which is the same number
whichever way the point was found. Within a factor of 1.25 either way the point is "on the
line"; within a factor of 2, "near the line"; beyond that, "off the line". A threshold point of
the 200 um patch in normal pooled plasma is the fitted point: its factor is given and not
counted.

The 1.25 is not a measured tolerance. The abstract says "about 0.14"; the model's own
thresholds are 0.136 to 0.146 times the length; and the fit was set 12% above the figure that
the excerpts give for the paper. 1.25 covers those together. Both bands were set knowing the
one threshold point that section 3 gives for another patch length, which is a factor of 1.40
from the line: the first band leaves it out and the second holds it. The factor itself is
always given.

**Question A3, the power.** The rule says that the threshold rises as the first power of the
length. The clear outcomes in normal pooled plasma allow a range of powers: every b for which
some line g = a L^b has each condition that started below it and each that did not start on it
or above it. All the clear outcomes are used, the built-in ones too, because the constant a is
left free. Section 9 says exactly how the range is found. It is given as it comes out.

- A3 holds: the range is bounded on both sides and 1 is inside it.
- A3 fails: 1 is outside the range.
- A3 is not measured: anything else.

The result also says whether 0.95, the model's power, is inside the range, and gives the power
through the threshold points of the shortest and of the longest patch.

**The marks for Part A** (normal pooled plasma, conditions that are not built in):

- **agrees**: every clear call is right, every threshold point is on the line, and A3 does
  not fail;
- **agrees in part**: at least 3 in 4 of the clear calls are right, and every threshold point
  is on the line or near it;
- **does not agree**: anything else.

With fewer than 4 clear calls that are not built in, no mark is given: the counts and the
threshold points are reported as they are, with the words "too few conditions to mark".

**Other fluids.** Platelet-rich plasma, whole blood and any other fluid are scored in the same
three ways with the same 0.14, each by itself and outside the marks: the rule was fitted on
plasma without platelets, and the abstract says that platelets are absent. They are reported
as prominently as the marks, because a vessel carries whole blood.

**Shear rate or flow rate.** The rule uses the shear rate alone. Where the paper has two
conditions with one shear rate and different flow rates or capillary sizes, or with one flow
rate and different shear rates, the result says whether their outcomes go with the shear rate.
Those conditions are in the count of A1 like any other.

**Times.** Clot times are listed and not scored. The model is known to start within seconds
where experiments report minutes (`refs/step2_notes.md`, section 9).

## 6. Part B: Onasoga-Jarvis et al. 2014

The rule was fitted to patches whose TF content is not known (`refs/step2_targets.md`, section
3, item 2), and this experiment gives its TF content in molecules per um^2. So Part B gives
no mark for the height of the rule's line: it counts it (question B0). The marks of Part B are
for how the threshold moves with the size of the spot, the shear rate and the TF content.

**The rule with its own constant (question B0).** For spots of 18 to 85 um, 0.14 L is 2.5 to
12 1/s, and every shear rate that was run is 50 1/s or more. So the rule as the abstract states
it calls "does not start" at every bead-spot condition of this experiment. The abstract of the
paper already says that fibrin formed on bead spots. So it is known before the paper is read
that on those spots clotting starts at shear rates at least 4 times higher than 0.14 L allows
(50 against 12). The constant 0.14 belongs to the surface that it was fitted to: smooth patches
whose TF content is not known. The result counts the rule's calls with 0.14, on the bead spots
and on the planar TF apart, and gives the largest factor by which a condition that started lies
above 0.14 L. For planar TF the call depends on the length of the TF surface along the flow,
which the abstract does not give. B0 has no mark.

**What is compared.** Normal pooled plasma on bead spots. The deficient plasmas are listed and
not scored: the model has one chemistry. L is the size of the spot along the flow, which for a
round spot is its diameter.

**The outcome of a condition:** whether thrombin was generated, by the paper's own statement,
where the paper gives that for the condition; otherwise whether fibrin was deposited. Both are
listed where both are given, and every count is made with each. "No fibrin" is a weaker sign
than "no thrombin" that clotting did not start: the abstract itself says that fibrin needs
shelter from the flow. The classes are those of Part A.

**Question B1, the directions.** Three statements that the rule and the model make whatever
their numbers are. With the other two things held the same: (a) if clotting starts at one shear
rate, it starts at every lower shear rate that was run; (b) if it starts on one spot, it starts
on every larger spot; (c) if it starts at one TF content, it starts at every higher one. The
pairs of conditions with clear outcomes that differ in one of the three things alone are
counted, and those that break a statement are listed.

- B1 holds: no pair breaks a statement.
- B1 nearly holds: no more than 1 pair in 10 does.
- B1 fails: more than that.

Most models would pass B1, and the abstract already points the same way.

**Question B2, proportional to size.** As A3, for each TF content by itself: the range of
powers b that the clear outcomes allow for a line g = a L^b.

- B2 holds: at one TF content at least the range is bounded on both sides, and 1 is inside the
  range at every TF content.
- B2 fails: 1 is outside the range at some TF content.
- B2 is not measured: anything else.

**Question B3, the TF content.** The range of powers q that the clear outcomes allow for a
surface g = a r^q L^b, where r is the TF content: with b set to 1, and with b left free.

- B3 holds: with b set to 1 the range is bounded on both sides and 3/2 is inside it.
- B3 fails: with b set to 1, 3/2 is outside the range.
- B3 is not measured: anything else.

The result also says whether 3 is inside the range, and gives the range with b left free.

**The marks for Part B:**

- **the scaling agrees**: B1, B2 and B3 all hold;
- **does not agree**: B1, B2 or B3 fails;
- **agrees in part**: neither of those, and B2 or B3 holds;
- **not measured**: anything else. That is reported in those words. It is not agreement.

The mark is given on the outcome as defined above: thrombin where the paper gives it, fibrin
otherwise. The same questions worked on thrombin alone and on fibrin alone are printed beside
it.

**Question B4, one curve for both experiments.** It is reported beside the mark and is not
part of it. The model's own form is g = 0.14 L (r / r0)^(3/2), where r0 is the TF content of
the patches that the rule was fitted to. A condition that started at L, g and r says that r0
is below r (0.14 L / g)^(2/3); one that did not start says that r0 is that or more. If some r0
satisfies every clear condition, the model's form can hold the whole experiment, and the
allowed range of r0 is given. If none does, the result says that the model's form cannot hold
the experiment. The range is then set beside the TF content of the patches of Shen et al., if
their paper gives it. If their paper names an earlier paper of the same laboratory for how the
patches were made, that paper is read for it, and named. Inside the range, or within a factor
of 3 of it: "the two experiments lie on one curve". Otherwise: "they do not, by a factor of
x". If the TF content of those patches cannot be found, the range of r0 is reported as what
the patches would need to have had. That is a fitted number and not a test.

**The smooth surface.** What the paper reports for planar TF is listed beside the bead spots,
condition by condition. The rule is for a smooth wall. If a smooth surface with the same TF
gave no fibrin where the rule starts clotting, the result says so, with the caution above
about fibrin as a sign. B4 is worked a second time with the planar conditions added.

## 7. What is uncertain in the comparison, written before the reading

1. **The excerpts may be wrong.** Everything in section 3 about Shen et al. beyond the
   abstract is an excerpt. The figures may show other numbers.
2. **A plane channel against a round capillary, a strip against a spot.** The model is a strip
   across a plane channel. Near the wall both channels are shear flows. A round spot loses
   thrombin sideways as well, which a strip does not. For a threshold set by how fast the flow
   carries thrombin off, the first power of the size is expected for a spot too, with another
   constant. That is the writer's reasoning and has not been computed.
3. **Several patches in one capillary.** If patches sit one after another in a capillary, the
   later ones see what the earlier ones made. Each is scored by itself and the result says so.
4. **Beads.** A spot of beads is rough at the scale of a um, and its TF is counted per area of
   bead. The rule has a smooth wall.
5. **Fibrin as the sign** (section 6).
6. **The observation time.** A condition that would have started after the paper stopped
   watching counts as "did not start".
7. **The other pathway.** Plasma that has touched glass or plastic can start clotting without
   TF, and the abstract of the second paper says that factor XI mattered. The model has TF
   alone.
8. **The 3/2 power** rests on two assumptions that have never been tested (section 2, item 3).
9. **TF counted by two laboratories** on two kinds of surface need not mean the same activity.
   B4 allows a factor of 3 for that, which is a guess.
10. **Few conditions.** An experiment of this kind has tens of conditions at most, and the
    ranges of A3, B2 and B3 may be wide.
11. **The reading** is done by a session that reads text and looks at pictures. Section 4 says
    what is done about that.

## 8. What the writer expects

From the excerpts alone. Part A: most of the clear calls that are not built in will be right,
because a patch much shorter than 290 um should not start at 40 1/s and a much longer one
should. The threshold point at 40 1/s, a patch of about 400 um, is a factor of 56/40 = 1.40
from the line: "near the line", not on it. So unless the figures differ from the excerpts, the
most that Part A can come to is "agrees in part". The two thresholds of the excerpts, 25 1/s
at 200 um and 40 1/s at 400 um, give a power of 0.68; but the range of A3 from the clear
outcomes will probably be wide enough to hold 1.

Part B: with its own constant the rule will be wrong wherever clotting was found on a bead
spot (B0), and that much is known already. No direction broken. The ranges of B2 and B3 will
probably not be bounded on both sides: the TF contents are ten times apart, and the 3/2 power
then moves a threshold 32 times, which is more than the whole range of shear rates that was
run (20 times). If so, the mark is "not measured". These are guesses. The reading decides.

## 9. The ranges of A3, B2 and B3, exactly

Take logarithms. For a power b, let S(b) be the largest value of log g - b log L over the
conditions that started, and N(b) the smallest over those that did not start. A line of power
b separates the two kinds when S(b) is below N(b). If one of the two kinds is missing, every
power separates them. The range of A3, and of B2, is every b from -1 to 4, in steps of 0.01,
at which that holds. With the TF content r the quantity is log g - q log r - b log L, and q
goes from -1 to 6 in steps of 0.01. Mixed conditions are left out. If no power on the grid
separates the outcomes, the result says that no power law does. If the range reaches an end
of the grid, it is "not bounded" on that side.

For B4 the quantity is log g - (3/2) log r - log L. Let S be its largest value over the
conditions that started and N its smallest over those that did not. If S is below N, every
constant c with log c above S and not above N separates them, and r0 = (0.14 / c)^(2/3).

The counting is done by `refs/rule_experiments_working/score.py`, which is committed with this
note. Its `selftest` runs it on made-up conditions only. The same numbers are worked a second
way before the result is written.

## 10. What may be said afterwards, and what changes

- Whatever the result, the abstract's numbers stay. They are the record of what was submitted.
- The sets of clotted vessels and the necrosis of every run do not depend on the rule's
  constant or on its power. Each run closes the vessels whose shear rate is below one
  threshold (`scripts/rule_in_array.jl`, `scripts/rule_in_layout.jl`,
  `scripts/rule_in_network3d.jl`), so each result belongs to a threshold in 1/s. What the rule
  adds is the TF length that goes with that threshold. If the experiment puts the threshold of
  a TF length elsewhere, the TF lengths quoted with the results move, and the results do not.
- If Part A **agrees**: the rule, with one number fitted to one patch, calls the other
  conditions of the flow experiment it was fitted to. Not: that it has been tested in whole
  blood, in a vessel or in a tumour.
- If Part A **agrees in part** or **does not agree**: that, with the direction and the size
  of the misses, in `refs/cmbe_record.md` and on anything that shows the rule. Where the
  experiment's threshold for a TF length differs from the rule's, the TF lengths of the
  results are given both ways.
- Part B is reported in the words of its mark, with which of B1, B2 and B3 held, failed or
  was not measured, and with the count of B0.
- Whatever Part B gives: the constant 0.14 is tied to the surface that it was fitted to,
  smooth patches whose TF content is not known. A wall with more TF, or a rough one, starts
  clotting at higher shear rates. In the model a TF length L at r times that TF content counts
  as a length of L r^(3/2). The TF content of a tumour vessel's wall is an input that the rule
  needs and that no run here has.
- A later step may fit the rule's constant or its power to these experiments. That would be a
  calibration and no longer a test, and it gets its own note.

## 11. The order of events

1. The author pushes this note.
2. The author gives a session the two papers.
3. The session reads them as in section 4 and writes `refs/rule_experiments_results.md`: the
   lists of conditions, the counts, the marks, and everything that this note says will be
   reported.
4. The author pushes that.
