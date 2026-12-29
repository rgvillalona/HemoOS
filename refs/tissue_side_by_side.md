# The model's sizes beside human glioblastoma tissue

Written 29 December 2026. Published measurements in human glioblastoma are set beside figures the
model had already produced. Nothing was run for this note, and nothing in `src/` or `scripts/`
changes. One comparison, in section 6, is still to be made; its rule is written here first.
(It was made later the same day, after this note was pushed: `refs/tissue_geometry_result.md`.)

**In short.** What goes into the model (how wide its vessels are, how far apart, how many carry a
clot, how much oxygen they bring) lies inside or at the edge of what was measured in human
glioblastoma, with two exceptions. The abstract's scenario blocks half the vessels, and the
largest share counted in living tumour was 43%. And the default oxygen level at a vessel, 60 mmHg,
is above what was found beside most vessels in two of three glioblastomas. Of what comes out of
the model, the distance that oxygen reaches is of the same order as the one remark that tissue
gives. The share of living tissue short of oxygen is inside the measured range for the 140 um
array with the rat values or with half its vessels blocked, below it for every array when all
vessels are open with the default values, and above it for the wider arrays otherwise. The
measurements are too loose to test either. One tissue finding does not support the model: across
96 tumours the number of clots did not go with the necrotic share. All of this is a comparison
of sizes after the fact. It is not a validation, and no prediction was tested.

## 1. Why, and what kind of comparison this is

Until today the repository said that nothing had been compared with glioblastoma tissue
(`docs/verification.md`), and the step 5 notes name the distance from a perfused vessel at which
necrosis begins in glioblastoma sections as a measurement that could decide (section 9, item 2).
This note collects what studies of human tissue give and sets the model beside it.

The model's figures below were all computed before this reading: they are in `expected/` and in
the notes of steps 3 and 5 (the densities in table 1 are plain geometry). But which figure is set
beside which was chosen with both in view, and two of the papers had been used before: the 78 um
array was chosen from Yoshii and Sugiyama's distance, and the APS side used Prayson's share to fix
a TF length. So nothing here can count as a test that was passed. The words used are: inside the
range, at the edge, outside, same order of size, fits in kind, not supported, cannot be told.

No measurement was found, in human glioblastoma, of the distance from a perfused vessel at which
necrosis begins. The search was short and is recorded in section 7.

## 2. What was read, and how far

| Source | Tissue | How far it was read |
|---|---|---|
| Tehrani M, Friedman TM, Olson JJ, Brat DJ. Brain Pathol 2008;18:164-171 | 297 tumours of the central nervous system, among them 60 newly diagnosed glioblastoma resections | full text (PMC2610479): methods, results, tables and legends word for word; the end of the discussion as a summary |
| Prayson NF, Angelov L, Prayson RA. Ann Diagn Pathol 2009;13:291-296 | 96 resected glioblastomas | abstract only |
| Evans SM et al. Radiat Res 2008;170:677-690 | six brain tumours given the hypoxia marker EF5 a day before surgery, three of them glioblastomas | full text (PMC2629387), without its figures |
| Mayer A et al. Int J Oncol 2012;41:1260-1270 | whole sections of 11 glioblastomas and 10 anaplastic astrocytomas | full text (PMC3583842), without its figures |
| Yoshii Y, Sugiyama K. Cancer Res 1988;48:2938-2941 | 22 gliomas of all grades, normal white matter of 7 patients | abstract only |
| Brat DJ et al. Cancer Res 2004;64:920-927 | 234 pseudopalisades from 85 glioblastomas | abstract only; the paper could not be reached |

All six were found through PubMed. The texts came through reading tools that return the words and
the tables of a paper but not its figures.

## 3. Side by side

| Quantity | Human glioblastoma tissue | The model | Reading |
|---|---|---|---|
| Width of the vessels that clot | 20 to 400 um, mean 87.4 +/- 11.4 um (SEM), 50 thrombosed vessels in five glioblastomas with abundant thrombosis; 40% of them in microvascular proliferation and 60% in stable vessels, of which more veins (70%) than arteries (30%) (Tehrani). All vessels, mean area of a profile: 548, 3330 and 3385 um^2 in three glioblastomas, each with a spread larger than the mean (Evans) | every vessel is 20 um across (a circle of 314 um^2) | at the lower edge |
| How close the vessels are | 127, 24 and 11 vessel profiles per mm^2 in three glioblastomas, three sections each (Evans). Mean distance between capillaries 77.8 +/- 15.9 um in the proliferating areas of 22 gliomas of all grades, against 123 +/- 4.2 um in normal white matter (Yoshii and Sugiyama, abstract) | 58.9 to 20.0 vessels per mm^2 in the abstract's arrays, 140 to 240 um apart; 189.8 in the 78 um array (table 1) | inside the range of the three tumours. The 78 um array was chosen from Yoshii and Sugiyama's distance and is denser than any of the three. A section counts vessels cut at every angle; the model's vessels are parallel and each crosses the plane once, so the two counts are not the same quantity |
| Share of the vessels that carry a clot | in the 66 of 96 resected glioblastomas that had thrombi: 1.1 to 42.9% of the blood vessels, mean 10.7%, counted in areas that were not necrotic (Prayson, abstract). Thrombosis in 92% of 60 resections, with 21.0 +/- 2.2 thrombosed vessels in a specimen that had any (SEM; range 1 to 60) (Tehrani) | the abstract's scenario, 350 um of TF on every vessel, blocks half: 50.9% of the scored vessels in the 78 and 140 um runs and 52.1% in the others. With 100 um of TF 3.1 to 3.6% are blocked, with 200 um 19.1 to 19.4% | the abstract's scenario is outside, above the largest share counted in living tumour. With 10 to 20% of the vessels blocked the arrays at 78, 140 and 180 um lose no tissue or almost none, and those at 220 and 240 um lose 2.1 and 6.2% (table 2) |
| Oxygen right beside a vessel | by the binding of EF5 within 10 um of each vessel, turned into oxygen by the authors' approximate scale: 20 mmHg or more beside 313 of 777 vessels in one glioblastoma, 272 of 308 in a second and 9 of 69 in a recurrent one; beside the others between 20 and 0.75 mmHg, beside two below 0.75 mmHg. Beside every vessel of the three other brain tumours, 20 mmHg or more (Evans, table 2) | 60 mmHg at the wall of every open vessel; 26 mmHg in the runs with the values measured in a rat carcinoma | the default is above what was found beside most vessels in two of the three glioblastomas; the rat value is nearer. In tissue the vessels differ from one another; in the model every open vessel is the same |
| How far oxygen reaches from a vessel | "a substantial distance", put at about 200 um, around some vessels of the recurrent glioblastoma, said of one image (Evans, legend of figure 3). Within 50 um of the vessels the marker rose with distance at about as many vessels as it fell, and the authors conclude that the distance to a vessel does not give the oxygen of the tissue (Evans). Tissue positive for GLUT-1 or CA IX lies farther from the nearest vessel than negative tissue, p = 0.003 for each; the distances are not in the text (Mayer) | around one open vessel oxygen falls below 7 mmHg at 80 um from the centre of the vessel and below 0.7 mmHg at 145 um, or at 50 to 107 um and 83 to 193 um over the ranges of the two least certain values (step 3 notes, section 6). With the rat values it falls below 0.7 mmHg at 88 um (`expected/aps_scale.txt`) | same order of size. No distance at which necrosis begins was measured in human glioblastoma, so the model's distance stays untested. Evans's data say that one distance for all vessels is the wrong picture |
| Share of the living tumour that is short of oxygen | area positive for a hypoxia marker, as % of the tumour area examined, gross necrosis left out, in 11 glioblastomas: GLUT-1 8.7 (0.5 to 15.9), CA IX 3.3 (0.4 to 11.3), HIF-1 alpha 1.3 (0.1 to 4.9) (Mayer, table II) | share of the scored tissue between 0.7 and 7 mmHg: 0.0% at every spacing with every vessel open and the default values; 9.3% at 140 um with the rat values; 11.2% at 140 um with half the vessels blocked; about a third at 180 to 240 um with half blocked, and 41 to 83% there with the rat values and every vessel open (tables 3a and 3b) | cannot be matched level for level: the oxygen level at which these markers appear was not looked up, and 7 mmHg is the model's own choice. As sizes: every vessel open with the default values gives less than any of the eleven tumours; the 140 um array with the rat values, or with half its vessels blocked, is inside their range; the wider arrays give about twice the largest, or more |
| Where necrosis lies, and whether more clots go with more necrosis | distorted, degenerating or thrombosed vessels in the centre of more than half of 234 pseudopalisades (Brat, abstract). Of the glioblastoma specimens with thrombosis 99% had necrosis; thrombosed vessels are "often present in the regions of" pseudopalisading necrosis, said in a legend without a count (Tehrani). The necrotic share of the resected tumour ran from under 5% to 90%, and "There was no correlation between the number of microscopic thrombi and the percentage of resected tumor that was necrotic" (Prayson, abstract) | necrosis lies only in the territory of blocked vessels (checked in every run with the default values) and grows with the share of vessels blocked (table 2) | the place fits in kind. The dependence is not supported: it did not show from tumour to tumour. That count left out the necrotic areas, which is where the vessels that the model holds responsible would lie, and tumours differ in how close their vessels are, so it does not refute the dependence either |

**Not used: the widths of pseudopalisades.** The step 3 notes give width classes from Brat et al.
(under 100 um, 200 to 400 um, over 500 um, with shares of central and thrombosed vessels). Those
came from a search summary. The paper is not in PubMed Central, its publisher's pages cannot be
reached from the session that wrote this, and the abstract does not carry them. They are not
checked and are left out here. The model's own core widths (146 to 335 um for spacings of 240 to
300 um, step 3 notes) can be set beside them once the paper has been read.

## 4. The model's figures

From the saved array reports, by `refs/tissue_side_by_side_working/tables.py` (its output is in
`tables.txt` beside it). The density is 2 / (sqrt(3) s^2) for vessels s apart on a hexagonal
lattice; everything else is copied from the reports.

Table 1. The arrays (default oxygen values).

| Spacing (um) | Vessels in the array | Vessels per mm^2 | Draws | Saved report |
|---|---|---|---|---|
| 78 | 61 | 189.8 | 160 | `expected/step3_array_78_cv0.7_n160.txt` |
| 140 | 61 | 58.9 | 160 | `expected/step3_array_140_cv0.7_n160.txt` |
| 180 | 37 | 35.6 | 88 | `expected/step3_array_n88.txt` |
| 220 | 37 | 23.9 | 88 | `expected/step3_array_220_cv0.7_n88.txt` |
| 240 | 37 | 20.0 | 88 | `expected/step3_array_240_cv0.7_n88.txt` |

Table 2. Necrotic share of the scored tissue (%), mean and range over the distinct sets of
blocked vessels, by the share of the 19 scored vessels that are blocked (default oxygen values).
With 19 vessels, "10 to 20" means 2 or 3 of them. The tissue mean of 10.7% is 2 of 19.

| Vessels blocked (%) | 78 um | 140 um | 180 um | 220 um | 240 um |
|---|---|---|---|---|---|
| 0 to 10 | 0.0 (0.0-0.0) | 0.0 (0.0-0.0) | 0.0 (0.0-0.0) | 0.0 (0.0-1.1) | 1.3 (0.0-2.6) |
| 10 to 20 | 0.0 (0.0-0.0) | 0.0 (0.0-0.0) | 0.0 (0.0-0.1) | 2.1 (0.0-7.4) | 6.2 (3.6-10.6) |
| 20 to 30 | 0.0 (0.0-0.0) | 0.0 (0.0-0.4) | 0.3 (0.0-3.5) | 6.6 (1.2-13.8) | 13.1 (8.3-18.6) |
| 30 to 40 | 0.0 (0.0-0.0) | 0.0 (0.0-2.9) | 1.5 (0.0-7.5) | 13.7 (6.1-20.9) | 21.4 (15.4-27.2) |
| 40 to 50 | 0.0 (0.0-0.0) | 0.2 (0.0-10.0) | 5.4 (0.0-17.8) | 23.6 (16.0-33.1) | 31.8 (25.8-38.7) |
| number of sets in each row | 114/105/135/145/173 | 114/105/135/145/173 | 47/55/72/81/87 | 47/55/72/81/87 | 47/55/72/81/87 |

Table 3a. Default oxygen values (60 mmHg at the wall of an open vessel). Shares of the scored
tissue (%). "Half blocked" is the row for a TF length of 350 um, the mean over the draws.

| Spacing (um) | every vessel open: below 7 mmHg, not necrotic | every vessel open: necrotic | half blocked: below 7 mmHg, not necrotic | half blocked: necrotic |
|---|---|---|---|---|
| 78 | 0.0 | 0.0 | 0.0 | 0.0 (0.0-0.0) |
| 140 | 0.0 | 0.0 | 11.2 | 1.4 (0.0-24.1) |
| 180 | 0.0 | 0.0 | 33.0 | 12.3 (0.0-48.2) |
| 220 | 0.0 | 0.0 | 31.6 | 32.0 (7.4-68.6) |
| 240 | 0.0 | 0.0 | 33.9 | 39.9 (14.3-75.0) |

Table 3b. Oxygen values measured in a rat carcinoma (26 mmHg at the wall). Shares of the scored
tissue (%). The 78 um report has 16 draws, the others as in table 1.

| Spacing (um) | every vessel open: below 7 mmHg, not necrotic | every vessel open: necrotic | half blocked: below 7 mmHg, not necrotic | half blocked: necrotic |
|---|---|---|---|---|
| 78 | 0.0 | 0.0 | 17.8 | 0.8 (0.0-7.3) |
| 140 | 9.3 | 0.0 | 48.5 | 32.9 (5.3-71.2) |
| 180 | 82.7 | 0.0 | 38.3 | 53.7 (27.2-85.6) |
| 220 | 52.0 | 37.2 | 23.7 | 71.2 (55.2-90.7) |
| 240 | 40.7 | 50.4 | 19.2 | 76.5 (63.8-92.3) |

## 5. What this changes, and what may be said

1. **Show the model at the shares of clotted vessels that were counted.** Table 2 does it from
   runs already saved. With 10 to 20% of the vessels blocked no tissue is lost at 78 and 140 um,
   at most 0.1% at 180 um, 2.1% (0.0 to 7.4) at 220 um and 6.2% (3.6 to 10.6) at 240 um. The
   abstract's necrosis, 1.4% at 140 um and 39.9% at 240 um with more draws, belongs to half the
   vessels blocked. Whether shares that high occur in a patch of tissue that then dies, the
   counts cannot say, because necrotic areas were left out of them.
2. **Show the runs with the rat oxygen values beside the default ones.** In two of three human
   glioblastomas the tissue beside most vessels was below 20 mmHg. The default of 60 mmHg is
   above that. The rat values are nearer, but they are from a rat carcinoma, not from a glioma.
3. **Say that the vessel is small.** The vessels found clotted are 87 um across on average; the
   model's are 20 um, the smallest that were found clotted.
4. **What is untested stays untested:** the distance at which necrosis begins, whether the
   start of clotting blocks a vessel (step 4; its fibrin part was set against a flow experiment
   the same day and gels too easily there, `refs/fibrin_experiment_results.md`), and whether
   more clots mean more necrosis.

May be said:

- The vessel spacings of the abstract's arrays are inside the range counted in three human
  glioblastomas.
- The distances over which oxygen falls in the model are of the same order as the little that
  human tissue gives, which is one remark of about 200 um.
- With the share of clotted vessels that was counted in living glioblastoma, about one in ten,
  the model's arrays lose little or no tissue. The abstract's figures are for half the vessels
  blocked.
- In human glioblastoma, tissue right beside many vessels is short of oxygen (Evans et al. 2008).
  The model's default vessel is better supplied than that.

May not be said:

- That the model was validated against glioblastoma tissue, or that it predicts necrosis in a
  glioblastoma.
- That tissue shows necrosis beginning at some distance from a vessel. No such measurement was
  found for human glioblastoma.
- That more clots go with more necrosis in tissue. The one study found here that looked saw no
  correlation.
- Any figure of Prayson et al., Yoshii and Sugiyama or Brat et al. as read in the paper. Only
  their abstracts were read.

## 6. One comparison still to be made, with its rule written first

Mayer et al. measured three things in whole sections of 11 glioblastomas that a regular array
also has: the mean distance between capillaries (ICD), and the share of the tumour area that is
more than 80 um and more than 120 um from the nearest vessel (DLF80 and DLF120). Their values are
in figure 5 of the paper. That figure has not been looked at. The text says only that the mean
distance was "slightly larger" in glioblastomas than in anaplastic astrocytomas, that its spread
was larger and that both shares were "approximately twice as large". No value of any of the three
has been seen by the writer.

The arrays' own values follow from their geometry (`array_geometry.py` in the working folder;
each share is computed by a formula and by counting grid points, and the two agree within 0.05
points):

| Spacing (um) | ICD (um) | DLF80 (%) | DLF120 (%) | farthest point from a vessel wall (um) |
|---|---|---|---|---|
| 78 | 79.4 | 0.0 | 0.0 | 35.0 |
| 140 | 145.6 | 0.0 | 0.0 | 70.8 |
| 180 | 188.0 | 9.3 | 0.0 | 93.9 |
| 220 | 230.1 | 39.3 | 0.0 | 117.0 |
| 240 | 251.2 | 49.0 | 1.6 | 128.6 |

The same for regular arrays at other spacings, which were not run:

| Spacing, not run (um) | ICD (um) | DLF80 (%) | DLF120 (%) | farthest point from a vessel wall (um) |
|---|---|---|---|---|
| 60 | 59.7 | 0.0 | 0.0 | 24.6 |
| 100 | 103.1 | 0.0 | 0.0 | 47.7 |
| 120 | 124.4 | 0.0 | 0.0 | 59.3 |
| 160 | 166.8 | 0.3 | 0.0 | 82.4 |
| 200 | 209.1 | 26.5 | 0.0 | 105.5 |
| 260 | 272.3 | 56.5 | 9.3 | 140.1 |
| 280 | 293.3 | 62.5 | 21.8 | 151.7 |
| 300 | 314.4 | 67.4 | 31.9 | 163.2 |
| 350 | 367.0 | 76.0 | 50.0 | 192.1 |
| 400 | 419.6 | 81.6 | 61.7 | 220.9 |

A regular array has no tissue farther than 80 um from a vessel wall up to a spacing of 155.9 um,
and none farther than 120 um up to 225.2 um.

ICD is taken as Mayer et al. define it: the diameter of the circle that has the area of one
vessel's territory less the vessel itself. Distances are from the vessel wall. The shares are of
the whole territory, the vessel included; leaving the vessel out raises them by a third of a
point at most.

**What will be read from the figure,** for the glioblastomas only and for each of the three
measures: the lowest and the highest value drawn (points drawn apart from the whiskers count),
the two ends of the box and the line in it, each as closely as the axis allows. If the figure is
not a box plot, the centre and the spread it draws are read instead, and the report says so.

**The calculation.** Each value read is turned into the spacing of the regular array that has the
same value, with `array_geometry.py match` followed by the values. A share of zero fits every
array up to 155.9 um (DLF80) or 225.2 um (DLF120) and is reported so.

**The rule.** For each measure, by the spacing that fits the line in the box:

- below 140 um: glioblastoma tissue is closer-set than the abstract's arrays in that measure;
- 140 to 240 um: inside the abstract's arrays, and the nearest of the four is named;
- above 240 um: wider-set than the abstract's arrays.

A line at a share of zero counts as inside: the 140 um array has no tissue beyond 80 um either,
and three of the four have none beyond 120 um. The abstract's arrays are called like glioblastoma
tissue in their geometry if the line is inside in all three measures, like it in part if in one
or two, and unlike it if in none. The spacings that fit the two ends of the box and the lowest
and the highest value are reported beside this, without a verdict.

**What the writer expects,** without much confidence. ICD: the line between 70 and 140 um, which
fits arrays 69 to 135 um apart, so closer-set than the abstract's arrays, with the 78 um array
inside the range of the tumours. DLF80: the line between 5 and 30%, which fits arrays 174 to
205 um apart, so inside. DLF120: the line between 1 and 15%, which fits arrays 237 to 269 um
apart, so at the upper edge or above it. In all: like it in part. The reasons are three. Yoshii
and Sugiyama found 77.8 um with the method that Mayer et al. adapted. A mean over vessels counts
crowded places more often than empty ones. And the tissue that showed a hypoxia marker was 1 to
9% of the area on average, which should be of the order of the tissue far from vessels. If the
figure shows this, tissue is like the closer arrays by its mean distance and like the wider ones
by its tissue far from vessels. A regular array cannot be both, because it has neither crowded
nor empty places (limitation 5 in the step 3 notes), and the gap between the two spacings is a
measure of what it leaves out.

**What it can show.** Which regular spacing glioblastoma tissue is like, by each measure, and
whether the spacings of the abstract are among them. That matters because the model's necrosis
runs from 1.4% to 39.9% over those spacings. It tests the geometry that is put in. It does not
test the clotting rule, the oxygen values or the necrosis.

**What weakens it.** In a section the distance to the nearest vessel is measured in the plane of
the cut; a vessel just above or below the plane does not count. In the model the vessels are
parallel and the plane holds all of them. So the tissue's shares are upper limits of the true
ones, and the comparison leans towards wider arrays. The tissue areas exclude gross necrosis, so
they describe tumour that was still alive. Eleven tumours from one hospital, read off a figure:
the result will be rough.

**Order.** This note is committed and pushed first. Then the figure is read, by eye, and the
result is written into its own note whatever it says, with the values read, so that anyone can
check them against the figure.

(Added afterwards, nothing above changed: the figure was read on 29 December 2026 after the
push. By the rule above the abstract's arrays are like glioblastoma tissue in part: the line is
inside in one measure of three. The values read and the rest are in
`refs/tissue_geometry_result.md`.)

## 7. Sources, and what was not read

According to PubMed:

- Tehrani M, Friedman TM, Olson JJ, Brat DJ. Intravascular thrombosis in central nervous system
  malignancies: a potential role in astrocytoma progression to glioblastoma. Brain Pathol
  2008;18(2):164-171. PMID 18093251. https://doi.org/10.1111/j.1750-3639.2007.00108.x
- Prayson NF, Angelov L, Prayson RA. Microscopic thrombi in glioblastoma multiforme do not
  predict the development of deep venous thrombosis. Ann Diagn Pathol 2009;13(5):291-296.
  PMID 19751904. https://doi.org/10.1016/j.anndiagpath.2009.05.002
- Evans SM, Jenkins KW, Jenkins WT, Dilling T, Judy KD, Schrlau A, Judkins A, Hahn SM, Koch CJ.
  Imaging and analytical methods as applied to the evaluation of vasculature and hypoxia in
  human brain tumors. Radiat Res 2008;170(6):677-690. PMID 19138031.
  https://doi.org/10.1667/RR1207.1
- Mayer A, Schneider F, Vaupel P, Sommer C, Schmidberger H. Differential expression of HIF-1 in
  glioblastoma multiforme and anaplastic astrocytoma. Int J Oncol 2012;41(4):1260-1270.
  PMID 22825389. https://doi.org/10.3892/ijo.2012.1555
- Yoshii Y, Sugiyama K. Intercapillary distance in the proliferating area of human glioma.
  Cancer Res 1988;48(10):2938-2941. PMID 3359450. https://pubmed.ncbi.nlm.nih.gov/3359450/
- Brat DJ et al. Pseudopalisades in glioblastoma are hypoxic, express extracellular matrix
  proteases, and are formed by an actively migrating cell population. Cancer Res
  2004;64(3):920-927. PMID 14871821. https://doi.org/10.1158/0008-5472.can-03-2073

Details that matter for the table above:

- Tehrani et al. define thrombosis as "vascular occlusion by an organized deposit of fibrin and
  platelets that generally distended the vascular lumen". They count thrombosed vessels in the
  whole specimen and in ten high-power fields, not as a share of the vessels.
- Prayson et al. count "number of thrombi/blood vessels evaluated/10 high-power fields" in
  non-necrotic areas. How a thrombus was defined is not in the abstract.
- Evans et al. cut frozen sections 10 um thick and stained vessels for CD31. Their scale from
  EF5 binding to oxygen is headed "Approximate Conversion". Two slides with more than 80%
  necrosis were left out. They did not measure perfusion.
- Mayer et al. cut paraffin sections 4 um thick and stained vessels for CD34. Gross necrosis was
  left out, small necroses were kept. Their 80 and 120 um were taken from a study of a glioma
  grown in mice and from a calculation, not measured in human tissue.

Not read: the figures of Evans et al. and of Mayer et al.; the papers of Prayson et al., of
Yoshii and Sugiyama and of Brat et al. beyond their abstracts.

The search for a distance at which necrosis begins (29 December 2026): one question to a search
service for papers, one set of eight keyword searches in an index of papers, and two searches in
PubMed. It turned up the papers of Evans et al. and Mayer et al. and nothing nearer. Not looked
at: spatial-transcriptomics studies of 2024 to 2026 that report distances between cell states,
necrosis and vessels, and a 2023 study of thrombosis in glioblastoma sections. A fuller search
could still find such a measurement.

Nobody but the writer has checked this note.
