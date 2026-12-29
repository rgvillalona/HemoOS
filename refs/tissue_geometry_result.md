# Glioblastoma tissue beside the regular arrays, by three measures of geometry: the result

Written on 29 December 2026. The rule is in `refs/tissue_side_by_side.md`, section 6, and this
note does not change it. The rule was committed before the figure was looked at (commit 1cda7ba)
and was on GitHub from 23:23 UTC on 29 December 2026. The file of the figure was fetched at
23:32 UTC and opened then for the first time.

## In short

By the rule fixed beforehand, the abstract's arrays are **like glioblastoma tissue in part**.
The tissue falls inside the range of the abstract's arrays in one of the three measures.

| Measure | Line in the box | A regular array with that value | By the rule |
|---|---|---|---|
| ICD | 123.4 um | 119.0 um apart | closer-set than the abstract's arrays |
| DLF80 | 22.3% | 194.5 um apart | inside the abstract's arrays; nearest is the 180 um array |
| DLF120 | 12.3% | 264.4 um apart | wider-set than the abstract's arrays |

- **Three measures, three different arrays.** Going by the line in each box, the tumours are
  like a regular array 119 um apart in their mean distance between capillaries, like one
  194 um apart in their tissue farther than 80 um from a vessel, and like one 264 um apart in
  their tissue farther than 120 um. No regular array has all three. One with the tumours'
  mean distance has no tissue at all beyond 80 um from a vessel, and the values drawn for the
  tumours run from 8 to 40% of the area.
- **This is what was expected,** in each measure and in the verdict, and it was written down
  before the look. One point of the expectation was wrong: the 78 um array is not inside the
  range of these tumours. It is closer-set than every value drawn.
- **Of the arrays that were run, the one 180 um apart is nearest:** inside the range drawn
  for the tumours in two measures. What it lacks, like every regular array up to 225 um apart,
  is tissue beyond 120 um from a vessel. The lowest value drawn for the tumours is 3.3% of
  the area.
- **What this is.** A comparison of the geometry that is put into the model with one published
  figure of 11 tumours, by a rule fixed beforehand. It does not test the clotting rule, the
  oxygen values or the necrosis. No number of the abstract changes.

## 1. The figure, and what was read

Figure 5 of Mayer et al. is a box plot in two panels. Panel a, on an axis from 0 to 250 um,
has the mean of the distances between capillaries in a tumour (ICD-M) and their standard
deviation within a tumour (ICD-SD). Panel b, on an axis from 0 to 50% of the tumour area, has
DLF80 and DLF120. Grey boxes are the 11 glioblastomas. White boxes are the 10 anaplastic
astrocytomas, which were not read. Each box has a line in it and a whisker to each side. For
the glioblastomas nothing is drawn apart from the whiskers, so the ends of the whiskers are the
lowest and the highest value drawn. The article does not say what the box, the line and the
whiskers stand for; its legend and its paragraph on statistics were read word for word for
this. By the common convention the line is the median, the box holds the middle half of the
tumours, and a whisker ends at the lowest or the highest tumour when no point is drawn apart
from it. This note keeps to the words of the rule: the line, the two ends of the box, the
lowest and the highest value drawn.

Table A. Read from the figure, glioblastomas (n = 11).

| Measure | lowest drawn | box, lower end | line in the box | box, upper end | highest drawn |
|---|---|---|---|---|---|
| ICD (um), measured | 95.7 | 109.5 | 123.4 | 153.3 | 191.2 |
| ICD (um), by eye first | 95 | 110 | 123 | 153 | 191 |
| DLF80 (%), measured | 7.8 | 16.2 | 22.3 | 34.2 | 40.3 |
| DLF80 (%), by eye first | 8 | 16 | 22 | 34 | 40 |
| DLF120 (%), measured | 3.3 | 7.2 | 12.3 | 18.1 | 23.4 |
| DLF120 (%), by eye first | 3 | 7 | 12 | 18 | 23 |

There were two readings. The first was by eye, to the nearest unit, as the rule said. The
second measured the figure in its image file: the rows of pixels of each line against the rows
of the six tick marks of each axis (`read_figure5.py` in the working folder, output in
`read_figure5.txt`). One row of the image is 0.86 um on the left axis and 0.17 points on the
right one. The tick marks lie on a straight line within 0.11 um, and the two axes have their
ticks at the same rows. The two readings differ by at most 0.7 um and 0.4 points.

The measured values are used below. That is closer than the rule's "by eye". The reading by
eye gives the same class in every measure (section 3), so the choice changes nothing.

## 2. The calculation

Each value was turned into the spacing of the regular array that has the same value, with
`array_geometry.py match`. The call and what it printed are in `figure5_match.txt`.

Table B. The spacing of the regular array that has each value (um).

| Measure | lowest drawn | box, lower end | line in the box | box, upper end | highest drawn |
|---|---|---|---|---|---|
| ICD | 93.1 | 106.0 | 119.0 | 147.2 | 183.1 |
| DLF80 | 178.2 | 187.3 | 194.5 | 211.3 | 221.9 |
| DLF120 | 246.3 | 256.2 | 264.4 | 273.6 | 282.9 |

The reading by eye gives spacings within 1.0 um of these.

## 3. The rule applied

By the spacing that fits the line in the box:

- **ICD:** 119.0 um. That is below 140 um: glioblastoma tissue is closer-set than the
  abstract's arrays in this measure.
- **DLF80:** 194.5 um. That is between 140 and 240 um: inside the abstract's arrays. The
  nearest of the four is the 180 um array.
- **DLF120:** 264.4 um. That is above 240 um: wider-set than the abstract's arrays.

The line is inside in one measure of three. By the rule the abstract's arrays are like
glioblastoma tissue in part.

The reading is not close to a limit of the rule anywhere. The three spacings are 21, 46 and 24
um from the nearest limit, and one row of the image moves a spacing by less than 1 um.

## 4. Beside the rule, without a verdict

The rule asked for the two ends of the box and the lowest and the highest value to be reported
beside the verdict. From table B:

- By the mean distance the values drawn span regular arrays 93 to 183 um apart, and the box
  106 to 147 um.
- By the tissue beyond 80 um the values drawn span 178 to 222 um, and the box 187 to 211 um.
  The whole range lies inside the abstract's arrays.
- By the tissue beyond 120 um the values drawn span 246 to 283 um, and the box 256 to 274 um.
  The whole range lies above the widest array of the abstract.

Table D. Each array of the saved runs beside the values drawn: its own value, and where that
lies.

| Spacing (um) | ICD: own value / beside the values drawn | DLF80: own value / beside the values drawn | DLF120: own value / beside the values drawn | inside the range drawn |
|---|---|---|---|---|
| 78 | 79.4 um / below the lowest | 0.0% / below the lowest | 0.0% / below the lowest | in 0 of 3 measures |
| 140 | 145.6 um / inside the box | 0.0% / below the lowest | 0.0% / below the lowest | in 1 of 3 measures |
| 180 | 188.0 um / inside the range, outside the box | 9.3% / inside the range, outside the box | 0.0% / below the lowest | in 2 of 3 measures |
| 220 | 230.1 um / above the highest | 39.3% / inside the range, outside the box | 0.0% / below the lowest | in 1 of 3 measures |
| 240 | 251.2 um / above the highest | 49.0% / above the highest | 1.6% / below the lowest | in 0 of 3 measures |

No array is inside the range drawn for the tumours in all three measures. The 180 um array is
inside in two. The 140 um array has a mean distance inside the box and none of the tissue far
from a vessel. The 220 and 240 um arrays have a larger mean distance than the highest value
drawn. The 240 um array has more tissue beyond 80 um than the highest value drawn and still
less beyond 120 um than the lowest. The 78 um array is below the lowest value drawn in all
three.

## 5. What the writer expected, and what came

| | Expected for the line in the box | Came | |
|---|---|---|---|
| ICD | 70 to 140 um, so closer-set | 123.4 um, closer-set | as expected |
| DLF80 | 5 to 30%, so inside | 22.3%, inside | as expected |
| DLF120 | 1 to 15%, so at the upper edge or above it | 12.3%, above | as expected |
| In all | like it in part | like it in part | as expected |
| The 78 um array, by ICD | inside the range of the tumours | its 79.4 um is below the lowest value drawn, 95.7 um | **wrong** |

The expectation rested on three reasons (section 6 of the note with the rule). The outcome is
in line with two of them. A mean over vessels counts crowded places more often than empty
ones. And the tissue far from vessels is of the same order as the 1 to 9% of the area that
showed a hypoxia marker, though somewhat more: the lines are at 22.3% beyond 80 um and 12.3%
beyond 120 um. The third reason pointed too low. Yoshii and Sugiyama's 77.8 um, from the
method that Mayer et al. adapted, led the writer to expect tumours near 78 um here. The
lowest value drawn for these eleven is at 96 um.

## 6. What it shows

1. **The abstract's spacings cover glioblastoma tissue by one measure of three.** Going by
   the line in the box, the tissue is closer-set than all four arrays of the abstract in its
   mean distance and wider-set than all four in its tissue beyond 120 um.
2. **The three measures point to three different arrays.** The reason named beforehand is
   that tissue has crowded and empty places and a regular array has neither (limitation 5 in
   the step 3 notes). The spread of the distances in the same figure fits that (section 7).
   Two weaknesses push the same way and cannot be told apart from it here: distances in a
   section are upper limits, and vessels can be missed (section 8). The rule named the gap
   between the spacings as a measure of what a regular array leaves out. The gap is from 119
   to 264 um: the widest of the three is 2.2 times the closest.
3. **Where the tissue sits on the model's results depends on the measure.** With half the
   vessels blocked and the default oxygen values the model loses 1.4, 12.3, 32.0 and 39.9% of
   the tissue at 140, 180, 220 and 240 um. Going by the line in the box, the tissue sits below
   the first of these in its mean distance, between the second and the third in its tissue
   beyond 80 um, and above the last in its tissue beyond 120 um. The model was not run at
   119, 194 or 264 um.
4. **Which measure matters for necrosis, this comparison cannot say.** In the model tissue
   dies where it is far from an open vessel, so the two shares are nearer in kind to what the
   model computes than the mean distance is. That is an argument and not a result.
5. **What a geometry like the tissue would need.** Vessels about as close on average as in an
   array 119 um apart, with gaps large enough to leave a fifth of the area beyond 80 um and an
   eighth beyond 120 um. No such arrangement has been built or run here.

## 7. Seen in the same figure, outside the rule

Neither point was part of the rule, and no verdict is drawn from either.

- **The spread of the distances within a tumour** (ICD-SD) was read from the same panel: its
  line is at 133.8 um, the box runs from 119.8 to 184.8 um and the values drawn from 97.4 to
  213.6 um. The line of the spread is 1.08 times the line of the mean, so within these
  tumours the distances vary by about as much as their mean. In a regular array every
  distance is the same and the spread is zero. This fits tissue with crowded and empty
  places.
- **Tissue far from a vessel that was not dead.** The areas measured leave out gross necrosis
  and keep small necroses, so most of what was counted far from a vessel was living tumour:
  values from 3 to 23% of the area beyond 120 um and from 8 to 40% beyond 80 um. For
  reference, around one open vessel alone the model has oxygen below 0.7 mmHg beyond 145 um
  from its centre with the default values (83 to 193 um over the ranges of its two least
  certain values) and beyond 88 um with the values measured in a rat carcinoma (the note with
  the rule, section 3). Among several open vessels oxygen reaches farther: with the rat values
  the 180 um array loses no tissue when every vessel is open, and its farthest point is 104 um
  from the nearest centre. The two cannot be set against each other. A vessel just above or
  below the section does not count, so a distance in a section is an upper limit of the true
  one. This neither supports nor refutes either set of oxygen values. A measurement in three
  dimensions could.

## 8. What weakens it

1. **Distances in a section are upper limits.** The two shares lean towards wider arrays for
   that reason (said in the rule beforehand).
2. **Vessels can be missed.** Mayer et al. marked vessels by a threshold on a CD34 stain and
   chose to miss part of a vessel rather than mark what is none ("underthresholding", their
   word). Where a whole vessel is missed, every distance around it comes out larger.
3. **Two tissue sources disagree on the mean distance.** Yoshii and Sugiyama give 77.8 um for
   the proliferating areas of 22 gliomas of all grades (abstract only). The line in the box
   for these 11 glioblastomas, in whole sections, is at 123.4 um. Why they differ was not
   looked into. The 78 um array stands for the first and is below the lowest value drawn for
   the second.
4. **Eleven tumours from one hospital, read off a figure.** What the parts of the box plot
   stand for is not stated. The image is 770 pixels wide.
5. **Living tumour only.** The areas leave out gross necrosis.
6. **The model's vessel is 20 um across.** The widths of the vessels in these sections were
   not read.
7. **One writer.** The rule, the expectation, the reading and this note are by the same
   writer, who had read the text of the article, without its figures, before writing the rule
   (said there).

Nobody but the writer has checked this note.

## 9. What may be said, and what may not

May be said:

- By a rule fixed before the look, the abstract's regular arrays are like glioblastoma tissue
  in part. Going by the line in each box of one published figure of 11 tumours, the tissue
  falls inside the range of the abstract's arrays in its share of area beyond 80 um from a
  vessel, is closer-set than all of them in its mean distance between capillaries, and is
  wider-set than all of them in its share of area beyond 120 um.
- In these tumours, measured in sections, tissue is like a close array by its mean distance
  and like a wide one by its tissue far from vessels. A regular array cannot be both.
- Of the arrays that were run, the one 180 um apart is nearest to these eleven tumours.

May not be said:

- That the geometry of the model, or the model, is validated against glioblastoma tissue.
- That 180 um, or any one spacing, is the spacing of glioblastoma tissue.
- That the model's necrosis at any spacing is the necrosis of a glioblastoma.
- A value of this figure as an exact number. Each was read off an image.

## 10. Check it

The image is not in this repository: the article is open access for non-commercial use
(Creative Commons Attribution-NonCommercial 3.0, its own statement). It is figure 5 on the
article's page at PubMed Central (PMC3583842). The file that was read came from the web service
of Europe PMC, in the archive of the article's figures:

    https://www.ebi.ac.uk/europepmc/webservices/rest/PMC3583842/supplementaryFiles?includeInlineImage=true

    IJO-41-04-1260-g04.jpg, 770 by 417 pixels, 61608 bytes
    sha256 d20c44769f72d7f31ac77656161c5a3e81814c2d082f510dc9b7e8f594197b75

With that file (the first command needs numpy and Pillow, the others nothing):

    python3 -I -B refs/tissue_side_by_side_working/read_figure5.py IJO-41-04-1260-g04.jpg
    python3 -I -B refs/tissue_side_by_side_working/array_geometry.py match ICD 95.7 109.5 123.4 153.3 191.2 DLF80 7.8 16.2 22.3 34.2 40.3 DLF120 3.3 7.2 12.3 18.1 23.4
    python3 -I -B refs/tissue_side_by_side_working/figure5_result.py refs/tissue_side_by_side_working/read_figure5.txt

Their saved outputs are `read_figure5.txt`, `figure5_match.txt` and `figure5_result.txt` in the
working folder. The tables of this note are copied from the last of them.

## 11. Source

According to PubMed: Mayer A, Schneider F, Vaupel P, Sommer C, Schmidberger H. Differential
expression of HIF-1 in glioblastoma multiforme and anaplastic astrocytoma. Int J Oncol
2012;41(4):1260-1270. PMID 22825389. https://doi.org/10.3892/ijo.2012.1555

The figure's file, its legend and the paragraphs on the method were read on 29 December 2026
from Europe PMC (PMC3583842). The legend: "Comparison of microvessel-associated parameters in
glioblastoma vs. anaplastic astrocytoma. (a) The distributions of mean values (ICD-M) and
standard deviations (ICD-SD) of intercapillary distances of glioblastomas (n=11, grey) and
anaplastic astrocytomas (n=10, white). Glioblastomas exhibited significantly larger standard
deviations of intercapillary distances (*p=0.02). As shown in (b), glioblastomas exhibited a
larger proportion of diffusion-limited tumor areas (**p=0.043; ***p=0.006). AA, anaplastic
astrocytoma; GBM, glioblastoma multiforme; DLF, diffusion-limited fraction."
