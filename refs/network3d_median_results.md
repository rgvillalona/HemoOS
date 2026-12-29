# The two mapped tumor networks at the shear rate of the abstract's array: what the four runs printed

`refs/network3d_median_prediction.md` says what the runs were expected to print. That note and the
new argument of the script were committed and pushed first (commit 29ea16d, on GitHub from 12:36 UTC
on 29 December 2026). The runs came after: the text of the author's four terminals, sent to the
session that wrote the prediction and read there at 13:04 UTC, held none of the four commands yet.
This note sets the first output of each run beside the prediction. Every table below, and every
figure in the text that comes from the runs, is put in from the saved reports by
`refs/network3d_median_working/check/n3d_median_results.py`; none of those is typed.

## The runs

The author made the four runs on 29 December 2026 on the second machine (Windows, Julia 1.13.5),
with `-t 4`, each once, the four at the same time in four terminals. The two network files were in a
copy of https://github.com/secomb/GreensV4 kept beside the repository. They are not part of HemoOS.

The text the runs printed reached the session that wrote the prediction in three lots, read at
13:48, 14:03 and 14:27 UTC. The first held one finished run (RUN R4), the second three (RUNs R3, R4
and F4), the third all four. A finished run was set against the prediction when it was first read,
and an unfinished one as far as it had printed. At none of the three readings did a line or a figure
that had been printed miss. The check file named below was printed for the four saved reports, after
the third.

| run | network, oxygen values | report | cells of 2 um | threads | oxygen solves | sweeps a solve | seconds in the solves | last line |
|---|---|---|---|---|---|---|---|---|
| RUN R3 | rat network, default values | `network3d_tumor1998_median77.txt` | 275 x 260 x 115 (8.22 million) | 4 | 27 | 511 to 701 | 2376 | `9 of 9 checks passed` |
| RUN R4 | rat network, rat values | `network3d_tumor1998_measured_median77.txt` | 275 x 260 x 115 (8.22 million) | 4 | 27 | 250 to 311 | 1382 | `9 of 9 checks passed` |
| RUN F3 | FaDu, default values | `network3d_tumor_fadu1012_median77.txt` | 495 x 405 x 75 (15.04 million) | 4 | 33 | 390 to 770 | 3950 | `9 of 9 checks passed` |
| RUN F4 | FaDu, rat values | `network3d_tumor_fadu1012_measured_median77.txt` | 495 x 405 x 75 (15.04 million) | 4 | 33 | 245 to 311 | 2469 | `9 of 9 checks passed` |

The reports are in `refs/network3d_median_working/runs/`, as the script writes them into `results/`.
They were cut out of the text the runs printed in the terminal by `check_median_runs.py --save`.
That text is the report with two kinds of line added: the number of threads, and one line for every
oxygen solve (the vessels without supply, the sweeps and the seconds). Those lines are in
`runs/terminal_lines/`, and the columns of the table above that count solves, sweeps and seconds
come from them. The sweeps leave out one solve in RUNs R3 and R4: the set with every vessel without
supply, which the solver answers without a sweep. The runs were not timed as a whole. Nothing else
of the terminal text is kept.

A report in `results/` on the machine that made it can be set beside its copy here, and should give
`same: identical`:

    julia --project=. test/regress.jl compare results/network3d_tumor1998_median77.txt refs/network3d_median_working/runs/network3d_tumor1998_median77.txt

As with the runs of 28 December, the four reports are not rows of `test/regress_table.jl`: a row of
that table is run from the repository alone, and these runs read two files that are not in it. Each
run also wrote a table of its rows (`.csv`), of the sets it solved (`_sets.csv`) and of its vessels
(`_vessels.csv`), and six figures. Those are on the machine that made the runs, and the
`_vessels.csv` stays out of the repository.

## Against the prediction

"What decides it" in the prediction has four parts: every line and column marked firm in its section
1 reads as given; every figure with a star in its section 2 reads as given; every other necrotic
figure of section 2 is within 2.0 points of the figure given and every other hypoxic figure within
2.5; each run ends `9 of 9 checks passed`. `refs/network3d_median_working/check_median_runs.py`
reads those figures, the stars and both tolerances from the prediction itself and counts 209 items a
run. It was written, and tried on stand-ins for the reports and on stand-ins altered to miss, before
any of the four outputs existed. What it printed for the four reports is in
`refs/network3d_median_working/check_median_runs.txt`. In the table, the four columns after the
stars give the largest difference of a figure without a star from the figure given, in points of the
tissue, with its sign.

| run | items checked | items that miss | figures with a star that read as given | necrotic, whole box | necrotic, away from the sides | necrotic, clots alone | hypoxic | the script's own checks passed |
|---|---|---|---|---|---|---|---|---|
| RUN R3 | 209 | 0 | 30 of 30 | -0.20 | +0.10 | -0.40 | -0.30 | 9 of 9 |
| RUN R4 | 209 | 0 | 30 of 30 | -0.50 | +0.20 | -0.50 | +0.20 | 9 of 9 |
| RUN F3 | 209 | 0 | 18 of 18 | -0.40 | -0.50 | +0.60 | +0.30 | 9 of 9 |
| RUN F4 | 209 | 0 | 18 of 18 | -0.20 | -0.20 | +1.20 | -0.10 | 9 of 9 |

All 836 items hold. No line or column marked firm reads otherwise, all 96 figures with a star read
as given, the largest difference of another figure from the one given is 1.2 points for a necrotic
one (2.0 allowed) and 0.3 for a hypoxic one (2.5 allowed), and every run ends `9 of 9 checks
passed`.

Two things besides, which decide nothing:

- The first lines of each report read line for line as the same commands had printed them on cells
  of 2 um before the runs, when each was stopped after 105 seconds (36, 37, 30 and 36 lines in RUNs
  R3, R4, F3 and F4; `refs/network3d_median_working/grid2um/`).
- The two runs on one network print the same network, the same vessels clotted and left without
  blood, and the same part 6. Only the oxygen figures differ between them.

**What kind of test this was.** The one the prediction names (section 4, item 8). For the 96 figures
with a star, a test that the script does again what it did on 28 December: the same set of vessels
on the same cells gives the same figure. For the other 160, a test that cells of 2 um give what
cells of 4 and 5 um gave, at a flow level where far more vessels close than on 28 December. It is
not a test of the rule, of the oxygen values or of the networks' flows, and nothing here is compared
with clots or necrosis seen in these tumors.

## What the runs printed

The full tables are in the four reports. These are the parts the sentences below rest on. Every flow
of a file is multiplied by one number, 0.3577 for the rat network (10.73 nl/min into the box) and
0.4893 for FaDu (112.71 nl/min), which puts the median wall shear rate of its vessels at 77 1/s.

**Vessels clotted, and the vessels the clots leave without blood.** The same in both runs on a
network. "22 + 14" is 22 vessels clotted and 14 more left on no path between two boundary nodes.

| network | rule | 100 um of TF | 200 um of TF | 250 um of TF | 300 um of TF | 350 um of TF | 400 um of TF | 500 um of TF | 600 um of TF |
|---|---|---|---|---|---|---|---|---|---|
| rat network, 61 vessels | the abstract's rule | 7 | 14 + 3 | 16 + 4 | 18 + 10 | 22 + 14 | 23 + 17 | 36 + 25 | 39 + 22 |
| rat network, 61 vessels | own-width rule | 12 + 3 | 30 + 22 | 33 + 21 | 36 + 18 | 39 + 16 | 47 + 14 | 49 + 12 | 50 + 11 |
| FaDu, 295 vessels | the abstract's rule | 28 + 10 | 63 + 33 | 77 + 41 | 97 + 59 | 117 + 69 | 135 + 82 | 164 + 75 | 190 + 67 |
| FaDu, 295 vessels | own-width rule | 49 + 22 | 104 + 40 | 132 + 62 | 158 + 64 | 172 + 72 | 190 + 64 | 216 + 53 | 228 + 44 |

**Every vessel open**, % of the tissue. These read as on 28 December: the flow level reaches the
oxygen only through the clots.

| network, oxygen values | necrotic | hypoxic | necrotic, away from the sides | hypoxic, away from the sides |
|---|---|---|---|---|
| rat network, default values | 0.0 | 0.0 | 0.0 | 0.0 |
| rat network, rat values | 4.96 | 34.69 | 0.73 | 28.14 |
| FaDu, default values | 0.0 | 0.0 | 0.0 | 0.0 |
| FaDu, rat values | 0.0 | 9.64 | 0.0 | 7.69 |

**Tissue necrotic, % of the whole box, the abstract's rule:**

| network, oxygen values | every vessel open | 100 um of TF | 200 um of TF | 250 um of TF | 300 um of TF | 350 um of TF | 400 um of TF | 500 um of TF | 600 um of TF |
|---|---|---|---|---|---|---|---|---|---|
| rat network, default values | 0.0 | 0.0 | 1.7 | 2.4 | 2.9 | 3.5 | 6.4 | 100.0 | 100.0 |
| rat network, rat values | 4.96 | 8.2 | 24.3 | 25.5 | 30.8 | 34.2 | 47.8 | 100.0 | 100.0 |
| FaDu, default values | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 3.6 | 17.3 | 53.7 | 70.3 |
| FaDu, rat values | 0.0 | 0.5 | 4.0 | 8.0 | 11.5 | 30.9 | 50.9 | 74.2 | 85.4 |

**The same with the rule for the vessel's own width** (the threshold times the width factor of step
7, which was computed for 350 um of TF only and not below 8 um):

| network, oxygen values | every vessel open | 100 um of TF | 200 um of TF | 250 um of TF | 300 um of TF | 350 um of TF | 400 um of TF | 500 um of TF | 600 um of TF |
|---|---|---|---|---|---|---|---|---|---|
| rat network, default values | 0.0 | 2.2 | 25.9 | 30.0 | 30.0 | 30.2 | 100.0 | 100.0 | 100.0 |
| rat network, rat values | 4.96 | 23.2 | 60.0 | 64.6 | 64.6 | 65.2 | 100.0 | 100.0 | 100.0 |
| FaDu, default values | 0.0 | 0.0 | 0.0 | 9.7 | 16.8 | 33.5 | 57.3 | 83.0 | 83.7 |
| FaDu, rat values | 0.0 | 1.7 | 2.4 | 24.6 | 39.7 | 62.7 | 77.8 | 90.2 | 91.1 |

**With 350 um of TF and the abstract's rule**, % of the tissue:

| network, oxygen values | vessels clotted | more left without blood | vessel length without supply, % | necrotic, whole box | necrotic, away from the sides | hypoxic | necrotic with the clots alone |
|---|---|---|---|---|---|---|---|
| rat network, default values | 22 (36.1%) | 14 | 58.7 | 3.5 | 0.7 | 12.8 | 2.2 |
| rat network, rat values | 22 (36.1%) | 14 | 58.7 | 34.2 | 23.0 | 49.3 | 23.5 |
| FaDu, default values | 117 (39.7%) | 69 | 69.4 | 3.6 | 1.5 | 15.0 | 0.0 |
| FaDu, rat values | 117 (39.7%) | 69 | 69.4 | 30.9 | 28.1 | 40.1 | 5.1 |

## The three flow levels on one axis

The abstract's rule closes a vessel whose wall shear rate is below a threshold set by the TF length.
A flow level multiplies every shear rate of a network by one number, so the level and the TF length
reach the rule only through the threshold divided by that number (item 2 of "What the level means"
in the prediction). Dividing the threshold by the median wall shear rate of the vessels at the level
puts the rows of 28 December (the flows as written in the file, and 40 nl/min into the box) and the
rows of these runs on one axis for each network. At 1.0 the threshold is the median, and the vessels
slower than the median, half of them, clot. The array of the abstract with 350 um of TF is at 1.0:
its median shear rate is 63.08 1/s and the threshold for 350 um is 63.025.

Along the axis the clotted vessels are nested: a row further along closes every vessel of the rows
before it, and may close more. The vessels left without blood follow from those that clot, and a
vessel that still carries blood is held at the same wall oxygen pressure at every level. So in this
model the tissue lost depends only on the place on the axis, for one network and one set of oxygen
values. That the rows of three levels lie on one curve is how the model is built. The runs did not
find it.

Rat network, 24 rows from 0.07 to 1.38 (necrotic: % of the tissue, whole box):

| threshold / median shear rate | flow level | TF length, um | vessels clotted | more left without blood | vessel length without supply, % | necrotic, default values | necrotic, rat values |
|---|---|---|---|---|---|---|---|
| 0.068 | 40 nl/min (28 December) | 100 | 3 (4.9%) | 0 | 6.5 | 0.0 | 5.5 |
| 0.090 | as written (28 December) | 100 | 3 (4.9%) | 0 | 6.5 | 0.0 | 5.5 |
| 0.129 | 40 nl/min (28 December) | 200 | 3 (4.9%) | 0 | 6.5 | 0.0 | 5.5 |
| 0.159 | 40 nl/min (28 December) | 250 | 3 (4.9%) | 0 | 6.5 | 0.0 | 5.5 |
| 0.172 | as written (28 December) | 200 | 4 (6.6%) | 0 | 7.2 | 0.0 | 5.5 |
| 0.189 | 40 nl/min (28 December) | 300 | 4 (6.6%) | 0 | 7.2 | 0.0 | 5.5 |
| 0.212 | as written (28 December) | 250 | 5 (8.2%) | 0 | 7.9 | 0.0 | 5.6 |
| 0.220 | 40 nl/min (28 December) | 350 | 6 (9.8%) | 0 | 10.1 | 0.0 | 8.2 |
| 0.250 | 40 nl/min (28 December) | 400 | 7 (11.5%) | 0 | 11.6 | 0.0 | 8.2 |
| 0.252 | median 77 1/s (these runs) | 100 | 7 (11.5%) | 0 | 11.6 | 0.0 | 8.2 |
| 0.252 | as written (28 December) | 300 | 7 (11.5%) | 0 | 11.6 | 0.0 | 8.2 |
| 0.293 | as written (28 December) | 350 | 9 (14.8%) | 2 | 23.5 | 1.5 | 21.2 |
| 0.309 | 40 nl/min (28 December) | 500 | 10 (16.4%) | 2 | 24.6 | 1.5 | 21.3 |
| 0.333 | as written (28 December) | 400 | 12 (19.7%) | 2 | 29.6 | 1.6 | 22.5 |
| 0.369 | 40 nl/min (28 December) | 600 | 12 (19.7%) | 2 | 29.6 | 1.6 | 22.5 |
| 0.412 | as written (28 December) | 500 | 12 (19.7%) | 2 | 29.6 | 1.6 | 22.5 |
| 0.481 | median 77 1/s (these runs) | 200 | 14 (23.0%) | 3 | 34.0 | 1.7 | 24.3 |
| 0.492 | as written (28 December) | 600 | 14 (23.0%) | 3 | 34.0 | 1.7 | 24.3 |
| 0.593 | median 77 1/s (these runs) | 250 | 16 (26.2%) | 4 | 36.2 | 2.4 | 25.5 |
| 0.706 | median 77 1/s (these runs) | 300 | 18 (29.5%) | 10 | 51.0 | 2.9 | 30.8 |
| 0.819 | median 77 1/s (these runs) | 350 | 22 (36.1%) | 14 | 58.7 | 3.5 | 34.2 |
| 0.931 | median 77 1/s (these runs) | 400 | 23 (37.7%) | 17 | 67.8 | 6.4 | 47.8 |
| 1.153 | median 77 1/s (these runs) | 500 | 36 (59.0%) | 25 | 100.0 | 100.0 | 100.0 |
| 1.375 | median 77 1/s (these runs) | 600 | 39 (63.9%) | 22 | 100.0 | 100.0 | 100.0 |

FaDu, 24 rows from 0.12 to 3.88:

| threshold / median shear rate | flow level | TF length, um | vessels clotted | more left without blood | vessel length without supply, % | necrotic, default values | necrotic, rat values |
|---|---|---|---|---|---|---|---|
| 0.123 | as written (28 December) | 100 | 13 (4.4%) | 0 | 4.9 | 0.0 | 0.0 |
| 0.235 | as written (28 December) | 200 | 28 (9.5%) | 10 | 14.9 | 0.0 | 0.5 |
| 0.252 | median 77 1/s (these runs) | 100 | 28 (9.5%) | 10 | 14.9 | 0.0 | 0.5 |
| 0.290 | as written (28 December) | 250 | 32 (10.8%) | 14 | 19.8 | 0.0 | 0.5 |
| 0.345 | as written (28 December) | 300 | 40 (13.6%) | 18 | 24.0 | 0.0 | 0.5 |
| 0.400 | as written (28 December) | 350 | 43 (14.6%) | 20 | 24.9 | 0.0 | 0.6 |
| 0.456 | as written (28 December) | 400 | 55 (18.6%) | 30 | 30.5 | 0.0 | 2.4 |
| 0.481 | median 77 1/s (these runs) | 200 | 63 (21.4%) | 33 | 35.2 | 0.0 | 4.0 |
| 0.564 | as written (28 December) | 500 | 75 (25.4%) | 43 | 44.5 | 0.0 | 8.0 |
| 0.593 | median 77 1/s (these runs) | 250 | 77 (26.1%) | 41 | 44.5 | 0.0 | 8.0 |
| 0.673 | as written (28 December) | 600 | 87 (29.5%) | 45 | 48.1 | 0.0 | 9.1 |
| 0.706 | median 77 1/s (these runs) | 300 | 97 (32.9%) | 59 | 56.8 | 0.0 | 11.5 |
| 0.710 | 40 nl/min (28 December) | 100 | 97 (32.9%) | 59 | 56.8 | 0.0 | 11.5 |
| 0.819 | median 77 1/s (these runs) | 350 | 117 (39.7%) | 69 | 69.4 | 3.6 | 30.9 |
| 0.931 | median 77 1/s (these runs) | 400 | 135 (45.8%) | 82 | 79.5 | 17.3 | 50.9 |
| 1.153 | median 77 1/s (these runs) | 500 | 164 (55.6%) | 75 | 87.7 | 53.7 | 74.2 |
| 1.354 | 40 nl/min (28 December) | 200 | 186 (63.1%) | 69 | 92.3 | 68.2 | 83.8 |
| 1.375 | median 77 1/s (these runs) | 600 | 190 (64.4%) | 67 | 92.9 | 70.3 | 85.4 |
| 1.671 | 40 nl/min (28 December) | 250 | 209 (70.8%) | 51 | 93.4 | 75.9 | 87.2 |
| 1.989 | 40 nl/min (28 December) | 300 | 224 (75.9%) | 40 | 94.3 | 77.0 | 88.4 |
| 2.306 | 40 nl/min (28 December) | 350 | 232 (78.6%) | 38 | 95.1 | 77.6 | 89.1 |
| 2.624 | 40 nl/min (28 December) | 400 | 236 (80.0%) | 34 | 95.1 | 77.6 | 89.1 |
| 3.250 | 40 nl/min (28 December) | 500 | 247 (83.7%) | 35 | 97.1 | 84.7 | 92.7 |
| 3.875 | 40 nl/min (28 December) | 600 | 255 (86.4%) | 32 | 98.2 | 87.5 | 94.9 |

In the rat network the rows of 28 December end at 0.49, and 6 rows of these runs lie beyond (250,
300, 350, 400, 500 and 600 um of TF), up to 1.38. In FaDu the rows of 28 December reach from 0.12 to
3.88 but have none between 0.71 and 1.35, where 1.0 lies; 3 rows of these runs lie there (350, 400
and 500 um of TF).

By the count made apart from the script, 6 rows of 28 December leave the same vessels without supply
as a row of these runs (the last table of section 2 of the prediction). Each such pair is one place
on the curve reached at two flow levels, and in every pair the runs print the same necrotic and
hypoxic shares, with both sets of oxygen values. Along each axis the necrotic share never falls from
one row to the next, with either set of oxygen values.

Half of the vessels clot at 1.0, which lies between the rows of these runs for 400 and 500 um of TF
(0.93 and 1.15 on the axis). In FaDu 135 (45.8%) and 164 (55.6%) of the vessels clot in those two
rows, 79.5 and 87.7% of the vessel length is without supply, and the tissue necrotic is 17.3 and
53.7% with the default oxygen values and 50.9 and 74.2% with the rat values. The case the abstract
is about, half of the vessels clotted, lies between those two rows. No run was made at 1.0 itself:
there the count made apart from the script gives 147 (49.8%) of FaDu's vessels clotted and 76 more
left without blood, 82.6% of the vessel length without supply, and no oxygen figure.

In the rat network the median is one of eight outlets that share one wall shear rate (item 3 of
"What the level means" in the prediction), so what clots at 1.0 turns on the fourth digit of the
file. Its two rows have 23 (37.7%) and 36 (59.0%) of the vessels clotted, and the second is the step
that the file makes (below): the tissue necrotic is 6.4 and 100.0% with the default values and 47.8
and 100.0% with the rat values. That pair of rows says nothing about half of the vessels clotted.

Being at the same place on the axis does not make a network the array. The shear rates of the two
files are spread far wider than the array's (section 4, item 5 of the prediction), so away from 1.0
a different share of the vessels clots.

## What can be said

These follow section 5 of the prediction, with the figures the runs printed.

- With the median wall shear rate at 77 1/s and 350 um of TF, the abstract's rule closes 22 (36.1%)
  of the 61 vessels of the rat network and 117 (39.7%) of FaDu's 295. The clots leave 14 and 69 more
  without blood, so that 58.7% and 69.4% of the vessel length is without supply.
- The tissue lost with 350 um of TF and the abstract's rule (% of the tissue necrotic; in brackets
  the same with every vessel open, where that is not zero):

  |  | default oxygen values | rat oxygen values |
  |---|---|---|
  | rat network | 3.5 | 34.2 (4.96) |
  | FaDu | 3.6 | 30.9 |

- In FaDu the loss rises steeply with the TF length once most of the vessel length is without
  supply. With the default oxygen values 0.0% of the tissue is necrotic with 300 um of TF, where
  56.8% of the vessel length is without supply, 17.3% with 400 um (79.5%) and 70.3% with 600 um
  (92.9%).
- Read with the tables of 28 December on one axis, the threshold divided by the median shear rate,
  these runs cover the part near the abstract's shear rate (the section above).

One more thing the tables show. Section 5 of the prediction did not list it; the columns it rests on
are in section 2:

- In FaDu most of the tissue lost is lost with the vessels the clots leave without blood. With 400
  and 500 um of TF, where 135 (45.8%) and 164 (55.6%) of its vessels are clotted, the clotted
  vessels alone leave 0.0 and 0.0% of the tissue necrotic with the default oxygen values and 6.7 and
  16.3% with the rat values. With the vessels they leave without blood taken away too it is 17.3 and
  53.7% (default values) and 50.9 and 74.2% (rat values). The array of the abstract has no such
  vessels: its vessels lie side by side and a blocked one takes no other with it. FaDu is about as
  dense as the array run at 78 um (part 1 of its report gives 78.9 um for straight parallel vessels
  of its length per volume), and that array, with the default oxygen values and 350 um of TF, had
  50.9% of its scored vessels blocked on average and no necrosis in any of 160 draws
  (`expected/step3_array_78_cv0.7_n160.txt`). In the rat network before its step, with 350 um of TF,
  the clotted vessels alone give 2.2% and all the vessels without supply 3.5% (default values), and
  23.5% and 34.2% with the rat values.

What it does not show:

- The abstract's own case, half of the vessels clotted with 350 um of TF. Here 36.1% and 39.7% clot
  with 350 um. Half is passed between the rows for 400 and 500 um in both networks; those rows lie
  on either side of the case and are not it.
- That the two networks agree. With 350 um of TF and the abstract's rule the rat network and FaDu
  lose nearly the same share of the tissue: 3.5 and 3.6% with the default oxygen values and 34.2 and
  30.9% with the rat values. That is two different curves crossing. With 300 um of TF the rat
  network loses more (2.9 against 0.0% with the default values, 30.8 against 11.5% with the rat
  values), and with 400 um FaDu does (17.3 against 6.4%, and 50.9 against 47.8%). This point was
  added after the reports were read.
- That 77 1/s is the median wall shear rate of these tumors or of a glioblastoma. It is the mean of
  one study in human melanoma, used here as a level.
- That the rule is right, or anything about glioblastoma. Nothing is compared with clots or necrosis
  seen in these tumors, and neither network is a glioblastoma.
- The step of the rat network. Its rows for 500 and 600 um of TF, and its own-width rows from 400
  um, read 100% necrotic because eight outlets of the file share one wall shear rate and close
  together (section 4, item 4 of the prediction). The row before the step, 400 um with the
  abstract's rule, reads 6.4% (default values) and 47.8% (rat values). FaDu has no such rows.
- The TF length. It is assumed, and the same on every vessel.

Limits that push in a known direction, as the prediction gives them (section 5):

- At a third to a half of the mapped flow, less oxygen would reach the tissue than here, where every
  vessel that carries blood keeps its wall pressure. The loss here is from the clots alone.
- The flows are not worked out again after the clots, the faces of the box pass no oxygen, and the
  rule was computed in a flat channel.

## Showing these figures

What `refs/network3d_results.md` says under this heading holds here too: anything shown from these
runs names where the two networks come from.
