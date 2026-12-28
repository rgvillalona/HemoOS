# The clotting rule in two mapped tumor networks, in three dimensions: what the four runs printed

`refs/network3d_prediction.md` says what the runs were expected to print. That note and the script
were committed and pushed (commit 05e72fe, on GitHub from 15:52 UTC on 28 December 2026) before the
first run was started. This note sets the first output of each run beside it. Every table below, and
every figure in the text that comes from the runs, is put in from the saved reports by
`refs/network3d_working/check/n3d_results.py`; none of those is typed.

## The runs

The author made the four runs on 28 December 2026 on the second machine (Windows, Julia 1.13.5),
with `-t 4`. Three were made once. RUN F1 was made twice at once, which is described below the
table. The two network files were in a copy of https://github.com/secomb/GreensV4 kept beside the
repository. They are not part of HemoOS.

| run | network, oxygen values | report | cells of 2 um | threads | oxygen solves | sweeps a solve | seconds in the solves | last line |
|---|---|---|---|---|---|---|---|---|
| RUN R1 | rat network, default values | `network3d_tumor1998.txt` | 275 x 260 x 115 (8.22 million) | 4 | 34 | 420 to 682 | 1539 | `9 of 9 checks passed` |
| RUN R2 | rat network, rat values | `network3d_tumor1998_measured.txt` | 275 x 260 x 115 (8.22 million) | 4 | 34 | 241 to 311 | 724 | `9 of 9 checks passed` |
| RUN F1 | FaDu, default values | `network3d_tumor_fadu1012.txt` | 495 x 405 x 75 (15.04 million) | 4 | 60 | 0 to 738 | 5954 | `9 of 9 checks passed` |
| RUN F2 | FaDu, rat values | `network3d_tumor_fadu1012_measured.txt` | 495 x 405 x 75 (15.04 million) | 4 | 60 | 0 to 311 | 2460 | `9 of 9 checks passed` |

The reports are in `refs/network3d_working/runs/`, as the script writes them into `results/`. They
were cut out of the text the runs printed in the terminal. That text is the report with two kinds of
line added: the number of threads, and one line for every oxygen solve (the vessels without supply,
the sweeps and the seconds). Those lines are in `runs/terminal_lines/`, and the columns of the table
above that count solves, sweeps and seconds come from them. The runs were not timed as a whole.
Nothing else of the terminal text is kept.

**RUN F1 was made twice at once.** The four commands were entered together in one window, so each
waited for the one before. While the fourth waited, the session that was checking the outputs took
it to be not started and asked for it in a second window. By the time it was started there, the
first copy had begun, and the two ran side by side until the first ended. It was not a repeat made
after seeing a result: the first copy was still in the first of its four tables. The report kept is
the first copy's. The second copy's was set beside it and was the same byte for byte, so it is not
kept twice. Its terminal lines are in `runs/terminal_lines/second_copy/`: the same 60 sets in the
same order, the same number of sweeps in every solve, and 6061 s in the solves against 5954 s. The
seconds of RUN F1 in the table are therefore those of a run that shared the machine with a copy of
itself: a sweep took 0.180 s in it and 0.147 s in RUN F2, on the same grid. They are not comparable
with those of the other three runs.

A report in `results/` on the machine that made it can be set beside its copy here, and should give
`same: identical`:

    julia --project=. test/regress.jl compare results/network3d_tumor1998.txt refs/network3d_working/runs/network3d_tumor1998.txt

The four reports are not rows of `test/regress_table.jl`. A row of that table is run from the
repository alone, and these runs read two files that are not in it. Each run also wrote a table of
its rows (`.csv`), of the sets it solved (`_sets.csv`) and of its vessels (`_vessels.csv`), and nine
figures. Those are on the machine that made the runs. The `_vessels.csv` repeats the geometry of the
network file and stays out of the repository, as the prediction says.

## Against the prediction

"What decides it" in the prediction has three parts: every line and column marked firm in its
section 1 reads as given; every necrotic figure of its section 2 is within 2.0 points of the figure
given and every hypoxic figure within 2.5; each run ends `9 of 9 checks passed`.
`refs/network3d_working/check_runs.py` reads those figures from the prediction itself and counts 381
items a run. What it compares was written, and tried on the trial reports and on reports altered to
miss, before any of the four outputs was seen. What it printed for the four reports is in
`refs/network3d_working/check_runs.txt`. In the table, the four columns after the misses give the
largest difference from the figure given, in points of the tissue, with its sign.

| run | items checked | items that miss | necrotic, whole box | necrotic, away from the sides | necrotic, clots alone | hypoxic | the script's own checks passed |
|---|---|---|---|---|---|---|---|
| RUN R1 | 381 | 0 | -0.10 | -0.20 | +0.20 | -0.10 | 9 of 9 |
| RUN R2 | 381 | 0 | -0.50 | +0.20 | -0.60 | -0.70 | 9 of 9 |
| RUN F1 | 381 | 0 | -0.70 | -0.80 | +1.10 | +0.50 | 9 of 9 |
| RUN F2 | 381 | 0 | -0.20 | -0.10 | +1.20 | -0.20 | 9 of 9 |

All 1524 items hold. No line or column marked firm reads otherwise, the largest difference from an
expected figure is 1.2 points for a necrotic one (2.0 allowed) and 0.7 for a hypoxic one (2.5
allowed), and every run ends `9 of 9 checks passed`.

Three things besides, which decide nothing:

- Parts 1 to 3 of each report read line for line as the trials on cells of 2 um had printed them
  before the runs (28 lines a report, `refs/network3d_working/grid2um/`).
- The three sets of RUN R2 that had been solved on 2 um before the runs (section 3 of the
  prediction) came out the same to every digit written: with every vessel open 4.96% necrotic and
  34.69% hypoxic (0.73% and 28.14% away from the sides), and at the flows times the factor 5.5% and
  37.4% with 100 um of TF and 8.2% and 40.0% with 350 um.
- The two runs on one network print the same network, the same vessels clotted and left without
  blood, and the same part 6. Only the oxygen figures differ between them.

**What kind of test this was.** The one the prediction names (section 4, item 6): a check that the
script does on cells of 2 um what it did on 3 to 8 um, on another machine and another version of
Julia. The expected oxygen figures came from the same script on coarser cells, so the agreement says
that the cell size does not carry the result. It is not a test of the rule, of the oxygen values or
of the networks' flows, and nothing here is compared with clots or necrosis seen in these tumors.

## What the runs printed

The full tables are in the four reports. These are the parts the sentences below rest on.

**Vessels clotted by the abstract's rule, and the vessels the clots leave without blood.** The same
in both runs on a network. "9 + 2" is nine vessels clotted and two more left on no path between two
boundary nodes.

| network | flows | 100 um of TF | 200 um of TF | 250 um of TF | 300 um of TF | 350 um of TF | 400 um of TF | 500 um of TF | 600 um of TF |
|---|---|---|---|---|---|---|---|---|---|
| rat network, 61 vessels | as written, 30.0 nl/min | 3 | 4 | 5 | 7 | 9 + 2 | 12 + 2 | 12 + 2 | 14 + 3 |
| rat network, 61 vessels | times the factor, 40.0 nl/min | 3 | 3 | 3 | 4 | 6 | 7 | 10 + 2 | 12 + 2 |
| FaDu, 295 vessels | as written, 230.37 nl/min | 13 | 28 + 10 | 32 + 14 | 40 + 18 | 43 + 20 | 55 + 30 | 75 + 43 | 87 + 45 |
| FaDu, 295 vessels | times the factor, 40.0 nl/min | 97 + 59 | 186 + 69 | 209 + 51 | 224 + 40 | 232 + 38 | 236 + 34 | 247 + 35 | 255 + 32 |

**Every vessel open**, % of the tissue:

| network, oxygen values | necrotic | hypoxic | necrotic, away from the sides | hypoxic, away from the sides |
|---|---|---|---|---|
| rat network, default values | 0.0 | 0.0 | 0.0 | 0.0 |
| rat network, rat values | 4.96 | 34.69 | 0.73 | 28.14 |
| FaDu, default values | 0.0 | 0.0 | 0.0 | 0.0 |
| FaDu, rat values | 0.0 | 9.64 | 0.0 | 7.69 |

**Tissue necrotic, % of the whole box, the abstract's rule:**

| network, oxygen values | flows | every vessel open | 100 um of TF | 200 um of TF | 250 um of TF | 300 um of TF | 350 um of TF | 400 um of TF | 500 um of TF | 600 um of TF |
|---|---|---|---|---|---|---|---|---|---|---|
| rat network, default values | as written, 30.0 nl/min | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.5 | 1.6 | 1.6 | 1.7 |
| rat network, default values | times the factor, 40.0 nl/min | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.5 | 1.6 |
| rat network, rat values | as written, 30.0 nl/min | 4.96 | 5.5 | 5.5 | 5.6 | 8.2 | 21.2 | 22.5 | 22.5 | 24.3 |
| rat network, rat values | times the factor, 40.0 nl/min | 4.96 | 5.5 | 5.5 | 5.5 | 5.5 | 8.2 | 8.2 | 21.3 | 22.5 |
| FaDu, default values | as written, 230.37 nl/min | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| FaDu, default values | times the factor, 40.0 nl/min | 0.0 | 0.0 | 68.2 | 75.9 | 77.0 | 77.6 | 77.6 | 84.7 | 87.5 |
| FaDu, rat values | as written, 230.37 nl/min | 0.0 | 0.0 | 0.5 | 0.5 | 0.5 | 0.6 | 2.4 | 8.0 | 9.1 |
| FaDu, rat values | times the factor, 40.0 nl/min | 0.0 | 11.5 | 83.8 | 87.2 | 88.4 | 89.1 | 89.1 | 92.7 | 94.9 |

**The same with the rule for the vessel's own width** (the threshold times the width factor of step
7, which was computed for 350 um of TF only and not below 8 um):

| network, oxygen values | flows | every vessel open | 100 um of TF | 200 um of TF | 250 um of TF | 300 um of TF | 350 um of TF | 400 um of TF | 500 um of TF | 600 um of TF |
|---|---|---|---|---|---|---|---|---|---|---|
| rat network, default values | as written, 30.0 nl/min | 0.0 | 0.0 | 0.0 | 0.0 | 2.2 | 2.2 | 2.2 | 3.0 | 25.9 |
| rat network, default values | times the factor, 40.0 nl/min | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 2.2 | 2.2 | 2.9 |
| rat network, rat values | as written, 30.0 nl/min | 4.96 | 5.6 | 7.4 | 8.6 | 23.2 | 23.2 | 23.4 | 35.5 | 60.0 |
| rat network, rat values | times the factor, 40.0 nl/min | 4.96 | 5.5 | 5.6 | 7.4 | 7.4 | 8.6 | 23.2 | 23.4 | 31.6 |
| FaDu, default values | as written, 230.37 nl/min | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 9.2 | 12.4 |
| FaDu, default values | times the factor, 40.0 nl/min | 0.0 | 16.8 | 83.7 | 88.2 | 88.2 | 90.8 | 90.8 | 100.0 | 100.0 |
| FaDu, rat values | as written, 230.37 nl/min | 0.0 | 0.3 | 1.0 | 1.7 | 1.7 | 1.8 | 1.9 | 22.5 | 33.7 |
| FaDu, rat values | times the factor, 40.0 nl/min | 0.0 | 39.7 | 91.1 | 95.2 | 95.2 | 96.6 | 96.6 | 100.0 | 100.0 |

**With 350 um of TF and the abstract's rule**, % of the tissue:

| network, oxygen values | flows | vessels clotted | more left without blood | vessel length without supply, % | necrotic, whole box | necrotic, away from the sides | hypoxic | necrotic with the clots alone |
|---|---|---|---|---|---|---|---|---|
| rat network, default values | as written, 30.0 nl/min | 9 (14.8%) | 2 | 23.5 | 1.5 | 0.0 | 9.1 | 0.0 |
| rat network, default values | times the factor, 40.0 nl/min | 6 (9.8%) | 0 | 10.1 | 0.0 | 0.0 | 0.0 | 0.0 |
| rat network, rat values | as written, 30.0 nl/min | 9 (14.8%) | 2 | 23.5 | 21.2 | 12.6 | 39.0 | 15.2 |
| rat network, rat values | times the factor, 40.0 nl/min | 6 (9.8%) | 0 | 10.1 | 8.2 | 2.4 | 40.0 | 8.2 |
| FaDu, default values | as written, 230.37 nl/min | 43 (14.6%) | 20 | 24.9 | 0.0 | 0.0 | 0.0 | 0.0 |
| FaDu, default values | times the factor, 40.0 nl/min | 232 (78.6%) | 38 | 95.1 | 77.6 | 79.2 | 9.8 | 20.7 |
| FaDu, rat values | as written, 230.37 nl/min | 43 (14.6%) | 20 | 24.9 | 0.6 | 0.0 | 20.0 | 0.1 |
| FaDu, rat values | times the factor, 40.0 nl/min | 232 (78.6%) | 38 | 95.1 | 89.1 | 89.4 | 7.7 | 57.0 |

## What can be said

These follow section 5 of the prediction, with the figures the runs printed.

- With 350 um of TF the abstract's rule closes 9 (14.8%) of the 61 vessels of the rat network and 43
  (14.6%) of FaDu's 295 at the flows as written, and 6 (9.8%) and 232 (78.6%) at 40 nl/min. The
  array of the abstract closes about half of its vessels there (50.7%) by construction: its shear
  rates are drawn from a log-normal distribution with mean 77 1/s, whose median, 63 1/s, is the
  threshold for 350 um. The median wall shear rates here are 215.3 and 157.4 1/s as written, and
  287.0 and 27.3 1/s at 40 nl/min.
- In a network a clot takes other vessels with it. With 350 um of TF and the flows as written, the
  clotted vessels leave 2 more without blood in the rat network and 20 in FaDu. With the rat oxygen
  values the rat network then has 21.2% of its tissue necrotic, against 15.2% with the clotted
  vessels alone and 4.96% with every vessel open.
- The tissue lost depends on the network, the flow level and the oxygen values. At 350 um of TF with
  the abstract's rule it runs from nothing to most of the box (% of the tissue necrotic; in brackets
  the same with every vessel open, where that is not zero):

  |  | flows as written | 40 nl/min |
  |---|---|---|
  | rat network, default values | 1.5 | 0.0 |
  | rat network, rat values | 21.2 (4.96) | 8.2 (4.96) |
  | FaDu, default values | 0.0 | 77.6 |
  | FaDu, rat values | 0.6 | 89.1 |

What it does not show is unchanged from the prediction:

- That the rule is right. Nothing here is compared with clots or necrosis seen in these tumors.
- Anything about glioblastoma. One network is a rat mammary carcinoma and the other a human squamous
  carcinoma grown in a mouse, both in window chambers.
- Which flow level is the true one. The FaDu flows are a reconstruction from velocities at the
  boundary, the basis of the rat flows is not traced, and 40 nl/min is a setting. For FaDu the two
  levels differ 5.8-fold and give 14.6% and 78.6% of the vessels clotted.
- The TF length. It is assumed, and the same on every vessel.

The limits that push in a known direction are in section 5 of the prediction and stand as written
there: one wall oxygen pressure on every vessel that carries blood, flows that are not worked out
again after the clots, faces of the box that pass no oxygen, and a rule computed in a flat channel.
For the third of these the column "away from the sides" is printed: with every vessel open and the
rat values, 4.96% of the rat network's box is necrotic and 0.73% of its inner part.

## Showing these figures

The README that comes with the two network files allows non-commercial use "provided appropriate
acknowledgement is given". Anything shown from these runs should therefore name where the networks
come from: the two papers given in the prediction ("The two networks and their flows"), and the
programs they are distributed with, https://github.com/secomb/GreensV4, whose method that README
gives as Secomb TW, Hsu R, Park EY, Dewhirst MW. 2004 Green's function methods for analysis of
oxygen delivery to tissue by microvascular networks. Ann. Biomed. Eng 32, 1519-1529. That paper has
not been read here, and HemoOS does not use those programs: it reads the two network files and
solves its own oxygen equations.
