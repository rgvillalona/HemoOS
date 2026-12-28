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

{{table:runs}}

The reports are in `refs/network3d_working/runs/`, as the script writes them into `results/`. They
were cut out of the text the runs printed in the terminal. That text is the report with two kinds
of line added: the number of threads, and one line for every oxygen solve (the vessels without
supply, the sweeps and the seconds). Those lines are in `runs/terminal_lines/`, and the columns of
the table above that count solves, sweeps and seconds come from them. The runs were not timed as a
whole. Nothing else of the terminal text is kept.

**RUN F1 was made twice at once.** The four commands were entered together in one window, so each
waited for the one before. While the fourth waited, the session that was checking the outputs took
it to be not started and asked for it in a second window. By the time it was started there, the
first copy had begun, and the two ran side by side until the first ended. It was not a repeat made
after seeing a result: the first copy was still in the first of its four tables. The report kept is the first copy's. The second copy's was
set beside it and was the same byte for byte, so it is not kept twice. Its terminal lines are in
`runs/terminal_lines/second_copy/`: the same {{F1:copies:solves}} sets in the same order, the same
number of sweeps in every solve, and {{F1:second:seconds}} s in the solves against
{{F1:first:seconds}} s. The seconds of RUN F1 in the table are therefore those of a run that shared
the machine with a copy of itself: a sweep took {{F1:s_per_sweep}} s in it and {{F2:s_per_sweep}} s
in RUN F2, on the same grid. They are not comparable with those of the other three runs.

A report in `results/` on the machine that made it can be set beside its copy here, and should
give `same: identical`:

    julia --project=. test/regress.jl compare results/network3d_tumor1998.txt refs/network3d_working/runs/network3d_tumor1998.txt

The four reports are not rows of `test/regress_table.jl`. A row of that table is run from the
repository alone, and these runs read two files that are not in it. Each run also wrote a table of
its rows (`.csv`), of the sets it solved (`_sets.csv`) and of its vessels (`_vessels.csv`), and
nine figures. Those are on the machine that made the runs. The `_vessels.csv` repeats the geometry
of the network file and stays out of the repository, as the prediction says.

## Against the prediction

"What decides it" in the prediction has three parts: every line and column marked firm in its
section 1 reads as given; every necrotic figure of its section 2 is within {{tol_nec}} points of
the figure given and every hypoxic figure within {{tol_hyp}}; each run ends
`9 of 9 checks passed`. `refs/network3d_working/check_runs.py` reads those figures from the
prediction itself and counts {{check:per_run}} items a run. What it compares was written, and tried
on the trial reports and on reports altered to miss, before any of the four outputs was seen. What
it printed for the four reports is in `refs/network3d_working/check_runs.txt`. In the table, the
four columns after the misses give the largest difference from the figure given, in points of the
tissue, with its sign.

{{table:check}}

{{check:verdict}}

Three things besides, which decide nothing:

- Parts 1 to 3 of each report read line for line as the trials on cells of 2 um had printed them
  before the runs ({{seen:lines}} lines a report, `refs/network3d_working/grid2um/`).
- The three sets of RUN R2 that had been solved on 2 um before the runs (section 3 of the
  prediction) came out the same to every digit written: {{seen:R2}}.
- The two runs on one network print the same network, the same vessels clotted and left without
  blood, and the same part 6. Only the oxygen figures differ between them.

**What kind of test this was.** The one the prediction names (section 4, item 6): a check that the
script does on cells of 2 um what it did on 3 to 8 um, on another machine and another version of
Julia. The expected oxygen figures came from the same script on coarser cells, so the agreement
says that the cell size does not carry the result. It is not a test of the rule, of the oxygen
values or of the networks' flows, and nothing here is compared with clots or necrosis seen in
these tumors.

## What the runs printed

The full tables are in the four reports. These are the parts the sentences below rest on.

**Vessels clotted by the abstract's rule, and the vessels the clots leave without blood.** The
same in both runs on a network. "9 + 2" is nine vessels clotted and two more left on no path
between two boundary nodes.

{{table:clotted}}

**Every vessel open**, % of the tissue:

{{table:open}}

**Tissue necrotic, % of the whole box, the abstract's rule:**

{{table:necrotic}}

**The same with the rule for the vessel's own width** (the threshold times the width factor of
step 7, which was computed for 350 um of TF only and not below 8 um):

{{table:necrotic_width}}

**With 350 um of TF and the abstract's rule**, % of the tissue:

{{table:350}}

## What can be said

These follow section 5 of the prediction, with the figures the runs printed.

- With 350 um of TF the abstract's rule closes {{R:A:written:350:clotted}} of the 61 vessels of the
  rat network and {{F:A:written:350:clotted}} of FaDu's 295 at the flows as written, and
  {{R:A:factor:350:clotted}} and {{F:A:factor:350:clotted}} at 40 nl/min. The array of the abstract
  closes about half of its vessels there (50.7%) by construction: its shear rates are drawn from a
  log-normal distribution with mean 77 1/s, whose median, 63 1/s, is the threshold for 350 um. The
  median wall shear rates here are {{R:median:written}} and {{F:median:written}} 1/s as written,
  and {{R:median:factor}} and {{F:median:factor}} 1/s at 40 nl/min.
- In a network a clot takes other vessels with it. With 350 um of TF and the flows as written, the
  clotted vessels leave {{R:A:written:350:dry}} more without blood in the rat network and
  {{F:A:written:350:dry}} in FaDu. With the rat oxygen values the rat network then has
  {{R2:A:written:350:necrotic}}% of its tissue necrotic, against {{R2:A:written:350:alone}}% with
  the clotted vessels alone and {{R2:open:necrotic}}% with every vessel open.
- The tissue lost depends on the network, the flow level and the oxygen values. At 350 um of TF
  with the abstract's rule it runs from nothing to most of the box (% of the tissue necrotic; in
  brackets the same with every vessel open, where that is not zero):

{{table:summary}}

What it does not show is unchanged from the prediction:

- That the rule is right. Nothing here is compared with clots or necrosis seen in these tumors.
- Anything about glioblastoma. One network is a rat mammary carcinoma and the other a human
  squamous carcinoma grown in a mouse, both in window chambers.
- Which flow level is the true one. The FaDu flows are a reconstruction from velocities at the
  boundary, the basis of the rat flows is not traced, and 40 nl/min is a setting. For FaDu the two
  levels differ {{F:fold}}-fold and give {{F:A:written:350:clotted_pct}} and
  {{F:A:factor:350:clotted_pct}} of the vessels clotted.
- The TF length. It is assumed, and the same on every vessel.

The limits that push in a known direction are in section 5 of the prediction and stand as written
there: one wall oxygen pressure on every vessel that carries blood, flows that are not worked out
again after the clots, faces of the box that pass no oxygen, and a rule computed in a flat channel.
For the third of these the column "away from the sides" is printed: with every vessel open and the
rat values, {{R2:open:necrotic}}% of the rat network's box is necrotic and
{{R2:open:away_necrotic}}% of its inner part.

## Showing these figures

The README that comes with the two network files allows non-commercial use "provided appropriate
acknowledgement is given". Anything shown from these runs should therefore name where the networks
come from: the two papers given in the prediction ("The two networks and their flows"), and the
programs they are distributed with, https://github.com/secomb/GreensV4, whose method that README
gives as Secomb TW, Hsu R, Park EY, Dewhirst MW. 2004 Green's function methods for analysis of
oxygen delivery to tissue by microvascular networks. Ann. Biomed. Eng 32, 1519-1529. That paper has
not been read here, and HemoOS does not use those programs: it reads the two network files and
solves its own oxygen equations.
