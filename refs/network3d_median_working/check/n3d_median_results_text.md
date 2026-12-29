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
with `-t 4`, each once, the four at the same time in four terminals. The two network files were in
a copy of https://github.com/secomb/GreensV4 kept beside the repository. They are not part of
HemoOS.

The text the runs printed reached the session that wrote the prediction in three lots, read at
13:48, 14:03 and 14:27 UTC. The first held one finished run (RUN R4), the second three (RUNs R3, R4
and F4), the third all four. A finished run was set against the prediction when it was first read,
and an unfinished one as far as it had printed. At none of the three readings did a line or a
figure that had been printed miss. The check file named below was printed for the four saved
reports, after the third.

{{table:runs}}

The reports are in `refs/network3d_median_working/runs/`, as the script writes them into
`results/`. They were cut out of the text the runs printed in the terminal by
`check_median_runs.py --save`. That text is the report with two kinds of line added: the number of
threads, and one line for every oxygen solve (the vessels without supply, the sweeps and the
seconds). Those lines are in `runs/terminal_lines/`, and the columns of the table above that count
solves, sweeps and seconds come from them. {{runs:zero}} The runs were not timed as a whole.
Nothing else of the terminal text is kept.

A report in `results/` on the machine that made it can be set beside its copy here, and should
give `same: identical`:

    julia --project=. test/regress.jl compare results/network3d_tumor1998_median77.txt refs/network3d_median_working/runs/network3d_tumor1998_median77.txt

As with the runs of 28 December, the four reports are not rows of `test/regress_table.jl`: a row of
that table is run from the repository alone, and these runs read two files that are not in it.
Each run also wrote a table of its rows (`.csv`), of the sets it solved (`_sets.csv`) and of its
vessels (`_vessels.csv`), and {{runs:figures}} figures. Those are on the machine that made the
runs, and the `_vessels.csv` stays out of the repository.

## Against the prediction

"What decides it" in the prediction has four parts: every line and column marked firm in its
section 1 reads as given; every figure with a star in its section 2 reads as given; every other
necrotic figure of section 2 is within {{tol_nec}} points of the figure given and every other
hypoxic figure within {{tol_hyp}}; each run ends `{{last}}`.
`refs/network3d_median_working/check_median_runs.py` reads those figures, the stars and both
tolerances from the prediction itself and counts {{check:per_run}} items a run. It was written, and
tried on stand-ins for the reports and on stand-ins altered to miss, before any of the four outputs
existed. What it printed for the four reports is in
`refs/network3d_median_working/check_median_runs.txt`. In the table, the four columns after the
stars give the largest difference of a figure without a star from the figure given, in points of
the tissue, with its sign.

{{table:check}}

{{check:verdict}}

Two things besides, which decide nothing:

- The first lines of each report read line for line as the same commands had printed them on cells
  of 2 um before the runs, when each was stopped after 105 seconds ({{seen:lines}} lines in RUNs R3,
  R4, F3 and F4; `refs/network3d_median_working/grid2um/`).
- The two runs on one network print the same network, the same vessels clotted and left without
  blood, and the same part 6. Only the oxygen figures differ between them.

**What kind of test this was.** The one the prediction names (section 4, item 8). For the
{{stars:total}} figures with a star, a test that the script does again what it did on 28 December:
the same set of vessels on the same cells gives the same figure. For the other {{plain:total}}, a
test that cells of 2 um give what cells of 4 and 5 um gave, at a flow level where far more vessels
close than on 28 December. It is not a test of the rule, of the oxygen values or of the networks'
flows, and nothing here is compared with clots or necrosis seen in these tumors.

## What the runs printed

The full tables are in the four reports. These are the parts the sentences below rest on. Every
flow of a file is multiplied by one number, {{R:scale}} for the rat network ({{R:inflow}} nl/min
into the box) and {{F:scale}} for FaDu ({{F:inflow}} nl/min), which puts the median wall shear rate
of its vessels at {{median}} 1/s.

**Vessels clotted, and the vessels the clots leave without blood.** The same in both runs on a
network. "{{example:clotted}} + {{example:dry}}" is {{example:clotted}} vessels clotted and
{{example:dry}} more left on no path between two boundary nodes.

{{table:clotted}}

**Every vessel open**, % of the tissue. These read as on 28 December: the flow level reaches the
oxygen only through the clots.

{{table:open}}

**Tissue necrotic, % of the whole box, the abstract's rule:**

{{table:necrotic}}

**The same with the rule for the vessel's own width** (the threshold times the width factor of
step 7, which was computed for 350 um of TF only and not below 8 um):

{{table:necrotic_width}}

**With 350 um of TF and the abstract's rule**, % of the tissue:

{{table:350}}

## The three flow levels on one axis

The abstract's rule closes a vessel whose wall shear rate is below a threshold set by the TF
length. A flow level multiplies every shear rate of a network by one number, so the level and the
TF length reach the rule only through the threshold divided by that number (item 2 of "What the
level means" in the prediction). Dividing the threshold by the median wall shear rate of the
vessels at the level puts the rows of 28 December (the flows as written in the file, and 40 nl/min
into the box) and the rows of these runs on one axis for each network. At 1.0 the threshold is the
median, and the vessels slower than the median, half of them, clot. The array of the abstract with
350 um of TF is at 1.0: its median shear rate is 63.08 1/s and the threshold for 350 um is 63.025.

Along the axis the clotted vessels are nested: a row further along closes every vessel of the rows
before it, and may close more. The vessels left without blood follow from those that clot, and a
vessel that still carries blood is held at the same wall oxygen pressure at every level. So in this
model the tissue lost depends only on the place on the axis, for one network and one set of oxygen
values. That the rows of three levels lie on one curve is how the model is built. The runs did not
find it.

Rat network, {{R:axis:rows}} rows from {{R:axis:min}} to {{R:axis:max}} (necrotic: % of the tissue,
whole box):

{{table:axis:R}}

FaDu, {{F:axis:rows}} rows from {{F:axis:min}} to {{F:axis:max}}:

{{table:axis:F}}

{{axis:added}}

{{axis:same}} {{axis:monotone}}

Half of the vessels clot at 1.0, which lies between the rows of these runs for 400 and 500 um of
TF ({{half:x}} on the axis). In FaDu {{F:half:below}} and {{F:half:above}} of the vessels clot in
those two rows, {{F:half:without}} of the vessel length is without supply, and the tissue necrotic
is {{F:half:default}} with the default oxygen values and {{F:half:rat}} with the rat values. The
case the abstract is about, half of the vessels clotted, lies between those two rows. No run was
made at 1.0 itself: there the count made apart from the script gives {{F:one:clotted}} of FaDu's
vessels clotted and {{F:one:dry}} more left without blood, {{F:one:without}}% of the vessel length
without supply, and no oxygen figure.

In the rat network the median is one of eight outlets that share one wall shear rate (item 3 of
"What the level means" in the prediction), so what clots at 1.0 turns on the fourth digit of the
file. Its two rows have {{R:half:below}} and {{R:half:above}} of the vessels clotted, and the second
is the step that the file makes (below): the tissue necrotic is {{R:half:default}} with the default
values and {{R:half:rat}} with the rat values. That pair of rows says nothing about half of the
vessels clotted.

Being at the same place on the axis does not make a network the array. The shear rates of the two
files are spread far wider than the array's (section 4, item 5 of the prediction), so away from
1.0 a different share of the vessels clots.

## What can be said

These follow section 5 of the prediction, with the figures the runs printed.

- With the median wall shear rate at {{median}} 1/s and 350 um of TF, the abstract's rule closes
  {{R:350:clotted}} of the 61 vessels of the rat network and {{F:350:clotted}} of FaDu's 295. The
  clots leave {{R:350:dry}} and {{F:350:dry}} more without blood, so that {{R:350:without}}% and
  {{F:350:without}}% of the vessel length is without supply.
- The tissue lost with 350 um of TF and the abstract's rule (% of the tissue necrotic; in brackets
  the same with every vessel open, where that is not zero):

{{table:summary}}

- In FaDu the loss rises steeply with the TF length once most of the vessel length is without
  supply. With the default oxygen values {{F3:steep}}.
- Read with the tables of 28 December on one axis, the threshold divided by the median shear rate,
  these runs cover the part near the abstract's shear rate (the section above).

One more thing the tables show. Section 5 of the prediction did not list it; the columns it rests
on are in section 2:

- In FaDu most of the tissue lost is lost with the vessels the clots leave without blood. With 400
  and 500 um of TF, where {{F:clotted:400_500}} of its vessels are clotted, the clotted vessels
  alone leave {{F3:alone}} of the tissue necrotic with the default oxygen values and {{F4:alone}}
  with the rat values. With the vessels they leave without blood taken away too it is {{F3:with}}
  (default values) and {{F4:with}} (rat values). The array of the abstract has no such vessels:
  its vessels lie side by side and a blocked one takes no other with it. FaDu is about as dense as
  the array run at 78 um (part 1 of its report gives {{F:dense}} um for straight parallel vessels
  of its length per volume), and
  that array, with the default oxygen values and 350 um of TF, had {{array78}}
  (`expected/step3_array_78_cv0.7_n160.txt`). In the rat network before its step, with 350 um of
  TF, the clotted vessels alone give {{R3:alone350}}% and all the vessels without supply
  {{R3:with350}}% (default values), and {{R4:alone350}}% and {{R4:with350}}% with the rat values.

What it does not show:

- The abstract's own case, half of the vessels clotted with 350 um of TF. Here {{R:350:pct}}% and
  {{F:350:pct}}% clot with 350 um. Half is passed between the rows for 400 and 500 um in both
  networks; those rows lie on either side of the case and are not it.
- That the two networks agree. With 350 um of TF and the abstract's rule the rat network and FaDu
  lose nearly the same share of the tissue: {{two:350}}. That is two different curves crossing.
  With 300 um of TF the rat network loses more ({{two:300}}), and with 400 um FaDu does
  ({{two:400}}). This point was added after the reports were read.
- That {{median}} 1/s is the median wall shear rate of these tumors or of a glioblastoma. It is the
  mean of one study in human melanoma, used here as a level.
- That the rule is right, or anything about glioblastoma. Nothing is compared with clots or
  necrosis seen in these tumors, and neither network is a glioblastoma.
- The step of the rat network. Its rows for 500 and 600 um of TF, and its own-width rows from
  400 um, read 100% necrotic because eight outlets of the file share one wall shear rate and close
  together (section 4, item 4 of the prediction). The row before the step, 400 um with the
  abstract's rule, reads {{R:before_step}}. FaDu has no such rows.
- The TF length. It is assumed, and the same on every vessel.

Limits that push in a known direction, as the prediction gives them (section 5):

- At a third to a half of the mapped flow, less oxygen would reach the tissue than here, where
  every vessel that carries blood keeps its wall pressure. The loss here is from the clots alone.
- The flows are not worked out again after the clots, the faces of the box pass no oxygen, and the
  rule was computed in a flat channel.

## Showing these figures

What `refs/network3d_results.md` says under this heading holds here too: anything shown from these
runs names where the two networks come from.
