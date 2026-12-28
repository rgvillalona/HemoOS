# The two mapped tumor networks at the shear rate of the abstract's array: what is expected, written before the runs

This note was committed before any of the four runs below was made. It is not a blind forecast.
Three things were known when it was written:

- The four runs of 28 December 2026 on the same networks, on cells of 2 um
  (`refs/network3d_results.md`). The grid and the open network are the same now as then, and some
  of the sets of vessels are the same. A figure below that those runs fix carries a star and is to
  read exactly.
- Trials of the new flow level on coarser cells (4 to 8 um), each under two minutes, and a check
  written apart from the script (section 4). The figures without a star come from the trials.
- The first lines of each of the four runs on cells of 2 um, from trials stopped after 105 seconds
  (section 3).

The first output of each run is to be reported whatever it says (CLAUDE.md).

## The four runs

    RUN R3   julia --project=. -t 4 scripts/rule_in_network3d.jl <folder>/Tumor1998/network.dat median=77
             writes results/network3d_tumor1998_median77.txt
    RUN R4   julia --project=. -t 4 scripts/rule_in_network3d.jl <folder>/Tumor1998/network.dat measured median=77
             writes results/network3d_tumor1998_measured_median77.txt
    RUN F3   julia --project=. -t 4 scripts/rule_in_network3d.jl <folder>/Tumor_FaDu1012/network.dat median=77
             writes results/network3d_tumor_fadu1012_median77.txt
    RUN F4   julia --project=. -t 4 scripts/rule_in_network3d.jl <folder>/Tumor_FaDu1012/network.dat measured median=77
             writes results/network3d_tumor_fadu1012_measured_median77.txt

The numbering goes on from `refs/network3d_prediction.md` (R1, R2, F1, F2). `<folder>` is a copy of
https://github.com/secomb/GreensV4 kept outside this repository, as before. The network files and
the `_vessels.csv` each run writes stay out of the repository.

**Why.** The shear rates of the abstract's vessel array are drawn around 77 1/s, the mean wall
shear rate Fisher et al. (2016) give for vessels of human melanoma; the same source gives 188 1/s
for tumors in mice (`refs/step3_notes.md`, the table of values). The two mapped networks come from
a rat and from a mouse. On 28 December their flows were taken as the files give them and at
40 nl/min into each box. The median wall shear rate of their vessels was
@MED_R@ and @MEDF_R@ 1/s in the rat network at those two levels, and @MED_F@ and @MEDF_F@ 1/s in
FaDu. With 350 um of TF the abstract's rule then closed @R350_RW@ and @R350_RF@ of the rat
network's 61 vessels, and @R350_FW@ and @R350_FF@ of FaDu's 295. Neither network was looked at
near the shear rate the abstract assumes. These runs put both at one level, set by that shear
rate.

**The level.** Every flow of a file is multiplied by one number, chosen so that the median wall
shear rate of the network's vessels is 77 1/s: @SC_R@ for the rat network (@IN_R@ nl/min into the
box) and @SC_F@ for FaDu (@IN_F@ nl/min). The median is over the vessels by number, and a vessel's
shear rate is the mean along its length, as on 28 December.

**What stays as on 28 December.** The networks and their vessels, both forms of the rule, the
vessels left without blood, the oxygen equations and both sets of oxygen values, the cells of 2 um
and the levels of 0.7 and 7 mmHg. The script is the same but for the new argument.

## What the level means

1. **77 1/s is a mean, and here it is made a median.** The array draws its shear rates from a
   log-normal distribution with mean 77 1/s and coefficient of variation 0.7, so its median is
   @ARR_MED@ 1/s. The mean of a mapped network is carried by its few fastest vessels: mean over
   median is @MM_R@ in the rat file and @MM_F@ in FaDu's, against @ARR_MM@ in the array. The
   median does not depend on those vessels, so the median is what is set. There is no one right way
   to put a mapped network "at 77 1/s"; items 2 and 3 say what the other ways would do.
2. **The rule sees only the threshold divided by the shear rate.** So a table at one level can be
   read at any other. At a level with median m, the case "L um of TF" is the case of these runs
   whose threshold is 77/m times the threshold of L. For 350 um of TF and the abstract's rule:

@READ@

   The counts are made apart from the script (item 2 of section 4). The necrotic shares are those
   the runs of 28 December printed, for the default and for the rat oxygen values. With the median
   at the array's own median, the 350 um case is the case of these runs for a threshold of
   @READ_ARR_THR@ 1/s, between their rows for 400 and 500 um. With the mean at 77 1/s it lies
   past the last row in the rat network, where every vessel is without supply, and in FaDu it is
   close to the 40 nl/min level of 28 December (median @READ_MEAN_F_MED@ against @MEDF_F@ 1/s).
3. **Why not the array's own median.** In the rat file @G_N@ vessels have one wall shear rate,
   @G_LO@ to @G_HI@ 1/s as written (item 4 of section 4). The median of the file is one of them.
   With the median put at @ARR_MED@ 1/s they would lie at @G_ARR_LO@ to @G_ARR_HI@ 1/s, and the
   threshold for 350 um, 63.025 1/s, falls among them: @G_ARR_BELOW@ of the @G_N@ would close
   and the rest not, on the fourth digit of a file whose flows are relative. At 77 they lie at
   @G_AT_LO@ to @G_AT_HI@ 1/s, @G_ABOVE_400@% above the threshold of the 400 um row and
   @G_BELOW_500@% below that of the 500 um row.
4. **The flow level reaches the oxygen only through the clots.** A vessel that still carries blood
   is held at the same wall oxygen pressure as on 28 December, whatever its flow. In a real
   network less flow would bring in less oxygen; the model leaves that out at every level. So
   part 4, every vessel open, reads as on 28 December, and what these runs add is what the clots
   do at this level.

## What decides it

1. Every line and column marked firm in section 1 reads as given.
2. Every figure with a star in section 2 reads as given.
3. Every other necrotic figure in section 2 is within 2.0 points of the figure given, and every
   other hypoxic figure within 2.5 points.
4. Each run ends `9 of 9 checks passed`.

Anything else is a miss.

## 1. Firm: the network, the level, the rule, the grid and the open network

RUNs R3 and R4, part 1 (the report prints each item on one line):

@P1R@

RUNs F3 and F4, part 1:

@P1F@

The first six lines of each are the lines of 28 December. All four runs then print four `PASS`
lines: the file is read whole, the nodes lie in the box, flow is conserved (largest imbalance
@IMB_R@% in the rat file, @IMB_F@% in FaDu's), and with no clot every vessel lies on a path
between two boundary nodes.

Part 3, the grid, and one straight vessel alone on it, as the runs of 28 December printed them on
cells of 2 um. Distances are those out to which the tissue stays above 0.7 mmHg.

| run | cells | lumens, % of cells | vessel width, um | in one dimension, um | centre line through a cell, um | centre line along an edge, um |
|---|---|---|---|---|---|---|
@P3@

Part 4, every vessel open, as the runs of 28 December printed it (% of the tissue):

| run | necrotic | hypoxic | necrotic away from the sides | hypoxic away from the sides | as in the run of 28 December |
|---|---|---|---|---|---|
@OPEN@

Part 5, the columns that do not depend on oxygen. "A" is the abstract's rule (a channel 20 um tall
for every vessel), "W" the rule for the vessel's own width. Clotted vessels are given as a number
and as a share of the vessels; "% length" is a share of the vessel length of the network; "without
supply" is clotted plus left without blood.

RUNs R3 and R4, flows times @SC_R@ (@IN_R@ nl/min), 61 vessels:

@C_R@

RUNs F3 and F4, flows times @SC_F@ (@IN_F@ nl/min), 295 vessels:

@C_F@

The column "20-um threshold" reads @THR@ in every table.

Part 6, RUNs R3 and R4:

@P6R@

Part 6, RUNs F3 and F4:

@P6F@

Part 7 begins `the @NSETS_R@ distinct sets solved` in RUNs R3 and R4 and
`the @NSETS_F@ distinct sets solved` in RUNs F3 and F4.

## 2. Expected: tissue necrotic and hypoxic, % of the tissue

"Away from sides" is the necrotic share when 50 um along the four sides of the box is left out.
"Clots alone" is the necrotic share when only the clotted vessels are taken away, and the vessels
left without blood still supply.

A star marks a figure that is to read exactly. It is one of two kinds. Either the set of vessels
without supply is one that a run of 28 December solved, with the same network and oxygen values on
the same cells of 2 um: every solve starts from the same field, that of the open network, so the
same set gives the same figure. That was tried on the coarser cells, where the trials for this
note and those for the note of 27 December solved the same sets apart:
@PRINCIPLE@ on the same cells, with no difference in any digit.
Or no vessel is left with supply, and the tissue is necrotic throughout. A figure without a star
is that of a trial on the coarser cells named with the table.

RUN R3, rat network, default oxygen values (from cells of @H_R3@ um; @ST_R3@ of 64 figures carry a star):

| TF length, um | A necrotic | A away from sides | A hypoxic | A clots alone | W necrotic | W away from sides | W hypoxic | W clots alone |
|---|---|---|---|---|---|---|---|---|
@X_R3@

RUN R4, rat network, rat oxygen values (from cells of @H_R4@ um; @ST_R4@ of 64 figures carry a star):

| TF length, um | A necrotic | A away from sides | A hypoxic | A clots alone | W necrotic | W away from sides | W hypoxic | W clots alone |
|---|---|---|---|---|---|---|---|---|
@X_R4@

RUN F3, FaDu, default oxygen values (from cells of @H_F3@ um; @ST_F3@ of 64 figures carry a star):

| TF length, um | A necrotic | A away from sides | A hypoxic | A clots alone | W necrotic | W away from sides | W hypoxic | W clots alone |
|---|---|---|---|---|---|---|---|---|
@X_F3@

RUN F4, FaDu, rat oxygen values (from cells of @H_F4@ um; @ST_F4@ of 64 figures carry a star):

| TF length, um | A necrotic | A away from sides | A hypoxic | A clots alone | W necrotic | W away from sides | W hypoxic | W clots alone |
|---|---|---|---|---|---|---|---|---|
@X_F4@

Where the stars come from. "With them" is the set of clotted vessels and those left without
blood, "clots alone" the clotted vessels only; the right-hand columns name the row of 28 December
that solved the same vessels, by its flow level, rule and TF length.

| network | row of these runs | with them: the same vessels as | clots alone: the same vessels as |
|---|---|---|---|
@SAME@

## 3. Seen on cells of 2 um already

These are results already and not forecasts.

The grid table and part 4 of section 1, and every figure with a star, come from the runs of
28 December.

Each of the four commands above was also started for this note and stopped after 105 seconds,
which is before a run writes any file. What each had printed by then is kept in
`refs/network3d_median_working/grid2um/`, and every line of it is the line that sections 1 and 2
give:

@SEEN@

Nothing else of these four runs has been solved on cells of 2 um.

## 4. Said before the runs, so that the result cannot be re-read afterwards

1. **What was changed in the script.** One argument, `median=<1/s>`, which replaces the two flow
   levels by one, puts `_median<value>` into the names of the files, prints the flows as written
   beside the level in part 1 and names the level in the titles of the figures. Without the
   argument the script writes what it wrote: on the rat network with cells of 6 um the report,
   the two tables, the `_vessels.csv` and the nine figures are the same byte for byte before and
   after the change. An argument that is not understood now stops the run with a message;
   before, any argument after the third was passed over.
2. **The check written apart from the script.** `refs/network3d_median_working/check/n3d_median.py`
   uses the reader, the vessels, the rule, the resistor network and the oxygen solver of the
   check of 27 December (`refs/network3d_working/check/n3d_check.py`) and adds the level. It
   gives the script's counts and lengths in all 32 rows of section 1 and the same number of
   distinct sets, @NSETS_R@ and @NSETS_F@. With the rat values on cells of 5 um (rat network) and
   6 um (FaDu) its oxygen solver gives exactly the script's necrotic and hypoxic shares in all 33
   cases of each network: every vessel open, and every row with and without the vessels left
   without blood (`refs/network3d_median_working/python/compare.txt`). It also names the rows
   that repeat a set of 28 December (the last table of section 2). At this level no vessel's
   shear rate is nearer to a threshold than @GAP_R@% of it (rat network) and @GAP_F@% (FaDu), so
   the counts do not turn on rounding.
3. **How far the cell size moves the figures.** The largest change of any of the 16 rows between
   two cell sizes in the trials, in points:

| network, oxygen values | cells, um | necrotic | hypoxic | necrotic away from the sides | necrotic, clots alone |
|---|---|---|---|---|---|
@TREND@

   The largest step is
   @TREND_MAX@.
   On 28 December the figures on 2 um were at most @D28_NEC@ (necrotic), @D28_IN@ (away from the
   sides), @D28_HYP@ (hypoxic) and @D28_ALONE@ points (clots alone) from those expected from
   cells of 4 to 6 um (`refs/network3d_working/check_runs.txt`). The tolerances are left where
   they were, 2.0 and 2.5. Every figure with a star lies within its tolerance of the trial figure
   it replaces; the largest difference is @STAR_MAX@ points.
4. **The step in the rat network is made by the file.** @G_N@ of the rat file's vessels have one
   wall shear rate to within @G_SPREAD@%, with diameters from @G_DLO@ to @G_DHI@ um: their flows
   follow the cube of the diameter. All @G_N@ end at the boundary of the box and carry blood out
   of it; the file has @B_ALL@ vessels at the boundary, @B_IN@ with flow in and @B_OUT@ with flow
   out. Equal wall shear rate at these outlets looks like a condition set when the flows were
   computed, not a measurement; the paper has not been read. Under the abstract's rule the @G_N@
   close together at any level that puts no threshold among them (item 3 of "What the level
   means" names one that does). At this level that is between 400 and 500 um of TF. With
   400 um, @G_BEFORE@ of the 61 vessels are without supply and @G_BOPEN@ boundary vessels still
   carry blood, the @G_N@ among them. Closing the @G_N@ as well, and nothing else, leaves every
   vessel without supply. Under the own-width rule the last @GW_OPEN@ of them close between
   @GW_LAST@ and @GW_FIRST@ um, and that too leaves every vessel without supply. So the rows for
   500 and 600 um, and the own-width rows from 400 um, read 100% necrotic for a reason that lies
   in the file. That step is not a finding about tumors.
5. **The shear rates of the files are spread far wider than the array assumes.** The ninetieth
   percentile is @P9010_R@ times the tenth in the rat file and @P9010_F@ times in FaDu's, against
   @ARR_P9010@ times in the array; the coefficient of variation is @CV_R@ and @CV_F@ against 0.7.
   More vessels lie far below the median and far above it, so the share that closes rises more
   slowly with the TF length: from @SH100_R@% and @SH100_F@% of the vessels at 100 um to
   @SH600_R@% and @SH600_F@% at 600 um, where the array's distribution with its median at 77 1/s
   would give @SH100_A@% and @SH600_A@% (from the distribution itself; no array was drawn). This
   holds for the flows as the files give them: computed from boundary velocities in FaDu, relative
   and of untraced basis in the rat file.
6. **Time is not part of the prediction.** From the runs of 28 December, on four threads and all
   four at once: about 20 minutes for RUN R3, 10 for R4, 25 for F4 and 35 to 55 for F3. RUNs F3
   and F4 hold about 15 million cells and need about 1 GB each.
7. **Keep the first output.** The file names are new, so a first run overwrites nothing, and the
   files of 28 December are not touched. A second run replaces the new files without warning, and
   `results/` is not tracked by git.
8. **What kind of test this is.** For the figures with a star, a test that the script does again
   what it did on 28 December. For the others, a test that 2 um gives what 4 and 5 um gave, at a
   flow level where far more vessels close than on 28 December. It is not a test of the rule, of
   the oxygen values or of the flows. The stopping rule, the single vessel on the grid and the
   line endings were tried for `refs/network3d_prediction.md` and are not tried again.

## 5. What the result may be used for

If it holds, these can be said, with the figures the runs print:

- With the median wall shear rate at 77 1/s and 350 um of TF, the abstract's rule closes
  @S5_CLOT_R@ of the 61 vessels of the rat network and @S5_CLOT_F@ of FaDu's 295. The clots leave
  @S5_DRY_R@ and @S5_DRY_F@ more without blood, so that @S5_LEN_R@% and @S5_LEN_F@% of the vessel
  length is without supply.
- The tissue lost with 350 um of TF and the abstract's rule (% of the tissue necrotic, from the
  coarser cells):

  | | default oxygen values | rat oxygen values |
  |---|---|---|
  | rat network | @S5_R3@ | @S5_R4@ (@S5_R4O@ with every vessel open) |
  | FaDu | @S5_F3@ | @S5_F4@ |

- In FaDu the loss rises steeply with the TF length once most of the vessel length is without
  supply: with the default values from @S5_F3_300@% at 300 um to @S5_F3_400@% at 400 and
  @S5_F3_600@% at 600 um.
- Read with the tables of 28 December on one axis, the threshold divided by the median shear
  rate, these runs cover the part near the abstract's shear rate. It lay between FaDu's two
  levels of 28 December and below both of the rat network's.

What it does not show:

- The abstract's own case, half of the vessels clotted with 350 um of TF. Here @SH350_R@% and
  @SH350_F@% clot with 350 um; half is passed between the rows for 400 and 500 um in both
  networks.
- That 77 1/s is the median wall shear rate of these tumors or of a glioblastoma. It is the mean
  of one study in human melanoma, used here as a level.
- That the rule is right, or anything about glioblastoma. Nothing is compared with clots or
  necrosis seen in these tumors, and neither network is a glioblastoma.
- The step of the rat network between 400 and 500 um of TF (item 4 of section 4).
- The TF length. It is assumed, and the same on every vessel.

Limits that push in a known direction:

- At a third to a half of the mapped flow, less oxygen would reach the tissue than here, where
  every vessel that carries blood keeps its wall pressure. The loss here is from the clots alone.
- The flows are not worked out again after the clots, the faces of the box pass no oxygen, and the
  rule was computed in a flat channel: as in `refs/network3d_prediction.md`, section 5.

If it misses: the output is reported as it is, and the reasoning above is wrong at the place the
miss names.
