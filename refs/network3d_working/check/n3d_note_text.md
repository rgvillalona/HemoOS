# The clotting rule in two mapped tumor networks, in three dimensions: what is expected, written before the runs

This note was committed before any of the four runs below was made. It is not a blind forecast.
While `scripts/rule_in_network3d.jl` was being written it was tried on coarser cells (3 to 8 um),
each trial under two minutes, and the figures below come from those trials and from a check written
apart from the script (section 4). What the four runs add is the cell size of the abstract, 2 um,
and the full tables at that size. The first output of each run is to be reported whatever it says
(CLAUDE.md).

## The four runs

    RUN R1   julia --project=. -t 4 scripts/rule_in_network3d.jl <folder>/Tumor1998/network.dat
             writes results/network3d_tumor1998.txt
    RUN R2   julia --project=. -t 4 scripts/rule_in_network3d.jl <folder>/Tumor1998/network.dat measured
             writes results/network3d_tumor1998_measured.txt
    RUN F1   julia --project=. -t 4 scripts/rule_in_network3d.jl <folder>/Tumor_FaDu1012/network.dat
             writes results/network3d_tumor_fadu1012.txt
    RUN F2   julia --project=. -t 4 scripts/rule_in_network3d.jl <folder>/Tumor_FaDu1012/network.dat measured
             writes results/network3d_tumor_fadu1012_measured.txt

`<folder>` is a copy of https://github.com/secomb/GreensV4 kept outside this repository. The two
network files are not part of HemoOS: the README that comes with them allows non-commercial use
with acknowledgement, and there is no licence file. Each run also writes a `_vessels.csv`, which
repeats the geometry of the network file. It stays out of the repository for the same reason.

**Why.** The vessel array of the CMBE abstract is a regular lattice of straight parallel vessels,
its shear rates are drawn from an assumed distribution, and "the array is not a flow network". These
runs put the same rule and the same oxygen equations on two networks that were mapped in living
tumors, in three dimensions, with the flows that come with the maps.

**What stays as in the abstract.** The rule: coagulation starts below 19.4, 37.0, 71.7 and 140.1 1/s
with 100, 200, 400 and 800 um of TF, straight lines between, and the same TF length on every vessel.
The oxygen equations and both sets of oxygen values. Necrotic below 0.7 mmHg, hypoxic from 0.7 to
7 mmHg. Cells of 2 um. A clotted vessel supplies no oxygen.

**What is new.**

- The vessels are where they were mapped, each at its own width, in a box with no flux through its
  faces.
- A vessel is the run of segments between two branch points. Its wall shear rate is
  32 Q / (pi d^3), from the flow and the diameter of each of its segments in the file, averaged
  along its length.
- A vessel that the clots leave on no path between two boundary nodes carries no blood and supplies
  no oxygen either. The tables call it "left without blood". The flows in the other vessels are not
  worked out again.
- A second form of the rule, in which the threshold is multiplied by the width factor of step 7
  (`expected/step7.txt`: 2.4 at 8 um, 1.804 at 10, 1.258 at 14, 1.0 at 20, 0.905 at 28, 0.851 at
  40). That factor was computed for 350 um of TF only. Below 8 um it was not computed and is held
  at 2.4 here; 42.5% of the rat network's length and 22.7% of FaDu's is that thin.
- Two flow levels: the flows as written in the file, and those flows times the factor in the
  `SoluteParams.dat` beside the file.

## The two networks and their flows

Citation details are as PubMed gives them. The sentences in quotation marks are from the full texts
in PubMed Central.

- **Tumor1998.** A mammary carcinoma, R3230Ac, in a rat: the network of Secomb, Hsu, Braun, Ross,
  Gross and Dewhirst, Adv Exp Med Biol 1998;454:629-34 (PMID 9889943,
  https://doi.org/10.1007/978-1-4615-4863-8_74). That paper has not been read, and how its flows
  were obtained is not traced here. The flow column of the file is headed "rel. flow" and adds up to
  30.0 into the box. The file's factor is 1.333333, which makes 40.0 nl/min.
- **Tumor_FaDu1012.** FaDu, a human squamous cell carcinoma, grown in a window chamber on the back
  of a mouse: the network of Pries et al., PLoS Comput Biol 2009;5:e1000394 (PMID 19478883,
  https://doi.org/10.1371/journal.pcbi.1000394). The paper counts 290 vessels in an area of about
  1 by 0.8 mm; the file has 295 between branch points. Its flows are computed, not measured vessel
  by vessel: velocities were measured, or classed as slow, medium or fast, in the boundary segments,
  and then "volume flow rates and nodal ... pressures were calculated by iteratively solving a
  system of linear equations". The file adds up to 230.37 nl/min into the box. The file's factor is
  0.1736337, which makes 40.0 nl/min.
- **40 nl/min.** Foehrenbacher et al., Front Oncol 2013;3:263 (PMID 24109591,
  https://doi.org/10.3389/fonc.2013.00263) used both networks and write that the rat network
  "showed 1.8-fold higher total blood inflow per tissue volume". 40 nl/min into 0.0658 mm^3 against
  40 nl/min into 0.1203 mm^3 is 1.83, so their runs had 40 nl/min into each network. That is the
  level called "times the factor" below.
- The oxygen values called "measured" (26 mmHg at the wall, 10.7 mmHg/s; `refs/cmbe_record.md`) are
  from R3230Ac too, the tumor of the rat network.

## What decides it

1. Every line and column marked firm in section 1 reads as given.
2. Every necrotic figure in section 2 is within 2.0 points of the figure given, and every hypoxic
   figure within 2.5 points. That covers the three necrotic columns and the table for every vessel
   open.
3. Each run ends `9 of 9 checks passed`.

Anything else is a miss.

## 1. Firm: the network, the rule and the grid

None of this depends on the oxygen values, and only the grid table depends on the cell size. Every
trial printed these lines alike, and the numbers in them were computed a second time by the check
of section 4.

RUNs R1 and R2, part 1 (the report prints each item on one line):

@P1RAT@

RUNs F1 and F2, part 1:

@P1FADU@

All four runs then print four `PASS` lines: the file is read whole, the nodes lie in the box, flow
is conserved (largest imbalance 0.2% in the rat file, 0.001% in FaDu's), and with no clot every
vessel lies on a path between two boundary nodes.

Part 3, the grid, and one straight vessel alone on it. These were seen on cells of 2 um, in trials
that stopped before any oxygen was solved for the network. Distances are those out to which the
tissue stays above 0.7 mmHg.

| run | cells | lumens, % of cells | vessel width, um | in one dimension, um | centre line through a cell, um | centre line along an edge, um |
|---|---|---|---|---|---|---|
@P3@

Part 5, the columns that do not depend on oxygen. "A" is the abstract's rule (a channel 20 um tall
for every vessel), "W" the rule for the vessel's own width. Clotted vessels are given as a number
and as a share of the vessels; "% length" is a share of the vessel length of the network; "without
supply" is clotted plus left without blood.

RUNs R1 and R2, flows as written (30.0 nl/min), 61 vessels:

@C_RAT_W@

RUNs R1 and R2, flows times 1.333333 (40.0 nl/min):

@C_RAT_F@

RUNs F1 and F2, flows as written (230.37 nl/min), 295 vessels:

@C_FADU_W@

RUNs F1 and F2, flows times 0.1736337 (40.0 nl/min):

@C_FADU_F@

The column "20-um threshold" reads @THR@ in every table.

Part 6, RUNs R1 and R2:

@P6RAT@

Part 6, RUNs F1 and F2:

@P6FADU@

Part 7 begins `the @NSETS_RAT@ distinct sets solved` in RUNs R1 and R2 and `the @NSETS_FADU@ distinct sets solved` in
RUNs F1 and F2.

## 2. Expected: tissue necrotic and hypoxic, % of the tissue

The figures are those of trials on the coarser cells named with each table. "Away from sides" is
the necrotic share when 50 um along the four sides of the box is left out. "Clots alone" is the
necrotic share when only the clotted vessels are taken away, and the vessels left without blood
still supply.

With every vessel open (part 4):

| run | necrotic, % | hypoxic, % | necrotic away from the sides, % | hypoxic away from the sides, % | from cells of |
|---|---|---|---|---|---|
| R1 | @O_R1@ | 5 um |
| R2 | @O_R2@ | 4 um |
| F1 | @O_F1@ | 6 um |
| F2 | @O_F2@ | 5 um |

RUN R1, rat network, default oxygen values, flows as written (from cells of 5 um):

@X_R1_W@

RUN R1, flows times the factor:

@X_R1_F@

RUN R2, rat network, rat oxygen values, flows as written (from cells of 4 um):

@X_R2_W@

RUN R2, flows times the factor:

@X_R2_F@

RUN F1, FaDu network, default oxygen values, flows as written (from cells of 6 um):

@X_F1_W@

RUN F1, flows times the factor:

@X_F1_F@

RUN F2, FaDu network, rat oxygen values, flows as written (from cells of 5 um):

@X_F2_W@

RUN F2, flows times the factor:

@X_F2_F@

## 3. Seen on cells of 2 um already

Two things are results already and not forecasts.

- The grid table of section 1, for all four runs.
- For RUN R2, from a trial of an earlier state of the script that was stopped after three sets:
  with every vessel open 4.96% necrotic and 34.69% hypoxic (0.73% and 28.14% away from the sides);
  at the flows times the factor with the abstract's rule, 5.5% necrotic and 37.4% hypoxic with
  100 um of TF, and 8.2% and 40.0% with 350 um. The tables above give @S3_OPEN@, @S3_100@,
  @S3_350@ from cells of 4 um.

No set of RUNs R1, F1 or F2 has been solved on cells of 2 um.

## 4. Said before the runs, so that the result cannot be re-read afterwards

1. **The check written apart from the script.** `refs/network3d_working/check/n3d_check.py` reads
   the network files with its own reader, builds the vessels with its own walk, reads the rule from
   its own copy of the two tables, and finds the vessels left without blood another way: it solves
   a resistor network with a random conductance on every open vessel and a random pressure at every
   boundary node, twice, and counts the vessels with a flow. The script uses the blocks of the
   graph. Both give the same number of vessels and the same length of vessel in all 64 rows of
   section 1 (the smallest flow counted is 3.5e-6 and the largest not counted 7e-16, on pressures
   between 0 and 1). The check also holds
   its own oxygen solver. On cells of 5 um (rat network) and 6 um (FaDu) it gives the script's
   necrotic and hypoxic shares to every digit written, and the same number of sweeps, in 14 sets
   from no vessel to 232 without supply (`refs/network3d_working/python/compare.txt`). So the
   lumens, the sets, the solver and the counting of the script are what this note says they are.
   That check does not test the oxygen equations themselves or the rule.
2. **How far the cell size moves the figures.** The largest change of any row between two cell
   sizes in the trials, in points:

@TREND@

   The three sets of section 3 moved by 0.1 to 0.2 (necrotic) and 0.5 to 0.7 (hypoxic) from 4 um
   to 2 um. Taking the largest step of each stage from 6 um down to 2 um, the steps add up to about
   1.5 for a necrotic figure and 1.8 for a hypoxic one. The tolerances, 2.0 and 2.5, are set above
   that. The steps change sign from one stage to the next, because a vessel a few cells wide is
   drawn differently on each grid, so no extrapolation to 2 um is offered.
3. **The single vessel.** On cells of 2 um one vessel alone is within 2% of the one-dimensional
   distance for every width tried (section 1). On cells of 3 um the thinnest vessel of the rat file
   is 8% short when its centre line runs through the middle of a cell, and the script's check
   fails, as it should. That is why the runs are on 2 um and not coarser.
4. **The stopping rule.** A solve stops when no cell changes by more than 1e-5 mmHg in a sweep.
   With a rule a hundred times tighter, one trial (FaDu, rat values, 4 um, twelve sets) wrote the
   same report to every digit. In the tables that keep more digits the necrotic shares are the same
   and the hypoxic shares differ by 0.0002 points at most.
5. **Line endings.** A copy of the network files made on Windows may have other line endings. A
   trial on such copies of both networks wrote the same three files, byte for byte.
6. **What kind of test this is.** A check that the script does on 2 um what it did on 3 to 8 um,
   on another machine and another version of Julia. It is not a test of the rule, of the oxygen
   values or of the networks' flows. A miss in section 1 would mean the file is read differently
   there. A miss in section 2 would mean the cell size matters more than the trials say.
7. **One loose comparison with other people's model.** Secomb, Hsu and Dewhirst, Int J Radiat Oncol
   Biol Phys 2004;59:572-8 (PMID 15145178, https://doi.org/10.1016/j.ijrobp.2004.01.039) simulate
   a small tumor region with a three-dimensional network taken from observations in living tissue,
   and report: "Predicted hypoxic fractions were 37% in the control state". Their level is 5 mmHg,
   not 7, their oxygen falls along the vessels, and the abstract does not name the network. RUN R2
   with every vessel open is expected to put about 40% of the tissue below 7 mmHg. The two are of
   one size; nothing more is claimed.
8. **Time is not part of the prediction.** From the trials, on four cores and one run at a time:
   about 20 minutes for RUN R2, 40 for R1, 55 for F2 and 90 for F1. Four runs at once share the
   memory of the machine and will each take longer. RUNs F1 and F2 hold about 15 million cells and
   need about 1 GB each.
9. **Keep the first output.** The file names are new, so a first run overwrites nothing. A second
   run replaces the files without warning, and `results/` is not tracked by git.

## 5. What the result may be used for

If it holds, these can be said, with the figures the runs print:

- With 350 um of TF the abstract's rule closes @CLOT_RAT_W@ of the 61 vessels of the rat network
  and @CLOT_FADU_W@ of FaDu's 295 at the flows as written, and @CLOT_RAT_F@ and @CLOT_FADU_F@ at
  40 nl/min. The array of the abstract closes about half of its vessels there (50.7%) by
  construction: its shear rates are drawn from a log-normal distribution with mean 77 1/s, whose
  median, 63 1/s, is the threshold for 350 um. The medians here are 215 and 157 1/s as written,
  and 287 and 27 1/s at 40 nl/min.
- In a network a clot takes other vessels with it. In FaDu as written, the clotted vessels at
  350 um leave @DRY_FADU_W@ more without blood.
- The tissue lost depends on the network, the flow level and the oxygen values. At 350 um of TF
  with the abstract's rule it runs from nothing to most of the box (% of the tissue necrotic):

  | | flows as written | 40 nl/min |
  |---|---|---|
  | rat network, default values | @S5_R1W@ | @S5_R1F@ |
  | rat network, rat values | @S5_R2W@ (@S5_R2O@ with every vessel open) | @S5_R2F@ |
  | FaDu, default values | @S5_F1W@ | @S5_F1F@ |
  | FaDu, rat values | @S5_F2W@, with @S5_F2WH@ hypoxic (@S5_F2OH@ with every vessel open) | @S5_F2F@ |

What it does not show:

- That the rule is right. Nothing here is compared with clots or necrosis seen in these tumors.
- Anything about glioblastoma. One network is a rat mammary carcinoma and the other a human
  squamous carcinoma grown in a mouse, both in window chambers.
- Which flow level is the true one. The FaDu flows are a reconstruction from velocities at the
  boundary, the basis of the rat flows is not traced, and 40 nl/min is a setting. For FaDu the two
  levels differ 5.8-fold and give 14.6% and 78.6% of the vessels clotted.
- The TF length. It is assumed, and the same on every vessel.

Limits that push in a known direction:

- Every vessel that carries blood is held at one wall oxygen pressure. In the published models of
  these networks the oxygen falls along the vessels. Tissue far downstream is better supplied here
  than there.
- The flows are not worked out again after the clots. A vessel still on a path may carry far less
  than before and is treated as full supply. Its shear rate does not change either, so no vessel
  clots because its neighbours did.
- The faces of the box pass no oxygen. Tissue at the sides has no vessel outside the box to supply
  it, which is why the column "away from sides" is given: with every vessel open and the rat values,
  @S5_R2O@% of the rat network's box is necrotic and @S5_R2OI@% of its inner part.
- The rule was computed in a flat channel, the width factor for one TF length, and nothing below
  8 um.

If it misses: the output is reported as it is, and the reasoning above is wrong at the place the
miss names.
