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

    box 550.0 by 520.0 by 230.0 um (0.066 mm^3); 104 segments, 92 nodes, 17 of them where the
      network crosses the box; depth of the nodes 25.0 to 213.0 um
    61 vessels (runs of segments between branch points): length 78.8 um at the median (22.4 to
      703.3), 60.7% of them shorter than 100 um and 6.6% longer than 350 um
    vessel length 7.47 mm, 113.5 mm per mm^3: as dense as straight parallel vessels 100.9 um apart
      on a triangular lattice; blood is 1.5% of the box
    diameter of the segments: 8.3 um at the median (4.7 to 33.2); 42.5% of the length is thinner
      than 8 um and 0.0% wider than 40 um
    flow column of the file: "name type from to diam. rel. flow hem."; into the box 30.0 and out of
      it 30.0 as written
    at the flows as written in the file: 30.0 nl/min into the box (0.46 ml per ml of box a minute);
      wall shear rate of the vessels 215.3 1/s at the median (50.1 at the tenth, 925.1 at the
      ninetieth percentile; 2.7 to 2678.5)
    at the flows times 1.333333, the factor in the SoluteParams.dat beside the file: 40.0 nl/min
      into the box (0.61 ml per ml of box a minute); wall shear rate of the vessels 287.0 1/s at the
      median (66.8 at the tenth, 1233.4 at the ninetieth percentile; 3.7 to 3571.4)

RUNs F1 and F2, part 1:

    box 990.0 by 810.0 by 150.0 um (0.12 mm^3); 582 segments, 533 nodes, 74 of them where the
      network crosses the box; depth of the nodes 8.1 to 141.5 um
    295 vessels (runs of segments between branch points): length 57.1 um at the median (5.5 to
      431.3), 75.6% of them shorter than 100 um and 0.7% longer than 350 um
    vessel length 22.31 mm, 185.5 mm per mm^3: as dense as straight parallel vessels 78.9 um apart
      on a triangular lattice; blood is 5.3% of the box
    diameter of the segments: 11.05 um at the median (4.5 to 59.3); 22.7% of the length is thinner
      than 8 um and 5.0% wider than 40 um
    flow column of the file: "SegName Type StartNode EndNode Diam Flow[nl/min] Hd"; into the box
      230.37 and out of it 230.37 as written
    at the flows as written in the file: 230.37 nl/min into the box (1.92 ml per ml of box a
      minute); wall shear rate of the vessels 157.4 1/s at the median (42.0 at the tenth, 791.0 at
      the ninetieth percentile; 1.5 to 13303.7)
    at the flows times 0.1736337, the factor in the SoluteParams.dat beside the file: 40.0 nl/min
      into the box (0.33 ml per ml of box a minute); wall shear rate of the vessels 27.3 1/s at the
      median (7.3 at the tenth, 137.3 at the ninetieth percentile; 0.3 to 2310.0)

All four runs then print four `PASS` lines: the file is read whole, the nodes lie in the box, flow
is conserved (largest imbalance 0.2% in the rat file, 0.001% in FaDu's), and with no clot every
vessel lies on a path between two boundary nodes.

Part 3, the grid, and one straight vessel alone on it. These were seen on cells of 2 um, in trials
that stopped before any oxygen was solved for the network. Distances are those out to which the
tissue stays above 0.7 mmHg.

| run | cells | lumens, % of cells | vessel width, um | in one dimension, um | centre line through a cell, um | centre line along an edge, um |
|---|---|---|---|---|---|---|
| R1 | 275 x 260 x 115 (8.22 million) | 1.5 | 4.7 | 116.3 | 117.3 | 114.7 |
| R1 |  |  | 8.3 | 125.5 | 125.7 | 124.2 |
| R1 |  |  | 20.0 | 144.6 | 143.9 | 144.9 |
| R2 | 275 x 260 x 115 (8.22 million) | 1.5 | 4.7 | 66.9 | 67.6 | 65.9 |
| R2 |  |  | 8.3 | 73.5 | 73.6 | 72.6 |
| R2 |  |  | 20.0 | 87.9 | 87.4 | 88.2 |
| F1 | 495 x 405 x 75 (15.04 million) | 5.14 | 4.5 | 115.6 | 117.3 | 114.7 |
| F1 |  |  | 11.05 | 130.9 | 129.4 | 131.1 |
| F1 |  |  | 20.0 | 144.6 | 143.9 | 144.9 |
| F2 | 495 x 405 x 75 (15.04 million) | 5.14 | 4.5 | 66.4 | 67.6 | 65.9 |
| F2 |  |  | 11.05 | 77.6 | 76.5 | 77.7 |
| F2 |  |  | 20.0 | 87.9 | 87.4 | 88.2 |

Part 5, the columns that do not depend on oxygen. "A" is the abstract's rule (a channel 20 um tall
for every vessel), "W" the rule for the vessel's own width. Clotted vessels are given as a number
and as a share of the vessels; "% length" is a share of the vessel length of the network; "without
supply" is clotted plus left without blood.

RUNs R1 and R2, flows as written (30.0 nl/min), 61 vessels:

| TF length, um | A clotted | A % length | A left without blood | A % length | A without supply, % | W clotted | W % length | W left without blood | W % length | W without supply, % |
|---|---|---|---|---|---|---|---|---|---|---|
| 100 | 3 (4.9%) | 6.5 | 0 | 0.0 | 6.5 | 4 (6.6%) | 7.2 | 0 | 0.0 | 7.2 |
| 200 | 4 (6.6%) | 7.2 | 0 | 0.0 | 7.2 | 7 (11.5%) | 11.1 | 1 | 5.1 | 16.2 |
| 250 | 5 (8.2%) | 7.9 | 0 | 0.0 | 7.9 | 8 (13.1%) | 13.0 | 2 | 8.3 | 21.3 |
| 300 | 7 (11.5%) | 11.6 | 0 | 0.0 | 11.6 | 12 (19.7%) | 17.4 | 3 | 13.0 | 30.4 |
| 350 | 9 (14.8%) | 16.7 | 2 | 6.8 | 23.5 | 13 (21.3%) | 22.1 | 2 | 8.3 | 30.4 |
| 400 | 12 (19.7%) | 21.3 | 2 | 8.3 | 29.6 | 16 (26.2%) | 29.6 | 4 | 5.7 | 35.3 |
| 500 | 12 (19.7%) | 21.3 | 2 | 8.3 | 29.6 | 20 (32.8%) | 32.2 | 10 | 18.3 | 50.5 |
| 600 | 14 (23.0%) | 22.0 | 3 | 12.0 | 34.0 | 31 (50.8%) | 51.8 | 21 | 22.3 | 74.1 |

RUNs R1 and R2, flows times 1.333333 (40.0 nl/min):

| TF length, um | A clotted | A % length | A left without blood | A % length | A without supply, % | W clotted | W % length | W left without blood | W % length | W without supply, % |
|---|---|---|---|---|---|---|---|---|---|---|
| 100 | 3 (4.9%) | 6.5 | 0 | 0.0 | 6.5 | 3 (4.9%) | 6.5 | 0 | 0.0 | 6.5 |
| 200 | 3 (4.9%) | 6.5 | 0 | 0.0 | 6.5 | 4 (6.6%) | 7.2 | 0 | 0.0 | 7.2 |
| 250 | 3 (4.9%) | 6.5 | 0 | 0.0 | 6.5 | 7 (11.5%) | 11.1 | 1 | 5.1 | 16.2 |
| 300 | 4 (6.6%) | 7.2 | 0 | 0.0 | 7.2 | 7 (11.5%) | 11.1 | 1 | 5.1 | 16.2 |
| 350 | 6 (9.8%) | 10.1 | 0 | 0.0 | 10.1 | 9 (14.8%) | 13.4 | 2 | 8.3 | 21.7 |
| 400 | 7 (11.5%) | 11.6 | 0 | 0.0 | 11.6 | 12 (19.7%) | 17.4 | 3 | 13.0 | 30.4 |
| 500 | 10 (16.4%) | 17.7 | 2 | 6.8 | 24.6 | 15 (24.6%) | 28.5 | 4 | 5.7 | 34.2 |
| 600 | 12 (19.7%) | 21.3 | 2 | 8.3 | 29.6 | 19 (31.1%) | 31.9 | 9 | 14.5 | 46.4 |

RUNs F1 and F2, flows as written (230.37 nl/min), 295 vessels:

| TF length, um | A clotted | A % length | A left without blood | A % length | A without supply, % | W clotted | W % length | W left without blood | W % length | W without supply, % |
|---|---|---|---|---|---|---|---|---|---|---|
| 100 | 13 (4.4%) | 4.9 | 0 | 0.0 | 4.9 | 26 (8.8%) | 8.5 | 8 | 3.6 | 12.2 |
| 200 | 28 (9.5%) | 10.6 | 10 | 4.2 | 14.9 | 44 (14.9%) | 15.3 | 21 | 8.3 | 23.6 |
| 250 | 32 (10.8%) | 13.2 | 14 | 6.6 | 19.8 | 65 (22.0%) | 21.8 | 35 | 11.4 | 33.2 |
| 300 | 40 (13.6%) | 15.4 | 18 | 8.6 | 24.0 | 76 (25.8%) | 24.9 | 33 | 10.0 | 35.0 |
| 350 | 43 (14.6%) | 16.1 | 20 | 8.8 | 24.9 | 87 (29.5%) | 29.2 | 35 | 10.8 | 40.0 |
| 400 | 55 (18.6%) | 19.8 | 30 | 10.8 | 30.5 | 98 (33.2%) | 32.5 | 37 | 11.9 | 44.4 |
| 500 | 75 (25.4%) | 26.4 | 43 | 18.0 | 44.5 | 124 (42.0%) | 43.3 | 58 | 19.4 | 62.7 |
| 600 | 87 (29.5%) | 30.6 | 45 | 17.5 | 48.1 | 151 (51.2%) | 53.5 | 62 | 19.2 | 72.7 |

RUNs F1 and F2, flows times 0.1736337 (40.0 nl/min):

| TF length, um | A clotted | A % length | A left without blood | A % length | A without supply, % | W clotted | W % length | W left without blood | W % length | W without supply, % |
|---|---|---|---|---|---|---|---|---|---|---|
| 100 | 97 (32.9%) | 35.0 | 59 | 21.8 | 56.8 | 158 (53.6%) | 55.3 | 64 | 20.3 | 75.6 |
| 200 | 186 (63.1%) | 70.9 | 69 | 21.4 | 92.3 | 226 (76.6%) | 81.7 | 46 | 14.3 | 95.9 |
| 250 | 209 (70.8%) | 77.3 | 51 | 16.2 | 93.4 | 242 (82.0%) | 84.9 | 46 | 13.5 | 98.4 |
| 300 | 224 (75.9%) | 81.3 | 40 | 13.0 | 94.3 | 251 (85.1%) | 86.8 | 37 | 11.6 | 98.4 |
| 350 | 232 (78.6%) | 83.4 | 38 | 11.7 | 95.1 | 260 (88.1%) | 90.0 | 31 | 9.0 | 99.0 |
| 400 | 236 (80.0%) | 85.3 | 34 | 9.8 | 95.1 | 264 (89.5%) | 91.5 | 27 | 7.5 | 99.0 |
| 500 | 247 (83.7%) | 88.1 | 35 | 9.0 | 97.1 | 271 (91.9%) | 93.1 | 24 | 6.9 | 100.0 |
| 600 | 255 (86.4%) | 89.8 | 32 | 8.4 | 98.2 | 274 (92.9%) | 95.0 | 21 | 5.0 | 100.0 |

The column "20-um threshold" reads 19.4, 37.0, 45.7, 54.4, 63.0, 71.7, 88.8, 105.9 in every table.

Part 6, RUNs R1 and R2:

    at the flows as written in the file:
      TF length   20-um rule   own width   20-um rule, TF no longer   own width, TF no longer   20-um rule on the vessel's
      (um)                                 than the vessel            than the vessel           slowest segment
      100         4.9          6.6         4.9                        4.9                       4.9
      200         6.6          11.5        4.9                        4.9                       8.2
      250         8.2          13.1        4.9                        4.9                       14.8
      300         11.5         19.7        4.9                        4.9                       16.4
      350         14.8         21.3        6.6                        6.6                       18.0
      400         19.7         26.2        6.6                        8.2                       21.3
      500         19.7         32.8        6.6                        8.2                       23.0
      600         23.0         50.8        6.6                        8.2                       29.5
    at the flows times 1.333333, the factor in the SoluteParams.dat beside the file:
      TF length   20-um rule   own width   20-um rule, TF no longer   own width, TF no longer   20-um rule on the vessel's
      (um)                                 than the vessel            than the vessel           slowest segment
      100         4.9          4.9         3.3                        4.9                       4.9
      200         4.9          6.6         3.3                        4.9                       6.6
      250         4.9          11.5        3.3                        4.9                       6.6
      300         6.6          11.5        3.3                        4.9                       9.8
      350         9.8          14.8        3.3                        4.9                       16.4
      400         11.5         19.7        3.3                        4.9                       16.4
      500         16.4         24.6        3.3                        4.9                       19.7
      600         19.7         31.1        3.3                        4.9                       21.3

Part 6, RUNs F1 and F2:

    at the flows as written in the file:
      TF length   20-um rule   own width   20-um rule, TF no longer   own width, TF no longer   20-um rule on the vessel's
      (um)                                 than the vessel            than the vessel           slowest segment
      100         4.4          8.8         3.1                        6.1                       4.4
      200         9.5          14.9        3.7                        6.4                       9.5
      250         10.8         22.0        4.1                        6.8                       10.8
      300         13.6         25.8        4.1                        6.8                       13.6
      350         14.6         29.5        4.1                        6.8                       14.6
      400         18.6         33.2        4.1                        6.8                       18.6
      500         25.4         42.0        4.1                        6.8                       25.4
      600         29.5         51.2        4.1                        6.8                       29.5
    at the flows times 0.1736337, the factor in the SoluteParams.dat beside the file:
      TF length   20-um rule   own width   20-um rule, TF no longer   own width, TF no longer   20-um rule on the vessel's
      (um)                                 than the vessel            than the vessel           slowest segment
      100         32.9         53.6        20.0                       34.9                      32.9
      200         63.1         76.6        25.8                       40.3                      63.1
      250         70.8         82.0        25.8                       40.3                      70.8
      300         75.9         85.1        25.8                       40.3                      75.9
      350         78.6         88.1        25.8                       40.3                      78.6
      400         80.0         89.5        25.8                       40.3                      80.0
      500         83.7         91.9        25.8                       40.3                      83.7
      600         86.4         92.9        25.8                       40.3                      86.4

Part 7 begins `the 34 distinct sets solved` in RUNs R1 and R2 and `the 60 distinct sets solved` in
RUNs F1 and F2.

## 2. Expected: tissue necrotic and hypoxic, % of the tissue

The figures are those of trials on the coarser cells named with each table. "Away from sides" is
the necrotic share when 50 um along the four sides of the box is left out. "Clots alone" is the
necrotic share when only the clotted vessels are taken away, and the vessels left without blood
still supply.

With every vessel open (part 4):

| run | necrotic, % | hypoxic, % | necrotic away from the sides, % | hypoxic away from the sides, % | from cells of |
|---|---|---|---|---|---|
| R1 | 0.0 | 0.0 | 0.0 | 0.0 | 5 um |
| R2 | 5.06 | 35.22 | 0.7 | 28.46 | 4 um |
| F1 | 0.0 | 0.0 | 0.0 | 0.0 | 6 um |
| F2 | 0.0 | 9.65 | 0.0 | 7.69 | 5 um |

RUN R1, rat network, default oxygen values, flows as written (from cells of 5 um):

| TF length, um | A necrotic | A away from sides | A hypoxic | A clots alone | W necrotic | W away from sides | W hypoxic | W clots alone |
|---|---|---|---|---|---|---|---|---|
| 100 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 200 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 250 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 300 | 0.0 | 0.0 | 0.0 | 0.0 | 2.2 | 0.2 | 9.8 | 0.0 |
| 350 | 1.5 | 0.0 | 9.2 | 0.0 | 2.2 | 0.2 | 9.8 | 0.2 |
| 400 | 1.7 | 0.1 | 9.3 | 0.1 | 2.3 | 0.2 | 9.9 | 2.1 |
| 500 | 1.7 | 0.1 | 9.3 | 0.1 | 3.1 | 0.4 | 18.1 | 2.2 |
| 600 | 1.7 | 0.1 | 10.1 | 0.1 | 26.0 | 17.3 | 25.6 | 6.1 |

RUN R1, flows times the factor:

| TF length, um | A necrotic | A away from sides | A hypoxic | A clots alone | W necrotic | W away from sides | W hypoxic | W clots alone |
|---|---|---|---|---|---|---|---|---|
| 100 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 200 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 250 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 300 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 350 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 400 | 0.0 | 0.0 | 0.0 | 0.0 | 2.2 | 0.2 | 9.8 | 0.0 |
| 500 | 1.5 | 0.0 | 9.2 | 0.0 | 2.3 | 0.2 | 9.8 | 2.1 |
| 600 | 1.7 | 0.1 | 9.3 | 0.1 | 2.9 | 0.4 | 14.0 | 2.2 |

RUN R2, rat network, rat oxygen values, flows as written (from cells of 4 um):

| TF length, um | A necrotic | A away from sides | A hypoxic | A clots alone | W necrotic | W away from sides | W hypoxic | W clots alone |
|---|---|---|---|---|---|---|---|---|
| 100 | 5.6 | 0.8 | 38.1 | 5.6 | 5.7 | 0.8 | 38.2 | 5.7 |
| 200 | 5.6 | 0.8 | 38.2 | 5.6 | 7.5 | 1.9 | 40.6 | 6.7 |
| 250 | 5.7 | 0.8 | 38.4 | 5.7 | 8.7 | 2.7 | 41.5 | 6.9 |
| 300 | 8.4 | 2.4 | 41.0 | 8.4 | 23.7 | 14.8 | 39.8 | 9.9 |
| 350 | 21.7 | 12.7 | 39.1 | 15.7 | 23.7 | 14.8 | 39.8 | 18.8 |
| 400 | 22.9 | 13.7 | 40.4 | 18.4 | 23.9 | 15.0 | 40.4 | 22.7 |
| 500 | 22.9 | 13.7 | 40.4 | 18.4 | 35.8 | 25.8 | 38.4 | 23.1 |
| 600 | 24.8 | 14.5 | 40.7 | 18.4 | 60.0 | 52.5 | 27.1 | 36.9 |

RUN R2, flows times the factor:

| TF length, um | A necrotic | A away from sides | A hypoxic | A clots alone | W necrotic | W away from sides | W hypoxic | W clots alone |
|---|---|---|---|---|---|---|---|---|
| 100 | 5.6 | 0.8 | 38.1 | 5.6 | 5.6 | 0.8 | 38.1 | 5.6 |
| 200 | 5.6 | 0.8 | 38.1 | 5.6 | 5.7 | 0.8 | 38.2 | 5.7 |
| 250 | 5.6 | 0.8 | 38.1 | 5.6 | 7.5 | 1.9 | 40.6 | 6.7 |
| 300 | 5.6 | 0.8 | 38.2 | 5.6 | 7.5 | 1.9 | 40.6 | 6.7 |
| 350 | 8.4 | 2.4 | 40.6 | 8.4 | 8.7 | 2.7 | 41.5 | 6.9 |
| 400 | 8.4 | 2.4 | 41.0 | 8.4 | 23.7 | 14.8 | 39.8 | 9.9 |
| 500 | 21.7 | 12.8 | 39.5 | 15.7 | 23.8 | 15.0 | 40.0 | 22.7 |
| 600 | 22.9 | 13.7 | 40.4 | 18.4 | 32.0 | 22.5 | 40.1 | 23.0 |

RUN F1, FaDu network, default oxygen values, flows as written (from cells of 6 um):

| TF length, um | A necrotic | A away from sides | A hypoxic | A clots alone | W necrotic | W away from sides | W hypoxic | W clots alone |
|---|---|---|---|---|---|---|---|---|
| 100 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 200 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 250 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 300 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 350 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 400 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 500 | 0.0 | 0.0 | 0.1 | 0.0 | 9.3 | 7.5 | 7.7 | 0.0 |
| 600 | 0.0 | 0.0 | 0.2 | 0.0 | 12.6 | 8.4 | 12.7 | 0.0 |

RUN F1, flows times the factor:

| TF length, um | A necrotic | A away from sides | A hypoxic | A clots alone | W necrotic | W away from sides | W hypoxic | W clots alone |
|---|---|---|---|---|---|---|---|---|
| 100 | 0.0 | 0.0 | 0.2 | 0.0 | 17.1 | 12.1 | 14.2 | 0.0 |
| 200 | 68.9 | 69.2 | 14.3 | 2.2 | 83.7 | 85.0 | 5.3 | 9.9 |
| 250 | 76.2 | 77.8 | 9.7 | 9.4 | 88.2 | 88.1 | 7.0 | 21.4 |
| 300 | 77.2 | 78.8 | 9.6 | 15.7 | 88.2 | 88.1 | 7.0 | 23.2 |
| 350 | 77.9 | 79.5 | 9.6 | 20.8 | 90.8 | 90.2 | 6.1 | 41.6 |
| 400 | 77.9 | 79.5 | 9.6 | 24.1 | 90.8 | 90.2 | 6.1 | 49.7 |
| 500 | 84.7 | 85.9 | 6.3 | 39.7 | 100.0 | 100.0 | 0.0 | 51.2 |
| 600 | 87.5 | 88.5 | 6.9 | 46.9 | 100.0 | 100.0 | 0.0 | 67.8 |

RUN F2, FaDu network, rat oxygen values, flows as written (from cells of 5 um):

| TF length, um | A necrotic | A away from sides | A hypoxic | A clots alone | W necrotic | W away from sides | W hypoxic | W clots alone |
|---|---|---|---|---|---|---|---|---|
| 100 | 0.0 | 0.0 | 10.9 | 0.0 | 0.3 | 0.0 | 12.6 | 0.1 |
| 200 | 0.5 | 0.0 | 15.7 | 0.1 | 1.0 | 0.0 | 16.3 | 0.3 |
| 250 | 0.5 | 0.0 | 18.1 | 0.1 | 1.7 | 0.1 | 19.6 | 0.8 |
| 300 | 0.5 | 0.0 | 19.3 | 0.1 | 1.8 | 0.1 | 19.9 | 0.9 |
| 350 | 0.6 | 0.0 | 20.1 | 0.1 | 1.8 | 0.1 | 22.5 | 0.9 |
| 400 | 2.3 | 0.9 | 24.1 | 0.5 | 2.0 | 0.1 | 25.4 | 0.9 |
| 500 | 8.0 | 5.6 | 32.3 | 1.2 | 22.6 | 19.4 | 28.2 | 2.5 |
| 600 | 9.0 | 6.6 | 34.6 | 1.8 | 33.8 | 29.4 | 31.6 | 5.1 |

RUN F2, flows times the factor:

| TF length, um | A necrotic | A away from sides | A hypoxic | A clots alone | W necrotic | W away from sides | W hypoxic | W clots alone |
|---|---|---|---|---|---|---|---|---|
| 100 | 11.6 | 9.7 | 43.6 | 2.0 | 39.8 | 34.3 | 30.1 | 5.3 |
| 200 | 84.0 | 84.7 | 10.2 | 29.9 | 91.0 | 91.3 | 6.1 | 44.9 |
| 250 | 87.3 | 88.1 | 8.0 | 44.4 | 95.3 | 94.3 | 3.6 | 55.4 |
| 300 | 88.4 | 89.0 | 7.8 | 51.3 | 95.3 | 94.3 | 3.6 | 60.2 |
| 350 | 89.1 | 89.4 | 7.7 | 56.9 | 96.7 | 95.9 | 2.8 | 70.5 |
| 400 | 89.1 | 89.4 | 7.7 | 61.8 | 96.7 | 95.9 | 2.8 | 76.3 |
| 500 | 92.8 | 92.1 | 5.2 | 70.0 | 100.0 | 100.0 | 0.0 | 78.8 |
| 600 | 94.9 | 94.4 | 4.1 | 73.8 | 100.0 | 100.0 | 0.0 | 84.9 |

## 3. Seen on cells of 2 um already

Two things are results already and not forecasts.

- The grid table of section 1, for all four runs.
- For RUN R2, from a trial of an earlier state of the script that was stopped after three sets:
  with every vessel open 4.96% necrotic and 34.69% hypoxic (0.73% and 28.14% away from the sides);
  at the flows times the factor with the abstract's rule, 5.5% necrotic and 37.4% hypoxic with
  100 um of TF, and 8.2% and 40.0% with 350 um. The tables above give 5.06 and 35.22, 5.6 and 38.1,
  8.4 and 40.6 from cells of 4 um.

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

| network, oxygen values | cells, um | rows | necrotic | hypoxic | necrotic away from the sides | necrotic, clots alone |
|---|---|---|---|---|---|---|
| rat, rat values | 6 to 5 | 32 | 0.81 | 0.47 | 0.35 | 0.80 |
| rat, rat values | 5 to 4 | 32 | 0.31 | 0.42 | 0.32 | 0.41 |
| rat, rat values | 4 to 3 | 6 | 0.15 | 0.43 | 0.30 | 0.08 |
| rat, default | 6 to 5 | 32 | 0.37 | 0.63 | 0.20 | 0.85 |
| rat, default | 5 to 4 | 6 | 0.11 | 0.33 | 0.21 | 0.45 |
| FaDu, rat values | 8 to 6 | 32 | 0.34 | 1.08 | 0.38 | 0.79 |
| FaDu, rat values | 6 to 5 | 32 | 0.18 | 0.28 | 0.42 | 0.43 |
| FaDu, rat values | 5 to 4 | 6 | 0.30 | 0.45 | 0.15 | 0.32 |
| FaDu, default | 8 to 6 | 32 | 0.66 | 0.30 | 0.88 | 0.87 |
| FaDu, default | 6 to 4 | 6 | 0.02 | 0.08 | 0.34 | 0.00 |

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

- With 350 um of TF the abstract's rule closes 9 (14.8%) of the 61 vessels of the rat network
  and 43 (14.6%) of FaDu's 295 at the flows as written, and 6 (9.8%) and 232 (78.6%) at
  40 nl/min. The array of the abstract closes about half of its vessels there (50.7%) by
  construction: its shear rates are drawn from a log-normal distribution with mean 77 1/s, whose
  median, 63 1/s, is the threshold for 350 um. The medians here are 215 and 157 1/s as written,
  and 287 and 27 1/s at 40 nl/min.
- In a network a clot takes other vessels with it. In FaDu as written, the clotted vessels at
  350 um leave 20 more without blood.
- The tissue lost depends on the network, the flow level and the oxygen values. At 350 um of TF
  with the abstract's rule it runs from nothing to most of the box (% of the tissue necrotic):

  | | flows as written | 40 nl/min |
  |---|---|---|
  | rat network, default values | 1.5 | 0.0 |
  | rat network, rat values | 21.7 (5.1 with every vessel open) | 8.4 |
  | FaDu, default values | 0.0 | 77.9 |
  | FaDu, rat values | 0.6, with 20.1 hypoxic (9.7 with every vessel open) | 89.1 |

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
  5.1% of the rat network's box is necrotic and 0.7% of its inner part.
- The rule was computed in a flat channel, the width factor for one TF length, and nothing below
  8 um.

If it misses: the output is reported as it is, and the reasoning above is wrong at the place the
miss names.
