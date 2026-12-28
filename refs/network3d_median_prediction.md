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
215.3 and 287.0 1/s in the rat network at those two levels, and 157.4 and 27.3 1/s in
FaDu. With 350 um of TF the abstract's rule then closed 9 (14.8%) and 6 (9.8%) of the rat
network's 61 vessels, and 43 (14.6%) and 232 (78.6%) of FaDu's 295. Neither network was looked at
near the shear rate the abstract assumes. These runs put both at one level, set by that shear
rate.

**The level.** Every flow of a file is multiplied by one number, chosen so that the median wall
shear rate of the network's vessels is 77 1/s: 0.3577 for the rat network (10.73 nl/min into the
box) and 0.4893 for FaDu (112.71 nl/min). The median is over the vessels by number, and a vessel's
shear rate is the mean along its length, as on 28 December.

**What stays as on 28 December.** The networks and their vessels, both forms of the rule, the
vessels left without blood, the oxygen equations and both sets of oxygen values, the cells of 2 um
and the levels of 0.7 and 7 mmHg. The script is the same but for the new argument.

## What the level means

1. **77 1/s is a mean, and here it is made a median.** The array draws its shear rates from a
   log-normal distribution with mean 77 1/s and coefficient of variation 0.7, so its median is
   63.08 1/s. The mean of a mapped network is carried by its few fastest vessels: mean over
   median is 1.72 in the rat file and 3.06 in FaDu's, against 1.22 in the array. The
   median does not depend on those vessels, so the median is what is set. There is no one right way
   to put a mapped network "at 77 1/s"; items 2 and 3 say what the other ways would do.
2. **The rule sees only the threshold divided by the shear rate.** So a table at one level can be
   read at any other. At a level with median m, the case "L um of TF" is the case of these runs
   whose threshold is 77/m times the threshold of L. For 350 um of TF and the abstract's rule:

| network | level | flows times | median, 1/s | clotted | more left without blood | tissue necrotic, % | the same case in these runs |
|---|---|---|---|---|---|---|---|
| rat network | as written (run on 28 December) | 1.0000 | 215.3 | 9 (14.8%) | 2 | 1.5 and 21.2 | 22.5 1/s, 118 um of TF |
| rat network | 40 nl/min (run on 28 December) | 1.3333 | 287.0 | 6 (9.8%) | 0 | 0.0 and 8.2 | 16.9 1/s, below the first row (100 um) |
| rat network | median 77 1/s (these runs) | 0.3577 | 77.0 | 22 (36.1%) | 14 | section 2 | 63.0 1/s, 350 um of TF |
| rat network | median 63.08 1/s, the median of the array | 0.2930 | 63.1 | 25 (41.0%) | 16 | not run | 76.9 1/s, 431 um of TF |
| rat network | mean 77 1/s, the mean of the array | 0.2084 | 44.9 | 39 (63.9%) | 22 | not run | 108.2 1/s, 613 um of TF, past the last row |
| FaDu | as written (run on 28 December) | 1.0000 | 157.4 | 43 (14.6%) | 20 | 0.0 and 0.6 | 30.8 1/s, 165 um of TF |
| FaDu | 40 nl/min (run on 28 December) | 0.1736 | 27.3 | 232 (78.6%) | 38 | 77.6 and 89.1 | 177.6 1/s, past the last point of the rule (800 um) |
| FaDu | median 77 1/s (these runs) | 0.4893 | 77.0 | 117 (39.7%) | 69 | section 2 | 63.0 1/s, 350 um of TF |
| FaDu | median 63.08 1/s, the median of the array | 0.4008 | 63.1 | 147 (49.8%) | 76 | not run | 76.9 1/s, 431 um of TF |
| FaDu | mean 77 1/s, the mean of the array | 0.1600 | 25.2 | 234 (79.3%) | 36 | not run | 192.7 1/s, past the last point of the rule (800 um) |

   The counts are made apart from the script (item 2 of section 4). The necrotic shares are those
   the runs of 28 December printed, for the default and for the rat oxygen values. With the median
   at the array's own median, the 350 um case is the case of these runs for a threshold of
   76.9 1/s, between their rows for 400 and 500 um. With the mean at 77 1/s it lies
   past the last row in the rat network, where every vessel is without supply, and in FaDu it is
   close to the 40 nl/min level of 28 December (median 25.2 against 27.3 1/s).
3. **Why not the array's own median.** In the rat file 8 vessels have one wall shear rate,
   215.00 to 215.30 1/s as written (item 4 of section 4). The median of the file is one of them.
   With the median put at 63.08 1/s they would lie at 62.998 to 63.085 1/s, and the
   threshold for 350 um, 63.025 1/s, falls among them: 1 of the 8 would close
   and the rest not, on the fourth digit of a file whose flows are relative. At 77 they lie at
   76.90 to 77.00 1/s, 7.3% above the threshold of the 400 um row and
   13.3% below that of the 500 um row.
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
    at the flows times 0.3577, which puts the median wall shear rate of the vessels at 77 1/s: 10.73
      nl/min into the box (0.16 ml per ml of box a minute); wall shear rate of the vessels 77.0 1/s
      at the median (17.9 at the tenth, 330.9 at the ninetieth percentile; 1.0 to 958.0)

RUNs F3 and F4, part 1:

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
    at the flows times 0.4893, which puts the median wall shear rate of the vessels at 77 1/s:
      112.71 nl/min into the box (0.94 ml per ml of box a minute); wall shear rate of the vessels
      77.0 1/s at the median (20.6 at the tenth, 387.0 at the ninetieth percentile; 0.7 to 6509.1)

The first six lines of each are the lines of 28 December. All four runs then print four `PASS`
lines: the file is read whole, the nodes lie in the box, flow is conserved (largest imbalance
0.2% in the rat file, 0.001% in FaDu's), and with no clot every vessel lies on a path
between two boundary nodes.

Part 3, the grid, and one straight vessel alone on it, as the runs of 28 December printed them on
cells of 2 um. Distances are those out to which the tissue stays above 0.7 mmHg.

| run | cells | lumens, % of cells | vessel width, um | in one dimension, um | centre line through a cell, um | centre line along an edge, um |
|---|---|---|---|---|---|---|
| R3 | 275 x 260 x 115 (8.22 million) | 1.5 | 4.7 | 116.3 | 117.3 | 114.7 |
| R3 |  |  | 8.3 | 125.5 | 125.7 | 124.2 |
| R3 |  |  | 20.0 | 144.6 | 143.9 | 144.9 |
| R4 | 275 x 260 x 115 (8.22 million) | 1.5 | 4.7 | 66.9 | 67.6 | 65.9 |
| R4 |  |  | 8.3 | 73.5 | 73.6 | 72.6 |
| R4 |  |  | 20.0 | 87.9 | 87.4 | 88.2 |
| F3 | 495 x 405 x 75 (15.04 million) | 5.14 | 4.5 | 115.6 | 117.3 | 114.7 |
| F3 |  |  | 11.05 | 130.9 | 129.4 | 131.1 |
| F3 |  |  | 20.0 | 144.6 | 143.9 | 144.9 |
| F4 | 495 x 405 x 75 (15.04 million) | 5.14 | 4.5 | 66.4 | 67.6 | 65.9 |
| F4 |  |  | 11.05 | 77.6 | 76.5 | 77.7 |
| F4 |  |  | 20.0 | 87.9 | 87.4 | 88.2 |

Part 4, every vessel open, as the runs of 28 December printed it (% of the tissue):

| run | necrotic | hypoxic | necrotic away from the sides | hypoxic away from the sides | as in the run of 28 December |
|---|---|---|---|---|---|
| R3 | 0.0 | 0.0 | 0.0 | 0.0 | R1 |
| R4 | 4.96 | 34.69 | 0.73 | 28.14 | R2 |
| F3 | 0.0 | 0.0 | 0.0 | 0.0 | F1 |
| F4 | 0.0 | 9.64 | 0.0 | 7.69 | F2 |

Part 5, the columns that do not depend on oxygen. "A" is the abstract's rule (a channel 20 um tall
for every vessel), "W" the rule for the vessel's own width. Clotted vessels are given as a number
and as a share of the vessels; "% length" is a share of the vessel length of the network; "without
supply" is clotted plus left without blood.

RUNs R3 and R4, flows times 0.3577 (10.73 nl/min), 61 vessels:

| TF length, um | A clotted | A % length | A left without blood | A % length | A without supply, % | W clotted | W % length | W left without blood | W % length | W without supply, % |
|---|---|---|---|---|---|---|---|---|---|---|
| 100 | 7 (11.5%) | 11.6 | 0 | 0.0 | 11.6 | 12 (19.7%) | 17.4 | 3 | 13.0 | 30.4 |
| 200 | 14 (23.0%) | 22.0 | 3 | 12.0 | 34.0 | 30 (49.2%) | 50.0 | 22 | 24.1 | 74.1 |
| 250 | 16 (26.2%) | 23.8 | 4 | 12.4 | 36.2 | 33 (54.1%) | 56.0 | 21 | 24.6 | 80.6 |
| 300 | 18 (29.5%) | 27.0 | 10 | 24.0 | 51.0 | 36 (59.0%) | 60.5 | 18 | 20.1 | 80.6 |
| 350 | 22 (36.1%) | 36.6 | 14 | 22.1 | 58.7 | 39 (63.9%) | 66.3 | 16 | 15.4 | 81.7 |
| 400 | 23 (37.7%) | 38.1 | 17 | 29.7 | 67.8 | 47 (77.0%) | 72.7 | 14 | 27.3 | 100.0 |
| 500 | 36 (59.0%) | 56.3 | 25 | 43.7 | 100.0 | 49 (80.3%) | 74.3 | 12 | 25.7 | 100.0 |
| 600 | 39 (63.9%) | 62.9 | 22 | 37.1 | 100.0 | 50 (82.0%) | 76.0 | 11 | 24.0 | 100.0 |

RUNs F3 and F4, flows times 0.4893 (112.71 nl/min), 295 vessels:

| TF length, um | A clotted | A % length | A left without blood | A % length | A without supply, % | W clotted | W % length | W left without blood | W % length | W without supply, % |
|---|---|---|---|---|---|---|---|---|---|---|
| 100 | 28 (9.5%) | 10.6 | 10 | 4.2 | 14.9 | 49 (16.6%) | 17.3 | 22 | 8.0 | 25.3 |
| 200 | 63 (21.4%) | 22.7 | 33 | 12.6 | 35.2 | 104 (35.3%) | 34.5 | 40 | 12.3 | 46.8 |
| 250 | 77 (26.1%) | 27.4 | 41 | 17.0 | 44.5 | 132 (44.7%) | 46.3 | 62 | 21.6 | 67.8 |
| 300 | 97 (32.9%) | 35.0 | 59 | 21.8 | 56.8 | 158 (53.6%) | 55.3 | 64 | 20.3 | 75.6 |
| 350 | 117 (39.7%) | 41.6 | 69 | 27.8 | 69.4 | 172 (58.3%) | 59.6 | 72 | 26.1 | 85.8 |
| 400 | 135 (45.8%) | 49.4 | 82 | 30.2 | 79.5 | 190 (64.4%) | 68.0 | 64 | 22.3 | 90.3 |
| 500 | 164 (55.6%) | 63.0 | 75 | 24.7 | 87.7 | 216 (73.2%) | 77.6 | 53 | 17.7 | 95.3 |
| 600 | 190 (64.4%) | 72.0 | 67 | 21.0 | 92.9 | 228 (77.3%) | 82.1 | 44 | 13.8 | 95.9 |

The column "20-um threshold" reads 19.4, 37.0, 45.7, 54.4, 63.0, 71.7, 88.8, 105.9 in every table.

Part 6, RUNs R3 and R4:

    at the flows times 0.3577, which puts the median wall shear rate of the vessels at 77 1/s:
      TF length   20-um rule   own width   20-um rule, TF no longer   own width, TF no longer   20-um rule on the vessel's
      (um)                                 than the vessel            than the vessel           slowest segment
      100         11.5         19.7        8.2                        14.8                      16.4
      200         23.0         49.2        11.5                       23.0                      29.5
      250         26.2         54.1        11.5                       24.6                      34.4
      300         29.5         59.0        11.5                       24.6                      37.7
      350         36.1         63.9        13.1                       24.6                      41.0
      400         37.7         77.0        13.1                       24.6                      42.6
      500         59.0         80.3        13.1                       24.6                      65.6
      600         63.9         82.0        13.1                       24.6                      68.9

Part 6, RUNs F3 and F4:

    at the flows times 0.4893, which puts the median wall shear rate of the vessels at 77 1/s:
      TF length   20-um rule   own width   20-um rule, TF no longer   own width, TF no longer   20-um rule on the vessel's
      (um)                                 than the vessel            than the vessel           slowest segment
      100         9.5          16.6        7.5                        11.9                      9.5
      200         21.4         35.3        8.5                        13.2                      21.4
      250         26.1         44.7        8.5                        13.6                      26.1
      300         32.9         53.6        8.5                        13.6                      32.9
      350         39.7         58.3        8.5                        13.6                      39.7
      400         45.8         64.4        8.5                        13.6                      45.8
      500         55.6         73.2        8.5                        13.6                      55.6
      600         64.4         77.3        8.5                        13.6                      64.4

Part 7 begins `the 27 distinct sets solved` in RUNs R3 and R4 and
`the 33 distinct sets solved` in RUNs F3 and F4.

## 2. Expected: tissue necrotic and hypoxic, % of the tissue

"Away from sides" is the necrotic share when 50 um along the four sides of the box is left out.
"Clots alone" is the necrotic share when only the clotted vessels are taken away, and the vessels
left without blood still supply.

A star marks a figure that is to read exactly. It is one of two kinds. Either the set of vessels
without supply is one that a run of 28 December solved, with the same network and oxygen values on
the same cells of 2 um: every solve starts from the same field, that of the open network, so the
same set gives the same figure. That was tried on the coarser cells, where the trials for this
note and those for the note of 27 December solved the same sets apart:
350 figures in 10 pairs of trials on the same cells, with no difference in any digit.
Or no vessel is left with supply, and the tissue is necrotic throughout. A figure without a star
is that of a trial on the coarser cells named with the table.

RUN R3, rat network, default oxygen values (from cells of 4 um; 30 of 64 figures carry a star):

| TF length, um | A necrotic | A away from sides | A hypoxic | A clots alone | W necrotic | W away from sides | W hypoxic | W clots alone |
|---|---|---|---|---|---|---|---|---|
| 100 | 0.0* | 0.0* | 0.0* | 0.0* | 2.2* | 0.1* | 9.7* | 0.0* |
| 200 | 1.7* | 0.1* | 10.1* | 0.1* | 25.9* | 17.1* | 25.7* | 6.4 |
| 250 | 2.6 | 0.2 | 11.0 | 0.2 | 30.2 | 21.8 | 28.6 | 7.0 |
| 300 | 3.0 | 0.4 | 11.6 | 0.2 | 30.2 | 21.8 | 28.6 | 7.9 |
| 350 | 3.6 | 0.7 | 13.1 | 2.3 | 30.4 | 22.0 | 29.1 | 10.2 |
| 400 | 6.5 | 2.1 | 27.4 | 2.4 | 100.0* | 100.0* | 0.0* | 14.0 |
| 500 | 100.0* | 100.0* | 0.0* | 7.0 | 100.0* | 100.0* | 0.0* | 22.1 |
| 600 | 100.0* | 100.0* | 0.0* | 8.8 | 100.0* | 100.0* | 0.0* | 23.9 |

RUN R4, rat network, rat oxygen values (from cells of 4 um; 30 of 64 figures carry a star):

| TF length, um | A necrotic | A away from sides | A hypoxic | A clots alone | W necrotic | W away from sides | W hypoxic | W clots alone |
|---|---|---|---|---|---|---|---|---|
| 100 | 8.2* | 2.4* | 40.4* | 8.2* | 23.2* | 14.7* | 39.6* | 9.7* |
| 200 | 24.3* | 14.4* | 40.6* | 17.9* | 60.0* | 52.7* | 27.0* | 36.5 |
| 250 | 25.9 | 16.2 | 40.3 | 19.0 | 64.6 | 58.1 | 27.4 | 38.2 |
| 300 | 31.3 | 18.5 | 48.5 | 19.2 | 64.6 | 58.1 | 27.4 | 40.0 |
| 350 | 34.6 | 23.1 | 49.1 | 23.8 | 65.2 | 58.3 | 27.2 | 45.3 |
| 400 | 47.9 | 39.1 | 39.7 | 23.9 | 100.0* | 100.0* | 0.0* | 52.4 |
| 500 | 100.0* | 100.0* | 0.0* | 39.7 | 100.0* | 100.0* | 0.0* | 55.4 |
| 600 | 100.0* | 100.0* | 0.0* | 43.5 | 100.0* | 100.0* | 0.0* | 57.9 |

RUN F3, FaDu, default oxygen values (from cells of 5 um; 18 of 64 figures carry a star):

| TF length, um | A necrotic | A away from sides | A hypoxic | A clots alone | W necrotic | W away from sides | W hypoxic | W clots alone |
|---|---|---|---|---|---|---|---|---|
| 100 | 0.0* | 0.0* | 0.0* | 0.0* | 0.0 | 0.0 | 0.0 | 0.0 |
| 200 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 250 | 0.0* | 0.0* | 0.1* | 0.0 | 9.7 | 7.4 | 8.4 | 0.0 |
| 300 | 0.0* | 0.0* | 0.2* | 0.0* | 16.8* | 11.6* | 14.1* | 0.0* |
| 350 | 3.6 | 1.6 | 15.0 | 0.0 | 33.7 | 28.2 | 21.3 | 0.0 |
| 400 | 17.5 | 16.7 | 23.0 | 0.0 | 57.4 | 55.0 | 17.4 | 0.0 |
| 500 | 53.9 | 51.5 | 16.4 | 0.0 | 83.0 | 84.3 | 5.3 | 6.9 |
| 600 | 70.7 | 70.9 | 14.1 | 2.4 | 83.7* | 85.1* | 5.3* | 10.4 |

RUN F4, FaDu, rat oxygen values (from cells of 5 um; 18 of 64 figures carry a star):

| TF length, um | A necrotic | A away from sides | A hypoxic | A clots alone | W necrotic | W away from sides | W hypoxic | W clots alone |
|---|---|---|---|---|---|---|---|---|
| 100 | 0.5* | 0.0* | 15.7* | 0.1* | 1.7 | 0.1 | 16.3 | 0.7 |
| 200 | 4.0 | 2.5 | 28.3 | 0.6 | 2.4 | 0.7 | 27.0 | 1.2 |
| 250 | 8.0* | 5.7* | 32.2* | 1.7 | 24.7 | 20.8 | 32.4 | 2.6 |
| 300 | 11.5* | 9.7* | 43.4* | 2.1* | 39.7* | 34.2* | 30.1* | 5.5* |
| 350 | 31.1 | 28.3 | 40.1 | 5.1 | 62.8 | 59.8 | 24.0 | 6.5 |
| 400 | 51.1 | 51.1 | 30.0 | 6.7 | 77.9 | 77.1 | 14.2 | 13.2 |
| 500 | 74.4 | 73.9 | 14.9 | 15.9 | 90.2 | 90.6 | 6.2 | 31.7 |
| 600 | 85.6 | 86.0 | 9.5 | 30.3 | 91.1* | 91.3* | 6.1* | 45.6 |

Where the stars come from. "With them" is the set of clotted vessels and those left without
blood, "clots alone" the clotted vessels only; the right-hand columns name the row of 28 December
that solved the same vessels, by its flow level, rule and TF length.

| network | row of these runs | with them: the same vessels as | clots alone: the same vessels as |
|---|---|---|---|
| rat network | the abstract's rule, 100 um | as written, the abstract's rule, 300 um; 40 nl/min, the abstract's rule, 400 um | the same set: no vessel is left without blood |
| rat network | the abstract's rule, 200 um | as written, the abstract's rule, 600 um | as written, the abstract's rule, 600 um |
| rat network | the abstract's rule, 500 um | no vessel is left with supply | - |
| rat network | the abstract's rule, 600 um | no vessel is left with supply | - |
| rat network | own-width rule, 100 um | as written, own-width rule, 300 um; as written, own-width rule, 350 um; 40 nl/min, own-width rule, 400 um | as written, own-width rule, 300 um; 40 nl/min, own-width rule, 400 um |
| rat network | own-width rule, 200 um | as written, own-width rule, 600 um | - |
| rat network | own-width rule, 400 um | no vessel is left with supply | - |
| rat network | own-width rule, 500 um | no vessel is left with supply | - |
| rat network | own-width rule, 600 um | no vessel is left with supply | - |
| FaDu | the abstract's rule, 100 um | as written, the abstract's rule, 200 um | as written, the abstract's rule, 200 um |
| FaDu | the abstract's rule, 250 um | as written, the abstract's rule, 500 um | - |
| FaDu | the abstract's rule, 300 um | 40 nl/min, the abstract's rule, 100 um | 40 nl/min, the abstract's rule, 100 um |
| FaDu | own-width rule, 300 um | 40 nl/min, own-width rule, 100 um | 40 nl/min, own-width rule, 100 um |
| FaDu | own-width rule, 600 um | 40 nl/min, own-width rule, 200 um | - |

## 3. Seen on cells of 2 um already

These are results already and not forecasts.

The grid table and part 4 of section 1, and every figure with a star, come from the runs of
28 December.

Each of the four commands above was also started for this note and stopped after 105 seconds,
which is before a run writes any file. What each had printed by then is kept in
`refs/network3d_median_working/grid2um/`, and every line of it is the line that sections 1 and 2
give:

- RUN R3: parts 1 to 4.
- RUN R4: parts 1 to 4, and the first row of part 5 (the abstract's rule, 100 um of TF): 8.2,
  2.4, 40.4 and 8.2, the figures with a star in section 2.
- RUN F3: parts 1 to 3.
- RUN F4: parts 1 to 4.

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
   distinct sets, 27 and 33. With the rat values on cells of 5 um (rat network) and
   6 um (FaDu) its oxygen solver gives exactly the script's necrotic and hypoxic shares in all 33
   cases of each network: every vessel open, and every row with and without the vessels left
   without blood (`refs/network3d_median_working/python/compare.txt`). It also names the rows
   that repeat a set of 28 December (the last table of section 2). At this level no vessel's
   shear rate is nearer to a threshold than 0.12% of it (rat network) and 0.022% (FaDu), so
   the counts do not turn on rounding.
3. **How far the cell size moves the figures.** The largest change of any of the 16 rows between
   two cell sizes in the trials, in points:

| network, oxygen values | cells, um | necrotic | hypoxic | necrotic away from the sides | necrotic, clots alone |
|---|---|---|---|---|---|
| rat network, default values | 6 to 5 | 0.42 | 0.79 | 0.20 | 0.90 |
| rat network, default values | 5 to 4 | 0.11 | 0.33 | 0.26 | 0.45 |
| rat network, rat values | 6 to 5 | 0.81 | 0.74 | 0.48 | 0.86 |
| rat network, rat values | 5 to 4 | 0.31 | 0.35 | 0.32 | 0.45 |
| FaDu, default values | 8 to 6 | 0.65 | 0.64 | 0.93 | 0.41 |
| FaDu, default values | 6 to 5 | 0.38 | 0.17 | 0.65 | 0.41 |
| FaDu, rat values | 8 to 6 | 0.36 | 1.02 | 0.47 | 0.33 |
| FaDu, rat values | 6 to 5 | 0.25 | 0.23 | 0.42 | 0.46 |

   The largest step is
   1.02 points (the hypoxic share in FaDu with the rat values, from 8 to 6 um).
   On 28 December the figures on 2 um were at most 0.7 (necrotic), 0.8 (away from the
   sides), 0.7 (hypoxic) and 1.2 points (clots alone) from those expected from
   cells of 4 to 6 um (`refs/network3d_working/check_runs.txt`). The tolerances are left where
   they were, 2.0 and 2.5. Every figure with a star lies within its tolerance of the trial figure
   it replaces; the largest difference is 0.6 points.
4. **The step in the rat network is made by the file.** 8 of the rat file's vessels have one
   wall shear rate to within 0.14%, with diameters from 6.4 to 16.5 um: their flows
   follow the cube of the diameter. All 8 end at the boundary of the box and carry blood out
   of it; the file has 17 vessels at the boundary, 3 with flow in and 14 with flow
   out. Equal wall shear rate at these outlets looks like a condition set when the flows were
   computed, not a measurement; the paper has not been read. Under the abstract's rule the 8
   close together at any level that puts no threshold among them (item 3 of "What the level
   means" names one that does). At this level that is between 400 and 500 um of TF. With
   400 um, 40 of the 61 vessels are without supply and 10 boundary vessels still
   carry blood, the 8 among them. Closing the 8 as well, and nothing else, leaves every
   vessel without supply. Under the own-width rule the last 2 of them close between
   350 and 400 um, and that too leaves every vessel without supply. So the rows for
   500 and 600 um, and the own-width rows from 400 um, read 100% necrotic for a reason that lies
   in the file. That step is not a finding about tumors.
5. **The shear rates of the files are spread far wider than the array assumes.** The ninetieth
   percentile is 18.5 times the tenth in the rat file and 18.8 times in FaDu's, against
   5.0 times in the array; the coefficient of variation is 1.22 and 2.71 against 0.7.
   More vessels lie far below the median and far above it, so the share that closes rises more
   slowly with the TF length: from 11.5% and 9.5% of the vessels at 100 um to
   63.9% and 64.4% at 600 um, where the array's distribution with its median at 77 1/s
   would give 1.5% and 69.3% (from the distribution itself; no array was drawn). This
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
  22 (36.1%) of the 61 vessels of the rat network and 117 (39.7%) of FaDu's 295. The clots leave
  14 and 69 more without blood, so that 58.7% and 69.4% of the vessel
  length is without supply.
- The tissue lost with 350 um of TF and the abstract's rule (% of the tissue necrotic, from the
  coarser cells):

  | | default oxygen values | rat oxygen values |
  |---|---|---|
  | rat network | 3.6 | 34.6 (4.96 with every vessel open) |
  | FaDu | 3.6 | 31.1 |

- In FaDu the loss rises steeply with the TF length once most of the vessel length is without
  supply: with the default values from 0.0% at 300 um to 17.5% at 400 and
  70.7% at 600 um.
- Read with the tables of 28 December on one axis, the threshold divided by the median shear
  rate, these runs cover the part near the abstract's shear rate. It lay between FaDu's two
  levels of 28 December and below both of the rat network's.

What it does not show:

- The abstract's own case, half of the vessels clotted with 350 um of TF. Here 36.1% and
  39.7% clot with 350 um; half is passed between the rows for 400 and 500 um in both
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
