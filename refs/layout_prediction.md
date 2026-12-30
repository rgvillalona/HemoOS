# Vessel layouts with the distances of glioblastoma tissue: what is expected, written before the run

This note was committed before either run below was made. HemoOS has not solved the oxygen
equations on the layouts of the run: the script has been run only in its `layouts` mode, which
builds the layouts and stops, and in its `quick` mode, which uses two layouts from another seed.
A second solver, written apart from HemoOS, has been run on the layouts of the run on cells twice
the size. So the oxygen numbers below are the forecast of a second code, not a blind guess, and
what they say beside tissue is already known (section 6). The first output of each run is to be
reported whatever it says (CLAUDE.md).

## The two runs

    RUN 1   julia --project=. -t 4 scripts/rule_in_layout.jl
            default oxygen values; writes results/step3_layout.txt
    RUN 2   julia --project=. -t 4 scripts/rule_in_layout.jl measured
            oxygen values measured in a rat carcinoma; writes results/step3_layout_measured.txt

Each also writes `step3_layout*.csv` (one row per TF length), `step3_layout_cases*.csv` (one row
per layout and case, in counts of cells), `step3_layout_vessels*.csv` (the layouts) and five
figures.

**Why this run.** The arrays of `scripts/rule_in_array.jl` are regular: every vessel has six
neighbours at one distance. According to PubMed, Mayer et al. (Int J Oncol 2012; 41: 1260-1270,
https://doi.org/10.3892/ijo.2012.1555) measured, in sections of 11 glioblastomas, the distance
between vessels and the share of the tumour area farther than 80 um and than 120 um from the
nearest vessel. Read from their figure 5 (`refs/tissue_geometry_result.md`), the lines of the three
boxes are 123.4 um, 22.3% and 12.3%. A regular array has the first at a spacing of 119.0 um, the
second at 194.5 um and the third at 264.4 um. No regular array has all three, so no run so far
says what the rule does in tissue with these distances.

**What a layout is.** A square slice of tissue, 2000 um on a side. Five vessel-free discs of
radius 260 um are placed at random, their edges at least 40 um apart. Then 400 vessel centres are
drawn at random, 100 per mm2 of slice: a draw closer than 40 um to a vessel already placed is
drawn again, and a draw inside a disc is dropped. Between 268 and 297 vessels remain. Each is a
disc of radius 10 um that runs straight through the slice, and each gets one wall shear rate from
the distribution of the arrays (log-normal, mean 77 1/s, coefficient of variation 0.7). Tissue
within 200 um of the edge of the slice is a buffer and is not scored. Everything comes from one
seeded stream of numbers, layout after layout, so a run with more layouts extends the sample. The
rule, the oxygen model and the two sets of oxygen values are those of the arrays.

**How the settings were chosen.** By the three distances alone, before any oxygen was computed on
a layout of the run. `refs/layout_working/settings_tried.txt` lists the 32 settings tried on the
12 layouts of the run; the one used comes first. The discs are needed. The same vessels at random
without them, at nearly the tissue's distance between vessels (123.8 um against 123.4), leave 9.2%
of the area farther than 80 um from a vessel and 0.5% farther than 120 um (`no_discs.txt` in the
same folder), against 22.3% and 12.3% in the tissue. The shape of the gaps and their number are a
choice. Nothing here was measured on a glioblastoma except the three distances the layouts were
made to have.

## 1. The lines that decide it

| | run | line of the report | expected |
|---|---|---|---|
| a | both | Part 1, row "mean" | 72.6, 22.9, 12.3, 124.5, 39.6 |
| b | both | Part 3, "vessels blocked" at 150 and at 350 um | 10.7 (5.5-15.6) and 51.1 (41.8-60.4) |
| c | 1 | Part 2, row "all" | necrotic 2.3 (1.1-3.6), hypoxic 8.5 (4.7-11.5) |
| d | 1 | Part 3 at 150 um: tissue necrotic; of it, added | 3.0 (1.1-4.5); 0.7 (0.0-1.1) |
| e | 1 | Part 3 at 350 um: tissue necrotic; of it, added | 8.7 (3.5-12.1); 6.4 (2.4-9.6) |
| f | 2 | Part 2, row "all" | necrotic 17.1 (9.8-22.7), hypoxic 23.3 (19.7-26.7) |
| g | 2 | Part 3 at 150 and at 350 um: tissue necrotic | 19.0 (10.4-25.1) and 35.8 (23.5-44.9) |
| h | both | the last line | `10 of 10 checks passed` |

In a and b anything else is a miss. In c to g a number that differs by more than 0.5 from the one
written here is a miss. These eight are the short form. The whole of it is
`refs/layout_working/check_runs.py`, written before the run: it sets `step3_layout_cases*.csv`
beside the forecast, 1621 items for RUN 1 and 1624 for RUN 2, with the tolerances of sections 2
to 4. It works from the counts of cells, so where the rounding of a printed number would decide,
it decides.

## 2. Must be identical: what needs no oxygen

These come from the stream of numbers, from distances in whole micrometres and from the four
thresholds of the rule. A difference in any of them means the layouts or the blocked vessels are
not what the code says, and everything below falls with it. They are the same in both runs.

Part 1, as `julia --project=. scripts/rule_in_layout.jl default 12 layouts` printed it and as the
second program gives it (`layouts_julia.txt` and `layouts_python.txt` in `refs/layout_working/`):

      layout  vessels  scored  per mm2  area beyond 80 um   area beyond 120 um   distance between vessels, um
                                        of a vessel, %      of a vessel, %       mean      SD
      1       286      195     76.2     25.7                14.7                 121.2     43.7
      2       277      165     64.5     24.9                13.3                 134.0     40.5
      3       288      167     65.2     29.4                16.1                 129.4     42.8
      4       292      184     71.9     23.6                13.1                 122.5     37.8
      5       286      189     73.8     19.7                9.9                  121.5     35.7
      6       282      182     71.1     22.4                11.8                 127.2     36.5
      7       292      208     81.2     21.0                11.7                 118.0     39.0
      8       295      211     82.4     15.4                6.8                  118.9     33.8
      9       297      201     78.5     16.6                7.4                  119.9     37.2
      10      297      190     74.2     20.9                11.4                 122.1     36.9
      11      286      180     70.3     26.9                15.3                 125.2     44.1
      12      268      159     62.1     28.0                15.8                 133.6     47.6
      mean                     72.6     22.9                12.3                 124.5     39.6
      lowest                   62.1     15.4                6.8                  118.0     33.8
      highest                  82.4     29.4                16.1                 134.0     47.6
      tissue                            22.3                12.3                 123.4     133.8

    the 3446 shear rates drawn: mean 77.1 1/s, coefficient of variation 0.71, range 6.9 to 633.7 1/s; 2231 of the vessels are scored

The rule: coagulation starts below 19.4 1/s at a TF length of 100 um, 37.0 at 200, 71.7 at 400
and 140.1 at 800, as in every run of the arrays. Part 3, first four columns:

      TF length  threshold  expected share   vessels blocked
      um         1/s        below it, %      % of those scored
      100        19.4       3.1              3.4 (1.2-6.1)
      150        28.2       10.1             10.7 (5.5-15.6)
      200        37.0       19.9             19.5 (11.5-23.3)
      250        45.6       30.4             30.6 (21.8-37.4)
      300        54.3       40.7             40.8 (35.8-48.9)
      350        63.0       49.9             51.1 (41.8-60.4)
      400        71.7       58.0             59.1 (49.3-64.3)
      500        88.8       70.6             71.5 (64.7-76.4)
      600        105.9      79.4             78.6 (73.1-84.1)

    layout by layout: vessels blocked, % of those scored
      layout  100    150    200    250    300    350    400    500    600
      1       3.1    12.3   21.5   33.8   44.1   58.5   64.1   76.4   84.1
      2       1.2    5.5    11.5   21.8   35.8   47.3   55.8   72.1   78.2
      3       4.2    13.2   19.8   25.1   38.9   49.7   58.7   69.5   77.8
      4       2.2    9.2    19.6   28.8   38.0   51.1   59.2   72.3   77.7
      5       2.1    13.2   22.8   32.3   41.8   52.4   58.2   72.5   79.4
      6       3.8    10.4   21.4   37.4   48.9   60.4   64.3   75.8   80.8
      7       2.9    9.6    20.7   32.2   41.3   51.0   61.5   75.0   82.2
      8       4.3    10.0   21.3   30.3   41.7   52.6   59.7   73.5   79.6
      9       2.5    7.0    14.4   27.4   36.3   41.8   49.3   64.7   73.1
      10      3.7    11.1   17.4   27.9   39.5   47.4   56.3   71.1   76.8
      11      6.1    15.6   23.3   33.9   39.4   48.9   60.0   67.8   75.6
      12      5.0    11.3   20.8   35.8   44.0   52.2   61.6   67.9   78.0

Part 4, first four columns:

      TF length  vessels blocked   area beyond 80 um of      area beyond 120 um of
      um         %                 an open vessel, %         an open vessel, %
      none       0.0               22.9 (15.4-29.4)          12.3 (6.8-16.1)
      100        3.4               23.7 (16.6-29.9)          12.4 (6.9-16.2)
      150        10.7              25.4 (17.4-31.5)          13.2 (6.9-17.4)
      200        19.5              28.4 (20.6-35.7)          14.4 (7.2-20.0)
      250        30.6              32.7 (24.3-42.4)          16.3 (8.3-23.9)
      300        40.8              37.4 (30.6-46.0)          18.7 (12.2-25.1)
      350        51.1              43.1 (31.9-51.0)          22.5 (12.6-28.0)
      400        59.1              48.5 (37.2-56.9)          27.0 (17.4-33.0)
      500        71.5              59.7 (48.2-64.9)          37.4 (22.9-42.4)
      600        78.6              67.6 (57.0-73.0)          46.7 (33.3-53.1)

In `step3_layout_cases*.csv` the ten columns from `vessels` to `tissue_beyond120` are, in all 120
rows, those of `refs/layout_working/forecast/geometry_2um.csv`. `step3_layout_vessels*.csv` holds
the discs, the vessels and what is scored as `forecast/vessels.csv` does, and the same shear rates
to about 1 part in 10^15 (`compare_cases.py` sets the two side by side).

Two shear rates lie within 2 parts in 100,000 of a threshold (layout 3 at 250 um, layout 11 at
100 um). The thresholds are the ends of a bisection and came out the same on both machines in
every earlier run. If one came out differently here, vessels would change sides and the items
above would show it.

## 3. RUN 1: default oxygen values

Every number in this section is a forecast from cells of 4 um. In the run it may differ by up to
0.5; in the row "the layouts taken together" by up to 1.0; in the last table by up to 2.5. The row
for 100 um of the last table is not judged: clotting kills too little there to give a steady share.

      layout  tissue necrotic  tissue hypoxic   necrotic, % of the tissue that lies               hypoxic, % of the same
              %                %                within 80 um   80 to 120 um   beyond 120 um       within 80 um   80 to 120 um   beyond 120 um
                                                of a vessel
      1       3.6              9.6              0.0            0.0            24.2                0.0            5.9            59.4
      2       2.9              9.0              0.0            0.0            21.7                0.0            2.7            63.9
      3       2.5              11.5             0.0            0.0            15.3                0.0            4.3            66.2
      4       2.1              9.7              0.0            0.0            15.9                0.0            5.1            68.2
      5       1.5              7.0              0.0            0.0            14.8                0.0            0.8            68.0
      6       2.0              8.4              0.0            0.0            16.8                0.0            3.1            66.4
      7       2.8              7.6              0.0            0.0            23.6                0.0            3.3            60.4
      8       1.1              4.7              0.0            0.0            15.2                0.0            1.2            65.8
      9       1.1              5.2              0.0            0.0            13.9                0.0            2.2            66.2
      10      2.1              7.3              0.0            0.0            18.2                0.0            1.3            61.6
      11      2.5              10.7             0.0            0.0            15.7                0.0            2.1            66.9
      12      3.4              11.1             0.0            0.0            20.9                0.0            5.6            64.4
      all     2.3 (1.1-3.6)    8.5 (4.7-11.5)
      the layouts taken together:               0.0            0.0            18.4                0.0            3.2            64.7

Then `with every vessel open, 2.3% of the scored tissue is necrotic (below 0.7 mmHg) and 8.5%
hypoxic (from 0.7 to 7.0 mmHg), on average over the layouts`.

      TF length  tissue necrotic        of it, added           tissue hypoxic
      um         % of scored tissue     by clotting            %
      100        2.5 (1.1-3.8)          0.2 (0.0-0.5)          8.7 (4.8-11.6)
      150        3.0 (1.1-4.5)          0.7 (0.0-1.1)          9.2 (4.8-12.5)
      200        3.8 (1.3-6.3)          1.4 (0.2-2.9)          9.9 (5.2-13.6)
      250        4.9 (1.4-8.1)          2.6 (0.3-4.8)          11.3 (5.9-16.1)
      300        6.2 (2.0-8.9)          3.9 (1.0-5.5)          13.4 (8.6-18.7)
      350        8.7 (3.5-12.1)         6.4 (2.4-9.6)          16.0 (8.6-24.5)
      400        11.8 (4.9-17.3)        9.5 (3.8-14.4)         19.4 (13.8-27.4)
      500        20.5 (8.1-26.4)        18.2 (7.0-22.8)        24.9 (20.4-31.6)
      600        30.3 (16.4-39.0)       28.0 (15.4-35.4)       28.2 (25.1-31.4)
      (with every vessel open: tissue necrotic 2.3 (1.1-3.6), tissue hypoxic 8.5 (4.7-11.5))

    layout by layout: tissue necrotic, % of the scored tissue
      layout  open   100    150    200    250    300    350    400    500    600
      1       3.6    3.8    4.4    5.2    7.2    8.2    12.0   13.8   26.4   39.0
      2       2.9    2.9    3.6    3.9    4.6    7.1    8.5    10.2   23.5   35.7
      3       2.5    2.6    3.0    4.4    5.5    7.4    9.5    15.0   21.6   32.5
      4       2.1    2.2    2.8    3.6    5.1    5.8    9.7    12.4   22.6   29.4
      5       1.5    1.7    2.3    2.9    4.0    6.0    7.5    8.8    15.9   24.2
      6       2.0    2.3    2.8    3.7    5.0    7.4    10.6   12.3   22.8   34.2
      7       2.8    2.9    3.8    4.7    5.3    5.9    8.3    12.8   21.1   32.2
      8       1.1    1.1    1.1    1.3    1.4    2.0    3.8    8.4    18.7   25.0
      9       1.1    1.1    1.1    1.5    1.8    3.0    3.5    4.9    8.1    16.4
      10      2.1    2.4    3.0    3.5    4.8    5.4    6.7    9.3    24.4   31.3
      11      2.5    3.0    3.4    4.0    6.0    7.0    12.1   16.8   20.1   28.1
      12      3.4    3.8    4.5    6.3    8.1    8.9    11.6   17.3   21.5   35.7

Part 4, last three columns:

      TF length  of the tissue killed by clotting, the share that lay
      um         within 80 um   80 to 120 um   beyond 120 um   of a vessel, %
      100        0.0            0.0            100.0
      150        0.1            1.2            98.7
      200        0.8            3.4            95.8
      250        1.2            5.6            93.2
      300        2.8            7.9            89.3
      350        13.0           12.5           74.5
      400        25.1           14.5           60.4
      500        41.7           17.0           41.3
      600        52.7           16.6           30.7

The maps are drawn for the layout whose necrosis at 350 um is nearest the mean. That is layout 2:
`maps: layout 2, with every vessel open (2.9% of the scored tissue necrotic), at a TF length of
150 um (9 of the 165 scored vessels blocked, 3.6%) and of 350 um (78 blocked, 8.5%)`. Layout 7 is
the next nearest, and the finer cells could put it first.

## 4. RUN 2: oxygen values measured in a rat carcinoma

A forecast from cells of 4 um, with the tolerances of section 3. Every row of the last table is
judged.

      layout  tissue necrotic  tissue hypoxic   necrotic, % of the tissue that lies               hypoxic, % of the same
              %                %                within 80 um   80 to 120 um   beyond 120 um       within 80 um   80 to 120 um   beyond 120 um
                                                of a vessel
      1       20.3             22.0             0.0            46.7           99.7                21.7           53.3           0.3
      2       18.8             26.7             0.0            44.1           100.0               26.9           55.8           0.0
      3       22.7             24.7             0.0            45.8           99.9                24.8           54.1           0.1
      4       18.4             21.4             0.0            46.6           99.9                20.6           53.4           0.1
      5       13.8             23.6             0.0            36.4           100.0               21.6           63.4           0.0
      6       16.6             24.1             0.0            41.3           100.0               23.0           58.6           0.0
      7       15.7             19.7             0.0            39.4           99.6                17.8           60.1           0.4
      8       9.8              22.4             0.0            31.1           100.0               19.4           68.8           0.0
      9       10.8             22.9             0.0            34.7           99.9                20.3           64.8           0.1
      10      14.8             21.8             0.0            32.7           99.7                19.4           67.2           0.3
      11      21.0             23.6             0.0            45.3           99.9                23.6           54.5           0.1
      12      22.2             26.6             0.0            48.4           100.0               28.2           51.5           0.0
      all     17.1 (9.8-22.7)  23.3 (19.7-26.7)
      the layouts taken together:               0.0            41.6           99.9                22.2           58.2           0.1

Then `with every vessel open, 17.1% of the scored tissue is necrotic (below 0.7 mmHg) and 23.3%
hypoxic (from 0.7 to 7.0 mmHg), on average over the layouts`.

      TF length  tissue necrotic        of it, added           tissue hypoxic
      um         % of scored tissue     by clotting            %
      100        17.6 (10.2-23.4)       0.6 (0.0-1.3)          24.7 (21.5-28.2)
      150        19.0 (10.4-25.1)       1.9 (0.6-2.9)          27.2 (22.2-30.0)
      200        21.2 (11.7-28.2)       4.1 (2.0-6.1)          30.5 (24.5-34.7)
      250        25.0 (14.7-34.9)       8.0 (4.9-12.8)         34.2 (28.5-38.0)
      300        29.6 (21.7-39.3)       12.5 (9.7-19.3)        36.6 (32.7-40.5)
      350        35.8 (23.5-44.9)       18.7 (12.7-28.3)       37.4 (34.2-40.5)
      400        41.9 (30.0-51.5)       24.9 (19.2-31.9)       36.3 (32.6-39.9)
      500        55.2 (42.2-62.0)       38.1 (31.3-45.4)       31.4 (27.8-39.8)
      600        64.7 (52.5-71.6)       47.7 (41.4-52.0)       25.8 (21.3-34.7)
      (with every vessel open: tissue necrotic 17.1 (9.8-22.7), tissue hypoxic 23.3 (19.7-26.7))

    layout by layout: tissue necrotic, % of the scored tissue
      layout  open   100    150    200    250    300    350    400    500    600
      1       20.3   20.9   22.2   24.7   28.8   31.1   39.5   44.0   60.2   71.6
      2       18.8   18.8   20.6   21.9   24.1   31.2   36.6   40.4   58.3   67.9
      3       22.7   22.9   23.7   26.6   29.6   34.9   40.2   48.3   55.6   66.7
      4       18.4   18.6   20.3   22.0   25.2   28.4   36.2   40.9   54.5   62.5
      5       13.8   14.5   16.7   18.7   21.5   26.6   34.0   37.9   53.7   62.9
      6       16.6   17.3   19.1   22.0   28.6   35.9   44.9   48.5   62.0   68.6
      7       15.7   15.8   17.7   21.0   24.9   27.3   32.3   39.9   54.9   67.6
      8       9.8    10.2   10.4   11.7   14.7   21.7   29.1   37.4   53.8   61.6
      9       10.8   11.3   11.5   14.3   17.0   21.9   23.5   30.0   42.2   52.5
      10      14.8   15.6   16.9   18.4   21.9   24.6   29.8   37.4   57.0   63.1
      11      21.0   22.4   23.4   24.9   29.2   32.0   38.9   47.0   52.7   62.5
      12      22.2   23.4   25.1   28.2   34.9   39.3   44.2   51.5   57.2   69.7

Part 4, last three columns:

      TF length  of the tissue killed by clotting, the share that lay
      um         within 80 um   80 to 120 um   beyond 120 um   of a vessel, %
      100        41.4           57.9           0.7
      150        50.1           49.5           0.4
      200        58.6           41.1           0.3
      250        66.4           33.4           0.2
      300        72.0           27.9           0.1
      350        76.6           23.3           0.1
      400        80.1           19.8           0.1
      500        85.3           14.7           0.0
      600        87.5           12.5           0.0

The maps: `maps: layout 4, with every vessel open (18.4% of the scored tissue necrotic), at a TF
length of 150 um (17 of the 184 scored vessels blocked, 20.3%) and of 350 um (94 blocked, 36.2%)`.

## 5. What the layouts do not have

1. **The spread of the distance between vessels.** Mayer et al. also give the standard deviation
   of the distance between vessels inside a tumour: 133.8 um at the line of the box. The layouts
   have about 40 um. Layouts of thin vessels cannot have 133.8 um together with the other three.
   Take the distance d of a vessel as the paper and the script do: the diameter of the circle that
   has the area A nearest to the vessel less the vessel itself, d = 2 sqrt((A - pi r^2) / pi). The
   part of A farther than 80 um from the vessel's wall is at least A - pi R^2 with R = 80 um + r,
   and it cannot be negative. A - pi R^2 is (pi/4)(d^2 - c^2) with c = 2 sqrt(R^2 - r^2), so the
   part is at least (pi/4)(d^2 - c d) whatever d is. Summed over the vessels, with m the mean and
   s the standard deviation of d:

       area farther than 80 um from a vessel  >=  (m^2 + s^2 - c m) / (m^2 + s^2 + 4 r^2)  of the area

   For m = 123.4 um, s = 133.8 um and r = 10 um this is 33.0%, against the 22.3% of the tissue.
   With r = 30 um it is 19.1%, so the bound speaks of thin vessels only. The four values are also
   the middle tumour of 11 for four different quantities, and the bound holds inside one tumour.
   The layouts keep the three distances that say how much tissue lies far from a vessel, and leave
   the fourth.
2. **Vessels above and below the section.** A section of tissue shows only the vessels that cross
   it. A vessel just above or below it supplies tissue that looks far from any vessel. In a layout
   every vessel runs straight through the slice and there is no other, as in the arrays. So a
   layout is the reading "what the section shows is all there is", the one that leaves the gaps
   with the least oxygen.
3. **Clots that depend on each other.** There is no flow network. A clot does not change the
   shear rate of another vessel, so clotted vessels are scattered. In the mapped networks a clot
   also leaves other vessels without blood (`refs/network3d_results.md`), so a clot there can
   close more than its own vessel.
4. **The rest is as in the arrays.** One vessel radius. The same length of TF on every vessel. A
   vessel in which coagulation starts is treated as blocked, which is an assumption.

## 6. Said before the run, so that the result cannot be re-read afterwards

1. **How this was arrived at.** (i) The layouts were fixed by their distances alone (above).
   (ii) A second solver for the oxygen equations was written in Python from
   `refs/step3_notes.md`, sharing no code with HemoOS. On the two trial layouts it gave every
   count of cells that HemoOS gave, in all 20 cases (`refs/layout_working/trial/compare.txt`).
   It was then run on the 12 layouts of the run, on cells of 4 um; the run uses 2 um. (iii) What
   the size of the cells changes was measured with the second solver on one trial layout, in four
   cases with each set of oxygen values: at most 0.18 points in the necrotic and hypoxic shares of
   the tissue, 0.36 within a distance class and 0.88 in the last table (`trial/grid_effect.txt`).
   The finer cells gave slightly more necrosis in all eight, so the runs are expected a little
   above the forecast rather than below it. The tolerances are 0.5, 1.0 and 2.5. (iv) A guess made
   earlier from the two trial layouts alone was lower: about 0.3 points added at 150 um and 5 to
   6% necrotic at 350 um with the default values, against 0.7 and 8.7 here. The trial layouts have
   less tissue far from a vessel (8.0% farther than 120 um, against 12.3%). What the runs test is
   therefore the solver of HemoOS, on finer cells, against a second code for the same equations.
2. **Tissue short of oxygen: the reading, fixed here.** According to PubMed, Mayer et al. give
   the share of the tumour area positive for three markers of hypoxia in the same 11
   glioblastomas, gross necrosis left out (their table II): GLUT-1 8.7% (0.5 to 15.9), CA IX 3.3%
   (0.4 to 11.3), HIF-1 alpha 1.3% (0.1 to 4.9). The hypoxic share of the layouts with every
   vessel open, mean of the 12, counts as inside a marker's range if it lies between that
   marker's lowest and highest tumour. By the forecast, 8.5% with the default values is inside
   the range of GLUT-1 and of CA IX and above that of HIF-1 alpha; 23.3% with the rat values is
   above all three. The regular arrays have 0.0% with every vessel open and the default values,
   less than any of the 11 tumours (`refs/tissue_side_by_side.md`). This sets sizes side by side
   and is known before the run. It is not a test of the clotting rule, which plays no part in it.
   It is not a match level for level either: the oxygen level at which each marker appears was
   not looked up, and 7 mmHg is the model's own line.
3. **The share of vessels with a clot: the reading, fixed here.** According to PubMed, Prayson
   et al. (Ann Diagn Pathol 2009; 13: 291-296, https://doi.org/10.1016/j.anndiagpath.2009.05.002;
   abstract only) counted thrombi in 1.1 to 42.9% of the vessels, mean 10.7%, in the 66 of 96
   resected glioblastomas that had any, in areas that were not necrotic. The necrotic share of
   the resected tumour ran from under 5% to 90%, and "There was no correlation between the number of
   microscopic thrombi and the percentage of resected tumor that was necrotic". The row for a TF
   length of 150 um, where the rule blocks 10.7% of the scored vessels (238 of 2231; the same
   figure by coincidence), stands for the mean counted share, and the rows from 100 to 300 um
   (3.4 to 40.8%) for the counted range. By the forecast clotting adds 0.7 points of necrosis at
   150 um and 0.2 to 3.9 over the range with the default values, and 1.9 and 0.6 to 12.5 with
   the rat values. So in this model the counted shares of clotted vessels move necrosis by less
   than 4 points with the default values and by less than 13 with the rat values, beside necrotic
   shares that ran from under 5% to 90%. That is in line with a count that found no correlation.
   It does not explain that count, and it does not say what makes the necrotic share of a tumour
   large.
4. **The checks.** Ten. Seven say that the layouts and the solves are what the code says and
   cannot fail for a reason of science: the vessels on the grid, their distances, the thresholds,
   convergence, the oxygen balance, the supplying cells, and the areas of Part 1 found again.
   Two are forced by the equations: a longer TF patch never blocks fewer vessels, and blocking
   more vessels never reduces necrosis. The second of these could still fail by a cell or two
   for a numerical reason. The sweeps stop within about 1e-5 mmHg of the answer, and in the
   forecast the smallest rise in necrosis from one case to the next is 4 cells of 4 um in RUN 1
   and 1 in RUN 2 (layout 2, from every vessel open to 100 um). The tenth, that the clotted share
   of the scored vessels agrees with the distribution, is expected to pass: the largest
   difference is 1.15 points, at 350 um, where 3.18 is allowed.
5. **Twelve layouts.** "Lowest" and "highest" are the spread between 12 random layouts with the
   same settings. They are not a range over tumours. One layout can sit far from the mean: at
   600 um the forecast for RUN 1 has 16.4% in layout 9 and 39.0% in layout 1.
6. **Time is not part of the prediction.** About 15 minutes for RUN 1 and 11 for RUN 2 on four
   threads, estimated from single solves timed here (about 20 s and 13 s for one solve of the
   slice, 123 solves in a run). The runs were not made here.
7. **Keep the first output.** A second run replaces the files without a warning, and `results/`
   is not tracked by git.

## 7. What the result may be used for

If section 2 holds, and sections 3 and 4 within their tolerances, then with the numbers of the
runs:

- Layouts of vessels with the three distances of glioblastoma tissue can be built, and they need
  vessel-free gaps: vessels placed at random do not have the distances.
- With every vessel open such a layout already has tissue short of oxygen in its gaps: about 2%
  necrotic and 8 to 9% hypoxic with the default values, where the regular arrays of the abstract
  have none. The necrotic tissue lies farther than 120 um from any vessel.
- At the mean share of clotted vessels counted in glioblastoma (the row for 150 um) the rule adds
  less than a point of necrosis with the default values and about 2 points with the rat values.
- With the default values nearly all of that lies farther than 120 um from any vessel, at the
  edge of tissue already short of oxygen: at that share a clotted vessel does not kill the tissue
  around it. With the rat values the tissue farther than 120 um is necrotic before any clot, and
  what clotting adds lies nearer the vessels.
- With half the vessels clotted, the case of the abstract, about 9% of the tissue is necrotic
  with the default values and about 36% with the rat values. The regular arrays give 1.4% at a
  spacing of 140 um and 39.9% at 240 um with the default values, 32.9% and 76.5% with the rat
  values.
- With the rat oxygen values the layouts have more tissue short of oxygen with every vessel open
  than any of the 11 tumours showed with any marker.

It may not be used as a prediction for a tumour or a patient, or as a test passed against tissue.
The layouts were made to have the three distances, the fourth is not matched, and the readings of
section 6 were known before the run. It explains no pathology finding. It changes no number of
the abstract. Everything in section 5 stands beside every sentence above.

If an item of section 2 differs, the layouts or the blocked vessels are not what was written, and
that is reported first. If an oxygen number misses its tolerance, the output is reported as it
is: the two solvers then disagree at the place the miss names, and which of them is right is open.

## 8. Sources

According to PubMed:

- Mayer A, Schneider F, Vaupel P, Sommer C, Schmidberger H. Differential expression of HIF-1 in
  glioblastoma multiforme and anaplastic astrocytoma. Int J Oncol 2012;41(4):1260-1270.
  PMID 22825389. https://doi.org/10.3892/ijo.2012.1555
- Prayson NF, Angelov L, Prayson RA. Microscopic thrombi in glioblastoma multiforme do not
  predict the development of deep venous thrombosis. Ann Diagn Pathol 2009;13(5):291-296.
  PMID 19751904. https://doi.org/10.1016/j.anndiagpath.2009.05.002

Figure 5 of Mayer et al. and its legend were read from Europe PMC (PMC3583842), as recorded in
`refs/tissue_geometry_result.md`; their table II is quoted as in `refs/tissue_side_by_side.md`.
Of Prayson et al. only the abstract was read. The oxygen values are those of
`refs/step3_notes.md` (default) and `refs/aps_notes.md`, section 4 (rat carcinoma).
