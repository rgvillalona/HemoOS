# The vessel array at 100 and 120 um, and at 78 um with more draws: what is expected, written before the runs

This note was committed before any of the five runs below was made, and was written without any
output of `scripts/rule_in_array.jl` at these settings. The first output of each run is to be
reported whatever it says (CLAUDE.md).

## The five runs

    RUN A   julia --project=. scripts/rule_in_array.jl 100 0.7 160
            default oxygen values; writes results/step3_array_100_cv0.7_n160.txt
    RUN B   julia --project=. scripts/rule_in_array.jl 120 0.7 160
            default oxygen values; writes results/step3_array_120_cv0.7_n160.txt
    RUN C   julia --project=. scripts/rule_in_array.jl 100 0.7 160 measured
            rat-tumour oxygen values; writes results/step3_array_100_cv0.7_n160_measured.txt
    RUN D   julia --project=. scripts/rule_in_array.jl 120 0.7 160 measured
            rat-tumour oxygen values; writes results/step3_array_120_cv0.7_n160_measured.txt
    RUN E   julia --project=. scripts/rule_in_array.jl 78 0.7 160 measured
            rat-tumour oxygen values; writes results/step3_array_78_cv0.7_n160_measured.txt

**Why.** The lookup table of the third poster figure (refs/poster_working/README.md) reads the
necrotic share of a piece of tissue from its blood volume and from the share of its vessels that
clot. Its regular arrays stop at 140 um apart (1.9% blood volume) and start again at 78 um (6.0%);
nothing was run between. Vessels 100 um apart are 3.6% blood volume and vessels 120 um apart are
2.5%. RUNs A to D fill those two columns for both sets of oxygen values. RUN E puts the 78 um
column of the rat-tumour values, which has 16 draws, on the 160 draws of its neighbours. The table
is to be applied to a perfusion scan next, and a table with a gap in the middle of its blood-volume
axis cannot be read there.

**What changes and what does not.** Nothing in the model changes. Below 160 um the script uses four
rings, 61 vessels, so the array is the one already used at 78 and at 140 um. The shear rates come
from one seeded generator that takes 61 values per draw whatever the array, and the thresholds do
not see the spacing or the oxygen values. So all five runs block the same vessels, set for set, as
the saved runs with 160 draws at 78 and at 140 um: 1233 distinct sets. In RUNs A to D only the
distance between the vessels is new. In RUN E only the number of draws is new, and its first 16
draws are the saved 16-draw run.

Each run is read against saved outputs in `expected/`:

| run | closer array, same oxygen values | wider array, same oxygen values |
|---|---|---|
| A, B | step3_array_78_cv0.7_n160.txt | step3_array_140_cv0.7_n160.txt |
| C, D | RUN E, and step3_array_78_cv0.7_measured.txt (16 draws) | step3_array_140_cv0.7_n160_measured.txt |
| E | step3_array_78_cv0.7_measured.txt (its own first 16 draws) | RUN C |

## What decides it

1. **Identical.** Every line of section 1 reads as given.
2. **Order.** The same vessels are blocked at every spacing, and moving the vessels apart can only
   take oxygen away. So in every row of the main table the necrotic mean, the largest draw and the
   count of draws with any necrosis do not fall from one spacing to the next wider one: saved 78 um,
   RUN A, RUN B, saved 140 um for the default values, and RUN E, RUN C, RUN D, saved 140 um for the
   rat-tumour values. One tenth is allowed for the rounding of a percentage.
3. **RUN E holds its first 16 draws.** In every row its range contains the range saved with 16
   draws, and its count of draws with any necrosis is at least the saved count.
4. **Size.** Every necrotic mean lies in the range given for it in section 2, with one tenth allowed
   at each end for rounding.

A failure of 1, 2 or 3 is a miss of the code or of the reasoning about it. A failure of 4 is a miss
of the estimate, and is reported row by row.

## 1. Must be identical

These come from the draws alone. A difference in any of them means the draws or the list of vessels
are not what the code says, and everything below falls with it. All five runs, as in
`expected/step3_array_140_cv0.7_n160.txt`:

- `the 9760 shear rates drawn: mean 76.9 1/s, coefficient of variation 0.69, range 6.4 to 530.5 1/s`
- column "vessels blocked": 3.1 (0.0-15.8), 19.1 (0.0-42.1), 30.6 (10.5-57.9), 41.3 (15.8-73.7),
  50.9 (21.1-84.2), 58.0 (26.3-84.2), 70.7 (36.8-100.0), 79.4 (57.9-100.0)
- `distinct sets of blocked vessels produced by the rule: 1233`
- column "sets": 114, 105, 135, 145, 173, 176, 286, 99; and `(177 sets)` in the line below the table
- column "cases": 420, 970, 1696, 2225, 2427, 2047, 906

RUN E also, as in `expected/step3_array_78_cv0.7_measured.txt`, because neither line sees the draws:

- `with no vessel blocked, 0.0% of the scored tissue is necrotic already (below 0.7 mmHg)`
- `with every vessel open, 0.0% of the tissue is hypoxic (below 7.0 mmHg)`

## 2. Tissue necrotic, % of scored tissue: mean over the 160 draws

Each expected entry is the estimate, with its range in brackets. The saved columns give the mean,
the range over the draws, and the count of draws with any necrosis.

RUNs A and B, default oxygen values:

| TF length, um | saved at 78 um: necrotic, draws | RUN A, 100 um: expected | RUN B, 120 um: expected | saved at 140 um: necrotic, draws |
|---|---|---|---|---|
| 100 | 0.0 (0.0-0.0), 0 of 160 | 0.0 (0.0 to 0.0) | 0.0 (0.0 to 0.0) | 0.0 (0.0-0.0), 0 of 160 |
| 200 | 0.0 (0.0-0.0), 0 of 160 | 0.0 (0.0 to 0.0) | 0.0 (0.0 to 0.0) | 0.0 (0.0-0.0), 0 of 160 |
| 250 | 0.0 (0.0-0.0), 0 of 160 | 0.0 (0.0 to 0.0) | 0.0 (0.0 to 0.0) | 0.0 (0.0-2.1), 3 of 160 |
| 300 | 0.0 (0.0-0.0), 0 of 160 | 0.0 (0.0 to 0.0) | 0.0 (0.0 to 0.0) | 0.2 (0.0-9.4), 13 of 160 |
| 350 | 0.0 (0.0-0.0), 0 of 160 | 0.0 (0.0 to 0.0) | 0.2 (0.0 to 0.3) | 1.4 (0.0-24.1), 46 of 160 |
| 400 | 0.0 (0.0-0.0), 0 of 160 | 0.1 (0.1 to 0.2) | 0.9 (0.3 to 1.3) | 4.0 (0.0-44.9), 88 of 160 |
| 500 | 0.1 (0.0-13.9), 4 of 160 | 1.1 (0.8 to 2.7) | 5.8 (2.8 to 7.9) | 15.9 (0.0-77.1), 153 of 160 |
| 600 | 0.7 (0.0-24.0), 17 of 160 | 5.5 (4.0 to 9.6) | 16.5 (10.7 to 20.0) | 31.7 (0.7-86.1), 160 of 160 |

RUNs C, D and E, rat-tumour oxygen values:

| TF length, um | saved at 78 um, 16 draws: necrotic, draws | RUN E, 78 um: expected | RUN C, 100 um: expected | RUN D, 120 um: expected | saved at 140 um: necrotic, draws |
|---|---|---|---|---|---|
| 100 | 0.0 (0.0-0.0), 0 of 16 | 0.0 (0.0 to 0.0) | 0.0 (0.0 to 0.0) | 0.0 (0.0 to 0.0) | 0.2 (0.0-2.7), 12 of 160 |
| 200 | 0.0 (0.0-0.0), 0 of 16 | 0.0 (0.0 to 0.0) | 0.0 (0.0 to 0.1) | 0.6 (0.2 to 1.0) | 5.4 (0.0-23.0), 131 of 160 |
| 250 | 0.0 (0.0-0.0), 0 of 16 | 0.0 (0.0 to 0.0) | 0.6 (0.4 to 1.2) | 3.0 (1.5 to 5.0) | 13.0 (0.0-42.0), 158 of 160 |
| 300 | 0.0 (0.0-0.0), 0 of 16 | 0.0 (0.0 to 0.1) | 2.1 (1.4 to 4.0) | 8.5 (4.6 to 12.0) | 22.5 (0.1-56.0), 160 of 160 |
| 350 | 0.8 (0.0-7.3), 3 of 16 | 0.4 (0.2 to 0.5) | 5.2 (3.6 to 9.4) | 15.7 (9.0 to 21.1) | 32.9 (5.3-71.2), 160 of 160 |
| 400 | 3.4 (0.0-34.9), 3 of 16 | 1.5 (1.2 to 2.0) | 10.2 (7.9 to 15.6) | 24.2 (15.8 to 29.5) | 41.5 (10.5-77.7), 160 of 160 |
| 500 | 8.6 (0.0-36.6), 12 of 16 | 8.7 (7.3 to 10.5) | 26.2 (23.2 to 32.2) | 43.2 (34.8 to 47.3) | 58.1 (18.2-96.5), 160 of 160 |
| 600 | 22.8 (0.0-78.1), 15 of 16 | 20.7 (18.1 to 23.8) | 42.4 (39.4 to 48.0) | 58.4 (51.8 to 61.4) | 70.2 (41.7-97.7), 160 of 160 |

By the order (item 2 above), these entries are fixed whatever the estimate says: RUNs A and B count
0 draws with necrosis at 100 and 200 um, and at most 3 at 250 um; RUN A counts at least 4 draws at
500 um and at least 17 at 600 um. RUN E counts 0 draws at 100 um, because no scored cell is then
farther than 73 um from an open vessel and one vessel alone supplies 87.9 um
(refs/aps_notes.md:623).

## 3. The other lines

Given as firm:

- RUNs A and B: `PASS  with no vessel blocked there is no necrosis` and
  `with every vessel open, 0.0% of the tissue is hypoxic (below 7.0 mmHg)`. Both are so at 140 um.
- RUNs C and D: `with no vessel blocked, 0.0% of the scored tissue is necrotic already (below
  0.7 mmHg)`. It is so at 140 um.
- RUNs C, D and E: `necrosis in the territory of an open vessel: in 0 of the 1233 distinct sets`.
  The territory of an open vessel ends 45, 58 and 69 um from it at 78, 100 and 120 um, inside the
  87.9 um that one vessel supplies alone.
- RUNs A and B: `PASS  necrosis appears only in the territory of a blocked vessel, never in that
  of an open one` and `PASS  a blocked vessel whose six neighbours are all open never causes
  necrosis at this spacing`.
- `7 of 7 checks passed` in RUNs A and B, `4 of 4 checks passed` in RUNs C, D and E.

Given as likely, from the distances in the array and the saved tables of blocked neighbours:

- RUNs C and D: `with every vessel open, 0.0% of the tissue is hypoxic (below 7.0 mmHg)`. At
  140 um the line reads 9.3%, and the farthest a cell can be from a vessel there is 81 um. At
  120 um it is 69 um and at 100 um 58 um.
- The line under the table of blocked neighbours, `no necrosis in any case with fewer than ...
  blocked neighbours`: 6 in RUN A (5 would not surprise), 5 in RUN B (or 4), 2 in RUN C (or 3),
  1 in RUN D (or the line `at this spacing even a blocked vessel with six open neighbours loses
  tissue`), and 4 in RUN E as with 16 draws. The saved lines read 6 at 78 um and 4 at 140 um with
  the default values, 4 at 78 um and the six-open-neighbours line at 140 um with the rat-tumour
  values.

Nothing is said about the column "tissue hypoxic". It leaves out necrotic tissue, so it can fall
where necrosis rises.

## 4. Said before the runs, so that the result cannot be re-read afterwards

1. **How the sizes were arrived at.** `refs/array_fill_working/estimate.jl` rebuilds the 1233 sets
   of blocked vessels outside the model and puts one length in place of the oxygen solve: a cell is
   counted necrotic when it lies farther than that length from every open vessel. For each saved
   output and each row, the length is the one that reproduces the saved mean (section 2 of
   `estimate.out`). For a row of RUNs A to D the estimate uses the length on the straight line
   between the lengths at 78 and at 140 um, and the range runs from the length at 78 um to the
   length at 140 um. No second oxygen solver was run this time, unlike for
   refs/array_78um_prediction.md.
2. **The test of the procedure.** The rows at 140 um were estimated the same way from the lengths at
   78 and at 180 um (section 3 of `estimate.out`). Every saved mean fell inside its range. The
   largest difference between estimate and saved mean was 4.0 points and the mean difference 1.5.
   In the rows with the most necrosis the estimate was the lower of the two, by 2 to 4 points. The
   lengths fall faster from 78 to 140 um than from 140 to 180 um, so a straight line gives too
   long a length between them. The same is to be expected here: the upper half of a range is the
   likelier half.
3. **RUN E.** Its lengths are the ones fitted on the saved 16 draws, where one or two draws carry
   most of each mean (at 400 um, one draw of 34.9% is two thirds of the mean of 3.4%). The range is
   the estimate at lengths 4 um shorter and longer. That is four times the largest change found at
   140 um between a fit on 16 draws and a fit on 160 (1.0 um), and it is a judgement.
4. **The edge.** As at 78 um (refs/array_78um_prediction.md, section 4, item 3), the sets with the
   most necrosis block most of the two buffer rings too, and the mirror at the edge of the tissue
   then pushes necrosis up. The rows for 500 and 600 um carry that in all five runs.
5. **Time is not part of the prediction.** On the four-core machine where the earlier runs were
   timed, one thread each, about 30 minutes for RUNs A and C, 40 for RUNs B and D and 20 for RUN E,
   scaled from the saved runs with 160 draws at 78 um (17 minutes) and at 140 um (59 minutes).
6. **Keep the first output.** A second run replaces the files without warning, and `results/` is
   not tracked by git.

## 5. What the result may be used for

If items 1 to 3 hold: two more columns of the lookup table, at 2.5% and 3.6% blood volume, under
both sets of oxygen values, and the 6.0% column of the rat-tumour values on 160 draws. Between
1.9% and 6.0% the table then rests on runs, not on a line drawn across the gap.

A column by itself is not a prediction for a tumour. The array is a regular lattice of vessels
20 um wide with no flow, so a clot does not change the shear rate of its neighbours, and neither
set of oxygen values is human (refs/array_78um_prediction.md, section 5). What reading the table
for a scan assumes is to be written down before that is done.

If they miss: the output is reported as it is, and the reasoning above is wrong at the place the
miss names.
