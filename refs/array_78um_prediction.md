# The vessel array at 78 um: what is expected, written before the run

This note was committed before either run below was made, and was written without any output of
`scripts/rule_in_array.jl` at 78 um. The first output of each run is to be reported whatever it
says (CLAUDE.md).

## The two runs

    RUN 1   julia --project=. scripts/rule_in_array.jl 78 0.7 160
            default oxygen values; writes results/step3_array_78_cv0.7_n160.txt
    RUN 2   julia --project=. scripts/rule_in_array.jl 78 0.7 16 measured
            oxygen values measured in a rat carcinoma; writes results/step3_array_78_cv0.7_measured.txt

**Why 78 um.** The array has been run at 140, 180, 220 and 240 um. According to PubMed, Yoshii and
Sugiyama (Cancer Res 1988; 48: 2938-41, PMID 3359450, https://pubmed.ncbi.nlm.nih.gov/3359450/)
measured a mean intercapillary distance of 77.8 +/- 15.9 um in the proliferating area of gliomas of
all grades (22 patients) and 123 +/- 4.2 um in normal white matter (7 patients). That is taken from
the abstract; the paper has not been read. It is a spacing for proliferating tumour, not for tissue
beside necrosis, and not for glioblastoma alone.

**What changes and what does not.** Below 160 um the script uses four rings, 61 vessels (line 60),
so the array is the one used at 140 um. The shear rates come from one seeded generator that takes
61 values per draw whatever the array (lines 108-113), and the thresholds do not see the spacing.
The same vessels are therefore blocked, set for set, as in the saved 140 um run with the same number
of draws. Only the distance between the vessels changes. RUN 1 is read against
`expected/step3_array_140_cv0.7_n160.txt`, RUN 2 against `expected/step3_array_140_cv0.7_measured.txt`.

## The five lines that decide it

| | run | line of the output | saved at 140 um | expected at 78 um |
|---|---|---|---|---|
| a | 1 | row for a TF length of 350 um: tissue necrotic, draws with any necrosis | 1.4 (0.0-24.1), 46 of 160 | 0.0 (0.0-0.0), 0 of 160 |
| b | 1 | with 9 or 10 of the 19 scored vessels blocked (177 sets): tissue necrotic | 0.6% (0.0-12.0) | 0.0% (0.0-0.0) |
| c | 1 | no necrosis in any case with fewer than ... blocked neighbours | 4 | 6 |
| d | 2 | rows for 200 and 250 um: tissue necrotic, draws with any necrosis | 4.5 and 12.5, 12 and 15 of 16 | 0.0 (0.0-0.0), 0 of 16, in both |
| e | 2 | the line after the neighbour table | even a blocked vessel with six open neighbours loses tissue | no necrosis in any case with fewer than 4 blocked neighbours |

Anything else in any of the five is a miss. (For e, "fewer than 5" would also stand: it is given
about one chance in six.) A row can print `0.0 (0.0-0.0)` and still count draws with necrosis,
because up to 11 necrotic cells round to 0.0%; the column "draws with any necrosis" is the one to read.

## 1. Must be identical to the 140 um output

These come from the draws alone. A difference in any of them means the draws or the list of vessels
are not what the code says, and everything below falls with it.

RUN 1:
- `the 9760 shear rates drawn: mean 76.9 1/s, coefficient of variation 0.69, range 6.4 to 530.5 1/s`
- column "vessels blocked": 3.1 (0.0-15.8), 19.1 (0.0-42.1), 30.6 (10.5-57.9), 41.3 (15.8-73.7),
  50.9 (21.1-84.2), 58.0 (26.3-84.2), 70.7 (36.8-100.0), 79.4 (57.9-100.0)
- `distinct sets of blocked vessels produced by the rule: 1233`
- column "sets": 114, 105, 135, 145, 173, 176, 286, 99; and `(177 sets)` in the line below the table
- column "cases": 420, 970, 1696, 2225, 2427, 2047, 906

RUN 2:
- `the 976 shear rates drawn: mean 74.5 1/s, coefficient of variation 0.66, range 6.5 to 368.4 1/s`
- column "vessels blocked": 3.3 (0.0-10.5), 18.4 (0.0-36.8), 28.6 (10.5-57.9), 40.5 (15.8-73.7),
  50.7 (26.3-84.2), 57.9 (31.6-84.2), 68.8 (36.8-94.7), 79.3 (57.9-100.0)
- `distinct sets of blocked vessels produced by the rule: 127`
- column "sets": 15, 14, 14, 18, 12, 15, 26, 13; and `(17 sets)`
- column "cases": 47, 79, 166, 207, 224, 224, 109

## 2. RUN 1, default oxygen values

With every vessel open: `PASS  with no vessel blocked there is no necrosis` and
`with every vessel open, 0.0% of the tissue is hypoxic (below 7.0 mmHg)`.

| TF length, um | saved at 140 um: necrotic, draws, hypoxic | expected at 78 um | a miss if |
|---|---|---|---|
| 100 | 0.0 (0.0-0.0), 0 of 160, 0.0 | 0.0 (0.0-0.0), 0 of 160, hypoxic 0.0 | anything else |
| 200 | 0.0 (0.0-0.0), 0 of 160, 0.1 | the same | anything else |
| 250 | 0.0 (0.0-2.1), 3 of 160, 1.0 | the same | anything else |
| 300 | 0.2 (0.0-9.4), 13 of 160, 4.2 | the same | anything else |
| 350 | 1.4 (0.0-24.1), 46 of 160, 11.2 | the same | any draw with necrosis |
| 400 | 4.0 (0.0-44.9), 88 of 160, 18.5 | mean prints 0.0; 0 draws, 1 possible; hypoxic 0.0 to 0.4 | mean prints 0.1 or more, or 2 or more draws |
| 500 | 15.9 (0.0-77.1), 153 of 160, 31.1 | mean 0.0 to 0.4; 0 to 8 draws; largest draw at most 21; hypoxic 0.4 to 3.8 | mean above 0.4, or more than 8 draws |
| 600 | 31.7 (0.7-86.1), 160 of 160, 34.3 | mean 0.9 (0.4 to 1.8); 23 draws (13 to 37); largest draw 10 to 40; hypoxic 8 (5 to 13) | outside those ranges |

The zeros at 100 to 300 um are a bound, not an estimate: in no draw is a scored cell farther from an
open vessel than one vessel alone can supply (144.6 um, refs/step3_notes.md:119-121). The largest
distances are 73, 108, 135 and 144.3 um; the margin at 300 um is under 1 um. The zero at 350 um
rests on the two estimates described in section 4; the bound alone would allow up to 3 draws there.

Necrosis against the share of vessels blocked:
- rows "0 to 10" up to "50 to 60": `0.0 (0.0-0.0)` in all six
  (saved: 0.0, 0.0, 0.0 (0.0-0.4), 0.0 (0.0-2.9), 0.2 (0.0-10.0), 1.5 (0.0-16.2)).
  So no set with 11 or fewer of the 19 scored vessels blocked (57.9%) has any necrosis.
- "60 to 80": mean prints 0.0 or 0.1, largest at most 12 (saved 13.1 (0.0-43.7))
- "80 to 100": mean 0.7 to 2.6, largest 10 to 40 (saved 45.0 (8.3-86.1))

A blocked vessel's own territory:
- 0 to 5 blocked neighbours: `0.0 (0.0-0.0)` and 0 cases in all six rows
  (saved for 4 and 5: 1.5 (0.0-14.5) in 748 cases, 34.1 (0.0-51.8) in 1923 cases)
- 6 blocked neighbours: mean 1.4 to 6.1, necrosis in 45 to 120 of the 906 cases
  (saved 97.3 (13.5-100.0), all 906)
- `PASS  a blocked vessel whose six neighbours are all open never causes necrosis at this spacing`
- `7 of 7 checks passed`

The map line will read `map: draw 1 at a TF length of 350 um`, 13 of the inner 19 blocked, 0.0%
necrotic: with every draw at zero the script takes the first. Draw 1 is not a typical draw.

## 3. RUN 2, oxygen values measured in a rat carcinoma

With every vessel open: `with no vessel blocked, 0.0% of the scored tissue is necrotic already` and
`with every vessel open, 0.0% of the tissue is hypoxic (below 7.0 mmHg)` (saved at 140 um: 9.3%).

| TF length, um | saved at 140 um: necrotic, draws, hypoxic | expected at 78 um | a miss if |
|---|---|---|---|
| 100 | 0.0 (0.0-0.0), 0 of 16, 20.0 | 0.0 (0.0-0.0), 0 of 16, hypoxic 0.0 | anything else in the necrosis columns |
| 200 | 4.5 (0.0-13.6), 12 of 16, 47.7 | 0.0 (0.0-0.0), 0 of 16, hypoxic 0.0 to 0.5 | any draw with necrosis |
| 250 | 12.5 (0.0-35.0), 15 of 16, 51.7 | 0.0 (0.0-0.0), 0 of 16, hypoxic 0.2 to 2.5 | any draw with necrosis |
| 300 | 23.0 (0.1-56.0), 16 of 16, 51.5 | mean prints 0.0 or 0.1; 0 draws, up to 2 possible; hypoxic 4.5 to 11.5 | mean above 0.1, or more than 2 draws |
| 350 | 34.5 (8.2-71.2), 16 of 16, 46.5 | mean 0.2 to 1.8; 1 to 4 draws; largest 1 to 14; hypoxic 15 to 25 | outside those ranges |
| 400 | 42.7 (13.3-77.7), 16 of 16, 42.0 | mean 1.9 to 4.7; 2 to 5 draws; largest 23 to 40; hypoxic 20 to 33.5 | outside those ranges |
| 500 | 56.4 (18.2-88.0), 16 of 16, 33.0 | mean 5.5 to 11.3; 7 to 14 draws; largest 28 to 42; hypoxic 37 to 49 | outside those ranges |
| 600 | 70.0 (41.7-97.7), 16 of 16, 23.8 | mean 17 to 26.5; 12 to 16 draws; smallest 0.0 or 0.1; largest 75 to 83; hypoxic 43 to 52 | outside those ranges |

Only the zero at 100 um is a bound (largest distance to an open vessel 69 um, reach 87.9 um,
refs/aps_notes.md:623). The zeros at 200 and 250 um rest on the two estimates; the bound alone would
allow 2 and 9 draws.

Necrosis against the share of vessels blocked:
- rows "0 to 10" up to "40 to 50": `0.0 (0.0-0.0)` in all five (saved: 0.0, 1.8, 8.8, 15.7, 26.8).
  So no set with 9 or fewer of the 19 scored vessels blocked (47.4%) has any necrosis.
- "50 to 60": mean 0.0 to 1.5, largest at most 8 (saved 38.3 (26.9-48.8))
- "60 to 80": mean 2.8 to 7.8, largest 14 to 30 (saved 58.3 (40.8-69.6))
- "80 to 100": mean 27 to 37, largest 75 to 83 (saved 81.2 (71.2-97.7))
- with 9 or 10 of the 19 blocked (17 sets): mean 0.0 to 0.5, largest at most 8 (saved 33.1% (23.6-41.9))

A blocked vessel's own territory:
- 0 to 3 blocked neighbours: `0.0 (0.0-0.0)` and 0 cases (saved means 0.4, 27.5, 49.4, 67.3).
  Rows 0 and 1 are bounds; rows 2 and 3 rest on the estimates, row 3 with the least to spare.
- 4 blocked neighbours: mean prints 0.0 or 0.1; largest at most 3.2 by one estimate and at most 7.5
  by the other; necrosis in 3 to 22 of the 224 cases (saved 81.1 (75.8-85.0), all 224)
- 5 blocked neighbours: mean 4.5 to 15; largest at most 40.0; 74 to 164 of the 224 cases (saved 92.3)
- 6 blocked neighbours: mean 70 to 92; 98 to 109 of the 109 cases (saved 100.0 in every case)
- `necrosis in the territory of an open vessel: in 0 of the 127 distinct sets`
- `4 of 4 checks passed`

## 4. Said before the run, so that the result cannot be re-read afterwards

1. **How this was arrived at.** Three ways, kept apart. (i) Reading the script: the draws, the
   geometry and the condition of every check. (ii) Distances and a counting rule: the blocked sets
   were rebuilt outside the repository, the bound "no cell within one vessel's reach of an open
   vessel is necrotic" was applied, and the central values come from a one-length weighting rule
   fitted to the twelve saved outputs at 140 to 240 um, which lie outside 78 um. (iii) A second
   solver, written from the equations in `src/oxygen.jl` without using the repository's code: the
   same 2 um cells, Newton's method with a sparse factorisation in place of the repository's sweeps.
   At 140 um it reproduced an earlier single-draw run of the script, under both sets of oxygen
   values, to the five decimals printed. At 78 um it was run on about 670 sets of blocked vessels
   of its own, not on the script's draws. The ranges on the non-zero rows are the union of (ii) and
   (iii). They disagree most in RUN 1 at 500 um: (iii) puts the largest draw near 0.5%, (ii) near
   16%. So these runs are a test of the repository's solver, on the script's own draws, against two
   estimates of which one is a second code for the same equations. They are not a blind forecast.
2. **The checks cannot fail for a reason of science at 78 um.** Two do not see the spacing, three
   are forced by the distances, two are numerics. `7 of 7` and `4 of 4` will say nothing about
   whether the array is large enough.
3. **The edge.** The two buffer rings are 120 um thick at 78 um: 0.82 of the distance one vessel
   supplies with the default values. At 140 um they are 214 um, 1.48 of it. The edge of the tissue
   is a mirror, and at 140 um the mirror was found to push necrosis up
   (refs/step3_notes.md:337-343). By estimate (ii), which uses the script's own draws, every set
   that shows necrosis in RUN 1 has 45 or more of the 61 vessels blocked, so most of the buffer is
   blocked too and the blocked region reaches the edge. The non-zero entries of RUN 1 (500 and
   600 um, the rows "60 to 80" and "80 to 100", six blocked neighbours) are therefore not offered
   as results about tissue. The zeros at 100 to 300 um follow from open vessels inside the array
   alone, so they do not depend on what lies beyond the edge. What an endless array would give in
   the other rows was not estimated. In RUN 2 the buffer is 1.36 of one vessel's reach (87.9 um).
4. **The grid.** 2 um cells, as everywhere. At 78 um only, 628 cells (316 of them scored) lie
   exactly on the border between two territories, because half the spacing is 39 um and cell
   centres sit at odd micrometres. Which vessel owns them is settled by rounding, so a percentage
   can move in its last printed digit between two machines. No check can flip on it.
5. **Sixteen draws.** In RUN 2 one draw carries a quarter to two thirds of each non-zero mean. A
   mean just outside its range is weaker evidence than a wrong zero or a wrong summary line.
6. **Time is not part of the prediction.** About 17 minutes (13 to 21) for RUN 1 and 3 minutes
   (2.5 to 4.5) for RUN 2, one thread on an idle four-core Linux machine; about 0.3 and 0.4 of the
   same machine's 140 um runs with the same draws. A solve that does not converge stops after
   200,000 sweeps and prints `FAIL  every oxygen solve converged`.
7. **Keep the first output.** A second run replaces the files without warning, and `results/` is
   not tracked by git.

## 5. What the result may be used for

If section 1 and the zeros hold: in this model, at the vessel spacing reported for proliferating
human glioma, the blocked sets the rule produces cause no necrosis until more than 11 of the 19
scored vessels are blocked with the default oxygen values, or more than 9 of 19 with the rat values.
With half the vessels blocked the necrotic share is zero, where the same sets give 0.6% and 33.1%
at 140 um. A blocked vessel's territory survives if one of its six neighbours is open (default
values) or three are (rat values).

It may not be used as a prediction for a tumour, or as the explanation of any pathology finding.
The array has no flow, so a clot does not change the shear rate of its neighbours. It is a regular
lattice, and the measured spacing varies by 15.9 um around its mean. Neither set of oxygen values
is human. Nineteen vessels are scored. And "share of the 19 scored vessels blocked" is not the same
quantity as "share of vessels showing a thrombus in a resection".

If they miss: the output is reported as it is, and the reasoning above is wrong at the place the
miss names.
