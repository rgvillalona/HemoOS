# Working files for the poster figures

`scripts/poster_figures.jl` draws the figures for the CMBE poster from outputs that are already
saved. It computes nothing. This folder holds the check of what it draws.

| File | What it is |
| --- | --- |
| `check_figures.py` | Reads the SVG files back and sets every mark and every number drawn beside the saved tables, which it reads without any code of the script. Standard library only |

From the top of the repository:

    julia --project=. scripts/poster_figures.jl
    python3 -I -B refs/poster_working/check_figures.py .

The check ends `1511 of 1511 items as drawn`. The line of the layouts in the first figure is
drawn from the two runs of `scripts/rule_in_layout.jl` saved in `refs/layout_working/runs/`, and
the check reads their tables of cases and Part 1 of their reports as well. Before the third
figure was added (1 January 2027) the check ended `807 of 807`, and before those runs were saved
the line was left out and it ended `691 of 691`.

## The first figure: necrosis against the share of vessels clotted

`figures/poster_necrosis.svg` (default oxygen values), `poster_necrosis_rat.svg` (the values
measured in a rat carcinoma) and `poster_necrosis_both.svg` (the two side by side), from the
reports in `expected/`.

The check takes the scale of each plot from its own grid lines and tick marks, turns every point
into two numbers and sets them beside the tables in `expected/`. It also checks the value written
beside every line, the ringed points, the band and the dashed line for the clot counts, and the
sentence under the title.

With `forecast` after both commands, the line of the layouts is drawn from the forecast of the
second solver (`refs/layout_working/forecast/`), dashed, named a forecast on the figure itself and
written to files with `_forecast` in the name, whether or not a run is saved. That is the look
that was taken before the runs at where the line would lie. It is not a result and not for the
poster. The check then ends `579 of 579 items as drawn`: the second and the third figure are not
written or checked with `forecast`.

## The second figure: three distances

`figures/poster_distances.svg`. Three measures of how far tissue lies from its nearest vessel,
each in a plot of its own: the mean distance between vessels, and the shares of the area farther
than 80 um and farther than 120 um from a vessel. The rows are the 11 glioblastomas of Mayer et
al. 2012 (the box plot of their figure 5), the five regular arrays of the runs, and random
layouts of vessels without and with vessel-free gaps. At the right stands, for each row, in how
many of the three measures it lies inside the range drawn for the tumours, from the end of one
whisker to the end of the other.

| On the figure | Read from |
| --- | --- |
| The tumours: the box, its line, the whiskers, the two bands | `refs/tissue_side_by_side_working/read_figure5.txt` |
| The regular arrays | `refs/tissue_side_by_side_working/array_geometry.txt` |
| The spacings in the sentence under the title | `refs/tissue_side_by_side_working/figure5_match.txt` |
| Random layouts with vessel-free gaps | `refs/layout_working/layouts_julia.txt`, Part 1 |
| Random layouts without gaps | `refs/layout_working/no_discs.txt`: of its four tables the one whose distance between vessels is nearest the tumours' |

The check takes the scale of each plot from its tick marks and their numbers and sets the box
plot, the bands, every dot, every line from lowest to highest, every number written and every
"k of 3" beside those files. It also sets the tables of the layouts beside each other: the
layouts as `scripts/rule_in_layout.jl` builds them, as the second program builds them
(`layouts_python.txt`), as counts of cells (`forecast/geometry_2um.csv`) and, once a run is
saved, as Part 1 of its report.

What the figure may be used for is fixed in `refs/layout_prediction.md`. Its title is the first
item of the list in section 7 of that note, which the note allows once the two runs have held.
The figure itself needs no number of the runs: the layouts are fixed by the seed of the script,
and the tables read here were made before any run. What sections 5 and 7 say stands beside it,
and the figure says the first two on its face: the layouts were made to have the three
distances, the spread of the distance inside a tumour is not matched, and this is not a test
passed against tissue.

## The third figure: a lookup table for a digital twin

`figures/poster_lookup.svg`, added on 1 January 2027. It sets the saved runs of the first figure
out as a table: across, the blood volume of the tissue before any clot; down, the share of
vessels the rule clots; in each cell, the share of the scored tissue that is necrotic. There is
one table for each set of oxygen values. The five regular arrays stand in the order of their
blood volume, and the layouts with vessel-free gaps have a column of their own. The rows inside
the range of clotted vessels counted in glioblastoma are bracketed, and one cell is outlined and
read out in the sentence under the title.

No run was made for it and no number in a cell is new. The one thing worked out is the blood
volume of a column: the area of the vessels as a share of the slice, for vessels that run
straight through it. For a regular array with vessels of radius r that are s apart this is
pi r^2 / ((sqrt(3)/2) s^2), which is 0.63, 0.75, 1.1, 1.9 and 6.0% for the arrays 240, 220,
180, 140 and 78 um apart. For the layouts it is the number of vessels per mm^2 times the area
of one vessel, 2.3%.

| On the figure | Read from |
| --- | --- |
| The cells of the regular arrays, and the share that names each row | the reports in `expected/` (`step3_array_*.txt`) |
| The cells of the layouts | `refs/layout_working/runs/step3_layout_cases.csv` and `step3_layout_cases_measured.csv` |
| The blood volume of a regular array | the radius and the spacing in the second line of its report |
| The blood volume of the layouts | the vessels per mm^2 in `refs/layout_working/layouts_julia.txt` |
| The bracket | the counts of Prayson et al. 2009 as `refs/tissue_side_by_side.md` gives them |

The script works the blood volume of each array out a second way, from the distance between
vessels in `refs/tissue_side_by_side_working/array_geometry.txt`, and stops if the two differ by
more than 0.01 points. The check works it out a third way, from the vessels per mm^2 in Table 1
of `refs/tissue_side_by_side.md`, and for the layouts from the counts of vessels and of cells in
the tables of cases.

What the figure may be used for: to look up what the saved runs say for tissue with a given
blood volume and a given share of clotted vessels. That is what a twin would have to do for each
pixel of a perfusion scan. It is not a twin, and the figure says on its face that no patient
scan has been put through the table. What stands between the table and a scan:

- The blood volume is that of vessels 20 um wide that run straight through the slice. With wider
  vessels the same blood volume means fewer vessels, farther apart.
- A perfusion scan often gives blood volume relative to normal brain and not as an absolute
  share, and it shows only the vessels that carry blood: where vessels have clotted it shows
  less than the blood volume of the column.
- Blood volume alone does not fix the answer. The layouts with vessel-free gaps have 2.3% blood
  volume, and 2.3% (default values) or 17.1% (rat values) of their tissue is necrotic with every
  vessel open, where the regular array with 1.9% blood volume has none.
- The two sets of oxygen values give very different cells, and which is nearer a glioblastoma is
  not settled (`refs/layout_results.md`, section 8).
- As in every run the table is drawn from: a clot does not change the flow in other vessels,
  there are no platelets, and a vessel in which coagulation starts is treated as blocked.
- No regular array was run between 1.9 and 6.0% blood volume.

The title says that the same clots kill far more tissue where blood volume is low. The script
holds the title to the numbers and stops otherwise: in the regular arrays necrosis never rises
with blood volume in any row, and with half the vessels clotted the array with the least blood
has at least 30 points more necrosis than the one with the most (39.9 against 0.0% with the
default values, 76.5 against 0.8% with the rat values).

## What was checked when the script was written (30 December 2026)

- The colours of the first figure: one hue from light to dark for the five spacings (an ordered
  scale), checked as a ramp (lightness falls step by step, each step large enough to tell apart,
  the lightest still 2.06 to 1 against white), and a second hue for the layouts, checked pair by
  pair against each of the five for readers with the common colour-vision deficiencies. The
  orange is light against white (2.88 to 1), which is one reason every line is named beside the
  plot.
- The colours of the second figure: the same blues and the same orange, and a third hue (aqua)
  for the layouts without gaps. Aqua, orange and each of the five blues in turn were checked
  pair by pair: every pair can be told apart with the common colour-vision deficiencies. With
  the rare blue-yellow deficiency the aqua comes close to the two lightest blues, and the aqua is
  light against white (2.54 to 1). So no mark has to be told from another by its colour: every
  row is named at its left, and the two rows of random layouts carry their numbers.
- The check notices a wrong drawing. First figure: with one point moved by one pixel and one
  value changed by 0.1 in a copy, it reported exactly those two. Second figure: with one thing
  changed at a time in a copy, it reported that change each time and nothing else, 16 changes in
  all: a dot moved by 0.14 of a pixel (0.1 um), a number, a count, the name of a row, a colour,
  the edge of a band, the end of a line, each number in the sentences, and one value in each of
  three of the files read.
- The two tables of layouts were made again by their programs and came out the same to the last
  character: `scripts/rule_in_layout.jl default 12 layouts` against `layouts_julia.txt`, and
  `layout.py geometry 12 discs=0 draws=300` against the table for 300 draws in `no_discs.txt`.
- With stand-ins for the two runs in a copy of the repository (the forecast for the tables of
  cases, the layouts-only output above for Part 1 of the reports), the script drew the line of
  the layouts and the check passed (807 of 807). With one value of Part 1 changed in the
  stand-in, the check named Part 1.

## What was checked when the third figure was added (1 January 2027)

- The colours: one hue from light to dark for the necrotic share, the 13 steps of one ramp with
  the values between them filled in. Lightness falls at every step. The lightest cells are pale
  against white (1.31 to 1), so no value has to be read from a colour: every cell carries its
  number. A number is dark or white, whichever stands out more against its cell by the APCA
  measure of contrast; the lowest contrast of a number on its cell is 55 (the cell of 35.9%).
- The check notices a wrong drawing. With one thing changed at a time in a copy it reported that
  change each time and missed none, 28 changes in all. In the drawing: a number in a cell, the
  colour of a cell (also by three steps of one channel), a blood volume over a column, the words
  under it, the name of a row in each table, a TF length, the outline moved by one column, two
  numbers of the sentence that reads the example out, the end of the bracket, its numbers, four
  numbers of the notes, one piece of the scale, the colour of a number, a cell moved, a cell
  left out, and a cell and the blood volume of the column of the layouts. In the files read: a
  necrotic share, an expected share and the radius of the vessels in a report of `expected/`,
  the vessels per mm^2 in Table 1 of the tissue note, and a count of cells in a table of cases.
- With `forecast` the third figure is not written, and the check ends `579 of 579` as before.
