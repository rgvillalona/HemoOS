# Working files for the poster figures

`scripts/poster_figures.jl` draws the figures for the CMBE poster from outputs that are already
saved. It computes nothing. This folder holds the check of what it draws.

| File | What it is |
| --- | --- |
| `check_figures.py` | Reads the three SVG files back: takes the scale of each plot from its own grid lines and tick marks, turns every point into two numbers and sets them beside the tables in `expected/`, which it reads without any code of the script. It also checks the value written beside every line, the ringed points, the band and the dashed line for the clot counts, and the sentence under the title. Standard library only |

From the top of the repository:

    julia --project=. scripts/poster_figures.jl
    python3 -I -B refs/poster_working/check_figures.py .

The check ends `465 of 465 items as drawn` while no run of `scripts/rule_in_layout.jl` is saved in
`refs/layout_working/runs/`. With the two runs saved, their line is drawn too, the check reads
their tables of cases as well, and the count rises.

With `forecast` after both commands, the line of the layouts is drawn from the forecast of the
second solver (`refs/layout_working/forecast/`), dashed, named a forecast on the figure itself and
written to files with `_forecast` in the name. That is a look ahead at where the line will lie. It
is not a result and not for the poster.

What was checked when the script was written (30 December 2026):

- The colours: one hue from light to dark for the five spacings (an ordered scale), checked as a
  ramp (lightness falls step by step, each step large enough to tell apart, the lightest still
  2.06 to 1 against white), and a second hue for the layouts, checked pair by pair against each
  of the five for readers with the common colour-vision deficiencies. The orange is light against
  white (2.88 to 1), which is one reason every line is named beside the plot.
- The check notices a wrong drawing: with one point moved by one pixel and one value changed by
  0.1 in a copy, it reported exactly those two.
- With the forecast standing in for the two runs in a copy of the repository, the script drew the
  line of the layouts and the check passed (579 of 579).
