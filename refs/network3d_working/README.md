# Working material behind refs/network3d_prediction.md

Kept so that the prediction can be traced. None of this is part of HemoOS, no test runs it and
nothing in HemoOS reads it. Nobody but its writer has reviewed it.

The network files themselves are not here; the prediction says where they come from. Nothing in
this folder repeats their geometry: the files hold counts, shares and the script's reports.

- `check/n3d_check.py` is the check written apart from the script. It needs Python with numpy and
  does not load HemoOS.

      python3 -I n3d_check.py counts <network.dat> <out.json>
      python3 -I n3d_check.py oxygen <network.dat> <default|measured> <cell size, um> <out.json> <case>...

  A case is `open`, or `<w|f>:<abstract|width>:<TF length>:<both|alone>`: the flows as written or
  times the factor, which form of the rule, and with or without the vessels left without blood.
  `check/n3d_compare.py` sets its output beside the script's `.csv` and `_sets.csv`.
- `python/` holds what the check wrote: the counts for both networks (`counts_*.json`, and what it
  printed in `counts_*.txt`), its oxygen results on cells of 5 um (rat network) and 6 um (FaDu),
  and `compare.txt`, the comparison with the script's trials on the same cells.
- `trials/` holds the reports and tables that `scripts/rule_in_network3d.jl` wrote in the trials on
  coarser cells, as they were written. The `_vessels.csv` of each is left out. The names carry the
  cell size, and `_quick` marks the short form of the run (three TF lengths, the flows as written
  only). A report that ends `8 of 9 checks passed` failed the single-vessel check, which coarse
  cells are meant to fail.
- `grid2um/` holds what was seen on cells of 2 um before the runs: the first three parts of the
  report for each of the four runs, from trials stopped before any oxygen was solved for the
  network, and `spot_check_R2.txt`, the three sets of RUN R2 that an earlier state of the script
  solved before it was stopped. That earlier state printed one column fewer.
- `stopping_rule/` holds the trial with the stopping rule a hundred times tighter (FaDu, rat
  values, cells of 4 um). Its twin with the script's own rule is in `trials/`.
- `check/n3d_note.py` builds the prediction from `check/n3d_note_text.md` and the folders above,
  so that no table in it is typed by hand. From this folder:

      python3 -I check/n3d_note.py trials python grid2um <out.md>

The trial with Windows line endings is not kept: it was made on copies of the two network files
with every line ending changed, and it wrote the same files as the trial on the files as fetched.
