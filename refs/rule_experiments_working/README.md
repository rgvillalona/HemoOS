# Working material for refs/rule_experiments_prediction.md and refs/rule_experiments_results.md

Kept so that the scoring can be traced and repeated. None of this is part of HemoOS: the package
does not read these files, and the Python here does not read the package. The Python needs the
standard library only. Run it from the root of the repository with `python3 -I -B`.

The two papers, their figures and the enlarged pieces of the figures are not here. They belong
to their publishers. What is here is the lists made from them, and the counts.

| File | What it is |
|---|---|
| `score.py` | The counting. Committed with the prediction, before either paper was opened, and not changed since. `python3 -I -B score.py selftest` runs it on made-up conditions. |
| `reading_1_by_eye.csv` | The first reading: every page and figure looked at as a picture. 67 conditions. |
| `reading_2_pixels_and_text.csv` | The second reading: the markers and bars measured from the pixels of the figures, the sentences taken from the text extracted from the files. The same 67 conditions. |
| `compare_readings.py`, `compare_readings_output.txt` | The two readings and the list that is counted, side by side. |
| `conditions.csv` | The list that is counted: the sizes and shear rates that the authors name, with the value as read in the `where` column. |
| `points.csv` | The two thresholds that the authors of the first paper state as a number. |
| `score_output.txt` | What `score.py conditions.csv points.csv` prints. |
| `second_way.py`, `second_way_output.txt` | Part 1: the same questions worked a second way, with no code shared with `score.py`. Part 2: readings that the prediction did not ask for, made after the look and marked as such. |
| `tables.py`, `tables_output.txt` | The tables of conditions of the results note, printed from the lists. |
| `check_results_note.py` | Says whether the saved outputs are what the programs print now, whether the tables stand in the note as printed, and whether each number of the note and of its section in `refs/cmbe_record.md` stands in the output that it is taken from. |

Both readings were made by one session, one after the other. They are two routes and not two
readers.
