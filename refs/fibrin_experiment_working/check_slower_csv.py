"""
The csv files of the two fibrin runs, read after the run with `slower=10`.

    python3 -I -B refs/fibrin_experiment_working/check_slower_csv.py
    python3 -I -B refs/fibrin_experiment_working/check_slower_csv.py FIRST_CSV SLOWER_CSV

With no arguments it reads the copies kept in runs/ beside this file; with two, those two csv
files in their place (for the files in results/ on the machine that made the runs). A csv file
has the figures of each run in full, where the report prints two to four digits. This file says:

  A. whether each csv file is the run of its report (every printed figure is the csv's, rounded);
  B. how nearly the eight rows of the slower run are the first run's rows one release lower,
     in full figures;
  C. what the four rows have that the slower run adds (the lowest release);
  D. how far every run with no gel was from a gel;
  E. how the separate estimate of the fibrin at the wall (wall_fibrin_estimate.py) did against
     the model's own figure. No mark was set on that before the run;
  F. the two runs side by side, in the counts their own reports print.

It shares no code with the Julia script. It reads a report's rows with check_fibrin_run.py and
takes the estimate from the functions of wall_fibrin_estimate.py, which is not changed: that
file is read without its last line, which would run its main().
"""
import csv
import importlib.util
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("tally", os.path.join(HERE, "check_fibrin_run.py"))
tally = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tally)

SHEARS = tally.SHEARS
RELEASES = tally.RELEASES
# csv column, the report's name for it in check_fibrin_run.py, half a step of the report's last printed digit
PRINTED = [("first_gel_s", "first_gel", 0.05), ("gel_release_wall_stretch_um", "g_stretch", 0.05),
           ("gel_release_wall_stretch_and_after_um", "g", 0.05), ("gel_opposite_wall_stretch_and_after_um", "opposite", 0.05),
           ("flow_blocked_s", "blocked_s", 0.05), ("flow_at_end_percent_of_start", "flow_end", 0.05),
           ("narrowest_opening_um", "opening", 0.05), ("narrowest_at_um", "opening_at", 0.5)]
# the figures that a tenth of the rate at one release must share with the full rate at a tenth of that release
FULL = ["first_gel_s", "gel_release_wall_stretch_um", "gel_release_wall_stretch_and_after_um", "gel_release_wall_anywhere_um",
        "gel_opposite_wall_stretch_and_after_um", "gel_opposite_wall_anywhere_um", "flow_blocked_s", "flow_at_end_percent_of_start",
        "narrowest_opening_um", "narrowest_at_um", "run_ended_s", "wall_fibrin_percent_of_fibrinogen"]
GEL_COLUMNS = ["gel_release_wall_stretch_um", "gel_release_wall_stretch_and_after_um", "gel_release_wall_anywhere_um",
               "gel_opposite_wall_stretch_and_after_um", "gel_opposite_wall_anywhere_um"]
WALL = "wall_fibrin_percent_of_fibrinogen"
THROMBIN = "thrombin_at_wall_no_gel_nM"


def read_csv(path):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 12, (path, len(rows))
    out = {(float(r["shear_per_s"]), r["release_nmol_per_um2_s"]): r for r in rows}
    assert sorted(out) == sorted((s, f) for s in SHEARS for f in RELEASES), path
    return out


def num(text):
    return float(text)          # "NaN" reads as nan


def same_number(a, b):
    return (math.isnan(a) and math.isnan(b)) or a == b


def estimate_functions(path):
    """The names of wall_fibrin_estimate.py, without running its main()."""
    src = open(path).read().rstrip()
    assert src.endswith("\nmain()"), "wall_fibrin_estimate.py no longer ends with a call of main()"
    names = {"__name__": "wall_fibrin_estimate"}
    exec(compile(src[:-len("main()")], path, "exec"), names)
    return names


def written_estimate(path):
    """The figures the estimate's output gave for the csv column before the run: (three, four)."""
    lines = open(path).read().split("\n")

    def after(start):
        hits = [l.split(":", 1)[1] for l in lines if l.startswith(start)]
        assert hits and all(h == hits[0] for h in hits), start
        return [t.strip() for t in hits[0].split(",")]

    three = after("  first run, release 1e-13, at 25, 50, 100 1/s")
    four = after("  run with slower=10, release 1e-13, at 10, 25, 50, 100 1/s")
    assert len(three) == 3 and len(four) == 4
    return three, four


def main():
    runs = os.path.join(HERE, "runs")
    first_csv = sys.argv[1] if len(sys.argv) > 2 else os.path.join(runs, "fibrin_experiment.csv")
    slow_csv = sys.argv[2] if len(sys.argv) > 2 else os.path.join(runs, "fibrin_experiment_slower10.csv")
    first, slow = read_csv(first_csv), read_csv(slow_csv)
    first_text = open(os.path.join(runs, "fibrin_experiment.txt")).read()
    slow_text = open(os.path.join(runs, "fibrin_experiment_slower10.txt")).read()
    est = estimate_functions(os.path.join(HERE, "wall_fibrin_estimate.py"))
    gel_share = 100 * est["THETA"]          # a gel starts at this share of the fibrinogen, %
    keys = [(s, f) for s in SHEARS for f in RELEASES]
    bad = 0
    print("The csv files of the two fibrin runs, read after the run with slower=10")
    print()

    print("A. Each csv file is the run of its report")
    pat = r"shear 10.0: ([\d.]+)   shear 25.0: ([\d.]+)   shear 50.0: ([\d.]+)   shear 100.0: ([\d.]+)"
    for name, table, text in (("the first run", first, first_text), ("the run with slower=10", slow, slow_text)):
        rows = tally.report_rows(text)
        ok = 0
        for k in keys:
            c, r = table[k], rows[k]
            fits = c["model_reads_as"] == r["reads_as"] and c["experiment"] == r["experiment"]
            for col, field, half in PRINTED:
                x, y = num(c[col]), r.get(field, math.nan)
                fits = fits and (math.isnan(x) == math.isnan(y)) and (math.isnan(x) or abs(x - y) <= half + 1e-9)
            ok += fits
        thr = [float(t) for t in tally.find(text, pat)]
        thr_ok = sum(abs(num(table[(s, RELEASES[0])][THROMBIN]) - t) <= 0.05 + 1e-9 for s, t in zip(SHEARS, thr))
        print(f"  {name}: rows whose reading is the report's and whose figures round to the report's eight: {ok} of 12;"
              f" thrombin alone at the lowest release rounds to the report's: {thr_ok} of 4")
        bad += ok != 12 or thr_ok != 4
    print()

    print("B. The eight rows in full figures: the slower run against the first run one release lower")
    print()
    print("| Wall shear rate, 1/s | Release | First run's row at | Of 12 figures, the same to the last digit | Largest difference in the others |")
    print("|---|---|---|---|---|")
    exact = total = 0
    worst = (0.0, "")
    readings = ends = 0
    for s in SHEARS:
        for j in (1, 2):
            a, b = first[(s, RELEASES[j - 1])], slow[(s, RELEASES[j])]
            same, row_worst = 0, (0.0, "")
            for col in FULL:
                x, y = num(a[col]), num(b[col])
                if same_number(x, y):
                    same += 1
                else:
                    rel = math.inf if math.isnan(x) or math.isnan(y) else abs(x - y) / max(abs(x), abs(y))
                    row_worst = max(row_worst, (rel, col))
            exact += same
            total += len(FULL)
            worst = max(worst, row_worst)
            readings += a["model_reads_as"] == b["model_reads_as"]
            ends += a["reaches_end_of_computed_channel"] == b["reaches_end_of_computed_channel"]
            other = "none differ" if same == len(FULL) else f"{row_worst[0]:.1e} of the figure, in `{row_worst[1]}`"
            print(f"| {s:g} | {RELEASES[j]} | {RELEASES[j - 1]} | {same} | {other} |")
    print()
    print(f"  figures the same to the last digit of the csv: {exact} of {total}")
    print(f"  largest difference in the others: {worst[0]:.1e} of the figure" + (f", in `{worst[1]}`" if worst[1] else ""))
    print(f"  the same reading: {readings} of 8; the same mark for reaching the end of the computed channel: {ends} of 8")
    bad += readings != 8 or not worst[0] < 1e-9
    thr_same = sum(first[k][THROMBIN] == slow[k][THROMBIN] for k in keys)
    ratio = max(abs(num(slow[(s, RELEASES[j])][THROMBIN]) / num(slow[(s, RELEASES[0])][THROMBIN]) / 10 ** j - 1) for s in SHEARS for j in (1, 2))
    print(f"  thrombin alone, which the rate of fibrin formation does not touch: the same as the first run's at the same release, to the last digit, at {thr_same} of 12")
    print(f"  and in proportion to the release: within {ratio:.0e} of ten and a hundred times the lowest release's")
    bad += thr_same != 12
    print()

    print("C. The four rows the slower run adds: the lowest release")
    print()
    print("| Wall shear rate, 1/s | Reads as | Gel cells, either wall, anywhere | Flow at the end, % of the start | Largest fibrin at the releasing wall, % of the fibrinogen | The same, % of what a gel needs |")
    print("|---|---|---|---|---|---|")
    for s in SHEARS:
        r = slow[(s, RELEASES[0])]
        gel = max(num(r[c]) for c in GEL_COLUMNS)
        print(f"| {s:g} | {r['model_reads_as']} | {'none' if gel == 0 else '%g um' % gel} | {num(r['flow_at_end_percent_of_start']):.1f} |"
              f" {num(r[WALL]):.2f} | {100 * num(r[WALL]) / gel_share:.0f} |")
        bad += s != SHEARS[0] and (r["model_reads_as"] != "no gel" or gel != 0)
    print()
    print(f"  a gel starts where the fibrin in a cell at a wall reaches {gel_share:.0f}% of the fibrinogen")
    print()

    print("D. Every run with no gel: how far from a gel (the column means this only in runs with no gel)")
    print()
    print("| Run | Wall shear rate, 1/s | Release | Largest fibrin at the releasing wall, % of the fibrinogen | % of what a gel needs | Marked by the script as reaching the end of the computed channel |")
    print("|---|---|---|---|---|---|")
    nearest = {}
    for name, table in (("first", first), ("slower=10", slow)):
        for f in RELEASES:
            for s in SHEARS:
                r = table[(s, f)]
                if r["model_reads_as"] != "no gel":
                    continue
                share = 100 * num(r[WALL]) / gel_share
                nearest[name] = max(nearest.get(name, (0.0, "")), (share, f"{s:g} 1/s at {f}"))
                print(f"| {name} | {s:g} | {f} | {num(r[WALL]):.2f} | {share:.1f} | {'yes' if r['reaches_end_of_computed_channel'] == 'true' else 'no'} |")
    print()
    for name, label in (("first", "the first run"), ("slower=10", "the run with slower=10")):
        print(f"  nearest to a gel in {label}: {nearest[name][1]}, at {nearest[name][0]:.1f}% of what a gel needs")
    print()

    print("E. The separate estimate against the model's own figure (no mark was set on this before the run)")
    three, four = written_estimate(os.path.join(HERE, "wall_fibrin_estimate.txt"))
    march, f0, kcat = est["march"], est["F0"], est["KCAT"]
    cases = [("first", s, RELEASES[0], w, first, 1e-13) for s, w in zip(SHEARS[1:], three)]
    cases += [("slower=10", s, RELEASES[0], w, slow, 1e-14) for s, w in zip(SHEARS, four)]   # as the estimate has it: the full rate at 1e-14
    print()
    print("| Run | Wall shear rate, 1/s | Release | Estimate, as written before the run | The same calculation, more digits | Where along the wall the estimate has it, um | The model, from the csv | Estimate against the model |")
    print("|---|---|---|---|---|---|---|---|")
    as_written = step_away = at_end = 0
    far = 0.0
    for name, s, f, w, table, flux in cases:
        model = num(table[(s, f)][WALL])
        xs, _, bp, _ = march(s, flux, kcat, 200, 0.5)
        fine = 100 * bp.max() / f0
        place = xs[int(bp.argmax())]
        at_end += place == est["X_END"]
        assert "%.1f" % fine == w, (name, s, fine, w)        # the calculation is the one that was written down
        as_written += "%.1f" % model == w
        step_away += abs(round(model, 1) - float(w)) <= 0.1 + 1e-9
        far = max(far, abs(fine / model - 1))
        print(f"| {name} | {s:g} | {f} | {w} | {fine:.3f} | {place:g} | {model:.3f} | {100 * (fine / model - 1):+.2f}% |")
    print()
    print(f"  the model's figure, rounded to the one decimal the estimate was written with, is the estimate's: {as_written} of 7;"
          f" the same or one step of that digit away: {step_away} of 7")
    print(f"  with more digits the estimate is within {100 * far:.2f}% of the model at all seven")
    print(f"  in the estimate the fibrin at the wall is largest at the end of the computed channel, {est['X_END']:g} um from the start of the release stretch, at: {at_end} of 7")
    print()
    print("F. The two runs side by side, in the counts their own reports print")

    def counts(text):
        f = tally.find
        gels = f(text, r"the model has a thick gel or a blocked channel at (\d+) of those (\d+)")
        others = f(text, r"the model has no gel or a thin one at (\d+) of those (\d+)")
        verdict = f(text, r"agrees in part\): (DOES NOT AGREE|AGREES IN PART|AGREES)\n")[0]
        same = f(text, r"the same at (\d+) of (\d+): (HOLDS IN PART|HOLDS|DOES NOT HOLD)")
        at25 = f(text, r"at 25\.0 1/s the experiment blocked within 120 to 180 s; the model blocked at ([\d.]+) s")[0]
        lower = f(text, r"the model was blocked at (\d+) of (\d+) conditions")
        trend = f(text, r"together (\d+) of (\d+)")
        return [f"{gels[0]} of {gels[1]}", f"{others[0]} of {others[1]}", verdict.lower(), f"{same[0]} of {same[1]}: {same[2].lower()}",
                f"{at25} s", f"{lower[0]} of {lower[1]}", f"{trend[0]} of {trend[1]}"]

    labels = ["Thick gel or blocked, where the experiment had a gel", "No gel or a thin one, where the experiment had a film or a mat",
              "Question 1, by the marks of the first rule", "Blocked or open at the highest release as in the experiment",
              "Blocked at 25 1/s and the highest release after (the experiment: 2 to 3 minutes)",
              "Blocked at the two lower releases, where the paper reports no blocked channel", "The trend, neighbouring pairs that hold"]
    one, two = counts(first_text), counts(slow_text)
    print()
    print("| | The model as it is built: the test | Fibrin forming ten times more slowly: the calibration |")
    print("|---|---|---|")
    for label, x, y in zip(labels, one, two):
        print(f"| {label} | {x} | {y} |")
    print()
    print("No figure of the two reports is contradicted by the csv files." if not bad else "A CSV FILE DOES NOT FIT ITS REPORT, OR THE EIGHT ROWS DIFFER: see above.")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
