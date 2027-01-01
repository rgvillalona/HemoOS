"""Sets the two readings of the two papers side by side, and the list that is counted beside both.

    python3 -I -B refs/rule_experiments_working/compare_readings.py

reading_1_by_eye.csv             the pages and the enlarged figures, looked at
reading_2_pixels_and_text.csv    marker and bar positions measured from the pixels of the figures; text and tables from the extracted text
conditions.csv                   the list that score.py counts: the sizes and shear rates that the authors name, or the nearest round value

Standard library only.
"""
import csv, os, re

here = os.path.dirname(os.path.abspath(__file__))
load = lambda name: {r["id"]: r for r in csv.DictReader(open(os.path.join(here, name), newline=""))}
one, two, cond = load("reading_1_by_eye.csv"), load("reading_2_pixels_and_text.csv"), load("conditions.csv")
print(f"conditions: {len(one)} in reading 1, {len(two)} in reading 2, {len(cond)} in the list that is counted")
print(f"in one list and not in another: {sorted(set(one) ^ set(two) | set(one) ^ set(cond)) or 'none'}")
diff_class = diff_runs = 0
worst_L = worst_g = 0.0
for i in sorted(one):
    a, b, c = one[i], two[i], cond[i]
    L1, L2, L3 = float(a["L_um"]), float(b["L_um"]), float(c["L_um"])
    g1, g2, g3 = float(a["shear_per_s"]), float(b["shear_per_s"]), float(c["shear_per_s"])
    dL = max(abs(L1 - L2), abs(L2 - L3), abs(L1 - L3)) / L3
    dg = max(abs(g1 - g2), abs(g2 - g3), abs(g1 - g3)) / g3
    worst_L, worst_g = max(worst_L, dL), max(worst_g, dg)
    same_class = a["outcome"] == b["outcome"] == c["outcome"]
    same_runs = a["started_of_runs"] == b["started_of_runs"]
    same_rest = all(a[k] == b[k] == c[k] for k in ("part", "fluid", "surface", "sign")) and a["tf"] == b["tf"] \
        and (c["part"] == "A" or float(a["tf"]) == float(c["tf_per_um2"]))
    diff_class += not same_class
    diff_runs += not same_runs
    flag = "" if same_class and same_runs and same_rest and dL <= 0.12 and dg <= 0.03 else "   <-- DIFFERENT"
    times = lambda r: ", ".join(re.findall(r"\d+", r["time_s"])) or "-"
    print(f"{i}  {c['fluid'][:12]:12} {c['surface']:9} {c['sign']:10} L {L1:6g} / {L2:6g} / {L3:6g}   shear {g1:6g} / {g2:6g} / {g3:6g}   "
          f"{a['outcome']:13} / {b['outcome']:13}  runs {a['started_of_runs']} / {b['started_of_runs']}   times, s: {times(a)} / {times(b)}{flag}")
print(f"classes that differ between the lists: {diff_class}; run counts that differ between the two readings: {diff_runs}")
print(f"largest difference in a size: {100 * worst_L:.0f}% ; in a shear rate: {100 * worst_g:.1f}%")
