# Sets a run of scripts/rule_in_layout.jl beside what was written down before it.
# Written and committed before the run, so that the reading cannot be chosen afterwards.
#
#   python3 -I -B check_runs.py <step3_layout_cases.csv of the run> <geometry.csv> <forecast cases.csv> [...]
#
# For the two runs of refs/layout_prediction.md, from this folder:
#   python3 -I -B check_runs.py <run>/step3_layout_cases.csv forecast/geometry_2um.csv forecast/default_*.csv
#   python3 -I -B check_runs.py <run>/step3_layout_cases_measured.csv forecast/geometry_2um.csv forecast/measured_*.csv
#
# Two kinds of item (refs/layout_prediction.md, sections 2 to 4):
#   exact     the twelve columns that need no oxygen, in every row: any difference is a miss
#   oxygen    percentages from the oxygen solve, against the second solver on cells twice the size:
#             a miss if they differ by more than the tolerance in points
import csv
import sys

T = ("tissue_within80", "tissue_80to120", "tissue_beyond120")
N = ("necrotic_within80", "necrotic_80to120", "necrotic_beyond120")
H = ("hypoxic_within80", "hypoxic_80to120", "hypoxic_beyond120")
A = ("added_within80", "added_80to120", "added_beyond120")
EXACT = ("vessels", "scored_vessels", "blocked", "blocked_scored", "scored_cells", "beyond80_of_open_cells",
         "beyond120_of_open_cells") + T
TOL = 0.5            # points: tissue necrotic, tissue hypoxic, added by clotting; each case and each mean
TOL_CLASS = 1.0      # points: the same shares within one distance class, every vessel open
TOL_WHERE = 2.5      # points: where the tissue killed by clotting lay, all layouts together
WHERE_FROM = 0.5     # ... judged only where the forecast has clotting kill at least this % of the tissue
NAMES = ("within 80 um", "80 to 120 um", "beyond 120 um")


def read(paths):
    rows = {}
    for path in paths:
        with open(path, newline="") as io:
            for r in csv.DictReader(io):
                rows[(int(r["layout"]), int(r["tf_length_um"]))] = {k: int(v) for k, v in r.items()}
    return rows


tot = lambda r, cols: sum(r[c] for c in cols)
pct = lambda a, b: 100.0 * a / max(b, 1)

if __name__ == "__main__":
    run, geo, fore = read(sys.argv[1:2]), read(sys.argv[2:3]), read(sys.argv[3:])
    keys = sorted(fore)
    layouts = sorted({k[0] for k in keys})
    lengths = sorted({k[1] for k in keys})
    items = 0
    misses = []

    def item(ok, text):
        global items
        items += 1
        if not ok:
            misses.append(text)

    print("rows: %d in the run, %d expected" % (len(run), len(keys)))
    item(sorted(run) == keys, "the run does not hold the expected cases")
    keys = [k for k in keys if k in run]

    # 1. exact
    diff = 0
    for k in keys:
        for c in EXACT:
            ok = run[k][c] == geo[k][c]
            item(ok, "layout %d, TF %d, %s: %d, expected %d" % (k[0], k[1], c, run[k][c], geo[k][c]))
            diff += not ok
    print("exact items (%d columns in %d rows): %d differ" % (len(EXACT), len(keys), diff))

    # 2. oxygen, case by case
    worst = {}
    for name, cols in (("tissue necrotic", N), ("tissue hypoxic", H), ("added by clotting", A)):
        for k in keys:
            a, b = pct(tot(run[k], cols), tot(run[k], T)), pct(tot(fore[k], cols), tot(fore[k], T))
            item(abs(a - b) <= TOL, "layout %d, TF %d, %s: %.2f%%, expected %.2f%%" % (k[0], k[1], name, a, b))
            if abs(a - b) > worst.get(name, (-1.0,))[0]:
                worst[name] = (abs(a - b), k, a, b)
    for name, (d, k, a, b) in worst.items():
        print("%-18s each case: largest difference %.2f points (layout %d, TF %d: %.2f against %.2f); allowed %.1f" % (name, d, k[0], k[1], a, b, TOL))

    # 3. oxygen, means over the layouts
    print("means over the layouts, run against expected (TF 0: every vessel open):")
    print("  TF     necrotic          hypoxic           added")
    for L in lengths:
        cells = []
        for name, cols in (("tissue necrotic", N), ("tissue hypoxic", H), ("added by clotting", A)):
            a = sum(pct(tot(run[(p, L)], cols), tot(run[(p, L)], T)) for p in layouts if (p, L) in run) / len(layouts)
            b = sum(pct(tot(fore[(p, L)], cols), tot(fore[(p, L)], T)) for p in layouts) / len(layouts)
            item(abs(a - b) <= TOL, "TF %d, mean %s: %.2f%%, expected %.2f%%" % (L, name, a, b))
            cells.append("%5.2f / %5.2f" % (a, b))
        print("  %-6d %s" % (L, "     ".join(cells)))

    # 4. every vessel open, by distance from a vessel, all layouts together
    print("every vessel open, % of the tissue in each distance class (all layouts together), run against expected:")
    for name, cols in (("necrotic", N), ("hypoxic", H)):
        cells = []
        for j in range(3):
            a = pct(sum(run[(p, 0)][cols[j]] for p in layouts if (p, 0) in run), sum(run[(p, 0)][T[j]] for p in layouts if (p, 0) in run))
            b = pct(sum(fore[(p, 0)][cols[j]] for p in layouts), sum(fore[(p, 0)][T[j]] for p in layouts))
            item(abs(a - b) <= TOL_CLASS, "every vessel open, %s %s: %.2f%%, expected %.2f%%" % (name, NAMES[j], a, b))
            cells.append("%s %.2f / %.2f" % (NAMES[j], a, b))
        print("  %-9s %s; allowed %.1f" % (name, "; ".join(cells), TOL_CLASS))

    # 5. where the tissue killed by clotting lay
    print("of the tissue killed by clotting, the share in each distance class (all layouts together), run against expected:")
    for L in lengths:
        if L == 0:
            continue
        ft = sum(tot(fore[(p, L)], A) for p in layouts)
        rt = sum(tot(run[(p, L)], A) for p in layouts if (p, L) in run)
        judged = pct(ft, sum(tot(fore[(p, L)], T) for p in layouts)) >= WHERE_FROM
        cells = []
        for j in range(3):
            a = pct(sum(run[(p, L)][A[j]] for p in layouts if (p, L) in run), rt)
            b = pct(sum(fore[(p, L)][A[j]] for p in layouts), ft)
            if judged:
                item(abs(a - b) <= TOL_WHERE, "TF %d, share of the added necrosis %s: %.2f%%, expected %.2f%%" % (L, NAMES[j], a, b))
            cells.append("%5.1f / %5.1f" % (a, b))
        print("  TF %-4d %s   %s" % (L, "   ".join(cells), "allowed %.1f" % TOL_WHERE if judged else "(not judged: too little added)"))

    print("")
    print("%d of %d items as expected" % (items - len(misses), items))
    for text in misses[:40]:
        print("  MISS  " + text)
    if len(misses) > 40:
        print("  ... and %d more" % (len(misses) - 40))
    sys.exit(0 if not misses else 1)
