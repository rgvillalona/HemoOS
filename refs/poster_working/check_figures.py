"""Check that the poster figures show the saved numbers.

    python3 -I -B refs/poster_working/check_figures.py . [forecast]

Run from the top of the repository after `julia --project=. scripts/poster_figures.jl [forecast]`.

This reads the three SVG files the script wrote, takes the scale of each plot from its own grid
lines and tick marks, turns every point drawn back into two numbers, and sets them beside the
tables in expected/ (and, for the layouts, beside the tables of cases), which it reads here without
any code of the script. It also checks the value written beside every line, the ringed points,
the band and the dashed line for the clot counts, and the sentence under the title.

Standard library only.
"""
import csv
import os
import re
import sys

BLUES = ["#84b9f3", "#519ced", "#257de0", "#1b64be", "#0e3d7e"]      # 78, 140, 180, 220, 240 um apart
SPACINGS = [78, 140, 180, 220, 240]
ORANGE = "#f47230"
DEFAULT = ["step3_array_78_cv0.7_n160.txt", "step3_array_140_cv0.7_n160.txt", "step3_array_n88.txt",
           "step3_array_220_cv0.7_n88.txt", "step3_array_240_cv0.7_n88.txt"]
RAT = ["step3_array_78_cv0.7_measured.txt", "step3_array_140_cv0.7_n160_measured.txt", "step3_array_n88_measured.txt",
       "step3_array_220_cv0.7_n88_measured.txt", "step3_array_240_cv0.7_n88_measured.txt"]
CLOTS = (1.1, 10.7, 42.9)                                             # lowest, mean, highest: refs/tissue_side_by_side.md
TOL = 0.03                                                            # the files give positions to a tenth of a pixel

results = []


def item(ok, what):
    results.append(bool(ok))
    if not ok:
        print("  MISS  " + what)


def report_table(path):
    """(spacing, [(tf, blocked mean, necrotic mean)], necrotic with no vessel blocked) from a report of rule_in_array.jl"""
    text = open(path, encoding="utf-8").read().split("\n")
    spacing = float(re.search(r"um, ([\d.]+) um apart", text[1]).group(1))
    if "PASS  with no vessel blocked there is no necrosis" in text:
        base = 0.0
    else:
        base = [float(re.match(r"with no vessel blocked, ([\d.]+)%", l).group(1)) for l in text if l.startswith("with no vessel blocked,")][0]
    start = [i for i, l in enumerate(text) if l.startswith("for each TF length")][0]
    rows = []
    for l in text[start + 3:]:
        if not l.startswith("  "):                                    # the rows of the table are set in by two blanks
            break
        cells = re.split(r"\s{2,}", l.strip())                       # the columns are two or more blanks apart
        rows.append((int(cells[0]), float(cells[3].split(" ")[0]), float(cells[4].split(" ")[0])))
    return spacing, rows, base


def layout_means(paths):
    """[(tf, blocked mean, necrotic mean)] over the layouts, from tables of cases (counts of cells)"""
    per = {}
    for path in paths:
        for row in csv.DictReader(open(path, encoding="utf-8")):
            tissue = sum(float(row[k]) for k in ("tissue_within80", "tissue_80to120", "tissue_beyond120"))
            dead = sum(float(row[k]) for k in ("necrotic_within80", "necrotic_80to120", "necrotic_beyond120"))
            per.setdefault(int(float(row["tf_length_um"])), []).append(
                (100.0 * float(row["blocked_scored"]) / float(row["scored_vessels"]), 100.0 * dead / tissue))
    return [(tf, sum(a for a, _ in v) / len(v), sum(b for _, b in v) / len(v)) for tf, v in sorted(per.items())]


def layout_report(path):
    """[(tf, blocked mean, necrotic mean)] as printed in Part 3 of a report of rule_in_layout.jl, to one decimal"""
    text = open(path, encoding="utf-8").read().split("\n")
    start = [i for i, l in enumerate(text) if l.startswith("Part 3.")][0]
    rows = []
    for l in text[start + 3:]:
        m = re.match(r"\s+\(with every vessel open: tissue necrotic ([\d.]+) ", l)
        if m:
            rows.insert(0, (0, 0.0, float(m.group(1))))
            break
        cells = re.split(r"\s{2,}", l.strip())
        rows.append((int(cells[0]), float(cells[3].split(" ")[0]), float(cells[4].split(" ")[0])))
    return rows


def attrs(tag):
    return dict(re.findall(r'([\w:-]+)="([^"]*)"', tag))


def panels(svg):
    """the panels of one file: scale, points by colour, rings, band, mean line, the values beside the plot"""
    out = []
    cur = None
    for line in svg.split("\n"):
        a = attrs(line)
        if line.startswith("<rect") and a.get("fill-opacity") == "0.05":
            cur = {"band": (float(a["x"]), float(a["x"]) + float(a["width"])), "grid": [], "ticks": [], "points": {}, "order": [],
                   "rings": [], "mean": None, "values": [], "names": [], "top": float(a["y"])}
            out.append(cur)
        elif cur is None:
            continue
        elif line.startswith("<line"):
            x1, y1, x2, y2 = (float(a[k]) for k in ("x1", "y1", "x2", "y2"))
            if "stroke-dasharray" in a:
                if x1 == x2:
                    cur["mean"] = x1
            elif y1 == y2 and a["stroke"] in ("#e7e7e7", "#c2c2c2"):
                cur["grid"].append(y1)
            elif x1 == x2 and a["stroke"] == "#c2c2c2":
                cur["ticks"].append(x1)
        elif line.startswith("<circle"):
            if a["fill"] == "none":
                if a["r"] == "8":
                    cur["rings"].append((float(a["cx"]), float(a["cy"])))
            else:
                if a["fill"] not in cur["points"]:
                    cur["points"][a["fill"]] = []
                    cur["order"].append(a["fill"])
                cur["points"][a["fill"]].append((float(a["cx"]), float(a["cy"])))
        elif line.startswith("<text"):
            words = re.search(r">([^<]*)</text>", line).group(1)
            if a.get("font-weight") == "bold" and a.get("text-anchor") == "end" and words.endswith("%"):
                cur["values"].append((float(a["y"]), float(words[:-1])))
            elif a.get("text-anchor") == "start" and a.get("fill") == "#191919" and a.get("font-size") == "16" and a.get("font-weight") == "normal":
                cur["names"].append((float(a["y"]), words))
    return out


def check_file(path, tables, layouts, both):
    name = os.path.basename(path)
    svg = open(path, encoding="utf-8").read()
    found = panels(svg)
    item(len(found) == len(tables), "%s: %d plots found, %d expected" % (name, len(found), len(tables)))
    for k, (p, table) in enumerate(zip(found, tables)):
        tag = "%s, plot %d" % (name, k + 1)
        grid = sorted(p["grid"], reverse=True)                        # 0, 20, ... 100 from the bottom
        ticks = sorted(p["ticks"])                                    # 0, 20, ... 80 from the left
        item(len(grid) == 6 and len(ticks) == 5, tag + ": six grid lines and five tick marks")
        ux = (ticks[-1] - ticks[0]) / 80.0
        uy = (grid[0] - grid[-1]) / 100.0
        to_x = lambda px: (px - ticks[0]) / ux
        to_y = lambda py: (grid[0] - py) / uy
        item(all(abs(to_y(g) - 20 * i) < TOL for i, g in enumerate(grid)), tag + ": the grid lines are evenly spaced, 20 apart")
        item(all(abs(to_x(t) - 20 * i) < TOL for i, t in enumerate(ticks)), tag + ": the tick marks are evenly spaced, 20 apart")
        item(abs(to_x(p["band"][0]) - CLOTS[0]) < TOL and abs(to_x(p["band"][1]) - CLOTS[2]) < TOL,
             tag + ": the band runs from %.1f to %.1f%%" % (CLOTS[0], CLOTS[2]))
        item(p["mean"] is not None and abs(to_x(p["mean"]) - CLOTS[1]) < TOL, tag + ": the dashed line stands at %.1f%%" % CLOTS[1])
        want = [(BLUES[i], "%d um" % SPACINGS[i], [(0, 0.0, base)] + rows) for i, (spacing, rows, base) in enumerate(table)]
        item(all(abs(spacing - SPACINGS[i]) < 1e-9 for i, (spacing, _, _) in enumerate(table)), tag + ": the five reports are for 78 to 240 um")
        if layouts[k] is not None:
            want.append((ORANGE, "layouts", layouts[k]))
        item(p["order"] == [w[0] for w in want], tag + ": the lines are drawn in the order 78 to 240 um%s" % (", then the layouts" if layouts[k] is not None else ""))
        halves = []
        for colour, label, rows in want:
            got = p["points"].get(colour, [])
            item(len(got) == len(rows), "%s, %s: %d points drawn, %d expected" % (tag, label, len(got), len(rows)))
            for (px, py), (tf, bx, ny) in zip(got, rows):
                item(abs(to_x(px) - bx) < TOL, "%s, %s, TF %d: drawn at %.2f%% clotted, the table has %.4g" % (tag, label, tf, to_x(px), bx))
                item(abs(to_y(py) - ny) < TOL, "%s, %s, TF %d: drawn at %.2f%% necrotic, the table has %.4g" % (tag, label, tf, to_y(py), ny))
                if tf == 350:
                    halves.append((px, py, ny))
        # the rings sit on the points at a TF length of 350 um, one for every line
        item(len(p["rings"]) == len(want), tag + ": one ring for every line")
        item(sorted(p["rings"]) == sorted((px, py) for px, py, _ in halves), tag + ": the rings are on the points at a TF length of 350 um")
        # beside the plot: from the top down, the values are those of the lines whose names stand beside them
        values = [v for _, v in sorted(p["values"])]
        item(len(values) == len(want), tag + ": one value beside the plot for every line")
        names = sorted(p["names"])
        first = {}
        for y, words in names:
            first.setdefault(words, y)
        for (colour, label, rows), (_, _, ny) in zip(want, halves):
            if label == "layouts":
                mine = [y for y, words in names if "layouts" in words or "glioblastoma" in words]
            else:
                mine = [y for y, words in names if words in (label.replace(" um", " \u00b5m"), label.replace(" um", " \u00b5m apart"))]
            item(len(mine) >= 1, "%s, %s: its name stands beside the plot" % (tag, label))
            if mine:
                near = min(p["values"], key=lambda v: abs(v[0] - (sum(mine) / len(mine))))
                item(abs(near[1] - round(ny + 1e-9, 1)) < 0.051, "%s, %s: the value beside its name is %.1f, the table gives %.1f" % (tag, label, near[1], ny))
    # the sentence under the title of a figure with one plot
    if not both:
        s = re.search(r"With half the vessels clotted \(ringed\), ([\d.]+)% of the tissue is necrotic where vessels are 140 \u00b5m apart and ([\d.]+)% at", svg)
        t = tables[0]
        want140 = [n for tf, _, n in t[1][1] if tf == 350][0]
        want240 = [n for tf, _, n in t[4][1] if tf == 350][0]
        item(s is not None and float(s.group(1)) == want140 and float(s.group(2)) == want240,
             "%s: the sentence under the title gives %.1f%% and %.1f%%" % (name, want140, want240))


def main():
    root = sys.argv[1]
    forecast = len(sys.argv) > 2 and sys.argv[2] == "forecast"
    exp = os.path.join(root, "expected")
    default = [report_table(os.path.join(exp, f)) for f in DEFAULT]
    rat = [report_table(os.path.join(exp, f)) for f in RAT]
    work = os.path.join(root, "refs", "layout_working")
    layouts = [None, None]                                            # default values, rat values
    for k, (tag, kind) in enumerate((("", "default"), ("_measured", "measured"))):
        run = os.path.join(work, "runs", "step3_layout_cases%s.csv" % tag)
        if forecast:
            cases = [os.path.join(work, "forecast", "%s_%s.csv" % (kind, part)) for part in ("1_3", "4_6", "7_9", "10_12")]
            printed = os.path.join(work, "forecast", "forecast_%s.txt" % kind)
            print("the layouts, %s values: from the forecast in refs/layout_working/forecast/ (not a run)" % kind)
        elif os.path.isfile(run):
            cases = [run]
            printed = os.path.join(work, "runs", "step3_layout%s.txt" % tag)
            print("the layouts, %s values: from the run saved in refs/layout_working/runs/" % kind)
        else:
            print("the layouts, %s values: no saved run, so no line of the layouts is expected" % kind)
            continue
        layouts[k] = layout_means(cases)
        # the means worked out here from the counts of cells are the means the report prints
        if os.path.isfile(printed):
            said = layout_report(printed)
            item(len(said) == len(layouts[k]), "the layouts, %s values: the report has %d rows, the table of cases %d" % (kind, len(said), len(layouts[k])))
            for (tf, bx, ny), (tf2, bx2, ny2) in zip(layouts[k], said):
                item(tf == tf2 and abs(round(bx + 1e-9, 1) - bx2) < 0.051 and abs(round(ny + 1e-9, 1) - ny2) < 0.051,
                     "the layouts, %s values, TF %d: %.2f%% clotted and %.2f%% necrotic from the cases, the report prints %.1f and %.1f" % (kind, tf, bx, ny, bx2, ny2))
        else:
            print("  (no report beside the cases: %s)" % os.path.relpath(printed, root))
    suffix = "_forecast" if forecast else ""
    fig = os.path.join(root, "figures")
    check_file(os.path.join(fig, "poster_necrosis%s.svg" % suffix), [default], [layouts[0]], False)
    check_file(os.path.join(fig, "poster_necrosis_rat%s.svg" % suffix), [rat], [layouts[1]], False)
    check_file(os.path.join(fig, "poster_necrosis_both%s.svg" % suffix), [default, rat], layouts, True)
    print("%d of %d items as drawn" % (sum(results), len(results)))
    sys.exit(0 if all(results) else 1)


main()
