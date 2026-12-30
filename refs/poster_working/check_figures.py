"""Check that the poster figures show the saved numbers.

    python3 -I -B refs/poster_working/check_figures.py . [forecast]

Run from the top of the repository after `julia --project=. scripts/poster_figures.jl [forecast]`.

The necrosis figures: this reads the three SVG files the script wrote, takes the scale of each plot
from its own grid lines and tick marks, turns every point drawn back into two numbers, and sets
them beside the tables in expected/ (and, for the layouts, beside the tables of cases), which it
reads here without any code of the script. It also checks the value written beside every line, the
ringed points, the band and the dashed line for the clot counts, and the sentence under the title.

The figure of the three distances (not with `forecast`, which does not write it): the scale of each
plot from its tick marks and their numbers, then the box plot of the tumours, the bands, every dot
and every line from lowest to highest, every number written and every "k of 3", beside the files
they were read from: the reading of the published figure, the table of the regular arrays and the
tables of the random layouts. The tables of the layouts are also set beside each other: the layouts
as the script builds them, as the second program builds them, as counts of cells, and, once a run
is saved, as the run printed them.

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
AQUA = "#00b894"                                                      # the random layouts without gaps
TISSUE = os.path.join("refs", "tissue_side_by_side_working")
LAYOUTS = os.path.join("refs", "layout_working")
MEASURES = [("ICD", "ICD-M (um)", " \u00b5m"), ("DLF80", "DLF80 (%)", "%"), ("DLF120", "DLF120 (%)", "%")]
ROWS = ["78 \u00b5m apart", "140 \u00b5m", "180 \u00b5m", "220 \u00b5m", "240 \u00b5m", "without gaps", "with vessel-free gaps"]
PX = 0.03                                                             # the figure of the distances gives positions to a hundredth of a pixel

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


def bars(line):
    return [c.strip() for c in line.split("|") if c.strip()]


def tumour_boxes(root):
    """{name: [lowest drawn, lower end of the box, its line, upper end, highest drawn]} as read off the published figure"""
    out = {}
    for line in open(os.path.join(root, TISSUE, "read_figure5.txt"), encoding="utf-8"):
        c = bars(line)
        if len(c) == 6 and c[0] in ("ICD-M (um)", "ICD-SD (um)", "DLF80 (%)", "DLF120 (%)"):
            out[c[0]] = [float(v) for v in c[1:]]
    return out


def array_values(root):
    """[[spacing, distance between vessels, area beyond 80 um, area beyond 120 um]] of the five arrays of the runs"""
    lines = open(os.path.join(root, TISSUE, "array_geometry.txt"), encoding="utf-8").read().split("\n")
    return [[float(v) for v in bars(l)[:4]] for l in lines[2:7]]


def matching_spacings(root):
    """{(measure, value): how far apart the vessels of the regular array are that has the value}"""
    out = {}
    for line in open(os.path.join(root, TISSUE, "figure5_match.txt"), encoding="utf-8"):
        m = re.match(r"(\w+) ([\d.]+)(?: um|%): a regular array ([\d.]+) um apart$", line.strip())
        if m:
            out[(m.group(1), float(m.group(2)))] = float(m.group(3))
    return out


def layouts_table(lines, ncols, at):
    """([[distance, beyond 80, beyond 120, vessels per mm2] of each layout], the first three of the row of means,
    the mean spread of the distance, the mean number of vessels per mm2)"""
    each, means, sd, density = [], None, None, None
    for line in lines:
        t = line.split()
        if len(t) == ncols and all(re.fullmatch(r"[\d.]+", x) for x in t):
            v = [float(x) for x in t]
            each.append([v[at + 2], v[at], v[at + 1], v[at - 1]])
        elif t and t[0] == "mean" and len(t) == 6:
            v = [float(x) for x in t[1:]]
            means, sd, density = [v[3], v[1], v[2]], v[4], v[0]
    return each, means, sd, density


def part1(path):
    """the lines of Part 1 of a report of rule_in_layout.jl"""
    lines = open(path, encoding="utf-8").read().split("\n")
    starts = [i for i, l in enumerate(lines) if l.startswith("Part 1.")]
    if not starts:                                                    # a file without Part 1 has no layouts to read
        return []
    rest = [i for i, l in enumerate(lines) if l.startswith("Part ") and i > starts[0]]
    return lines[starts[0]:rest[0]] if rest else lines[starts[0]:]


def elements(svg):
    """(tag, attributes, words) of every element that stands on a line of its own"""
    out = []
    for line in svg.split("\n"):
        m = re.match(r"<(\w+)", line)
        if m:
            words = re.search(r">([^<]*)</text>", line)
            out.append((m.group(1), attrs(line), words.group(1) if words else None))
    return out


def check_distances(root):
    name = "poster_distances.svg"
    svg = open(os.path.join(root, "figures", name), encoding="utf-8").read()
    els = elements(svg)
    boxes = tumour_boxes(root)
    arrays = array_values(root)
    item([a[0] for a in arrays] == [float(v) for v in SPACINGS], "the table of the arrays is for 78 to 240 um")

    # the random layouts, read here; and the tables of the same layouts set beside each other
    work = os.path.join(root, LAYOUTS)
    gaps, gaps_mean, gaps_sd, gaps_density = layouts_table(part1(os.path.join(work, "layouts_julia.txt")), 8, 4)
    item(len(gaps) == 12 and gaps_mean is not None, "layouts_julia.txt: 12 layouts and a row of means")
    second, second_mean, _, second_density = layouts_table(open(os.path.join(work, "layouts_python.txt"), encoding="utf-8").read().split("\n"), 10, 5)
    item(len(second) == 12, "layouts_python.txt: 12 layouts")
    for i, (a, b) in enumerate(zip(gaps, second)):
        for k, (key, _, _) in enumerate(MEASURES):
            item(a[k] == b[k], "layout %d, %s: %.1f as the script builds it, %.1f as the second program does" % (i + 1, key, a[k], b[k]))
        item(a[3] == b[3], "layout %d: %.1f vessels per mm2 as the script builds it, %.1f as the second program does" % (i + 1, a[3], b[3]))
    item(gaps_mean == second_mean and gaps_density == second_density, "the row of means of the 12 layouts is the same from both programs")
    counted = {}
    for row in csv.DictReader(open(os.path.join(work, "forecast", "geometry_2um.csv"), encoding="utf-8")):
        if int(float(row["tf_length_um"])) == 0:
            counted[int(row["layout"])] = [100.0 * float(row[c]) / float(row["scored_cells"]) for c in ("beyond80_of_open_cells", "beyond120_of_open_cells")]
    item(sorted(counted) == list(range(1, 13)), "geometry_2um.csv: every vessel open in 12 layouts")
    for i, a in enumerate(gaps):
        for k in (1, 2):
            c = counted.get(i + 1, [float("nan")] * 2)[k - 1]
            item(abs(c - a[k]) < 0.051, "layout %d, %s: %.1f%% printed, %.3f%% from the counts of cells" % (i + 1, MEASURES[k][0], a[k], c))
    for tag in ("", "_measured"):
        run = os.path.join(work, "runs", "step3_layout%s.txt" % tag)
        if os.path.isfile(run):
            ran = layouts_table(part1(run), 8, 4)
            item(ran == (gaps, gaps_mean, gaps_sd, gaps_density), "Part 1 of %s is Part 1 of layouts_julia.txt" % os.path.relpath(run, root))
            print("the three distances: Part 1 of %s read as well" % os.path.relpath(run, root))
    blocks = []
    for line in open(os.path.join(work, "no_discs.txt"), encoding="utf-8").read().split("\n"):
        if line.startswith("no vessel-free discs,"):
            blocks.append([])
        if blocks:
            blocks[-1].append(line)
    tried = [layouts_table(b, 10, 5) for b in blocks]
    item(len(tried) == 4 and all(len(t[0]) == 12 and t[1] is not None for t in tried), "no_discs.txt: four tables of 12 layouts")
    line_of_box = boxes["ICD-M (um)"][2]
    plain, plain_mean, _, plain_density = min(tried, key=lambda t: abs(t[1][0] - line_of_box))    # nearest the tumours' distance between vessels
    for label, each, means, density in (("without gaps", plain, plain_mean, plain_density), ("with gaps", gaps, gaps_mean, gaps_density)):
        for k, (key, _, _) in enumerate(MEASURES):
            item(abs(sum(e[k] for e in each) / len(each) - means[k]) < 0.051, "%s, %s: the row of means is the mean of the 12 rows" % (label, key))
        item(abs(sum(e[3] for e in each) / len(each) - density) < 0.051, "%s: the mean number of vessels per mm2 is the mean of the 12 rows" % label)

    def row_values(k):
        """for measure k: (colour, value, lowest, highest) of the seven rows, top to bottom"""
        out = [(BLUES[i], a[k + 1], None, None) for i, a in enumerate(arrays)]
        out.append((AQUA, plain_mean[k], min(e[k] for e in plain), max(e[k] for e in plain)))
        out.append((ORANGE, gaps_mean[k], min(e[k] for e in gaps), max(e[k] for e in gaps)))
        return out

    num = lambda a, k: float(a[k])
    base = sorted((num(a, "x1"), num(a, "x2"), num(a, "y1")) for tag, a, _ in els
                  if tag == "line" and a.get("stroke") == "#c2c2c2" and a["y1"] == a["y2"])
    item(len(base) == 3, "%s: three plots (%d axes found)" % (name, len(base)))
    row_y = None
    for k, ((left, right, bottom), (key, long, unit)) in enumerate(zip(base, MEASURES)):
        tag = "%s, %s" % (name, key)
        box = boxes[long]
        here = lambda t, a: left - 10 <= float(a.get({"line": "x1", "circle": "cx"}.get(t, "x"), "-1e9")) <= right + 10
        mine = [(t, a, w) for t, a, w in els if t in ("line", "circle", "rect") and here(t, a) and "fill-opacity" not in a]
        bands = [(a["fill-opacity"], num(a, "x"), num(a, "x") + num(a, "width")) for t, a, _ in els if t == "rect" and "fill-opacity" in a and here(t, a)]
        ticks = sorted(num(a, "x1") for t, a, _ in mine if t == "line" and a["stroke"] == "#c2c2c2" and a["x1"] == a["x2"])
        said = sorted((num(a, "x"), float(w)) for t, a, w in els if t == "text" and a.get("text-anchor") == "middle" and a.get("font-size") == "16"
                      and left - 10 <= num(a, "x") <= right + 10 and re.fullmatch(r"\d+", w or ""))
        item(len(ticks) == 6 and len(said) == 6, tag + ": six tick marks, each with its number")
        if len(ticks) != 6 or len(said) != 6:
            continue
        item(all(abs(t - x) < 0.06 for t, (x, _) in zip(ticks, said)), tag + ": every number stands under its tick mark")
        ux = (ticks[-1] - ticks[0]) / (said[-1][1] - said[0][1])
        to_v = lambda px: said[0][1] + (px - ticks[0]) / ux
        near = lambda px, v: abs(px - (ticks[0] + (v - said[0][1]) * ux)) < PX
        item(said[0][1] == 0.0 and all(near(t, v) for t, (_, v) in zip(ticks, said)), tag + ": the tick marks are evenly spaced from zero")
        # the tumours: two bands down the plot, and the box plot in the first line
        whisk = [b for b in bands if b[0] == "0.04"]
        boxb = [b for b in bands if b[0] == "0.07"]
        item(len(whisk) == 1 and near(whisk[0][1], box[0]) and near(whisk[0][2], box[4]), tag + ": the light band runs from %.1f to %.1f" % (box[0], box[4]))
        item(len(boxb) == 1 and near(boxb[0][1], box[1]) and near(boxb[0][2], box[3]), tag + ": the darker band runs from %.1f to %.1f" % (box[1], box[3]))
        grey = [(num(a, "x"), num(a, "x") + num(a, "width"), num(a, "y") + num(a, "height") / 2) for t, a, _ in mine if t == "rect" and a.get("fill") == "#b3b3b3"]
        item(len(grey) == 1 and near(grey[0][0], box[1]) and near(grey[0][1], box[3]), tag + ": the box drawn runs from %.1f to %.1f" % (box[1], box[3]))
        plain_lines = [(a, num(a, "x1"), num(a, "y1"), num(a, "x2"), num(a, "y2")) for t, a, _ in mine if t == "line"]
        whisker = [l for l in plain_lines if l[0]["stroke"] == "#666666" and l[2] == l[4] and "stroke-dasharray" not in l[0]]
        item(len(whisker) == 1 and near(whisker[0][1], box[0]) and near(whisker[0][3], box[4]), tag + ": the whiskers run from %.1f to %.1f" % (box[0], box[4]))
        caps = sorted(l[1] for l in plain_lines if l[0]["stroke"] == "#666666" and l[1] == l[3] and "stroke-dasharray" not in l[0])
        item(len(caps) == 2 and near(caps[0], box[0]) and near(caps[1], box[4]), tag + ": a stop at each end of the whiskers")
        middle = [l for l in plain_lines if l[0]["stroke"] == "#191919" and l[1] == l[3]]
        item(len(middle) == 1 and near(middle[0][1], box[2]), tag + ": the line of the box stands at %.1f" % box[2])
        dashed = [l for l in plain_lines if "stroke-dasharray" in l[0]]
        item(len(dashed) == 1 and dashed[0][1] == dashed[0][3] and near(dashed[0][1], box[2]) and abs(max(dashed[0][2], dashed[0][4]) - bottom) < PX,
             tag + ": the dashed line stands at %.1f and reaches the axis" % box[2])
        if len(grey) == 1 and len(whisker) == 1 and len(middle) == 1:
            item(abs(grey[0][2] - whisker[0][2]) < PX and abs((middle[0][2] + middle[0][4]) / 2 - whisker[0][2]) < PX, tag + ": box, line and whiskers share one height")
        bold15 = [(num(a, "x"), num(a, "y"), w, a.get("text-anchor")) for t, a, w in els if t == "text" and a.get("font-weight") == "bold" and a.get("font-size") == "15"
                  and left - 10 <= num(a, "x") <= right + 10]
        above = [b for b in bold15 if b[3] == "middle"]
        item(len(above) == 1 and above[0][2] == "%.1f%s" % (box[2], unit) and abs(above[0][0] - (ticks[0] + box[2] * ux)) < 0.06,
             tag + ": the number over the box plot is %.1f%s" % (box[2], unit))
        # the rows
        hair = sorted(l[2] for l in plain_lines if l[0]["stroke"] == "#e7e7e7" and l[2] == l[4])
        want = row_values(k)
        item(len(hair) == len(want), tag + ": a hairline for each of the seven rows")
        if row_y is None:
            row_y = hair
        item(hair == row_y, tag + ": the rows stand at the same heights as in the first plot")
        dots = sorted((num(a, "cy"), num(a, "cx"), a["fill"]) for t, a, _ in mine if t == "circle")
        item(len(dots) == len(want), tag + ": one dot in every row (%d drawn)" % len(dots))
        spans = sorted((l[2], min(l[1], l[3]), max(l[1], l[3]), l[0]["stroke"]) for l in plain_lines if l[0]["stroke"] in (AQUA, ORANGE))
        item(len(spans) == 2, tag + ": a line from lowest to highest for each kind of random layout")
        beside = sorted(b for b in bold15 if b[3] == "start")
        item(len(beside) == 2, tag + ": a number beside each kind of random layout")
        for i, ((colour, value, low, high), y) in enumerate(zip(want, hair)):
            label = ROWS[i].replace("\u00b5", "u")
            got = [d for d in dots if abs(d[0] - y) < PX]
            item(len(got) == 1 and got[0][2] == colour, "%s, %s: one dot in its colour" % (tag, label))
            if len(got) == 1:
                item(near(got[0][1], value), "%s, %s: drawn at %.2f, the file has %.1f" % (tag, label, to_v(got[0][1]), value))
            if low is not None:
                line = [sp for sp in spans if abs(sp[0] - y) < PX and sp[3] == colour]
                item(len(line) == 1 and near(line[0][1], low) and near(line[0][2], high), "%s, %s: its line runs from %.1f to %.1f" % (tag, label, low, high))
                words = [b for b in beside if abs(b[1] - 5.5 - y) < 0.06]
                item(len(words) == 1 and words[0][2] == "%.1f%s" % (value, unit), "%s, %s: the number beside it is %.1f%s" % (tag, label, value, unit))
                if len(words) == 1 and len(line) == 1:
                    item(words[0][0] > line[0][2] + 4, "%s, %s: its number stands clear of its line" % (tag, label))

    # at the left the names of the rows; at the right, in how many of the three measures a row lies inside the range
    # drawn for the tumours, which is from the end of one whisker to the end of the other
    inside = lambda v, b: b[0] <= v <= b[4]
    counts = [sum(inside(row_values(k)[i][1], boxes[MEASURES[k][1]]) for k in range(3)) for i in range(7)]
    written = sorted((num(a, "y"), w) for t, a, w in els if t == "text" and a.get("font-weight") == "bold" and a.get("font-size") == "17" and a.get("text-anchor") == "end"
                     and re.fullmatch(r"\d of 3", w or ""))
    item(len(written) == 7, "%s: seven counts at the right" % name)
    names = [(num(a, "y"), w) for t, a, w in els if t == "text" and a.get("x") == "40.0" and a.get("font-size") == "16"]
    if row_y is not None and len(row_y) == 7:
        for i, y in enumerate(row_y):
            label = ROWS[i].replace("\u00b5", "u")
            w = [w for yy, w in written if abs(yy - 6 - y) < 0.06]
            item(w == ["%d of 3" % counts[i]], "%s, %s: inside the range drawn in %d of 3" % (name, label, counts[i]))
            n = [w for yy, w in names if abs(yy - y) < 8]
            item(n == [ROWS[i]], "%s: the row at height %.0f is named %s" % (name, y, label))
    item(counts[:5] == [0, 1, 2, 1, 0], "the arrays lie inside the range drawn in 0, 1, 2, 1 and 0 of 3, as in refs/tissue_geometry_result.md")
    result = open(os.path.join(root, "refs", "tissue_geometry_result.md"), encoding="utf-8").read()
    for a, c in zip(arrays, counts):
        item(re.search(r"^\| %d \|.*\| in %d of 3 measures \|$" % (a[0], c), result, re.M) is not None,
             "refs/tissue_geometry_result.md, table D: the array %d um apart is inside the range drawn in %d of 3 measures" % (a[0], c))

    # the sentences: under the title, and at the foot
    text = " ".join(w for t, _, w in els if t == "text" and w)
    match = matching_spacings(root)
    lo1, hi1 = match[("ICD", boxes["ICD-M (um)"][0])], match[("ICD", boxes["ICD-M (um)"][4])]
    lo3, hi3 = match[("DLF120", boxes["DLF120 (%)"][0])], match[("DLF120", boxes["DLF120 (%)"][4])]
    item("like regular arrays %.1f to %.1f \u00b5m apart, by their tissue beyond 120 \u00b5m like arrays %.1f to %.1f \u00b5m apart: no regular array is both" % (lo1, hi1, lo3, hi3)
         in text, "%s: the sentence under the title gives %.1f to %.1f and %.1f to %.1f um" % (name, lo1, hi1, lo3, hi3))
    item(hi1 < lo3, "no regular array is both: %.1f um is less than %.1f um" % (hi1, lo3))
    every = all(inside(e[k], boxes[MEASURES[k][1]]) for e in gaps for k in range(3))
    item(("Each of the 12 lies inside the range drawn in all three." in text) == every,
         "%s: \"Each of the 12 lies inside the range drawn in all three\" is said if and only if it is so (it is %sso)" % (name, "" if every else "not "))
    item("Without gaps: %.1f vessels per mm\u00b2 on average" % plain_density in text, "%s: the layouts without gaps are said to have %.1f vessels per mm2" % (name, plain_density))
    item("With gaps: %.1f vessels per mm\u00b2 on average" % gaps_density in text, "%s: the layouts with gaps are said to have %.1f vessels per mm2" % (name, gaps_density))
    item("inside the range drawn" in text and "for the tumours, in" in text, "%s: the counts at the right are headed \"inside the range drawn for the tumours, in\"" % name)
    item("inside a tumour (its standard deviation), %.1f \u00b5m at the line of the box in the same figure and %.1f \u00b5m in the layouts with gaps" % (boxes["ICD-SD (um)"][2], gaps_sd) in text,
         "%s: the spread that is not matched is given as %.1f and %.1f um" % (name, boxes["ICD-SD (um)"][2], gaps_sd))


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
    if not forecast:
        check_distances(root)
    print("%d of %d items as drawn" % (sum(results), len(results)))
    sys.exit(0 if all(results) else 1)


main()
