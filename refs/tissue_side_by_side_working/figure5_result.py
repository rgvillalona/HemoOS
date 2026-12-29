# The tables and counts of refs/tissue_geometry_result.md, from the values read off figure 5 of
# Mayer et al. (Int J Oncol 2012) and the geometry of the regular arrays.
#
#   python3 -I -B refs/tissue_side_by_side_working/figure5_result.py refs/tissue_side_by_side_working/read_figure5.txt
#
# The argument is the saved output of read_figure5.py. The rule applied here was fixed before the
# figure was looked at: refs/tissue_side_by_side.md, section 6. Standard library only.
import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("array_geometry", os.path.join(HERE, "array_geometry.py"))
G = importlib.util.module_from_spec(spec)
spec.loader.exec_module(G)

WHAT = ["lowest drawn", "box, lower end", "line in the box", "box, upper end", "highest drawn"]
MEASURES = ["ICD", "DLF80", "DLF120"]
UNIT = {"ICD": "um", "DLF80": "%", "DLF120": "%"}
# the first reading, by eye, to the nearest unit, written down before anything was measured
BY_EYE = {"ICD": [95, 110, 123, 153, 191], "DLF80": [8, 16, 22, 34, 40], "DLF120": [3, 7, 12, 18, 23]}
# what the writer expected for the line in the box (section 6 of the note with the rule)
EXPECTED = {"ICD": (70.0, 140.0, "closer-set"), "DLF80": (5.0, 30.0, "inside"),
            "DLF120": (1.0, 15.0, "at the upper edge or above it")}
ARRAYS = [78.0, 140.0, 180.0, 220.0, 240.0]
ABSTRACT = [140.0, 180.0, 220.0, 240.0]


def spacing(measure, v):
    return G.spacing_for_icd(v) if measure == "ICD" else G.spacing_for_dlf(v, G.REACH[measure])


def own(measure, s):
    return G.icd(s) if measure == "ICD" else G.dlf(s, G.REACH[measure])


def fmt(measure, x):
    return "%.1f um" % x if UNIT[measure] == "um" else "%.1f%%" % x


def by_rule(s):
    if s < 140.0:
        return "closer-set than the abstract's arrays"
    if s > 240.0:
        return "wider-set than the abstract's arrays"
    return "inside the abstract's arrays; nearest is the %d um array" % min(ABSTRACT, key=lambda a: abs(a - s))


def read(path):
    words = open(path).read().strip().split("\n")[-1].split()
    out, m = {}, None
    for w in words:
        if w in MEASURES:
            m = w
            out[m] = []
        else:
            out[m].append(float(w))
    assert all(len(out[k]) == 5 for k in MEASURES)
    sd = [l for l in open(path).read().split("\n") if l.startswith("| ICD-SD")][0]
    out["ICD-SD"] = [float(x) for x in sd.split("|")[2:7]]
    return out


def row(cells):
    return "| " + " | ".join(cells) + " |"


def main():
    v = read(sys.argv[1])
    print("Table A. Read from the figure, glioblastomas (n = 11).")
    print()
    print(row(["Measure"] + WHAT))
    print("|---|---|---|---|---|---|")
    for m in MEASURES:
        print(row(["%s (%s), measured" % (m, UNIT[m])] + ["%.1f" % x for x in v[m]]))
        print(row(["%s (%s), by eye first" % (m, UNIT[m])] + ["%d" % x for x in BY_EYE[m]]))
    print()
    d_icd = max(abs(a - b) for a, b in zip(v["ICD"], BY_EYE["ICD"]))
    d_dlf = max(abs(a - b) for m in ("DLF80", "DLF120") for a, b in zip(v[m], BY_EYE[m]))
    print("largest difference between the two readings: %.1f um (ICD), %.1f points (the two shares)" % (d_icd, d_dlf))
    print()
    print("Table B. The spacing of the regular array that has each value (um).")
    print()
    print(row(["Measure"] + WHAT))
    print("|---|---|---|---|---|---|")
    s = {m: [spacing(m, x) for x in v[m]] for m in MEASURES}
    e = {m: [spacing(m, float(x)) for x in BY_EYE[m]] for m in MEASURES}
    for m in MEASURES:
        print(row([m] + ["%.1f" % x for x in s[m]]))
    print()
    print("the same from the reading by eye: " + "; ".join(
        "%s %s" % (m, ", ".join("%.1f" % x for x in e[m])) for m in MEASURES))
    print("largest difference between the two in a spacing: %.1f um" % max(
        abs(a - b) for m in MEASURES for a, b in zip(s[m], e[m])))
    print()
    print("Table C. The rule, by the line in the box.")
    print()
    print(row(["Measure", "Line in the box", "A regular array with that value", "By the rule"]))
    print("|---|---|---|---|")
    inside = 0
    for m in MEASURES:
        line, sp = v[m][2], s[m][2]
        verdict = by_rule(sp)
        inside += verdict.startswith("inside")
        print(row([m, fmt(m, line), "%.1f um apart" % sp, verdict]))
        assert by_rule(e[m][2]) == verdict, "the reading by eye gives another class"
    print()
    word = {3: "like glioblastoma tissue in their geometry", 0: "unlike it"}.get(inside, "like it in part")
    print("inside in %d of the 3 measures: the abstract's arrays are %s" % (inside, word))
    print("the reading by eye gives the same class in each measure")
    lines = [s[m][2] for m in MEASURES]
    print("the three lines fit arrays %.1f, %.1f and %.1f um apart: the widest is %.1f times the closest"
          % (lines[0], lines[1], lines[2], max(lines) / min(lines)))
    print()
    print("What the writer expected for the line in the box, and what came:")
    for m in MEASURES:
        lo, hi, word2 = EXPECTED[m]
        line = v[m][2]
        span = "%g to %g um" % (lo, hi) if UNIT[m] == "um" else "%g to %g%%" % (lo, hi)
        print("   %s: expected %s (%s); came %s: %s" % (
            m, span, word2, fmt(m, line), "inside the expected range" if lo <= line <= hi else "OUTSIDE it"))
    a78 = own("ICD", 78.0)
    print("   the 78 um array inside the range of the tumours by ICD: expected yes; its ICD is %.1f um and the" % a78)
    print("   lowest value drawn is %.1f um: %s" % (v["ICD"][0], "yes" if v["ICD"][0] <= a78 <= v["ICD"][4] else "NO"))
    print()
    print("Table D. Each array of the saved runs beside the values drawn (its own value; where that lies).")
    print()
    print(row(["Spacing (um)"] + ["%s: own value" % m + " / beside the values drawn" for m in MEASURES] + ["inside the range drawn"]))
    print("|---|---|---|---|---|")
    for a in ARRAYS:
        cells, n = ["%d" % a], 0
        for m in MEASURES:
            x = own(m, a)
            lo, b0, _, b1, hi = v[m]
            if x < lo:
                where = "below the lowest"
            elif x > hi:
                where = "above the highest"
            elif b0 <= x <= b1:
                where = "inside the box"
                n += 1
            else:
                where = "inside the range, outside the box"
                n += 1
            cells.append("%s / %s" % (fmt(m, x), where))
        cells.append("in %d of 3 measures" % n)
        print(row(cells))
    print()
    print("Outside the rule: the spread of the distances within a tumour (ICD-SD, um):")
    print("   lowest %.1f, box %.1f to %.1f, line %.1f, highest %.1f; the line is %.2f times the line of the mean"
          % (v["ICD-SD"][0], v["ICD-SD"][1], v["ICD-SD"][3], v["ICD-SD"][2], v["ICD-SD"][4], v["ICD-SD"][2] / v["ICD"][2]))
    print("   in a regular array every distance is the same and this spread is zero")


if __name__ == "__main__":
    main()
