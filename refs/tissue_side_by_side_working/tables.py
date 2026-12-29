# The model's figures quoted in refs/tissue_side_by_side.md, read from the saved array reports.
#
#   python3 -I -B refs/tissue_side_by_side_working/tables.py expected
#
# Prints the tables in the form in which the note carries them. Nothing is computed here except
# the density of a hexagonal array from its spacing, 2 / (sqrt(3) s^2). Standard library only.
import math
import os
import re
import sys

DEFAULT = [(78, "step3_array_78_cv0.7_n160.txt"), (140, "step3_array_140_cv0.7_n160.txt"),
           (180, "step3_array_n88.txt"), (220, "step3_array_220_cv0.7_n88.txt"),
           (240, "step3_array_240_cv0.7_n88.txt")]
RAT = [(78, "step3_array_78_cv0.7_measured.txt"), (140, "step3_array_140_cv0.7_n160_measured.txt"),
       (180, "step3_array_n88_measured.txt"), (220, "step3_array_220_cv0.7_n88_measured.txt"),
       (240, "step3_array_240_cv0.7_n88_measured.txt")]
BINS = ["0 to 10", "10 to 20", "20 to 30", "30 to 40", "40 to 50"]


def lines(folder, name):
    with open(os.path.join(folder, name), encoding="utf-8") as f:
        return f.read().splitlines()


def header(t, spacing):
    m = re.match(r"array: (\d+) vessels of radius ([\d.]+) um, ([\d.]+) um apart", t[1])
    assert m and float(m.group(3)) == spacing and float(m.group(2)) == 10.0, t[1]
    d = re.search(r"(\d+) independent draws", t[2])
    return int(m.group(1)), int(d.group(1))


def all_open(t):
    l = next(x for x in t if x.startswith("with every vessel open"))
    return re.search(r"open, ([\d.]+)% of the tissue is hypoxic \(below 7.0 mmHg\)", l).group(1)


def open_necrotic(t):
    for x in t:
        if x.startswith("PASS  with no vessel blocked there is no necrosis"):
            return "0.0"
        m = re.match(r"with no vessel blocked, ([\d.]+)% of the scored tissue is necrotic already \(below 0.7 mmHg\)", x)
        if m:
            return m.group(1)
    raise ValueError("no line on necrosis with every vessel open")


def scan_row(t, length):
    l = next(x for x in t if re.match(r"\s+%d\s" % length, x))
    m = re.match(r"\s+\d+\s+[\d.]+\s+[\d.]+\s+([\d.]+ \([\d.]+-[\d.]+\))\s+([\d.]+ \([\d.]+-[\d.]+\))\s+([\d.]+)\s+(\d+ of \d+)", l)
    return m.group(1), m.group(2), m.group(3), m.group(4)


def bin_row(t, label):
    i = next(k for k, x in enumerate(t) if x.startswith("necrosis against the share"))
    l = next(x for x in t[i:i + 12] if x.strip().startswith(label + " "))
    m = re.match(r"\s+%s\s+(\d+)\s+([\d.]+ \([\d.]+-[\d.]+\))" % label, l)
    return m.group(1), m.group(2)


def main(folder):
    d = {s: lines(folder, f) for s, f in DEFAULT}
    r = {s: lines(folder, f) for s, f in RAT}
    print("Table 1. The arrays (default oxygen values).")
    print("| Spacing (um) | Vessels in the array | Vessels per mm^2 | Draws | Saved report |")
    print("|---|---|---|---|---|")
    for s, f in DEFAULT:
        nv, nd = header(d[s], s)
        dens = 2.0 / (math.sqrt(3.0) * (s * 1e-3) ** 2)
        print("| %d | %d | %.1f | %d | `expected/%s` |" % (s, nv, dens, nd, f))
    print()
    print("Table 2. Necrotic share of the scored tissue (%), mean and range over the distinct sets of")
    print("blocked vessels, by the share of the 19 scored vessels that are blocked (default oxygen values).")
    print("| Vessels blocked (%) | " + " | ".join("%d um" % s for s, _ in DEFAULT) + " |")
    print("|---|" + "---|" * len(DEFAULT))
    for b in BINS:
        print("| %s | " % b + " | ".join(bin_row(d[s], b)[1] for s, _ in DEFAULT) + " |")
    print("| number of sets in each row | " + " | ".join("/".join(bin_row(d[s], b)[0] for b in BINS) for s, _ in DEFAULT) + " |")
    print()
    for title, rep in (("Table 3a. Default oxygen values (60 mmHg at the wall of an open vessel).", d),
                       ("Table 3b. Oxygen values measured in a rat carcinoma (26 mmHg at the wall).", r)):
        print(title + " Shares of the scored tissue (%).")
        print("| Spacing (um) | every vessel open: below 7 mmHg, not necrotic | every vessel open: necrotic | half blocked: below 7 mmHg, not necrotic | half blocked: necrotic |")
        print("|---|---|---|---|---|")
        for s, _ in DEFAULT:
            _, nec, hyp, _ = scan_row(rep[s], 350)
            print("| %d | %s | %s | %s | %s |" % (s, all_open(rep[s]), open_necrotic(rep[s]), hyp, nec))
        print()
    print("Blocked share of the scored vessels in those rows (TF length 350 um), default values: " +
          "; ".join("%d um %s" % (s, scan_row(d[s], 350)[0]) for s, _ in DEFAULT))
    print("Blocked share at TF lengths of 100 and 200 um, default values: " +
          "; ".join("%d um %s and %s" % (s, scan_row(d[s], 100)[0], scan_row(d[s], 200)[0]) for s, _ in DEFAULT))
    print("Draws in the rat-values reports: " + "; ".join("%d um %d" % (s, header(r[s], s)[1]) for s, _ in RAT))


if __name__ == "__main__":
    main(sys.argv[1])
