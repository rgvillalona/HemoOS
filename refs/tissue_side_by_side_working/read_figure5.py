# Reads the glioblastoma boxes of figure 5 of Mayer et al. (Int J Oncol 2012;41:1260) from the
# image file of that figure, in pixels against the tick marks of the two axes.
# Used in refs/tissue_geometry_result.md. The rule it serves was fixed before the figure was
# looked at: refs/tissue_side_by_side.md, section 6.
#
#   python3 -I -B refs/tissue_side_by_side_working/read_figure5.py IMAGE
#
# IMAGE is IJO-41-04-1260-g04.jpg, 770 by 417 pixels, the file of figure 5 as Europe PMC and
# PubMed Central serve it for PMC3583842. It is not in this repository (the article's licence
# is for non-commercial use). The script stops if the file is another one.
# Needs numpy and Pillow. Nothing here is a simulation.
#
# How a line is placed: the grey levels of a few columns are averaged row by row; a drawn line
# is a dip in that profile; its place is the middle between the two rows (to a fraction of a
# row) where the profile is halfway between the dip and what lies on that side of it.
# The one dark pixel it reports beyond a whisker end (ICD-M, row 114, column 150) is the last
# dot of the label "n.s." over the bracket of the test, as a look at the image shows.
import hashlib
import sys

import numpy as np
from PIL import Image

SHA256 = "d20c44769f72d7f31ac77656161c5a3e81814c2d082f510dc9b7e8f594197b75"
DARK = 110                      # a pixel darker than this belongs to a drawn line (lines are near 20)
TICKS_LEFT = (64, 70)           # columns between the numbers and the left axis: only tick marks
TICKS_RIGHT = (708, 714)        # the same to the right of the right axis
LEFT = [250.0, 200.0, 150.0, 100.0, 50.0, 0.0]      # what the ticks say, top to bottom (um)
RIGHT = [50.0, 40.0, 30.0, 20.0, 10.0, 0.0]         # (% of the tumour area)
# the grey boxes (glioblastomas), by the columns their grey fill takes, and the axis they are read on
BOXES = [("ICD-M", 150, 182, "left", "um"), ("ICD-SD", 310, 341, "left", "um"),
         ("DLF80", 490, 521, "right", "%"), ("DLF120", 649, 681, "right", "%")]
PLOT_ROWS = (60, 365)           # between the top tick and the baseline of the plot


def runs(mask):
    out, s = [], None
    for i, m in enumerate(mask):
        if m and s is None:
            s = i
        if not m and s is not None:
            out.append((s, i - 1))
            s = None
    if s is not None:
        out.append((s, len(mask) - 1))
    return out


def place(p, lo, hi):
    """Middle of the dip of profile p that lies in rows lo..hi, and its width, in rows."""
    ym = lo + int(np.argmin(p[lo:hi + 1]))
    m = p[ym]
    up, down = p[ym - 5], p[ym + 5]              # what lies five rows above and below the line
    y = ym
    while p[y] < (m + up) / 2.0:
        y -= 1
    a = y + (p[y] - (m + up) / 2.0) / (p[y] - p[y + 1])
    y = ym
    while p[y] < (m + down) / 2.0:
        y += 1
    b = (y - 1) + ((m + down) / 2.0 - p[y - 1]) / (p[y] - p[y - 1])
    return 0.5 * (a + b), b - a


def main():
    path = sys.argv[1]
    got = hashlib.sha256(open(path, "rb").read()).hexdigest()
    if got != SHA256:
        sys.exit("this is not the file that was read (sha256 %s)" % got)
    a = np.asarray(Image.open(path).convert("L")).astype(float)
    print("image: %d by %d pixels, sha256 %s" % (a.shape[1], a.shape[0], got))
    print()

    # 1. the tick marks of the two axes
    ticks = {}
    for side, (c0, c1), says in (("left", TICKS_LEFT, LEFT), ("right", TICKS_RIGHT, RIGHT)):
        p = a[:, c0:c1 + 1].mean(axis=1)
        found = [r for r in runs(p < 200) if PLOT_ROWS[0] - 5 <= r[0] <= PLOT_ROWS[1]]
        assert len(found) == 6, "six tick marks are expected on each axis"
        rows = [place(p, s, e)[0] for s, e in found]
        ticks[side] = (rows, says)
        steps = [rows[i + 1] - rows[i] for i in range(5)]
        fit = np.polyfit(rows, says, 1)
        worst = max(abs(np.polyval(fit, r) - v) for r, v in zip(rows, says))
        print("%s axis: tick marks at rows %s" % (side, ", ".join("%.2f" % r for r in rows)))
        print("   they say %s; rows between neighbours %s" % (", ".join("%g" % v for v in says),
                                                             ", ".join("%.2f" % s for s in steps)))
        print("   one row is %.3f units; the ticks lie on a straight line within %.2f units"
              % (abs(fit[0]), worst))
    same = max(abs(x - y) for x, y in zip(ticks["left"][0], ticks["right"][0]))
    print("the two axes have their ticks at the same rows within %.2f rows" % same)
    print()

    def value(side, row):
        rows, says = ticks[side]
        fit = np.polyfit(rows, says, 1)
        return float(np.polyval(fit, row))

    # 2. the lines of each grey box
    print("glioblastomas (grey boxes): rows, then values")
    table = []
    for name, x0, x1, side, unit in BOXES:
        width = x1 - x0 + 1
        xc = 0.5 * (x0 + x1)
        d = (a[:, x0:x1 + 1] < DARK).sum(axis=1)
        inside = lambda r: PLOT_ROWS[0] <= r[0] <= PLOT_ROWS[1]
        lines = [r for r in runs(d >= 12) if inside(r)]
        full = [r for r in lines if d[r[0]:r[1] + 1].max() >= 0.9 * width]
        assert len(full) == 3, "a box has three lines across its whole width"
        part = [r for r in lines if r not in full]
        above = [r for r in part if r[1] < full[0][0]]
        below = [r for r in part if r[0] > full[2][1]]
        assert len(below) == 1 and 1 <= len(above) <= 2
        cap_top, cap_bottom = above[-1], below[0]
        # columns for the box lines: the box without its sides and without the middle,
        # where the whisker joins; for the caps: beside the whisker, inside the cap
        cols_box = [x for x in range(x0 + 3, x1 - 2) if abs(x - xc) >= 5]
        cols_cap = [x for x in range(x0, x1 + 1) if 4 <= abs(x - xc) <= 7]
        notes = []
        for cap in (cap_top, cap_bottom):
            xs = np.where(a[cap[0]:cap[1] + 1, x0 - 15:x1 + 16].min(axis=0) < DARK)[0] + x0 - 15
            notes.append("columns %d to %d, middle %.1f" % (xs.min(), xs.max(), 0.5 * (xs.min() + xs.max())))
            assert abs(0.5 * (xs.min() + xs.max()) - xc) <= 1.5, "a whisker end is centred on its box"
        if len(above) == 2:
            xs = np.where(a[above[0][0]:above[0][1] + 1, x0 - 60:x1 + 16].min(axis=0) < DARK)[0] + x0 - 60
            bracket = "rows %d to %d, columns %d to %d: not centred on the box, the bracket of the test" % (
                above[0][0], above[0][1], xs.min(), xs.max())
        else:
            bracket = "none inside the columns of the box"
        pb = a[:, cols_box].mean(axis=1)
        pc = a[:, cols_cap].mean(axis=1)
        got = {"highest": place(pc, *cap_top), "box, upper end": place(pb, *full[0]),
               "line in the box": place(pb, *full[1]), "box, lower end": place(pb, *full[2]),
               "lowest": place(pc, *cap_bottom)}
        # anything drawn apart from the whiskers, above the upper end or below the lower end?
        top_row, bottom_row = cap_top[0], cap_bottom[1]
        stray = [y for y in range(PLOT_ROWS[0], PLOT_ROWS[1] + 1)
                 if (y < top_row - 1 or y > bottom_row + 1) and d[y] > 0
                 and not (len(above) == 2 and above[0][0] - 1 <= y <= top_row)]
        print("%s (columns %d to %d, read on the %s axis)" % (name, x0, x1, side))
        print("   whisker ends: upper %s; lower %s" % (notes[0], notes[1]))
        print("   another line above the upper whisker end: %s" % bracket)
        where = ["row %d, columns %s" % (y, ", ".join(str(x0 + int(x)) for x in np.where(a[y, x0:x1 + 1] < DARK)[0]))
                 for y in stray]
        print("   dark pixels beyond the whisker ends, apart from that bracket: %s"
              % ("none" if not stray else "; ".join(where)))
        for what, (row, wide) in got.items():
            v = value(side, row)
            print("   %-16s row %7.2f (line %.1f rows thick)   %7.1f %s" % (what, row, wide, v, unit))
            table.append((name, what, v, unit))
    print()
    print("| Measure | lowest drawn | box, lower end | line in the box | box, upper end | highest drawn |")
    print("|---|---|---|---|---|---|")
    for name, _, _, _, unit in BOXES:
        v = {w: x for n, w, x, _ in table if n == name}
        print("| %s (%s) | %.1f | %.1f | %.1f | %.1f | %.1f |" % (
            name, unit, v["lowest"], v["box, lower end"], v["line in the box"],
            v["box, upper end"], v["highest"]))
    print()
    one = {side: abs(np.polyfit(ticks[side][0], ticks[side][1], 1)[0]) for side in ticks}
    print("one row of the image is %.2f um on the left axis and %.2f points on the right axis"
          % (one["left"], one["right"]))
    print()
    print("for array_geometry.py match (ICD-SD is not a measure of the rule):")
    words = []
    for name, label in (("ICD-M", "ICD"), ("DLF80", "DLF80"), ("DLF120", "DLF120")):
        v = {w: x for n, w, x, _ in table if n == name}
        words.append(label + " " + " ".join("%.1f" % v[w] for w in (
            "lowest", "box, lower end", "line in the box", "box, upper end", "highest")))
    print("   " + " ".join(words))


if __name__ == "__main__":
    main()
