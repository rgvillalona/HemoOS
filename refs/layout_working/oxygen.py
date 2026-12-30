# A second oxygen solver for the layouts of scripts/rule_in_layout.jl, in Python, written to say
# beforehand what that script should print. It does not read HemoOS and shares no code with it.
#
#   python3 -I -B oxygen.py <seed> <layouts> <cell um> <default|measured> <first> <last> <cases.csv> [vessels.csv|-] [TF lengths]
#
# <first> and <last> pick the layouts worked; "150,350" as the last argument limits the TF lengths.
#
# It solves the same equations on the same kind of grid (refs/step3_notes.md):
#   K (P_xx + P_yy) = M0 P / (P + Pm) in the tissue; P = P_blood inside an open vessel; a clotted
#   vessel neither supplies nor consumes; nothing crosses the edge of the slice.
# A vessel is the set of cells whose centres it covers and its wall lies on their faces, half a cell
# from the centre of the tissue cell beside it (so a supplying neighbour counts twice). Red-black
# over-relaxation; each cell update solves that cell's equation exactly.
#
# The file it writes has the columns of results/step3_layout_cases.csv. Needs numpy.
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))    # layout.py lies beside this file
import layout as L

RULE_LENGTHS = (100, 200, 400, 800)
# what scripts/rule_in_array.jl prints for the rule, with all digits (refs/array_measured_more_draws_working/thresholds.txt)
RULE_THR = (19.37474745751947, 36.96184389330775, 71.71259287594269, 140.07702507618788)
TF_LENGTHS = (100, 150, 200, 250, 300, 350, 400, 500, 600)
OXYGEN = {  # D m^2/s, alpha mol/(m^3 mmHg), M0 mol/(m^3 s), Pm mmHg, P_blood mmHg
    "default": (1.75e-9, 1.06e-3, 7.4e-3, 2.5, 60.0),
    "measured": (1.75e-9, 1.06e-3, 10.7 * 1.06e-3, 2.5, 26.0),
}
P_HYPOXIA = 7.0
P_NECROSIS = 0.7


def threshold(length):
    k = 0
    for i, v in enumerate(RULE_LENGTHS):
        if v <= length:
            k = i
    k = min(max(k, 0), len(RULE_LENGTHS) - 2)
    return RULE_THR[k] + (RULE_THR[k + 1] - RULE_THR[k]) * (length - RULE_LENGTHS[k]) / (RULE_LENGTHS[k + 1] - RULE_LENGTHS[k])


def nearest2(points, n, h):
    c = np.arange(n, dtype=np.int64) * h + h // 2
    d2 = np.full((n, n), np.iinfo(np.int64).max, dtype=np.int64)
    for (vx, vy) in points:
        d = ((c - vx) ** 2)[:, None] + ((c - vy) ** 2)[None, :]
        np.minimum(d2, d, out=d2)
    return d2


def solve(lay, blocked, h, oxygen, tol=1e-7, maxiter=200000, omega=None):
    "Steady oxygen pressure (mmHg) on the slice; returns P, the supplying cells, the inert cells, sweeps."
    D, alpha, M0, Pm, Pb = OXYGEN[oxygen]
    n = lay["side"] // h
    c = np.arange(n, dtype=np.int64) * h + h // 2
    source = np.zeros((n, n), dtype=bool)
    inert = np.zeros((n, n), dtype=bool)
    for k, (vx, vy) in enumerate(lay["vessels"]):
        i0 = max(0, (vx - L.RADIUS) // h - 1); i1 = min(n, (vx + L.RADIUS) // h + 2)
        j0 = max(0, (vy - L.RADIUS) // h - 1); j1 = min(n, (vy + L.RADIUS) // h + 2)
        disc = ((c[i0:i1] - vx) ** 2)[:, None] + ((c[j0:j1] - vy) ** 2)[None, :] <= L.RADIUS ** 2
        (inert if blocked[k] else source)[i0:i1, j0:j1] |= disc
    tissue = ~source & ~inert
    cons = M0 / (D * alpha) * (h * 1e-6) ** 2            # consumption term of one cell, mmHg
    if omega is None:
        omega = {("default", 4): 1.93, ("measured", 4): 1.90, ("default", 2): 1.96, ("measured", 2): 1.95}.get((oxygen, h), 1.9)
    # weights of the four neighbours: 0 outside the slice, 2 for a supplying cell, 1 otherwise
    w = np.where(source, 2.0, 1.0)
    P = np.zeros((n + 2, n + 2))
    W = np.zeros((n + 2, n + 2))
    W[1:-1, 1:-1] = w
    P[1:-1, 1:-1] = np.where(source, Pb, 0.5 * Pb)
    subs = []
    for a, b in ((0, 0), (1, 1), (0, 1), (1, 0)):         # one colour, then the other
        me = (slice(1 + a, n + 1, 2), slice(1 + b, n + 1, 2))
        nb = [(slice(a, n, 2), me[1]), (slice(2 + a, n + 2, 2), me[1]), (me[0], slice(b, n, 2)), (me[0], slice(2 + b, n + 2, 2))]
        wn = [W[s].copy() for s in nb]
        tot = wn[0] + wn[1] + wn[2] + wn[3]
        inner = (slice(a, n, 2), slice(b, n, 2))
        subs.append((me, nb, wn, tot, tissue[inner], source[inner]))
    sweeps = 0
    while sweeps < maxiter:
        sweeps += 1
        change = 0.0
        for me, nb, wn, tot, tis, src in subs:
            S = wn[0] * P[nb[0]] + wn[1] * P[nb[1]] + wn[2] * P[nb[2]] + wn[3] * P[nb[3]]
            bb = tot * Pm + cons - S
            target = np.where(tis, (-bb + np.sqrt(bb * bb + 4.0 * tot * S * Pm)) / (2.0 * tot), S / tot)
            old = P[me]
            new = np.maximum(0.0, old + omega * (target - old))
            new = np.where(src, old, new)
            d = float(np.max(np.abs(new - old)))
            if d > change:
                change = d
            P[me] = new
        if change <= tol:
            break
    else:
        raise RuntimeError("the solve did not converge")
    return P[1:-1, 1:-1], source, inert, tissue, sweeps


def cases(lay, h, oxygen, which=None):
    "Rows with the columns of step3_layout_cases.csv for one layout: every vessel open, then each TF length."
    n = lay["side"] // h
    c = np.arange(n, dtype=np.int64) * h + h // 2
    inwin = (c > L.MARGIN) & (c < lay["side"] - L.MARGIN)
    win = np.outer(inwin, inwin)
    d2 = nearest2(lay["vessels"], n, h)
    near2 = (80 + L.RADIUS) ** 2
    far2 = (120 + L.RADIUS) ** 2
    cls = np.where(d2 > far2, 3, np.where(d2 > near2, 2, 1))
    scored = [L.MARGIN < vx < lay["side"] - L.MARGIN and L.MARGIN < vy < lay["side"] - L.MARGIN for (vx, vy) in lay["vessels"]]
    rows = []
    base = None
    for length in (0,) + TF_LENGTHS:
        if which is not None and length != 0 and length not in which:
            continue
        blocked = [False] * len(lay["vessels"]) if length == 0 else [s < threshold(length) for s in lay["shear"]]
        P, source, inert, tissue, sweeps = solve(lay, blocked, h, oxygen)
        nec = tissue & (P < P_NECROSIS)
        hyp = tissue & ~nec & (P < P_HYPOXIA)
        if length == 0:
            base = nec
        added = nec & ~base
        d2open = nearest2([v for v, b in zip(lay["vessels"], blocked) if not b], n, h)
        count = lambda m: [int((m & win & (cls == k)).sum()) for k in (1, 2, 3)]
        rows.append([length, len(lay["vessels"]), sum(scored), sum(blocked), sum(1 for b, s in zip(blocked, scored) if b and s), int(win.sum()),
                     int((d2open[win] > near2).sum()), int((d2open[win] > far2).sum())] + count(tissue) + count(nec) + count(hyp) + count(added) + [sweeps])
    return rows


HEADER = ("layout,tf_length_um,vessels,scored_vessels,blocked,blocked_scored,scored_cells,beyond80_of_open_cells,beyond120_of_open_cells,"
          "tissue_within80,tissue_80to120,tissue_beyond120,necrotic_within80,necrotic_80to120,necrotic_beyond120,"
          "hypoxic_within80,hypoxic_80to120,hypoxic_beyond120,added_within80,added_80to120,added_beyond120,sweeps")

if __name__ == "__main__":
    seed, count, h, oxygen, first, last = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], int(sys.argv[5]), int(sys.argv[6])
    lays = L.layouts(count, seed=seed)
    if len(sys.argv) > 8 and sys.argv[8] != "-":
        with open(sys.argv[8], "w") as io:
            io.write("layout,kind,x_um,y_um,scored,shear_per_s\n")
            for p, lay in enumerate(lays, 1):
                for (x, y) in lay["discs"]:
                    io.write("%d,disc,%d,%d,,\n" % (p, x, y))
                for (x, y), s in zip(lay["vessels"], lay["shear"]):
                    sc = 1 if (L.MARGIN < x < lay["side"] - L.MARGIN and L.MARGIN < y < lay["side"] - L.MARGIN) else 0
                    io.write("%d,vessel,%d,%d,%d,%r\n" % (p, x, y, sc, s))
    which = [int(v) for v in sys.argv[9].split(",")] if len(sys.argv) > 9 else None
    with open(sys.argv[7], "w") as io:
        io.write(HEADER + "\n")
        for p in range(first, last + 1):
            for row in cases(lays[p - 1], h, oxygen, which):
                io.write(",".join(str(v) for v in [p] + row) + "\n")
                io.flush()
