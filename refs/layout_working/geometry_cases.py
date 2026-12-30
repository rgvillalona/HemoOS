# The columns of results/step3_layout_cases.csv that need no oxygen: which vessels the rule blocks, and
# the tissue by its distance from a vessel and from an OPEN vessel. Whole-number arithmetic throughout,
# so scripts/rule_in_layout.jl must give the same numbers on the same cells.
#
#   python3 -I -B geometry_cases.py <seed> <layouts> <cell um> <cases.csv>
#
# Also prints how near a shear rate comes to a threshold: a vessel that near could fall on the other
# side on another machine.
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))    # layout.py and oxygen.py lie beside this file
import layout as L
import oxygen as O

COLUMNS = ("layout,tf_length_um,vessels,scored_vessels,blocked,blocked_scored,scored_cells,beyond80_of_open_cells,beyond120_of_open_cells,"
           "tissue_within80,tissue_80to120,tissue_beyond120")


def within(points, reach2, n, h):
    "The cells whose centres lie within sqrt(reach2) um of one of the points (centre to centre)."
    c = np.arange(n, dtype=np.int64) * h + h // 2
    m = np.zeros((n, n), dtype=bool)
    reach = int(reach2 ** 0.5) + h
    for (vx, vy) in points:
        i0 = max(0, (vx - reach) // h - 1); i1 = min(n, (vx + reach) // h + 2)
        j0 = max(0, (vy - reach) // h - 1); j1 = min(n, (vy + reach) // h + 2)
        m[i0:i1, j0:j1] |= ((c[i0:i1] - vx) ** 2)[:, None] + ((c[j0:j1] - vy) ** 2)[None, :] <= reach2
    return m


if __name__ == "__main__":
    seed, count, h, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    near2, far2 = (80 + L.RADIUS) ** 2, (120 + L.RADIUS) ** 2
    nearest_gap = (1.0, None)
    with open(out, "w") as io:
        io.write(COLUMNS + "\n")
        for p, lay in enumerate(L.layouts(count, seed=seed), 1):
            side = lay["side"]
            n = side // h
            c = np.arange(n, dtype=np.int64) * h + h // 2
            inwin = (c > L.MARGIN) & (c < side - L.MARGIN)
            win = np.outer(inwin, inwin)
            cells = int(win.sum())
            scored = [L.MARGIN < vx < side - L.MARGIN and L.MARGIN < vy < side - L.MARGIN for (vx, vy) in lay["vessels"]]
            tissue = ~within(lay["vessels"], L.RADIUS ** 2, n, h) & win
            w80 = within(lay["vessels"], near2, n, h)
            w120 = within(lay["vessels"], far2, n, h)
            t = [int((tissue & w80).sum()), int((tissue & ~w80 & w120).sum()), int((tissue & ~w120).sum())]
            for length in (0,) + O.TF_LENGTHS:
                thr = O.threshold(length) if length else 0.0
                blocked = [length != 0 and s < thr for s in lay["shear"]]
                if length:
                    for k, s in enumerate(lay["shear"]):
                        gap = abs(s - thr) / thr
                        if gap < nearest_gap[0]:
                            nearest_gap = (gap, (p, length, k + 1, s, thr))
                opened = [v for v, b in zip(lay["vessels"], blocked) if not b]
                b80 = cells - int((within(opened, near2, n, h) & win).sum())
                b120 = cells - int((within(opened, far2, n, h) & win).sum())
                io.write(",".join(str(v) for v in [p, length, len(lay["vessels"]), sum(scored), sum(blocked),
                                                   sum(1 for b, s in zip(blocked, scored) if b and s), cells, b80, b120] + t) + "\n")
    gap, (p, length, k, s, thr) = nearest_gap
    print("the shear rate nearest a threshold: layout %d, vessel %d, %.6f 1/s against %.6f 1/s at a TF length of %d um; apart by %.1e of the threshold"
          % (p, k, s, thr, length, gap))
