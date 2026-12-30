# Geometry only: which settings of the layouts give the three distances measured in tissue.
# Every setting is tried on the 12 layouts of the run (the seed of layout.py), on cells of 4 um.
# No oxygen is computed. The list is sorted by the summed relative distance from the three values.
#
#   python3 -I -B settings_search.py
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))    # layout.py lies beside this file
import layout as L
target = (22.3, 12.3, 123.4)
out = []
for discs in (5, 6):
    for radius in (250, 260, 270, 280):
        for draws in (380, 400, 420, 440):
            lays = L.layouts(12, discs=discs, disc_radius=radius, draws=draws)
            q = [L.geometry(lay, h=4) for lay in lays]
            m = lambda key: sum(r[key] for r in q) / len(q)
            v = (m("dlf80"), m("dlf120"), m("icd_mean"))
            score = abs(v[0] - target[0]) / 22.3 + abs(v[1] - target[1]) / 12.3 + abs(v[2] - target[2]) / 123.4
            out.append((score, discs, radius, draws, v, m("icd_sd"), m("density")))
out.sort()
print("tissue (Mayer et al. 2012, figure 5): beyond 80: 22.3  beyond 120: 12.3  ICD 123.4  SD 133.8")
for s, discs, radius, draws, v, sd, dens in out:
    print("discs %d radius %3d draws %3d | beyond 80: %5.1f  beyond 120: %5.1f  ICD %6.1f  SD %5.1f  per mm2 %5.1f | score %.3f" % (
        discs, radius, draws, v[0], v[1], v[2], sd, dens, s))
