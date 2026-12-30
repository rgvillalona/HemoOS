# The vessel layouts of scripts/rule_in_layout.jl, built a second time in Python.
#
# Everything that decides a layout is whole-number arithmetic on one stream of numbers from the
# generator the Julia scripts use, so the two programs must agree vessel for vessel.
#
#   python3 -I -B layout.py geometry [layouts]
#
# Lengths in um. Needs numpy.
import math
import sys

import numpy as np

MASK = (1 << 64) - 1


class Lcg:
    "The generator of scripts/rule_in_array.jl: one multiply and add modulo 2^64 per value."

    def __init__(self, seed, discard=20):
        self.state = seed & MASK
        for _ in range(discard):
            self.uniform()

    def uniform(self):
        self.state = (self.state * 0x5851F42D4C957F2D + 0x14057B7EF767814F) & MASK
        return ((self.state >> 11) + 0.5) / 9007199254740992.0

    def below(self, n):
        "A whole number from 0 to n - 1."
        return int(math.floor(self.uniform() * n))

    def normal(self):
        u1 = self.uniform()
        u2 = self.uniform()
        return math.sqrt(-2.0 * math.log(u1)) * math.cos(2.0 * math.pi * u2)


# --- what a layout is -------------------------------------------------------------------------
SEED = 20261230           # the layouts of the run
SIDE = 2000               # side of the slice of tissue
STEP = 4                  # centres of vessels and of vessel-free discs lie at 4 k + 2
MARGIN = 200              # tissue this close to the edge of the slice is not scored
RADIUS = 10               # vessel radius
CORE = 40                 # no two vessel centres closer than this
DISCS = 5                 # vessel-free discs in a slice
DISC_RADIUS = 260
DISC_GAP = 40             # least distance between the edges of two discs
DRAWS = 400               # vessel centres drawn, 100 per mm^2 of slice; those inside a disc are dropped
MEAN_SHEAR = 77.0
CV_SHEAR = 0.7
TRIES = 200000


def build(g, side=SIDE, discs=DISCS, disc_radius=DISC_RADIUS, draws=DRAWS):
    "One layout from the stream: the discs, then the vessels, then one shear rate per vessel."
    n = side // STEP
    lo = 3                                    # a vessel lies whole inside the slice
    span = n - 2 * lo
    sigma = math.sqrt(math.log(1.0 + CV_SHEAR ** 2))
    mu = math.log(MEAN_SHEAR) - sigma ** 2 / 2.0
    centres = []
    apart2 = (2 * disc_radius + DISC_GAP) ** 2
    tries = 0
    while len(centres) < discs:
        tries += 1
        if tries > TRIES:
            raise RuntimeError("the vessel-free discs could not be placed")
        x = STEP * g.below(n) + 2
        y = STEP * g.below(n) + 2
        if all((x - a) ** 2 + (y - b) ** 2 >= apart2 for (a, b) in centres):
            centres.append((x, y))
    vessels = []
    cells = {}
    made = 0
    tries = 0
    r2 = disc_radius ** 2
    while made < draws:
        tries += 1
        if tries > TRIES:
            raise RuntimeError("the vessels could not be placed")
        x = STEP * (lo + g.below(span)) + 2
        y = STEP * (lo + g.below(span)) + 2
        ci, cj = x // CORE, y // CORE
        near = False
        for a in (ci - 1, ci, ci + 1):
            for b in (cj - 1, cj, cj + 1):
                for (vx, vy) in cells.get((a, b), ()):
                    if (x - vx) ** 2 + (y - vy) ** 2 < CORE ** 2:
                        near = True
        if near:
            continue                          # too close to a vessel: drawn again, not counted
        made += 1
        if any((x - a) ** 2 + (y - b) ** 2 <= r2 for (a, b) in centres):
            continue                          # inside a vessel-free disc: dropped
        vessels.append((x, y))
        cells.setdefault((ci, cj), []).append((x, y))
    shear = [math.exp(mu + sigma * g.normal()) for _ in vessels]
    return {"discs": centres, "vessels": vessels, "shear": shear, "side": side, "disc_radius": disc_radius}


def geometry(lay, h=2):
    """Distances as Mayer et al. 2012 define them, on the grid of the oxygen model.

    Returns a dict; `d2` is the squared distance (um^2, whole numbers) from each cell centre to the
    nearest vessel centre and `owner` the index of that vessel (the first one, where two tie)."""
    side = lay["side"]
    n = side // h
    c = np.arange(n, dtype=np.int64) * h + h // 2            # cell centres: 1, 3, 5, ... for h = 2
    d2 = np.full((n, n), np.iinfo(np.int64).max, dtype=np.int64)
    owner = np.full((n, n), -1, dtype=np.int32)
    for k, (vx, vy) in enumerate(lay["vessels"]):
        d = ((c - vx) ** 2)[:, None] + ((c - vy) ** 2)[None, :]
        m = d < d2
        d2[m] = d[m]
        owner[m] = k
    inwin = (c > MARGIN) & (c < side - MARGIN)
    win = np.outer(inwin, inwin)
    nwin = int(win.sum())
    beyond80 = int((d2[win] > (80 + RADIUS) ** 2).sum())
    beyond120 = int((d2[win] > (120 + RADIUS) ** 2).sum())
    territory = np.bincount(owner.ravel(), minlength=len(lay["vessels"]))
    lumen = np.bincount(owner[d2 <= RADIUS ** 2].ravel(), minlength=len(lay["vessels"]))
    scored = [k for k, (vx, vy) in enumerate(lay["vessels"])
              if MARGIN < vx < side - MARGIN and MARGIN < vy < side - MARGIN]
    icd = [2.0 * math.sqrt((int(territory[k]) - int(lumen[k])) * h * h / math.pi) for k in scored]
    mean = sum(icd) / len(icd)
    sd = math.sqrt(sum((v - mean) ** 2 for v in icd) / (len(icd) - 1))
    return {"d2": d2, "owner": owner, "win": win, "cells": nwin, "beyond80": beyond80, "beyond120": beyond120,
            "dlf80": 100.0 * beyond80 / nwin, "dlf120": 100.0 * beyond120 / nwin, "scored": scored,
            "icd_mean": mean, "icd_sd": sd, "lumen_cells": sorted(set(int(v) for v in lumen)),
            "density": 1e6 * len(scored) / (side - 2 * MARGIN) ** 2, "farthest": math.sqrt(float(d2[win].max()))}


def layouts(count, seed=SEED, **kw):
    g = Lcg(seed)
    return [build(g, **kw) for _ in range(count)]


if __name__ == "__main__":
    count = int(sys.argv[2]) if len(sys.argv) > 2 else 12
    kw = {}
    for a in sys.argv[3:]:
        key, val = a.split("=")
        kw[key] = int(val)
    rows = []
    print("layout  discs  vessels  scored  per mm2  beyond 80 um %  beyond 120 um %  ICD mean um  ICD SD um  farthest um")
    for i, lay in enumerate(layouts(count, **kw), 1):
        q = geometry(lay)
        rows.append(q)
        print("%4d    %3d    %5d   %5d   %6.1f   %10.1f      %10.1f      %9.1f   %8.1f   %8.0f" % (
            i, len(lay["discs"]), len(lay["vessels"]), len(q["scored"]), q["density"], q["dlf80"], q["dlf120"],
            q["icd_mean"], q["icd_sd"], q["farthest"]))
    f = lambda key: sum(r[key] for r in rows) / len(rows)
    print("mean                           %6.1f   %10.1f      %10.1f      %9.1f   %8.1f" % (
        f("density"), f("dlf80"), f("dlf120"), f("icd_mean"), f("icd_sd")))
    print("range                                   %5.1f-%4.1f       %5.1f-%4.1f      %5.1f-%5.1f" % (
        min(r["dlf80"] for r in rows), max(r["dlf80"] for r in rows), min(r["dlf120"] for r in rows),
        max(r["dlf120"] for r in rows), min(r["icd_mean"] for r in rows), max(r["icd_mean"] for r in rows)))
    print("tissue (Mayer et al. 2012, figure 5, line of the box)   22.3            12.3          123.4      133.8")
    print("lumen cells per vessel:", sorted(set(v for r in rows for v in r["lumen_cells"])))
