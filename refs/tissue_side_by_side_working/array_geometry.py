# Three measures of a hexagonal array of parallel vessels, as Mayer et al. (Int J Oncol 2012)
# define them for tissue sections. Used in refs/tissue_side_by_side.md, section 6.
#
#   python3 -I -B refs/tissue_side_by_side_working/array_geometry.py
#       the measures of the five arrays of the saved runs, and of arrays at other spacings
#
#   python3 -I -B refs/tissue_side_by_side_working/array_geometry.py match ICD 100 DLF80 12.5 0
#       for each value after a measure's name (ICD in um, DLF80 and DLF120 in %), the spacing of
#       the regular array that has that value
#
# For vessels of radius r on a hexagonal lattice of spacing s, the territory of a vessel is a
# regular hexagon of area (sqrt(3)/2) s^2, with its edges s/2 and its corners s/sqrt(3) from the
# centre.
#   ICD    the diameter of the circle whose area is that of the territory less the vessel itself
#   DLF80  the share of the area that is more than 80 um from the wall of the nearest vessel
#   DLF120 the same for 120 um
# Each share is computed twice, by a formula and by counting points of a fine grid, and the two
# must agree. Standard library only; a few seconds.
import math
import sys

R_VESSEL = 10.0
SPACINGS = [78.0, 140.0, 180.0, 220.0, 240.0]
OTHERS = [60.0, 100.0, 120.0, 160.0, 200.0, 260.0, 280.0, 300.0, 350.0, 400.0]
REACH = {"DLF80": 80.0, "DLF120": 120.0}
HEAD = "| Spacing (um) | ICD (um) | DLF80 (%) | DLF120 (%) | farthest point from a vessel wall (um) |"


def beyond_formula(s, rho):
    """Share of the hexagon that is farther than rho from its centre."""
    a, big = s / 2.0, s / math.sqrt(3.0)
    area = math.sqrt(3.0) / 2.0 * s * s
    if rho >= big:
        return 0.0
    if rho <= a:
        return (area - math.pi * rho * rho) / area
    th = math.acos(a / rho)
    inside = math.pi * rho * rho - 6.0 * rho * rho * (th - math.sin(th) * math.cos(th))
    return (area - inside) / area


def beyond_grid(s, rho, n=1200):
    """The same by counting: points of a grid in one territory, nearest centre is the origin."""
    a = s / 2.0
    big = s / math.sqrt(3.0)
    h = 2.0 * big / n
    far = total = 0
    for i in range(n):
        x = -big + (i + 0.5) * h
        for j in range(n):
            y = -big + (j + 0.5) * h
            # inside the hexagon with two edges at x = +a and x = -a
            if abs(x) <= a and abs(0.5 * x + math.sqrt(3.0) / 2.0 * y) <= a and abs(0.5 * x - math.sqrt(3.0) / 2.0 * y) <= a:
                total += 1
                if x * x + y * y > rho * rho:
                    far += 1
    return far / total


def icd(s):
    """Diameter of the circle with the area of one territory less the vessel (um)."""
    area = math.sqrt(3.0) / 2.0 * s * s
    return math.sqrt(4.0 * (area - math.pi * R_VESSEL ** 2) / math.pi)


def dlf(s, d):
    """Share of the territory more than d from the vessel wall (%)."""
    return 100.0 * beyond_formula(s, d + R_VESSEL)


def row(s):
    return "| %d | %.1f | %.1f | %.1f | %.1f |" % (s, icd(s), dlf(s, 80.0), dlf(s, 120.0), s / math.sqrt(3.0) - R_VESSEL)


def tables():
    print(HEAD)
    print("|---|---|---|---|---|")
    worst = 0.0
    for s in SPACINGS:
        for d in (80.0, 120.0):
            worst = max(worst, abs(beyond_formula(s, d + R_VESSEL) - beyond_grid(s, d + R_VESSEL)))
        print(row(s))
    print("largest difference between the formula and the grid count: %.2f points of a percent" % (100.0 * worst))
    assert worst < 0.002, "the formula and the grid count disagree"
    print()
    print("Arrays at other spacings (not run), for turning a tissue value into a spacing:")
    print()
    print(HEAD.replace("| Spacing (um) |", "| Spacing, not run (um) |"))
    print("|---|---|---|---|---|")
    worst = 0.0
    for s in OTHERS:
        for d in (80.0, 120.0):
            worst = max(worst, abs(beyond_formula(s, d + R_VESSEL) - beyond_grid(s, d + R_VESSEL, 600)))
        print(row(s))
    print("largest difference there, on a coarser grid: %.2f points of a percent" % (100.0 * worst))
    assert worst < 0.002, "the formula and the grid count disagree"
    print()
    print("A regular array has no tissue farther than 80 um from a vessel wall up to a spacing of %.1f um," % (math.sqrt(3.0) * (80.0 + R_VESSEL)))
    print("and none farther than 120 um up to %.1f um." % (math.sqrt(3.0) * (120.0 + R_VESSEL)))


def spacing_for_icd(value):
    """Spacing of the array whose ICD is value (um): the definition of ICD turned round."""
    return math.sqrt((math.pi * value * value / 4.0 + math.pi * R_VESSEL ** 2) * 2.0 / math.sqrt(3.0))


def spacing_for_dlf(value, d):
    """Spacing of the array whose share beyond d is value (%), by halving the interval."""
    lo = math.sqrt(3.0) * (d + R_VESSEL)      # up to here the share is zero
    hi = 100000.0
    assert 0.0 < value < dlf(hi, d), "a share must be above 0 and below 100%"
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if dlf(mid, d) < value:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def match(words):
    measure = None
    for w in words:
        if w in ("ICD", "DLF80", "DLF120"):
            measure = w
            continue
        assert measure is not None, "name a measure first: ICD, DLF80 or DLF120"
        v = float(w)
        if measure == "ICD":
            s = spacing_for_icd(v)
            assert abs(icd(s) - v) < 1e-6
            print("ICD %s um: a regular array %.1f um apart" % (w, s))
        elif v == 0.0:
            print("%s 0%%: every regular array up to %.1f um apart" % (measure, math.sqrt(3.0) * (REACH[measure] + R_VESSEL)))
        else:
            s = spacing_for_dlf(v, REACH[measure])
            assert abs(dlf(s, REACH[measure]) - v) < 1e-6
            print("%s %s%%: a regular array %.1f um apart" % (measure, w, s))


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "match":
        match(sys.argv[2:])
    else:
        tables()
