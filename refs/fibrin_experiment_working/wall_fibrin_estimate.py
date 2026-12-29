"""
A separate estimate of the fibrin at the walls of the experiment's channel, made before the
run with `slower=10` (refs/fibrin_slower_prediction.md, section 3.3).

    python3 -I -B refs/fibrin_experiment_working/wall_fibrin_estimate.py
    python3 -I -B refs/fibrin_experiment_working/wall_fibrin_estimate.py fine

It is not the model of src/fibrin.jl and runs none of its code. It solves the steady state of
the same equations with no gel, by marching along the channel:

    u(y) dA/dx = D_A d2A/dy2            thrombin, released at J over 0..L through the wall y = 0
    u(y) dF/dx = D_F d2F/dy2 - R        fibrinogen
    u(y) dP/dx = D_P d2P/dy2 + R        fibrin
    R = kcat A F / (Km + F)

with u(y) = shear * y * (1 - y/H), no other flux through the walls, and nothing diffusing along
the channel. The constants are those of src/fibrin.jl and src/surface.jl. In the model a gel
starts where the fibrin in a cell at a wall reaches theta * F0, so the largest fibrin in the
first um at a wall, with no gel, says whether a gel would start.

`fine` repeats the two lowest releases on a grid twice as fine each way.
"""
import sys
import numpy as np

H = 50.0          # um, channel height
L = 250.0         # um, release stretch
X_END = 750.0     # um, end of the computed channel, from the start of the stretch
WINDOW = 500.0    # um, the stretch and as much again: where the gel is read
D_A = 64.7        # um^2/s, thrombin (6.47e-11 m^2/s)
D_F = 24.7        # um^2/s, fibrinogen
D_P = 15.0        # um^2/s, fibrin before it gels
KCAT = 84.0       # 1/s
KM = 7.2          # uM
F0 = 9.0          # uM
THETA = 0.2
GEL = THETA * F0  # uM
SHEARS = (10.0, 25.0, 50.0, 100.0)
FIRST_RUN_THROMBIN = (29.6, 21.4, 16.8, 13.2)                        # nM, printed by the first run
FIRST_RUN_GEL = {10.0: True, 25.0: False, 50.0: False, 100.0: False}  # at the release 1e-13


def thomas(lo, di, up, rhs):
    n = len(di)
    c = np.empty(n)
    d = np.empty(n)
    c[0] = up[0] / di[0]
    d[0] = rhs[0] / di[0]
    for i in range(1, n):
        m = di[i] - lo[i] * c[i - 1]
        c[i] = up[i] / m
        d[i] = (rhs[i] - lo[i] * d[i - 1]) / m
    x = np.empty(n)
    x[-1] = d[-1]
    for i in range(n - 2, -1, -1):
        x[i] = d[i] - c[i] * x[i + 1]
    return x


def march(shear, flux_lit, kcat, ny, dx):
    """flux_lit in nmol/um^2/s. Along the channel: wall thrombin (nM), fibrin in the first um at each wall (uM)."""
    J = flux_lit * 1e15                  # nM*um/s: 1 nmol/um^2/s is 1e15 nM*um/s
    dy = H / ny
    y = (np.arange(ny) + 0.5) * dy
    u = shear * y * (1 - y / H)
    A = np.zeros(ny)                     # nM
    F = np.full(ny, F0)                  # uM
    P = np.zeros(ny)                     # uM
    n1 = max(1, int(round(1.0 / dy)))    # cells in the first um, which is the model's cell at the wall

    def step(c, D, src, lin):
        # u (c1 - c)/dx = D c1'' + src - lin c1, with no flux through either wall
        r = D * dx / dy**2
        lo = np.full(ny, -r)
        up = np.full(ny, -r)
        di = u + 2 * r + lin * dx
        di[0] -= r
        di[-1] -= r
        return thomas(lo, di, up, u * c + src * dx)

    xs, wall_a, bottom, top = [], [], [], []
    for n in range(int(round(X_END / dx))):
        x = (n + 1) * dx
        on = x <= L + 1e-9
        src = np.zeros(ny)
        if on:
            src[0] = J / dy
        A = step(A, D_A, src, np.zeros(ny))
        k = kcat * 1e-3 * A / (KM + F)   # 1/s on F; A in nM, F in uM
        F1 = step(F, D_F, np.zeros(ny), k)
        P = step(P, D_P, k * F1, np.zeros(ny))
        F = F1
        xs.append(x)
        wall_a.append(A[0] + (J * dy / (2 * D_A) if on else 0.0))
        bottom.append(P[:n1].mean())
        top.append(P[-n1:].mean())
    return np.array(xs), np.array(wall_a), np.array(bottom), np.array(top)


def table(kcat, releases, ny, dx):
    rows = {}
    print("  shear  release   window 0-%d um     whole wall, to %d um    opposite wall   a gel would start" % (WINDOW, X_END))
    print("  1/s              uM     % of F0     uM     % of F0          uM")
    for flux in releases:
        for s in SHEARS:
            xs, wa, bp, tp = march(s, flux, kcat, ny, dx)
            w, e, o = bp[xs <= WINDOW + 1e-9].max(), bp.max(), tp.max()
            rows[(s, flux)] = (w, e, o, wa[xs <= L + 1e-9].max())
            where = "yes, in the window" if w >= GEL else "yes, after the window only" if e >= GEL else "yes, at the opposite wall only" if o >= GEL else "no"
            print("  %-6s %-9s %-6s %-11s %-6s %-16s %-15s %s"
                  % ("%.1f" % s, "%g" % flux, "%.2f" % w, "%.1f" % (100 * w / F0), "%.2f" % e, "%.1f" % (100 * e / F0), "%.2f" % o, where))
    return rows


def main():
    fine = len(sys.argv) > 1 and sys.argv[1] == "fine"
    ny, dx = (400, 0.25) if fine else (200, 0.5)
    releases = (1e-14, 1e-13) if fine else (1e-14, 1e-13, 1e-12, 1e-11)
    print("Steady state with no gel, by marching along the channel. Not the model's code.")
    print("grid: %d cells across (%g um each), steps of %g um along%s" % (ny, H / ny, dx, "   [the fine grid; two releases]" if fine else ""))
    print("gel point: fibrin %.1f uM in the cell at a wall (%.0f%% of the fibrinogen, %.1f uM)" % (GEL, 100 * THETA, F0))
    print()
    print("Largest fibrin in the first um at the releasing wall, the model's constants (kcat %.0f 1/s):" % KCAT)
    rows = table(KCAT, releases, ny, dx)
    print()
    thr = [rows[(s, 1e-13)][3] for s in SHEARS]
    print("Checks against what the first run of the model printed")
    print("  thrombin alone at the wall, largest over the release stretch, release 1e-13, nM: "
          + ", ".join("%.1f" % t for t in thr) + "; the model: " + ", ".join("%.1f" % t for t in FIRST_RUN_THROMBIN))
    print("    largest difference: %.1f%%" % max(100 * abs(t / m - 1) for t, m in zip(thr, FIRST_RUN_THROMBIN)))
    right = sum((rows[(s, 1e-13)][1] >= GEL or rows[(s, 1e-13)][2] >= GEL) == FIRST_RUN_GEL[s] for s in SHEARS)
    print("  gel or no gel at the release 1e-13, as in the first run (gel at 10 1/s, none at 25, 50, 100): %d of 4" % right)
    near = rows[(25.0, 1e-13)]
    print("    at 25 1/s the estimate is close to the line: %.0f%% of the gel point in the window, %.0f%% at the end of the wall"
          % (100 * near[0] / GEL, 100 * near[1] / GEL))
    print()
    if not fine:
        print("With a tenth of kcat (8.4 1/s), at ten times each release:")
        slow = table(KCAT / 10, (1e-13, 1e-12, 1e-11), ny, dx)
        worst = max(abs(slow[(s, f)][i] - rows[(s, g)][i]) for s in SHEARS for f, g in ((1e-13, 1e-14), (1e-12, 1e-13), (1e-11, 1e-12)) for i in range(3))
        print("  largest difference from the rows above at a tenth of the release: %.1e uM (a tenth of the rate is a tenth of the release here too)" % worst)
        print()
    open_row = rows[(10.0, 1e-14)]
    print("The one open row of the run with slower=10 (10 1/s, release 1e-13; here: the model's constants at 1e-14)")
    print("  fibrin at the releasing wall: %.2f uM in the window, %.2f uM over the whole wall; the gel point is %.1f uM"
          % (open_row[0], open_row[1], GEL))
    print("  that is %.0f%% of the gel point; a gel would need %.1f times as much" % (100 * open_row[1] / GEL, GEL / open_row[1]))
    print("  expected: no gel")
    print()
    print("What the csv files should show in the column wall_fibrin_percent_of_fibrinogen, if this estimate is right")
    print("  (the column is the largest fibrin in the cells along the releasing wall, as a share of the fibrinogen; it means this only in runs with no gel)")
    print("  first run, release 1e-13, at 25, 50, 100 1/s: " + ", ".join("%.1f" % (100 * rows[(s, 1e-13)][1] / F0) for s in SHEARS[1:]))
    print("  run with slower=10, release 1e-13, at 10, 25, 50, 100 1/s: " + ", ".join("%.1f" % (100 * rows[(s, 1e-14)][1] / F0) for s in SHEARS))
    print("  run with slower=10, release 1e-12, at 25, 50, 100 1/s: the first run's three figures")


main()
