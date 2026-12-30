# What scripts/rule_in_layout.jl is expected to print in Parts 2 to 4, in the layout of its report.
#
#   python3 -I -B forecast.py <geometry.csv> <cases.csv> [<cases.csv> ...]
#
# <cases.csv>: files written by oxygen.py (the second solver). The oxygen percentages come from them.
# <geometry.csv>: the file written by geometry_cases.py on the cells of the run. The vessels blocked
#                 and the areas beyond 80 um and 120 um of an open vessel come from it; they need no
#                 oxygen and are exact.
import csv
import math
import sys

T = ("tissue_within80", "tissue_80to120", "tissue_beyond120")
N = ("necrotic_within80", "necrotic_80to120", "necrotic_beyond120")
H = ("hypoxic_within80", "hypoxic_80to120", "hypoxic_beyond120")
A = ("added_within80", "added_80to120", "added_beyond120")
RULE_LENGTHS = (100, 200, 400, 800)
RULE_THR = (19.37474745751947, 36.96184389330775, 71.71259287594269, 140.07702507618788)
SIGMA = math.sqrt(math.log(1.0 + 0.7 ** 2))
MU = math.log(77.0) - SIGMA ** 2 / 2.0


def threshold(length):
    k = min(max(i for i, v in enumerate(RULE_LENGTHS) if v <= length), len(RULE_LENGTHS) - 2)
    return RULE_THR[k] + (RULE_THR[k + 1] - RULE_THR[k]) * (length - RULE_LENGTHS[k]) / (RULE_LENGTHS[k + 1] - RULE_LENGTHS[k])


def share_below(shear):
    "The share of the log-normal shear rates below `shear`, by the formula the script uses."
    z = (math.log(shear) - MU) / SIGMA
    t = 1 / (1 + 0.2316419 * abs(z))
    tail = math.exp(-z * z / 2) / math.sqrt(2 * math.pi) * t * (0.319381530 + t * (-0.356563782 + t * (1.781477937 + t * (-1.821255978 + t * 1.330274429))))
    return 1 - tail if z >= 0 else tail


def read(paths):
    rows = {}
    for path in paths:
        with open(path, newline="") as io:
            for r in csv.DictReader(io):
                rows[(int(r["layout"]), int(r["tf_length_um"]))] = {k: int(v) for k, v in r.items()}
    return rows


r1 = lambda x: str(round(x, 1))
tot = lambda r, cols: sum(r[c] for c in cols)
pct = lambda a, b: 100.0 * a / b
avg = lambda v: sum(v) / len(v)
spread = lambda v: "%s (%s-%s)" % (r1(avg(v)), r1(min(v)), r1(max(v)))
pad = lambda s, n: str(s).ljust(n)

if __name__ == "__main__":
    geo = read(sys.argv[1:2])
    rows = read(sys.argv[2:])
    layouts = sorted({k[0] for k in rows})
    lengths = sorted({k[1] for k in rows if k[1] != 0})
    out = []
    say = out.append

    say("Part 2. Every vessel open")
    say("  layout  tissue necrotic  tissue hypoxic   necrotic, % of the tissue that lies               hypoxic, % of the same")
    say("          %                %                within 80 um   80 to 120 um   beyond 120 um       within 80 um   80 to 120 um   beyond 120 um")
    say("                                            of a vessel")
    for p in layouts:
        r = rows[(p, 0)]
        say("  " + pad(p, 7) + " " + pad(r1(pct(tot(r, N), tot(r, T))), 16) + " " + pad(r1(pct(tot(r, H), tot(r, T))), 16) + " "
            + pad(r1(pct(r[N[0]], r[T[0]])), 14) + " " + pad(r1(pct(r[N[1]], max(r[T[1]], 1))), 14) + " " + pad(r1(pct(r[N[2]], max(r[T[2]], 1))), 19) + " "
            + pad(r1(pct(r[H[0]], r[T[0]])), 14) + " " + pad(r1(pct(r[H[1]], max(r[T[1]], 1))), 14) + " " + r1(pct(r[H[2]], max(r[T[2]], 1))))
    open_nec = [pct(tot(rows[(p, 0)], N), tot(rows[(p, 0)], T)) for p in layouts]
    open_hyp = [pct(tot(rows[(p, 0)], H), tot(rows[(p, 0)], T)) for p in layouts]
    pooled = lambda cols, k: pct(sum(rows[(p, 0)][cols[k]] for p in layouts), sum(rows[(p, 0)][T[k]] for p in layouts))
    say("  all     " + pad(spread(open_nec), 16) + " " + pad(spread(open_hyp), 16))
    say("  the layouts taken together:               " + pad(r1(pooled(N, 0)), 14) + " " + pad(r1(pooled(N, 1)), 14) + " " + pad(r1(pooled(N, 2)), 19) + " "
        + pad(r1(pooled(H, 0)), 14) + " " + pad(r1(pooled(H, 1)), 14) + " " + r1(pooled(H, 2)))
    say("")
    say("Part 3. The rule applied to every vessel: mean over the %d layouts (lowest-highest)" % len(layouts))
    say("  TF length  threshold  expected share   vessels blocked        tissue necrotic        of it, added           tissue hypoxic")
    say("  um         1/s        below it, %      % of those scored      % of scored tissue     by clotting            %")
    blocked = {L: [pct(geo[(p, L)]["blocked_scored"], geo[(p, L)]["scored_vessels"]) for p in layouts] for L in lengths}
    nec = {L: [pct(tot(rows[(p, L)], N), tot(rows[(p, L)], T)) for p in layouts] for L in lengths}
    add = {L: [pct(tot(rows[(p, L)], A), tot(rows[(p, L)], T)) for p in layouts] for L in lengths}
    hyp = {L: [pct(tot(rows[(p, L)], H), tot(rows[(p, L)], T)) for p in layouts] for L in lengths}
    for L in lengths:
        thr = threshold(L)
        say("  " + pad(L, 10) + " " + pad(r1(thr), 10) + " " + pad(r1(100 * share_below(thr)), 16) + " " + pad(spread(blocked[L]), 22) + " "
            + pad(spread(nec[L]), 22) + " " + pad(spread(add[L]), 22) + " " + spread(hyp[L]))
    say("  (with every vessel open: tissue necrotic %s, tissue hypoxic %s)" % (spread(open_nec), spread(open_hyp)))
    say("")
    say("layout by layout: vessels blocked, % of those scored")
    say("  layout  " + " ".join(pad(L, 6) for L in lengths))
    for i, p in enumerate(layouts):
        say("  " + pad(p, 7) + " " + " ".join(pad(r1(blocked[L][i]), 6) for L in lengths))
    say("layout by layout: tissue necrotic, % of the scored tissue")
    say("  layout  open   " + " ".join(pad(L, 6) for L in lengths))
    for i, p in enumerate(layouts):
        say("  " + pad(p, 7) + " " + pad(r1(open_nec[i]), 6) + " " + " ".join(pad(r1(nec[L][i]), 6) for L in lengths))
    say("")
    say("Part 4. What a section cannot show, and where clotting kills")
    say("A section shows every vessel, clotted or not. The area farther than 80 um and than 120 um from a vessel that is OPEN:")
    say("  TF length  vessels blocked   area beyond 80 um of      area beyond 120 um of     of the tissue killed by clotting, the share that lay")
    say("  um         %                 an open vessel, %         an open vessel, %         within 80 um   80 to 120 um   beyond 120 um   of a vessel, %")
    o80 = lambda L: [pct(geo[(p, L)]["beyond80_of_open_cells"], geo[(p, L)]["scored_cells"]) for p in layouts]
    o120 = lambda L: [pct(geo[(p, L)]["beyond120_of_open_cells"], geo[(p, L)]["scored_cells"]) for p in layouts]
    say("  none       0.0               " + pad(spread(o80(0)), 25) + " " + spread(o120(0)))
    for L in lengths:
        t = sum(tot(rows[(p, L)], A) for p in layouts)
        part = ["-" if t == 0 else r1(pct(sum(rows[(p, L)][A[k]] for p in layouts), t)) for k in range(3)]
        say("  " + pad(L, 10) + " " + pad(r1(avg(blocked[L])), 17) + " " + pad(spread(o80(L)), 25) + " " + pad(spread(o120(L)), 25) + " "
            + pad(part[0], 14) + " " + pad(part[1], 14) + " " + part[2])
    print("\n".join(line.rstrip() for line in out))
