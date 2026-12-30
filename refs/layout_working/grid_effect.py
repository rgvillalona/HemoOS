# The same cases on cells of 2 um and of 4 um, in per cent: how much the cell size changes the answer.
#
#   python3 -I -B grid_effect.py <cases, 2 um> <cases, 4 um> [...more pairs]
import csv
import sys


def read(path):
    with open(path, newline="") as io:
        return {(r["layout"], r["tf_length_um"]): r for r in csv.DictReader(io)}


def shares(r):
    t = [int(r[c]) for c in ("tissue_within80", "tissue_80to120", "tissue_beyond120")]
    n = [int(r[c]) for c in ("necrotic_within80", "necrotic_80to120", "necrotic_beyond120")]
    h = [int(r[c]) for c in ("hypoxic_within80", "hypoxic_80to120", "hypoxic_beyond120")]
    a = [int(r[c]) for c in ("added_within80", "added_80to120", "added_beyond120")]
    w = int(r["scored_cells"])
    return {"necrotic": 100.0 * sum(n) / sum(t), "hypoxic": 100.0 * sum(h) / sum(t), "added": 100.0 * sum(a) / sum(t),
            "beyond 80 of open": 100.0 * int(r["beyond80_of_open_cells"]) / w, "beyond 120 of open": 100.0 * int(r["beyond120_of_open_cells"]) / w,
            "necrotic beyond 120": 100.0 * n[2] / max(t[2], 1), "hypoxic beyond 120": 100.0 * h[2] / max(t[2], 1),
            "necrotic 80 to 120": 100.0 * n[1] / max(t[1], 1), "hypoxic 80 to 120": 100.0 * h[1] / max(t[1], 1),
            "necrotic within 80": 100.0 * n[0] / max(t[0], 1), "hypoxic within 80": 100.0 * h[0] / max(t[0], 1),
            "added: share beyond 120": 100.0 * a[2] / max(sum(a), 1), "added: share 80 to 120": 100.0 * a[1] / max(sum(a), 1),
            "added: share within 80": 100.0 * a[0] / max(sum(a), 1)}


worst = {}
for i in range(1, len(sys.argv) - 1, 2):
    fine, coarse = read(sys.argv[i]), read(sys.argv[i + 1])
    print(sys.argv[i].split("/")[-1], "against", sys.argv[i + 1].split("/")[-1])
    for k in fine:
        if k not in coarse:
            continue
        f, c = shares(fine[k]), shares(coarse[k])
        print("  layout %s TF %4s | " % k + " | ".join("%s %.2f / %.2f" % (name, f[name], c[name]) for name in ("necrotic", "hypoxic", "added", "beyond 80 of open", "beyond 120 of open")))
        for name in f:
            worst[name] = max(worst.get(name, 0.0), abs(f[name] - c[name]))
print("largest difference between the two cell sizes, in points:")
for name, d in worst.items():
    print("  %-22s %.2f" % (name, d))
