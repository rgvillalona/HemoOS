# Sets two files with the columns of results/step3_layout_cases.csv side by side, column by column,
# and two vessel lists vessel by vessel.
#
#   python3 -I -B compare_cases.py <cases A> <cases B> [<vessels A> <vessels B>]
import csv
import sys


def read(path):
    with open(path, newline="") as io:
        return list(csv.DictReader(io))


a, b = read(sys.argv[1]), read(sys.argv[2])
print("rows: %d and %d" % (len(a), len(b)))
keys = [k for k in a[0].keys() if k in b[0] and k != "sweeps"]
ka = {(r["layout"], r["tf_length_um"]): r for r in a}
kb = {(r["layout"], r["tf_length_um"]): r for r in b}
common = [k for k in ka if k in kb]
print("cases in both: %d" % len(common))
worst = {}
for k in common:
    for col in keys:
        d = abs(int(ka[k][col]) - int(kb[k][col]))
        if d > worst.get(col, (-1, None))[0]:
            worst[col] = (d, k)
for col in keys:
    d, k = worst[col]
    print("  %-26s largest difference %6d cells%s" % (col, d, "" if d == 0 else "   (layout %s, TF %s: %s against %s)" % (k[0], k[1], ka[k][col], kb[k][col])))
tis = lambda r: sum(int(r[c]) for c in ("tissue_within80", "tissue_80to120", "tissue_beyond120"))
nec = lambda r: sum(int(r[c]) for c in ("necrotic_within80", "necrotic_80to120", "necrotic_beyond120"))
hyp = lambda r: sum(int(r[c]) for c in ("hypoxic_within80", "hypoxic_80to120", "hypoxic_beyond120"))
dn = max(abs(100.0 * nec(ka[k]) / tis(ka[k]) - 100.0 * nec(kb[k]) / tis(kb[k])) for k in common)
dh = max(abs(100.0 * hyp(ka[k]) / tis(ka[k]) - 100.0 * hyp(kb[k]) / tis(kb[k])) for k in common)
print("tissue necrotic, %%: largest difference %.4f points; tissue hypoxic, %%: %.4f points" % (dn, dh))
if len(sys.argv) > 4:
    va, vb = read(sys.argv[3]), read(sys.argv[4])
    same = len(va) == len(vb) and all(x["layout"] == y["layout"] and x["kind"] == y["kind"] and x["x_um"] == y["x_um"] and x["y_um"] == y["y_um"]
                                      and x["scored"] == y["scored"] for x, y in zip(va, vb))
    rel = max((abs(float(x["shear_per_s"]) - float(y["shear_per_s"])) / float(y["shear_per_s"]) for x, y in zip(va, vb) if x["kind"] == "vessel"), default=0.0)
    print("vessel lists: %d and %d lines; places and scoring %s; shear rates differ by at most %.1e of their value" % (
        len(va), len(vb), "identical" if same else "DIFFERENT", rel))
