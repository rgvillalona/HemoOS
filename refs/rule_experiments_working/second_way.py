"""The numbers of the scoring worked a second way, and the readings that were added after the look.

    python3 -I -B refs/rule_experiments_working/second_way.py

score.py scans a grid of powers. This program shares no code with it: every pair of one condition
that started and one that did not gives one inequality for the power, and the allowed range is what
all the inequalities leave. The counts are made with plain loops. Standard library only.

Part 1 repeats the questions of refs/rule_experiments_prediction.md on conditions.csv.
Part 2 is everything that the note did not ask for: readings made after the look, marked as such.
"""
import csv, os
from math import log, inf

here = os.path.dirname(os.path.abspath(__file__))
rows = list(csv.DictReader(open(os.path.join(here, "conditions.csv"), newline="")))
for r in rows:
    r["L"], r["g"] = float(r["L_um"]), float(r["shear_per_s"])
    r["r"] = float(r["tf_per_um2"]) if r["tf_per_um2"] else None
K = 0.14


def interval(pairs):
    """pairs of (coefficient c, bound d): the unknown x must satisfy c x < d for every pair. Returns (low, high) or None."""
    lo, hi = -inf, inf
    for c, d in pairs:
        if c > 0:
            hi = min(hi, d / c)
        elif c < 0:
            lo = max(lo, d / c)
        elif not 0 < d:
            return None
    return (lo, hi) if lo < hi else None


def size_power(sel):
    """b such that log g - b log L is smaller for every started condition than for every one that did not start."""
    st = [r for r in sel if r["outcome"] == "started"]
    no = [r for r in sel if r["outcome"] == "did not start"]
    return interval([(log(n["L"]) - log(s["L"]), log(n["g"]) - log(s["g"])) for s in st for n in no])


def tf_power(sel, b):
    st = [r for r in sel if r["outcome"] == "started"]
    no = [r for r in sel if r["outcome"] == "did not start"]
    h = lambda r: log(r["g"]) - b * log(r["L"])
    return interval([(log(n["r"]) - log(s["r"]), h(n) - h(s)) for s in st for n in no])


def show(iv, digits=3):
    if iv is None:
        return "no power separates the outcomes"
    f = lambda v: "no limit" if abs(v) == inf else f"{v:.{digits}f}"
    return f"above {f(iv[0])} and below {f(iv[1])}"


def calls(sel):
    right = sum((r["g"] < K * r["L"]) == (r["outcome"] == "started") for r in sel)
    high = sum(r["g"] < K * r["L"] and r["outcome"] == "did not start" for r in sel)
    low = sum(r["g"] >= K * r["L"] and r["outcome"] == "started" for r in sel)
    return f"{right} of {len(sel)} right (rule starts where the experiment had none: {high}; the reverse: {low})"


clear = lambda sel: [r for r in sel if r["outcome"] in ("started", "did not start")]
fitted = lambda r: r["fluid"] == "npp" and r["L"] == 200 and (r["g"] <= 5 or r["g"] >= 40)

print("PART 1. The questions of the note, worked a second way")
A = [r for r in rows if r["part"] == "A"]
npp = clear([r for r in A if r["fluid"] == "npp"])
free = [r for r in npp if not fitted(r)]
print(f"A1, normal pooled plasma, not built in: {calls(free)}")
print(f"A1, not built in and not seen before: {calls([r for r in free if r['seen_before'] != 'yes'])}")
print(f"A1, patch lengths other than 200 um: {calls([r for r in npp if r['L'] != 200])}")
print(f"A1, built in: {calls([r for r in npp if fitted(r)])}")
for L, g in ((200, 25), (400, 40)):
    print(f"A2, threshold point {L} um at {g} 1/s: 0.14 L / g = {K * L / g:.3f}")
print(f"    power through the two points: {log(40 / 25) / log(400 / 200):.3f}")
print(f"A3, the power of the length in normal pooled plasma: {show(size_power(npp))}")
for fluid in ("prp", "whole blood", "whole blood without citrate"):
    sel = clear([r for r in A if r["fluid"] == fluid])
    print(f"A1, {fluid}: {calls(sel)}; power of the length: {show(size_power(sel))}")

B = [r for r in rows if r["part"] == "B"]
def pick(sign):
    by = {}
    for r in B:
        by.setdefault((r["surface"], r["L"], r["g"], r["r"]), {})[r["sign"]] = r
    if sign == "first":
        return [d.get("thrombin") or d["fibrin"] for d in by.values()]
    return [d[sign] for d in by.values() if sign in d]
for sign in ("first", "fibrin", "thrombin"):
    use = clear(pick(sign))
    spots = [r for r in use if r["surface"] == "bead spot"]
    planar = [r for r in use if r["surface"] == "planar"]
    name = {"first": "thrombin where given, fibrin otherwise"}.get(sign, sign + " alone")
    print(f"Part B, {name}: {len(spots)} bead-spot conditions, {len(planar)} planar")
    over = [r["g"] / (K * r["L"]) for r in spots if r["outcome"] == "started" and r["g"] >= K * r["L"]]
    print(f"  B0, bead spots: {calls(spots)}; largest factor above 0.14 L among those that started: {max(over):.2f}")
    if planar:
        print(f"  B0, planar: {calls(planar)}")
    pairs = breaks = 0
    for i, x in enumerate(spots):
        for y in spots[i + 1:]:
            d = [k for k in ("g", "L", "r") if x[k] != y[k]]
            if len(d) != 1:
                continue
            pairs += 1
            k = d[0]
            easy, hard = (x, y) if (x[k] < y[k]) == (k == "g") else (y, x)
            breaks += hard["outcome"] == "started" and easy["outcome"] == "did not start"
    print(f"  B1: {breaks} of {pairs} pairs break a direction")
    for tf in sorted({r["r"] for r in spots}):
        print(f"  B2, {tf:g} per um^2: power of the size {show(size_power([r for r in spots if r['r'] == tf]))}")
    print(f"  B3, size to the first power: power of the TF content {show(tf_power(spots, 1.0))}")
    lo, hi = inf, -inf
    for i in range(-1000, 4001):                       # the power of the size left free: every b from -1 to 4 in steps of 0.001
        iv = tf_power(spots, i / 1000)
        if iv:
            lo, hi = min(lo, iv[0]), max(hi, iv[1])
    print(f"  B3, power of the size left free: power of the TF content above {lo:.3f} and below {hi:.3f}")
    for label, sel in (("bead spots", spots), ("bead spots and planar", use)):
        if label != "bead spots" and not planar:
            continue
        bound = lambda r: r["r"] * (K * r["L"] / r["g"]) ** (2 / 3)
        up = min(bound(r) for r in sel if r["outcome"] == "started")
        dn = max(bound(r) for r in sel if r["outcome"] == "did not start")
        print(f"  B4, {label}: the conditions that started need r0 below {up:.4f}; those that did not need r0 of {dn:.4f} or more: "
              + ("one r0 can do both" if dn < up else "no r0 can do both"))

print()
print("PART 2. Not asked by the note: readings made after the look")
alt = [r for r in npp if r["id"] != "A10"] + [dict(L=L, g=40.0, outcome=o, seen_before="", fluid="npp", id="A10x")
                                               for L, o in ((362.0, "started"), (390.0, "did not start"), (412.0, "started"))]
print(f"a. The three markers near 400 um at 40 1/s each by its own size (362 clot, 390 none, 412 clot) in place of one mixed condition:")
print(f"   A1, not built in: {calls([r for r in alt if not fitted(r)])}; power of the length: {show(size_power(alt))}")
core = [r for r in free if "1.6 nM" not in r["channel"]]
print(f"b. Without the patches made with 1.6 nM of TF (Fig. 4): A1, not built in: {calls(core)}; "
      f"different pairs of length and shear rate among all not built in: {len({(r['L'], r['g']) for r in free})}")
prp = clear([r for r in A if r["fluid"] == "prp"])
top, bot = max(r["g"] for r in prp if r["outcome"] == "started"), min(r["g"] for r in prp if r["outcome"] == "did not start")
print(f"c. Platelet-rich plasma on the 200 um patch: started up to {top:g} 1/s, not at {bot:g} 1/s: "
      f"{top / (K * 200):.2f} to {bot / (K * 200):.2f} times the rule's 28 1/s; against the authors' 25 1/s for plasma: {top / 25:.1f} to {bot / 25:.1f} times")
print(f"   the rule's TF length for those shear rates: {top / K:.0f} to {bot / K:.0f} um; the patch was 200 um")
wb = [dict(r, outcome="did not start") if r["g"] == 120 else r for r in A if r["fluid"].startswith("whole blood")]
print(f"d. Whole blood, with the clot at 120 1/s read as the blood's own (the authors: 8 to 10 minutes without a patch): {calls(wb)}")
print(f"e. The authors' own ratio of patch length to shear rate at the threshold: {200 / 25:.1f} and {400 / 40:.1f} um s; the rule's: {1 / K:.2f} um s")
print(f"   the rule's TF length at 25 and at 40 1/s: {25 / K:.0f} and {40 / K:.0f} um; the experiment's: 200 and about 400 um")
print(f"f. Fig. 4, patches made with four times the TF in the vesicle solution (1.6 against 0.4 nM), if the TF on the wall followed it:")
print(f"   the 3/2 power would put their threshold at {4 ** 1.5:.0f} times that of the others: {4 ** 1.5 * 20:.0f} to {4 ** 1.5 * 30:.0f} 1/s; they did not start at 70 or at 114 1/s")
print(f"   the power of the TF content would then be below {log(70 / 20) / log(4):.2f} (below {log(70 / 25) / log(4):.2f} with the authors' 25 1/s)")
soft = [dict(r, outcome="mixed") if r["id"] in ("B05", "B08") else r for r in B if r["sign"] == "thrombin"]
sel = clear(soft)
lo, hi = inf, -inf
for i in range(-1000, 4001):
    iv = tf_power(sel, i / 1000)
    if iv:
        lo, hi = min(lo, iv[0]), max(hi, iv[1])
print(f"g. Thrombin alone, with the two bars whose error bar reaches the 600 s line (8 per um^2 at 1000 1/s, 0.8 at 250 1/s) left out as mixed:")
print(f"   power of the TF content above {lo:.3f} and below {hi:.3f}")
spots = [r for r in clear(pick("first")) if r["surface"] == "bead spot" and r["L"] == 85]
print("h. The threshold on the 85 um bead spots, from the clear outcomes (thrombin and fibrin give the same):")
for tf in (8.0, 0.8, 0.08):
    s = [r["g"] for r in spots if r["r"] == tf and r["outcome"] == "started"]
    n = [r["g"] for r in spots if r["r"] == tf and r["outcome"] == "did not start"]
    print(f"   {tf:g} per um^2: started up to {max(s):g} 1/s" + (f", not at {min(n):g} 1/s" if n else ", the highest that was run")
          + f"; 0.14 L = {K * 85:.1f} 1/s")
print(f"   a tenfold step in TF moved the threshold by less than {500 / 100:g} times (0.08 to 0.8) and by more than {1000 / 500:g} times (0.8 to 8); the 3/2 power says {10 ** 1.5:.1f} times")
na = 6.02214076e23
print(f"i. TF on the patches of the same laboratory's earlier papers, in molecules per um^2: 0.08 fmol/cm^2 = {0.08e-15 * na / 1e8:.2f}; "
      f"0.3, 0.5 and 8 pmol/m^2 = {0.3e-12 * na / 1e12:.2f}, {0.5e-12 * na / 1e12:.2f} and {8e-12 * na / 1e12:.1f}")
r0 = 0.08e-15 * na / 1e8
print(f"   with r0 = {r0:.2f}, the model's form 0.14 L (r / r0)^(3/2) gives for the 85 um bead spots: "
      + ", ".join(f"{K * 85 * (tf / r0) ** 1.5:.3g} 1/s at {tf:g}" for tf in (8.0, 0.8, 0.08)))
print(f"   and for the planar spot of 86 um with 14.7 per um^2: {K * 86 * (14.7 / r0) ** 1.5:.0f} 1/s; no fibrin was seen there at 20 1/s")
print(f"j. The Table of Shen et al.: wall shear rate 8 U / d from its velocity and capillary size, against the shear rate it prints:")
for d, u, g in ((200, 2.85, 114), (450, 0.843, 15), (150, 1.31, 70), (700, 1.31, 15), (450, 1.12, 20), (450, 4.50, 80)):
    print(f"   I.D. {d} um, {u} mm/s: {8 * u * 1000 / d:.1f} against {g}")
print(f"k. Second paper, B0 in words: 0.14 L for the spots of 18, 44 and 85 um: {K * 18:.1f}, {K * 44:.1f} and {K * 85:.1f} 1/s; for the planar spot of 86 um: {K * 86:.1f} 1/s")
# The model's own thresholds (refs/rule_experiments_prediction.md, section 2) against the formula's calls.
own = {100.0: 14.6, 200.0: 28.0, 300.0: 41.4, 400.0: 54.5}
def own_threshold(L):
    ks = sorted(own)
    if L <= ks[0]:
        return own[ks[0]] * (L / ks[0]) ** 0.95
    if L >= ks[-1]:
        return own[ks[-1]] * (L / ks[-1]) ** 0.95
    a = max(k for k in ks if k <= L)
    b = min(k for k in ks if k >= L)
    return own[a] if a == b else own[a] * (L / a) ** (log(own[b] / own[a]) / log(b / a))
differ = [r for r in rows if (r["g"] < K * r["L"]) != (r["g"] < own_threshold(r["L"]))]
print(f"l. The model's own thresholds (14.6, 28.0, 41.4 and 54.5 1/s at 100 to 400 um; a power of 0.95 outside that) in place of 0.14 L: "
      f"calls that differ, over all {len(rows)} rows of the list: {len(differ)}")
def form_calls(sel, r0):
    right = sum((r["g"] < K * r["L"] * (r["r"] / r0) ** 1.5) == (r["outcome"] == "started") for r in sel)
    high = sum(r["g"] < K * r["L"] * (r["r"] / r0) ** 1.5 and r["outcome"] == "did not start" for r in sel)
    low = sum(r["g"] >= K * r["L"] * (r["r"] / r0) ** 1.5 and r["outcome"] == "started" for r in sel)
    return f"{right} of {len(sel)} right (the form starts where the experiment had none: {high}; the reverse: {low})"
use = clear(pick("first"))
print(f"m. The model's form with r0 = {r0:.2f}, the value that the 2006 paper of the same laboratory calculates for its patches:")
print(f"   bead spots: {form_calls([r for r in use if r['surface'] == 'bead spot'], r0)}")
print(f"   planar: {form_calls([r for r in use if r['surface'] == 'planar'], r0)}")
print(f"   the 18 um spot with 8 per um^2: threshold {K * 18 * (8 / r0) ** 1.5:.0f} 1/s by the form; no fibrin at 50 1/s")
bound = lambda r: r["r"] * (K * r["L"] / r["g"]) ** (2 / 3)
beads = [r for r in use if r["surface"] == "bead spot"]
up = min(bound(r) for r in beads if r["outcome"] == "started")
dn = max(bound(r) for r in beads if r["outcome"] == "did not start")
dn2 = max(bound(r) for r in use if r["outcome"] == "did not start")
print(f"   r0 = {r0:.2f} is {r0 / up:.0f} times above the largest r0 that the conditions that started allow ({up:.4f}), "
      f"and {dn / r0:.1f} times below the smallest that the others allow ({dn:.2f}); {dn2 / r0:.0f} times with the planar conditions ({dn2:.1f})")
print(f"   the planar spots carried 14.7 and 40 per um^2: {14.7 / r0:.0f} and {40 / r0:.0f} times r0")
print(f"   if the TF on the wall followed the vesicle solution, the patches of Fig. 4 (1.6 nM) had {4 * r0:.1f} and those of the control without citrate (0.8 nM) {2 * r0:.2f} per um^2")
print(f"n. A threshold in proportion to the size, from the 85 um spot that started at 1000 1/s: more than {1000 * 18 / 85:.0f} 1/s for the 18 um spot, "
      f"which had no fibrin at 50 1/s; the power that the two allow: above {log(1000 / 50) / log(85 / 18):.2f}")
print(f"o. If platelets moved every threshold as they moved that of the 200 um patch (2.50 to 2.86 times up): "
      f"the abstract's 350 um of TF would read {350 / (80 / 28):.0f} to {350 / (70 / 28):.0f} um")
big = [r for r in use if r["surface"] == "bead spot" and r["r"] == 8 and not (r["L"] == 85 and r["g"] == 1000)]
print(f"p. B2 at 8 per um^2 without the 85 um spot at 1000 1/s, where little formed (a fibrin lag of 551 s; the thrombin bar's error bar reaches the line): "
      f"power of the size {show(size_power(big), 2)}")
