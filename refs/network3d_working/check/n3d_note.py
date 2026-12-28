# Assemble refs/network3d_prediction.md: the text below, with every table taken from the trial outputs of
# scripts/rule_in_network3d.jl and checked against the counts of n3d_check.py on the way.
#   python3 -I n3d_note.py <trials folder> <python folder> <grid2um folder> <out.md>
import sys, re, csv, json, os
T, PY, G2 = (a.rstrip("/") + "/" for a in sys.argv[1:4])
out = sys.argv[4]

def part(txt, a, b): return txt.split(a, 1)[1].split(b, 1)[0]
def block(lines): return "\n".join("    " + l.rstrip() for l in lines)
def wrap(l, width=96):
    lines, cur = [], ""
    for w in l.split(" "):
        if cur and len(cur) + 1 + len(w) > width: lines.append(cur); cur = "  " + w
        else: cur = (cur + " " + w) if cur else w
    lines.append(cur); return lines
def part1(txt):
    o = []
    for l in part(txt, "Part 1. The network\n", "PASS").splitlines():
        if l.strip(): o += wrap(l.strip())
    return block(o)
def part5(txt):
    res, key = {}, None
    for l in part(txt, "Part 5.", "Part 6.").splitlines():
        m = re.match(r"\s+(the abstract's rule|the rule for the vessel's own width).*, at the flows (as written|times)", l)
        if m: key = ("A" if m.group(1).startswith("the abstract") else "W", "w" if m.group(2) == "as written" else "f"); res[key] = {}; continue
        if key and re.match(r"\s+\d+\s", l):
            c = re.split(r"\s{2,}", l.strip()); assert len(c) == 11, l
            res[key][int(c[0])] = c
    return res
def part6(txt): return block([l[2:] if l.startswith("  ") else l for l in part(txt, "Part 6.", "Part 7.").splitlines()[1:] if l.strip()])
def open_line(txt):
    return re.search(r"tissue necrotic \(below 0.7 mmHg\) ([\d.]+)%, hypoxic \(0.7 to 7.0 mmHg\) ([\d.]+)%; leaving out 50 um along the four sides of the box: ([\d.]+)% and ([\d.]+)%", txt).groups()
def rd(name): return open(T + name + ".txt").read()
TF = (100, 200, 250, 300, 350, 400, 500, 600)
NETS = {"rat": dict(tag="tumor1998", counts="counts_Tumor1998.json", grid="Tumor1998"), "fadu": dict(tag="tumor_fadu1012", counts="counts_Tumor_FaDu1012.json", grid="Tumor_FaDu1012")}
RUNS = {"R1": ("rat", "default", "network3d_tumor1998_h5.0", 5), "R2": ("rat", "measured", "network3d_tumor1998_measured_h4.0", 4),
        "F1": ("fadu", "default", "network3d_tumor_fadu1012_h6.0", 6), "F2": ("fadu", "measured", "network3d_tumor_fadu1012_measured_h5.0", 5)}
rep = {}
# --- firm tables: the count columns as the script prints them, the same in every trial, and equal to the separate check
for net, N in NETS.items():
    cnt = json.load(open(PY + N["counts"])); py = {(r["rule"], r["level"], r["L"]): r for r in cnt["rows"]}
    names = sorted(f[:-4] for f in os.listdir(T) if f.startswith("network3d_" + N["tag"] + "_") or f.startswith("network3d_" + N["tag"] + "."))
    names = [n for n in names if os.path.exists(T + n + ".txt") and n.endswith(tuple("0123456789k"))]
    names = sorted(set(f[:-4] for f in os.listdir(T) if f.endswith(".txt") and f.startswith("network3d_" + N["tag"]) and (f[len("network3d_" + N["tag"])] in "_.") and not f.startswith("network3d_tumor1998_fadu")))
    names = [n for n in names if re.match(r"network3d_" + N["tag"] + r"(_measured)?_h[\d.]+(_quick)?$", n)]
    names.sort(key=lambda n: ("_quick" in n, n))
    ref = part5(rd(RUNS["R2" if net == "rat" else "F2"][2])); nrep = 0; p1 = None; p6 = None
    for n in names:
        txt = rd(n); p = part5(txt); nrep += 1
        for key, rows in p.items():
            for L, c in rows.items(): assert c[:7] == ref[key][L][:7], (n, key, L)
        raw = [l.strip() for l in part(txt, "Part 1. The network\n", "PASS").splitlines() if l.strip()]
        if "_quick" in n: assert all(l in raw1 for l in raw), n      # a short trial prints the flows as written only
        else:
            if p1 is None: p1 = part1(txt); raw1 = raw
            assert raw == raw1, n
        if "_quick" not in n:
            if p6 is None: p6 = part6(txt)
            assert part6(txt) == p6, n
    worst = 0.0
    for (rule, lev), rows in ref.items():
        for L, c in rows.items():
            r = py[("abstract" if rule == "A" else "width", lev, L)]
            assert int(c[2].split()[0]) == r["clot"] and int(c[4]) == r["dry"], (net, rule, lev, L)
            for s, v in ((c[2].split()[1].strip("(%)"), r["clot_pct"]), (c[3], r["clot_len"]), (c[5], r["dry_len"]), (c[6], r["nosupply_len"]), (c[1], r["thr20"])):
                worst = max(worst, abs(float(s) - v)); assert abs(float(s) - v) < 0.0501, (net, rule, lev, L, s, v)
    print(f"{net}: count columns identical in {nrep} trial reports and equal to the separate check (largest difference from its unrounded figures {worst:.3f})")
    for lev in "wf":
        rows = ["| TF length, um | A clotted | A % length | A left without blood | A % length | A without supply, % | W clotted | W % length | W left without blood | W % length | W without supply, % |", "|---|---|---|---|---|---|---|---|---|---|---|"]
        for L in TF: rows.append(f"| {L} | " + " | ".join(ref["A", lev][L][2:7]) + " | " + " | ".join(ref["W", lev][L][2:7]) + " |")
        rep[f"@C_{net.upper()}_{lev.upper()}@"] = "\n".join(rows)
    rep[f"@P1{net.upper()}@"] = p1; rep[f"@P6{net.upper()}@"] = p6
    thr = [ref["A", "w"][L][1] for L in TF]
    assert all([ref[k][L][1] for L in TF] == thr for k in ref)
    rep.setdefault("@THR@", ", ".join(thr)); assert rep["@THR@"] == ", ".join(thr)
    rep[f"@NSETS_{net.upper()}@"] = re.search(r"Part 7\. .*?the (\d+) distinct sets solved", rd(RUNS["R2" if net == "rat" else "F2"][2])).group(1)
# --- expected oxygen tables
P5 = {run: part5(rd(tag)) for run, (net, ox, tag, hc) in RUNS.items()}
OPEN = {run: open_line(rd(tag)) for run, (net, ox, tag, hc) in RUNS.items()}
for run in RUNS:
    for lev in "wf":
        rows = ["| TF length, um | A necrotic | A away from sides | A hypoxic | A clots alone | W necrotic | W away from sides | W hypoxic | W clots alone |", "|---|---|---|---|---|---|---|---|---|"]
        for L in TF: rows.append(f"| {L} | " + " | ".join(P5[run]["A", lev][L][7:11]) + " | " + " | ".join(P5[run]["W", lev][L][7:11]) + " |")
        rep[f"@X_{run}_{lev.upper()}@"] = "\n".join(rows)
    rep[f"@O_{run}@"] = " | ".join(OPEN[run])
# --- the grid at 2 um
p3rows = []
for run, (net, ox, tag, hc) in RUNS.items():
    t = open(G2 + f"{NETS[net]['tag']}_{ox}.txt").read()
    grid = re.search(r"(\d+ x \d+ x \d+) cubic cells of 2.0 um \(([\d.]+) million\); the lumens take ([\d.]+)% of them", t).groups()
    rows = re.findall(r"one straight vessel ([\d.]+) um wide, alone: tissue stays above 0.7 mmHg out to ([\d.]+) um .*?on this grid ([\d.]+) um with the centre line through the middle of a cell and ([\d.]+) um", t)
    assert len(rows) == 3 and "PASS  one vessel alone" in t
    worst1 = max(abs(float(x) / float(r[1]) - 1) for r in rows for x in r[2:4])
    print(f"{run}: single vessel on 2 um within {100 * worst1:.2f}% of the one-dimensional distance")
    for k, r in enumerate(rows): p3rows.append(f"| {run} | {grid[0] + ' (' + grid[1] + ' million)' if k == 0 else ''} | {grid[2] if k == 0 else ''} | {r[0]} | {r[1]} | {r[2]} | {r[3]} |")
rep["@P3@"] = "\n".join(p3rows)
# --- how far the cell size moves the figures
def rows_of(tag): return {(("w" if float(r["flow_factor"]) == 1.0 else "f"), r["rule"], int(r["tf_length_um"])): r for r in csv.DictReader(open(T + tag + ".csv"))}
PAIRS = [("rat, rat values", "network3d_tumor1998_measured_h{}", [(6, "", 5, ""), (5, "", 4, ""), (4, "", 3, "_quick")]),
         ("rat, default", "network3d_tumor1998_h{}", [(6, "", 5, ""), (5, "", 4, "_quick")]),
         ("FaDu, rat values", "network3d_tumor_fadu1012_measured_h{}", [(8, "", 6, ""), (6, "", 5, ""), (5, "", 4, "_quick")]),
         ("FaDu, default", "network3d_tumor_fadu1012_h{}", [(8, "", 6, ""), (6, "", 4, "_quick")])]
COLS = ("necrotic_pct", "hypoxic_pct", "necrotic_inner_pct", "necrotic_clots_alone_pct")
trend = ["| network, oxygen values | cells, um | rows | necrotic | hypoxic | necrotic away from the sides | necrotic, clots alone |", "|---|---|---|---|---|---|---|"]
big = {c: 0.0 for c in COLS}
for label, pat, pairs in PAIRS:
    for (h1, q1, h2, q2) in pairs:
        a = rows_of(pat.format(f"{h1}.0") + q1); b = rows_of(pat.format(f"{h2}.0") + q2); keys = [k for k in a if k in b]
        d = {c: [float(b[k][c]) - float(a[k][c]) for k in keys] for c in COLS}
        m = {c: max(abs(x) for x in d[c]) for c in COLS}
        if h1 <= 6:
            for c in COLS: big[c] = max(big[c], m[c])
        trend.append(f"| {label} | {h1} to {h2} | {len(keys)} | " + " | ".join(f"{m[c]:.2f}" for c in COLS) + " |")
        print(f"{label:18} {h1}->{h2} rows {len(keys):2}  " + "  ".join(f"{c.replace('_pct','')}: max {m[c]:.2f} signed {min(d[c]):+.2f}..{max(d[c]):+.2f}" for c in COLS))
rep["@TREND@"] = "\n".join(trend)
print("largest step from 6 um down: " + ", ".join(f"{c.replace('_pct','')} {big[c]:.2f}" for c in COLS))
# --- figures quoted in the text, taken from the tables
g = lambda run, rule, lev, L, col: P5[run][rule, lev][L][col]
rep.update({"@S5_R1W@": g("R1", "A", "w", 350, 7), "@S5_R1F@": g("R1", "A", "f", 350, 7), "@S5_R2W@": g("R2", "A", "w", 350, 7), "@S5_R2F@": g("R2", "A", "f", 350, 7),
            "@S5_F1W@": g("F1", "A", "w", 350, 7), "@S5_F1F@": g("F1", "A", "f", 350, 7), "@S5_F2W@": g("F2", "A", "w", 350, 7), "@S5_F2F@": g("F2", "A", "f", 350, 7),
            "@S5_F2WH@": g("F2", "A", "w", 350, 9), "@S5_R2O@": f"{float(OPEN['R2'][0]):.1f}", "@S5_F2OH@": f"{float(OPEN['F2'][1]):.1f}", "@S5_R2OI@": f"{float(OPEN['R2'][2]):.1f}",
            "@S3_OPEN@": f"{OPEN['R2'][0]} and {OPEN['R2'][1]}", "@S3_100@": f"{g('R2', 'A', 'f', 100, 7)} and {g('R2', 'A', 'f', 100, 9)}", "@S3_350@": f"{g('R2', 'A', 'f', 350, 7)} and {g('R2', 'A', 'f', 350, 9)}",
            "@CLOT_RAT_W@": g("R2", "A", "w", 350, 2), "@CLOT_RAT_F@": g("R2", "A", "f", 350, 2), "@CLOT_FADU_W@": g("F2", "A", "w", 350, 2), "@CLOT_FADU_F@": g("F2", "A", "f", 350, 2),
            "@DRY_FADU_W@": g("F2", "A", "w", 350, 4)})
TEXT = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "n3d_note_text.md"), encoding="utf-8").read()
for k, v in rep.items():
    assert TEXT.count(k) >= 1, k
    TEXT = TEXT.replace(k, v)
left = re.findall(r"@[A-Z0-9_]+@", TEXT); assert not left, left
bad = sorted(set(c for c in TEXT if ord(c) > 127)); assert not bad, bad
long = [l for l in TEXT.splitlines() if len(l) > 100 and not l.startswith(("|", "    ", "#"))]; assert not long, long[:3]
open(out, "w", newline="\n").write(TEXT)
print("written", out, len(TEXT.splitlines()), "lines")
