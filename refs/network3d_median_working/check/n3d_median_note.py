# Assemble refs/network3d_median_prediction.md: the text of n3d_median_note_text.md, with every table and
# every figure taken from files and checked on the way. No table is typed by hand.
#
#   python3 -I n3d_median_note.py <trials> <python> <grid2um> <runs of 28 December> <trials of 27 December> <out.md>
#
#   <trials>   the reports and tables scripts/rule_in_network3d.jl wrote with median=77 on cells of 4 to 8 um
#   <python>   the counts of n3d_median.py, made apart from the script
#   <grid2um>  the first lines of the four runs themselves, from trials stopped after 105 seconds
#   <runs of 28 December>    refs/network3d_working/runs: the four reports on cells of 2 um
#   <trials of 27 December>  refs/network3d_working/trials: the same networks at the two flow levels of 28 December
#
# A figure gets a star when the runs of 28 December fix it: the set of vessels without supply is one they
# solved (n3d_median.py names the row), or no vessel is left with supply. That the same set gives the same
# figures in two different runs is tried here on every cell size that both sets of trials have.
import sys, re, csv, json, os, math

T, PY, G2, OLD, OLDT = (a.rstrip("/") + "/" for a in sys.argv[1:6])
out = sys.argv[6]
TF = (100, 200, 250, 300, 350, 400, 500, 600)
NETS = {"R": dict(tag="tumor1998", folder="Tumor1998", nv=61, name="rat network", cells=(6, 5, 4)),
        "F": dict(tag="tumor_fadu1012", folder="Tumor_FaDu1012", nv=295, name="FaDu", cells=(8, 6, 5))}
# run -> network, oxygen values, cells of the finest trial (um), the run of 28 December on the same network with the same values
RUNS = {"R3": ("R", "", 4, "R1"), "R4": ("R", "_measured", 4, "R2"), "F3": ("F", "", 5, "F1"), "F4": ("F", "_measured", 5, "F2")}
RULE = {"abstract": "A", "width": "W"}
OXY = {"": "default values", "_measured": "rat values"}


def part(txt, a, b):
    return txt.split(a, 1)[1].split(b, 1)[0]


def wrap(l, width=96):
    lines, cur = [], ""
    for w in l.split(" "):
        if cur and len(cur) + 1 + len(w) > width:
            lines.append(cur)
            cur = "  " + w
        else:
            cur = (cur + " " + w) if cur else w
    lines.append(cur)
    return lines


def block(lines):
    return "\n".join("    " + l.rstrip() for l in lines)


def part1(txt):
    return [l.strip() for l in part(txt, "Part 1. The network\n", "PASS").splitlines() if l.strip()]


def part3(txt):
    return [l.rstrip() for l in part(txt, "Part 3. The oxygen grid\n", "\nPart 4.").splitlines() if l.strip()]


def part5(txt):
    res, key = {}, None
    for l in part(txt, "Part 5.", "Part 6.").splitlines():
        m = re.match(r"\s+(the abstract's rule|the rule for the vessel's own width).*, at the flows (as written|times)", l)
        if m:
            level = "w" if m.group(2) == "as written" else ("m" if "which puts the median wall shear rate" in l else "f")
            key = ("A" if m.group(1).startswith("the abstract") else "W", level)
            assert key not in res, key
            res[key] = {}
            continue
        if key and re.match(r"\s+\d+\s", l):
            c = re.split(r"\s{2,}", l.strip())
            assert len(c) == 11, l
            res[key][int(c[0])] = c
    return res


def part6(txt):
    return [l[2:] if l.startswith("  ") else l for l in part(txt, "Part 6.", "Part 7.").splitlines()[1:] if l.strip()]


OPEN_RE = (r"tissue necrotic \(below 0.7 mmHg\) ([\d.]+)%, hypoxic \(0.7 to 7.0 mmHg\) ([\d.]+)%; "
           r"leaving out 50 um along the four sides of the box: ([\d.]+)% and ([\d.]+)%")


def open_line(txt):
    return re.search(OPEN_RE, txt).groups()


def nsets(txt):
    return re.search(r"Part 7\. .*?the (\d+) distinct sets solved", txt).group(1)


def trial(net, oxy, h):
    return "network3d_%s%s_median77_h%s.0" % (NETS[net]["tag"], oxy, h)


def rd(folder, name):
    return open(folder + name + ".txt", encoding="utf-8").read()


def table(folder, name, old=False):
    rows = {}
    for r in csv.DictReader(open(folder + name + ".csv")):
        key = (r["rule"], int(r["tf_length_um"]))
        if old:
            key = ("w" if float(r["flow_factor"]) == 1.0 else "f",) + key
        rows[key] = r
    return rows


rep = {}
CNT = {net: json.load(open(PY + "counts_%s.json" % N["folder"])) for net, N in NETS.items()}
PYROW = {net: {(r["rule"], r["L"]): r for r in CNT[net]["rows"]} for net in NETS}
OLDTXT = {run: rd(OLD, "network3d_%s%s" % (NETS[net]["tag"], oxy)) for run, (net, oxy, h, old) in RUNS.items()}     # keyed by the new run
OLD5 = {run: part5(t) for run, t in OLDTXT.items()}
OLDOPEN = {run: open_line(t) for run, t in OLDTXT.items()}
for run, t in OLDTXT.items():
    assert "cubic cells of 2.0 um" in t.splitlines()[2] and t.rstrip().endswith("9 of 9 checks passed"), run
    assert sorted(OLD5[run]) == [("A", "f"), ("A", "w"), ("W", "f"), ("W", "w")], run

# --- section 1: the firm lines and columns, the same in every trial and equal to the separate check
FIRM, P1 = {}, {}
for net, N in NETS.items():
    ref = part5(rd(T, trial(net, "_measured", N["cells"][-1])))
    assert sorted(ref) == [("A", "m"), ("W", "m")], net
    p1 = p6 = None
    n = 0
    for oxy in OXY:
        for h in N["cells"]:
            txt = rd(T, trial(net, oxy, h))
            p = part5(txt)
            n += 1
            for key, rows in p.items():
                for L, c in rows.items():
                    assert c[:7] == ref[key][L][:7], (net, oxy, h, key, L)
            if p1 is None:
                p1, p6, ns = part1(txt), part6(txt), nsets(txt)
            assert part1(txt) == p1 and part6(txt) == p6 and nsets(txt) == ns, (net, oxy, h)
    worst = 0.0
    for (rule, lev), rows in ref.items():
        for L, c in rows.items():
            r = PYROW[net][("abstract" if rule == "A" else "width", L)]
            assert int(c[2].split()[0]) == r["clot"] and int(c[4]) == r["dry"], (net, rule, L)
            for s, v in ((c[2].split()[1].strip("(%)"), r["clot_pct"]), (c[3], r["clot_len"]), (c[5], r["dry_len"]), (c[6], r["nosupply_len"]), (c[1], r["thr20"])):
                worst = max(worst, abs(float(s) - v))
                assert abs(float(s) - v) < 0.0501, (net, rule, L, s, v)
    assert int(ns) == CNT[net]["distinct_sets"], net
    print("%s: count columns, part 1 and part 6 identical in %d trial reports; counts equal to the separate check (largest difference from its unrounded figures %.3f); %s distinct sets in both" % (N["name"], n, worst, ns))
    # the first six lines of part 1 are those of 28 December
    for run, (rnet, oxy, h, old) in RUNS.items():
        if rnet == net:
            assert part1(OLDTXT[run])[:6] == p1[:6], run
    assert len(p1) == 7 and "which puts the median wall shear rate of the vessels at 77 1/s" in p1[6]
    FIRM[net], P1[net] = ref, p1
    rows = ["| TF length, um | A clotted | A % length | A left without blood | A % length | A without supply, % | W clotted | W % length | W left without blood | W % length | W without supply, % |",
            "|---|---|---|---|---|---|---|---|---|---|---|"]
    for L in TF:
        rows.append("| %d | " % L + " | ".join(ref["A", "m"][L][2:7]) + " | " + " | ".join(ref["W", "m"][L][2:7]) + " |")
    rep["@C_%s@" % net] = "\n".join(rows)
    o = []
    for l in p1:
        o += wrap(l)
    rep["@P1%s@" % net] = block(o)
    rep["@P6%s@" % net] = block(p6)
    assert len(p6) == 11, len(p6)
    rep["@NSETS_%s@" % net] = ns
    thr = [ref["A", "m"][L][1] for L in TF]
    assert [ref["W", "m"][L][1] for L in TF] == thr
    rep.setdefault("@THR@", ", ".join(thr))
    assert rep["@THR@"] == ", ".join(thr)
    m = re.search(r"at the flows times ([\d.]+), which puts the median wall shear rate of the vessels at 77 1/s: ([\d.]+) nl/min", p1[6])
    rep["@SC_%s@" % net], rep["@IN_%s@" % net] = m.group(1), m.group(2)
    assert abs(float(m.group(1)) - CNT[net]["scale"]) < 5.1e-5 and abs(float(m.group(2)) - CNT[net]["level"]["inflow_nl_min"]) < 5.1e-3
    lv = CNT[net]["level"]
    m = re.search(r"wall shear rate of the vessels ([\d.]+) 1/s at the median \(([\d.]+) at the tenth, ([\d.]+) at the ninetieth percentile; ([\d.]+) to ([\d.]+)\)", p1[6])
    for s, v in zip(m.groups(), (lv["shear_median"], lv["shear_p10"], lv["shear_p90"], lv["shear_min"], lv["shear_max"])):
        assert abs(float(s) - v) < 0.0501, (net, s, v)
    imb = re.search(r"largest imbalance ([\d.]+)% of the flow through the node", rd(T, trial(net, "", N["cells"][-1]))).group(1)
    rep["@IMB_%s@" % net] = imb

# --- section 2: the figures, a star on those the runs of 28 December fix
EXP, STARS, SAME = {}, {}, []
star_max = (0.0, "")
for run, (net, oxy, h, oldrun) in RUNS.items():
    new = part5(rd(T, trial(net, oxy, h)))
    old = OLD5[run]
    EXP[run] = {}
    nstar = 0
    for rule in ("A", "W"):
        for L in TF:
            c = new[rule, "m"][L]
            r = PYROW[net][("abstract" if rule == "A" else "width", L)]
            fig = list(c[7:11])                     # necrotic, away from sides, hypoxic, clots alone: from the coarser cells
            star = [False] * 4
            if r["all_without_supply"]:
                assert fig[:3] == ["100.0", "100.0", "0.0"], (run, rule, L, fig)
                star[:3] = [True] * 3
            else:
                got = set()
                for e in r["both_same_as"]:
                    if e[0] == "open":
                        continue
                    o = old[RULE[e[1]], e[0]][e[2]]
                    if e[3] == "both":
                        assert o[6] == c[6] and int(o[2].split()[0]) + int(o[4]) == r["nosupply"], (run, rule, L, e)
                        got.add((o[7], o[8], o[9]))
                    else:
                        assert o[3] == c[6] and int(o[2].split()[0]) == r["nosupply"], (run, rule, L, e)
                assert len(got) <= 1, (run, rule, L, got)
                if got:
                    fig[:3] = list(got.pop())
                    star[:3] = [True] * 3
                else:
                    assert not any(e[0] != "open" for e in r["both_same_as"]), ("a set solved on 28 December as clots alone only", run, rule, L)
            got = set()
            for e in r["alone_same_as"]:
                if e[0] == "open":
                    continue
                o = old[RULE[e[1]], e[0]][e[2]]
                if e[3] == "alone":
                    assert o[3] == c[3] and o[2] == c[2], (run, rule, L, e)
                    got.add(o[10])
                else:
                    assert o[6] == c[3] and int(o[2].split()[0]) + int(o[4]) == r["clot"], (run, rule, L, e)
                    got.add(o[7])
            if r["dry"] == 0 and star[0]:
                got.add(fig[0])
            assert len(got) <= 1, (run, rule, L, got)
            if got:
                fig[3] = got.pop()
                star[3] = True
            for k in range(4):
                if star[k]:
                    nstar += 1
                    d = abs(float(fig[k]) - float(c[7 + k]))
                    if d > star_max[0]:
                        star_max = (d, "%s, %s, %d um" % (run, rule, L))
                    assert d <= (2.5 if k == 2 else 2.0), (run, rule, L, k, fig[k], c[7 + k])
            EXP[run][rule, L] = [f + ("*" if s else "") for f, s in zip(fig, star)]
            both = [e for e in r["both_same_as"] if e[0] != "open" and e[3] == "both"]
            alone = [e for e in r["alone_same_as"] if e[0] != "open" and e[3] == "alone"] or [e for e in r["alone_same_as"] if e[0] != "open"]
            if run in ("R3", "F3") and (both or alone or r["all_without_supply"]):
                def name(e):
                    return "%s, %s rule, %d um" % ("as written" if e[0] == "w" else "40 nl/min", "the abstract's" if e[1] == "abstract" else "own-width", e[2])
                SAME.append("| %s | %s rule, %d um | %s | %s |" % (
                    NETS[net]["name"], "the abstract's" if rule == "A" else "own-width", L,
                    "no vessel is left with supply" if r["all_without_supply"] else ("; ".join(name(e) for e in both) if both else "-"),
                    "the same set: no vessel is left without blood" if (r["dry"] == 0 and both) else ("; ".join(name(e) for e in alone) if alone else "-")))
    STARS[run] = nstar
    rows = []
    for L in TF:
        rows.append("| %d | " % L + " | ".join(EXP[run]["A", L]) + " | " + " | ".join(EXP[run]["W", L]) + " |")
    rep["@X_%s@" % run] = "\n".join(rows)
    rep["@H_%s@" % run] = str(h)
    rep["@ST_%s@" % run] = str(nstar)
    print("%s: %d of 64 figures carry a star" % (run, nstar))
rep["@SAME@"] = "\n".join(SAME)
rep["@STAR_MAX@"] = "%.1f" % star_max[0]
print("largest difference between a figure with a star and the trial figure it replaces: %.1f points (%s)" % star_max)

# --- the same set of vessels gives the same figures in two different runs: tried on the coarser cells
ncmp, worst, nfiles = 0, 0.0, 0
for net, N in NETS.items():
    for oxy in OXY:
        for h in N["cells"]:
            oldname = "network3d_%s%s_h%s.0" % (N["tag"], oxy, h)
            if not os.path.exists(OLDT + oldname + ".csv"):
                continue
            a, b = table(T, trial(net, oxy, h)), table(OLDT, oldname, old=True)
            nfiles += 1
            for (rule, L), r in PYROW[net].items():
                x = a[rule, L]
                for e in r["both_same_as"]:
                    if e[0] == "open":
                        continue
                    y = b[e[0], e[1], e[2]]
                    pairs = ((x["necrotic_pct"], y["necrotic_pct"]), (x["hypoxic_pct"], y["hypoxic_pct"]), (x["necrotic_inner_pct"], y["necrotic_inner_pct"])) if e[3] == "both" else \
                            ((x["necrotic_pct"], y["necrotic_clots_alone_pct"]), (x["hypoxic_pct"], y["hypoxic_clots_alone_pct"]))
                    for p, q in pairs:
                        ncmp += 1
                        worst = max(worst, abs(float(p) - float(q)))
                for e in r["alone_same_as"]:
                    if e[0] == "open":
                        continue
                    y = b[e[0], e[1], e[2]]
                    pairs = ((x["necrotic_clots_alone_pct"], y["necrotic_clots_alone_pct"]), (x["hypoxic_clots_alone_pct"], y["hypoxic_clots_alone_pct"])) if e[3] == "alone" else \
                            ((x["necrotic_clots_alone_pct"], y["necrotic_pct"]), (x["hypoxic_clots_alone_pct"], y["hypoxic_pct"]))
                    for p, q in pairs:
                        ncmp += 1
                        worst = max(worst, abs(float(p) - float(q)))
            # and the open network
            sa = [r for r in csv.DictReader(open(T + trial(net, oxy, h) + "_sets.csv")) if r["vessels_without_supply"] == "0"][0]
            sb = [r for r in csv.DictReader(open(OLDT + oldname + "_sets.csv")) if r["vessels_without_supply"] == "0"][0]
            for k in ("necrotic_pct", "hypoxic_pct", "necrotic_inner_pct", "hypoxic_inner_pct", "sweeps"):
                ncmp += 1
                worst = max(worst, abs(float(sa[k]) - float(sb[k])))
assert worst == 0.0 and ncmp > 0, (worst, ncmp)
rep["@PRINCIPLE@"] = "%d figures in %d pairs of trials" % (ncmp, nfiles)
print("the same set in two runs: %d figures compared in %d pairs of trials on the same cells, largest difference %.1e" % (ncmp, nfiles, worst))

# --- part 3 and part 4 as the runs of 28 December printed them on cells of 2 um
p3rows, openrows = [], []
for run, (net, oxy, h, oldrun) in RUNS.items():
    t = OLDTXT[run]
    grid = re.search(r"(\d+ x \d+ x \d+) cubic cells of 2.0 um \(([\d.]+) million\); the lumens take ([\d.]+)% of them", t).groups()
    rows = re.findall(r"one straight vessel ([\d.]+) um wide, alone: tissue stays above 0.7 mmHg out to ([\d.]+) um .*?on this grid ([\d.]+) um with the centre line through the middle of a cell and ([\d.]+) um", t)
    assert len(rows) == 3 and "PASS  one vessel alone" in t, run
    for k, r in enumerate(rows):
        p3rows.append("| %s | %s | %s | %s | %s | %s | %s |" % (run, grid[0] + " (" + grid[1] + " million)" if k == 0 else "", grid[2] if k == 0 else "", r[0], r[1], r[2], r[3]))
    openrows.append("| %s | %s | %s |" % (run, " | ".join(OLDOPEN[run]), oldrun))
rep["@P3@"] = "\n".join(p3rows)
rep["@OPEN@"] = "\n".join(openrows)

# --- section 3: what the stopped trials on cells of 2 um printed, and that it is what the note gives
seen = []
for run, (net, oxy, h, oldrun) in RUNS.items():
    name = "network3d_%s%s_median77" % (NETS[net]["tag"], oxy)
    S = [l for l in rd(G2, name).splitlines() if not re.match(r"^\s*\((running on \d+ threads?|\d+ of \d+ vessels without supply: \d+ sweeps, \d+ s)\)$", l)]
    t = "\n".join(S) + "\n"        # without the lines the script prints to the terminal only
    assert "cubic cells of 2.0 um" in S[2] and S[2] == OLDTXT[run].splitlines()[2] and S[1] == OLDTXT[run].splitlines()[1], run
    assert part1(t) == P1[net], run
    assert sum(1 for s in S if s.startswith("PASS")) >= 4 and not any(s.startswith("FAIL") for s in S), run
    got = ["parts 1 and 2"]
    if "Part 4." in t:
        assert part3(t) == part3(OLDTXT[run]), run
        got = ["parts 1 to 3"]
    if re.search(OPEN_RE, t):
        assert open_line(t) == OLDOPEN[run], run
        got = ["parts 1 to 4"]
    rows = [re.split(r"\s{2,}", s.strip()) for s in S if re.match(r"^    \d+ +[\d.]+ +\d+ \(", s)]
    said = ""
    if rows:
        assert "Part 5." in t and len(rows) == 1 and len(rows[0]) == 11, (run, rows)
        c = rows[0]
        L = int(c[0])
        assert c[:7] == FIRM[net]["A", "m"][L][:7], (run, c)
        e = EXP[run]["A", L]
        assert all(x.endswith("*") for x in e) and [x.rstrip("*") for x in e] == c[7:11], (run, e, c)
        said = ", and the first row of part 5 (the abstract's rule, %d um of TF): %s, %s, %s and %s, the figures with a star in section 2" % (L, c[7], c[8], c[9], c[10])
    seen += wrap("- RUN %s: %s%s." % (run, got[0], said))
    print("%s on cells of 2 um, stopped: %s%s; every line as the note gives it" % (run, got[0], ", one row of part 5" if rows else ""))
rep["@SEEN@"] = "\n".join(seen)

# --- how far the figures of 28 December lay from those expected from the coarser cells (the check of those runs)
d28 = {}
for l in open(os.path.join(OLD, "..", "check_runs.txt"), encoding="utf-8"):
    if l.strip().startswith("the largest differences:"):
        for kind, d in re.findall(r"(necrotic|away from sides|hypoxic|clots alone) ([+-]?[\d.]+) \(", l):
            d28[kind] = max(d28.get(kind, 0.0), abs(float(d)))
assert sorted(d28) == ["away from sides", "clots alone", "hypoxic", "necrotic"], d28
rep.update({"@D28_NEC@": "%.1f" % d28["necrotic"], "@D28_IN@": "%.1f" % d28["away from sides"], "@D28_HYP@": "%.1f" % d28["hypoxic"], "@D28_ALONE@": "%.1f" % d28["clots alone"]})
print("28 December, largest differences from the figures expected:", d28)

# --- how far the cell size moves the figures
COLS = ("necrotic_pct", "hypoxic_pct", "necrotic_inner_pct", "necrotic_clots_alone_pct")
COLNAME = {"necrotic_pct": "the necrotic share", "hypoxic_pct": "the hypoxic share", "necrotic_inner_pct": "the necrotic share away from the sides",
           "necrotic_clots_alone_pct": "the necrotic share with the clots alone"}
trend = []
big = (0.0, "")
for net, N in NETS.items():
    for oxy in OXY:
        for h1, h2 in zip(N["cells"][:-1], N["cells"][1:]):
            a, b = table(T, trial(net, oxy, h1)), table(T, trial(net, oxy, h2))
            assert sorted(a) == sorted(b) and len(a) == 16
            m = {c: max(abs(float(b[k][c]) - float(a[k][c])) for k in a) for c in COLS}
            for c in COLS:
                if m[c] > big[0]:
                    big = (m[c], "%s in %s with the %s, from %d to %d um" % (COLNAME[c], "the rat network" if net == "R" else "FaDu", OXY[oxy], h1, h2))
            trend.append("| %s, %s | %d to %d | " % (N["name"], OXY[oxy], h1, h2) + " | ".join("%.2f" % m[c] for c in COLS) + " |")
rep["@TREND@"] = "\n".join(trend)
rep["@TREND_MAX@"] = "%.2f points (%s)" % big
print("largest step between two cell sizes: %.2f points (%s)" % big)

# --- what the level means: the other ways of setting it, the vessels of one shear rate, the spread
ARR = CNT["R"]["array"]
sd = ARR["sd_of_log"]


def phi(z):
    return 0.5 * (1 + math.erf(z / math.sqrt(2)))


read = ["| network | level | flows times | median, 1/s | clotted | more left without blood | tissue necrotic, % | the same case in these runs |", "|---|---|---|---|---|---|---|---|"]
for net, N in NETS.items():
    rr = CNT[net]["readings"]
    assert len(rr) == 6 and rr[0]["scale"] == 1.0 and "these runs" in rr[2]["name"] and "median of the abstract's array" in rr[3]["name"] and "over the vessels" in rr[4]["name"]
    oldd, oldm = [r for r, v in RUNS.items() if v[0] == net and v[1] == ""][0], [r for r, v in RUNS.items() if v[0] == net and v[1] == "_measured"][0]
    labels = ("as written (run on 28 December)", "40 nl/min (run on 28 December)", "median 77 1/s (these runs)", "median %.2f 1/s, the median of the array" % ARR["median"], "mean 77 1/s, the mean of the array")
    for k, (r, label) in enumerate(zip(rr[:5], labels)):
        if k < 2:
            lev = "w" if k == 0 else "f"
            o = OLD5[oldd]["A", lev][350]
            assert int(o[2].split()[0]) == r["clot_350"] and int(o[4]) == r["dry_350"], (net, k)
            nec = "%s and %s" % (o[7], OLD5[oldm]["A", lev][350][7])
            if k == 1:
                assert abs(r["inflow_nl_min"] - 40.0) < 1e-3, r["inflow_nl_min"]
        else:
            nec = "section 2" if k == 2 else "not run"
        thr, tf = r["threshold_in_these_runs"], r["tf_length_in_these_runs"]
        if thr > 140.1:
            where = "%.1f 1/s, past the last point of the rule (800 um)" % thr
        elif tf < 100:
            where = "%.1f 1/s, below the first row (100 um)" % thr
        elif tf > 600:
            where = "%.1f 1/s, %.0f um of TF, past the last row" % (thr, tf)
        else:
            where = "%.1f 1/s, %.0f um of TF" % (thr, tf)
        read.append("| %s | %s | %.4f | %.1f | %d (%.1f%%) | %d | %s | %s |" % (N["name"], label, r["scale"], r["median"], r["clot_350"], r["clot_350_pct"], r["dry_350"], nec, where))
    aw = CNT[net]["as_written"]
    rep["@MED_%s@" % net] = "%.1f" % aw["median"]
    rep["@MEDF_%s@" % net] = "%.1f" % rr[1]["median"]
    rep["@MM_%s@" % net] = "%.2f" % aw["mean_over_median"]
    rep["@P9010_%s@" % net] = "%.1f" % (aw["p90"] / aw["p10"])
    rep["@CV_%s@" % net] = "%.2f" % aw["cv"]
    rep["@GAP_%s@" % net] = "%.2g" % (100 * CNT[net]["smallest_gap_to_a_threshold"])
    rep["@R350_%sW@" % net] = "%d (%.1f%%)" % (rr[0]["clot_350"], rr[0]["clot_350_pct"])
    rep["@R350_%sF@" % net] = "%d (%.1f%%)" % (rr[1]["clot_350"], rr[1]["clot_350_pct"])
    rep["@SH100_%s@" % net] = FIRM[net]["A", "m"][100][2].split()[1].strip("(%)")
    rep["@SH600_%s@" % net] = FIRM[net]["A", "m"][600][2].split()[1].strip("(%)")
    # the medians of 28 December as their reports print them
    old1 = part1(OLDTXT[oldd])
    assert "%s 1/s at the median" % rep["@MED_%s@" % net] in old1[5] and "%s 1/s at the median" % rep["@MEDF_%s@" % net] in old1[6], net
rep["@READ@"] = "\n".join(read)
rep["@READ_ARR_THR@"] = "%.1f" % CNT["R"]["readings"][3]["threshold_in_these_runs"]
assert abs(CNT["R"]["readings"][3]["threshold_in_these_runs"] - CNT["F"]["readings"][3]["threshold_in_these_runs"]) < 1e-9
assert 71.7 < CNT["R"]["readings"][3]["threshold_in_these_runs"] < 88.8
rep["@READ_MEAN_F_MED@"] = "%.1f" % CNT["F"]["readings"][4]["median"]
assert CNT["R"]["readings"][4]["clot_350"] + CNT["R"]["readings"][4]["dry_350"] == 61
rep["@ARR_MED@"] = "%.2f" % ARR["median"]
rep["@ARR_MM@"] = "%.2f" % ARR["mean_over_median"]
rep["@ARR_P9010@"] = "%.1f" % ARR["p90_over_p10"]
rep["@SH100_A@"] = "%.1f" % (100 * phi(math.log(19.4 / 77.0) / sd))
rep["@SH600_A@"] = "%.1f" % (100 * phi(math.log(105.9 / 77.0) / sd))
assert not CNT["F"]["groups"] and len(CNT["R"]["groups"]) == 1
g = CNT["R"]["groups"][0]
b = CNT["R"]["boundary_vessels"]
ga, gw = g["by_rule"]["abstract"], g["by_rule"]["width"]
assert g["one_segment_each"] and g["at_the_boundary"] == g["vessels"] == g["flow_out_of_the_box"] and g["share_of_median_low"] <= 1.0 <= g["share_of_median_high"]
assert ga["last_with_one_open_um"] == 400 and ga["first_all_closed_um"] == 500 and ga["group_open_before"] == g["vessels"] and ga["closed_of_the_group"]["400"] == 0
assert ga["without_supply_with_the_group_closed"] == 61 and gw["without_supply_with_the_group_closed"] == 61
assert ga["without_supply_before"] == int(FIRM["R"]["A", "m"][400][2].split()[0]) + int(FIRM["R"]["A", "m"][400][4])
assert gw["last_with_one_open_um"] == 350 and gw["first_all_closed_um"] == 400 and gw["without_supply_before"] == int(FIRM["R"]["W", "m"][350][2].split()[0]) + int(FIRM["R"]["W", "m"][350][4])
assert all(PYROW["R"][rule, L]["all_without_supply"] == ((rule == "abstract" and L >= 500) or (rule == "width" and L >= 400)) for rule in ("abstract", "width") for L in TF)
assert 0 < g["at_array_median_below_350"] < g["vessels"]
rep.update({"@G_N@": str(g["vessels"]), "@G_LO@": "%.2f" % g["shear_low"], "@G_HI@": "%.2f" % g["shear_high"], "@G_SPREAD@": "%.2f" % g["spread_pct"],
            "@G_DLO@": "%.1f" % g["diameter_low_um"], "@G_DHI@": "%.1f" % g["diameter_high_um"], "@G_ARR_LO@": "%.3f" % g["at_array_median_low"], "@G_ARR_HI@": "%.3f" % g["at_array_median_high"],
            "@G_ARR_BELOW@": str(g["at_array_median_below_350"]), "@G_AT_LO@": "%.2f" % g["scaled_low"], "@G_AT_HI@": "%.2f" % g["scaled_high"],
            "@G_ABOVE_400@": "%.1f" % (100 * (g["scaled_low"] / 71.7 - 1)), "@G_BELOW_500@": "%.1f" % (100 * (1 - g["scaled_high"] / 88.8)),
            "@G_BEFORE@": str(ga["without_supply_before"]), "@G_BOPEN@": str(ga["boundary_vessels_open_before"]),
            "@GW_OPEN@": str(gw["group_open_before"]), "@GW_LAST@": str(gw["last_with_one_open_um"]), "@GW_FIRST@": str(gw["first_all_closed_um"]),
            "@B_ALL@": str(b["all"]), "@B_IN@": str(b["in"]), "@B_OUT@": str(b["out"])})

# --- figures quoted in section 5, taken from the tables
f = lambda net, L, col: FIRM[net]["A", "m"][L][col]
x = lambda run, L, col: EXP[run]["A", L][col]
rep.update({"@S5_CLOT_R@": f("R", 350, 2), "@S5_CLOT_F@": f("F", 350, 2), "@S5_DRY_R@": f("R", 350, 4), "@S5_DRY_F@": f("F", 350, 4), "@S5_LEN_R@": f("R", 350, 6), "@S5_LEN_F@": f("F", 350, 6),
            "@S5_R3@": x("R3", 350, 0), "@S5_R4@": x("R4", 350, 0), "@S5_F3@": x("F3", 350, 0), "@S5_F4@": x("F4", 350, 0), "@S5_R4O@": OLDOPEN["R4"][0],
            "@S5_F3_300@": x("F3", 300, 0).rstrip("*"), "@S5_F3_400@": x("F3", 400, 0), "@S5_F3_600@": x("F3", 600, 0)})
rep["@SH350_R@"], rep["@SH350_F@"] = (FIRM[n]["A", "m"][350][2].split()[1].strip("(%)") for n in ("R", "F"))
for n in ("R", "F"):
    assert float(FIRM[n]["A", "m"][400][2].split()[1].strip("(%)")) < 50 < float(FIRM[n]["A", "m"][500][2].split()[1].strip("(%)")), n
assert not any(rep[k].endswith("*") for k in ("@S5_R3@", "@S5_R4@", "@S5_F3@", "@S5_F4@", "@S5_F3_400@", "@S5_F3_600@"))
assert float(OLDOPEN["F4"][0]) == 0.0 and float(OLDOPEN["R3"][0]) == 0.0 and float(OLDOPEN["F3"][0]) == 0.0

TEXT = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "n3d_median_note_text.md"), encoding="utf-8").read()
for k in sorted(rep, key=len, reverse=True):
    assert TEXT.count(k) >= 1, k
    TEXT = TEXT.replace(k, rep[k])
left = re.findall(r"@[A-Z0-9_]+@", TEXT)
assert not left, left
bad = sorted(set(c for c in TEXT if ord(c) > 127))
assert not bad, bad
long = [l for l in TEXT.splitlines() if len(l) > 100 and not l.startswith(("|", "    ", "#", "RUN "))]
assert not long, long[:3]
open(out, "w", newline="\n").write(TEXT)
print("written", out, len(TEXT.splitlines()), "lines")
