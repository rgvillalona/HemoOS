# Assemble refs/network3d_median_results.md: the text of n3d_median_results_text.md with every table
# and every figure taken from the four saved reports of scripts/rule_in_network3d.jl with median=77,
# from the lines their runs printed in the terminal only, from the four reports of 28 December and
# from the prediction. A {{name}} in the text is replaced by what is read here, and the sentences
# that say more than a figure are tested on the way. Written, and tried on stand-ins for the
# reports, before any of the four outputs was seen. Two things were added after the reports had
# been read: the paragraph of "The runs" on how the terminal text was read, and the point under
# "What it does not show" on the two networks at 350 um (the block "both" below).
#
#   python3 -I refs/network3d_median_working/check/n3d_median_results.py refs/network3d_median_prediction.md refs/network3d_median_working refs/network3d_median_working/runs refs/network3d_working/runs refs/network3d_median_results.md
import importlib.util
import json
import os
import re
import sys
import textwrap

sys.dont_write_bytecode = True                       # no __pycache__ beside the checks
note_path, working, runs_dir, old_dir, out_path = sys.argv[1:6]
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("check_median_runs", os.path.join(here, "..", "check_median_runs.py"))
M = importlib.util.module_from_spec(spec)
spec.loader.exec_module(M)
E = M.E                                              # the reader of the reports of 28 December

FILES = {"R3": "network3d_tumor1998_median77.txt", "R4": "network3d_tumor1998_measured_median77.txt",
         "F3": "network3d_tumor_fadu1012_median77.txt", "F4": "network3d_tumor_fadu1012_measured_median77.txt"}
OLD = {"R3": "network3d_tumor1998.txt", "R4": "network3d_tumor1998_measured.txt",
       "F3": "network3d_tumor_fadu1012.txt", "F4": "network3d_tumor_fadu1012_measured.txt"}
NAME = {"R3": "rat network, default values", "R4": "rat network, rat values", "F3": "FaDu, default values", "F4": "FaDu, rat values"}
NET = {"R": ("R3", "R4"), "F": ("F3", "F4")}
LABEL = {"R": "rat network", "F": "FaDu"}
COUNTS = {"R": "counts_Tumor1998.json", "F": "counts_Tumor_FaDu1012.json"}
RUNS = ("R3", "R4", "F3", "F4")
TF = M.TF

N = M.read_note(note_path)
REP, R, C, LOG, TERM, PAST = {}, {}, {}, {}, {}, {}
for run, f in FILES.items():
    reps = E.read_reports(os.path.join(runs_dir, f))
    assert len(reps) == 1 and reps[0]["complete"], "%s: one whole report expected" % f
    assert not reps[0]["aside"] and not reps[0]["joined"], "%s is not a report as the script writes it" % f
    log = []
    c, r, name = M.check(reps[0], N, working, log)
    assert name == run, (f, name)
    REP[run], R[run], C[run], LOG[run] = reps[0], r, c, log
    t = os.path.join(runs_dir, "terminal_lines", f)
    TERM[run] = None
    if os.path.isfile(t):
        lines = [s.strip() for s in open(t, encoding="utf-8").read().split("\n") if s.strip()]
        threads = [int(E.THREADS.match(s).group(1)) for s in lines if E.THREADS.match(s)]
        solves = [tuple(int(x) for x in E.SOLVE.match(s).groups()) for s in lines if E.SOLVE.match(s)]
        assert len(threads) == 1 and len(threads) + len(solves) == len(lines), t
        TERM[run] = (threads[0], solves)
    reps = E.read_reports(os.path.join(old_dir, OLD[run]))
    assert len(reps) == 1 and reps[0]["complete"], OLD[run]
    PAST[run] = E.parse(reps[0])
    assert PAST[run]["h"] == "2.0" and not PAST[run]["problems"], OLD[run]


def firm(net, rule, L):
    """The oxygen-free columns of a row of part 5: the same in both runs on a network."""
    a, b = (R[run]["m5"][rule]["rows"][L] for run in NET[net])
    assert a["firm"] == b["firm"] and a["thr"] == b["thr"], (net, rule, L)
    return a


def oxy(run, rule, L):
    return R[run]["m5"][rule]["rows"][L]["oxy"]              # necrotic, away from the sides, hypoxic, clots alone


def past(run, rule, level, L):
    return PAST[run]["t5"][(rule, level)]["rows"][L]


def level_of(net, key):
    v = {R[run]["m5"][rule][key] for run in NET[net] for rule in ("A", "W")}
    assert len(v) == 1, (net, key, v)
    return v.pop()


def n_vessels(net):
    v = set()
    for run in NET[net]:
        v.add(re.match(r"^Part 5\. The rule on every vessel \(% of the (\d+) vessels;", R[run]["parts"][5][0]).group(1))
    assert len(v) == 1, net
    return v.pop()


def pct_of(cell):
    return re.search(r"\(([\d.]+)%\)", cell).group(1)


def from_log(run, begins):
    line = [s for s in LOG[run] if s.startswith(begins)]
    assert len(line) == 1, (run, begins, len(line))
    return line[0]


def table(head, rows, indent=""):
    lines = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)] + ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(indent + s for s in lines)


def listing(items):
    items = [str(x) for x in items]
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1]


V = {"tol_nec": "%.1f" % N["tol_nec"], "tol_hyp": "%.1f" % N["tol_hyp"], "median": N["median"], "last": N["last"]}

# --- the runs
rows, zero = [], []
for run in RUNS:
    r = R[run]
    if TERM[run]:
        threads, solves = TERM[run]
        want = re.match(r"the (\d+) distinct", r["part7"])
        assert want and len(solves) == int(want.group(1)), (run, len(solves), r["part7"])
        swept = [s[2] for s in solves if s[2] > 0]
        for s in solves:
            if s[2] == 0:
                assert s[0] == s[1], "RUN %s: a solve of no sweeps that is not the set with every vessel without supply: %s" % (run, s)
                zero.append(run)
        cells = [str(threads), str(len(solves)), "%d to %d" % (min(swept), max(swept)), str(sum(s[3] for s in solves))]
    else:
        cells = ["not kept"] * 4
    rows.append(["RUN " + run, NAME[run], "`" + FILES[run] + "`", r["grid"][0] if r["grid"] else "?"] + cells + ["`" + r["last"] + "`"])
V["table:runs"] = table(["run", "network, oxygen values", "report", "cells of 2 um", "threads", "oxygen solves", "sweeps a solve", "seconds in the solves", "last line"], rows)
assert all(TERM[run] for run in RUNS), "the terminal lines of a run are not kept: the sentences about threads and solves are written for all four"
assert {TERM[run][0] for run in RUNS} == {4}, "not every run was made on four threads"
V["runs:zero"] = ("The sweeps leave out one solve in RUN%s %s: the set with every vessel without supply, which the solver answers without a sweep." % (
    "s" if len(zero) > 1 else "", listing(zero))) if zero else ""
figures = set()
for run in RUNS:
    w = [s for s in R[run]["wrote"] if s.startswith("wrote figures/")]
    assert len(w) == 1, run
    figures.add(len(re.findall(r"\.svg", w[0])))
assert len(figures) == 1, figures
V["runs:figures"] = {6: "six"}[figures.pop()]

# --- against the prediction
per_run = {C[run].checked for run in RUNS}
assert len(per_run) == 1, per_run
V["check:per_run"] = str(per_run.pop())
rows, big, stars, plain = [], {"nec": 0.0, "hyp": 0.0}, [0, 0], [0, 0]
for run in RUNS:
    s = re.search(r"figures with a star: (\d+) of (\d+) read exactly", from_log(run, "  figures with a star: "))
    line = from_log(run, "  the other figures: ")
    p = re.search(r"the other figures: (\d+) of (\d+) within the tolerance", line)
    w = dict(re.findall(r"(necrotic|away from sides|hypoxic|clots alone) ([+-]?\d+\.\d+) \(", line))
    assert sorted(w) == ["away from sides", "clots alone", "hypoxic", "necrotic"], (run, w)
    stars[0] += int(s.group(1)); stars[1] += int(s.group(2)); plain[0] += int(p.group(1)); plain[1] += int(p.group(2))
    assert int(s.group(2)) == N["stars"][run] and int(s.group(2)) + int(p.group(2)) == 64, run
    big["nec"] = max(big["nec"], *(abs(float(w[k])) for k in ("necrotic", "away from sides", "clots alone")))
    big["hyp"] = max(big["hyp"], abs(float(w["hypoxic"])))
    marks = R[run]["marks"]
    rows.append(["RUN " + run, C[run].checked, len(C[run].misses), "%s of %s" % (s.group(1), s.group(2)), w["necrotic"], w["away from sides"], w["clots alone"], w["hypoxic"],
                 "%d of %d" % (sum(1 for x in marks if x.startswith("PASS")), len(marks))])
V["table:check"] = table(["run", "items checked", "items that miss", "figures with a star that read as given", "necrotic, whole box", "necrotic, away from the sides",
                          "necrotic, clots alone", "hypoxic", "the script's own checks passed"], rows)
V["stars:total"], V["plain:total"] = str(stars[1]), str(plain[1])
total, missed = sum(C[run].checked for run in RUNS), sum(len(C[run].misses) for run in RUNS)
HOLDS = missed == 0
if HOLDS:
    assert stars[0] == stars[1] and plain[0] == plain[1] and big["nec"] <= N["tol_nec"] + 1e-9 and big["hyp"] <= N["tol_hyp"] + 1e-9
    assert all(R[run]["h"] == "2.0" and R[run]["last"] == N["last"] for run in RUNS)
    V["check:verdict"] = ("All %d items hold. No line or column marked firm reads otherwise, all %d figures with a star read as given, the largest difference of another figure "
                          "from the one given is %.1f points for a necrotic one (%.1f allowed) and %.1f for a hypoxic one (%.1f allowed), and every run ends `%s`." % (
                              total, stars[1], big["nec"], N["tol_nec"], big["hyp"], N["tol_hyp"], N["last"]))
else:
    V["check:verdict"] = "\n".join(["%d of the %d items miss:" % (missed, total), ""] + ["- RUN %s: %s" % (run, m) for run in RUNS for m in C[run].misses])
    print("NOT ALL ITEMS HOLD (%d of %d miss): the sentences of the text were written for none missing and must be read again" % (missed, total))
seen = []
for run in RUNS:
    m = re.search(r": all (\d+) lines identical$", from_log(run, "  the first lines of the report against those printed"))
    assert m, "RUN %s: its first lines are not those seen on cells of 2 um before the runs" % run
    seen.append(int(m.group(1)))
V["seen:lines"] = listing(seen)
for net, (a, b) in NET.items():
    assert R[a]["part1"] == R[b]["part1"] and R[a]["part6"] == R[b]["part6"] and R[a]["grid"] == R[b]["grid"], (a, b)
    for rule in ("A", "W"):
        for L in TF:
            firm(net, rule, L)                                # "the same vessels clotted and left without blood"
    V[net + ":scale"], V[net + ":inflow"] = level_of(net, "scale"), level_of(net, "inflow")
    assert M.E.same_number(level_of(net, "median"), N["median"]), net

# --- what the runs printed
rows = []
for net in ("R", "F"):
    for rule, name in (("A", "the abstract's rule"), ("W", "own-width rule")):
        cells = []
        for L in TF:
            f = firm(net, rule, L)["firm"]
            n, dry = f[0].split()[0], f[2]
            cells.append(n if dry == "0" else "%s + %s" % (n, dry))
        rows.append(["%s, %s vessels" % (LABEL[net], n_vessels(net)), name] + cells)
V["table:clotted"] = table(["network", "rule"] + ["%d um of TF" % L for L in TF], rows)
f = firm("R", "A", 350)["firm"]
V["example:clotted"], V["example:dry"] = f[0].split()[0], f[2]
assert int(V["example:dry"]) > 0                             # the example "22 + 14" has two parts

rows = []
for run in RUNS:
    o = R[run]["open"]
    assert tuple(o) == tuple(PAST[run]["open"]), "RUN %s: every vessel open does not read as on 28 December" % run     # "These read as on 28 December"
    rows.append([NAME[run], o[0], o[1], o[2], o[3]])
V["table:open"] = table(["network, oxygen values", "necrotic", "hypoxic", "necrotic, away from the sides", "hypoxic, away from the sides"], rows)

for key, rule in (("table:necrotic", "A"), ("table:necrotic_width", "W")):
    rows = [[NAME[run], R[run]["open"][0]] + [oxy(run, rule, L)[0] for L in TF] for run in RUNS]
    V[key] = table(["network, oxygen values", "every vessel open"] + ["%d um of TF" % L for L in TF], rows)

rows = []
for run in RUNS:
    f, o = firm(run[0], "A", 350)["firm"], oxy(run, "A", 350)
    rows.append([NAME[run], f[0], f[2], f[4], o[0], o[1], o[2], o[3]])
V["table:350"] = table(["network, oxygen values", "vessels clotted", "more left without blood", "vessel length without supply, %", "necrotic, whole box",
                        "necrotic, away from the sides", "hypoxic", "necrotic with the clots alone"], rows)

# --- the three flow levels on one axis: the threshold over the median wall shear rate of the vessels at the level
AXIS, AT_ONE, SAME = {}, {}, []
for net in ("R", "F"):
    K = json.load(open(os.path.join(working, "python", COUNTS[net]), encoding="utf-8"))
    thr = {row["L"]: row["thr20"] for row in K["rows"] if row["rule"] == "abstract"}
    assert sorted(thr) == sorted(TF), net
    rd = K["readings"]
    assert "as written" in rd[0]["name"] and "factor" in rd[1]["name"] and rd[2]["name"].startswith("median %s 1/s" % N["median"]), [x["name"] for x in rd[:3]]
    levels = (("written", "as written (28 December)", rd[0]), ("factor", "40 nl/min (28 December)", rd[1]), ("median", "median %s 1/s (these runs)" % N["median"], rd[2]))
    a, b = NET[net]
    assert abs(rd[1]["inflow_nl_min"] - 40.0) < 1e-3 and PAST[a]["t5"][("A", "factor")]["inflow"] == "40.0", net      # "40 nl/min"
    pts = []
    for key, label, reading in levels:
        for L in TF:
            if key == "median":
                fa, fb = R[a]["m5"]["A"]["rows"][L], R[b]["m5"]["A"]["rows"][L]
            else:
                fa, fb = past(a, "A", key, L), past(b, "A", key, L)
            assert fa["firm"] == fb["firm"], (net, key, L)
            assert abs(float(fa["thr"]) - thr[L]) < 0.0501, (net, L, fa["thr"], thr[L])
            pts.append({"x": thr[L] / reading["median"], "level": label, "key": key, "L": L, "firm": fa["firm"], "nec": (fa["oxy"][0], fb["oxy"][0]),
                        "oxy": (fa["oxy"], fb["oxy"]), "n": int(fa["firm"][0].split()[0]), "without": int(fa["firm"][0].split()[0]) + int(fa["firm"][2])})
        if key == "median":
            assert abs(reading["median"] - float(N["median"])) < 1e-9
    pts.sort(key=lambda p: p["x"])
    AXIS[net] = pts
    own = rd[3]                                               # the level that puts the median at the array's own median: counted, not run
    assert own["name"].startswith("median 63.1 1/s") and abs(own["threshold_350_over_median"] - 1.0) < 0.001, own["name"]
    AT_ONE[net] = ("%d (%.1f%%)" % (own["clot_350"], own["clot_350_pct"]), str(own["dry_350"]), "%.1f" % own["nosupply_len_350"])
    for row in K["rows"]:                                     # rows of these runs whose vessels without supply are those of a row of 28 December
        if row["rule"] == "abstract":
            for lev, rule, L, kind in row["both_same_as"]:
                if rule == "abstract" and kind == "both":
                    SAME.append((net, row["L"], {"w": "written", "f": "factor"}[lev], L))
    V["table:axis:" + net] = table(["threshold / median shear rate", "flow level", "TF length, um", "vessels clotted", "more left without blood",
                                    "vessel length without supply, %", "necrotic, default values", "necrotic, rat values"],
                                   [["%.3f" % p["x"], p["level"], p["L"], p["firm"][0], p["firm"][2], p["firm"][4], p["nec"][0], p["nec"][1]] for p in pts])
    V[net + ":axis:min"], V[net + ":axis:max"] = "%.2f" % pts[0]["x"], "%.2f" % pts[-1]["x"]
    V[net + ":axis:rows"] = str(len(pts))
    assert len(pts) == 3 * len(TF)

# along the axis: the clotted vessels are nested, so their number, the vessels without supply and the necrotic shares should not fall
falls = {"clotted": 0, "without": 0, "nec": []}
for net in ("R", "F"):
    pts = AXIS[net]
    for p, q in zip(pts, pts[1:]):
        falls["clotted"] += q["n"] < p["n"]
        falls["without"] += q["without"] < p["without"] or float(q["firm"][4]) < float(p["firm"][4])
        for k in (0, 1):
            d = float(q["nec"][k]) - float(p["nec"][k])
            if d < -1e-9:
                falls["nec"].append((-d, LABEL[net], ("default", "rat")[k], p, q))
assert falls["clotted"] == 0 and falls["without"] == 0, "along the axis the clotted vessels or those without supply fall somewhere: the sets are not nested as the text says"
if not falls["nec"]:
    V["axis:monotone"] = "Along each axis the necrotic share never falls from one row to the next, with either set of oxygen values."
else:
    d, label, which, p, q = max(falls["nec"], key=lambda t: t[0])
    V["axis:monotone"] = ("Along the axes the necrotic share falls from one row to the next in %d places, by %.1f points at most (%s, %s oxygen values, from the row for %d um "
                          "of TF at %s to the row for %d um at %s)." % (len(falls["nec"]), d, label, which, p["L"], p["level"], q["L"], q["level"]))

# rows of these runs that leave the vessels of a row of 28 December without supply: one place on the curve, reached at two levels
agree = 0
for net, L_new, key, L_old in SAME:
    new = [p for p in AXIS[net] if p["key"] == "median" and p["L"] == L_new]
    old = [p for p in AXIS[net] if p["key"] == key and p["L"] == L_old]
    assert len(new) == 1 and len(old) == 1, (net, L_new, key, L_old)
    assert new[0]["without"] == old[0]["without"] and new[0]["firm"][4] == old[0]["firm"][4], (net, L_new, key, L_old)      # the same vessels: the same number and length
    agree += all(new[0]["oxy"][k][:3] == old[0]["oxy"][k][:3] for k in (0, 1))                                             # necrotic, away from the sides, hypoxic
assert len(SAME) >= 2 and len({(net, key, L_old) for net, L_new, key, L_old in SAME}) == len(SAME)                              # so many different rows of 28 December
V["axis:same"] = ("By the count made apart from the script, %d rows of 28 December leave the same vessels without supply as a row of these runs (the last table of section 2 of "
                  "the prediction). Each such pair is one place on the curve reached at two flow levels, and %s the runs print the same necrotic and hypoxic shares, "
                  "with both sets of oxygen values." % (len(SAME), "in every pair" if agree == len(SAME) else "in %d of them" % agree))

# what the rows of these runs add on each axis
added = []
for net in ("R", "F"):
    old = sorted(p["x"] for p in AXIS[net] if p["key"] != "median")
    new = [p for p in AXIS[net] if p["key"] == "median"]
    above = [x for x in old if x >= 1.0]
    if not above:
        beyond = [p for p in new if p["x"] > old[-1]]
        assert beyond, net
        added.append("In the %s the rows of 28 December end at %.2f, and %d rows of these runs lie beyond (%s um of TF), up to %.2f." % (
            "rat network" if net == "R" else LABEL[net], old[-1], len(beyond), listing([p["L"] for p in beyond]), new[-1]["x"]))
    else:
        lo, hi = max(x for x in old if x < 1.0), min(above)
        inside = [p for p in new if lo < p["x"] < hi]
        assert inside, net
        added.append("In %s the rows of 28 December reach from %.2f to %.2f but have none between %.2f and %.2f, where 1.0 lies; %d rows of these runs lie there (%s um of TF)." % (
            LABEL[net], old[0], old[-1], lo, hi, len(inside), listing([p["L"] for p in inside])))
V["axis:added"] = " ".join(added)

# half of the vessels clot where the threshold is the median: between which rows of these runs that lies
for net in ("R", "F"):
    med = [p for p in AXIS[net] if p["key"] == "median"]
    below, above = [p for p in med if p["x"] < 1.0][-1], [p for p in med if p["x"] >= 1.0][0]
    assert (below["L"], above["L"]) == (400, 500), (net, below["L"], above["L"])                      # "between the rows for 400 and 500 um"
    assert float(pct_of(below["firm"][0])) < 50.0 <= float(pct_of(above["firm"][0])), net             # "half is passed between" them
    V[net + ":half:below"], V[net + ":half:above"] = below["firm"][0], above["firm"][0]
    V[net + ":half:x"] = "%.2f and %.2f" % (below["x"], above["x"])
    for k, which in ((0, "default"), (1, "rat")):
        V["%s:half:%s" % (net, which)] = "%s and %s%%" % (below["nec"][k], above["nec"][k])
    V[net + ":half:without"] = "%s and %s%%" % (below["firm"][4], above["firm"][4])
assert V["R:half:x"] == V["F:half:x"]
V["half:x"] = V.pop("R:half:x")
del V["F:half:x"], V["R:half:without"]
V["F:one:clotted"], V["F:one:dry"], V["F:one:without"] = AT_ONE["F"]
assert firm("R", "A", 500)["firm"][4] == "100.0"                                                      # "the second is the step": every vessel without supply

# --- what can be said
for net in ("R", "F"):
    f = firm(net, "A", 350)["firm"]
    V[net + ":350:clotted"], V[net + ":350:dry"], V[net + ":350:without"], V[net + ":350:pct"] = f[0], f[2], f[4], pct_of(f[0])
    assert int(f[2]) > 0, net                                                                         # "The clots leave ... more without blood"
assert n_vessels("R") == "61" and n_vessels("F") == "295"                                             # "the 61 vessels", "FaDu's 295"
rows = []
for net in ("R", "F"):
    cells = []
    for run in NET[net]:
        nec, o = oxy(run, "A", 350)[0], R[run]["open"][0]
        cells.append(nec if float(o) == 0.0 else "%s (%s)" % (nec, o))
    rows.append([LABEL[net]] + cells)
V["table:summary"] = table(["", "default oxygen values", "rat oxygen values"], rows, indent="  ")
steep = [(L, oxy("F3", "A", L)[0], firm("F", "A", L)["firm"][4]) for L in (300, 400, 600)]
assert float(steep[0][1]) < float(steep[1][1]) < float(steep[2][1]), steep                            # "rises"
V["F3:steep"] = "%s%% of the tissue is necrotic with %d um of TF, where %s%% of the vessel length is without supply, %s%% with %d um (%s%%) and %s%% with %d um (%s%%)" % (
    steep[0][1], steep[0][0], steep[0][2], steep[1][1], steep[1][0], steep[1][2], steep[2][1], steep[2][0], steep[2][2])
# the tissue lost with the clotted vessels alone, against the loss when the vessels they leave without blood are taken away too
def alone(run, Ls):
    return listing([oxy(run, "A", L)[3] for L in Ls]) + "%", listing([oxy(run, "A", L)[0] for L in Ls]) + "%"


V["F3:alone"], V["F3:with"] = alone("F3", (400, 500))
V["F4:alone"], V["F4:with"] = alone("F4", (400, 500))
for run in ("F3", "F4"):
    for L in (400, 500):                                                                              # "most of the tissue lost": more than the clotted vessels alone add
        o, base = oxy(run, "A", L), float(R[run]["open"][0])
        assert float(o[0]) - float(o[3]) > float(o[3]) - base, "%s, %d um: the clotted vessels alone lose as much as the vessels they leave without blood add" % (run, L)
for run in ("R3", "R4"):                                                                              # the rat network before its step: the two figures, and no more said
    V[run + ":alone350"], V[run + ":with350"] = oxy(run, "A", 350)[3], oxy(run, "A", 350)[0]
V["F:clotted:400_500"] = "%s and %s" % (firm("F", "A", 400)["firm"][0], firm("F", "A", 500)["firm"][0])
dense = [re.search(r"as dense as straight parallel vessels ([\d.]+) um apart", s_) for s_ in R["F3"]["part1"]]
dense = [m.group(1) for m in dense if m]
assert len(dense) == 1 and abs(float(dense[0]) - 78.0) < 1.5, dense                                   # "about the spacing" of the array run at 78 um
V["F:dense"] = dense[0]
array78 = os.path.join(here, "..", "..", "..", "expected", "step3_array_78_cv0.7_n160.txt")
row = [m for m in (re.match(r"^\s*350\s+63\.0\s+[\d.]+\s+([\d.]+) \([\d.]+-[\d.]+\)\s+([\d.]+) \(([\d.]+)-([\d.]+)\)\s+[\d.]+\s+(\d+) of (\d+)\s*$", s_)
                   for s_ in open(array78, encoding="utf-8").read().split("\n")) if m]
assert len(row) == 1 and row[0].group(2, 3, 4, 5) == ("0.0", "0.0", "0.0", "0"), "the array at 78 um does not read 'no necrosis in any draw' at 350 um"
V["array78"] = "%s%% of its scored vessels blocked on average and no necrosis in any of %s draws" % (row[0].group(1), row[0].group(6))
assert float(oxy("F3", "A", 400)[3]) < 1.0 and float(oxy("F3", "A", 500)[3]) < 1.0                    # "FaDu's clotted vessels alone leave next to none"

# the step of the rat network: the rows the prediction says read 100% for a reason that lies in the file
full = {"A": [L for L in TF if firm("R", "A", L)["firm"][4] == "100.0"], "W": [L for L in TF if firm("R", "W", L)["firm"][4] == "100.0"]}
assert full == {"A": [500, 600], "W": [400, 500, 600]}, full
for run in NET["R"]:
    for rule in ("A", "W"):
        assert all(oxy(run, rule, L)[:3] == ["100.0", "100.0", "0.0"] for L in full[rule]), (run, rule)
assert not [L for L in TF if firm("F", "A", L)["firm"][4] == "100.0" or firm("F", "W", L)["firm"][4] == "100.0"]   # "FaDu has no such rows"
V["R:before_step"] = "%s%% (default values) and %s%% (rat values)" % (oxy("R3", "A", 400)[0], oxy("R4", "A", 400)[0])

# The two networks beside each other at 350 um, with the rows on either side. Added after the four reports
# had been read (the text says so): the rows for 350 um read alike, and that is not agreement.
def both(L):
    return [(oxy(a, "A", L)[0], oxy(b, "A", L)[0]) for a, b in zip(NET["R"], NET["F"])]              # (rat network, FaDu): default values, then rat values


at = {L: both(L) for L in (300, 350, 400)}
for k in (0, 1):
    assert abs(float(at[350][k][0]) - float(at[350][k][1])) < 5.0, at[350]                            # "nearly the same share"
    assert float(at[300][k][0]) > float(at[300][k][1]), at[300]                                       # "With 300 um of TF the rat network loses more"
    assert float(at[400][k][1]) > float(at[400][k][0]), at[400]                                       # "with 400 um FaDu does"
V["two:350"] = "%s and %s%% with the default oxygen values and %s and %s%% with the rat values" % (at[350][0] + at[350][1])
V["two:300"] = "%s against %s%% with the default values, %s against %s%% with the rat values" % (at[300][0] + at[300][1])
V["two:400"] = "%s against %s%%, and %s against %s%%" % (at[400][0][1], at[400][0][0], at[400][1][1], at[400][1][0])

text = open(os.path.join(here, "n3d_median_results_text.md"), encoding="utf-8").read()
used = set()


def put(m):
    used.add(m.group(1))
    return V[m.group(1)]


def reflow(text, width=100):
    """Wrap the paragraphs and list items again after the figures are in. Headings, tables and indented commands stay."""
    out, cur = [], []

    def flush():
        if cur:
            body = " ".join(s.strip() for s in cur)
            out.extend(textwrap.wrap(body, width=width, subsequent_indent="  " if body.startswith("- ") else "", break_long_words=False, break_on_hyphens=False))
            cur.clear()

    for line in text.split("\n"):
        prose = line.strip() != "" and not line.startswith("#") and not line.lstrip().startswith("|") and not line.startswith("    ")
        if not prose:
            flush()
            out.append(line)
            continue
        if line.startswith("- "):
            flush()
        cur.append(line)
    flush()
    return "\n".join(out)


text = reflow(re.sub(r"\{\{([^{}]+)\}\}", put, text))
assert used == set(V), sorted(set(V) - used)
assert "{{" not in text and "}}" not in text
assert all(ord(ch) < 128 for ch in text), "the note is kept in plain ASCII"
open(out_path, "w", encoding="utf-8", newline="\n").write(text)
print("wrote %s: %d lines, %d placeholders filled from %d reports and %d of 28 December; %s" % (
    os.path.basename(out_path), text.count("\n"), len(used), len(R), len(PAST), "all items hold" if HOLDS else "%d ITEMS MISS" % missed))
