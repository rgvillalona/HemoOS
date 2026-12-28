# The outputs of scripts/rule_in_network3d.jl with median=77 against refs/network3d_median_prediction.md,
# item by item. Written with that note and before any of the four outputs was seen. The items and their
# tolerances are the note's own ("What decides it"): this file reads them from the note and holds no
# expected figure of its own. A figure the note marks with a star must read exactly; the others lie
# within the note's tolerance.
#
#   python3 -I refs/network3d_median_working/check_median_runs.py refs/network3d_median_prediction.md refs/network3d_median_working <report> ...
#   python3 -I refs/network3d_median_working/check_median_runs.py --save <folder> refs/network3d_median_prediction.md refs/network3d_median_working <report> ...
#
# A report is the text a run printed in the terminal, or the .txt it wrote into results/. Reading the
# reports, setting the terminal-only lines aside and joining lines a terminal broke at its width are
# done by the code that read the outputs of 28 December (refs/network3d_working/check_runs.py). With
# --save, each report that reaches its last line is written to the folder under the name its own
# "wrote results/..." line gives, and the lines set aside go into <folder>/terminal_lines/.
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "network3d_working"))
import check_runs as E

TF = E.TF
RUNS = {("Tumor1998", False): "R3", ("Tumor1998", True): "R4", ("Tumor_FaDu1012", False): "F3", ("Tumor_FaDu1012", True): "F4"}
SEEN = {"R3": "network3d_tumor1998_median77.txt", "R4": "network3d_tumor1998_measured_median77.txt",
        "F3": "network3d_tumor_fadu1012_median77.txt", "F4": "network3d_tumor_fadu1012_measured_median77.txt"}
LEVEL = re.compile(r", at the flows times ([\d.]+), which puts the median wall shear rate of the vessels at ([\d.]+) 1/s \(([\d.]+) nl/min\):$")
DRAWN = re.compile(r"^drawn \(median([\d.]+)\): 350 um of TF, the abstract's rule, .*: (\d+) vessels clotted, (\d+) more left without blood, ([\d.]+)% of the tissue necrotic$")


def read_note(path):
    L = open(path, encoding="utf-8").read().split("\n")
    flat = " ".join(s.strip() for s in L)
    N = {}
    m = re.search(r"within ([\d.]+) points of the figure given, and every other hypoxic figure within ([\d.]+) points", flat)
    N["tol_nec"], N["tol_hyp"] = float(m.group(1)), float(m.group(2))
    N["last"] = re.search(r"Each run ends `(\d+ of \d+ checks passed)`", flat).group(1)

    def block(first_line, joined):
        """The indented block after a line. joined: one item a line in the report, wrapped in the note."""
        i = next(k for k, s in enumerate(L) if s.startswith(first_line)) + 1
        while L[i].strip() == "":
            i += 1
        out = []
        while i < len(L) and L[i].startswith("    "):
            if joined and L[i].startswith("      "):
                out[-1] += " " + L[i].strip()
            else:
                out.append(L[i].strip())
            i += 1
        return out

    N["part1"] = {"R": block("RUNs R3 and R4, part 1", True), "F": block("RUNs F3 and F4, part 1", True)}
    m = re.search(r"largest imbalance ([\d.]+)% in the rat file, ([\d.]+)% in FaDu's", flat)
    N["imbalance"] = {"R": m.group(1), "F": m.group(2)}
    N["pass_lines"] = 4
    i = next(k for k, s in enumerate(L) if s.startswith("| run | cells |"))
    N["grid"] = {}
    for c in E.table_after(L, i):          # the run is named on every row, the grid on the first of its three
        if c[1]:
            N["grid"][c[0]] = {"cells": c[1], "lumens": c[2], "vessels": []}
        N["grid"][c[0]]["vessels"].append((c[3], c[4], c[5], c[6]))
    i = next(k for k, s in enumerate(L) if s.startswith("| run | necrotic | hypoxic |"))
    N["open"] = {c[0]: c[1:5] for c in E.table_after(L, i)}
    N["firm5"] = {}
    for k, s in enumerate(L):
        m = re.match(r"^RUNs (R3 and R4|F3 and F4), flows times ([\d.]+) \(([\d.]+) nl/min\), (\d+) vessels:$", s)
        if m:
            rows = {}
            for c in E.table_after(L, k):
                rows[int(c[0])] = {"A": c[1:6], "W": c[6:11]}
            N["firm5"][m.group(1)[0]] = {"scale": m.group(2), "inflow": m.group(3), "vessels": m.group(4), "rows": rows}
    m = re.search(r'The column "20-um threshold" reads ([\d., ]+?) in every table', flat)
    N["thresholds"] = [x.strip() for x in m.group(1).split(",")]
    N["part6"] = {"R": block("Part 6, RUNs R3 and R4:", False), "F": block("Part 6, RUNs F3 and F4:", False)}
    m = re.search(r"Part 7 begins `(the \d+ distinct sets solved)` in RUNs R3 and R4 and `(the \d+ distinct sets solved)` in RUNs F3 and F4", flat)
    N["part7"] = {"R": m.group(1), "F": m.group(2)}
    N["oxy5"], N["from_cells"], N["stars"] = {}, {}, {}
    for k, s in enumerate(L):
        m = re.match(r"^RUN (R3|R4|F3|F4), .* \(from cells of (\d+) um; (\d+) of 64 figures carry a star\):$", s)
        if m:
            rows = {}
            for c in E.table_after(L, k):
                rows[int(c[0])] = {"A": c[1:5], "W": c[5:9]}
            N["oxy5"][m.group(1)] = rows
            N["from_cells"][m.group(1)] = m.group(2)
            N["stars"][m.group(1)] = int(m.group(3))
    m = re.search(r"puts the median wall shear rate of the vessels at ([\d.]+) 1/s", flat)
    N["median"] = m.group(1)
    assert len(N["part1"]["R"]) == 7 and len(N["part1"]["F"]) == 7, "part 1 of the note"
    assert sorted(N["grid"]) == ["F3", "F4", "R3", "R4"] and all(len(g["vessels"]) == 3 for g in N["grid"].values()), "grid table of the note"
    assert sorted(N["open"]) == ["F3", "F4", "R3", "R4"], "table for every vessel open"
    assert sorted(N["firm5"]) == ["F", "R"] and all(sorted(t["rows"]) == sorted(TF) for t in N["firm5"].values()), "part 5 tables of the note"
    assert sorted(N["oxy5"]) == ["F3", "F4", "R3", "R4"] and all(sorted(t) == sorted(TF) for t in N["oxy5"].values()), "section 2 tables of the note"
    assert len(N["thresholds"]) == 8 and len(N["part6"]["R"]) == 11 and len(N["part6"]["F"]) == 11, "thresholds and part 6 of the note"
    for run, rows in N["oxy5"].items():
        n = sum(1 for r in rows.values() for rule in "AW" for x in r[rule] if x.endswith("*"))
        assert n == N["stars"][run], "the stars of RUN %s: the heading says %d, the table has %d" % (run, N["stars"][run], n)
    return N


def parse(rep):
    R = E.parse(rep)                       # the parts every report has; its part 5 and 'drawn' are for the levels of 28 December
    R["problems"] = []
    R["m5"] = {}
    cur = None
    for s in R["parts"].get(5, [])[1:]:
        if s.startswith("  the abstract's rule") or s.startswith("  the rule for the vessel's own width"):
            rule = "A" if s.startswith("  the abstract's rule") else "W"
            m = LEVEL.search(s)
            cur = None
            if not m:
                R["problems"].append("part 5 has a table that is not at a median wall shear rate: %s" % s.strip())
            elif rule in R["m5"]:
                R["problems"].append("part 5 has the table of rule %s twice" % rule)
            else:
                cur = rule
                R["m5"][rule] = {"scale": m.group(1), "median": m.group(2), "inflow": m.group(3), "rows": {}}
        elif cur and re.match(r"^    \d+ ", s):
            t = s.split()
            if len(t) != 12:
                R["problems"].append("a row of part 5 has %d fields, not 12: %s" % (len(t), s.strip()))
                continue
            R["m5"][cur]["rows"][int(t[0])] = {"thr": t[1], "firm": [t[2] + " " + t[3], t[4], t[5], t[6], t[7]], "oxy": [t[8], t[9], t[10], t[11]]}
    R["drawn_median"] = [DRAWN.match(s).groups() for s in rep["lines"] if DRAWN.match(s)]
    return R


def check(rep, N, working, out):
    R = parse(rep)
    C = E.Count()
    run = RUNS.get((R["folder"], R["measured"]))
    say = out.append
    title = "RUN %s" % run if run else "a report that is none of the four runs"
    say("=== %s: %s, %s oxygen values, cells of %s um ===" % (title, R["folder"], "rat" if R["measured"] else "default", R["h"]))
    say("  read from %s" % os.path.basename(rep["path"]))
    if rep["threads"] is not None or rep["solves"]:
        sw = [s[2] for s in rep["solves"]]
        say("  set aside as terminal lines: %s%d lines of oxygen solves%s" % (
            "the thread line (%d threads), " % rep["threads"] if rep["threads"] is not None else "", len(rep["solves"]),
            " (%d to %d sweeps; %d s in all, the longest %d s)" % (min(sw), max(sw), sum(s[3] for s in rep["solves"]), max(s[3] for s in rep["solves"])) if sw else ""))
    if rep["joined"]:
        say("  NOTE  %d lines were broken at the width of the terminal and have been joined again" % rep["joined"])
    for p in R["problems"]:
        C.item(False, p)
    if run is None:
        C.item(False, "the report names the network %s, which is none of the two" % R["folder"])
        say("  not one of the four runs; nothing compared")
        return C, R, run
    net = run[0]
    if not rep["complete"]:
        C.item(False, "the report stops before its last line (N of N checks passed): the run was not finished when this was copied, or the text is cut")
    C.item(R["h"] == "2.0", "cells of %s um; the note is about cells of 2.0 um" % R["h"])
    C.item(R["measured"] or R["default"], "the oxygen line names neither of the two sets of values")

    say("section 1 of the note, firm")
    exp, got = N["part1"][net], R["part1"]
    ok = sum(1 for k, e in enumerate(exp) if C.item(k < len(got) and got[k] == e, "part 1, line %d: expected [%s], the run printed [%s]" % (k + 1, e, got[k] if k < len(got) else "nothing")))
    C.item(len(got) == len(exp), "part 1 has %d lines, the note gives %d" % (len(got), len(exp)))
    say("  part 1, the network and the level: %d of %d lines read as given%s" % (ok, len(exp), "" if len(got) == len(exp) else "; the run printed %d lines" % len(got)))
    marks = R["part1_marks"]
    ok1 = C.item(len(marks) == N["pass_lines"] and all(s.startswith("PASS") for s in marks), "part 1 should end with %d PASS lines; the run printed %s" % (N["pass_lines"], [s[:4] for s in marks]))
    imb = next((re.search(r"largest imbalance ([\d.]+)% of the flow", s) for s in marks if "flow is conserved" in s), None)
    ok2 = C.item(bool(imb) and imb.group(1) == N["imbalance"][net], "largest imbalance: expected %s%%, the run printed %s" % (N["imbalance"][net], imb.group(1) + "%" if imb else "none"))
    say("  the PASS lines of part 1: %s; largest imbalance %s" % ("four, as given" if ok1 else "NOT as given", (imb.group(1) + "%" if imb else "not printed") + (", as given" if ok2 else ", NOT as given")))
    # part 3
    g = N["grid"][run]
    n3 = [0, 0]

    def g3(ok, what):
        n3[1] += 1
        n3[0] += 1 if C.item(ok, what) else 0

    g3(R["grid"] is not None and R["grid"][0] == g["cells"], "grid: expected %s, the run printed %s" % (g["cells"], R["grid"][0] if R["grid"] else "nothing"))
    g3(R["grid"] is not None and E.same_number(R["grid"][1], g["lumens"]), "lumens: expected %s%% of the cells, the run printed %s" % (g["lumens"], R["grid"][1] if R["grid"] else "nothing"))
    for k, e in enumerate(g["vessels"]):
        v = R["vessels"][k] if k < len(R["vessels"]) else None
        for c, name in ((0, "width"), (1, "distance in one dimension"), (2, "distance with the centre line through a cell"), (3, "distance with the centre line along an edge")):
            g3(v is not None and E.same_number(v[c], e[c]), "one vessel alone, %s um wide, %s: expected %s, the run printed %s" % (e[0], name, e[c], v[c] if v else "nothing"))
    say("  part 3, the grid and one vessel alone: %d of %d as given" % (n3[0], n3[1]))
    # part 4
    e, o = N["open"][run], R["open"]
    names4 = ("necrotic", "hypoxic", "necrotic away from the sides", "hypoxic away from the sides")
    ok = sum(1 for k in range(4) if C.item(o is not None and E.same_number(o[k], e[k]), "part 4, every vessel open, %s: expected %s, the run printed %s" % (names4[k], e[k], o[k] if o else "nothing")))
    say("  part 4, every vessel open: %d of 4 as given (%s)" % (ok, ", ".join(o) if o else "not printed"))
    # part 5, the columns that do not depend on oxygen
    n5 = [0, 0]

    def f5(ok, what):
        n5[1] += 1
        n5[0] += 1 if C.item(ok, what) else 0

    names = ("vessels clotted", "% of length clotted", "more left without blood", "their % of length", "length without supply, %")
    e_tab = N["firm5"][net]
    for rule in ("A", "W"):
        tab = R["m5"].get(rule)
        label = "%s rule" % ("the abstract's" if rule == "A" else "own-width")
        f5(tab is not None and E.same_number(tab["scale"], e_tab["scale"]) and E.same_number(tab["inflow"], e_tab["inflow"]) and E.same_number(tab["median"], N["median"]),
           "part 5, %s: expected the table at the flows times %s for a median of %s 1/s (%s nl/min), the run %s" % (
               label, e_tab["scale"], N["median"], e_tab["inflow"], "printed it at the flows times %s for %s 1/s (%s nl/min)" % (tab["scale"], tab["median"], tab["inflow"]) if tab else "has no such table"))
        for i, L_tf in enumerate(TF):
            row = tab["rows"].get(L_tf) if tab else None
            f5(row is not None and E.same_number(row["thr"], N["thresholds"][i]), "part 5, %s, %d um: threshold expected %s, the run printed %s" % (label, L_tf, N["thresholds"][i], row["thr"] if row else "no row"))
            for c, name in enumerate(names):
                e = e_tab["rows"][L_tf][rule][c]
                gval = row["firm"][c] if row else None
                f5(gval is not None and (gval == e if c == 0 else E.same_number(gval, e)), "part 5, %s, %d um, %s: expected %s, the run printed %s" % (label, L_tf, name, e, gval if gval is not None else "no row"))
    C.item(len(R["m5"]) == 2, "part 5 has %d tables at the median level, not 2" % len(R["m5"]))
    m = re.search(r"% of the (\d+) vessels;", R["parts"].get(5, [""])[0])
    C.item(bool(m) and m.group(1) == e_tab["vessels"], "part 5 is headed for %s vessels, the note gives %s" % (m.group(1) if m else "no number of", e_tab["vessels"]))
    say("  part 5, the columns that do not depend on oxygen (two tables, eight TF lengths): %d of %d as given" % (n5[0], n5[1]))
    exp, got = N["part6"][net], R["part6"]
    ok = sum(1 for k, e in enumerate(exp) if C.item(k < len(got) and got[k] == e, "part 6, line %d: expected [%s], the run printed [%s]" % (k + 1, e, got[k] if k < len(got) else "nothing")))
    C.item(len(got) == len(exp), "part 6 has %d lines, the note gives %d" % (len(got), len(exp)))
    say("  part 6, other readings of the rule: %d of %d lines read as given" % (ok, len(exp)))
    ok = C.item(R["part7"] == N["part7"][net], "part 7: expected to begin [%s], the run printed [%s]" % (N["part7"][net], R["part7"]))
    say("  part 7 begins \"%s\"%s" % (R["part7"], ", as given" if ok else ", NOT as given (%s)" % N["part7"][net]))

    say("section 2 of the note: a figure with a star reads exactly; of the others, from cells of %s um, every necrotic figure within %.1f points and every hypoxic figure within %.1f" % (
        N["from_cells"][run], N["tol_nec"], N["tol_hyp"]))
    worst = {}
    tally = {"star": [0, 0], "tol": [0, 0]}

    def figure(what, e, gval, tol, kind):
        star = e.endswith("*")
        e0 = e.rstrip("*")
        t = tally["star" if star else "tol"]
        t[1] += 1
        if gval is None:
            C.item(False, "%s: expected %s, the run printed nothing" % (what, e))
            return "%s -> none  MISS" % e
        d = float(gval) - float(e0)
        if star:
            ok = E.same_number(gval, e0)
            C.item(ok, "%s: a figure with a star, expected exactly %s, the run printed %s" % (what, e0, gval))
        else:
            ok = abs(d) <= tol + 1e-9
            C.item(ok, "%s: expected %s, the run printed %s, %s points away (%.1f allowed)" % (what, e0, gval, E.signed(d, 2), tol))
            if kind not in worst or abs(d) > abs(worst[kind][0]):
                worst[kind] = (d, what)
        t[0] += 1 if ok else 0
        flag = "" if ok else "  MISS"
        if ok and not star and abs(abs(d) - tol) < 1e-9:
            flag = "  (at the limit)"
        return "%s -> %s%s%s" % (e, gval, "" if star and ok else " (%s)" % E.signed(d, 1), flag)

    say("  the rule (note -> run; a star: exact; else the difference):    necrotic | away from sides | hypoxic | clots alone")
    kinds = (("necrotic", "tol_nec"), ("away from sides", "tol_nec"), ("hypoxic", "tol_hyp"), ("clots alone", "tol_nec"))
    for rule in ("A", "W"):
        tab = R["m5"].get(rule)
        for L_tf in TF:
            row = tab["rows"].get(L_tf) if tab else None
            e = N["oxy5"][run][L_tf][rule]
            bits = [figure("%s rule, %d um of TF, %s" % ("abstract's" if rule == "A" else "own-width", L_tf, name), e[c], row["oxy"][c] if row else None, N[tolname], name)
                    for c, (name, tolname) in enumerate(kinds)]
            say("    %s %3d   %s" % (rule, L_tf, " | ".join(bits)))
    say("  figures with a star: %d of %d read exactly" % tuple(tally["star"]))
    say("  the other figures: %d of %d within the tolerance; the largest differences: %s" % (
        tally["tol"][0], tally["tol"][1], "; ".join("%s %s (%s)" % (k, E.signed(worst[k][0], 2), worst[k][1]) for k in ("necrotic", "away from sides", "hypoxic", "clots alone") if k in worst)))

    say("the end of the run")
    npass = sum(1 for s in R["marks"] if s.startswith("PASS"))
    fails = [s for s in R["marks"] if s.startswith("FAIL")]
    ok = C.item(R["last"] == N["last"], "the run should end [%s]; it ends [%s]" % (N["last"], R["last"]))
    C.item(not fails, "the run printed %d FAIL lines: %s" % (len(fails), " / ".join(fails)))
    say("  last line: %s%s; %d PASS lines and %d FAIL lines" % (R["last"] if R["last"] else "(none)", "" if ok else "  MISS (expected %s)" % N["last"], npass, len(fails)))

    say("besides, which decides nothing")
    seen_path = os.path.join(working, "grid2um", SEEN[run])
    if os.path.isfile(seen_path):
        seen = [s.rstrip() for s in open(seen_path, encoding="utf-8").read().split("\n")]
        seen = [s for s in seen if not E.THREADS.match(s.strip()) and not E.SOLVE.match(s.strip())]
        while seen and seen[-1] == "":
            seen.pop()
        mine = rep["lines"][:len(seen)]
        diff = [k for k in range(len(seen)) if k >= len(mine) or mine[k] != seen[k]]
        say("  the first lines of the report against those printed on cells of 2 um before the runs (grid2um/%s): %s" % (
            SEEN[run], "all %d lines identical" % len(seen) if not diff else "%d of %d lines differ, the first at line %d" % (len(diff), len(seen), diff[0] + 1)))
        for k in diff[:6]:
            say("    seen    : " + seen[k])
            say("    this run: " + (mine[k] if k < len(mine) else "(nothing)"))
    notes = []
    rows7 = {}
    for t in R["sets"]:
        if len(t) == 5:
            rows7.setdefault((t[0], t[1]), []).append((t[2], t[3], t[4]))
    want7 = re.match(r"the (\d+) distinct", R["part7"])
    if want7 and int(want7.group(1)) != len(R["sets"]):
        notes.append("part 7 says %s sets and lists %d" % (want7.group(1), len(R["sets"])))
    if rep["solves"] and want7 and len(rep["solves"]) != int(want7.group(1)):
        notes.append("the terminal shows %d oxygen solves and part 7 says %s sets" % (len(rep["solves"]), want7.group(1)))
    absent = 0
    for rule, tab in R["m5"].items():
        for L_tf, row in tab["rows"].items():
            n_without = str(int(row["firm"][0].split()[0]) + int(row["firm"][2]))
            if (row["oxy"][0], row["oxy"][2], row["oxy"][1]) not in rows7.get((n_without, row["firm"][4]), []):
                absent += 1
    if absent:
        notes.append("%d rows of part 5 have no matching line in part 7" % absent)
    row = R["m5"].get("A", {"rows": {}})["rows"].get(350)
    if len(R["drawn_median"]) != 1:
        notes.append("%d 'drawn' lines at a median level, not 1" % len(R["drawn_median"]))
    elif row and (R["drawn_median"][0][1] != row["firm"][0].split()[0] or R["drawn_median"][0][2] != row["firm"][2] or not E.same_number(R["drawn_median"][0][3], row["oxy"][0])):
        notes.append("the line 'drawn' does not repeat the 350 um row of part 5")
    o = R["open"]
    if o and ("0", "0.0") in rows7 and not any(abs(float(o[0]) - float(r[0])) <= 0.0501 and abs(float(o[1]) - float(r[1])) <= 0.0501 for r in rows7[("0", "0.0")]):
        notes.append("the first line of part 7 does not repeat part 4")
    say("  the report against itself (part 7 holds every row of part 5, the 'drawn' line repeats the 350 um row, the counts of sets agree): %s" % ("consistent" if not notes else "; ".join(notes)))
    say("%s: %d items checked, %d hold, %d miss" % (title, C.checked, C.checked - len(C.misses), len(C.misses)))
    for msg in C.misses:
        say("  MISS  " + msg)
    return C, R, run


def main():
    args = sys.argv[1:]
    save = None
    if args and args[0] == "--save":
        save, args = args[1], args[2:]
    note, working, files = args[0], args[1], args[2:]
    N = read_note(note)
    out, found, total, missed = [], {}, 0, 0
    out.append("The outputs of scripts/rule_in_network3d.jl with median=%s against %s" % (N["median"], os.path.basename(note)))
    out.append("(what decides it, from the note: section 1 reads as given; in section 2 a figure with a star reads as given, another necrotic figure lies within %.1f points and another hypoxic figure within %.1f; each run ends %s)" % (
        N["tol_nec"], N["tol_hyp"], N["last"]))
    out.append("")
    for f in files:
        reps = E.read_reports(f)
        if not reps:
            out.append("=== %s: no report found in this file ===" % os.path.basename(f))
            out.append("")
            missed += 1
            total += 1
        for rep in reps:
            C, R, run = check(rep, N, working, out)
            m = re.match(r"^wrote results/(network3d_\w+(?:\.\d+)?\w*) \.txt", next((w for w in R["wrote"] if w.startswith("wrote results/")), ""))
            if save and rep["complete"] and m:
                os.makedirs(save, exist_ok=True)
                open(os.path.join(save, m.group(1) + ".txt"), "w", encoding="utf-8", newline="\n").write("\n".join(rep["lines"]) + "\n")
                out.append("saved as %s.txt (%d lines)" % (m.group(1), len(rep["lines"])))
                if rep["aside"]:
                    os.makedirs(os.path.join(save, "terminal_lines"), exist_ok=True)
                    open(os.path.join(save, "terminal_lines", m.group(1) + ".txt"), "w", encoding="utf-8", newline="\n").write("\n".join(rep["aside"]) + "\n")
                    out.append("its %d terminal lines saved as terminal_lines/%s.txt" % (len(rep["aside"]), m.group(1)))
            out.append("")
            total += C.checked
            missed += len(C.misses)
            if run:
                if run in found:
                    out.append("NOTE  RUN %s appears more than once among the reports" % run)
                found[run] = (R, C)
    out.append("=== the runs together ===")
    for a, b in (("R3", "R4"), ("F3", "F4")):
        if a in found and b in found:
            Ra, Rb = found[a][0], found[b][0]
            same1 = Ra["part1"] == Rb["part1"] and Ra["part6"] == Rb["part6"]
            same5 = all(Ra["m5"].get(k, {"rows": {}})["rows"].get(L_tf, {"firm": 0})["firm"] == Rb["m5"].get(k, {"rows": {}})["rows"].get(L_tf, {"firm": 1})["firm"] for k in ("A", "W") for L_tf in TF)
            out.append("  RUNs %s and %s, the same network: parts 1 and 6 %s, the oxygen-free columns of part 5 %s" % (a, b, "identical" if same1 else "DIFFER", "identical" if same5 else "DIFFER"))
    absent = [r for r in ("R3", "R4", "F3", "F4") if r not in found]
    if absent:
        out.append("  not among the reports: RUN " + ", RUN ".join(absent))
    out.append("  with the abstract's rule (as the runs printed it): % of the tissue necrotic at each TF length, and the 350 um row")
    out.append("    %-4s %-28s %-52s %-13s %-25s %-19s %-11s %s" % ("run", "network, oxygen values", "necrotic %, 100 to 600 um of TF", "clotted", "more left without blood", "away from sides %", "hypoxic %", "every vessel open: necrotic %, hypoxic %"))
    for run in ("R3", "R4", "F3", "F4"):
        if run not in found:
            continue
        R = found[run][0]
        tab = R["m5"].get("A")
        row = tab["rows"].get(350) if tab else None
        if not row:
            continue
        out.append("    %-4s %-28s %-52s %-13s %-25s %-19s %-11s %s" % (
            run, ("rat network" if run[0] == "R" else "FaDu") + (", rat values" if R["measured"] else ", default values"),
            " ".join(tab["rows"][L_tf]["oxy"][0] if L_tf in tab["rows"] else "?" for L_tf in TF), row["firm"][0], row["firm"][2], row["oxy"][1], row["oxy"][2],
            (R["open"][0] + ", " + R["open"][1]) if R["open"] else "?"))
    out.append("")
    out.append("all reports: %d items checked, %d hold, %d miss" % (total, total - missed, missed))
    print("\n".join(out))


if __name__ == "__main__":
    main()
