# The outputs of scripts/rule_in_network3d.jl against refs/network3d_prediction.md, item by item.
# Written after that note was committed and before any of the four outputs was seen. The items and
# their tolerances are the note's own ("What decides it"): this file reads them from the note and
# holds no expected figure of its own. One thing was added after the first two outputs were in:
# --save also keeps the lines set aside. What is compared, and how, was not changed.
#
#   python3 -I refs/network3d_working/check_runs.py refs/network3d_prediction.md refs/network3d_working <report> ...
#   python3 -I refs/network3d_working/check_runs.py --save <folder> refs/network3d_prediction.md refs/network3d_working <report> ...
#
# A report is the text a run printed in the terminal, or the .txt it wrote into results/. The lines
# the script prints to the terminal only (the number of threads, and one line for every oxygen
# solve) are set aside before anything is compared. One file may hold several reports. With --save,
# each report that reaches its last line is also written to the folder under the name its own
# "wrote results/..." line gives, as the script wrote it into results/, and the lines set aside go
# into <folder>/terminal_lines/ under the same name. Nothing else of the terminal text is kept.
import os
import re
import sys

FIRST = "HemoOS: the clotting rule applied to every vessel of a mapped three-dimensional tumor network"
LAST = re.compile(r"^(\d+) of (\d+) checks passed$")
SOLVE = re.compile(r"^\((\d+) of (\d+) vessels without supply: (\d+) sweeps, (\d+) s\)$")
THREADS = re.compile(r"^\(running on (\d+) threads?\)$")
TF = (100, 200, 250, 300, 350, 400, 500, 600)
RUNS = {("Tumor1998", False): "R1", ("Tumor1998", True): "R2", ("Tumor_FaDu1012", False): "F1", ("Tumor_FaDu1012", True): "F2"}
SEEN = {"R1": "tumor1998_default.txt", "R2": "tumor1998_measured.txt", "F1": "tumor_fadu1012_default.txt", "F2": "tumor_fadu1012_measured.txt"}


def cells(line):
    return [c.strip() for c in line.strip().strip("|").split("|")]


def table_after(L, i):
    """The markdown table that starts at or after line i: its rows as lists of cells."""
    while not L[i].startswith("|"):
        i += 1
    rows, j = [], i + 2
    while j < len(L) and L[j].startswith("|"):
        rows.append(cells(L[j]))
        j += 1
    return rows


def read_note(path):
    L = open(path, encoding="utf-8").read().split("\n")
    flat = " ".join(s.strip() for s in L)
    N = {}
    m = re.search(r"within ([\d.]+) points of the figure given, and every hypoxic figure within ([\d.]+) points", flat)
    N["tol_nec"], N["tol_hyp"] = float(m.group(1)), float(m.group(2))
    m = re.search(r"Each run ends `(\d+ of \d+ checks passed)`", flat)
    N["last"] = m.group(1)

    def items(first_line):            # the indented block after a line: one item a line in the report, wrapped in the note
        i = next(k for k, s in enumerate(L) if s.startswith(first_line)) + 1
        while L[i].strip() == "":
            i += 1
        out = []
        while i < len(L) and L[i].startswith("    "):
            if L[i].startswith("      "):
                out[-1] += " " + L[i].strip()
            else:
                out.append(L[i].strip())
            i += 1
        return out

    def block(first_line):            # the indented block after a line, as it stands
        i = next(k for k, s in enumerate(L) if s.startswith(first_line)) + 1
        while L[i].strip() == "":
            i += 1
        out = []
        while i < len(L) and L[i].startswith("    "):
            out.append(L[i].strip())
            i += 1
        return out

    N["part1"] = {"R": items("RUNs R1 and R2, part 1"), "F": items("RUNs F1 and F2, part 1")}
    m = re.search(r"largest imbalance ([\d.]+)% in the rat file, ([\d.]+)% in FaDu's", flat)
    N["imbalance"] = {"R": m.group(1), "F": m.group(2)}
    N["pass_lines"] = 4
    # the grid
    i = next(k for k, s in enumerate(L) if s.startswith("| run | cells |"))
    N["grid"] = {}
    for c in table_after(L, i):       # the run is named on every row, the grid on the first of its three
        if c[1]:
            N["grid"][c[0]] = {"cells": c[1], "lumens": c[2], "vessels": []}
        N["grid"][c[0]]["vessels"].append((c[3], c[4], c[5], c[6]))
    # part 5, the columns that do not depend on oxygen
    N["firm5"] = {}
    for k, s in enumerate(L):
        m = re.match(r"^RUNs (R1 and R2|F1 and F2), flows (as written|times [\d.]+) \(([\d.]+) nl/min\)", s)
        if m:
            net = m.group(1)[0]
            level = "written" if m.group(2) == "as written" else "factor"
            rows = {}
            for c in table_after(L, k):
                rows[int(c[0])] = {"A": c[1:6], "W": c[6:11]}
            N["firm5"][(net, level)] = {"inflow": m.group(3), "rows": rows}
    m = re.search(r'The column "20-um threshold" reads ([\d., ]+?) in every table', flat)
    N["thresholds"] = [x.strip() for x in m.group(1).split(",")]
    N["part6"] = {"R": block("Part 6, RUNs R1 and R2:"), "F": block("Part 6, RUNs F1 and F2:")}
    m = re.search(r"Part 7 begins `(the \d+ distinct sets solved)` in RUNs R1 and R2 and `(the \d+ distinct sets solved)` in RUNs F1 and F2", flat)
    N["part7"] = {"R": m.group(1), "F": m.group(2)}
    # section 2
    i = next(k for k, s in enumerate(L) if s.startswith("With every vessel open (part 4):"))
    N["open"] = {c[0]: c[1:5] for c in table_after(L, i)}
    N["oxy5"] = {}
    N["from_cells"] = {}
    for k, s in enumerate(L):
        m = re.match(r"^RUN (R1|R2|F1|F2), .*flows as written \(from cells of (\d+) um\):$", s)
        level = "written"
        if not m:
            m = re.match(r"^RUN (R1|R2|F1|F2), flows times the factor:$", s)
            level = "factor"
        if m:
            if level == "written":
                N["from_cells"][m.group(1)] = m.group(2)
            rows = {}
            for c in table_after(L, k):
                rows[int(c[0])] = {"A": c[1:5], "W": c[5:9]}
            N["oxy5"][(m.group(1), level)] = rows
    # section 3: what was seen on cells of 2 um already (RUN R2 only)
    m = re.search(r"with every vessel open ([\d.]+)% necrotic and ([\d.]+)% hypoxic \(([\d.]+)% and ([\d.]+)% away from the sides\); "
                  r"at the flows times the factor with the abstract's rule, ([\d.]+)% necrotic and ([\d.]+)% hypoxic with 100 um of TF, "
                  r"and ([\d.]+)% and ([\d.]+)% with 350 um", flat)
    N["seen_R2"] = m.groups()
    assert len(N["part1"]["R"]) == 7 and len(N["part1"]["F"]) == 7, "part 1 of the note"
    assert sorted(N["grid"]) == ["F1", "F2", "R1", "R2"] and all(len(g["vessels"]) == 3 for g in N["grid"].values()), "grid table of the note"
    assert len(N["firm5"]) == 4 and all(sorted(t["rows"]) == sorted(TF) for t in N["firm5"].values()), "part 5 tables of the note"
    assert len(N["oxy5"]) == 8 and all(sorted(t) == sorted(TF) for t in N["oxy5"].values()), "section 2 tables of the note"
    assert len(N["thresholds"]) == 8 and len(N["part6"]["R"]) == 22 and len(N["part6"]["F"]) == 22, "thresholds and part 6 of the note"
    assert sorted(N["open"]) == ["F1", "F2", "R1", "R2"], "table for every vessel open"
    return N


# What a line of the report, or of the terminal around it, can begin with. A line that begins with none of
# these is the rest of the line before it, broken off by the terminal at its width.
BEGINS = re.compile(r"^($|HemoOS: |\(running on |network file: |oxygen: |Part \d\. |Checks$|PASS  |FAIL  |drawn \(|wrote |\d+ of \d+ checks passed$|PS |"
                    r"  (box |\d+ vessels |vessel length |diameter of |flow column |at the flows |a vessel 20 |another width: |a clotted vessel |"
                    r"\d+ x \d+ x \d+ cubic |one straight vessel |tissue necrotic |the abstract's rule |the rule for the vessel's own width )|"
                    r"    (TF length|\(um\)|vessels   % of length|\d+ +[\d(]|\(\d+ of \d+ vessels))")


def rejoin(lines):
    """Some terminals break a long line at their width when text is copied, and drop the blanks at the end of
    each piece. The width is taken to be the longest line there is. A line that cannot begin a line of the
    report is joined to the line before it, after that line has been filled with blanks up to the width; a
    line more than 20 short of the width is never taken to be continued. Returns the lines and the number joined."""
    width = max((len(s) for s in lines), default=0)
    out, joined = [], 0
    for s in lines:
        if out and not BEGINS.match(s) and len(out[-1]) >= width - 20 and out[-1].strip() != "":
            out[-1] = out[-1].ljust(width) + s
            joined += 1
        else:
            out.append(s)
    return out, joined


def read_reports(path):
    raw = open(path, encoding="utf-8", errors="replace").read().replace("\r\n", "\n").replace("\r", "\n").split("\n")
    out, k = [], 0
    while k < len(raw):
        if raw[k].rstrip() != FIRST:
            k += 1
            continue
        j = k + 1
        while j < len(raw) and not LAST.match(raw[j].rstrip()) and raw[j].rstrip() != FIRST:
            j += 1
        complete = j < len(raw) and bool(LAST.match(raw[j].rstrip()))
        body, joined = rejoin(raw[k:j + 1] if complete else raw[k:j])
        body = [s.rstrip() for s in body]
        kept, aside, solves, threads = [], [], [], None
        for s in body:
            t = s.strip()
            if SOLVE.match(t):
                solves.append(tuple(int(x) for x in SOLVE.match(t).groups()))
                aside.append(t)
            elif THREADS.match(t):
                threads = int(THREADS.match(t).group(1))
                aside.append(t)
            else:
                kept.append(s)
        while kept and kept[-1] == "" and not complete:
            kept.pop()
        out.append({"path": path, "lines": kept, "aside": aside, "complete": complete, "solves": solves, "threads": threads, "joined": joined})
        k = j + 1 if complete else j
    return out


def parse(rep):
    S = rep["lines"]
    R = {"problems": []}
    m = re.match(r'^network file: ([^/]+)/([^,]+), "(.*)"$', S[1]) if len(S) > 2 else None
    R["folder"] = m.group(1) if m else "?"
    R["measured"] = len(S) > 2 and S[2].startswith("oxygen: values measured in a rat carcinoma")
    R["default"] = len(S) > 2 and S[2].startswith("oxygen: default values")
    m = re.search(r"cubic cells of ([\d.]+) um$", S[2]) if len(S) > 2 else None
    R["h"] = m.group(1) if m else "?"
    starts = [(k, s) for k, s in enumerate(S) if re.match(r"^Part \d\. ", s) or s == "Checks"]
    parts = {}
    for n, (k, s) in enumerate(starts):
        end = starts[n + 1][0] if n + 1 < len(starts) else len(S)
        parts["checks" if s == "Checks" else int(s[5])] = S[k:end]
    R["parts"] = parts
    R["part1"] = [s.strip() for s in parts.get(1, [])[1:] if s.startswith("  ") and s.strip()]
    R["part1_marks"] = [s for s in parts.get(1, []) if s.startswith("PASS") or s.startswith("FAIL")]
    # part 3
    R["grid"] = None
    R["vessels"] = []
    for s in parts.get(3, []):
        m = re.match(r"^  (\d+ x \d+ x \d+) cubic cells of ([\d.]+) um \(([\d.]+) million\); the lumens take ([\d.]+)% of them", s)
        if m:
            R["grid"] = ("%s (%s million)" % (m.group(1), m.group(3)), m.group(4))
        m = re.match(r"^  one straight vessel ([\d.]+) um wide, alone: tissue stays above 0\.7 mmHg out to ([\d.]+) um from its centre line in one dimension; "
                     r"on this grid ([\d.]+) um with the centre line through the middle of a cell and ([\d.]+) um with it along an edge between cells$", s)
        if m:
            R["vessels"].append(m.groups())
    # part 4
    R["open"] = None
    for s in parts.get(4, []):
        m = re.match(r"^  tissue necrotic \(below 0\.7 mmHg\) ([\d.]+)%, hypoxic \(0\.7 to 7\.0 mmHg\) ([\d.]+)%; "
                     r"leaving out 50 um along the four sides of the box: ([\d.]+)% and ([\d.]+)%$", s)
        if m:
            R["open"] = (m.group(1), m.group(2), m.group(3), m.group(4))    # necrotic, hypoxic, necrotic away, hypoxic away
    # part 5
    R["t5"] = {}
    cur = None
    for s in parts.get(5, [])[1:]:
        if s.startswith("  the abstract's rule") or s.startswith("  the rule for the vessel's own width"):
            rule = "A" if s.startswith("  the abstract's rule") else "W"
            level = "written" if "at the flows as written in the file" in s else ("factor" if "at the flows times" in s else "?")
            m = re.search(r"\(([\d.]+) nl/min\):$", s)
            cur = (rule, level)
            if cur in R["t5"]:
                R["problems"].append("part 5 has the table %s %s twice" % cur)
            R["t5"][cur] = {"inflow": m.group(1) if m else "?", "rows": {}}
        elif cur and re.match(r"^    \d+ ", s):
            t = s.split()
            if len(t) != 12:
                R["problems"].append("a row of part 5 has %d fields, not 12: %s" % (len(t), s.strip()))
                continue
            R["t5"][cur]["rows"][int(t[0])] = {"thr": t[1], "firm": [t[2] + " " + t[3], t[4], t[5], t[6], t[7]], "oxy": [t[8], t[9], t[10], t[11]]}
    R["part6"] = [s.strip() for s in parts.get(6, [])[1:] if s.strip()]
    p7 = parts.get(7, [""])
    m = re.search(r": (the \d+ distinct sets solved),", p7[0])
    R["part7"] = m.group(1) if m else "?"
    R["sets"] = [s.split() for s in p7[2:] if re.match(r"^    \d+ ", s)]
    R["marks"] = [s for s in S if s.startswith("PASS") or s.startswith("FAIL")]
    R["last"] = S[-1] if S else ""
    R["drawn"] = {}
    for s in S:
        m = re.match(r"^drawn \((written|factor)\): 350 um of TF, the abstract's rule, .*: (\d+) vessels clotted, (\d+) more left without blood, ([\d.]+)% of the tissue necrotic$", s)
        if m:
            R["drawn"][m.group(1)] = (m.group(2), m.group(3), m.group(4))
    R["wrote"] = [s for s in S if s.startswith("wrote ")]
    return R


def same_number(a, b):
    try:
        return abs(float(a) - float(b)) < 1e-9
    except ValueError:
        return a == b


def signed(d, digits=1):
    return ("%+." + str(digits) + "f") % d if abs(d) >= 0.5 * 10 ** (-digits) else "0." + "0" * digits


class Count:
    def __init__(self):
        self.checked = 0
        self.misses = []

    def item(self, ok, what):
        self.checked += 1
        if not ok:
            self.misses.append(what)
        return ok


def check(rep, N, working, out):
    R = parse(rep)
    C = Count()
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
    # part 1
    exp, got = N["part1"][net], R["part1"]
    ok = sum(1 for k, e in enumerate(exp) if C.item(k < len(got) and got[k] == e, "part 1, line %d: expected [%s], the run printed [%s]" % (k + 1, e, got[k] if k < len(got) else "nothing")))
    C.item(len(got) == len(exp), "part 1 has %d lines, the note gives %d" % (len(got), len(exp)))
    say("  part 1, the network: %d of %d lines read as given%s" % (ok, len(exp), "" if len(got) == len(exp) else "; the run printed %d lines" % len(got)))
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
    g3(R["grid"] is not None and same_number(R["grid"][1], g["lumens"]), "lumens: expected %s%% of the cells, the run printed %s" % (g["lumens"], R["grid"][1] if R["grid"] else "nothing"))
    for k, e in enumerate(g["vessels"]):
        v = R["vessels"][k] if k < len(R["vessels"]) else None
        for c, name in ((0, "width"), (1, "distance in one dimension"), (2, "distance with the centre line through a cell"), (3, "distance with the centre line along an edge")):
            g3(v is not None and same_number(v[c], e[c]), "one vessel alone, %s um wide, %s: expected %s, the run printed %s" % (e[0], name, e[c], v[c] if v else "nothing"))
    say("  part 3, the grid and one vessel alone: %d of %d as given" % (n3[0], n3[1]))
    # part 5, firm columns
    n5 = [0, 0]
    names = ("vessels clotted", "% of length clotted", "more left without blood", "their % of length", "length without supply, %")
    for level in ("written", "factor"):
        e_tab = N["firm5"][(net, level)]
        for rule in ("A", "W"):
            tab = R["t5"].get((rule, level))
            label = "%s rule, flows %s" % ("the abstract's" if rule == "A" else "own-width", "as written" if level == "written" else "times the factor")
            n5[1] += 1
            n5[0] += 1 if C.item(tab is not None and same_number(tab["inflow"], e_tab["inflow"]), "part 5, %s: expected the table at %s nl/min, the run %s" % (
                label, e_tab["inflow"], "printed it at %s" % tab["inflow"] if tab else "has no such table")) else 0
            for i, L_tf in enumerate(TF):
                row = tab["rows"].get(L_tf) if tab else None
                n5[1] += 1
                n5[0] += 1 if C.item(row is not None and same_number(row["thr"], N["thresholds"][i]), "part 5, %s, %d um: threshold expected %s, the run printed %s" % (
                    label, L_tf, N["thresholds"][i], row["thr"] if row else "no row")) else 0
                for c, name in enumerate(names):
                    e = e_tab["rows"][L_tf][rule][c]
                    gval = row["firm"][c] if row else None
                    okc = gval is not None and (gval == e if c == 0 else same_number(gval, e))
                    n5[1] += 1
                    n5[0] += 1 if C.item(okc, "part 5, %s, %d um, %s: expected %s, the run printed %s" % (label, L_tf, name, e, gval if gval is not None else "no row")) else 0
    C.item(len(R["t5"]) == 4, "part 5 has %d tables, not 4" % len(R["t5"]))
    say("  part 5, the columns that do not depend on oxygen (four tables, eight TF lengths): %d of %d as given" % (n5[0], n5[1]))
    # part 6
    exp, got = N["part6"][net], R["part6"]
    ok = sum(1 for k, e in enumerate(exp) if C.item(k < len(got) and got[k] == e, "part 6, line %d: expected [%s], the run printed [%s]" % (k + 1, e, got[k] if k < len(got) else "nothing")))
    C.item(len(got) == len(exp), "part 6 has %d lines, the note gives %d" % (len(got), len(exp)))
    say("  part 6, other readings of the rule: %d of %d lines read as given" % (ok, len(exp)))
    ok = C.item(R["part7"] == N["part7"][net], "part 7: expected to begin [%s], the run printed [%s]" % (N["part7"][net], R["part7"]))
    say("  part 7 begins \"%s\"%s" % (R["part7"], ", as given" if ok else ", NOT as given (%s)" % N["part7"][net]))

    say("section 2 of the note, expected from cells of %s um: every necrotic figure within %.1f points, every hypoxic figure within %.1f" % (N["from_cells"][run], N["tol_nec"], N["tol_hyp"]))
    worst = {}

    def tol_item(what, e, gval, tol, kind):
        if gval is None:
            C.item(False, "%s: expected %s, the run printed nothing" % (what, e))
            return "%s -> none  MISS" % e
        d = float(gval) - float(e)
        ok = abs(d) <= tol + 1e-9
        C.item(ok, "%s: expected %s, the run printed %s, %s points away (%.1f allowed)" % (what, e, gval, signed(d, 2), tol))
        if kind not in worst or abs(d) > abs(worst[kind][0]):
            worst[kind] = (d, what)
        flag = "" if ok else "  MISS"
        if ok and abs(abs(d) - tol) < 1e-9:
            flag = "  (at the limit)"
        return "%s -> %s (%s)%s" % (e, gval, signed(d, 2 if "." in gval and len(gval.split(".")[1]) > 1 else 1), flag)

    e = N["open"][run]
    o = R["open"]
    bits = [tol_item("every vessel open, necrotic", e[0], o[0] if o else None, N["tol_nec"], "necrotic"),
            tol_item("every vessel open, hypoxic", e[1], o[1] if o else None, N["tol_hyp"], "hypoxic"),
            tol_item("every vessel open, necrotic away from the sides", e[2], o[2] if o else None, N["tol_nec"], "away from sides"),
            tol_item("every vessel open, hypoxic away from the sides", e[3], o[3] if o else None, N["tol_hyp"], "hypoxic")]
    say("  every vessel open (note -> run): necrotic %s; hypoxic %s; away from the sides %s and %s" % tuple(bits))
    say("  the rule (note -> run, difference):    necrotic | away from sides | hypoxic | clots alone")
    kinds = (("necrotic", "tol_nec"), ("away from sides", "tol_nec"), ("hypoxic", "tol_hyp"), ("clots alone", "tol_nec"))
    before = len(C.misses)
    n_ox = 0
    for level in ("written", "factor"):
        for rule in ("A", "W"):
            tab = R["t5"].get((rule, level))
            for L_tf in TF:
                row = tab["rows"].get(L_tf) if tab else None
                e = N["oxy5"][(run, level)][L_tf][rule]
                bits = []
                for c, (name, tolname) in enumerate(kinds):
                    n_ox += 1
                    bits.append(tol_item("%s rule, flows %s, %d um of TF, %s" % ("abstract's" if rule == "A" else "own-width", "as written" if level == "written" else "times the factor", L_tf, name),
                                         e[c], row["oxy"][c] if row else None, N[tolname], name))
                say("    %s %-7s %3d   %s" % (rule, level, L_tf, " | ".join(bits)))
    say("  the largest differences: " + "; ".join("%s %s (%s)" % (k, signed(worst[k][0], 2), worst[k][1]) for k in ("necrotic", "away from sides", "hypoxic", "clots alone") if k in worst))
    say("  %d of %d figures of the four tables within the tolerance" % (n_ox - (len(C.misses) - before), n_ox))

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
        seen = [s for s in seen if not THREADS.match(s.strip())]
        while seen and seen[-1] == "":
            seen.pop()
        mine = rep["lines"][:len(seen)]
        diff = [k for k in range(len(seen)) if k >= len(mine) or mine[k] != seen[k]]
        say("  the report as far as part 3 against the lines seen on cells of 2 um before the runs (grid2um/%s): %s" % (
            SEEN[run], "all %d lines identical" % len(seen) if not diff else "%d of %d lines differ, the first at line %d" % (len(diff), len(seen), diff[0] + 1)))
        for k in diff[:6]:
            say("    seen    : " + seen[k])
            say("    this run: " + (mine[k] if k < len(mine) else "(nothing)"))
    if run == "R2":
        s3 = N["seen_R2"]
        a = R["t5"].get(("A", "factor"), {"rows": {}})["rows"]
        got = (R["open"][0], R["open"][1], R["open"][2], R["open"][3]) if R["open"] else ("?",) * 4
        got += tuple(a[100]["oxy"][k] if 100 in a else "?" for k in (0, 2)) + tuple(a[350]["oxy"][k] if 350 in a else "?" for k in (0, 2))
        same = sum(1 for x, y in zip(s3, got) if same_number(x, y))
        say("  section 3 of the note, the three sets solved on 2 um before the runs: %d of 8 figures the same (note %s; run %s)" % (same, ", ".join(s3), ", ".join(got)))
    # the report against itself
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
    for (rule, level), tab in R["t5"].items():
        for L_tf, row in tab["rows"].items():
            n_without = str(int(row["firm"][0].split()[0]) + int(row["firm"][2]))
            if (row["oxy"][0], row["oxy"][2], row["oxy"][1]) not in rows7.get((n_without, row["firm"][4]), []):
                absent += 1
    if absent:
        notes.append("%d rows of part 5 have no matching line in part 7" % absent)
    for level, d in R["drawn"].items():
        row = R["t5"].get(("A", level), {"rows": {}})["rows"].get(350)
        if row and (d[0] != row["firm"][0].split()[0] or d[1] != row["firm"][2] or not same_number(d[2], row["oxy"][0])):
            notes.append("the line 'drawn (%s)' does not repeat the 350 um row of part 5" % level)
    if len(R["drawn"]) != 2:
        notes.append("%d 'drawn' lines, not 2" % len(R["drawn"]))
    if o and ("0", "0.0") in rows7 and not any(abs(float(o[0]) - float(r[0])) <= 0.0501 and abs(float(o[1]) - float(r[1])) <= 0.0501 for r in rows7[("0", "0.0")]):
        notes.append("the first line of part 7 does not repeat part 4")
    say("  the report against itself (part 7 holds every row of part 5, the 'drawn' lines repeat the 350 um rows, the counts of sets agree): %s" % ("consistent" if not notes else "; ".join(notes)))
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
    out.append("The outputs of scripts/rule_in_network3d.jl against %s" % os.path.basename(note))
    out.append("(what decides it, from the note: section 1 reads as given; section 2 within %.1f points for a necrotic and %.1f for a hypoxic figure; each run ends %s)" % (
        N["tol_nec"], N["tol_hyp"], N["last"]))
    out.append("")
    for f in files:
        reps = read_reports(f)
        if not reps:
            out.append("=== %s: no report found in this file ===" % os.path.basename(f))
            out.append("")
            missed += 1
            total += 1
        for rep in reps:
            C, R, run = check(rep, N, working, out)
            m = re.match(r"^wrote results/(network3d_\w+(?:\.\d+)?\w*) \.txt", next((w for w in R["wrote"] if w.startswith("wrote results/")), ""))
            if save and rep["complete"] and m:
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
    # across the runs
    out.append("=== the runs together ===")
    for a, b in (("R1", "R2"), ("F1", "F2")):
        if a in found and b in found:
            Ra, Rb = found[a][0], found[b][0]
            same1 = Ra["part1"] == Rb["part1"] and Ra["part6"] == Rb["part6"]
            same5 = all(Ra["t5"].get(k, {"rows": {}})["rows"].get(L_tf, {"firm": 0})["firm"] == Rb["t5"].get(k, {"rows": {}})["rows"].get(L_tf, {"firm": 1})["firm"]
                        for k in (("A", "written"), ("W", "written"), ("A", "factor"), ("W", "factor")) for L_tf in TF)
            out.append("  RUNs %s and %s, the same network: parts 1 and 6 %s, the oxygen-free columns of part 5 %s" % (
                a, b, "identical" if same1 else "DIFFER", "identical" if same5 else "DIFFER"))
    absent = [r for r in ("R1", "R2", "F1", "F2") if r not in found]
    if absent:
        out.append("  not among the reports: RUN " + ", RUN ".join(absent))
    out.append("  with 350 um of TF and the abstract's rule (as the runs printed it):")
    out.append("    %-4s %-28s %-26s %-13s %-25s %-12s %-19s %-11s %s" % ("run", "network, oxygen values", "flows (nl/min)", "clotted", "more left without blood", "necrotic %",
                                                                    "away from sides %", "hypoxic %", "every vessel open: necrotic %, hypoxic %"))
    for run in ("R1", "R2", "F1", "F2"):
        if run not in found:
            continue
        R = found[run][0]
        for level in ("written", "factor"):
            tab = R["t5"].get(("A", level))
            row = tab["rows"].get(350) if tab else None
            if not row:
                continue
            out.append("    %-4s %-28s %-26s %-13s %-25s %-12s %-19s %-11s %s" % (
                run, ("rat network" if run[0] == "R" else "FaDu") + (", rat values" if R["measured"] else ", default values"),
                ("as written" if level == "written" else "times the factor") + " (" + tab["inflow"] + ")", row["firm"][0], row["firm"][2], row["oxy"][0], row["oxy"][1], row["oxy"][2],
                (R["open"][0] + ", " + R["open"][1]) if R["open"] else "?"))
    out.append("")
    out.append("all reports: %d items checked, %d hold, %d miss" % (total, total - missed, missed))
    print("\n".join(out))


if __name__ == "__main__":
    main()
