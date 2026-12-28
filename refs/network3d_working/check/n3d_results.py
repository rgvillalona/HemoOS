# Assemble refs/network3d_results.md: the text of n3d_results_text.md with every table and every
# figure taken from the four saved reports of scripts/rule_in_network3d.jl, from the lines their
# runs printed in the terminal only (those of the second copy of RUN F1 among them), and from the
# prediction. A {{name}} in the text is replaced by what is read here, and the sentences that say
# more than a figure are tested on the way.
#
#   python3 -I refs/network3d_working/check/n3d_results.py refs/network3d_prediction.md refs/network3d_working refs/network3d_working/runs <out.md>
import importlib.util
import os
import re
import sys
import textwrap

sys.dont_write_bytecode = True                       # no __pycache__ beside check_runs.py
note_path, working, runs_dir, out_path = sys.argv[1:5]
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("check_runs", os.path.join(here, "..", "check_runs.py"))
cr = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cr)

FILES = {"R1": "network3d_tumor1998.txt", "R2": "network3d_tumor1998_measured.txt",
         "F1": "network3d_tumor_fadu1012.txt", "F2": "network3d_tumor_fadu1012_measured.txt"}
NAME = {"R1": "rat network, default values", "R2": "rat network, rat values", "F1": "FaDu, default values", "F2": "FaDu, rat values"}
NET = {"R": ("R1", "R2"), "F": ("F1", "F2")}
TF = cr.TF
LEVELS = (("written", "as written"), ("factor", "times the factor"))

N = cr.read_note(note_path)
REP, R, C, LOG, TERM = {}, {}, {}, {}, {}
for run, f in FILES.items():
    reps = cr.read_reports(os.path.join(runs_dir, f))
    assert len(reps) == 1 and reps[0]["complete"], "%s: one whole report expected" % f
    assert not reps[0]["aside"] and not reps[0]["joined"], "%s is not a report as the script writes it" % f
    log = []
    c, r, name = cr.check(reps[0], N, working, log)
    assert name == run, (f, name)
    assert not r["problems"], (f, r["problems"])
    REP[run], R[run], C[run], LOG[run] = reps[0], r, c, log
    t = os.path.join(runs_dir, "terminal_lines", f)
    TERM[run] = None
    if os.path.isfile(t):
        lines = [s.strip() for s in open(t, encoding="utf-8").read().split("\n") if s.strip()]
        threads = [int(cr.THREADS.match(s).group(1)) for s in lines if cr.THREADS.match(s)]
        solves = [tuple(int(x) for x in cr.SOLVE.match(s).groups()) for s in lines if cr.SOLVE.match(s)]
        assert len(threads) == 1 and len(threads) + len(solves) == len(lines), t
        TERM[run] = (threads[0], solves)


def firm(net, rule, level, L):
    """The oxygen-free columns of a row of part 5: the same in both runs on a network."""
    a, b = (R[run]["t5"][(rule, level)]["rows"][L] for run in NET[net])
    assert a["firm"] == b["firm"] and a["thr"] == b["thr"], (net, rule, level, L)
    return a


def oxy(run, rule, level, L):
    return R[run]["t5"][(rule, level)]["rows"][L]["oxy"]       # necrotic, away from the sides, hypoxic, clots alone


def median(net, level):
    out = []
    for run in NET[net]:
        line = [s for s in R[run]["part1"] if s.startswith("at the flows " + ("as written" if level == "written" else "times"))]
        assert len(line) == 1, (run, level)
        out.append(re.search(r"wall shear rate of the vessels ([\d.]+) 1/s at the median", line[0]).group(1))
    assert out[0] == out[1], (net, level)
    return out[0]


def inflow(net, level):
    v = {R[run]["t5"][(rule, level)]["inflow"] for run in NET[net] for rule in ("A", "W")}
    assert len(v) == 1, (net, level)
    return v.pop()


def n_vessels(net):
    v = set()
    for run in NET[net]:
        m = re.match(r"^Part 5\. The rule on every vessel \(% of the (\d+) vessels;", R[run]["parts"][5][0])
        v.add(m.group(1))
    assert len(v) == 1, net
    return v.pop()


def worst(run):
    """The largest differences the check found, by kind, as it printed them."""
    line = [s for s in LOG[run] if s.startswith("  the largest differences: ")]
    assert len(line) == 1, run
    found = dict(re.findall(r"(necrotic|away from sides|hypoxic|clots alone) ([+-]?\d+\.\d+) \(", line[0]))
    assert sorted(found) == ["away from sides", "clots alone", "hypoxic", "necrotic"], (run, found)
    return found


def lines_seen(run):
    line = [s for s in LOG[run] if "against the lines seen on cells of 2 um before the runs" in s]
    assert len(line) == 1, run
    m = re.search(r": all (\d+) lines identical$", line[0])
    assert m, "RUN %s: parts 1 to 3 are not the lines seen before the runs: %s" % (run, line[0])
    return int(m.group(1))


def table(head, rows):
    return "\n".join(["| " + " | ".join(head) + " |", "|" + "---|" * len(head)] + ["| " + " | ".join(str(c) for c in r) + " |" for r in rows])


def flows_cell(net, level):
    return "%s, %s nl/min" % ("as written" if level == "written" else "times the factor", inflow(net, level))


V = {"tol_nec": "%.1f" % N["tol_nec"], "tol_hyp": "%.1f" % N["tol_hyp"]}

# --- the runs
rows = []
for run in ("R1", "R2", "F1", "F2"):
    r = R[run]
    assert r["h"] == "2.0" and r["last"] == N["last"], run
    if TERM[run]:
        threads, solves = TERM[run]
        want = int(re.match(r"the (\d+) distinct", r["part7"]).group(1))
        assert len(solves) == want, (run, len(solves), want)
        sweeps = "%d to %d" % (min(s[2] for s in solves), max(s[2] for s in solves))
        cells = [str(threads), str(len(solves)), sweeps, str(sum(s[3] for s in solves))]
    else:
        cells = ["not kept"] * 4
    rows.append(["RUN " + run, NAME[run], "`" + FILES[run] + "`", r["grid"][0]] + cells + ["`" + r["last"] + "`"])
V["table:runs"] = table(["run", "network, oxygen values", "report", "cells of 2 um", "threads", "oxygen solves", "sweeps a solve", "seconds in the solves", "last line"], rows)

# --- RUN F1 was made twice at once: the terminal lines of the second copy beside those of the first
t2 = os.path.join(runs_dir, "terminal_lines", "second_copy", FILES["F1"])
lines = [s.strip() for s in open(t2, encoding="utf-8").read().split("\n") if s.strip()]
threads2 = [int(cr.THREADS.match(s).group(1)) for s in lines if cr.THREADS.match(s)]
solves2 = [tuple(int(x) for x in cr.SOLVE.match(s).groups()) for s in lines if cr.SOLVE.match(s)]
assert len(threads2) == 1 and len(threads2) + len(solves2) == len(lines), t2
assert TERM["F1"] and threads2[0] == TERM["F1"][0], "the two copies of RUN F1 ran on different numbers of threads"
assert [s[:3] for s in solves2] == [s[:3] for s in TERM["F1"][1]], "the two copies of RUN F1 did not solve the same sets, in the same order, with the same sweeps"
V["F1:copies:solves"] = str(len(solves2))
V["F1:first:seconds"], V["F1:second:seconds"] = str(sum(s[3] for s in TERM["F1"][1])), str(sum(s[3] for s in solves2))
per_sweep = {run: sum(s[3] for s in TERM[run][1]) / sum(s[2] for s in TERM[run][1]) for run in ("F1", "F2")}
assert R["F1"]["grid"] == R["F2"]["grid"] and TERM["F1"][0] == TERM["F2"][0]              # "on the same grid", and the same threads
assert per_sweep["F1"] > per_sweep["F2"]
V["F1:s_per_sweep"], V["F2:s_per_sweep"] = "%.3f" % per_sweep["F1"], "%.3f" % per_sweep["F2"]

# --- against the prediction
per_run = {C[run].checked for run in C}
assert len(per_run) == 1, per_run
V["check:per_run"] = str(per_run.pop())
rows, big_nec, big_hyp = [], 0.0, 0.0
for run in ("R1", "R2", "F1", "F2"):
    w = worst(run)
    big_nec = max(big_nec, *(abs(float(w[k])) for k in ("necrotic", "away from sides", "clots alone")))
    big_hyp = max(big_hyp, abs(float(w["hypoxic"])))
    marks = R[run]["marks"]
    rows.append(["RUN " + run, C[run].checked, len(C[run].misses), w["necrotic"], w["away from sides"], w["clots alone"], w["hypoxic"],
                 "%d of %d" % (sum(1 for s in marks if s.startswith("PASS")), len(marks))])
V["table:check"] = table(["run", "items checked", "items that miss", "necrotic, whole box", "necrotic, away from the sides", "necrotic, clots alone", "hypoxic",
                          "the script's own checks passed"], rows)
total, missed = sum(C[run].checked for run in C), sum(len(C[run].misses) for run in C)
assert missed == 0, "a run misses the prediction: the sentences of the text are written for none missing\n" + "\n".join(m for run in C for m in C[run].misses)
assert big_nec <= N["tol_nec"] and big_hyp <= N["tol_hyp"]
V["check:verdict"] = ("All %d items hold. No line or column marked firm reads otherwise, the largest difference from an expected figure is %.1f points for a "
                      "necrotic one (%.1f allowed) and %.1f for a hypoxic one (%.1f allowed), and every run ends `%s`." % (
                          total, big_nec, N["tol_nec"], big_hyp, N["tol_hyp"], N["last"]))
seen = {lines_seen(run) for run in R}
assert len(seen) == 1, seen
V["seen:lines"] = str(seen.pop())
line = [s for s in LOG["R2"] if s.startswith("  section 3 of the note")]
m = re.search(r": (\d) of 8 figures the same \(note (.*); run (.*)\)$", line[0])
assert m and m.group(1) == "8" and m.group(2) == m.group(3), line
s3 = m.group(3).split(", ")
V["seen:R2"] = ("with every vessel open %s%% necrotic and %s%% hypoxic (%s%% and %s%% away from the sides), and at the flows times the factor %s%% and %s%% with 100 um of TF "
                "and %s%% and %s%% with 350 um" % tuple(s3))
for net, (a, b) in NET.items():
    assert R[a]["part1"] == R[b]["part1"] and R[a]["part6"] == R[b]["part6"] and R[a]["grid"] == R[b]["grid"], (a, b)
    for rule in ("A", "W"):
        for level, _ in LEVELS:
            for L in TF:
                firm(net, rule, level, L)             # "the same vessels clotted and left without blood"

# --- what the runs printed
rows = []
for net, label in (("R", "rat network"), ("F", "FaDu")):
    for level, _ in LEVELS:
        cells = []
        for L in TF:
            f = firm(net, "A", level, L)["firm"]
            n, dry = f[0].split()[0], f[2]
            cells.append(n if dry == "0" else "%s + %s" % (n, dry))
        rows.append(["%s, %s vessels" % (label, n_vessels(net)), flows_cell(net, level)] + cells)
V["table:clotted"] = table(["network", "flows"] + ["%d um of TF" % L for L in TF], rows)

rows = []
for run in ("R1", "R2", "F1", "F2"):
    o = R[run]["open"]
    rows.append([NAME[run], o[0], o[1], o[2], o[3]])
V["table:open"] = table(["network, oxygen values", "necrotic", "hypoxic", "necrotic, away from the sides", "hypoxic, away from the sides"], rows)

for key, rule in (("table:necrotic", "A"), ("table:necrotic_width", "W")):
    rows = []
    for run in ("R1", "R2", "F1", "F2"):
        for level, _ in LEVELS:
            rows.append([NAME[run], flows_cell(run[0], level), R[run]["open"][0]] + [oxy(run, rule, level, L)[0] for L in TF])
    V[key] = table(["network, oxygen values", "flows", "every vessel open"] + ["%d um of TF" % L for L in TF], rows)

rows = []
for run in ("R1", "R2", "F1", "F2"):
    for level, _ in LEVELS:
        f, o = firm(run[0], "A", level, 350), oxy(run, "A", level, 350)
        rows.append([NAME[run], flows_cell(run[0], level), f["firm"][0], f["firm"][2], f["firm"][4], o[0], o[1], o[2], o[3]])
V["table:350"] = table(["network, oxygen values", "flows", "vessels clotted", "more left without blood", "vessel length without supply, %", "necrotic, whole box",
                        "necrotic, away from the sides", "hypoxic", "necrotic with the clots alone"], rows)

# --- what can be said
for net in ("R", "F"):
    V["%s:median:written" % net], V["%s:median:factor" % net] = median(net, "written"), median(net, "factor")
    for level, _ in LEVELS:
        f = firm(net, "A", level, 350)["firm"]
        V["%s:A:%s:350:clotted" % (net, level)] = f[0]
        if net == "F":
            V["F:A:%s:350:clotted_pct" % level] = re.search(r"\(([\d.]+%)\)", f[0]).group(1)
        if level == "written":
            V["%s:A:written:350:dry" % net] = f[2]
assert inflow("R", "factor") == "40.0" and inflow("F", "factor") == "40.0"                 # "at 40 nl/min"
assert n_vessels("R") == "61" and n_vessels("F") == "295"                                 # "the 61 vessels", "FaDu's 295"
assert int(V["R:A:written:350:dry"]) > 0 and int(V["F:A:written:350:dry"]) > 0             # "a clot takes other vessels with it"
V["F:fold"] = "%.1f" % (float(inflow("F", "written")) / float(inflow("F", "factor")))
V["R2:open:necrotic"], V["R2:open:away_necrotic"] = R["R2"]["open"][0], R["R2"]["open"][2]
V["R2:A:written:350:necrotic"], V["R2:A:written:350:alone"] = oxy("R2", "A", "written", 350)[0], oxy("R2", "A", "written", 350)[3]
assert float(V["R2:A:written:350:necrotic"]) > float(V["R2:A:written:350:alone"]) > float(V["R2:open:necrotic"])
rows, values = [], []
for run in ("R1", "R2", "F1", "F2"):
    cells = []
    for level, _ in LEVELS:
        nec, o = oxy(run, "A", level, 350)[0], R[run]["open"][0]
        values.append(float(nec))
        cells.append(nec if float(o) == 0.0 else "%s (%s)" % (nec, o))
    rows.append([NAME[run]] + cells)
assert min(values) == 0.0 and max(values) > 50.0                                          # "from nothing to most of the box"
V["table:summary"] = "\n".join("  " + s for s in table(["", "flows as written", "40 nl/min"], rows).split("\n"))

text = open(os.path.join(here, "n3d_results_text.md"), encoding="utf-8").read()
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
print("wrote %s: %d lines, %d placeholders filled from %d reports" % (out_path, text.count("\n"), len(used), len(R)))
