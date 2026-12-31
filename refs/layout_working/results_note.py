# Assemble refs/layout_results.md and its paragraph in refs/cmbe_record.md: the text of
# results_text.md and of record_text.md with every table and every figure taken from the saved files
# of the two runs of scripts/rule_in_layout.jl, from the forecast and from the checks. A {{name}} in
# the text is replaced by what is read here, and the sentences that say more than a figure are tested
# on the way: if one of them is not true of the files, nothing is written. The two texts and this
# script were written on 30 and 31 December 2026, after the two reports had been read and before the
# two tables of cases had arrived.
#
#   python3 -I -B results_note.py outputs   writes what the checks print into runs/ and after/
#   python3 -I -B results_note.py write     writes ../layout_results.md and the last section of ../cmbe_record.md
#   python3 -I -B results_note.py check     says whether both are what would be written
#
# It reads, in this folder: runs/ (the two reports and the two tables of cases, as the runs wrote
# them), forecast/ (the second solver on cells of 4 um, made before the runs), after/ (the second
# solver with every vessel open on cells of 2 um, made after the runs), trial/grid_effect.txt, and
# ../layout_prediction.md. It runs check_runs.py, report_beside_forecast.py, compare_cases.py and
# forecast.py as they stand and needs no numpy.
import csv
import glob
import os
import re
import subprocess
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
NOTE = os.path.join(HERE, "..", "layout_results.md")
RECORD = os.path.join(HERE, "..", "cmbe_record.md")
CASES_ARRIVED = "00:55 UTC on 31 December"        # the time of the file that carried the two tables
NUM = re.compile(r"\d+\.\d+|\d+")
SPREAD = re.compile(r"\d+\.\d+ \(\d+\.\d+-\d+\.\d+\)")
T = ("tissue_within80", "tissue_80to120", "tissue_beyond120")
N = ("necrotic_within80", "necrotic_80to120", "necrotic_beyond120")
H = ("hypoxic_within80", "hypoxic_80to120", "hypoxic_beyond120")
A = ("added_within80", "added_80to120", "added_beyond120")
CLASS = ("within 80 um", "80 to 120 um", "beyond 120 um")
RUNS = (("1", "", "default", "default oxygen values"), ("2", "_measured", "measured", "oxygen values measured in a rat carcinoma"))
LENGTHS = (100, 150, 200, 250, 300, 350, 400, 500, 600)


def path(*parts):
    return os.path.join(HERE, *parts)


def lines_of(*parts):
    with open(path(*parts), encoding="utf-8") as io:
        ls = io.read().split("\n")
    while ls and not ls[-1].strip():
        ls.pop()
    return ls


def read_cases(files):
    rows = {}
    for f in files:
        with open(f, newline="") as io:
            for r in csv.DictReader(io):
                rows[(int(r["layout"]), int(r["tf_length_um"]))] = {k: int(v) for k, v in r.items()}
    return rows


def run_script(name, *args):
    "What a script of this folder prints, and its exit code. Paths are given from this folder."
    p = subprocess.run([sys.executable, "-I", "-B", name] + list(args), cwd=HERE, capture_output=True, text=True)
    if p.stderr.strip():
        raise SystemExit("%s wrote to stderr:\n%s" % (name, p.stderr))
    return p.stdout, p.returncode


def need(ok, text):
    if not ok:
        raise SystemExit("NOT TRUE OF THE FILES, nothing written: " + text)


tot = lambda r, cols: sum(r[c] for c in cols)
pct = lambda a, b: 100.0 * a / max(b, 1)
share = lambda r, cols: pct(tot(r, cols), tot(r, T))
f1 = lambda x: "%.1f" % x
f2 = lambda x: "%.2f" % x
f3 = lambda x: "%.3f" % x


def tenths(a, b):
    "The difference of two printed numbers with one decimal, in tenths."
    return abs(int(round(10 * float(a))) - int(round(10 * float(b))))


# --- the commands whose output is kept ------------------------------------------------------------
def commands():
    c = {}
    for _, tag, kind, _ in RUNS:
        fore = sorted(os.path.relpath(f, HERE) for f in glob.glob(path("forecast", kind + "_*.csv")))
        c["runs/check_runs_%s.txt" % kind] = ("check_runs.py", ["runs/step3_layout_cases%s.csv" % tag, "forecast/geometry_2um.csv"] + fore)
        c["runs/report_beside_forecast_%s.txt" % kind] = ("report_beside_forecast.py", ["runs/step3_layout%s.txt" % tag, "forecast/forecast_%s.txt" % kind,
                                                                                          "layouts_julia.txt"])
        c["after/compare_%s.txt" % kind] = ("compare_cases.py", ["runs/step3_layout_cases%s.csv" % tag, "after/open_2um_%s.csv" % kind])
    return c


def outputs(write):
    "What each command prints now. With `write` it is saved; without, it must be what is saved."
    out = {}
    for name, (script, args) in commands().items():
        text, _ = run_script(script, *args)
        out[name] = text.split("\n")
        while out[name] and not out[name][-1].strip():
            out[name].pop()
        if write:
            with open(path(name), "w", encoding="utf-8", newline="\n") as io:
                io.write("\n".join(out[name]) + "\n")
        else:
            need(os.path.isfile(path(name)) and lines_of(name) == out[name], "%s is what `%s %s` prints" % (name, script, " ".join(args)))
    return out


# --- a report ---------------------------------------------------------------------------------------
def report(tag):
    ls = lines_of("runs", "step3_layout%s.txt" % tag)
    at = lambda start: next(i for i, l in enumerate(ls) if l.startswith(start))
    first = lambda start, word: next(l for l in ls[at(start):] if l.split()[:1] == [word])
    r = {"lines": ls, "last": ls[-1], "passes": sum(l.startswith("PASS  ") for l in ls), "fails": sum(l.startswith("FAIL") for l in ls)}
    r["mean"] = first("Part 1.", "mean").split()[1:]
    r["all"] = SPREAD.findall(first("Part 2.", "all"))
    r["together"] = NUM.findall(next(l for l in ls if l.strip().startswith("the layouts taken together")))
    r["open"] = {int(l.split()[0]): l.split()[1:] for l in ls[at("Part 2."):at("Part 3.")] if l.split()[:1] and l.split()[0].isdigit()}
    r["rule"], r["rule_lines"] = {}, []
    for l in ls[at("Part 3."):at("layout by layout: vessels blocked")]:
        w = l.split()
        if w and (w[0].isdigit() or w[0] in ("TF", "um")):
            r["rule_lines"].append(l)
        if w and w[0].isdigit():
            s = SPREAD.findall(l)
            r["rule"][int(w[0])] = {"threshold": w[1], "expected": w[2], "blocked": s[0], "necrotic": s[1], "added": s[2], "hypoxic": s[3]}
    nec = ls[at("layout by layout: tissue necrotic"):at("Part 4.")]
    r["necrotic"] = {int(l.split()[0]): l.split()[1:] for l in nec if l.split()[:1] and l.split()[0].isdigit()}
    r["where"] = {int(l.split()[0]): l.split()[-3:] for l in ls[at("Part 4."):at("PASS  every oxygen solve converged")] if l.split()[:1] and l.split()[0].isdigit()}
    r["map"] = int(re.match(r"maps: layout (\d+),", next(l for l in ls if l.startswith("maps:"))).group(1))
    body = ls[at("Part 2."):at("PASS  every oxygen solve converged")]
    while body and not body[-1].strip():
        body.pop()
    r["body"] = [l for l in body if not l.startswith("with every vessel open,")]
    return r


def mean_of(spread):
    return spread.split()[0]


def ends_of(spread):
    return re.match(r"\S+ \((\S+)-(\S+)\)", spread).groups()


# --- everything that goes into the text ---------------------------------------------------------------
def values(out):
    V = {}
    need(CASES_ARRIVED is not None, "the time the tables of cases arrived is set in this script")
    V["cases_arrived"] = CASES_ARRIVED
    pred = lines_of("..", "layout_prediction.md")
    R = {k: report(tag) for k, tag, _, _ in RUNS}
    C = {k: read_cases([path("runs", "step3_layout_cases%s.csv" % tag)]) for k, tag, _, _ in RUNS}
    F = {k: read_cases(sorted(glob.glob(path("forecast", kind + "_*.csv")))) for k, _, kind, _ in RUNS}
    FINE = {k: read_cases([path("after", "open_2um_%s.csv" % kind)]) for k, _, kind, _ in RUNS}
    layouts = sorted({p for p, _ in C["1"]})
    need(layouts == list(range(1, 13)) and all(sorted(c) == sorted(F[k]) and len(c) == 120 for k, c in C.items()), "each table of cases has the 120 cases of the forecast")

    # the runs
    rows = ["| run | command | oxygen values | report | last line |", "|---|---|---|---|---|"]
    for k, tag, kind, name in RUNS:
        need(R[k]["last"] == "10 of 10 checks passed" and R[k]["passes"] == 10 and R[k]["fails"] == 0, "RUN %s passes its ten checks" % k)
        rows.append("| RUN %s | `julia --project=. -t 4 scripts/rule_in_layout.jl%s` | %s | `step3_layout%s.txt` | `%s` |"
                    % (k, " measured" if tag else "", "default" if not tag else "measured in a rat carcinoma", tag, R[k]["last"]))
    V["table_runs"] = "\n".join(rows)

    # a report and its table of cases belong together
    for k, tag, _, _ in RUNS:
        text, code = run_script("forecast.py", "runs/step3_layout_cases%s.csv" % tag, "runs/step3_layout_cases%s.csv" % tag)
        printed = text.split("\n")
        while printed and not printed[-1].strip():
            printed.pop()
        need(code == 0 and printed == R[k]["body"], "forecast.py prints Parts 2 to 4 of the report of RUN %s from its table of cases" % k)
        V["tie_lines"] = str(len(printed))
    need(len(R["1"]["body"]) == len(R["2"]["body"]), "the two reports have as many lines in Parts 2 to 4")

    # the eight lines of section 1 of the prediction
    want = {}
    for l in pred:
        m = re.match(r"\| ([a-h]) \| (both|1|2) \| (.*) \| (.*) \|$", l)
        if m:
            want[m.group(1)] = m.groups()[1:]
    need(sorted(want) == list("abcdefgh"), "section 1 of the prediction has its eight lines")
    got = {}
    for k in ("1", "2"):
        r = R[k]
        got[("a", k)] = ", ".join(r["mean"])
        got[("b", k)] = "%s and %s" % (r["rule"][150]["blocked"], r["rule"][350]["blocked"])
        got[("c" if k == "1" else "f", k)] = "necrotic %s, hypoxic %s" % tuple(r["all"])
        got[("h", k)] = "`%s`" % r["last"]
    got[("d", "1")] = "%s; %s" % (R["1"]["rule"][150]["necrotic"], R["1"]["rule"][150]["added"])
    got[("e", "1")] = "%s; %s" % (R["1"]["rule"][350]["necrotic"], R["1"]["rule"][350]["added"])
    got[("g", "2")] = "%s and %s" % (R["2"]["rule"][150]["necrotic"], R["2"]["rule"][350]["necrotic"])
    rows = ["| | run | line of the report | written beforehand | printed | |", "|---|---|---|---|---|---|"]
    worst = 0
    for key in "abcdefgh":
        which, line, expected = want[key]
        ks = ("1", "2") if which == "both" else (which,)
        printed = [got[(key, k)] for k in ks]
        need(len(set(printed)) == 1, "line %s reads the same in both runs" % key)
        if key in "abh":
            need(printed[0] == expected, "line %s reads as written" % key)
            verdict = "holds: the same"
        else:
            a, b = NUM.findall(printed[0]), NUM.findall(expected)
            need(len(a) == len(b) and NUM.sub("#", printed[0]) == NUM.sub("#", expected), "line %s has the form that was written" % key)
            d = max(tenths(x, y) for x, y in zip(a, b))
            need(d <= 4, "line %s holds whatever the rounding hid" % key)          # 0.4 printed is at most 0.5
            worst = max(worst, d)
            verdict = "holds: the same" if d == 0 else "holds: at most %.1f apart" % (d / 10.0)
        rows.append("| %s | %s | %s | %s | %s | %s |" % (key, which, line, expected, printed[0], verdict))
    V["table_eight"] = "\n".join(rows)
    V["eight_worst"] = "%.1f" % (worst / 10.0)

    # check_runs.py
    rows = ["| run | items | as expected | exact items that differ | necrotic share, a case | hypoxic share, a case | added by clotting, a case | a mean over the layouts"
            " | a distance class, all layouts together | where clotting kills |",
            "|---|---|---|---|---|---|---|---|---|---|",
            "| allowed | | | none | 0.5 | 0.5 | 0.5 | 0.5 | 1.0 | 2.5 |"]
    worst_share = 0.0
    for k, _, kind, _ in RUNS:
        o = out["runs/check_runs_%s.txt" % kind]
        m = re.match(r"(\d+) of (\d+) items as expected$", o[-1])
        need(m is not None and m.group(1) == m.group(2) == {"1": "1621", "2": "1624"}[k], "check_runs.py finds every item of RUN %s as expected, and as many items as the prediction names" % k)
        V["items_" + k] = m.group(2)
        exact = re.match(r"exact items \(10 columns in 120 rows\): (\d+) differ$", next(l for l in o if l.startswith("exact items")))
        need(exact is not None and exact.group(1) == "0", "no exact item of RUN %s differs" % k)
        each = {}
        for name in ("tissue necrotic", "tissue hypoxic", "added by clotting"):
            l = next(x for x in o if x.startswith(name) and "each case" in x)
            each[name] = float(re.search(r"largest difference (\d+\.\d+) points", l).group(1))
        worst_share = max(worst_share, each["tissue necrotic"], each["tissue hypoxic"])
        a = o.index("means over the layouts, run against expected (TF 0: every vessel open):")
        means = max(abs(float(x) - float(y)) for l in o[a + 2:a + 12] for x, y in re.findall(r"(\d+\.\d+) / +(\d+\.\d+)", l))
        need(len(o[a + 2:a + 12]) == 10 and all(l.split()[0].isdigit() for l in o[a + 2:a + 12]), "the check prints ten rows of means")
        classes = max(abs(float(x) - float(y)) for l in o if l.strip().startswith(("necrotic  within", "hypoxic   within")) for x, y in re.findall(r"um (\d+\.\d+) / (\d+\.\d+)", l))
        where = [l for l in o if l.startswith("  TF ") and "allowed 2.5" in l]
        need(len(where) == {"1": 8, "2": 9}[k], "the last table of RUN %s is judged in the rows the prediction names" % k)
        wmax = max(abs(float(x) - float(y)) for l in where for x, y in re.findall(r"(\d+\.\d+) / +(\d+\.\d+)", l))
        rows.append("| RUN %s | %s | %s | 0 | %s | %s | %s | %s | %s | %s |" % (k, m.group(2), m.group(1), f2(each["tissue necrotic"]), f2(each["tissue hypoxic"]),
                                                                           f2(each["added by clotting"]), f2(means), f2(classes), f1(wmax)))
    V["table_check"] = "\n".join(rows)
    V["worst_share"] = f2(worst_share)
    need(worst_share <= 0.5, "no share of the tissue is more than 0.5 from the forecast")

    # the reports as printed
    for k, _, kind, _ in RUNS:
        o = out["runs/report_beside_forecast_%s.txt" % kind]
        m = re.match(r"(\d+) numbers read\. Of those with one reading: (\d+) held, (\d+) open, (\d+) missed\.$", o[-1])
        need(m is not None and m.group(3) == m.group(4) == "0", "every judged number of the report of RUN %s is held as printed" % k)
        need(any(l.startswith("Part 1: 29 lines, 23 of them word for word in layouts_julia.txt, of whose 23 lines 0 are not in the run") for l in o)
             and any(l.startswith("the rule: the four thresholds of the prediction") for l in o), "Part 1 and the rule of RUN %s are those of layouts_julia.txt" % k)
        V["rbf_total"] = m.group(1)
        V["rbf_held_" + k] = m.group(2)
    need(R["1"]["mean"] == R["2"]["mean"] and all(R["1"]["rule"][L][c] == R["2"]["rule"][L][c] for L in LENGTHS for c in ("threshold", "expected", "blocked")),
         "what needs no oxygen reads the same in both reports")

    # which way the differences go
    parts, above = [], True
    for k, _, _, name in RUNS:
        d = [share(C[k][key], N) - share(F[k][key], N) for key in sorted(C[k])]
        up, down = sum(x > 0 for x in d), sum(x < 0 for x in d)
        mean = sum(d) / len(d)
        above = above and up > down and mean > 0
        other = "" if up + down == 120 and down == 0 else (", below it in %d" % down if up + down == 120 else ", below it in %d and the same to the cell in %d" % (down, 120 - up - down))
        parts.append("In RUN %s the necrotic share of the tissue is above the forecast in %d of the 120 cases%s; the run less the forecast is %s%s points on average, "
                     "from %s%s to %s%s" % (k, up, other, "+" if mean >= 0 else "-", f2(abs(mean)), "+" if min(d) >= 0 else "-", f2(abs(min(d))),
                                            "+" if max(d) >= 0 else "-", f2(abs(max(d)))))
    V["direction"] = "%s. %s. %s" % (parts[0], parts[1], "That is the way it was expected to go." if above else "That is not the way it was expected to go in both runs.")

    # the shares within a distance class, layout by layout
    rows = ["| run | numbers | largest difference from the forecast | more than 0.5 | more than 1.0 |", "|---|---|---|---|---|"]
    over = {}
    for k, _, _, _ in RUNS:
        d = []
        for p in layouts:
            for cols, word in ((N, "necrotic"), (H, "hypoxic")):
                for j in range(3):
                    a, b = pct(C[k][(p, 0)][cols[j]], C[k][(p, 0)][T[j]]), pct(F[k][(p, 0)][cols[j]], F[k][(p, 0)][T[j]])
                    d.append((abs(a - b), p, word, j, a, b))
        big = max(d)
        over[k] = [x for x in d if x[0] > 0.5]
        need(not [x for x in d if x[0] > 1.0], "no share within a distance class of RUN %s is more than 1.0 from the forecast" % k)
        rows.append("| RUN %s | %d | %s (layout %d, %s %s) | %d | 0 |" % (k, len(d), f3(big[0]), big[1], big[2], CLASS[big[3]], len(over[k])))
        V["class_worst_" + k] = f3(big[0])
    V["table_classes"] = "\n".join(rows)
    need(not over["1"] and len(over["2"]) == 1 and over["2"][0][1:4] == (9, "necrotic", 1), "one share within a distance class is more than 0.5 from the forecast: RUN 2, layout 9, necrotic, 80 to 120 um")
    d, p, word, j, a, b = over["2"][0]
    run9, fore9, fine9 = C["2"][(9, 0)], F["2"][(9, 0)], FINE["2"][(9, 0)]
    V["edge_diff"] = f3(d)
    V["edge_over"] = f3(d - 0.5)
    V["edge_paragraph"] = ("In RUN 1 none of the 72 is more than %s from the forecast. In RUN 2 one is more than 0.5. With every vessel open and the rat values, layout 9 has "
                           "%s%% of its tissue 80 to 120 um from a vessel necrotic, %d of %d cells; the forecast gave %s%%, %d of %d cells of 4 um. That is %s points, %s "
                           "past the sentence. The other 71 are within 0.5, and all 72 are within the 1.0 of section 6."
                           % (V.pop("class_worst_1"), f3(a), run9[N[1]], run9[T[1]], f3(b), fore9[N[1]], fore9[T[1]], f3(d), f3(d - 0.5)))
    V.pop("class_worst_2")
    V["edge_fine_diff"] = f3(abs(pct(fine9[N[1]], fine9[T[1]]) - b))

    # the second solver on the cells of the run
    same = 0
    for k, _, kind, _ in RUNS:
        need(sorted(FINE[k]) == [(p, 0) for p in layouts], "after/open_2um_%s.csv holds the 12 layouts with every vessel open" % kind)
        same += sum(all(FINE[k][(p, 0)][c] == C[k][(p, 0)][c] for c in C[k][(p, 0)]) for p in layouts)
        o = out["after/compare_%s.txt" % kind]
        need("cases in both: 12" in o and all(l.rstrip().endswith("largest difference      0 cells") for l in o if "largest difference" in l and "cells" in l),
             "compare_cases.py finds no cell of difference between RUN %s and the second solver on cells of 2 um" % k)
    need(same == 24, "the second solver on cells of 2 um gives every count of the runs with every vessel open")
    V["fine_sentence"] = ("On those cells it gives every count of cells of the two runs, in all 24 cases (`compare_cases.py`; what it printed is in "
                          "`after/compare_default.txt` and `after/compare_measured.txt`).")
    trial = next(l for l in lines_of("trial", "grid_effect.txt") if l.strip().startswith("necrotic 80 to 120"))
    V["trial_class"] = trial.split()[-1]
    need(V["trial_class"] == "0.36", "the trial shows 0.36 for the necrotic share from 80 to 120 um")

    # what the runs printed
    rows = ["| run | tissue necrotic, % | tissue hypoxic, % | necrotic: within 80 um | 80 to 120 um | beyond 120 um | hypoxic: within 80 um | 80 to 120 um | beyond 120 um |",
            "|---|---|---|---|---|---|---|---|---|"]
    for k, _, _, _ in RUNS:
        rows.append("| RUN %s | %s | %s | %s |" % (k, R[k]["all"][0], R[k]["all"][1], " | ".join(R[k]["together"])))
        V["open_nec_" + k], V["open_hyp_" + k] = mean_of(R[k]["all"][0]), mean_of(R[k]["all"][1])
        V["block_part3_" + k] = "\n".join("    " + l for l in R[k]["rule_lines"])
        need(len(R[k]["rule_lines"]) == 11, "Part 3 of RUN %s has its two heading lines and nine rows" % k)
        for L in (100, 150, 300):
            V["add%d_%s" % (L, k)] = mean_of(R[k]["rule"][L]["added"])
        V["nec350_" + k] = mean_of(R[k]["rule"][350]["necrotic"])
        V["nec350_lo_" + k], V["nec350_hi_" + k] = ends_of(R[k]["rule"][350]["necrotic"])
        V["map_" + k] = str(R[k]["map"])
    V["table_open"] = "\n".join(rows)
    rows = ["| TF length, um | RUN 1: within 80 um | 80 to 120 um | beyond 120 um | RUN 2: within 80 um | 80 to 120 um | beyond 120 um |", "|---|---|---|---|---|---|---|"]
    for L in LENGTHS:
        rows.append("| %d | %s | %s |" % (L, " | ".join(R["1"]["where"][L]), " | ".join(R["2"]["where"][L])))
    V["table_where"] = "\n".join(rows)
    V["blocked100"], V["blocked150"], V["blocked300"] = (mean_of(R["1"]["rule"][L]["blocked"]) for L in (100, 150, 300))
    V["where150_far_1"] = R["1"]["where"][150][2]
    V["where150_near_2"] = R["2"]["where"][150][0]
    V["open_far_nec_2"] = R["2"]["together"][2]
    by600 = sorted((float(R["1"]["necrotic"][p][-1]), p) for p in layouts)
    V["low600"], V["low600_p"], V["high600"], V["high600_p"] = f1(by600[0][0]), str(by600[0][1]), f1(by600[-1][0]), str(by600[-1][1])

    # the sentences that say more than a figure
    num = lambda name: float(V[name])
    need(1.5 <= num("open_nec_1") < 2.5 and 8.0 <= num("open_hyp_1") <= 9.0, "with every vessel open about 2% is necrotic and 8 to 9% hypoxic (default values)")
    need(R["1"]["together"][:2] == ["0.0", "0.0"] and float(R["1"]["together"][2]) > 0, "with the default values the necrotic tissue lies farther than 120 um from any vessel")
    need(0.5 <= num("open_hyp_1") <= 11.3 and num("open_hyp_1") > 4.9, "the hypoxic share of RUN 1 is inside the ranges of GLUT-1 and CA IX and above that of HIF-1 alpha")
    need(num("open_hyp_2") > 15.9, "the hypoxic share of RUN 2 is above the ranges of all three markers")
    need(V["blocked150"] == "10.7", "the row for 150 um blocks 10.7% of the scored vessels")
    need(num("add150_1") < 1.0 and 1.5 <= num("add150_2") < 2.5, "at 150 um the rule adds less than a point (default values) and about 2 points (rat values)")
    for k, limit in (("1", 4.0), ("2", 13.0)):
        adds = [float(mean_of(R[k]["rule"][L]["added"])) for L in (100, 150, 200, 250, 300)]
        need(adds == sorted(adds) and adds[-1] < limit, "over the counted range clotting adds less than %g points in RUN %s" % (limit, k))
    need(num("where150_far_1") >= 95.0, "with the default values nearly all of what clotting adds at 150 um lies farther than 120 um from a vessel")
    need(num("open_far_nec_2") >= 99.0 and float(R["2"]["where"][150][2]) < 5.0, "with the rat values the tissue beyond 120 um is necrotic before any clot and what clotting adds lies nearer")
    need(8.5 <= num("nec350_1") < 9.5 and 35.5 <= num("nec350_2") < 36.5, "with half the vessels clotted about 9% and about 36% of the tissue is necrotic")
    need(49.0 <= float(mean_of(R["1"]["rule"][350]["blocked"])) <= 52.0, "the row for 350 um is the case of half the vessels clotted")
    section7 = " ".join(" ".join(pred[next(i for i, l in enumerate(pred) if l.startswith("## 7.")):]).split())
    need(all(s in section7 for s in ("1.4% at a spacing of 140 um", "39.9% at 240 um", "32.9% and 76.5%")), "the figures of the regular arrays are those of section 7 of the prediction")
    need((V["map_1"], V["map_2"]) == ("2", "4"), "the maps are of layouts 2 and 4")
    section6 = " ".join(" ".join(pred[next(i for i, l in enumerate(pred) if l.startswith("## 6.")):next(i for i, l in enumerate(pred) if l.startswith("## 7."))]).split())
    said = re.search(r"By the forecast clotting adds (\S+) points of necrosis at 150 um and (\S+) to (\S+) over the range with the default values, "
                     r"and (\S+) and (\S+) to (\S+) with the rat values\.", section6)
    need(said is not None, "section 6 of the prediction gives what clotting adds over the counted range")
    fore = {"1": said.groups()[:3], "2": said.groups()[3:]}
    notes = []
    for k, words in (("1", "with the default values"), ("2", "with the rat values")):
        now = (V["add150_" + k], V["add100_" + k], V["add300_" + k])
        if now != fore[k]:
            notes.append("%s the runs have %s and %s to %s where the forecast had %s and %s to %s" % ((words,) + now + fore[k]))
    V["range_note"] = "" if not notes else "(%s.)" % "; ".join(notes).capitalize()
    return V


# --- the text -------------------------------------------------------------------------------------------
def assemble(V, template, used):
    def put(m):
        used.add(m.group(1))
        need(m.group(1) in V, "the text asks for {{%s}}" % m.group(1))
        return V[m.group(1)]

    out = []
    for line in lines_of(template):
        line = re.sub(r"\{\{([a-z0-9_]+)\}\}", put, line)
        line = re.sub(r"  +", " ", line) if not line.startswith(("    ", "|")) else line        # an empty {{name}} leaves two blanks
        for piece in line.split("\n"):
            if not piece.strip() or piece.startswith(("#", "|", "    ")):
                out.append(piece.rstrip())
                continue
            m = re.match(r"(- |\d+\. )?", piece)
            lead = m.group(1) or ""
            out.extend(textwrap.wrap(piece, width=100, initial_indent="", subsequent_indent=" " * len(lead), break_long_words=False, break_on_hyphens=False))
    text = "\n".join(out) + "\n"
    need(all(ord(ch) < 128 for ch in text), "%s gives plain ASCII" % template)
    return text


def record_with(section):
    "refs/cmbe_record.md with `section` as its last section: put in place of a section of the same heading, or added."
    with open(RECORD, encoding="utf-8") as io:
        text = io.read()
    heading = section.split("\n")[0]
    need(heading.startswith("### "), "the text for the record starts with its heading")
    at = text.find("\n" + heading + "\n")
    if at >= 0:
        need("\n### " not in text[at + 1 + len(heading):] and "\n## " not in text[at + 1 + len(heading):], "the section of the layouts is the last of the record")
        text = text[:at + 1]
    else:
        text = text.rstrip("\n") + "\n\n"
    return text + section


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode not in ("write", "check", "outputs"):
        raise SystemExit("write, check or outputs")
    V, used = values(outputs(mode == "outputs")), set()
    text = assemble(V, "results_text.md", used)
    record = record_with(assemble(V, "record_text.md", used))
    need(used == set(V), "every figure read is used in a text: %s" % sorted(set(V) - used))
    if mode == "write":
        for target, content in ((NOTE, text), (RECORD, record)):
            with open(target, "w", encoding="utf-8", newline="\n") as io:
                io.write(content)
        print("wrote refs/layout_results.md, %d lines, and the last section of refs/cmbe_record.md" % text.count("\n"))
    elif mode == "check":
        bad = 0
        for target, content, name in ((NOTE, text, "refs/layout_results.md"), (RECORD, record, "the last section of refs/cmbe_record.md")):
            with open(target, encoding="utf-8") as io:
                same = io.read() == content
            print("%s is what the files give" % name if same else "%s is NOT what the files give" % name)
            bad += not same
        sys.exit(1 if bad else 0)
    else:
        print("wrote %d files of what the checks print" % len(commands()))
