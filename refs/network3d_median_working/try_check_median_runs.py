# check_median_runs.py tried before any output of the four runs was seen: on stand-ins for the reports,
# which should all hold, and on stand-ins altered one thing at a time, each of which should miss where
# it was altered and nowhere else.
#
#   python3 -I refs/network3d_median_working/try_check_median_runs.py refs/network3d_median_prediction.md refs/network3d_median_working refs/network3d_working/runs <scratch folder>
#
# A stand-in is the report of the finest trial (cells of 4 or 5 um) with what the note takes from the
# runs of 28 December put in: the cell size, part 3, part 4 and the figures with a star. Its other
# figures are those of the trial, which is where the note has them from, so a stand-in says nothing
# about the runs themselves.
import os, re, subprocess, sys

note, working, old, scratch = sys.argv[1:5]
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import check_median_runs as M

N = M.read_note(note)
RUNS = {"R3": ("tumor1998", "", 4), "R4": ("tumor1998", "_measured", 4), "F3": ("tumor_fadu1012", "", 5), "F4": ("tumor_fadu1012", "_measured", 5)}
os.makedirs(scratch, exist_ok=True)


def set_tokens(line, new):
    """The line with some of its blank-separated fields replaced, every field starting where it started."""
    spans = [m.span() for m in re.finditer(r"\S+", line)]
    out = ""
    for k, (a, b) in enumerate(spans):
        end = spans[k + 1][0] if k + 1 < len(spans) else None
        text = new.get(k, line[a:b])
        out += line[len(out):a] if len(out) < a else ""
        out += text.ljust(end - a) if end is not None else text
    return out


def stand_in(run):
    tag, oxy, h = RUNS[run]
    S = open(os.path.join(working, "trials", "network3d_%s%s_median77_h%d.0.txt" % (tag, oxy, h)), encoding="utf-8").read().split("\n")
    O = open(os.path.join(old, "network3d_%s%s.txt" % (tag, oxy)), encoding="utf-8").read().split("\n")
    S[2] = S[2].replace("cubic cells of %d.0 um" % h, "cubic cells of 2.0 um")
    a, b = S.index("Part 3. The oxygen grid"), S.index("Part 4. Every vessel open")
    oa, ob = O.index("Part 3. The oxygen grid"), O.index("Part 4. Every vessel open")
    S[a:b + 2] = O[oa:ob + 2]                       # part 3, the heading of part 4 and its one line
    rule = None
    for k, s in enumerate(S):
        if s.startswith("  the abstract's rule"):
            rule = "A"
        elif s.startswith("  the rule for the vessel's own width"):
            rule = "W"
        elif s.startswith("Part 6."):
            rule = None
        elif rule and re.match(r"^    \d+ ", s):
            L = int(s.split()[0])
            e = N["oxy5"][run][L][rule]
            S[k] = set_tokens(s, {8 + c: e[c].rstrip("*") for c in range(4) if e[c].endswith("*")})
        elif s.startswith("wrote "):
            S[k] = s.replace("_h%d.0" % h, "")
    # the last line counts the PASS lines; part 3 now carries the one of 28 December
    marks = [s[:4] for s in S if s.startswith("PASS") or s.startswith("FAIL")]
    k = max(i for i, s in enumerate(S) if re.match(r"^\d+ of \d+ checks passed$", s))
    S[k] = "%d of %d checks passed" % (marks.count("PASS"), len(marks))
    return S


def run_check(name, lines):
    path = os.path.join(scratch, name + ".txt")
    open(path, "w", encoding="utf-8", newline="\n").write("\n".join(lines))
    r = subprocess.run([sys.executable, "-I", os.path.join(HERE, "check_median_runs.py"), note, working, path], capture_output=True, text=True)
    if r.returncode != 0:
        return None, r.stderr.strip().split("\n")[-1], []
    out = r.stdout.split("\n")
    m = re.search(r"all reports: (\d+) items checked, (\d+) hold, (\d+) miss", r.stdout)
    return int(m.group(3)), "%s items checked" % m.group(1), [s.strip() for s in out if s.strip().startswith("MISS") or s.strip().startswith("NOTE")]


def row_index(S, rule, L):
    cur = None
    for k, s in enumerate(S):
        if s.startswith("  the abstract's rule"):
            cur = "A"
        elif s.startswith("  the rule for the vessel's own width"):
            cur = "W"
        elif s.startswith("Part 6."):
            cur = None
        elif cur == rule and re.match(r"^    %d " % L, s):
            return k
    raise KeyError((rule, L))


def bump(S, rule, L, col, by):
    """Column 8 to 11 of a row of part 5 moved by a number of points."""
    k = row_index(S, rule, L)
    t = S[k].split()
    S = list(S)
    S[k] = set_tokens(S[k], {col: "%.1f" % (float(t[col]) + by)})
    return S


results = []


def case(name, lines, expect, why):
    n, info, notes = run_check(name, lines)
    ok = (n == expect) if isinstance(expect, int) else (n is not None and expect(n))
    results.append(ok)
    print("%-4s %-58s expected %-12s got %-5s %s" % ("ok" if ok else "BAD", why, expect if isinstance(expect, int) else "one or more", n if n is not None else "an error", "(" + info + ")"))
    for s in notes[:4]:
        print("       " + s[:230])
    if len(notes) > 4:
        print("       ... and %d more lines" % (len(notes) - 4))


BASE = {run: stand_in(run) for run in RUNS}
for run in RUNS:
    case("standin_" + run, BASE[run], 0, "the stand-in for RUN %s" % run)
case("standin_all", [s for run in RUNS for s in BASE[run] + [""]], 0, "the four stand-ins in one file")
R4 = BASE["R4"]
assert N["oxy5"]["R4"][100]["A"][0].endswith("*") and not N["oxy5"]["R4"][350]["A"][0].endswith("*")
case("star_off", bump(R4, "A", 100, 8, 0.1), 1, "a figure with a star 0.1 point off")
case("nec_2_0", bump(R4, "A", 350, 8, 2.0), 0, "a necrotic figure 2.0 points off (the limit)")
case("nec_2_1", bump(R4, "A", 350, 8, 2.1), 1, "a necrotic figure 2.1 points off")
case("inner_2_1", bump(R4, "W", 350, 9, -2.1), 1, "a figure away from the sides 2.1 points off")
case("hyp_2_5", bump(R4, "A", 350, 10, 2.5), 0, "a hypoxic figure 2.5 points off (the limit)")
case("hyp_2_6", bump(R4, "A", 350, 10, -2.6), 1, "a hypoxic figure 2.6 points off")
case("alone_2_1", bump(R4, "A", 500, 11, 2.1), 1, "a clots-alone figure 2.1 points off")
S = list(R4); k = row_index(S, "A", 350); S[k] = set_tokens(S[k], {2: "23", 3: "(37.7%)"})
case("count", S, 1, "one more vessel clotted in one row")
S = list(R4); k = row_index(S, "W", 200); S[k] = set_tokens(S[k], {7: "74.2"})
case("length", S, 1, "a length without supply 0.1 off")
S = list(R4); k = next(i for i, s in enumerate(S) if s.startswith("  at the flows times")); S[k] = S[k].replace("10.73 nl/min", "10.74 nl/min", 1)
case("part1", S, 1, "the inflow in the level line of part 1 changed")
S = list(R4); k = next(i for i, s in enumerate(S) if s.startswith("  tissue necrotic (below")); S[k] = S[k].replace("4.96%", "4.97%")
case("open", S, 1, "every vessel open: necrotic 0.01 off")
S = list(R4); k = next(i for i, s in enumerate(S) if "the 27 distinct sets solved" in s); S[k] = S[k].replace("the 27 distinct", "the 28 distinct")
case("sets", S, 1, "28 distinct sets in place of 27")
S = list(R4); k = next(i for i, s in enumerate(S) if s.startswith("PASS  necrosis never falls")); S[k] = "FAIL" + S[k][4:]
k = next(i for i, s in enumerate(S) if s == "9 of 9 checks passed"); S[k] = "8 of 9 checks passed"
case("fail", S, 2, "a FAIL line and 8 of 9 at the end")
S = list(R4); k = next(i for i, s in enumerate(S) if s.startswith("Checks"))
case("cut", S[:k], lambda n: n >= 1, "the report cut off before its checks")
S = list(R4); k = row_index(S, "W", 600); del S[k]
case("row", S, lambda n: n >= 1, "a row of part 5 missing")
tag, oxy, h = RUNS["R4"]
case("trial_4um", open(os.path.join(working, "trials", "network3d_%s%s_median77_h%d.0.txt" % (tag, oxy, h)), encoding="utf-8").read().split("\n"), lambda n: n >= 1, "the trial on cells of 4 um as it is")
case("december", open(os.path.join(old, "network3d_tumor1998_measured.txt"), encoding="utf-8").read().split("\n"), lambda n: n >= 1, "the report of 28 December (two other flow levels)")
# a copy from a terminal: a prompt before and after, the terminal-only lines in place, long lines broken at the width
T = ["PS D:\\somewhere> julia --project=. -t 4 scripts\\rule_in_network3d.jl ..\\GreensV4\\Tumor1998\\network.dat measured median=77"]
for k, s in enumerate(R4):
    T.append(s)
    if k == 0:
        T.append("(running on 4 threads)")
    if s.startswith("Part 4."):
        T.append("    (0 of 61 vessels without supply: 311 sweeps, 30 s)")
    if re.match(r"^    \(um\) ", s):
        T.append("    (7 of 61 vessels without supply: 250 sweeps, 26 s)")
T.append("PS D:\\somewhere>")
case("terminal", T, 0, "a terminal copy with the prompt and the terminal-only lines")
W = []
for s in T:
    while len(s) > 150:
        W.append(s[:150].rstrip())
        s = s[150:]
    W.append(s)
case("terminal_150", W, 0, "the same, every line broken at 150 characters")
print()
print("%d of %d cases came out as expected" % (sum(results), len(results)))
