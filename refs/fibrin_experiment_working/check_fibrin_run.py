"""
An independent tally of the first run of scripts/fibrin_experiment.jl.

    python3 -I -B refs/fibrin_experiment_working/check_fibrin_run.py refs/fibrin_experiment_prediction.md refs/fibrin_experiment_working/runs/fibrin_experiment.txt

It takes what the experiment recorded from the table in the prediction note, and the twelve rows
of figures from the report of the run. From those two alone it works out every count of the rule
in section 4 of the note, and sets each beside the line the Julia script printed. It shares no
code with that script.

Part B is not part of that rule. It reads the same twelve rows in a second way, after the fact.

With a third argument, `counts`, it stops after the counts of the rule and leaves out what
belongs to the first run alone (what the writer expected then, and Part B). That is for the
report of a later run of the same twelve conditions, such as the one with `slower=10`.
"""
import math
import re
import sys

SHEARS = [10.0, 25.0, 50.0, 100.0]
RELEASES = ["1e-13", "1e-12", "1e-11"]
MARK_UM = 2.0          # section 4: "thick gel: G above 2 um (more than two cells), or a blocked channel"
MARK_ALSO_UM = 5.0     # section 4: "with 5 um in place of 2 um"
CELL_UM = 1.0          # the grid's cells are 1 um tall
TIME_LO, TIME_HI = 60.0, 300.0   # section 4: "within a factor of two between 60 and 300 s"


def experiment_table(note):
    """Table 1 of the paper as section 2 of the note gives it: {(shear, release): Film/Mat/Gel}."""
    lines = note.split("\n")
    start = next(i for i, l in enumerate(lines) if l.startswith("| Wall shear rate, 1/s | 1e-13 | 1e-12 | 1e-11 |"))
    seen = {}
    for l in lines[start + 2:start + 6]:
        cells = [c.strip() for c in l.strip().strip("|").split("|")]
        for rel, what in zip(RELEASES, cells[1:]):
            assert what in ("Film", "Mat", "Gel"), l
            seen[(float(cells[0]), rel)] = what
    assert len(seen) == 12
    return seen


def number(s):
    return math.nan if s == "-" else float(s)


def report_rows(report):
    """The twelve rows of the report's table."""
    rows = {}
    lines = report.split("\n")
    start = next(i for i, l in enumerate(lines) if l.startswith("Table. What the experiment recorded"))
    for l in lines[start + 3:start + 15]:
        t = l.split()
        r = dict(shear=float(t[0]), release=t[1], experiment=t[2], first_gel=number(t[3]), g_stretch=float(t[4]),
                 g=float(t[5]), opposite=float(t[6]), blocked_s=number(t[7]), flow_end=float(t[8]), opening=float(t[9]))
        rest = t[10:]
        if rest[0] == "at":
            r["opening_at"] = float(rest[1])
            rest = rest[2:]
        r["reads_as"] = " ".join(rest)
        rows[(r["shear"], r["release"])] = r
    assert len(rows) == 12
    return rows


def blocked(r):
    return not math.isnan(r["blocked_s"])


def thick(r, g, mark):
    return blocked(r) or g > mark


def reading(r):
    return "blocked" if blocked(r) else "thick gel" if r["g"] > MARK_UM else "thin gel" if r["g"] > 0 else "no gel"


def amount(r):
    """Section 4, question 3: a blocked channel has more gel than any open one, and one blocked sooner has more."""
    return 1e9 - r["blocked_s"] if blocked(r) else r["g"]


def find(report, pattern):
    m = re.search(pattern, report)
    assert m, pattern
    return m.groups()


def main():
    note = open(sys.argv[1]).read()
    report = open(sys.argv[2]).read()
    seen = experiment_table(note)
    rows = report_rows(report)
    keys = [(s, f) for s in SHEARS for f in RELEASES]
    differs = 0

    def line(text, mine, theirs):
        nonlocal differs
        same = mine == theirs
        differs += 0 if same else 1
        print(f"  {text}: {mine}   [{'as the script printed' if same else 'THE SCRIPT PRINTED ' + str(theirs)}]")

    print("Part A. The rule of section 4 of refs/fibrin_experiment_prediction.md, counted again")
    print()
    print("The pass marks, as the note has them (each phrase is looked for in the note):")
    for phrase in ("at least 3 of the 4 gels and at least 7 of the 8 others",
                   "at least 2 of the 4 gels and at least 5 of the 8 others",
                   "thick gel: G above 2 um (more than two cells), or a blocked channel",
                   "**holds** with 4",
                   "counts as within a factor of two between 60 and 300 s"):
        found = " ".join(phrase.split()) in " ".join(note.split())
        differs += 0 if found else 1
        print(f"  \"{phrase}\": {'in the note' if found else 'NOT IN THE NOTE'}")
    print()

    print("The rows of the report:")
    line("what the experiment recorded, at 12 conditions, is the note's table",
         sum(rows[k]["experiment"] == seen[k] for k in keys), 12)
    line("how each run reads, by its figures, is what the report's last column says",
         sum(reading(rows[k]) == rows[k]["reads_as"] for k in keys), 12)
    line("a run marked blocked ends with no flow and no opening, and no other run does",
         sum(blocked(rows[k]) == (rows[k]["flow_end"] < 1.0 and rows[k]["opening"] == 0.0) for k in keys), 12)
    line("the gel read over the stretch and after it is not less than over the stretch alone",
         sum(rows[k]["g"] >= rows[k]["g_stretch"] for k in keys), 12)
    print()

    gels = [k for k in keys if seen[k] == "Gel"]
    others = [k for k in keys if seen[k] != "Gel"]

    def counts(which, mark):
        return (sum(thick(rows[k], rows[k][which], mark) for k in gels),
                sum(not thick(rows[k], rows[k][which], mark) for k in others))

    a, b = counts("g", MARK_UM)
    verdict = ("AGREES" if a >= 3 and b >= 7 else "AGREES IN PART" if a >= 2 and b >= 5 else "DOES NOT AGREE")
    print("Question 1, which decides. Where did a three-dimensional gel form?")
    t = find(report, r"the experiment has a gel at (\d+) conditions; the model has a thick gel or a blocked channel at (\d+) of those")
    line(f"gel in the experiment at {len(gels)} conditions; thick gel or blocked in the model at", a, int(t[1]))
    t = find(report, r"the experiment has a film or a mat at (\d+) conditions; the model has no gel or a thin one at (\d+) of those")
    line(f"film or mat in the experiment at {len(others)} conditions; no gel or a thin one in the model at", b, int(t[1]))
    t = find(report, r"agrees in part\): ([A-Z ]+)\n")
    line("by the marks", verdict, t[0])
    t = find(report, r"misses: (\d+) where the model has a thick gel .*?, (\d+) where the experiment has a gel")
    line("misses where the model gels too easily", len(others) - b, int(t[0]))
    line("misses where the model gels too hard", len(gels) - a, int(t[1]))
    t = find(report, r"over the release stretch alone: (\d+) of \d+ and (\d+) of \d+; with 5.0 um in place of 2.0 um: (\d+) of \d+ and (\d+) of")
    line("the two counts with the gel read over the release stretch alone", counts("g_stretch", MARK_UM), (int(t[0]), int(t[1])))
    line("the two counts with 5 um in place of 2 um", counts("g", MARK_ALSO_UM), (int(t[2]), int(t[3])))
    edge = [k for k in keys if not blocked(rows[k]) and abs(rows[k]["g"] - MARK_UM) <= CELL_UM + 1e-9]
    t = find(report, r"so that the grid could decide how they are read: (\d+)")
    line("open runs within one cell of the 2 um mark", len(edge), int(t[0]))
    shut = [k for k in keys if blocked(rows[k])]
    print(f"  blocked runs whose gel in the window is above the 2 um mark as well: {sum(rows[k]['g'] > MARK_UM for k in shut)} of {len(shut)}"
          f" (the thinnest {min(rows[k]['g'] for k in shut):g} um), so question 1 does not hang on whether a run was blocked")
    print("  the misses, one by one:")
    print()
    print("| Wall shear rate, 1/s | Release, nmol/um^2/s | Experiment | Model |")
    print("|---|---|---|---|")
    for k in others:
        if thick(rows[k], rows[k]["g"], MARK_UM):
            r = rows[k]
            print(f"| {k[0]:g} | {k[1]} | {seen[k]} | "
                  + (f"blocked at {r['blocked_s']} s, with {r['g']:g} um of gel in the window" if blocked(r) else
                     f"a gel {r['g']:g} um thick; flow at the end {r['flow_end']}% of the start") + " |")
    print()

    top = "1e-11"
    exp_blocked = {10.0: True, 25.0: True, 50.0: True, 100.0: False}    # section 2: "at all wall shear rates except 100 s-1"
    hits = sum(blocked(rows[(s, top)]) == exp_blocked[s] for s in SHEARS)
    print("Question 2. Was the channel blocked at the highest release?")
    t = find(report, r"the same at (\d+) of 4: ([A-Z ]+)\n")
    line("the same as the experiment at", hits, int(t[0]))
    line("by the marks", "HOLDS" if hits == 4 else "HOLDS IN PART" if hits == 3 else "DOES NOT HOLD", t[1])
    t25 = rows[(25.0, top)]["blocked_s"]
    t = find(report, r"the model blocked at ([\d.]+) s \((within|not within) a factor of two\)")
    line("at 25 1/s the model blocked at (s)", t25, float(t[0]))
    line("that is between 60 and 300 s", "within" if TIME_LO <= t25 <= TIME_HI else "not within", t[1])
    print(f"    the paper's 2 to 3 minutes are {120 / t25:.0f} to {180 / t25:.0f} times the model's {t25} s")
    lower = [k for k in keys if k[1] != top and blocked(rows[k])]
    t = find(report, r"the model was blocked at (\d+) of 8 conditions")
    line("blocked in the model at the two lower releases, where the paper reports none", len(lower), int(t[0]))
    for k in lower:
        print(f"    shear {k[0]:g} 1/s, release {k[1]}: blocked at {rows[k]['blocked_s']} s (the experiment: a {seen[k].lower()})")
    print("  where each blocked run was blocked, in um from the start of the release stretch")
    print("  (thrombin enters from 0 to 250; question 1 reads 0 to 500; the computed channel ends at 750):")
    for k in shut:
        at = rows[k]["opening_at"]
        where = "in the release stretch" if at <= 250 else "in the window after it" if at <= 500 else \
                "past the window" if at < 745 else "in the last cells of the computed channel"
        print(f"    shear {k[0]:g} 1/s, release {k[1]}: at {at:g} um, {where}")
    print()

    up = [((s, RELEASES[j]), (s, RELEASES[j + 1])) for s in SHEARS for j in range(2)]
    down = [((SHEARS[i], f), (SHEARS[i + 1], f)) for f in RELEASES for i in range(3)]
    ok_up = sum(amount(rows[q]) >= amount(rows[p]) for p, q in up)
    ok_down = sum(amount(rows[q]) <= amount(rows[p]) for p, q in down)
    print("Question 3. The trend")
    t = find(report, r"not less gel with more thrombin at one shear rate: (\d+) of 8")
    line("not less gel with more thrombin, of 8 pairs", ok_up, int(t[0]))
    t = find(report, r"not more gel with more flow at one release: (\d+) of 9")
    line("not more gel with more flow, of 9 pairs", ok_down, int(t[0]))
    t = find(report, r"together (\d+) of 17")
    line("together, of 17", ok_up + ok_down, int(t[0]))
    print()

    t = find(report, r"shear 10.0: ([\d.]+)   shear 25.0: ([\d.]+)   shear 50.0: ([\d.]+)   shear 100.0: ([\d.]+)")
    thr = [float(x) for x in t]
    lo, hi = min(thr), max(thr)
    t = find(report, r"ratios paper to model at the two ends: ([\d.]+) and ([\d.]+); within a factor of two: (\w+)")
    print("The transport alone (thrombin with no gel, lowest release)")
    line("ratios of the paper's 25 and 45 nM to the model's smallest and largest", (round(25 / lo, 2), round(45 / hi, 2)), (float(t[0]), float(t[1])))
    line("both within a factor of two", "yes" if 0.5 <= 25 / lo <= 2 and 0.5 <= 45 / hi <= 2 else "NO", t[2])
    print()

    if len(sys.argv) > 3 and sys.argv[3] == "counts":
        print(f"lines that differ from what the script printed: {differs}")
        return 1 if differs else 0

    print("What the writer expected (section 7 of the note) beside what the run gave")
    expected = {k: True for k in keys}                      # True: a thick gel or a blocked channel was expected
    for s in (50.0, 100.0):
        expected[(s, "1e-13")] = None                       # the note names 10 and 25 1/s "at least"; these two were left open
    wrong = [k for k in keys if expected[k] is not None and expected[k] != thick(rows[k], rows[k]["g"], MARK_UM)]
    print("  expected: a gel at the lowest release at 10 and 25 1/s at least, and thick gels or blocked channels at the")
    print("  two higher releases at every shear rate; in counts, 4 of the 4 gels and about 2 of the 8 others")
    print(f"  the run: {a} of the 4 gels and {b} of the 8 others")
    print(f"  conditions where the expectation was wrong: {len(wrong)}"
          + "".join(f" (shear {k[0]:g} 1/s, release {k[1]}: a gel was expected, the run has {reading(rows[k])})" for k in wrong))
    print()

    print("The twelve conditions, experiment / model:")
    print()
    print("| Wall shear rate, 1/s | Release 1e-13 | Release 1e-12 | Release 1e-11 |")
    print("|---|---|---|---|")
    for s in SHEARS:
        cells = []
        for f in RELEASES:
            r = rows[(s, f)]
            m = (f"blocked at {r['blocked_s']} s" if blocked(r) else f"gel {r['g']:g} um, open" if r["g"] > 0 else "no gel")
            ok = thick(r, r["g"], MARK_UM) == (seen[(s, f)] == "Gel")
            cells.append(f"{seen[(s, f)]} / {m}{'' if ok else ' **(miss)**'}")
        print(f"| {s:g} | " + " | ".join(cells) + " |")
    print()

    print("Part B. Read after the run, and no part of the rule: the same table one release lower")
    print()
    print("The lowest release at which each has a three-dimensional gel (the model: a thick gel or a blocked channel):")
    print()
    print("| Wall shear rate, 1/s | Experiment | Model |")
    print("|---|---|---|")
    for s in SHEARS:
        e = next((f for f in RELEASES if seen[(s, f)] == "Gel"), None)
        m = next((f for f in RELEASES if thick(rows[(s, f)], rows[(s, f)]["g"], MARK_UM)), None)
        e_text = e if e else "none up to 1e-11"
        m_text = (m + " or lower" if m == RELEASES[0] else m) if m else "none up to 1e-11"
        print(f"| {s:g} | {e_text} | {m_text} |")
    print()
    print("The model's figures at one release, set beside the experiment at ten times that release")
    print("(which is what the model gives there if it forms fibrin ten times more slowly; see the note):")
    print()
    print("| Wall shear rate, 1/s | 1e-12: experiment / model at 1e-13 | 1e-11: experiment / model at 1e-12 |")
    print("|---|---|---|")
    shifted_gels = shifted_others = n_gels = n_others = 0
    shifted_block = 0
    for s in SHEARS:
        cells = []
        for j in (1, 2):
            e = seen[(s, RELEASES[j])]
            r = rows[(s, RELEASES[j - 1])]
            is_thick = thick(r, r["g"], MARK_UM)
            m = (f"blocked at {r['blocked_s']} s" if blocked(r) else f"gel {r['g']:g} um, open" if r["g"] > 0 else "no gel")
            ok = is_thick == (e == "Gel")
            if e == "Gel":
                n_gels += 1
                shifted_gels += ok
            else:
                n_others += 1
                shifted_others += ok
            if j == 2:
                shifted_block += blocked(r) == exp_blocked[s]
            cells.append(f"{e} / {m}{'' if ok else ' **(miss)**'}")
        print(f"| {s:g} | " + " | ".join(cells) + " |")
    print()
    now_gels = sum(thick(rows[k], rows[k]["g"], MARK_UM) for k in gels if k[1] != "1e-13")
    now_others = sum(not thick(rows[k], rows[k]["g"], MARK_UM) for k in others if k[1] != "1e-13")
    print(f"  at these 8 conditions, read one release lower: {shifted_gels} of the {n_gels} gels and {shifted_others} of the {n_others} others")
    print(f"  at the same 8 conditions as run: {now_gels} of the {n_gels} gels and {now_others} of the {n_others} others")
    print(f"  blocked or open at the highest release as in the experiment, read one release lower: {shifted_block} of 4")
    t25s = rows[(25.0, '1e-12')]["blocked_s"]
    print(f"  at 25 1/s, read one release lower, the model is blocked at {t25s} s; the paper's 2 to 3 minutes are"
          f" {120 / t25s:.1f} to {180 / t25s:.1f} times that")
    print("  the four conditions at the lowest release are not covered: the model was not run at 1e-14")
    print()
    print(f"lines of Part A that differ from what the script printed: {differs}")
    return 1 if differs else 0


if __name__ == "__main__":
    sys.exit(main())
