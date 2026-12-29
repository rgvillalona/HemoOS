"""
The run with `slower=10` set beside the first run, by section 4 of refs/fibrin_slower_prediction.md.

    python3 -I -B refs/fibrin_experiment_working/check_slower_run.py FIRST SLOWER [EXPECTED]

FIRST is the saved report of the first run (runs/fibrin_experiment.txt), SLOWER the report of the
run with slower=10, EXPECTED the report written before that run (slower10_expected.txt). It reads
the twelve rows of each and says, in the order of the note:

  1. whether the eight rows at the two higher releases are the first run's rows one release lower;
  2. whether the three rows that cannot have a gel have none;
  3. whether thrombin alone is as in the first run;
  4. how the one open row reads;
  5. where the report differs from the expected one, if that is given.

The counts of the three questions are recounted by check_fibrin_run.py (third argument `counts`).
This file takes its reading of a report's rows from that one and shares no code with the Julia script.
"""
import importlib.util
import math
import os
import sys

spec = importlib.util.spec_from_file_location("tally", os.path.join(os.path.dirname(os.path.abspath(__file__)), "check_fibrin_run.py"))
tally = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tally)

SHEARS = tally.SHEARS
RELEASES = tally.RELEASES
# the figures of a row, and one step of the last printed digit of each (for the place of the opening: one cell along, 5 um)
FIGURES = [("first_gel", "first gel, s", 0.1), ("g_stretch", "gel on the stretch, um", 1.0), ("g", "gel on the stretch and after, um", 1.0),
           ("opposite", "gel on the opposite wall, um", 1.0), ("blocked_s", "flow blocked, s", 0.1), ("flow_end", "flow at the end, %", 0.1),
           ("opening", "narrowest opening, um", 1.0), ("opening_at", "place of the narrowest opening, um", 5.0)]


def value(r, name):
    return r.get(name, math.nan)


def differences(a, b):
    """[(label, a, b, within one step)] for the figures of two rows that are not the same."""
    out = []
    for name, label, step in FIGURES:
        x, y = value(a, name), value(b, name)
        if math.isnan(x) and math.isnan(y):
            continue
        if math.isnan(x) or math.isnan(y) or x != y:
            near = not (math.isnan(x) or math.isnan(y)) and abs(x - y) <= step + 1e-9
            out.append((label, x, y, near))
    return out


def show(x):
    return "-" if math.isnan(x) else f"{x:g}"


def cell(r):
    return f"blocked at {r['blocked_s']} s" if tally.blocked(r) else f"gel {r['g']:g} um, open" if r["g"] > 0 else "no gel"


def main():
    first_text = open(sys.argv[1]).read()
    slow_text = open(sys.argv[2]).read()
    first = tally.report_rows(first_text)
    slow = tally.report_rows(slow_text)
    bad = 0
    print("The run with slower=10 beside the first run")
    print()

    print("1. Eight rows that must be the first run's rows one release lower")
    print()
    print("| Wall shear rate, 1/s | Release | First run's row at | Reads as | Its figures against that row |")
    print("|---|---|---|---|---|")
    same = near = 0
    for s in SHEARS:
        for j in (1, 2):
            a, b = first[(s, RELEASES[j - 1])], slow[(s, RELEASES[j])]
            d = differences(a, b)
            reads = a["reads_as"] == b["reads_as"]
            same += reads and not d
            near += reads and all(x[3] for x in d)
            what = "the same, all of them" if not d else "; ".join(
                f"{lab}: {show(x)} then, {show(y)} now" + ("" if ok else " (MORE THAN ONE STEP)") for lab, x, y, ok in d)
            print(f"| {s:g} | {RELEASES[j]} | {RELEASES[j - 1]} | {b['reads_as']}" + ("" if reads else f" (THEN: {a['reads_as']})") + f" | {what} |")
    print()
    print(f"  rows with the same reading and every printed figure the same: {same} of 8")
    print(f"  rows with the same reading and every figure the same or one step of its last printed digit away: {near} of 8")
    identity = "HOLDS, as printed" if same == 8 else "HOLDS, to the last printed digit" if near == 8 else "FAILS"
    print(f"  a tenth of the rate is a tenth of the release, in the experiment's channel: {identity}")
    bad += near != 8
    print()

    print("2. Three rows that cannot have a gel: the lowest release at 25, 50 and 100 1/s")
    three = [(s, RELEASES[0]) for s in SHEARS[1:]]
    none = sum(slow[k]["reads_as"] == "no gel" and slow[k]["g"] == 0 and not tally.blocked(slow[k]) for k in three)
    print(f"  no gel at: {none} of 3" + ("" if none == 3 else "   THE ARGUMENT OR THE SCRIPT IS WRONG"))
    for k in three:
        if slow[k]["reads_as"] != "no gel":
            print(f"    shear {k[0]:g} 1/s: {cell(slow[k])}")
    bad += none != 3
    print()

    pat = r"shear 10.0: ([\d.]+)   shear 25.0: ([\d.]+)   shear 50.0: ([\d.]+)   shear 100.0: ([\d.]+)"
    t1, t2 = tally.find(first_text, pat), tally.find(slow_text, pat)
    print("3. Thrombin alone, which no rate of fibrin formation touches")
    print(f"  the four figures at the lowest release, nM: {', '.join(t2)}; in the first run: {', '.join(t1)}; "
          + ("the same" if t1 == t2 else "NOT THE SAME"))
    bad += t1 != t2
    print()

    k = (SHEARS[0], RELEASES[0])
    r = slow[k]
    print("4. The one open row: 10 1/s at the lowest release")
    print(f"  reads as: {r['reads_as']}   (gel on the stretch and after {r['g']:g} um; flow at the end {r['flow_end']}% of the start)")
    print(f"  the writer expected no gel: {'so it is' if r['reads_as'] == 'no gel' else 'IT IS NOT SO'}")
    print(f"  for question 1 it counts as {'no gel or a thin one, as the experiment has a film there' if not tally.thick(r, r['g'], tally.MARK_UM) else 'a thick gel, where the experiment has a film: a miss'}")
    print()

    if len(sys.argv) > 3:
        want = open(sys.argv[3]).read().splitlines()
        got = slow_text.splitlines()
        diff = [i for i in range(max(len(want), len(got))) if (want[i] if i < len(want) else None) != (got[i] if i < len(got) else None)]
        print("5. Against the report written before the run")
        print(f"  lines that differ: {len(diff)} of {max(len(want), len(got))}" + ("   (the report is the expected one, line for line)" if not diff else ""))
        for i in diff:
            print(f"    line {i + 1} expected: {want[i] if i < len(want) else '(none)'}")
            print(f"    line {i + 1} the run:  {got[i] if i < len(got) else '(none)'}")
        print()

    seen = {k: slow[k]["experiment"] for k in slow}
    print("The twelve conditions, experiment / model with fibrin forming ten times more slowly:")
    print()
    print("| Wall shear rate, 1/s | Release 1e-13 | Release 1e-12 | Release 1e-11 |")
    print("|---|---|---|---|")
    for s in SHEARS:
        cells = []
        for f in RELEASES:
            q = slow[(s, f)]
            ok = tally.thick(q, q["g"], tally.MARK_UM) == (seen[(s, f)] == "Gel")
            cells.append(f"{seen[(s, f)]} / {cell(q)}{'' if ok else ' **(miss)**'}")
        print(f"| {s:g} | " + " | ".join(cells) + " |")
    print()
    print("By section 4 of the note: " + ("points 1 to 3 hold, and the run may be read." if not bad else
                                          "A POINT THAT HAD TO HOLD DOES NOT. Nothing more is read from this run until the cause is known."))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
