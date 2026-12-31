# The printed report of a run of scripts/rule_in_layout.jl beside the forecast printed in the layout
# of the report (forecast/forecast_*.txt), number by number.
#
#   python3 -I -B report_beside_forecast.py <report of the run> <forecast report> <layouts_julia.txt>
#
# Written on 30 December 2026 after the two runs had printed, when their reports were at hand and
# their tables of cases were not yet. It is a first reading and not the check. The check is
# check_runs.py, written before the runs: it works from the counts of cells. Here every number has
# one decimal, so a difference of 0.5 as printed can be anything between 0.4 and 0.6. A number is
# called "held" only if it would hold whatever the rounding hid, "missed" only if it would miss
# whatever the rounding hid, and "open" otherwise.
#
# What each number is allowed (refs/layout_prediction.md):
#   exact   Part 1 and the rule, line for line as in layouts_julia.txt; in Parts 3 and 4 the TF length,
#           the threshold, the expected share, the vessels blocked and the areas beyond 80 um and
#           120 um of an open vessel
#   0.5     the necrotic and the hypoxic share of the tissue and what clotting adds: each layout, each
#           case, and the mean, the lowest and the highest of the layouts
#   1.0     the shares within a distance class, the layouts taken together
#   2.5     where the tissue killed by clotting lay, in the rows the forecast judges
# One group has two readings. The shares within a distance class LAYOUT BY LAYOUT (the six right-hand
# columns of the table of Part 2) are no items of check_runs.py. The sentence over the tables of
# sections 3 and 4 gives them 0.5; item 1 of section 6 gives a share within a distance class 1.0.
# Both are counted.
import re
import sys

NUM = re.compile(r"\d+\.\d+|\d+")
EXACT = "exact"


def lines_of(path):
    with open(path, encoding="utf-8") as io:
        ls = io.read().split("\n")
    while ls and not ls[-1].strip():
        ls.pop()
    return ls


def from_to(ls, start, stop):
    a = next(i for i, l in enumerate(ls) if l.startswith(start))
    b = next((i for i in range(a + 1, len(ls)) if ls[i].startswith(stop)), len(ls))
    return ls[a:b]


def tenths(x):
    return int(round(10 * float(x)))


class Tally:
    def __init__(self):
        self.groups = {}
        self.order = []

    def add(self, group, allowed, run, fore, where):
        "allowed: EXACT, or tenths of a point; a tuple of two for the group with two readings."
        if group not in self.groups:
            self.groups[group] = {"allowed": allowed, "n": 0, "worst": (-1, "", "", ""), "diffs": []}
            self.order.append(group)
        g = self.groups[group]
        d = abs(tenths(run) - tenths(fore))
        g["n"] += 1
        g["diffs"].append(d)
        if d > g["worst"][0]:
            g["worst"] = (d, where, run, fore)

    @staticmethod
    def verdict(diffs, allowed):
        "How many are held, open and missed at a tolerance of `allowed` tenths (see the head of the file)."
        if allowed == EXACT:
            return sum(d == 0 for d in diffs), 0, sum(d != 0 for d in diffs)
        return sum(d < allowed for d in diffs), sum(d == allowed for d in diffs), sum(d > allowed for d in diffs)


if __name__ == "__main__":
    run, fore, ref = lines_of(sys.argv[1]), lines_of(sys.argv[2]), lines_of(sys.argv[3])
    bad = []

    # the heading, Part 1 and the rule: line for line
    first = next(i for i, l in enumerate(run) if l.startswith("Part 1."))
    head_run = [l for l in run[:first] if l.strip()]
    head_ref = [l for l in ref[:next(i for i, l in enumerate(ref) if l.startswith("Part 1."))] if l.strip() and not l.startswith("(running on")]
    extra = [l for l in head_run if l not in head_ref]
    print("the heading: %d lines, %d of them as layouts_julia.txt has them" % (len(head_run), len(head_run) - len(extra)))
    for l in extra:
        print("    only in the run: " + l)
        if not l.startswith("oxygen: values measured in a rat carcinoma"):
            bad.append("a heading line that layouts_julia.txt does not have")
    part1 = [l for l in from_to(run, "Part 1.", "Part 2.") if l.strip()]
    ref1 = [l for l in ref[next(i for i, l in enumerate(ref) if l.startswith("Part 1.")):] if l.strip() and not l.startswith("layouts only")]
    rule = [l for l in part1 if l not in ref1]
    lost = [l for l in ref1 if l not in part1]
    print("Part 1: %d lines, %d of them word for word in layouts_julia.txt, of whose %d lines %d are not in the run"
          % (len(part1), len(part1) - len(rule), len(ref1), len(lost)))
    if lost or part1[:len(ref1)] != ref1:
        bad.append("Part 1 is not that of layouts_julia.txt")
    want = ["the rule (Step 2 surface model, channel 20.0 um tall): coagulation starts below", "  TF length 100  um: 19.4 1/s", "  TF length 200  um: 37.0 1/s",
            "  TF length 400  um: 71.7 1/s", "  TF length 800  um: 140.1 1/s", "PASS  the threshold is found at every TF length and rises with it"]
    print("the rule: %s" % ("the four thresholds of the prediction, 19.4, 37.0, 71.7 and 140.1 1/s" if rule == want else "NOT as expected"))
    if rule != want:
        bad.append("the lines of the rule")

    # Parts 2 to 4 beside the forecast
    body = from_to(run, "Part 2.", "PASS  every oxygen solve converged")
    while body and not body[-1].strip():
        body.pop()
    sentence = [l for l in body if l.startswith("with every vessel open,")]
    body = [l for l in body if not l.startswith("with every vessel open,")]
    print("Parts 2 to 4: %d lines beside the %d of the forecast, and one sentence the forecast file does not print" % (len(body), len(fore)))
    assert len(sentence) == 1 and len(body) == len(fore)

    T = Tally()
    skeleton = lambda l: NUM.sub("#", " ".join(l.split()))
    section, judged = "", {}
    for n, (r, f) in enumerate(zip(body, fore)):
        if skeleton(r) != skeleton(f):
            bad.append("line %d of Parts 2 to 4 reads differently" % (n + 1))
            continue
        a, b = NUM.findall(r), NUM.findall(f)
        for start, name in (("Part 2.", "open"), ("Part 3.", "rule"), ("layout by layout: vessels blocked", "blocked"),
                            ("layout by layout: tissue necrotic", "necrotic"), ("Part 4.", "where")):
            if r.startswith(start):
                section = name
        w = r.split()
        if not a or not w:
            continue
        if section == "open" and w[0].isdigit() and len(a) == 9:
            T.add("every vessel open: tissue necrotic and hypoxic, each layout", 5, a[1], b[1], "layout %s, necrotic" % a[0])
            T.add("every vessel open: tissue necrotic and hypoxic, each layout", 5, a[2], b[2], "layout %s, hypoxic" % a[0])
            for j, name in enumerate(("necrotic within 80 um", "necrotic 80 to 120 um", "necrotic beyond 120 um",
                                      "hypoxic within 80 um", "hypoxic 80 to 120 um", "hypoxic beyond 120 um")):
                T.add("every vessel open: shares within a distance class, layout by layout", (5, 10), a[3 + j], b[3 + j], "layout %s, %s" % (a[0], name))
        elif section == "open" and w[0] == "all":
            said = NUM.findall(sentence[0])
            if said[1] != "0.7" or said[3:] != ["0.7", "7.0"] or (said[0], said[2]) != (a[0], a[3]):
                bad.append("the sentence on every vessel open does not give the means of the row above it")
            for j, name in enumerate(("necrotic, mean", "necrotic, lowest", "necrotic, highest", "hypoxic, mean", "hypoxic, lowest", "hypoxic, highest")):
                T.add("every vessel open: mean, lowest and highest of the layouts", 5, a[j], b[j], name)
        elif section == "open" and r.strip().startswith("the layouts taken together"):
            for j in range(6):
                T.add("every vessel open: shares within a distance class, the layouts taken together", 10, a[j], b[j], "column %d" % (j + 1))
        elif section == "rule" and w[0].isdigit() and len(a) == 15:
            for j in range(6):
                T.add("exact: TF length, threshold, expected share and vessels blocked", EXACT, a[j], b[j], "TF %s" % a[0])
            for j, name in ((6, "necrotic, mean"), (7, "necrotic, lowest"), (8, "necrotic, highest"), (9, "added, mean"), (10, "added, lowest"),
                            (11, "added, highest"), (12, "hypoxic, mean"), (13, "hypoxic, lowest"), (14, "hypoxic, highest")):
                T.add("the rule applied: necrotic, added and hypoxic; mean, lowest and highest", 5, a[j], b[j], "TF %s, %s" % (a[0], name))
            judged[a[0]] = tenths(b[9]) >= 5                    # check_runs.py judges a row of the last table from 0.5% added
        elif section == "rule" and r.strip().startswith("(with every vessel open"):
            for j in range(len(a)):
                T.add("every vessel open: mean, lowest and highest of the layouts", 5, a[j], b[j], "under Part 3")
        elif section == "blocked" and w[0].isdigit() and len(a) == 10:
            for j in range(1, 10):
                T.add("exact: vessels blocked, each layout and TF length", EXACT, a[j], b[j], "layout %s" % a[0])
        elif section == "necrotic" and w[0].isdigit() and len(a) == 11:
            for j in range(1, 11):
                T.add("tissue necrotic, each layout and each case", 5, a[j], b[j], "layout %s, column %d" % (a[0], j))
        elif section == "where" and w[0] == "none":
            for j in range(len(a)):
                T.add("exact: areas beyond 80 um and 120 um of an open vessel", EXACT, a[j], b[j], "every vessel open")
        elif section == "where" and w[0].isdigit() and len(a) == 11:
            for j in range(8):
                T.add("exact: areas beyond 80 um and 120 um of an open vessel", EXACT, a[j], b[j], "TF %s" % a[0])
            for j in range(8, 11):
                T.add("where the tissue killed by clotting lay" + ("" if judged[a[0]] else ", a row that is not judged"),
                      25 if judged[a[0]] else None, a[j], b[j], "TF %s, column %d" % (a[0], j - 7))
        elif a != b:
            bad.append("line %d of Parts 2 to 4 has other numbers than the forecast and belongs to no group" % (n + 1))

    print("")
    total = held = opened = missed = 0
    for name in T.order:
        g = T.groups[name]
        d, where, x, y = g["worst"]
        total += g["n"]
        tail = "largest difference as printed %.1f (%s: %s against %s)" % (d / 10.0, where, x, y)
        if g["allowed"] is None:
            print("%-82s %4d numbers; %s; not judged" % (name, g["n"], tail))
            continue
        if isinstance(g["allowed"], tuple):
            print("%-82s %4d numbers; %s" % (name, g["n"], tail))
            for allowed, by in zip(g["allowed"], ("the sentence over the tables", "item 1 of section 6")):
                h, o, m = T.verdict(g["diffs"], allowed)
                print("        allowed %.1f by %s: %d held, %d open, %d missed" % (allowed / 10.0, by, h, o, m))
            continue
        h, o, m = T.verdict(g["diffs"], g["allowed"])
        held, opened, missed = held + h, opened + o, missed + m
        print("%-82s %4d numbers; %s; %s: %d held, %d open, %d missed"
              % (name, g["n"], tail, "exact" if g["allowed"] == EXACT else "allowed %.1f" % (g["allowed"] / 10.0), h, o, m))
    print("")
    print("%d numbers read. Of those with one reading: %d held, %d open, %d missed." % (total, held, opened, missed))
    for text in bad:
        print("  NOT AS EXPECTED: " + text)
    sys.exit(0 if not (bad or missed or opened) else 1)
