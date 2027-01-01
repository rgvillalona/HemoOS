"""Scores the clotting rule against the conditions read from two papers, by the rules of
refs/rule_experiments_prediction.md. Written and committed before either paper was read.

    python3 -I -B refs/rule_experiments_working/score.py conditions.csv [points.csv]
    python3 -I -B refs/rule_experiments_working/score.py selftest

conditions.csv has one row per condition, with this header:
    part,fluid,surface,L_um,shear_per_s,tf_per_um2,sign,outcome,runs,channel,seen_before,where
  part         A (Shen et al. 2008) or B (Onasoga-Jarvis et al. 2014)
  fluid        npp (normal pooled plasma), or any other name
  surface      patch in part A; "bead spot" or planar in part B
  tf_per_um2   the TF content; part B only
  sign         initiation in part A; thrombin or fibrin in part B
  outcome      started, did not start, mixed, not readable
  runs         how many runs initiated, of how many, if the paper gives it; printed, not used
  channel      the channel or capillary; printed, not used
  seen_before  yes if section 3 of the note already gives the outcome
points.csv has one row per threshold that the authors state as a number (part A):
    fluid,L_um,shear_per_s,where

Standard library only. The selftest uses made-up conditions and says so on every line.
"""
import csv, math, sys

RULE = 0.14                                               # 1/s per um: the abstract's rule, channel 100 um or more across
B_GRID = [round(-1 + 0.01 * i, 2) for i in range(501)]    # powers of the length: -1 to 4
Q_GRID = [round(-1 + 0.01 * i, 2) for i in range(701)]    # powers of the TF content: -1 to 6
CLEAR = ("started", "did not start")


def rule_starts(L, g):
    return g < RULE * L


def built_in(r):
    return r["part"] == "A" and r["fluid"] == "npp" and r["L"] == 200 and (r["g"] <= 5 or r["g"] >= 40)


def read_rows(path):
    rows = []
    for d in csv.DictReader(open(path, newline="")):
        r = {k: (v or "").strip() for k, v in d.items()}
        r["L"], r["g"] = float(r["L_um"]), float(r["shear_per_s"])
        r["r"] = float(r["tf_per_um2"]) if r.get("tf_per_um2") else None
        assert r["part"] in ("A", "B") and r["outcome"] in CLEAR + ("mixed", "not readable"), r
        assert r["part"] == "A" or (r["r"] is not None and r["sign"] in ("thrombin", "fibrin")), r
        rows.append(r)
    return rows


def separates(st, no, b, q):
    """Does one line of power b (and power q of the TF content) have every started condition below it and every other on or above it?"""
    f = lambda r: math.log(r["g"]) - b * math.log(r["L"]) - (q * math.log(r["r"]) if q else 0.0)
    return not st or not no or max(map(f, st)) < min(map(f, no))


def split(rows):
    return [r for r in rows if r["outcome"] == "started"], [r for r in rows if r["outcome"] == "did not start"]


def span(ok, grid):
    """(lowest allowed, highest allowed, bounded below, bounded above), or None if nothing on the grid is allowed."""
    vals = [v for v, o in zip(grid, ok) if o]
    return (vals[0], vals[-1], not ok[0], not ok[-1]) if vals else None


def power_range(rows, q=0.0):
    st, no = split(rows)
    ok = [separates(st, no, b, q) for b in B_GRID]
    return span(ok, B_GRID), ok


def tf_range(rows, b=None):
    """The powers q of the TF content that separate the outcomes: with the power b of the size fixed, or with any b of the grid."""
    st, no = split(rows)
    ok = [separates(st, no, b, q) if b is not None else any(separates(st, no, bb, q) for bb in B_GRID) for q in Q_GRID]
    return span(ok, Q_GRID), ok


def inside(sp, ok, grid, value):
    return sp is not None and ok[grid.index(value)]


def status(sp, ok, grid, value):
    """holds, fails or not measured, as the note defines them for A3, for B2 at one TF content, and for B3."""
    if not inside(sp, ok, grid, value):
        return "fails"
    return "holds" if (sp[2] and sp[3]) else "not measured"


def show(sp):
    if sp is None:
        return "no power on the grid separates the outcomes"
    return (f"{sp[0]:.2f}" if sp[2] else "not bounded below") + " to " + (f"{sp[1]:.2f}" if sp[3] else "not bounded above")


def io(flag):
    return "inside" if flag else "outside"


def part_a(rows, points, fluid, say):
    rows = [r for r in rows if r["part"] == "A" and r["fluid"] == fluid]
    clear = [r for r in rows if r["outcome"] in CLEAR]
    say(f"Part A, {fluid}: {len(rows)} conditions, {len(clear)} with a clear outcome, "
        f"{sum(r['outcome'] == 'mixed' for r in rows)} mixed, {sum(r['outcome'] == 'not readable' for r in rows)} not readable")
    right_call = lambda r: rule_starts(r["L"], r["g"]) == (r["outcome"] == "started")
    for r in rows:
        call = "starts" if rule_starts(r["L"], r["g"]) else "does not start"
        verdict = "" if r["outcome"] not in CLEAR else ("right" if right_call(r) else "WRONG")
        tags = ", ".join(t for t, c in (("built in", built_in(r)), ("seen before", r.get("seen_before") == "yes")) if c)
        say(f"  {r['L']:6g} um  {r['g']:7g} 1/s  experiment: {r['outcome']:14} {r.get('runs', ''):8} rule (0.14 L = {RULE * r['L']:6.1f}): {call:14}  "
            f"{verdict:6} {tags}  [{r.get('channel', '')}; {r.get('where', '')}]")
    counts = {}
    for label, pick in (("not built in", lambda r: not built_in(r)),
                        ("not built in and not seen before", lambda r: not built_in(r) and r.get("seen_before") != "yes"),
                        ("patch lengths other than 200 um", lambda r: r["L"] != 200),
                        ("built in", built_in)):
        sel = [r for r in clear if pick(r)]
        high = sum(1 for r in sel if rule_starts(r["L"], r["g"]) and r["outcome"] == "did not start")
        low = sum(1 for r in sel if not rule_starts(r["L"], r["g"]) and r["outcome"] == "started")
        counts[label] = (sum(map(right_call, sel)), len(sel))
        say(f"A1, {label}: {counts[label][0]} of {len(sel)} clear calls right; the rule starts clotting where the experiment had none: {high}; the reverse: {low}")
    pts = {(r["L"], r["g"]): "mixed condition" for r in rows if r["outcome"] == "mixed"}
    for p in points:
        if p["fluid"].strip() == fluid:
            key = (float(p["L_um"]), float(p["shear_per_s"]))
            pts[key] = "stated by the authors" + (" and mixed" if key in pts else "")
    grades = []
    for (L, g), kind in sorted(pts.items()):
        f = RULE * L / g
        grade = "on the line" if 1 / 1.25 <= f <= 1.25 else "near the line" if 0.5 <= f <= 2 else "off the line"
        fitted = fluid == "npp" and L == 200
        if not fitted:
            grades.append(grade)
        say(f"A2, threshold point {L:g} um, {g:g} 1/s ({kind}): the rule's threshold is {f:.2f} times the point's: {grade}"
            + ("; the fitted point, not counted" if fitted else ""))
    if pts and min(pts)[0] != max(pts)[0]:
        (L1, g1), (L2, g2) = min(pts), max(pts)
        say(f"    the power through the threshold points of the shortest and of the longest patch ({L1:g} and {L2:g} um): {math.log(g2 / g1) / math.log(L2 / L1):.2f}")
    sp, ok = power_range(clear)
    a3 = status(sp, ok, B_GRID, 1.0)
    say(f"A3, the powers that the clear outcomes allow: {show(sp)}; 1 (the rule) is {io(inside(sp, ok, B_GRID, 1.0))}, "
        f"0.95 (the model) is {io(inside(sp, ok, B_GRID, 0.95))}: A3 {a3}")
    n, m = counts["not built in"]
    if m < 4:
        mark = "too few conditions to mark"
    elif n == m and all(g == "on the line" for g in grades) and a3 != "fails":
        mark = "agrees"
    elif 4 * n >= 3 * m and all(g != "off the line" for g in grades):
        mark = "agrees in part"
    else:
        mark = "does not agree"
    say(f"MARK for part A, {fluid}: {mark}" + ("" if fluid == "npp" else "   (outside the marks: the rule was fitted on plasma without platelets)"))
    return mark


def part_b(rows, sign, say):
    """sign 'first': thrombin where the paper gives it for a condition, fibrin otherwise. Or 'thrombin' or 'fibrin' alone."""
    pool = [r for r in rows if r["part"] == "B" and r["fluid"] == "npp" and r["surface"] in ("bead spot", "planar")]
    by = {}
    for r in pool:
        by.setdefault((r["surface"], r["L"], r["g"], r["r"]), {})[r["sign"]] = r
    def pick(d):
        if sign != "first":
            return d.get(sign)
        t = d.get("thrombin")
        return t if t is not None and t["outcome"] != "not readable" else d.get("fibrin", t)
    use = [r for r in map(pick, by.values()) if r is not None]
    clear = [r for r in use if r["outcome"] in CLEAR]
    spots = [r for r in clear if r["surface"] == "bead spot"]
    say(f"Part B, the sign is {'thrombin where given, fibrin otherwise' if sign == 'first' else sign + ' alone'}: "
        f"{len(use)} conditions, {len(clear)} with a clear outcome, {len(spots)} of them on bead spots")
    for surface in ("bead spot", "planar"):
        sel = [r for r in clear if r["surface"] == surface]
        right = sum(1 for r in sel if rule_starts(r["L"], r["g"]) == (r["outcome"] == "started"))
        above = [r["g"] / (RULE * r["L"]) for r in sel if r["outcome"] == "started" and not rule_starts(r["L"], r["g"])]
        say(f"B0, {surface}, the rule with its own constant: {right} of {len(sel)} clear calls right"
            + (f"; {len(above)} started above 0.14 L, by a factor of up to {max(above):.1f}" if above else ""))
    pairs = breaks = 0
    for i, x in enumerate(spots):
        for y in spots[i + 1:]:
            same = [x["g"] == y["g"], x["L"] == y["L"], x["r"] == y["r"]]
            if sum(same) != 2:
                continue
            key = ("g", "L", "r")[same.index(False)]
            lo, hi = sorted((x, y), key=lambda r: r[key])
            easier, harder = (lo, hi) if key == "g" else (hi, lo)      # lower shear, larger spot, more TF: easier to start
            pairs += 1
            if harder["outcome"] == "started" and easier["outcome"] == "did not start":
                breaks += 1
                say(f"  B1 broken: started at {harder['L']:g} um, {harder['g']:g} 1/s, {harder['r']:g} per um^2 "
                    f"and not at {easier['L']:g} um, {easier['g']:g} 1/s, {easier['r']:g} per um^2")
    b1 = "holds" if breaks == 0 else "nearly holds" if 10 * breaks <= pairs else "fails"
    say(f"B1, the directions: {breaks} of {pairs} pairs break a statement: B1 {b1}")
    per = []
    for tf in sorted({r["r"] for r in spots}):
        sp, ok = power_range([r for r in spots if r["r"] == tf])
        per.append((sp, ok))
        say(f"B2, {tf:g} per um^2: the powers of the size that the clear outcomes allow: {show(sp)}; 1 is {io(inside(sp, ok, B_GRID, 1.0))}")
    if any(not inside(sp, ok, B_GRID, 1.0) for sp, ok in per):
        b2 = "fails"
    else:
        b2 = "holds" if any(sp[2] and sp[3] for sp, ok in per) else "not measured"
    say(f"B2 {b2}")
    sp1, ok1 = tf_range(spots, b=1.0)
    b3 = status(sp1, ok1, Q_GRID, 1.5)
    say(f"B3, the powers of the TF content, with the size to the first power: {show(sp1)}; 3/2 is {io(inside(sp1, ok1, Q_GRID, 1.5))}, "
        f"3 is {io(inside(sp1, ok1, Q_GRID, 3.0))}: B3 {b3}")
    say(f"    with the power of the size left free: {show(tf_range(spots)[0])}")
    if "fails" in (b1, b2, b3):
        mark = "does not agree"
    elif (b1, b2, b3) == ("holds", "holds", "holds"):
        mark = "the scaling agrees"
    elif "holds" in (b2, b3):
        mark = "agrees in part"
    else:
        mark = "not measured"
    say(f"MARK for part B: {mark}")
    f = lambda r: math.log(r["g"]) - 1.5 * math.log(r["r"]) - math.log(r["L"])
    r0 = lambda logc: (RULE / math.exp(logc)) ** (2 / 3)
    for name, sel in (("bead spots", spots), ("bead spots and planar TF", clear)):
        if name != "bead spots" and len(sel) == len(spots):
            continue
        st, no = [[f(r) for r in kind] for kind in split(sel)]
        if st and no and not max(st) < min(no):
            say(f"B4, {name}: no TF content r0 satisfies every clear condition: the model's form cannot hold the experiment")
        else:
            low = f"{r0(min(no)):.3g} or more" if no else "no lower limit"
            high = f"below {r0(max(st)):.3g}" if st else "no upper limit"
            say(f"B4, {name}: the patches that the rule was fitted to would need a TF content r0 of: {low}; {high} (per um^2)")
    return mark


def report(rows, points, say=print):
    fluids = sorted({r["fluid"] for r in rows if r["part"] == "A"}, key=lambda f: (f != "npp", f))
    marks = {("A", f): part_a(rows, points, f, say) for f in fluids}
    if any(r["part"] == "B" for r in rows):
        marks[("B", "first")] = part_b(rows, "first", say)
        for sign in sorted({r["sign"] for r in rows if r["part"] == "B"}):
            marks[("B", sign)] = part_b(rows, sign, say)
    return marks


def selftest():
    say = lambda s: print("made-up  " + s)
    mk = lambda part, L, g, outcome, r=None, fluid="npp", surface="patch", sign="initiation", seen="": dict(
        part=part, fluid=fluid, surface=surface, L=float(L), g=float(g), r=r, sign=sign, outcome=outcome, seen_before=seen, where="made-up")
    grid_a = [(L, g) for L in (100, 200, 400, 800) for g in (5, 10, 20, 40, 80, 160)]
    world = lambda law: [mk("A", L, g, "started" if g < law(L) else "did not start") for L, g in grid_a]
    cases = []
    by_rule = world(lambda L: 0.14 * L)
    cases.append(("the rule itself", "agrees", report(by_rule, [], say)[("A", "npp")]))
    pts = [dict(fluid="npp", L_um="400", shear_per_s="40", where="made-up"), dict(fluid="npp", L_um="200", shear_per_s="25", where="made-up")]
    with_point = [r for r in by_rule if (r["L"], r["g"]) != (400.0, 40.0)] + [mk("A", 400, 40, "mixed", seen="yes")]
    cases.append(("the rule, with a threshold point a factor 1.40 away", "agrees in part", report(with_point, pts, say)[("A", "npp")]))
    cases.append(("a power of 0.4: most calls right, A3 fails", "agrees in part", report(world(lambda L: 3 * L ** 0.4), [], say)[("A", "npp")]))
    cases.append(("a threshold four times lower", "does not agree", report(world(lambda L: 0.035 * L), [], say)[("A", "npp")]))
    off = by_rule + [mk("A", 800, 30, "mixed")]
    cases.append(("the rule, with a mixed condition far from the line", "does not agree", report(off, [], say)[("A", "npp")]))
    few = [mk("A", 200, 5, "started"), mk("A", 200, 40, "did not start"), mk("A", 400, 20, "started")]
    cases.append(("three conditions", "too few conditions to mark", report(few, [], say)[("A", "npp")]))
    prp = by_rule + [mk("A", 200, 20, "started", fluid="prp"), mk("A", 200, 80, "did not start", fluid="prp")]
    cases.append(("a second fluid is marked apart", "too few conditions to mark", report(prp, [], say)[("A", "prp")]))
    model = lambda L, g, r, power=1.5, r0=0.5: g < 0.14 * L * (r / r0) ** power
    spot = lambda tfs, power=1.5: [mk("B", L, g, "started" if model(L, g, r, power) else "did not start", r=r, surface="bead spot", sign="fibrin")
                                   for r in tfs for L in (18, 40, 85) for g in (50, 100, 250, 500, 1000)]
    cases.append(("the model at TF contents ten times apart", "agrees in part", report(spot((0.08, 0.8, 8)), [], say)[("B", "first")]))
    close = (2, 3, 4.5, 6.75, 10)
    cases.append(("the model at TF contents 1.5 times apart", "the scaling agrees", report(spot(close), [], say)[("B", "first")]))
    flat = [dict(r, outcome="started" if r["g"] < 6 * r["L"] else "did not start") for r in spot(close)]
    cases.append(("a threshold that does not depend on the TF content", "does not agree", report(flat, [], say)[("B", "first")]))
    smooth = spot(close) + [mk("B", 1000, g, "did not start", r=r, surface="planar", sign="fibrin") for r in close for g in (50, 100, 250)]
    cases.append(("planar TF added: it is outside the mark", "the scaling agrees", report(smooth, [], say)[("B", "first")]))
    flipped = [dict(r, outcome="started" if r["outcome"] == "did not start" else "did not start") for r in spot(close)]
    cases.append(("every outcome reversed", "does not agree", report(flipped, [], say)[("B", "first")]))
    one = [r for r in spot((8,)) if r["L"] == 40]
    cases.append(("one spot size at one TF content", "not measured", report(one, [], say)[("B", "first")]))
    both = spot(close) + [dict(r, sign="thrombin", outcome="started") for r in spot(close)]
    cases.append(("thrombin everywhere, fibrin by the model: thrombin decides", "not measured", report(both, [], say)[("B", "first")]))
    for name, want, got in cases:
        print(("ok    " if got == want else "FAIL  ") + f"made-up case, {name}: expected '{want}', got '{got}'")
    good = sum(got == want for _, want, got in cases)
    print(f"selftest: {good} of {len(cases)} made-up cases come out as expected")
    return good == len(cases)


if __name__ == "__main__":
    if sys.argv[1:] == ["selftest"]:
        sys.exit(0 if selftest() else 1)
    report(read_rows(sys.argv[1]), list(csv.DictReader(open(sys.argv[2], newline=""))) if len(sys.argv) > 2 else [])
