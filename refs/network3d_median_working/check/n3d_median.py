# The flow level "median=<1/s>" of scripts/rule_in_network3d.jl, checked apart from the script.
# It uses the reader, the vessels, the rule, the resistor network and the oxygen solver of
# refs/network3d_working/check/n3d_check.py (Python with numpy; HemoOS is not loaded) and adds the
# level itself: every flow of the file times median / (the median wall shear rate of the vessels).
#
#   python3 -I n3d_median.py counts <network.dat> <median, 1/s> <out.json>
#   python3 -I n3d_median.py oxygen <network.dat> <default|measured> <cell size, um> <median, 1/s> <out.json>
#   python3 -I n3d_median.py compare <script .csv> <script _sets.csv> <counts.json> [<oxygen.json>]
#
# "counts" needs no oxygen. Besides the tables of the level it says, for every row, whether its set
# of vessels without supply is one that the runs of 28 December 2026 already solved (the flows as
# written and times the file's factor), where other ways of matching the abstract's shear rate would
# put the 350 um case, and which vessels of the file share one wall shear rate.
import sys, os, math, json, csv

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "network3d_working", "check"))
import numpy as np
import n3d_check as C

TF = C.TF
RULES = ("abstract", "width")
ARRAY_MEAN, ARRAY_CV = 77.0, 0.7                      # the vessel array of the abstract: log-normal shear rates
ARRAY_MEDIAN = ARRAY_MEAN / math.sqrt(1 + ARRAY_CV ** 2)


def inverse_thr20(g):
    """The TF length (um) whose 20-um threshold is g, on the straight lines of the rule (the last one continued)."""
    xs, ys = (100.0, 200.0, 400.0, 800.0), (19.4, 37.0, 71.7, 140.1)
    k = 0 if g <= ys[1] else (1 if g <= ys[2] else 2)
    return xs[k] + (xs[k + 1] - xs[k]) * (g - ys[k]) / (ys[k + 1] - ys[k])


def sets_of(net, fac):
    """For one flow level: (rule, L) -> (clotted, left without blood), and the smallest relative gap to a threshold."""
    out, mingap = {}, 1.0
    for rule in RULES:
        for L in TF:
            clot, gap = net.clotted(fac, L, rule)
            mingap = min(mingap, gap)
            out[(rule, L)] = (clot, net.dry(clot))
    return out, mingap


def counts(path, median, outfile):
    net = C.Net(path)
    g = net.VSHEAR
    box = net.box
    vol = box[0] * box[1] * box[2]
    med = C.quantile(g, 0.5)
    fac = median / med
    mean_n = float(g.mean())
    mean_l = float((g * net.VLEN).sum() / net.VLEN.sum())
    res = {"network": os.path.basename(os.path.dirname(os.path.abspath(path))), "vessels": net.nv, "median_asked": median, "scale": fac,
           "as_written": {"median": med, "mean_by_number": mean_n, "mean_by_length": mean_l, "p10": C.quantile(g, 0.1), "p90": C.quantile(g, 0.9),
                          "mean_over_median": mean_n / med, "cv": float(g.std(ddof=0) / mean_n), "sd_of_log": float(np.log(g).std(ddof=0))},
           "array": {"mean": ARRAY_MEAN, "cv": ARRAY_CV, "median": ARRAY_MEDIAN, "mean_over_median": ARRAY_MEAN / ARRAY_MEDIAN, "sd_of_log": math.sqrt(math.log(1 + ARRAY_CV ** 2)),
                     "p90_over_p10": math.exp(2 * 1.2815515655446004 * math.sqrt(math.log(1 + ARRAY_CV ** 2)))},
           "rows": [], "other": [], "readings": [], "groups": []}
    gs = fac * g
    res["level"] = {"fac": fac, "inflow_nl_min": fac * net.inflow, "perfusion_ml_ml_min": fac * net.inflow / (vol * 1e9) * 1e-3, "shear_median": C.quantile(gs, 0.5),
                    "shear_p10": C.quantile(gs, 0.1), "shear_p90": C.quantile(gs, 0.9), "shear_min": float(gs.min()), "shear_max": float(gs.max())}
    # the sets of 28 December: the flows as written and times the factor, both forms of the rule, with and without the vessels left without blood
    before = {}
    nothing = np.zeros(net.nv, bool)
    before[nothing.tobytes()] = [("open",)]
    for key, f in net.levels():
        S, _ = sets_of(net, f)
        for (rule, L), (clot, dry) in S.items():
            before.setdefault((clot | dry).tobytes(), []).append((key, rule, L, "both"))
            before.setdefault(clot.tobytes(), []).append((key, rule, L, "alone"))
    res["distinct_sets_28_december"] = len(before)
    S, mingap = sets_of(net, fac)
    mine = {nothing.tobytes(): 1}
    for (rule, L), (clot, dry) in S.items():
        ns = clot | dry
        mine[ns.tobytes()] = 1
        mine[clot.tobytes()] = 1
        res["rows"].append({"rule": rule, "L": L, "thr20": net.thr20(L), "share_of_median": net.thr20(L) / median, "clot": int(clot.sum()), "clot_pct": 100 * float(clot.mean()),
                            "clot_len": 100 * float(net.VLEN[clot].sum() / net.totlen), "dry": int(dry.sum()), "dry_len": 100 * float(net.VLEN[dry].sum() / net.totlen),
                            "nosupply_len": 100 * float(net.VLEN[ns].sum() / net.totlen), "nosupply": int(ns.sum()), "all_without_supply": bool(ns.all()),
                            "both_same_as": [list(x) for x in before.get(ns.tobytes(), [])], "alone_same_as": [list(x) for x in before.get(clot.tobytes(), [])]})
    res["distinct_sets"] = len(mine)
    res["distinct_sets_not_solved_28_december"] = sum(1 for k in mine if k not in before)
    for L in TF:
        row = {"L": L}
        for name, kw in (("abstract", dict(rule="abstract")), ("width", dict(rule="width")), ("abstract_capped", dict(rule="abstract", capped=True)),
                         ("width_capped", dict(rule="width", capped=True)), ("abstract_lowest", dict(rule="abstract", lowest=True))):
            c, gap = net.clotted(fac, L, **kw)
            mingap = min(mingap, gap)
            row[name] = 100 * float(c.mean())
        res["other"].append(row)
    res["smallest_gap_to_a_threshold"] = mingap
    res["resistor_check"] = {"smallest_flow_counted": net.worst[0], "largest_flow_not_counted": net.worst[1]}
    # other ways to put the network "at the shear rate of the abstract", and where each puts the 350 um case of the abstract's rule
    t350 = net.thr20(350)
    for name, f in (("the flows as written", 1.0), ("the flows times the factor of the file", net.factor), ("median %g 1/s (these runs)" % median, fac),
                    ("median %.1f 1/s, the median of the abstract's array" % ARRAY_MEDIAN, ARRAY_MEDIAN / med),
                    ("mean %g 1/s over the vessels, the mean of the abstract's array" % ARRAY_MEAN, ARRAY_MEAN / mean_n),
                    ("mean %g 1/s by length of vessel" % ARRAY_MEAN, ARRAY_MEAN / mean_l)):
        clot, gap = net.clotted(f, 350, "abstract")
        dry = net.dry(clot)
        ns = clot | dry
        res["readings"].append({"name": name, "scale": f, "inflow_nl_min": f * net.inflow, "median": f * med, "mean_by_number": f * mean_n, "clot_350": int(clot.sum()),
                                "clot_350_pct": 100 * float(clot.mean()), "dry_350": int(dry.sum()), "nosupply_len_350": 100 * float(net.VLEN[ns].sum() / net.totlen),
                                "threshold_350_over_median": t350 / (f * med), "threshold_in_these_runs": t350 * fac / f, "tf_length_in_these_runs": inverse_thr20(t350 * fac / f),
                                "smallest_gap_350": gap})
    # vessels that share one wall shear rate: runs of five or more within 0.5% of each other
    order = np.argsort(g)
    bset = set(net.bnodes)
    isb = np.array([(a in bset) or (b in bset) for _, a, b in net.vessels])

    def inward(v):                     # the flow of a boundary vessel: into the box or out of it
        for s in net.vessels[v][0]:
            sg = net.segs[s]
            if sg[1] in bset:
                return sg[4] > 0
            if sg[2] in bset:
                return sg[4] < 0
        return None

    res["boundary_vessels"] = {"all": int(isb.sum()), "in": sum(1 for v in np.where(isb)[0] if inward(v)), "out": sum(1 for v in np.where(isb)[0] if inward(v) is False)}
    k = 0
    while k < net.nv:
        j = k
        while j + 1 < net.nv and g[order[j + 1]] / g[order[k]] - 1 < 0.005:
            j += 1
        if j - k + 1 >= 5:
            vs = order[k:j + 1]
            ratio = [abs(net.SQ[net.vessels[v][0][0]]) / (net.VDIAM[v] / C.UM) ** 3 for v in vs]
            grp = {"vessels": int(len(vs)), "shear_low": float(g[vs].min()), "shear_high": float(g[vs].max()), "spread_pct": 100 * float(g[vs].max() / g[vs].min() - 1),
                   "share_of_median_low": float(g[vs].min() / med), "share_of_median_high": float(g[vs].max() / med),
                   "diameter_low_um": float(net.VDIAM[vs].min() / C.UM), "diameter_high_um": float(net.VDIAM[vs].max() / C.UM), "one_segment_each": bool(all(len(net.vessels[v][0]) == 1 for v in vs)),
                   "at_the_boundary": int(isb[vs].sum()), "flow_out_of_the_box": sum(1 for v in vs if isb[v] and inward(v) is False),
                   "flow_over_d3_spread_pct": 100 * (max(ratio) / min(ratio) - 1)}
            # what closing the group does, at the level of these runs: under each form of the rule, the last TF
            # length at which one of the group is still open, and what closing the whole group there would do
            scaled_low, scaled_high = fac * g[vs].min(), fac * g[vs].max()
            grp["scaled_low"], grp["scaled_high"] = float(scaled_low), float(scaled_high)
            # and with the median put at the median of the abstract's array instead
            at_array = ARRAY_MEDIAN / med * g[vs]
            grp["at_array_median_low"], grp["at_array_median_high"] = float(at_array.min()), float(at_array.max())
            grp["at_array_median_below_350"] = int((at_array < net.thr20(350)).sum())
            grp["by_rule"] = {}
            for rule in RULES:
                closed = {L: int(net.clotted(fac, L, rule)[0][vs].sum()) for L in TF}
                some_open = [L for L in TF if closed[L] < len(vs)]
                d = {"closed_of_the_group": closed, "last_with_one_open_um": max(some_open) if some_open else None,
                     "first_all_closed_um": min([L for L in TF if closed[L] == len(vs)], default=None)}
                if some_open:
                    clot, _ = net.clotted(fac, max(some_open), rule)
                    dry = net.dry(clot)
                    plus = clot.copy()
                    plus[vs] = True
                    d2 = net.dry(plus)
                    d["without_supply_before"] = int((clot | dry).sum())
                    d["group_open_before"] = int((~(clot | dry))[vs].sum())
                    d["boundary_vessels_open_before"] = int((isb & ~(clot | dry)).sum())
                    d["without_supply_with_the_group_closed"] = int((plus | d2).sum())
                grp["by_rule"][rule] = d
            res["groups"].append(grp)
        k = j + 1
    json.dump(res, open(outfile, "w"), indent=1)
    lv = res["level"]
    print("%s: %d vessels; median as written %.4f 1/s, mean %.2f (by number) and %.2f (by length); scale for a median of %g 1/s: %.6f" % (res["network"], net.nv, med, mean_n, mean_l, median, fac))
    print("  spread of the shear rates as written: mean over median %.2f, coefficient of variation %.2f, 90th over 10th percentile %.1f (the abstract's array: %.2f, %.1f, %.1f)" % (
        mean_n / med, res["as_written"]["cv"], res["as_written"]["p90"] / res["as_written"]["p10"], ARRAY_MEAN / ARRAY_MEDIAN, ARRAY_CV, res["array"]["p90_over_p10"]))
    print("  at the level: %.2f nl/min into the box (%.2f ml per ml of box a minute); shear %.1f at the median (%.1f at the tenth, %.1f at the ninetieth percentile; %.1f to %.1f)" % (
        lv["inflow_nl_min"], lv["perfusion_ml_ml_min"], lv["shear_median"], lv["shear_p10"], lv["shear_p90"], lv["shear_min"], lv["shear_max"]))
    print("  smallest relative gap between a vessel's shear rate and a threshold at this level: %.2e" % mingap)
    print("  smallest flow of a vessel counted as carrying, and largest of one counted as not (pressures 0 to 1, conductances 0.5 to 2):", net.worst)
    print("  distinct sets of vessels without supply: %d, of which %d were not solved on 28 December (%d sets then)" % (res["distinct_sets"], res["distinct_sets_not_solved_28_december"], len(before)))
    for r in res["rows"]:
        same = lambda xs: "; ".join(":".join(str(y) for y in x) for x in xs) if xs else "-"
        print("  %-8s %3d um  %3d clotted (%4.1f%%), %3d more without blood, %5.1f%% of length without supply%s | with them: %s | clots alone: %s" % (
            r["rule"], r["L"], r["clot"], r["clot_pct"], r["dry"], r["nosupply_len"], " (every vessel)" if r["all_without_supply"] else "", same(r["both_same_as"]), same(r["alone_same_as"])))
    print("  where each way of matching puts 350 um of TF with the abstract's rule:")
    for r in res["readings"]:
        print("    %-62s scale %.4f, median %6.1f 1/s, %3d clotted (%4.1f%%) and %3d more without blood, %5.1f%% of length; threshold %.3f of the median; in the tables of these runs: %.1f 1/s, %s um of TF" % (
            r["name"], r["scale"], r["median"], r["clot_350"], r["clot_350_pct"], r["dry_350"], r["nosupply_len_350"], r["threshold_350_over_median"], r["threshold_in_these_runs"],
            ("%.0f" % r["tf_length_in_these_runs"]) if r["tf_length_in_these_runs"] <= 800 else "more than 800"))
    b = res["boundary_vessels"]
    print("  vessels that end at a boundary node: %d, %d with flow into the box and %d out of it" % (b["all"], b["in"], b["out"]))
    if not res["groups"]:
        print("  no five vessels share a wall shear rate to within 0.5%")
    for q in res["groups"]:
        print("  %d vessels share one wall shear rate: %.2f to %.2f 1/s as written (spread %.2f%%; %.4f to %.4f of the median), diameters %.1f to %.1f um, flow over diameter cubed the same within %.2f%%; "
              "%d of them at the boundary, %d with flow out of the box" % (q["vessels"], q["shear_low"], q["shear_high"], q["spread_pct"], q["share_of_median_low"], q["share_of_median_high"],
                                                                            q["diameter_low_um"], q["diameter_high_um"], q["flow_over_d3_spread_pct"], q["at_the_boundary"], q["flow_out_of_the_box"]))
        print("    at this level they lie at %.2f to %.2f 1/s; with the median at %.2f 1/s, the median of the abstract's array, they would lie at %.3f to %.3f 1/s, and %d of them below the 350 um threshold, %.3f" % (
            q["scaled_low"], q["scaled_high"], ARRAY_MEDIAN, q["at_array_median_low"], q["at_array_median_high"], q["at_array_median_below_350"], C.Net.thr20(350)))
        for rule in RULES:
            d = q["by_rule"][rule]
            print("    %s rule: of the %d, clotted at the eight TF lengths: %s; all closed from %s um" % (rule, q["vessels"], ", ".join(str(d["closed_of_the_group"][L]) for L in TF), d["first_all_closed_um"]))
            if d["last_with_one_open_um"] is not None:
                print("      with %d um of TF, %d of %d vessels are without supply, %d of the group and %d boundary vessels in all still carry blood; with the whole group closed as well and nothing else, %d of %d are without supply" % (
                    d["last_with_one_open_um"], d["without_supply_before"], net.nv, d["group_open_before"], d["boundary_vessels_open_before"], d["without_supply_with_the_group_closed"], net.nv))


def oxygen(path, which, h_um, median, outfile):
    net0 = C.Net(path)
    fac = median / C.quantile(net0.VSHEAR, 0.5)
    C.Net.levels = lambda self: [("m", fac)]           # the cases below are named by this one level
    cases = ["open"] + ["m:%s:%d:%s" % (rule, L, what) for rule in RULES for L in TF for what in ("both", "alone")]
    C.oxygen(path, which, h_um, outfile, cases)
    os.remove(outfile + ".open.npy")


def compare(rows_csv, sets_csv, counts_json, oxygen_json=None):
    rows = list(csv.DictReader(open(rows_csv)))
    sets = list(csv.DictReader(open(sets_csv)))
    cnt = json.load(open(counts_json))
    py = {(r["rule"], r["L"]): r for r in cnt["rows"]}
    worst, bad = 0.0, 0
    assert len(rows) == len(py), (len(rows), len(py))
    for r in rows:
        p = py[(r["rule"], int(r["tf_length_um"]))]
        if int(r["clotted_vessels"]) != p["clot"] or int(r["dry_vessels"]) != p["dry"]:
            bad += 1
            print("  COUNT DIFFERS", r["rule"], r["tf_length_um"], r["clotted_vessels"], p["clot"], r["dry_vessels"], p["dry"])
        for a, b in (("clotted_pct_vessels", "clot_pct"), ("clotted_pct_length", "clot_len"), ("dry_pct_length", "dry_len"), ("nosupply_pct_length", "nosupply_len"), ("threshold_20um_per_s", "thr20")):
            worst = max(worst, abs(float(r[a]) - p[b]))
        worst = max(worst, abs(float(r["flow_factor"]) / cnt["scale"] - 1), abs(float(r["inflow_nl_min"]) / cnt["level"]["inflow_nl_min"] - 1))
    print("rule rows: %d compared, %d with a different count; largest difference in a percentage, a threshold, the scale or the inflow %.2e" % (len(rows), bad, worst))
    print("distinct sets: the script solved %d, the check counts %d" % (len(sets), cnt["distinct_sets"]))
    if oxygen_json:
        ox = json.load(open(oxygen_json))
        n = 0
        wn = wh = wi = 0.0
        ws = 0
        for case, c in ox["cases"].items():
            if case == "open":
                j = [s for s in sets if int(s["vessels_without_supply"]) == 0][0]
                tri = (float(j["necrotic_pct"]), float(j["hypoxic_pct"]), float(j["necrotic_inner_pct"]))
                sw = int(j["sweeps"])
            else:
                _, rule, L, what = case.split(":")
                r = [r for r in rows if r["rule"] == rule and int(r["tf_length_um"]) == int(L)][0]
                tri = (float(r["necrotic_pct"]), float(r["hypoxic_pct"]), float(r["necrotic_inner_pct"])) if what == "both" else (float(r["necrotic_clots_alone_pct"]), float(r["hypoxic_clots_alone_pct"]), None)
                m = [s for s in sets if int(s["vessels_without_supply"]) == c["vessels"] and abs(float(s["pct_of_length"]) - c["length_pct"]) < 1e-6]
                sw = int(m[0]["sweeps"]) if m else -1
            dn = c["necrotic"] - tri[0]
            dh = c["hypoxic"] - tri[1]
            di = (c["necrotic_inner"] - tri[2]) if tri[2] is not None else 0.0
            wn, wh, wi = max(wn, abs(dn)), max(wh, abs(dh)), max(wi, abs(di))
            ws = max(ws, abs(sw - c["sweeps"]) if sw >= 0 else 0)
            n += 1
            print("  %-22s %3d vessels: necrotic %8.4f (script %8.4f)  hypoxic %8.4f (script %8.4f)  sweeps %d (script %d)" % (case, c["vessels"], c["necrotic"], tri[0], c["hypoxic"], tri[1], c["sweeps"], sw))
        print("oxygen: %d cases; largest difference in necrotic %.2e, hypoxic %.2e, necrotic away from the sides %.2e points; sweeps differ by at most %d" % (n, wn, wh, wi, ws))


if __name__ == "__main__":
    if sys.argv[1] == "counts":
        counts(sys.argv[2], float(sys.argv[3]), sys.argv[4])
    elif sys.argv[1] == "oxygen":
        oxygen(sys.argv[2], sys.argv[3], float(sys.argv[4]), float(sys.argv[5]), sys.argv[6])
    else:
        compare(*sys.argv[2:])
