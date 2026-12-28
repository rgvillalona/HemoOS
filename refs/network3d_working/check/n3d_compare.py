# Compare the Julia script's files with the separate Python check.
#   python3 -I n3d_compare.py <julia .csv> <julia _sets.csv> <python counts.json> [<python oxygen.json>]
import sys, csv, json
rows = list(csv.DictReader(open(sys.argv[1]))); sets = list(csv.DictReader(open(sys.argv[2]))); cnt = json.load(open(sys.argv[3]))
py = {(r["level"], r["rule"], r["L"]): r for r in cnt["rows"]}
worst = 0.0; bad = 0
for r in rows:
    key = ("w" if float(r["flow_factor"]) == 1.0 else "f", r["rule"], int(r["tf_length_um"])); p = py[key]
    if int(r["clotted_vessels"]) != p["clot"] or int(r["dry_vessels"]) != p["dry"]:
        bad += 1; print("  COUNT DIFFERS", key, r["clotted_vessels"], p["clot"], r["dry_vessels"], p["dry"])
    for a, b in (("clotted_pct_vessels", "clot_pct"), ("clotted_pct_length", "clot_len"), ("dry_pct_length", "dry_len"), ("nosupply_pct_length", "nosupply_len"), ("threshold_20um_per_s", "thr20")):
        worst = max(worst, abs(float(r[a]) - p[b]))
print(f"rule rows: {len(rows)} compared, {bad} with a different count; largest difference in a percentage or threshold {worst:.2e}")
if len(sys.argv) > 4:
    ox = json.load(open(sys.argv[4])); n = 0; wn = wh = wi = 0.0; ws = 0
    for case, c in ox["cases"].items():
        if case == "open":
            j = [s for s in sets if int(s["vessels_without_supply"]) == 0][0]
            tri = (float(j["necrotic_pct"]), float(j["hypoxic_pct"]), float(j["necrotic_inner_pct"])); sw = int(j["sweeps"])
        else:
            lev, rule, L, what = case.split(":")
            r = [r for r in rows if ("w" if float(r["flow_factor"]) == 1.0 else "f") == lev and r["rule"] == rule and int(r["tf_length_um"]) == int(L)][0]
            tri = (float(r["necrotic_pct"]), float(r["hypoxic_pct"]), float(r["necrotic_inner_pct"])) if what == "both" else (float(r["necrotic_clots_alone_pct"]), float(r["hypoxic_clots_alone_pct"]), None)
            m = [s for s in sets if int(s["vessels_without_supply"]) == c["vessels"] and abs(float(s["pct_of_length"]) - c["length_pct"]) < 1e-6]
            sw = int(m[0]["sweeps"]) if m else -1
        dn = c["necrotic"] - tri[0]; dh = c["hypoxic"] - tri[1]; di = (c["necrotic_inner"] - tri[2]) if tri[2] is not None else 0.0
        wn = max(wn, abs(dn)); wh = max(wh, abs(dh)); wi = max(wi, abs(di)); n += 1; ws = max(ws, abs(sw - c["sweeps"]) if sw >= 0 else 0)
        print(f"  {case:24s} {c['vessels']:3d} vessels: necrotic {c['necrotic']:8.4f} (Julia {tri[0]:8.4f})  hypoxic {c['hypoxic']:8.4f} (Julia {tri[1]:8.4f})  sweeps {c['sweeps']} (Julia {sw})  {c['seconds']} s  balance {c['balance']:.6f}")
    print(f"oxygen: {n} cases; largest difference in necrotic {wn:.2e}, hypoxic {wh:.2e}, necrotic away from the sides {wi:.2e} points; sweeps differ by at most {ws}")
