# The four outputs with the measured oxygen values and more draws against
# refs/array_measured_more_draws_prediction.md, item by item. Written after the runs; the items and their
# tolerances are the note's.
#   python3 -I refs/array_measured_more_draws_working/check_runs.py expected
import sys, re, os
U = E = sys.argv[1]
def parse(path):
    L = open(path, encoding="utf-8").read().split("\n")
    r = {"lines": L}
    r["shear"] = next(l for l in L if re.match(r"the \d+ shear rates drawn", l))
    r["nec0"] = next((l for l in L if l.startswith("with no vessel blocked")), None)
    r["hyp0"] = next((l for l in L if l.startswith("with every vessel open")), None)
    r["sets"] = next(l for l in L if l.startswith("distinct sets of blocked vessels"))
    r["open"] = next((l for l in L if l.startswith("necrosis in the territory of an open vessel")), None)
    r["checks"] = L[-2] if L[-1] == "" else L[-1]
    r["spacing_line"] = any(l == "at this spacing even a blocked vessel with six open neighbours loses tissue" for l in L)
    i = next(k for k, l in enumerate(L) if l.startswith("  TF length  threshold"))
    r["main"] = []
    for l in L[i + 2: i + 10]:
        c = re.split(r"\s{2,}", l.strip())
        mb = re.match(r"([\d.]+) \(([\d.]+)-([\d.]+)\)", c[3]); mn = re.match(r"([\d.]+) \(([\d.]+)-([\d.]+)\)", c[4]); md = re.match(r"(\d+) of (\d+)", c[6])
        r["main"].append(dict(L=int(c[0]), thr=c[1], share=c[2], blocked=c[3], nec=tuple(float(x) for x in mn.groups()), nec_s=c[4], hyp=float(c[5]), draws=int(md.group(1)), of=int(md.group(2))))
    i = next(k for k, l in enumerate(L) if l.startswith("  vessels blocked, % of 19"))
    r["share"] = []
    for l in L[i + 1: i + 9]:
        c = re.split(r"\s{2,}", l.strip()); m = re.match(r"([\d.]+) \(([\d.]+)-([\d.]+)\)", c[2])
        r["share"].append(dict(label=c[0], sets=int(c[1]), mean=float(m.group(1)), s=c[2]))
    m = re.search(r"with 9 or 10 of the 19 scored vessels blocked \((\d+) sets\): tissue necrotic ([\d.]+)% \(([\d.]+)-([\d.]+)\)", "\n".join(L))
    r["nine"] = (int(m.group(1)), float(m.group(2)), float(m.group(3)), float(m.group(4)))
    i = next(k for k, l in enumerate(L) if l.startswith("  blocked neighbours"))
    r["nb"] = []
    for l in L[i + 1: i + 8]:
        c = re.split(r"\s{2,}", l.strip()); m = re.match(r"([\d.]+) \(([\d.]+)-([\d.]+)\)", c[2])
        r["nb"].append(dict(k=int(c[0]), cases=int(c[1]), mean=float(m.group(1)), s=c[2], withnec=int(c[3])))
    return r
RUNS = {
 "A": dict(file="step3_array_140_cv0.7_n160_measured.txt", same_draws="step3_array_140_cv0.7_n160.txt", same_oxygen="step3_array_140_cv0.7_measured.txt", tol=1.0, tol3=1.5,
           exp=[(0.2, 0.0, 2.9), (5.6, 0.0, 23.4), (13.2, 0.0, 42.4), (22.6, 0.1, 56.0), (32.7, 5.5, 71.2), (41.2, 10.7, 77.7), (57.7, 18.2, 96.6), (69.9, 41.7, 97.7)],
           draws=[(12, 62), (131, 156), (157, 159), (160, 160), (160, 160), (160, 160), (160, 160), (160, 160)],
           share=[0.1, 2.7, 7.9, 15.6, 25.6, 37.1, 57.0, 79.8], nine=(177, 31.4, 21.2, 41.9), nb=[0.4, 27.5, 49.4, 67.3, 81.1, 92.3, 100.0], nbtol=1.5,
           open="necrosis in the territory of an open vessel: in 0 of the 1233 distinct sets", open_firm=True),
 "B": dict(file="step3_array_n88_measured.txt", same_draws="step3_array_n88.txt", same_oxygen="step3_array_measured.txt", tol=0.6, tol3=1.0,
           exp=[(3.6, 0.0, 15.7), (19.6, 0.2, 37.7), (32.7, 10.6, 59.9), (43.5, 15.9, 75.6), (53.7, 27.2, 85.6), (60.7, 33.0, 86.1), (73.5, 38.6, 100.0), (81.7, 59.5, 100.0)],
           draws=[(47, 58)] + [(88, 88)] * 7,
           share=[3.7, 13.5, 24.6, 34.9, 46.1, 56.9, 73.2, 88.5], nine=(96, 52.0, 47.9, 55.6), nb=[98.6, 99.3, 99.7, 99.9, 100.0, 100.0, 100.0], nbtol=0.3,
           open="necrosis in the territory of an open vessel: in 653 of the 654 distinct sets", open_firm=False),
 "C": dict(file="step3_array_220_cv0.7_n88_measured.txt", same_draws="step3_array_220_cv0.7_n88.txt", same_oxygen="step3_array_220_cv0.7_measured.txt", tol=0.6, tol3=1.0,
           exp=[(39.6, 37.2, 47.7), (50.2, 37.5, 61.7), (58.4, 44.5, 74.9), (65.0, 48.1, 84.5), (71.2, 55.2, 90.7), (75.4, 58.6, 90.8), (83.2, 61.9, 100.0), (88.3, 74.7, 100.0)],
           draws=[(88, 88)] * 8,
           share=[39.8, 46.3, 53.4, 59.8, 66.5, 73.1, 83.0, 92.6], nine=(96, 70.1, 67.7, 71.9), nb=[100.0] * 7, nbtol=0.0,
           open="necrosis in the territory of an open vessel: in 654 of the 654 distinct sets", open_firm=True),
 "D": dict(file="step3_array_240_cv0.7_n88_measured.txt", same_draws="step3_array_240_cv0.7_n88.txt", same_oxygen="step3_array_240_cv0.7_measured.txt", tol=0.6, tol3=1.0,
           exp=[(52.2, 50.4, 58.3), (60.2, 50.4, 69.0), (66.5, 55.8, 79.4), (71.6, 58.5, 87.2), (76.5, 63.8, 92.3), (79.9, 66.4, 92.4), (86.2, 69.0, 100.0), (90.3, 79.4, 100.0)],
           draws=[(88, 88)] * 8,
           share=[52.3, 57.2, 62.6, 67.5, 72.8, 78.0, 86.0, 93.8], nine=(96, 75.6, 74.0, 76.9), nb=[100.0] * 7, nbtol=0.0,
           open="necrosis in the territory of an open vessel: in 654 of the 654 distinct sets", open_firm=True)}
total_miss = 0
for name, R in RUNS.items():
    u = parse(os.path.join(U, R["file"])); d = parse(os.path.join(E, R["same_draws"])); o = parse(os.path.join(E, R["same_oxygen"]))
    miss = []; notes = []
    # section 1: identical to saved lines
    s1 = [("shear rates line", u["shear"] == d["shear"]), ("column vessels blocked", [m["blocked"] for m in u["main"]] == [m["blocked"] for m in d["main"]]),
          ("number of distinct sets", u["sets"] == d["sets"]), ("column sets", [s["sets"] for s in u["share"]] == [s["sets"] for s in d["share"]]),
          ("sets with 9 or 10 blocked", u["nine"][0] == d["nine"][0] == R["nine"][0]), ("column cases", [n["cases"] for n in u["nb"]] == [n["cases"] for n in d["nb"]]),
          ("necrotic with no vessel blocked", u["nec0"] == o["nec0"]), ("hypoxic with every vessel open", u["hyp0"] == o["hyp0"])]
    for what, ok in s1:
        if not ok: miss.append("section 1: " + what)
    # section 2: means within the tolerance, ranges contain the 16-draw ranges, draws with any necrosis
    worst = 0.0; rows = []
    for k, (m, e, s, dr) in enumerate(zip(u["main"], R["exp"], o["main"], R["draws"])):
        diff = round(m["nec"][0] - e[0], 1); worst = max(worst, abs(diff))
        if abs(diff) > R["tol"] + 1e-9: miss.append(f"section 2: TF {m['L']}: mean {m['nec'][0]} against {e[0]}")
        if not (m["nec"][1] <= s["nec"][1] + 1e-9 and m["nec"][2] >= s["nec"][2] - 1e-9): miss.append(f"section 2: TF {m['L']}: range {m['nec_s']} does not contain the 16-draw range {s['nec_s']}")
        if not (dr[0] <= m["draws"] <= dr[1]) or m["of"] != (160 if name == "A" else 88): miss.append(f"section 2: TF {m['L']}: draws with any necrosis {m['draws']} of {m['of']}, expected {dr[0]} to {dr[1]}")
        rows.append(f"    {m['L']:>4}   16 draws {s['nec_s']:<18} expected {e[0]:>5} ({e[1]}-{e[2]})".ljust(72) + f" run {m['nec_s']:<18} diff {diff:+.1f}   draws {m['draws']} of {m['of']}")
    # section 3
    w3 = 0.0
    for sh, e in zip(u["share"], R["share"]):
        w3 = max(w3, abs(sh["mean"] - e))
        if abs(sh["mean"] - e) > R["tol3"] + 1e-9: miss.append(f"section 3: share table row {sh['label']}: {sh['mean']} against {e}")
    w9 = abs(u["nine"][1] - R["nine"][1])
    if w9 > R["tol3"] + 1e-9: miss.append(f"section 3: 9 or 10 blocked: {u['nine'][1]} against {R['nine'][1]}")
    wn = 0.0
    for nb, e in zip(u["nb"], R["nb"]):
        wn = max(wn, abs(nb["mean"] - e))
        if abs(nb["mean"] - e) > R["nbtol"] + 1e-9: miss.append(f"section 3: neighbour row {nb['k']}: {nb['mean']} against {e}")
        if name in ("C", "D") and nb["s"] != "100.0 (100.0-100.0)": miss.append(f"section 3: neighbour row {nb['k']} reads {nb['s']}")
        if name in ("B", "C", "D") and nb["withnec"] != nb["cases"]: miss.append(f"section 3: neighbour row {nb['k']}: necrosis in {nb['withnec']} of {nb['cases']} cases")
        if name == "A" and nb["k"] >= 1 and nb["withnec"] != nb["cases"]: miss.append(f"section 3: neighbour row {nb['k']}: necrosis in {nb['withnec']} of {nb['cases']} cases")
    if name == "A" and not (0 < u["nb"][0]["withnec"] < u["nb"][0]["cases"]): miss.append("section 3: with no blocked neighbour, expected necrosis in some cases but not all")
    if u["open"] != R["open"]:
        (miss if R["open_firm"] else notes).append("open-vessel line reads: " + u["open"] + (" (expected, not firm: " + R["open"] + ")" if not R["open_firm"] else ""))
    if not u["spacing_line"]: miss.append("the line 'at this spacing even a blocked vessel with six open neighbours loses tissue' is absent")
    if u["checks"] != "4 of 4 checks passed": miss.append("checks: " + u["checks"])
    total_miss += len(miss)
    print(f"RUN {name}  {R['file']}")
    print("  section 1 (identical to saved lines): " + ("all 8 hold" if all(ok for _, ok in s1) else "MISS"))
    print(f"  section 2 (necrosis; tolerance {R['tol']}): largest difference of a mean {worst:.1f}")
    print("\n".join(rows))
    print(f"  section 3: share table, largest difference {w3:.1f} (tolerance {R['tol3']}); 9 or 10 blocked {u['nine'][1]} ({u['nine'][2]}-{u['nine'][3]}) against {R['nine'][1]} ({R['nine'][2]}-{R['nine'][3]}); neighbour table, largest difference {wn:.1f} (tolerance {R['nbtol']})")
    print("  neighbour rows: " + "; ".join(f"{n['k']}: {n['s']} {n['withnec']}/{n['cases']}" for n in u["nb"]))
    print("  " + u["open"]); print("  " + u["checks"])
    for n in notes: print("  NOTE  " + n)
    for m in miss: print("  MISS  " + m)
    print("  -> " + ("every item holds" if not miss else f"{len(miss)} item(s) miss"))
    print()
print("items that miss, all four runs:", total_miss)
