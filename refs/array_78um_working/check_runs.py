# The two outputs at 78 um against refs/array_78um_prediction.md, item by item. Written after the runs;
# the items and their ranges are the note's.
#   python3 -I refs/array_78um_working/check_runs.py expected
import re, sys, os
E = os.path.join(sys.argv[1], "")
def load(p): return open(p, encoding="utf-8").read().split("\n")

def parse(lines):
    o = {"rows": {}, "bins": {}, "nb": {}, "lines": lines}
    for l in lines:
        m = re.match(r"\s+(\d+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+) \(([\d.]+)-([\d.]+)\)\s+([\d.]+) \(([\d.]+)-([\d.]+)\)\s+([\d.]+)\s+(\d+) of (\d+)\s*$", l)
        if m:
            g = m.groups()
            o["rows"][int(g[0])] = dict(blocked=f"{g[3]} ({g[4]}-{g[5]})", mean=float(g[6]), lo=float(g[7]), hi=float(g[8]),
                                        nec=f"{g[6]} ({g[7]}-{g[8]})", hyp=float(g[9]), draws=int(g[10]), of=int(g[11]))
            continue
        m = re.match(r"\s+(\d+ to \d+)\s+(\d+)\s+([\d.]+) \(([\d.]+)-([\d.]+)\)\s*$", l)
        if m:
            g = m.groups(); o["bins"][g[0]] = dict(sets=int(g[1]), mean=float(g[2]), lo=float(g[3]), hi=float(g[4]), txt=f"{g[2]} ({g[3]}-{g[4]})")
            continue
        m = re.match(r"\s+(\d)\s+(\d+)\s+([\d.]+) \(([\d.]+)-([\d.]+)\)\s+(\d+)\s*$", l)
        if m:
            g = m.groups(); o["nb"][int(g[0])] = dict(cases=int(g[1]), mean=float(g[2]), lo=float(g[3]), hi=float(g[4]), txt=f"{g[2]} ({g[3]}-{g[4]})", n=int(g[5]))
            continue
        m = re.match(r"with 9 or 10 of the 19 scored vessels blocked \((\d+) sets\): tissue necrotic ([\d.]+)% \(([\d.]+)-([\d.]+)\)", l)
        if m:
            g = m.groups(); o["mid"] = dict(sets=int(g[0]), mean=float(g[1]), lo=float(g[2]), hi=float(g[3]), txt=f"{g[1]}% ({g[2]}-{g[3]})")
    return o

r1 = parse(load(E + "step3_array_78_cv0.7_n160.txt")); r2 = parse(load(E + "step3_array_78_cv0.7_measured.txt"))
s1 = parse(load(E + "step3_array_140_cv0.7_n160.txt")); s2 = parse(load(E + "step3_array_140_cv0.7_measured.txt"))
TF = [100, 200, 250, 300, 350, 400, 500, 600]
BINS = ["0 to 10", "10 to 20", "20 to 30", "30 to 40", "40 to 50", "50 to 60", "60 to 80", "80 to 100"]
assert sorted(r1["rows"]) == TF and sorted(r2["rows"]) == TF, "rows not parsed"
assert list(r1["bins"]) == BINS and list(r2["bins"]) == BINS, "bins not parsed"
assert sorted(r1["nb"]) == list(range(7)) and sorted(r2["nb"]) == list(range(7)), "neighbour rows not parsed"

res = []
def chk(sec, what, ok, got): res.append((sec, what, bool(ok), got))
def has(o, s): return any(s in l for l in o["lines"])
def line(o, s):
    for l in o["lines"]:
        if s in l: return l.strip()
    return "(no such line)"
def rng(x, a, b): return a - 1e-9 <= x <= b + 1e-9

# ---- the five lines that decide it
x = r1["rows"][350]; chk("five", "a  RUN 1 row 350: 0.0 (0.0-0.0), 0 of 160", x["nec"] == "0.0 (0.0-0.0)" and x["draws"] == 0 and x["of"] == 160, f'{x["nec"]}, {x["draws"]} of {x["of"]}')
chk("five", "b  RUN 1 with 9 or 10 blocked (177 sets): 0.0% (0.0-0.0)", r1["mid"]["txt"] == "0.0% (0.0-0.0)" and r1["mid"]["sets"] == 177, f'{r1["mid"]["txt"]}, {r1["mid"]["sets"]} sets')
chk("five", "c  RUN 1: no necrosis ... fewer than 6 blocked neighbours", has(r1, "no necrosis in any case with fewer than 6 blocked neighbours"), line(r1, "blocked neighbours\n") if False else line(r1, "no necrosis in any case"))
ok = all(r2["rows"][t]["nec"] == "0.0 (0.0-0.0)" and r2["rows"][t]["draws"] == 0 and r2["rows"][t]["of"] == 16 for t in (200, 250))
chk("five", "d  RUN 2 rows 200 and 250: 0.0 (0.0-0.0), 0 of 16 in both", ok, "; ".join(f'{r2["rows"][t]["nec"]}, {r2["rows"][t]["draws"]} of 16' for t in (200, 250)))
chk("five", "e  RUN 2: no necrosis ... fewer than 4 blocked neighbours", has(r2, "no necrosis in any case with fewer than 4 blocked neighbours"), line(r2, "no necrosis in any case"))

# ---- section 1: identical to the saved 140 um output, and to the text of the note
for name, r, s, drawn, blocked, nsets, sets, mid, cases in (
    ("RUN 1", r1, s1, "the 9760 shear rates drawn: mean 76.9 1/s, coefficient of variation 0.69, range 6.4 to 530.5 1/s",
     ["3.1 (0.0-15.8)", "19.1 (0.0-42.1)", "30.6 (10.5-57.9)", "41.3 (15.8-73.7)", "50.9 (21.1-84.2)", "58.0 (26.3-84.2)", "70.7 (36.8-100.0)", "79.4 (57.9-100.0)"],
     1233, [114, 105, 135, 145, 173, 176, 286, 99], 177, [420, 970, 1696, 2225, 2427, 2047, 906]),
    ("RUN 2", r2, s2, "the 976 shear rates drawn: mean 74.5 1/s, coefficient of variation 0.66, range 6.5 to 368.4 1/s",
     ["3.3 (0.0-10.5)", "18.4 (0.0-36.8)", "28.6 (10.5-57.9)", "40.5 (15.8-73.7)", "50.7 (26.3-84.2)", "57.9 (31.6-84.2)", "68.8 (36.8-94.7)", "79.3 (57.9-100.0)"],
     127, [15, 14, 14, 18, 12, 15, 26, 13], 17, [47, 79, 166, 207, 224, 224, 109])):
    chk("1", f"{name} shear-rates line as in the note", has(r, drawn), line(r, "shear rates drawn"))
    chk("1", f"{name} shear-rates line identical to the 140 um output", line(r, "shear rates drawn") == line(s, "shear rates drawn"), "identical" if line(r, "shear rates drawn") == line(s, "shear rates drawn") else "DIFFERENT")
    got = [r["rows"][t]["blocked"] for t in TF]
    chk("1", f"{name} column 'vessels blocked' as in the note", got == blocked, ", ".join(got))
    chk("1", f"{name} column 'vessels blocked' identical to the 140 um output", got == [s["rows"][t]["blocked"] for t in TF], "identical" if got == [s["rows"][t]["blocked"] for t in TF] else "DIFFERENT")
    chk("1", f"{name} distinct sets: {nsets}", has(r, f"distinct sets of blocked vessels produced by the rule: {nsets}") and line(r, "distinct sets") == line(s, "distinct sets"), line(r, "distinct sets"))
    got = [r["bins"][b]["sets"] for b in BINS]
    chk("1", f"{name} column 'sets' and ({mid} sets)", got == sets and r["mid"]["sets"] == mid and got == [s["bins"][b]["sets"] for b in BINS] and s["mid"]["sets"] == mid, f'{got}, ({r["mid"]["sets"]} sets)')
    got = [r["nb"][k]["cases"] for k in range(7)]
    chk("1", f"{name} column 'cases'", got == cases and got == [s["nb"][k]["cases"] for k in range(7)], str(got))
    chk("1", f"{name} thresholds and 'expected share' columns identical to the 140 um output",
        all(a.split("(")[0] == b.split("(")[0] for a, b in zip([l for l in r["lines"] if re.match(r"\s+\d{3}\s+[\d.]+\s+[\d.]+\s+[\d.]+ \(", l)], [l for l in s["lines"] if re.match(r"\s+\d{3}\s+[\d.]+\s+[\d.]+\s+[\d.]+ \(", l)])), "first four columns of the eight rows")

# ---- section 2: RUN 1
chk("2", "PASS  with no vessel blocked there is no necrosis", has(r1, "PASS  with no vessel blocked there is no necrosis"), line(r1, "no vessel blocked"))
chk("2", "with every vessel open, 0.0% of the tissue is hypoxic (below 7.0 mmHg)", has(r1, "with every vessel open, 0.0% of the tissue is hypoxic (below 7.0 mmHg)"), line(r1, "every vessel open"))
for t in (100, 200, 250, 300, 350):
    x = r1["rows"][t]; chk("2", f"row {t}: 0.0 (0.0-0.0), 0 of 160, hypoxic 0.0", x["nec"] == "0.0 (0.0-0.0)" and x["draws"] == 0 and x["hyp"] == 0.0, f'{x["nec"]}, {x["draws"]} of 160, hypoxic {x["hyp"]}')
x = r1["rows"][400]; chk("2", "row 400: mean prints 0.0; 0 draws (1 possible); hypoxic 0.0 to 0.4", x["mean"] == 0.0 and x["draws"] <= 1 and rng(x["hyp"], 0.0, 0.4), f'{x["nec"]}, {x["draws"]} of 160, hypoxic {x["hyp"]}')
x = r1["rows"][500]; chk("2", "row 500: mean 0.0 to 0.4; 0 to 8 draws; largest at most 21; hypoxic 0.4 to 3.8", rng(x["mean"], 0.0, 0.4) and 0 <= x["draws"] <= 8 and x["hi"] <= 21 and rng(x["hyp"], 0.4, 3.8), f'{x["nec"]}, {x["draws"]} of 160, hypoxic {x["hyp"]}')
x = r1["rows"][600]; chk("2", "row 600: mean 0.4 to 1.8; 13 to 37 draws; largest 10 to 40; hypoxic 5 to 13", rng(x["mean"], 0.4, 1.8) and 13 <= x["draws"] <= 37 and rng(x["hi"], 10, 40) and rng(x["hyp"], 5, 13), f'{x["nec"]}, {x["draws"]} of 160, hypoxic {x["hyp"]}')
chk("2", "bins 0 to 10 ... 50 to 60: 0.0 (0.0-0.0) in all six", all(r1["bins"][b]["txt"] == "0.0 (0.0-0.0)" for b in BINS[:6]), ", ".join(r1["bins"][b]["txt"] for b in BINS[:6]))
x = r1["bins"]["60 to 80"]; chk("2", "bin 60 to 80: mean prints 0.0 or 0.1, largest at most 12", x["mean"] in (0.0, 0.1) and x["hi"] <= 12, x["txt"])
x = r1["bins"]["80 to 100"]; chk("2", "bin 80 to 100: mean 0.7 to 2.6, largest 10 to 40", rng(x["mean"], 0.7, 2.6) and rng(x["hi"], 10, 40), x["txt"])
chk("2", "0 to 5 blocked neighbours: 0.0 (0.0-0.0) and 0 cases in all six rows", all(r1["nb"][k]["txt"] == "0.0 (0.0-0.0)" and r1["nb"][k]["n"] == 0 for k in range(6)), ", ".join(f'{r1["nb"][k]["txt"]} / {r1["nb"][k]["n"]}' for k in range(6)))
x = r1["nb"][6]; chk("2", "6 blocked neighbours: mean 1.4 to 6.1, necrosis in 45 to 120 of the 906 cases", rng(x["mean"], 1.4, 6.1) and 45 <= x["n"] <= 120 and x["cases"] == 906, f'{x["txt"]}, {x["n"]} of {x["cases"]}')
chk("2", "PASS  a blocked vessel whose six neighbours are all open never causes necrosis at this spacing", has(r1, "PASS  a blocked vessel whose six neighbours are all open never causes necrosis at this spacing"), "present" if has(r1, "PASS  a blocked vessel whose six neighbours are all open never causes necrosis at this spacing") else "ABSENT")
chk("2", "7 of 7 checks passed", r1["lines"][-2].strip() == "7 of 7 checks passed" or r1["lines"][-1].strip() == "7 of 7 checks passed", [l for l in r1["lines"] if "checks passed" in l][-1])
chk("2", "map line: draw 1 at a TF length of 350 um, 13 of the inner 19 blocked, 0.0% necrotic", has(r1, "map: draw 1 at a TF length of 350 um") and has(r1, "13 of the inner 19 vessels blocked, 0.0% of the scored tissue necrotic"), line(r1, "map:")[:118])
chk("2", "no FAIL line anywhere in RUN 1", not any(l.startswith("FAIL") for l in r1["lines"]), f'{sum(l.startswith("PASS") for l in r1["lines"])} PASS, {sum(l.startswith("FAIL") for l in r1["lines"])} FAIL')

# ---- section 3: RUN 2
chk("3", "with no vessel blocked, 0.0% of the scored tissue is necrotic already", has(r2, "with no vessel blocked, 0.0% of the scored tissue is necrotic already"), line(r2, "no vessel blocked"))
chk("3", "with every vessel open, 0.0% of the tissue is hypoxic (below 7.0 mmHg)", has(r2, "with every vessel open, 0.0% of the tissue is hypoxic (below 7.0 mmHg)"), line(r2, "every vessel open"))
R = r2["rows"]
x = R[100]; chk("3", "row 100: 0.0 (0.0-0.0), 0 of 16, hypoxic 0.0", x["nec"] == "0.0 (0.0-0.0)" and x["draws"] == 0 and x["hyp"] == 0.0, f'{x["nec"]}, {x["draws"]} of 16, hypoxic {x["hyp"]}')
x = R[200]; chk("3", "row 200: 0.0 (0.0-0.0), 0 of 16, hypoxic 0.0 to 0.5", x["nec"] == "0.0 (0.0-0.0)" and x["draws"] == 0 and rng(x["hyp"], 0.0, 0.5), f'{x["nec"]}, {x["draws"]} of 16, hypoxic {x["hyp"]}')
x = R[250]; chk("3", "row 250: 0.0 (0.0-0.0), 0 of 16, hypoxic 0.2 to 2.5", x["nec"] == "0.0 (0.0-0.0)" and x["draws"] == 0 and rng(x["hyp"], 0.2, 2.5), f'{x["nec"]}, {x["draws"]} of 16, hypoxic {x["hyp"]}')
x = R[300]; chk("3", "row 300: mean prints 0.0 or 0.1; at most 2 draws; hypoxic 4.5 to 11.5", x["mean"] in (0.0, 0.1) and x["draws"] <= 2 and rng(x["hyp"], 4.5, 11.5), f'{x["nec"]}, {x["draws"]} of 16, hypoxic {x["hyp"]}')
x = R[350]; chk("3", "row 350: mean 0.2 to 1.8; 1 to 4 draws; largest 1 to 14; hypoxic 15 to 25", rng(x["mean"], 0.2, 1.8) and 1 <= x["draws"] <= 4 and rng(x["hi"], 1, 14) and rng(x["hyp"], 15, 25), f'{x["nec"]}, {x["draws"]} of 16, hypoxic {x["hyp"]}')
x = R[400]; chk("3", "row 400: mean 1.9 to 4.7; 2 to 5 draws; largest 23 to 40; hypoxic 20 to 33.5", rng(x["mean"], 1.9, 4.7) and 2 <= x["draws"] <= 5 and rng(x["hi"], 23, 40) and rng(x["hyp"], 20, 33.5), f'{x["nec"]}, {x["draws"]} of 16, hypoxic {x["hyp"]}')
x = R[500]; chk("3", "row 500: mean 5.5 to 11.3; 7 to 14 draws; largest 28 to 42; hypoxic 37 to 49", rng(x["mean"], 5.5, 11.3) and 7 <= x["draws"] <= 14 and rng(x["hi"], 28, 42) and rng(x["hyp"], 37, 49), f'{x["nec"]}, {x["draws"]} of 16, hypoxic {x["hyp"]}')
x = R[600]; chk("3", "row 600: mean 17 to 26.5; 12 to 16 draws; smallest 0.0 or 0.1; largest 75 to 83; hypoxic 43 to 52", rng(x["mean"], 17, 26.5) and 12 <= x["draws"] <= 16 and x["lo"] in (0.0, 0.1) and rng(x["hi"], 75, 83) and rng(x["hyp"], 43, 52), f'{x["nec"]}, {x["draws"]} of 16, hypoxic {x["hyp"]}')
B = r2["bins"]
chk("3", "bins 0 to 10 ... 40 to 50: 0.0 (0.0-0.0) in all five", all(B[b]["txt"] == "0.0 (0.0-0.0)" for b in BINS[:5]), ", ".join(B[b]["txt"] for b in BINS[:5]))
x = B["50 to 60"]; chk("3", "bin 50 to 60: mean 0.0 to 1.5, largest at most 8", rng(x["mean"], 0.0, 1.5) and x["hi"] <= 8, x["txt"])
x = B["60 to 80"]; chk("3", "bin 60 to 80: mean 2.8 to 7.8, largest 14 to 30", rng(x["mean"], 2.8, 7.8) and rng(x["hi"], 14, 30), x["txt"])
x = B["80 to 100"]; chk("3", "bin 80 to 100: mean 27 to 37, largest 75 to 83", rng(x["mean"], 27, 37) and rng(x["hi"], 75, 83), x["txt"])
x = r2["mid"]; chk("3", "with 9 or 10 blocked (17 sets): mean 0.0 to 0.5, largest at most 8", rng(x["mean"], 0.0, 0.5) and x["hi"] <= 8 and x["sets"] == 17, f'{x["txt"]}, {x["sets"]} sets')
N = r2["nb"]
chk("3", "0 to 3 blocked neighbours: 0.0 (0.0-0.0) and 0 cases", all(N[k]["txt"] == "0.0 (0.0-0.0)" and N[k]["n"] == 0 for k in range(4)), ", ".join(f'{N[k]["txt"]} / {N[k]["n"]}' for k in range(4)))
x = N[4]; chk("3", "4 blocked neighbours: mean prints 0.0 or 0.1; largest at most 3.2 (one estimate) / 7.5 (the other); 3 to 22 of 224 cases", x["mean"] in (0.0, 0.1) and x["hi"] <= 7.5 and 3 <= x["n"] <= 22 and x["cases"] == 224, f'{x["txt"]}, {x["n"]} of {x["cases"]}' + ("  [inside the tighter 3.2 too]" if x["hi"] <= 3.2 else "  [above 3.2, inside 7.5]"))
x = N[5]; chk("3", "5 blocked neighbours: mean 4.5 to 15; largest at most 40.0; 74 to 164 of 224 cases", rng(x["mean"], 4.5, 15) and x["hi"] <= 40.0 and 74 <= x["n"] <= 164 and x["cases"] == 224, f'{x["txt"]}, {x["n"]} of {x["cases"]}')
x = N[6]; chk("3", "6 blocked neighbours: mean 70 to 92; 98 to 109 of the 109 cases", rng(x["mean"], 70, 92) and 98 <= x["n"] <= 109 and x["cases"] == 109, f'{x["txt"]}, {x["n"]} of {x["cases"]}')
chk("3", "necrosis in the territory of an open vessel: in 0 of the 127 distinct sets", has(r2, "necrosis in the territory of an open vessel: in 0 of the 127 distinct sets"), line(r2, "territory of an open vessel"))
chk("3", "4 of 4 checks passed", [l for l in r2["lines"] if "checks passed" in l][-1].strip() == "4 of 4 checks passed", [l for l in r2["lines"] if "checks passed" in l][-1])
chk("3", "no FAIL line anywhere in RUN 2", not any(l.startswith("FAIL") for l in r2["lines"]), f'{sum(l.startswith("PASS") for l in r2["lines"])} PASS, {sum(l.startswith("FAIL") for l in r2["lines"])} FAIL')

# ---- section 5: the sentences the note allows if the zeros hold
chk("5", "half blocked: 0.0% at 78 um where the same sets gave 0.6% (default) and 33.1% (rat) at 140 um", s1["mid"]["txt"].startswith("0.6%") and s2["mid"]["txt"].startswith("33.1%"), f'140 um saved: {s1["mid"]["txt"]} and {s2["mid"]["txt"]}; 78 um: {r1["mid"]["txt"]} and {r2["mid"]["txt"]}')

sec = None; bad = 0
for s, what, ok, got in res:
    if s != sec: print(f"\n=== {'the five lines that decide it' if s == 'five' else 'section ' + s} ==="); sec = s
    print(f"  {'holds' if ok else 'MISS '}  {what}\n         got: {got}")
    bad += (not ok)
print(f"\n{len(res)} items checked, {len(res) - bad} hold, {bad} miss")
