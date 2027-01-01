"""Prints the tables of refs/rule_experiments_results.md from the lists of conditions. None is typed.

    python3 -I -B refs/rule_experiments_working/tables.py

Standard library only.
"""
import csv, os, re

here = os.path.dirname(os.path.abspath(__file__))
load = lambda name: list(csv.DictReader(open(os.path.join(here, name), newline="")))
cond = load("conditions.csv")
one = {r["id"]: r for r in load("reading_1_by_eye.csv")}
two = {r["id"]: r for r in load("reading_2_pixels_and_text.csv")}
K = 0.14
num = lambda s: ("%g" % float(s))


def call(r):
    starts = float(r["shear_per_s"]) < K * float(r["L_um"])
    if r["outcome"] not in ("started", "did not start"):
        return ("starts" if starts else "does not start"), "threshold point"
    return ("starts" if starts else "does not start"), ("right" if starts == (r["outcome"] == "started") else "**wrong**")


def notes_a(r):
    out = []
    L, g = float(r["L_um"]), float(r["shear_per_s"])
    if r["fluid"] == "npp" and L == 200 and (g <= 5 or g >= 40):
        out.append("built in")
    if r["seen_before"] == "yes":
        out.append("seen before")
    m = re.search(r"TF (\d\.\d) nM", r["channel"])
    if m and m.group(1) != "0.4":
        out.append(f"TF {m.group(1)} nM")
    m = re.search(r"I\.D\. (\d+) um", r["channel"])
    if m:
        out.append(f"capillary {m.group(1)} um")
    for key, text in (("rinsed", "after rinsing at 2000 1/s"), ("held for 300 s", "watched for 300 s only"), ("after the 300 s", "after 300 s at 40 1/s")):
        if key in r["channel"]:
            out.append(text)
    return "; ".join(out)


def table_a(fluids, title):
    print(title)
    print()
    print("| | Patch, um | Shear rate, 1/s | Started, of runs | Clot time, s | Outcome | 0.14 L, 1/s | The rule | | Where | Notes |")
    print("|---|---|---|---|---|---|---|---|---|---|---|")
    for r in cond:
        if r["part"] == "A" and r["fluid"] in fluids:
            c, verdict = call(r)
            t = re.sub(r"^about ", "", two[r["id"]]["time_s"])          # the time from the pixels; where that reading has none, by eye
            if not t and one[r["id"]]["time_s"]:
                t = re.sub(r"^about ", "", one[r["id"]]["time_s"]) + " (by eye)"
            t = t or "-"
            where = re.sub(r"; clot time about \d+ s|; see the results note", "", r["where"])
            print(f"| {r['id']} | {num(r['L_um'])} | {num(r['shear_per_s'])} | {r['runs']} | {t} | {r['outcome']} | {K * float(r['L_um']):g} | {c} | {verdict} | {where} | {notes_a(r)} |")
    print()


table_a(("npp",), "TABLE A1. Normal pooled plasma (Shen et al. 2008)")
table_a(("prp",), "TABLE A2. Platelet-rich plasma (Shen et al. 2008)")
table_a(("whole blood", "whole blood without citrate"), "TABLE A3. Whole blood (Shen et al. 2008)")

print("TABLE B1. Normal pooled plasma on bead spots of 85 um (Onasoga-Jarvis et al. 2014): lag of thrombin / lag of fibrin, s")
print()
shears = ("50", "100", "250", "500", "1000")
print("| TF on the beads, per um^2 | " + " | ".join(s + " 1/s" for s in shears) + " |")
print("|---|" + "---|" * len(shears))
cell = lambda r: "none" if r["outcome"] == "did not start" else re.sub(r"\D", "", two[r["id"]]["time_s"].split(":")[0])
for tf in ("8", "0.8", "0.08"):
    cells = []
    for s in shears:
        pick = {r["sign"]: r for r in cond if r["part"] == "B" and r["surface"] == "bead spot" and r["L_um"] == "85"
                and r["tf_per_um2"] == tf and r["shear_per_s"] == s}
        cells.append(f"{cell(pick['thrombin'])} / {cell(pick['fibrin'])}")
    print(f"| {tf} | " + " | ".join(cells) + " |")
print()
print("TABLE B2. The other conditions in normal pooled plasma (Onasoga-Jarvis et al. 2014)")
print()
print("| | Surface | Size, um | Shear rate, 1/s | TF, per um^2 | Sign | Outcome | 0.14 L, 1/s | The rule | | Where |")
print("|---|---|---|---|---|---|---|---|---|---|---|")
for r in cond:
    if r["part"] == "B" and not (r["surface"] == "bead spot" and r["L_um"] == "85"):
        c, verdict = call(r)
        print(f"| {r['id']} | {r['surface']} | {num(r['L_um'])} | {num(r['shear_per_s'])} | {num(r['tf_per_um2'])} | {r['sign']} | {r['outcome']} | "
              f"{K * float(r['L_um']):.1f} | {c} | {verdict} | {r['where']} |")
