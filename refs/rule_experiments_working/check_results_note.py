"""Checks refs/rule_experiments_results.md, and its paragraph in refs/cmbe_record.md, against the files of this folder.

    python3 -I -B refs/rule_experiments_working/check_results_note.py

1. The saved outputs are what the programs print now.
2. The tables of conditions stand in the note as tables.py prints them.
3. Each number that the note takes from a count stands in the output that it is taken from.
   Each line below pairs words of the note with words of an output; both must be found.
4. A few numbers are worked again from the lists.
5. The same for the section of refs/cmbe_record.md that reports the scoring.

Numbers that the note takes from the papers themselves (sizes, flow rates, page counts) are in
the lists of conditions or in the note alone; they are not checked here. Standard library only.
"""
import csv, os, re, subprocess, sys

here = os.path.dirname(os.path.abspath(__file__))
refs = os.path.dirname(here)
root = os.path.dirname(refs)
read = lambda *p: open(os.path.join(*p), encoding="utf-8").read()
flat = lambda s: re.sub(r"\s+", " ", s)
bad = 0


def say(ok, what):
    global bad
    bad += not ok
    print(("ok         " if ok else "NOT FOUND  ") + what)


# 1. the saved outputs
for prog, args, saved in (("score.py", ["conditions.csv", "points.csv"], "score_output.txt"),
                          ("second_way.py", [], "second_way_output.txt"),
                          ("compare_readings.py", [], "compare_readings_output.txt"),
                          ("tables.py", [], "tables_output.txt")):
    out = subprocess.run([sys.executable, "-I", "-B", os.path.join(here, prog)] + [os.path.join(here, a) for a in args],
                         capture_output=True, text=True, cwd=here)
    say(out.returncode == 0 and out.stdout == read(here, saved), f"{saved} is what {prog} prints now")

note = read(refs, "rule_experiments_results.md")
text = flat(note)

# 2. the tables of conditions
block, name = [], None
for line in read(here, "tables_output.txt").split("\n") + ["TABLE end."]:
    m = re.match(r"TABLE (\w+)\.", line)
    if m:
        if name:
            body = "\n".join(l for l in block if l.strip())
            say(body in note, f"table {name} stands in the note as printed ({body.count(chr(10)) + 1} lines)")
        name, block = m.group(1), []
    else:
        block.append(line)

# 3. the numbers
S, W, C = "score_output.txt", "second_way_output.txt", "compare_readings_output.txt"
pairs = [
    ("Each has 67 conditions", C, "conditions: 67 in reading 1, 67 in reading 2, 67 in the list that is counted"),
    ("No outcome differs and no count of runs differs", C, "classes that differ between the lists: 0; run counts that differ between the two readings: 0"),
    ("The largest difference in a size is 10%", C, "largest difference in a size: 10%"),
    ("and in a shear rate 2.0%", C, "in a shear rate: 2.0%"),
    ("the same call at every one of the 67 conditions", W, "calls that differ, over all 67 rows of the list: 0"),
    ("Not built in: 11 of 11 right, and none of the 11 was seen before", S, "A1, not built in and not seen before: 11 of 11 clear calls right"),
    ("calls all 11 clear conditions that the fit does not build in", S, "A1, not built in: 11 of 11 clear calls right; the rule starts clotting where the experiment had none: 0; the reverse: 0"),
    ("At patch lengths other than 200 um: 4 of 4", S, "A1, patch lengths other than 200 um: 4 of 4 clear calls right"),
    ("Built in: 7 of 7", S, "A1, built in: 7 of 7 clear calls right"),
    ("| 200 um at 25 1/s | 1.12 | on the line; the fitted point, not counted |", S, "the rule's threshold is 1.12 times the point's: on the line; the fitted point, not counted"),
    ("| 400 um at 40 1/s | 1.40 | near the line |", S, "the rule's threshold is 1.40 times the point's: near the line"),
    ("is a factor of 1.40 from the rule's line", W, "A2, threshold point 400 um at 40 1/s: 0.14 L / g = 1.400"),
    ("The power through the two points is 0.68", S, "(200 and 400 um): 0.68"),
    ("every power of the length from 0.21 to 3.10", S, "A3, the powers that the clear outcomes allow: 0.21 to 3.10; 1 (the rule) is inside, 0.95 (the model) is inside: A3 holds"),
    ("above 0.208 and below 3.106", W, "A3, the power of the length in normal pooled plasma: above 0.208 and below 3.106"),
    ("**The mark: agrees in part.**", S, "MARK for part A, npp: agrees in part"),
    ("Without the four runs of Fig. 4 the count is 9 of 9, and the 11 conditions are 9 different pairs", W, "A1, not built in: 9 of 9 right (rule starts where the experiment had none: 0; the reverse: 0); different pairs of length and shear rate among all not built in: 9"),
    ("The rule puts the switch at 286 um there", W, "the rule's TF length at 25 and at 40 1/s: 179 and 286 um"),
    ("**Platelet-rich plasma: 5 of 9 right, and the four misses are one way.**", S, "A1, not built in: 5 of 9 clear calls right; the rule starts clotting where the experiment had none: 0; the reverse: 4"),
    ("2.5 to 2.9 times the rule's 28 1/s, and 2.8 to 3.2 times the paper's own 25 1/s", W, "2.50 to 2.86 times the rule's 28 1/s; against the authors' 25 1/s for plasma: 2.8 to 3.2 times"),
    ("the rule needs 500 to 571 um of TF", W, "the rule's TF length for those shear rates: 500 to 571 um; the patch was 200 um"),
    ("Of the 7 conditions not seen before, 3 are right", S, "A1, not built in and not seen before: 3 of 7 clear calls right"),
    ('this would be "does not agree"', S, "MARK for part A, prp: does not agree"),
    ("1 of 2, and 1 of 2 again in the control without citrate", S, "MARK for part A, whole blood without citrate: too few conditions to mark"),
    ("the rule is right at all four conditions", W, "d. Whole blood, with the clot at 120 1/s read as the blood's own (the authors: 8 to 10 minutes without a patch): 4 of 4 right"),
    ("0.14 L is 2.5, 6.2 and 11.9 1/s", W, "0.14 L for the spots of 18, 44 and 85 um: 2.5, 6.2 and 11.9 1/s; for the planar spot of 86 um: 12.0 1/s"),
    ("It is right at 6 of 17 bead-spot conditions", S, "B0, bead spot, the rule with its own constant: 6 of 17 clear calls right; 11 started above 0.14 L, by a factor of up to 84.0"),
    ("by a factor of up to 84 (1000 against 11.9 1/s)", W, "largest factor above 0.14 L among those that started: 84.03"),
    ("On the planar surface it is right at 3 of 3", S, "B0, planar, the rule with its own constant: 3 of 3 clear calls right"),
    ("**B1, the directions: holds.** 0 of 48 pairs break a statement", S, "B1, the directions: 0 of 48 pairs break a statement: B1 holds"),
    ("powers of the size above 1.93 and none below, so 1 is outside", S, "B2, 8 per um^2: the powers of the size that the clear outcomes allow: 1.93 to not bounded above; 1 is outside"),
    ("**B2, proportional to size: fails.**", S, "B2 fails"),
    ("would give the 18 um spot more than 212 1/s", W, "more than 212 1/s for the 18 um spot"),
    ("still started at 500 1/s, and the power is above 1.48", W, "power of the size above 1.48 and below no limit"),
    ("no power law separates the outcomes", S, "B3, the powers of the TF content, with the size to the first power: no power on the grid separates the outcomes; 3/2 is outside, 3 is outside: B3 fails"),
    ("the power of the size left free: 0.31 to 0.69 (by the second way: above 0.301 and below 0.699)", W, "B3, power of the size left free: power of the TF content above 0.301 and below 0.699"),
    ("the power of the size left free: 0.31 to 0.69", S, "with the power of the size left free: 0.31 to 0.69"),
    ("the range with the size to the first power is the same 0.31 to 0.69", S, "B3, the powers of the TF content, with the size to the first power: 0.31 to 0.69; 3/2 is outside, 3 is outside: B3 fails"),
    ("left out, it is 0.15 to 0.70", W, "power of the TF content above 0.151 and below 0.699"),
    ("| 8 | 1000, the highest that was run | - |", W, "8 per um^2: started up to 1000 1/s, the highest that was run"),
    ("| 0.8 | 250 | 500 |", W, "0.8 per um^2: started up to 250 1/s, not at 500 1/s"),
    ("| 0.08 | 100 | 250 |", W, "0.08 per um^2: started up to 100 1/s, not at 250 1/s"),
    ("by less than 5 times (0.08 to 0.8) and by more than 2 times (0.8 to 8). The 3/2 power says 31.6 times", W, "by less than 5 times (0.08 to 0.8) and by more than 2 times (0.8 to 8); the 3/2 power says 31.6 times"),
    ("**The mark for Part B: does not agree.**", S, "MARK for part B: does not agree"),
    ("On thrombin alone B1 holds (0 of 45 pairs), B2 is not measured and B3 fails", S, "B1, the directions: 0 of 45 pairs break a statement: B1 holds"),
    ("B2 is not measured and B3 fails", S, "B2 not measured"),
    ("less than 0.0194 molecules of TF per um^2, and those that did not start need 1.09 or more (28.5 or more with the planar conditions added)", W, "B4, bead spots: the conditions that started need r0 below 0.0194; those that did not need r0 of 1.0916 or more: no r0 can do both"),
    ("(28.5 or more with the planar conditions added)", W, "those that did not need r0 of 28.5183 or more: no r0 can do both"),
    ("cannot hold this experiment", S, "B4, bead spots: no TF content r0 satisfies every clear condition: the model's form cannot hold the experiment"),
    ('"0.08 fmol/cm2", which is 0.48 molecules per um^2', W, "0.08 fmol/cm^2 = 0.48"),
    ('"between 0.3 and 8 pmol/m2", which is 0.18 to 4.8 molecules per um^2', W, "0.3, 0.5 and 8 pmol/m^2 = 0.18, 0.30 and 4.8"),
    ("at 805, 25.5 and 0.8 1/s for 8, 0.8 and 0.08 per um^2", W, "805 1/s at 8, 25.5 1/s at 0.8, 0.805 1/s at 0.08"),
    ("it calls 10 of 17 bead-spot conditions right, with misses both ways (it starts clotting once where the experiment had none, and 6 times the reverse)", W, "bead spots: 10 of 17 right (the form starts where the experiment had none: 1; the reverse: 6)"),
    ("0.48 is 25 times above the largest r0 that the conditions that started allow, and 2.3 times below the smallest that the others allow (59 times with the planar conditions)", W, "r0 = 0.48 is 25 times above the largest r0 that the conditions that started allow (0.0194), and 2.3 times below the smallest that the others allow (1.09); 59 times with the planar conditions (28.5)"),
    ("Those spots carried 31 to 83 times 0.48 per um^2", W, "the planar spots carried 14.7 and 40 per um^2: 31 and 83 times r0"),
    ("starts clotting on them up to 2029 1/s and is wrong at 3 of 3", W, "and for the planar spot of 86 um with 14.7 per um^2: 2029 1/s; no fibrin was seen there at 20 1/s"),
    ("is wrong at 3 of 3", W, "planar: 0 of 3 right (the form starts where the experiment had none: 3; the reverse: 0)"),
    ("a ratio of 8.0 and 10.0 um s, and the rule's is 7.14", W, "8.0 and 10.0 um s; the rule's: 7.14 um s"),
    ("8 times higher, at 160 to 240 1/s", W, "at 8 times that of the others: 160 to 240 1/s; they did not start at 70 or at 114 1/s"),
    ("power below 0.90, or below 0.74 with the authors' 25 1/s", W, "would then be below 0.90 (below 0.74 with the authors' 25 1/s)"),
    ("362 um (clot), 390 um (none) and 412 um (clot)", W, "(362 clot, 390 none, 412 clot)"),
    ("A1 is 13 of 14", W, "A1, not built in: 13 of 14 right (rule starts where the experiment had none: 1; the reverse: 0); power of the length: no power separates the outcomes"),
    ("| 25 | 179 | 200 um, plasma |", W, "the rule's TF length at 25 and at 40 1/s: 179 and 286 um; the experiment's: 200 and about 400 um"),
    ("| 70 to 80 | 500 to 571 | 200 um, platelet-rich plasma |", W, "started up to 70 1/s, not at 80 1/s"),
    ('"350 um of TF" would read 122 to 140 um', W, "the abstract's 350 um of TF would read 122 to 140 um"),
    ("the abstract's 350 um of TF in a 20 um vessel stands for 63.0 1/s", os.path.join(root, "expected", "step3_array_140_cv0.7.txt"), "  350        63.0 "),
    ('clots "up to about 60 to 70 1/s" on this patch', os.path.join(refs, "cmbe_record.md"), "clots up to about 60 to 70 1/s"),
    ("The model starts within seconds (`refs/step2_notes.md`, section 9)", os.path.join(refs, "rule_experiments_prediction.md"), "The model is known to start within seconds where experiments report minutes (`refs/step2_notes.md`, section 9)"),
]
for words, source, found in pairs:
    src = flat(read(source if os.path.isabs(source) else os.path.join(here, source)))
    say(words in text and flat(found) in src, f"{words[:70]}{'...' if len(words) > 70 else ''}   [{os.path.basename(source)}]")

# 4. numbers worked from the lists
two = {r["id"]: r for r in csv.DictReader(open(os.path.join(here, "reading_2_pixels_and_text.csv"), newline=""))}
one = {r["id"]: r for r in csv.DictReader(open(os.path.join(here, "reading_1_by_eye.csv"), newline=""))}
times = [int(t) for k in two if k[0] == "A" and int(k[1:]) <= 12 for t in re.findall(r"\d+", two[k]["time_s"])]
say(f"it took {min(times)} to {max(times)} s at the patch (Fig. 2)" in text, f"the clot times of plasma in Fig. 2: {min(times)} to {max(times)} s, {len(times)} markers that clotted")
say("approximately 210" in two["A17"]["time_s"] and "about 210 s after a rinse" in text and two["A19"]["time_s"] == "100" and "and 100 s after" in text, "the two clot times of the supplement's controls")
say("155" in two["W01"]["time_s"] and "565" in one["W02"]["time_s"] and "575" in two["W02"]["time_s"] and "(565 s by eye, 575 s from the pixels)" in text, "whole blood: about 155 s, and 565 and 575 s in the two readings")
say("551" in two["B20"]["time_s"] and "a lag of 551 s" in text, "the fibrin lag on the 85 um spot at 1000 1/s and 8 per um^2")
runs = lambda ids: sum(int(re.search(r"of (\d+)", two[i]["started_of_runs"]).group(1)) for i in ids)
c, d = runs(["A01", "A02", "A03", "A04", "A05", "A06"]) + 2, runs(["A08", "A09", "A10", "A11", "A12"]) + 1     # the 200 um patch at 40 1/s: 2 markers in Fig. 2C, 1 in Fig. 2D
say(f"{c} markers in one plot and {d} in the other" in text and runs(["A07"]) == 3, f"the markers of Fig. 2C and 2D: {c} and {d}")
j = [abs(float(a) - float(b)) for a, b in re.findall(r"mm/s: ([\d.]+) against (\d+)", read(here, W))]
say(len(j) == 6 and max(j) <= 0.2 and "satisfy 8 U / d to 0.2 1/s" in text, f"the table of Shen et al.: 8 U / d is within {max(j):.2f} 1/s of the printed shear rate in {len(j)} rows")
say(abs(570 / 60 - 9.5) < 1e-9 and "570 s is 9.5 minutes" in text, "570 s is 9.5 minutes")

# 5. the section of the record
record = flat(read(refs, "cmbe_record.md").split("### The clotting rule against two published flow experiments (1 January 2027)")[1])
for words, source, found in [
    ('the mark is "agrees in part"', S, "MARK for part A, npp: agrees in part"),
    ("calls all 11 clear conditions that the fit does not build in", S, "A1, not built in: 11 of 11 clear calls right"),
    ("4 of them at patch lengths that the fit does not touch", S, "A1, patch lengths other than 200 um: 4 of 4 clear calls right"),
    ("a factor of 1.40 from the one threshold", S, "the rule's threshold is 1.40 times the point's: near the line"),
    ("about 400 um at 40 1/s where the rule has 286 um", W, "the rule's TF length at 25 and at 40 1/s: 179 and 286 um"),
    ("up to 70 1/s and not at 80 1/s, which is 2.5 to 2.9 times the rule's 28 1/s", W, "started up to 70 1/s, not at 80 1/s: 2.50 to 2.86 times the rule's 28 1/s"),
    ("the rule is right at 5 of 9 conditions there", S, "A1, not built in: 5 of 9 clear calls right"),
    ("Whole blood was run at two shear rates, too few to mark", S, "MARK for part A, whole blood: too few conditions to mark"),
    ('the mark is "does not agree"', S, "MARK for part B: does not agree"),
    ("up to 84 times higher than 0.14 L, and the rule is right at 6 of 17 conditions", S, "B0, bead spot, the rule with its own constant: 6 of 17 clear calls right; 11 started above 0.14 L, by a factor of up to 84.0"),
    ("(0 of 48 pairs broken)", S, "B1, the directions: 0 of 48 pairs break a statement: B1 holds"),
    ("(a power above 1.93)", S, "B2, 8 per um^2: the powers of the size that the clear outcomes allow: 1.93 to not bounded above; 1 is outside"),
    ("(between 0.31 and 0.69)", S, "with the power of the size left free: 0.31 to 0.69"),
    ("the rule's call is right at 3 of 3", S, "B0, planar, the rule with its own constant: 3 of 3 clear calls right"),
    ("would make it 2.5 to 2.9 times shorter", W, "2.50 to 2.86 times the rule's 28 1/s"),
    ("needs 1.1 to 1.4 times the rule's length", W, "A2, threshold point 200 um at 25 1/s: 0.14 L / g = 1.120"),
    ("needs 1.1 to 1.4 times the rule's length", W, "A2, threshold point 400 um at 40 1/s: 0.14 L / g = 1.400"),
]:
    say(words in record and flat(found) in flat(read(here, source)), f"record: {words[:70]}{'...' if len(words) > 70 else ''}   [{source}]")

print(f"\n{bad} not found" if bad else "\nall found")
sys.exit(1 if bad else 0)
