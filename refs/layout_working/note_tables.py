# The tables of refs/layout_prediction.md, cut from the files of this folder, so that every number in
# them can be traced.
#
#   python3 -I -B note_tables.py                      prints the tables, each under its name
#   python3 -I -B note_tables.py check <note.md>      says whether each stands in the note as printed
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def lines(name):
    with open(os.path.join(HERE, name)) as io:
        return [l.rstrip("\n") for l in io]


def between(ls, first, last):
    "The lines from the one that starts with `first` to the one that starts with `last`, both included."
    i = next(k for k, l in enumerate(ls) if l.startswith(first))
    j = next(k for k in range(i, len(ls)) if ls[k].startswith(last))
    return ls[i:j + 1]


def tables():
    t = {}
    jl = lines("layouts_julia.txt")
    t["the layouts (Part 1)"] = between(jl, "  layout  vessels", "  tissue      ")
    t["the shear rates"] = between(jl, "the 3446 shear rates", "the 3446 shear rates")
    for ox in ("default", "measured"):
        f = lines("forecast/forecast_%s.txt" % ox)
        part3 = between(f, "  TF length  threshold", "  600 ")
        part4 = between(f, "  TF length  vessels blocked", "  600 ")
        if ox == "default":            # these need no oxygen and are the same in both files
            t["the rule on the vessels (Part 3, first columns)"] = [l[:63].rstrip() for l in part3]
            t["vessels blocked, layout by layout"] = between(f, "layout by layout: vessels blocked", "  12 ")
            t["what a section cannot show (Part 4, first columns)"] = [l[:82].rstrip() for l in part4]
        t["%s: every vessel open (Part 2)" % ox] = between(f, "  layout  tissue necrotic", "  the layouts taken together")
        t["%s: the rule on the tissue (Part 3, last columns)" % ox] = [(l[:13] + l[64:]).rstrip() for l in part3] + between(f, "  (with every vessel open", "  (with every vessel open")
        t["%s: tissue necrotic, layout by layout" % ox] = between(f, "layout by layout: tissue necrotic", "  12 ")
        t["%s: where clotting kills (Part 4, last columns)" % ox] = [(l[:13] + l[83:]).rstrip() for l in part4[:2] + part4[3:]]    # no row "none"
    return t


if __name__ == "__main__":
    t = tables()
    if len(sys.argv) > 2 and sys.argv[1] == "check":
        with open(sys.argv[2]) as io:
            note = [l.rstrip("\n") for l in io]
        bad = 0
        for name, block in t.items():
            want = ["    " + l if l else "" for l in block]
            found = any(note[i:i + len(want)] == want for i in range(len(note) - len(want) + 1))
            bad += not found
            print("%-9s %s (%d lines)" % ("in note" if found else "MISSING", name, len(block)))
        print("%d of %d tables stand in the note as printed" % (len(t) - bad, len(t)))
        sys.exit(1 if bad else 0)
    for name, block in t.items():
        print("=== " + name)
        print("\n".join(block))
