#!/usr/bin/env python3
"""Per-array GG and pentamer data for the Pentamer Ladder Viewer.

One line per repeat plus its following spacer, on the effector strand.
Every GG in the array is reported with whether it fits GGYNN and YNNGG,
and whether it sits in a 5-nt ladder in each frame.

Usage: pentamer_ladder_data.py GB_DIR OUT_JSON
"""
import glob
import json
import re
import sys
from Bio import SeqIO

Y = "CT"


def load(path):
    r = SeqIO.read(path, "genbank")
    s = str(r.seq).upper()
    region = [f for f in r.features if f.type == "repeat_region"][0]
    a0, a1 = int(region.location.start), int(region.location.end)
    reps, sps = [], []
    for f in r.features:
        note = " ".join(f.qualifiers.get("note", []))
        if f.type == "repeat_unit":
            m = re.search(r"direct repeat (R\d+)", note)
            if m:
                reps.append((int(f.location.start), int(f.location.end), m.group(1)))
        elif f.type == "misc_feature":
            m = re.search(r"spacer (S\d+)", note)
            if m:
                sps.append((int(f.location.start), int(f.location.end), m.group(1)))
    return r, s, a0, a1, sorted(reps), sorted(sps)


def record(path):
    r, s, a0, a1, reps, sps = load(path)
    name = path.split("/")[-1][:-3].split("_")
    gg = [i for i in range(a0, a1) if s[i:i + 2] == "GG"]
    y2 = {i for i in gg if i + 2 < len(s) and s[i + 2] in Y}
    y3 = {i for i in gg if i >= 3 and s[i - 3] in Y}

    def ladders(units):
        """units in a 5-nt chain, and the longest chain"""
        best, member = 0, set()
        for u in sorted(units):
            if u - 5 in units:
                continue
            chain = [u]
            while chain[-1] + 5 in units:
                chain.append(chain[-1] + 5)
            best = max(best, len(chain))
            if len(chain) > 1:
                member.update(chain)
        return best, member

    run2, lad2 = ladders(y2)
    run3, lad3 = ladders(y3)
    # A G in the second N beside the next GG (GGYNGGG) is not a short unit: the ladder
    # is intact and only looks like a 4-nt step. Same exclusion for the 6-nt control.
    s4 = [i for i in sorted(y2) if s[i + 4:i + 6] == "GG" and s[i + 6:i + 7] != "G"]
    s5 = [i for i in sorted(y2) if s[i + 5:i + 7] == "GG"]
    s6 = [i for i in sorted(y2) if s[i + 6:i + 8] == "GG" and s[i + 5] != "G"]
    full = lambda i: s[i] in Y and s[i + 3:i + 5] == "GG"
    # YNNGG YNGG YNNGG, with i the first Y
    triads = [i for i in range(a0, a1 - 13)
              if full(i) and s[i + 5] in Y and s[i + 7:i + 9] == "GG" and full(i + 9)]
    lines = []
    for k, (r0, r1, rn) in enumerate(reps):
        end = reps[k + 1][0] if k + 1 < len(reps) else r1
        sp = next((x for x in sps if x[0] >= r1 and x[1] <= end), None)
        lines.append({
            "label": rn, "start": r0 + 1, "rep": r1 - r0, "len": end - r0,
            "spacer": sp[2] if sp else "",
            "lead": s[max(0, r0 - 3):r0], "seq": s[r0:end], "tail": s[end:end + 8],
            "gg": [{"o": i - r0, "p": i + 1, "a": int(i in y2), "b": int(i in y3),
                    "la": int(i in lad2), "lb": int(i in lad3),
                    "s4": int(i in s4), "s6": int(i in s6)}
                   for i in gg if r0 <= i < end],
        })
    return {
        "order": name[0], "rank": name[1], "element": name[-1], "scaffold": name[-2],
        "contig": r.description.split(" ")[0], "n_rep": len(reps),
        "rep_len": max(set(e - b for b, e, _ in reps), key=[e - b for b, e, _ in reps].count),
        "array": [a0 + 1, a1], "gg": len(gg), "ggynn": len(y2), "ynngg": len(y3),
        "run_ggynn": run2, "run_ynngg": run3, "steps": {"4": len(s4), "5": len(s5), "6": len(s6)},
        "triads": len(triads), "triad_at": [i + 1 for i in triads], "lines": lines,
    }


recs = [record(p) for p in sorted(glob.glob(sys.argv[1] + "/*.gb"))]
json.dump(recs, open(sys.argv[2], "w"), separators=(",", ":"))
for x in recs:
    print(x["order"], x["rank"], x["element"], x["scaffold"], "gg", x["gg"], "GGYNN", x["ggynn"], "YNNGG", x["ynngg"],
          "run", x["run_ggynn"], x["run_ynngg"], "steps", x["steps"], "triads", x["triads"],
          "maxline", max(l["len"] for l in x["lines"]), "rep", x["rep_len"])
t = {k: sum(x["steps"][k] for x in recs if x["order"] not in ("07", "08")) for k in "456"}
print("steps, #07 and #08 dropped as copies of #06:", t)
