#!/usr/bin/env python3
"""Independent check of label_all_ynngg.py output. No regex in the motif scan.

Usage: check_all_ynngg.py SOURCE_DIR OUTPUT_DIR
"""
import sys
from collections import Counter
from pathlib import Path

from Bio import SeqIO

COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}


def rc(s):
    return "".join(COMP[b] for b in reversed(s))


def is_motif(w):
    return w[0] in "CT" and w[3] == "G" and w[4] == "G"


def brute(seq):
    hits = set()
    for i in range(len(seq) - 4):
        w = seq[i:i + 5]
        if is_motif(w):
            hits.add((i, 1))
        if is_motif(rc(w)):
            hits.add((i, -1))
    return hits


def main():
    src_dir, out_dir = Path(sys.argv[1]), Path(sys.argv[2])
    total = Counter()
    bad = 0
    files = sorted(src_dir.glob("*.gb"))
    assert len(files) == 10, len(files)
    for src_path in files:
        out_path = out_dir / src_path.name
        src = SeqIO.read(src_path, "genbank")
        out = SeqIO.read(out_path, "genbank")
        seq = str(out.seq).upper()
        errs = []
        if str(src.seq) != str(out.seq):
            errs.append("sequence changed")
        n = len(src.features)
        for a, b in zip(src.features, out.features[:n]):
            if (a.type, str(a.location), a.qualifiers) != (b.type, str(b.location), b.qualifiers):
                errs.append(f"original feature changed: {a.type} {a.location}")
        new = out.features[n:]
        got = Counter((int(f.location.start), f.location.strand) for f in new)
        if max(got.values()) > 1:
            errs.append("duplicate feature")
        want = brute(seq)
        if set(got) != want:
            errs.append(f"hit set differs: {len(set(got) - want)} extra, {len(want - set(got))} missing")
        region = [f for f in src.features if f.type == "repeat_region"][0]
        a0, a1 = int(region.location.start), int(region.location.end)
        types = Counter()
        for f in new:
            s, e = int(f.location.start), int(f.location.end)
            word = str(f.extract(out.seq)).upper()
            if e - s != 5 or not is_motif(word):
                errs.append(f"not YNNGG at {f.location}: {word}")
            if f.qualifiers["pentamer"][0] != word:
                errs.append(f"pentamer mismatch at {f.location}")
            gtype = f.qualifiers["note"][0]
            if not gtype.startswith("Geneious type: "):
                errs.append("type note is not first")
            gtype = gtype[len("Geneious type: "):]
            expect = ("YNNGG" if f.location.strand == 1 else "YNNGG rev") + (
                " array" if (s < a1 and e > a0) else " flank")
            if gtype != expect:
                errs.append(f"wrong type at {f.location}: {gtype}")
            seg = f.qualifiers["segment"][0]
            if gtype.endswith("array") and (seg == "flank" or seg.endswith(" ")):
                errs.append(f"bad segment at {f.location}: {seg!r}")
            types[gtype] += 1
        src_text, out_text = src_path.read_text(), out_path.read_text()
        lines = out_text.split("\n")
        first = next(i for i, l in enumerate(lines) if '/label="YNNGG"' in l) - 1
        origin = next(i for i, l in enumerate(lines) if l.startswith("ORIGIN"))
        c0 = next(i for i, l in enumerate(lines) if "YNNGG ANNOTATION 2026-11-06" in l) - 1
        c1 = next(i for i, l in enumerate(lines) if l.startswith("FEATURES"))
        stripped = "\n".join(lines[:c0] + lines[c1:first] + lines[origin:])
        if stripped != src_text:
            errs.append("original text not preserved byte for byte")
        added = lines[c0:c1] + lines[first:origin]
        if max(len(l) for l in added) > 80:
            errs.append(f"added line over 80 columns: {max(len(l) for l in added)}")
        stacked = sum(1 for f in new if "stacked" in f.qualifiers["note"][2])
        print(src_path.name[:30].ljust(31), "OK " if not errs else "FAIL", len(new), dict(types), "stacked", stacked)
        for e in errs[:5]:
            print("   ", e)
        bad += bool(errs)
        total.update(types)
    print("TOTAL", sum(total.values()), dict(total), "failed files:", bad)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
