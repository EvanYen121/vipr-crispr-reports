#!/usr/bin/env python3
"""Label every YNNGG in a folder of GenBank records for Geneious.

Every 5-nt window matching YNNGG gets its own feature, on both strands, with
overlapping ("stacked") hits kept. The 2026-11-04 annotation tiled one register
per array, so it missed anything out of that register. This one does not tile.

Record text is spliced, not rewritten: every original byte stays, and the new
features go in just before ORIGIN.

Geneious reads /note="Geneious type: X" as annotation type X, which gives each
class its own toggle and colour. Colour cannot be carried in the file: no
Geneious 2027.0.1 jar references ApEinfo_fwdcolor.

Usage: label_all_ynngg.py IN_DIR OUT_DIR
"""
import csv
import re
import sys
from pathlib import Path

from Bio import SeqIO

# Lookahead so overlapping hits are all reported. A plain finditer drops them.
# Contig N is allowed at the two motif N positions, where any base fits.
PLUS = re.compile(r"(?=([CT][ACGTN]{2}GG))")
MINUS = re.compile(r"(?=(CC[ACGTN]{2}[AG]))")
COMP = str.maketrans("ACGTN", "TGCAN")
DATE = "2026-11-06"


def revcomp(s):
    return s.translate(COMP)[::-1]


def segments(record):
    """Repeat and spacer intervals as (start, end, name), 0-based half-open."""
    segs = []
    for f in record.features:
        note = " ".join(f.qualifiers.get("note", []))
        m = None
        if f.type == "repeat_unit":
            m = re.search(r"direct repeat (R\d+)", note)
        elif f.type == "misc_feature":
            m = re.search(r"spacer (S\d+)", note)
        if m:
            segs.append((int(f.location.start), int(f.location.end), m.group(1)))
    return sorted(segs)


def classify(start, end, array, segs):
    """Return (in_array, segment label) for a hit at [start, end)."""
    a0, a1 = array
    if end <= a0 or start >= a1:
        return False, "flank"
    names = [n for s, e, n in segs if start < e and end > s]
    if start < a0 or end > a1:
        return True, "array edge " + "/".join(names)
    if len(names) == 1:
        kind = "repeat" if names[0].startswith("R") else "spacer"
        return True, f"{kind} {names[0]}"
    return True, "junction " + "/".join(names)


def find_hits(seq, array, segs):
    hits = []
    for strand, pattern in (("+", PLUS), ("-", MINUS)):
        for m in pattern.finditer(seq):
            start = m.start()
            window = m.group(1)
            pent = window if strand == "+" else revcomp(window)
            in_array, seg = classify(start, start + 5, array, segs)
            hits.append(dict(start=start, end=start + 5, strand=strand,
                             pent=pent, in_array=in_array, seg=seg, stacked=0))
    for strand in "+-":
        same = [h for h in hits if h["strand"] == strand]
        for i, h in enumerate(same):
            for other in same[i + 1:i + 5]:
                if other["start"] < h["end"]:
                    h["stacked"] += 1
                    other["stacked"] += 1
    return sorted(hits, key=lambda h: (h["start"], h["strand"]))


def feature_text(h):
    span = f"{h['start'] + 1}..{h['end']}"
    loc = span if h["strand"] == "+" else f"complement({span})"
    prefix = "YNNGG" if h["strand"] == "+" else "YNNGG rev"
    gtype = f"{prefix} {'array' if h['in_array'] else 'flank'}"
    strand = "effector" if h["strand"] == "+" else "reverse"
    note = f"{h['pent']}, {strand}, {h['seg']}"
    if h["stacked"]:
        note += f", stacked with {h['stacked']}"
    q = " " * 21
    return (f"     {'misc_feature':<16}{loc}\n"
            f'{q}/label="YNNGG"\n'
            f'{q}/note="Geneious type: {gtype}"\n'
            f'{q}/note="Geneious name: YNNGG"\n'
            f'{q}/note="{note}"\n'
            f'{q}/pentamer="{h["pent"]}"\n'
            f'{q}/segment="{h["seg"]}"\n')


COMMENT = """
            YNNGG ANNOTATION {date}: every 5-nt match to YNNGG (Y=C/T),
            both strands, overlapping hits kept, no register imposed.
            Types: YNNGG array, YNNGG flank (effector strand);
            YNNGG rev array, YNNGG rev flank (reverse strand).
            Array = touches the repeat_region.
"""


def annotate(path, out_dir):
    record = SeqIO.read(path, "genbank")
    seq = str(record.seq).upper()
    region = [f for f in record.features if f.type == "repeat_region"]
    assert len(region) == 1, path
    array = (int(region[0].location.start), int(region[0].location.end))
    segs = segments(record)
    hits = find_hits(seq, array, segs)

    text = path.read_text()
    head, sep, rest = text.partition("\nFEATURES ")
    assert sep, path
    body, sep2, tail = rest.partition("\nORIGIN")
    assert sep2, path
    new = (head + "\n" + COMMENT.format(date=DATE).rstrip("\n") + sep + body + "\n"
           + "".join(feature_text(h) for h in hits).rstrip("\n") + sep2 + tail)
    (out_dir / path.name).write_text(new)
    return record, seq, array, hits


def summary_row(path, record, seq, array, hits):
    def n(strand, in_array):
        return [h for h in hits if h["strand"] == strand and h["in_array"] == in_array]

    pa, pf, ma, mf = n("+", True), n("+", False), n("-", True), n("-", False)
    array_nt = array[1] - array[0]
    flank_nt = len(seq) - array_nt
    stem = path.stem.split("_")
    return {
        "order": stem[0], "evo2_rank": stem[1], "contig": record.description.split(" ")[0],
        "element": stem[-1], "scaffold": stem[-2],
        "record_nt": len(seq), "array": f"{array[0] + 1}..{array[1]}", "array_nt": array_nt,
        "array_plus": len(pa),
        "in_repeat": sum(h["seg"].startswith("repeat") for h in pa),
        "in_spacer": sum(h["seg"].startswith("spacer") for h in pa),
        "repeat_spacer_junction": sum(h["seg"].startswith("junction") for h in pa),
        "array_edge": sum(h["seg"].startswith("array edge") for h in pa),
        "stacked_hits": sum(h["stacked"] > 0 for h in pa),
        "CnnGG": sum(h["pent"][0] == "C" for h in pa),
        "TnnGG": sum(h["pent"][0] == "T" for h in pa),
        "array_plus_per_kb": round(1000 * len(pa) / array_nt, 1),
        "flank_plus_per_kb": round(1000 * len(pf) / flank_nt, 1),
        "array_rev": len(ma), "flank_plus": len(pf), "flank_rev": len(mf),
        "total_features_added": len(hits),
    }


def main():
    in_dir, out_dir = Path(sys.argv[1]), Path(sys.argv[2])
    out_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for path in sorted(in_dir.glob("*.gb")):
        record, seq, array, hits = annotate(path, out_dir)
        rows.append(summary_row(path, record, seq, array, hits))
    with open(out_dir / "SUMMARY.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print("\t".join(str(v) for v in r.values()))


if __name__ == "__main__":
    main()
