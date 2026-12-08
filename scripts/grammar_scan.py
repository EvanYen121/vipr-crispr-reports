#!/usr/bin/env python3
"""Generalised period-5 grammar scan: screen pass over a whole array corpus.

The 2026-11-03 pipeline hardcodes the unit's last two positions to G,G (YNNGG).
Ace Lake uses G,[AC] instead, so a GG-anchored scan reads a 9-unit ladder as 2
(see FINDINGS_ynngg_corpuswide.md §9). This sweeps every two-position anchor and
reports the best one per array, so the grammar is discovered rather than assumed.

Anchors: the 16 single-base pairs plus the six 2-fold IUPAC classes at position 5
that a fixed base cannot express. The null in null_pass.py takes its maximum over
the same anchor set, so the sweep's multiple testing is paid for there, not here.

Spacers only. Repeats are excluded on purpose: their ladder units carry 2.49 bits
against 3.93 in spacers (§8), so a repeat-side requirement drops real elements
without adding specificity.

Usage: grammar_scan.py WINDOWS.jsonl CORPUS_LABEL OUT.tsv
"""
import json
import sys
from collections import Counter

B = "ACGT"
COMP = str.maketrans("ACGTN", "TGCAN")
TWOFOLD = {"[AC]": "AC", "[AG]": "AG", "[AT]": "AT", "[CG]": "CG", "[CT]": "CT", "[GT]": "GT"}
# (name, phase-4 set, phase-5 set)
ANCHORS = ([(x + y, x, y) for x in B for y in B]
           + [(x + k, x, v) for x in B for k, v in TWOFOLD.items()])
MIN_SPACER = 20
MIN_SPACERS = 3
SCREEN = 6  # report everything at or above this; the null pass only runs higher up


def segs(lab, tag):
    out, s = [], None
    for i, c in enumerate(lab):
        if c == tag and s is None:
            s = i
        elif c != tag and s is not None:
            out.append((s, i))
            s = None
    if s is not None:
        out.append((s, len(lab)))
    return out


def low_complexity(s):
    """An AA or TA microsatellite wins any anchor sweep on composition alone."""
    if len(set(s)) < 4:
        return True
    c2 = Counter(s[i:i + 2] for i in range(len(s) - 1))
    return max(c2.values()) / (len(s) - 1) >= 0.25


def best_run(seq, s4, s5):
    """longest run of the anchor at exactly 5 nt spacing, with its phase"""
    best, bphase = 0, None
    for ph in range(5):
        hits = {i for i in range(ph, len(seq) - 1, 5) if seq[i] in s4 and seq[i + 1] in s5}
        for p in hits:
            if p - 5 in hits:
                continue
            n = 1
            while p + 5 * n in hits:
                n += 1
            if n > best:
                best, bphase = n, ph
    return best, bphase


def scan_spacers(spacers):
    """best anchor across all spacers and both strands"""
    out = {}
    for name, s4, s5 in ANCHORS:
        run, ph, where = 0, None, -1
        for i, sp in enumerate(spacers):
            for strand, x in ((1, sp), (-1, sp.translate(COMP)[::-1])):
                r, p = best_run(x, s4, s5)
                if r > run:
                    run, ph, where = r, p, i * strand
        out[name] = (run, ph, where)
    return out


def purity_of(seq, s4, s5, ph):
    """fraction of in-phase slots that carry the anchor"""
    slots = [i for i in range(ph, len(seq) - 1, 5)]
    if not slots:
        return 0.0
    return sum(seq[i] in s4 and seq[i + 1] in s5 for i in slots) / len(slots)


def main():
    src, label, out = sys.argv[1], sys.argv[2], sys.argv[3]
    kept = dropped = short = 0
    with open(out, "w") as fh:
        fh.write("id\tcorpus\tnsp\tspacer_nt\tanchor\trun\tphase\tgg_run\tgac_run\tpurity\n")
        for line in open(src):
            d = json.loads(line)
            seq, lab = d["seq"].upper(), d["lab"]
            sp = [seq[a:b] for a, b in segs(lab, "S") if b - a >= MIN_SPACER]
            if len(sp) < MIN_SPACERS:
                short += 1
                continue
            sp = [s for s in sp if not low_complexity(s)]
            if len(sp) < MIN_SPACERS:
                dropped += 1
                continue
            res = scan_spacers(sp)
            name = max(res, key=lambda k: res[k][0])
            run, ph, where = res[name]
            if run < SCREEN:
                continue
            s4, s5 = next((a, b) for n, a, b in ANCHORS if n == name)
            win = sp[abs(where)]
            if where < 0:
                win = win.translate(COMP)[::-1]
            kept += 1
            fh.write(f"{d['id']}\t{label}\t{len(sp)}\t{sum(map(len, sp))}\t{name}\t{run}\t{ph}\t"
                     f"{res['GG'][0]}\t{res['G[AC]'][0]}\t{purity_of(win, s4, s5, ph):.3f}\n")
    print(f"{label}: kept {kept} at run>={SCREEN}, dropped {dropped} low-complexity, "
          f"{short} with <{MIN_SPACERS} usable spacers", flush=True)


if __name__ == "__main__":
    main()
