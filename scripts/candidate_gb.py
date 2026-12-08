#!/usr/bin/env python3
"""Geneious-ready GenBank records for the most Ace Lake-like ladder loci.

One record per candidate contig: the VIPR effector, the neighbouring CDS with
Pfam calls, the ladder footprint, and every unit of the ladder as its own
feature so the register is visible in Geneious rather than inferred.

Colour cannot ride in a GenBank file -- no Geneious Prime 2027.0.1 jar contains
the string ApEinfo (CLAUDE.md §7.7). Geneious colours by annotation TYPE, which
a /note="Geneious type: X" sets, so each class here gets its own toggle.

Feature types follow GenBank/README.md: the effector is a gene+CDS pair named
vipr, characterised neighbours are CDS, uncharacterised ones misc_feature.

Usage: candidate_gb.py SHORTLIST.tsv OUTDIR [N]
  SHORTLIST.tsv: contig, class, dist, run, d_eff columns from the browser build
"""
import json
import os
import subprocess
import sys

sys.path.insert(0, "/groups/doudna/evany/ladderhunt/bin")
import ladder

FNA = "/shared/db/imgvr/v4_IMG_VR_2022-09-20_6/nucleotide/IMGVR_all_nucleotides.fna"
VIPR = "/groups/doudna/evany/acelake_search/profile/vipr_lib.hmm"
PFAM = "/shared/db/pfam/latest/Pfam-A.hmm"
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
W, STEP, GATE = 60, 10, 8
DATE = "06-NOV-2026"


def rc(s):
    return s.translate(COMP)[::-1]


def sh(cmd):
    return subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True)


def read_fasta(path):
    name, buf = None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                yield name, "".join(buf)
            name, buf = line[1:].strip(), []
        else:
            buf.append(line.strip())
    if name:
        yield name, "".join(buf)


def wrap(text, indent=21, limit=79):
    """Wrap to `limit` columns INCLUDING the indent, hard-breaking long tokens.

    FIXED 2026-11-07. The previous version wrapped the payload to a fixed width
    and ignored the `/note="` prefix and the indent sitting in front of the
    first line, so every qualifier overran 80 columns by the length of its own
    key -- 17 to 146 lines per file in the 2026-11-06 candidate build. The
    builder now asserts no line exceeds 80 before it writes.
    """
    body = limit - indent
    assert body > 20, indent
    lines, line = [], ""
    for word in text.split():
        cand = (line + " " + word) if line else word
        if len(cand) > body and line:
            lines.append(line)
            line = word
        else:
            line = cand
    if line:
        lines.append(line)
    out = []
    for l in lines:
        while len(l) > body:
            out.append(l[:body])
            l = l[body:]
        out.append(l)
    return ("\n" + " " * indent).join(out)


def feature(kind, loc, quals):
    s = f"     {kind:<16}{loc}\n"
    for k, v in quals:
        if v is None:
            s += " " * 21 + f"/{k}\n"
        else:
            s += " " * 21 + wrap(f'/{k}="{v}"', 21) + "\n"
    return s


def parse_anchor(label):
    """'G[AC]/[GT]C' -> both halves as (pos4 set, pos5 set)"""
    out = []
    for half in label.split("/"):
        toks, i = [], 0
        while i < len(half):
            if half[i] == "[":
                j = half.index("]", i)
                toks.append(half[i + 1:j])
                i = j + 1
            else:
                toks.append(half[i])
                i += 1
        if len(toks) == 2:
            out.append((toks[0], toks[1]))
    return out


def units_of(seq, anchor, strand):
    """the longest in-register run, trying both halves of the anchor label.

    The label is a reverse-complement pair and the detector scans both strands,
    so which half applies is not recoverable from the label alone. Taking the
    best of the four combinations reproduces the detector's own choice.
    """
    best = (0, None, [], 1)
    s_fwd = seq if strand == 1 else rc(seq)
    for a4, a5 in parse_anchor(anchor):
        for sign, s in ((1, s_fwd), (-1, rc(s_fwd))):
            for ph in range(5):
                hs = {i for i in range(ph, len(s) - 1, 5) if s[i] in a4 and s[i + 1] in a5}
                for p in sorted(hs):
                    if p - 5 in hs:
                        continue
                    chain = [p]
                    while chain[-1] + 5 in hs:
                        chain.append(chain[-1] + 5)
                    if len(chain) > best[0]:
                        best = (len(chain), ph, chain, sign)
    n, ph, chain, sign = best
    if sign == -1:                      # map back to the footprint's own frame
        chain = [len(s_fwd) - p - 5 for p in chain][::-1]
    return n, ph, chain


def main():
    rows = [l.rstrip("\n").split("\t") for l in open(sys.argv[1]) if l.strip()]
    hdr, rows = rows[0], rows[1:]
    ix = {c: i for i, c in enumerate(hdr)}
    outdir = sys.argv[2]
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 10
    os.makedirs(outdir, exist_ok=True)

    seen, want = [], []
    for r in rows:
        c = r[ix["contig_full"]]
        if c not in seen:
            seen.append(c)
            want.append(r)
        if len(seen) >= n:
            break

    names = os.path.join(outdir, "names.txt")
    open(names, "w").write("\n".join(seen) + "\n")
    fna = os.path.join(outdir, "cand.fna")
    sh(f"samtools faidx -r {names} {FNA} > {fna}")
    got = sum(1 for _ in read_fasta(fna))
    assert got == len(seen), f"pulled {got} of {len(seen)}"

    faa = os.path.join(outdir, "cand.faa")
    sh(f"prodigal -p meta -q -i {fna} -a {faa} -o /dev/null")
    sh(f"hmmsearch --domtblout {outdir}/vipr.tbl --cpu 4 -E 1e-3 {VIPR} {faa} > /dev/null")
    sh(f"hmmsearch --cut_ga --domtblout {outdir}/pfam.tbl --cpu 4 {PFAM} {faa} > /dev/null")

    coords, prot = {}, {}
    for name, seq in read_fasta(faa):
        f = name.split("#")
        coords[f[0].strip()] = (int(f[1]), int(f[2]), int(f[3]))
        prot[f[0].strip()] = seq.rstrip("*")

    def best_tbl(path, col=13):
        out = {}
        for line in open(path):
            if line.startswith("#"):
                continue
            f = line.split()
            if len(f) < 14:
                continue
            orf, bits, prof = f[0], float(f[col]), f[3]
            if bits > out.get(orf, (0, ""))[0]:
                out[orf] = (bits, prof)
        return out

    vipr_hit, pfam_hit = best_tbl(f"{outdir}/vipr.tbl"), best_tbl(f"{outdir}/pfam.tbl")
    byrow = {r[ix["contig_full"]]: r for r in want}
    written = []

    for name, seq in read_fasta(fna):
        contig = name.split()[0]
        r = byrow.get(contig)
        if not r:
            continue
        seq = seq.upper()
        short = contig.split("|")[-1]
        fs, fe = int(r[ix["fp_start"]]), int(r[ix["fp_end"]])
        anchor, run = r[ix["cls"]], int(r[ix["run"]])
        strand = -1 if str(r[ix["strand"]]).strip() in ("-", "-1") else 1
        orfs = sorted(((o, c) for o, c in coords.items() if o.rsplit("_", 1)[0] == contig),
                      key=lambda x: x[1][0])

        body = feature("source", f"1..{len(seq)}", [
            ("organism", "uncultured virus"), ("mol_type", "genomic DNA"),
            ("isolation_source", "metagenome"), ("db_xref", "taxon:186617"), ("note", short)])

        for orf, (s0, e0, st) in orfs:
            loc = f"{s0}..{e0}" if st == 1 else f"complement({s0}..{e0})"
            vb, vp = vipr_hit.get(orf, (0, ""))
            pb, pp = pfam_hit.get(orf, (0, ""))
            if vb >= 27:
                body += feature("gene", loc, [("gene", "vipr"), ("note", "Geneious type: vipr")])
                body += feature("CDS", loc, [
                    ("gene", "vipr"), ("product", "candidate VIPR RNA-guided effector"),
                    ("codon_start", 1), ("transl_table", 11),
                    ("note", f"Geneious type: vipr | vipr_lib best-domain {vb:.1f} bits, profile {vp}"),
                    ("inference", f"profile:HMM:vipr_lib:{vp} best-domain {vb:.1f}"),
                    ("translation", prot.get(orf, ""))])
            elif pb:
                body += feature("CDS", loc, [
                    ("product", pp), ("codon_start", 1), ("transl_table", 11),
                    ("note", f"Geneious type: CDS characterised | Pfam {pp} at GA, {pb:.1f} bits"),
                    ("inference", f"profile:HMM:Pfam-A:{pp}"), ("translation", prot.get(orf, ""))])
            else:
                body += feature("misc_feature", loc, [
                    ("product", "hypothetical protein"),
                    ("note", "Geneious type: CDS dark | no Pfam call at GA"),
                    ("translation", prot.get(orf, ""))])

        floc = f"{fs+1}..{fe}" if strand == 1 else f"complement({fs+1}..{fe})"
        body += feature("misc_RNA", floc, [
            ("product", "candidate period-5 guide ladder"),
            ("note", f"Geneious type: ladder | anchor {anchor}, longest run {run} units, "
                     f"grammar distance to Ace Lake {r[ix['x']]}"),
            ("inference", "ladder.py best-of-18 anchor sweep, W=60 step 10, both strands")])

        nunits, ph, chain = units_of(seq[fs:fe], anchor, strand)
        for i, p in enumerate(chain, 1):
            if strand == 1:
                a, b = fs + p + 1, fs + p + 5
                uloc = f"{a}..{b}"
                unit = seq[fs + p:fs + p + 5]
            else:
                a, b = fe - p - 4, fe - p
                uloc = f"complement({a}..{b})"
                unit = rc(seq[fe - p - 5:fe - p])
            body += feature("misc_feature", uloc, [
                ("label", "unit"), ("note", f"Geneious type: ladder unit | {unit}, unit {i} of {nunits}"),
                ("pentamer", unit)])

        defn = (f"{short} -- Ace Lake-like period-5 ladder candidate, "
                f"grammar distance {r[ix['x']]}.")
        head = (f"LOCUS       {short[:16]:<16}{len(seq):>8} bp    DNA     linear   ENV {DATE}\n"
                f"DEFINITION  {wrap(defn, 12)}\n"
                f"ACCESSION   {short[:16]}\nVERSION     {short[:16]}\nKEYWORDS    .\n"
                f"SOURCE      uncultured virus\n  ORGANISM  uncultured virus\n            Viruses.\n"
                f"COMMENT     {wrap('Candidate selected 2026-11-06 by grammar distance to the Ace Lake element. ' + 'Anchor ' + anchor + ', longest period-5 run ' + str(run) + ' units, ' + r[ix['y']] + ' bp from the VIPR effector gene, ' + r[ix['state']] + '. ' + 'Ace Lake sits 0.4997 from its own second assembly, which is the scale for this distance. ' + 'Detector: ladder.py best-of-18 anchor sweep. Not a validated guide array: no transcript, ' + 'no processing and no target has been shown for any locus in this catalogue.', 12)}\n")
        gb = head + "FEATURES             Location/Qualifiers\n" + body + "ORIGIN\n"
        for i in range(0, len(seq), 60):
            chunk = seq[i:i + 60].lower()
            gb += f"{i+1:>9} " + " ".join(chunk[j:j + 10] for j in range(0, len(chunk), 10)) + "\n"
        gb += "//\n"
        bad = [l for l in gb.split("\n") if len(l) > 80]
        assert not bad, f"{short}: {len(bad)} lines over 80 columns, e.g. {bad[0][:90]!r}"
        path = os.path.join(outdir, f"{len(written)+1:02d}_{short}_d{r[ix['x']].replace('.','p')}.gb")
        open(path, "w").write(gb)
        written.append({"file": os.path.basename(path), "contig": short, "d_acelake": r[ix["x"]],
                        "run": run, "anchor": anchor, "units_drawn": nunits,
                        "d_eff_bp": r[ix["y"]], "len": len(seq)})

    json.dump(written, open(os.path.join(outdir, "MANIFEST.json"), "w"), indent=1)
    print(json.dumps(written, indent=1))


if __name__ == "__main__":
    main()
