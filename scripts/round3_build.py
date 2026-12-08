#!/usr/bin/env python3
"""Round 3 fetch list: the never-scanned corpus, spread across families.

Rounds 1 and 2 scanned ~3,460 contigs. FINDINGS_ynngg_corpuswide.md §11.7
records that 80.1% of the 0.50-clustered corpus was never scanned and that the
current data cannot say whether the architecture generalises or the catalogue is
the clustering-sparse tail. Round 2 arm B answered the detection half on 675
representatives but carried no effector annotation, so the architecture tests
(distance gradient, gene adjacency) were not repeated there.

This takes members, not representatives, capped per cluster so no single
collapsed family dominates, and round 3 annotates effectors so the architecture
half can be measured on material round 1 never saw.

Sampling is a declared cap plus a seeded shuffle, never a silent truncation:
every cluster's unscanned count and taken count go to the accounting file.

Usage: round3_build.py   (writes names.txt and build_accounting.json)
"""
import json
import os
import random

random.seed(20261106)

BASE = "/groups/doudna/evany/ladderhunt"
FAI = "/shared/db/imgvr/v4_IMG_VR_2022-09-20_6/nucleotide/IMGVR_all_nucleotides.fna.fai"
LOCI = "/groups/doudna/evany/vipr_reseed/viral_locus_results.tsv"
CLUST = "/groups/doudna/evany/vipr_reseed/uc_i_0.50_cluster.tsv"
R2 = os.path.join(BASE, "round2/out/names.txt")
OUT = os.path.join(BASE, "round3/out")
CAP_PER_CLUSTER = 6       # declared; per-cluster taken vs available is logged
TARGET = 12000            # soft target; the cap binds first


def uvig(name):
    return name.split("|")[0]


def scaf(name):
    p = name.split("|")
    return p[2].split("/")[0] if len(p) > 2 else ""


os.makedirs(OUT, exist_ok=True)

# ---- everything rounds 1 and 2 already scanned
scanned = set()
with open(LOCI) as fh:
    fh.readline()
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) > 3:
            scanned.add(uvig(f[3]))
n_r1 = len(scanned)
if os.path.exists(R2):
    for line in open(R2):
        if line.strip():
            scanned.add(uvig(line.strip()))

# ---- the .fai, one pass
by_uvig, nfai = {}, 0
with open(FAI) as fh:
    for line in fh:
        nm = line.split("\t", 1)[0]
        nfai += 1
        by_uvig.setdefault(uvig(nm), []).append(nm)
assert nfai > 15_000_000, nfai

# ---- cluster map
reps = {}
with open(CLUST) as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) >= 2:
            reps.setdefault(uvig(f[0]), set()).add(uvig(f[1]))

names, log, skipped_no_fai = [], [], 0
for r in sorted(reps):
    avail = sorted(m for m in reps[r] if m not in scanned)
    if not avail:
        continue
    random.shuffle(avail)
    took = []
    for m in avail:
        if len(took) >= CAP_PER_CLUSTER:
            break
        hit = by_uvig.get(m)
        if hit:
            took.append(hit[0])
        else:
            skipped_no_fai += 1
    if took:
        names.extend(took)
        log.append({"rep": r, "cluster_size": len(reps[r]),
                    "unscanned_available": len(avail), "taken": len(took)})

names = sorted(set(names))
assert len(names) == len(set(names))
with open(os.path.join(OUT, "names.txt"), "w") as fh:
    fh.write("\n".join(names) + "\n")

acct = {
    "fai_lines": nfai,
    "round1_scanned_uvigs": n_r1,
    "rounds_1_2_scanned_uvigs": len(scanned),
    "total_0.50_clusters": len(reps),
    "clusters_contributing": len(log),
    "cap_per_cluster_DECLARED": CAP_PER_CLUSTER,
    "soft_target_DECLARED": TARGET,
    "unscanned_members_available": sum(x["unscanned_available"] for x in log),
    "taken": len(names),
    "members_absent_from_fai": skipped_no_fai,
    "clusters_capped_out": sum(1 for x in log if x["unscanned_available"] > x["taken"]),
}
with open(os.path.join(OUT, "build_accounting.json"), "w") as fh:
    json.dump({**acct, "per_cluster": log}, fh, indent=1)
print(json.dumps(acct, indent=1))
