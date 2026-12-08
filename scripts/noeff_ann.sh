#!/bin/bash
#SBATCH -J noeffann -p standard -c 32 --mem=64G -t 4:00:00 -o logs/noeffann.%j.log
set -uo pipefail
cd /groups/doudna/evany/arrayevo
python3 - <<'PY'
import json
want=set(json.load(open("noeff_ctgs.json")))
names=[]
for fai,src in [("/shared/db/imgvr/latest/nucleotide/IMGVR_all_nucleotides.fna.fai","VR"),
                ("/shared/db/imgpr/latest/nucleotide/IMGPR_all_nucleotides.fna.fai","PR")]:
    try:
        for l in open(fai):
            n=l.split("\t")[0]
            if n.split("|")[-1] in want:
                names.append((src,n))
    except FileNotFoundError:
        print("missing",fai)
got={n.split("|")[-1] for _,n in names}
print("matched %d of %d"%(len(got),len(want)))
print("MISSING:", sorted(want-got))
open("noeff_names_VR.txt","w").write("\n".join(n for s,n in names if s=="VR")+"\n")
open("noeff_names_PR.txt","w").write("\n".join(n for s,n in names if s=="PR")+"\n")
PY
: > noeff.fna
[ -s noeff_names_VR.txt ] && samtools faidx /shared/db/imgvr/latest/nucleotide/IMGVR_all_nucleotides.fna -r noeff_names_VR.txt >> noeff.fna 2>/dev/null
[ -s noeff_names_PR.txt ] && samtools faidx /shared/db/imgpr/latest/nucleotide/IMGPR_all_nucleotides.fna -r noeff_names_PR.txt >> noeff.fna 2>/dev/null
echo "contigs $(grep -c '>' noeff.fna)  bp $(grep -v '>' noeff.fna | tr -d '\n' | wc -c)"
prodigal -i noeff.fna -a noeff.faa -d noeff.ffn -p meta -q -f gff -o noeff.gff
echo "proteins $(grep -c '>' noeff.faa)"
hmmsearch --cpu 32 -E 1e-3 --tblout noeff.vipr.tbl /groups/doudna/evany/acelake_search/profile/vipr_lib.hmm noeff.faa > /dev/null 2>&1
hmmsearch --cpu 32 -E 1e-4 --tblout noeff.pfam.tbl /shared/db/pfam/latest/Pfam-A.hmm noeff.faa > /dev/null 2>&1
echo "vipr $(grep -vc '^#' noeff.vipr.tbl)  pfam $(grep -vc '^#' noeff.pfam.tbl)"
echo DONE
