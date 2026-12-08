#!/bin/bash
#SBATCH -J enrich -p standard -c 32 --mem=64G -t 3:00:00 -o logs/enrich.%j.log
set -uo pipefail
cd /groups/doudna/evany/arrayevo
python3 - <<'PY'
import json, random
random.seed(4)
five=set(json.load(open("five_ctgs.json")))
allc=[l.split(":")[0] for l in open("imgvr_regions.txt")]
short={c.split("|")[-1]:c for c in allc}
tgt=[short[c] for c in five if c in short]
rest=[v for k,v in short.items() if k not in five]
ctrl=random.sample(rest, min(1500,len(rest)))
open("enr_case.txt","w").write("\n".join(tgt)+"\n")
open("enr_ctrl.txt","w").write("\n".join(ctrl)+"\n")
print("case %d  control %d"%(len(tgt),len(ctrl)))
PY
for s in case ctrl; do
  samtools faidx /shared/db/imgvr/latest/nucleotide/IMGVR_all_nucleotides.fna -r enr_$s.txt > enr_$s.fna 2>/dev/null
  prodigal -i enr_$s.fna -a enr_$s.faa -p meta -q -o /dev/null
  hmmsearch --cpu 32 -E 1e-5 --tblout enr_$s.tbl /groups/doudna/evany/acelake_search/profile/vipr_lib.hmm enr_$s.faa > /dev/null 2>&1
  NC=$(grep -c '>' enr_$s.fna); NP=$(grep -c '>' enr_$s.faa)
  NH=$(grep -v '^#' enr_$s.tbl | awk '{print $1}' | sort -u | wc -l)
  NCH=$(grep -v '^#' enr_$s.tbl | awk '{print $1}' | sed 's/_[0-9]*$//' | sort -u | wc -l)
  echo "SET=$s contigs=$NC proteins=$NP vipr_proteins=$NH vipr_contigs=$NCH"
done
echo DONE
