#!/bin/bash
#SBATCH -J permsw -p standard -c 8 --mem=24G -t 16:00:00
#SBATCH -a 0-49%10 -o logs/psw.%A_%a.log
set -uo pipefail
cd /groups/doudna/evany/arrayevo
FA=/shared/db/imgvr/latest/nucleotide/IMGVR_all_nucleotides.fna
mkdir -p pout
doone () {
  I=$(printf "%03d" $1)
  [ -s pout/c$I.crisprs ] && { echo "skip $I"; return 0; }
  T=/tmp/psw_$I.fna
  samtools faidx $FA -r chunks/c$I > $T 2>/dev/null || { echo "FAIL faidx $I"; return 1; }
  BP=$(grep -v ">" $T | wc -c)
  if [ "$BP" -lt 50000000 ]; then echo "FATAL chunk $I only $BP bp"; rm -f $T; return 9; fi
  minced -minNR 3 -minRL 18 -maxRL 60 -minSL 20 -maxSL 120 $T pout/c$I.crisprs.tmp && mv pout/c$I.crisprs.tmp pout/c$I.crisprs
  rm -f $T
  echo "pchunk $I: $BP bp  arrays $(grep -c ^CRISPR pout/c$I.crisprs)"
}
export -f doone; export FA
seq $((SLURM_ARRAY_TASK_ID*8)) $((SLURM_ARRAY_TASK_ID*8+7)) | parallel -j8 doone {}
echo DONE
