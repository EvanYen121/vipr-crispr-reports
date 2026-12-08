#!/bin/bash
#SBATCH -J mincedsw -p standard -c 8 --mem=24G -t 12:00:00
#SBATCH -a 0-49%10 -o logs/sw.%A_%a.log
set -uo pipefail
cd /groups/doudna/evany/arrayevo
FA=/shared/db/imgvr/latest/nucleotide/IMGVR_all_nucleotides.fna
doone () {
  I=$(printf "%03d" $1)
  [ -s out/c$I.crisprs ] && { echo "skip $I"; return 0; }
  T=/tmp/sw_$I.fna
  samtools faidx $FA -r chunks/c$I > $T || { echo "FAIL faidx $I"; return 1; }
  BP=$(grep -v ">" $T | wc -c)
  if [ "$BP" -lt 50000000 ]; then echo "FATAL chunk $I only $BP bp"; rm -f $T; return 9; fi
  minced -minNR 3 $T out/c$I.crisprs.tmp && mv out/c$I.crisprs.tmp out/c$I.crisprs
  rm -f $T
  echo "chunk $I: $BP bp  arrays $(grep -c ^CRISPR out/c$I.crisprs)"
}
export -f doone; export FA
seq $((SLURM_ARRAY_TASK_ID*8)) $((SLURM_ARRAY_TASK_ID*8+7)) | parallel -j8 doone {}
echo DONE
