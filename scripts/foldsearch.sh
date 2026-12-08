#!/bin/bash
#SBATCH -J foldsrch -p gpu --gres=gpu:1 -c 8 --mem=96G -t 8:00:00 -o logs/foldsrch.%j.log
set -uo pipefail
cd /groups/doudna/evany/arrayevo
mkdir -p fold/pdb fold/fs
export TORCH_HOME=$HOME/.cache/torch
export SINGULARITYENV_TORCH_HOME=$HOME/.cache/torch
echo "queries: $(grep -c '>' fold/fold.faa)"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
esm-fold -i fold/fold.faa -o fold/pdb --chunk-size 64 --max-tokens-per-batch 1024 2>&1 | tail -30
echo "structures: $(ls fold/pdb/*.pdb 2>/dev/null | wc -l)"
FS=/shared/software/bin/foldseek
DB=/shared/db/foldseek/latest/db
for d in pdb bfvd alphafold_swissprot; do
  echo "=== foldseek vs $d ==="
  $FS easy-search fold/pdb "$DB/$d" fold/fs/hits_$d.tsv fold/fs/tmp_$d \
     --format-output "query,target,fident,alnlen,evalue,bits,alntmscore,prob,theader" \
     -e 10 --max-seqs 300 --threads 8 -v 1 > fold/fs/log_$d.txt 2>&1
  echo "hits: $(wc -l < fold/fs/hits_$d.tsv)"
done
echo DONE
