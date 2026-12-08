#!/bin/bash
#SBATCH -J allvipr -p standard -c 32 --mem=96G -t 10:00:00 -o logs/allvipr2.%j.log
set -uo pipefail
cd /groups/doudna/evany/arrayevo
mkdir -p av
if [ ! -s av/part_00.fna ]; then
  python3 - <<'PY'
N=32; fh=[open("av/part_%02d.fna"%i,"w") for i in range(N)]; k=-1; cur=None
for line in open("hostctg.fna"):
    if line.startswith(">"): k+=1; cur=fh[k%N]
    if cur: cur.write(line)
for f in fh: f.close()
print("split into 32")
PY
fi
run () { i=$(printf "%02d" $1); [ -s av/part_$i.faa ] || prodigal -i av/part_$i.fna -a av/part_$i.faa -p meta -q -o /dev/null; }
export -f run
seq 0 31 | parallel -j32 run {}
cat av/part_*.faa > hostctg.faa
echo "proteins $(grep -c '>' hostctg.faa)"
hmmsearch --cpu 32 -E 1e-5 --tblout allvipr.tbl /groups/doudna/evany/acelake_search/profile/vipr_lib.hmm hostctg.faa > /dev/null 2>&1
echo "vipr rows $(grep -vc '^#' allvipr.tbl)"
echo DONE
