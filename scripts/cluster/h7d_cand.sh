#!/bin/bash
#SBATCH -p short --exclude=hpc-cpu-43 -c 4 --mem=16G -t 3:00:00 -J tp_cand -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/twopass/log/cand.%j.log
# Candidate fraction on one-pass CASE_01 (whole BAM), and whether one-pass misses fixed by two-pass were candidates.
set -euo pipefail
export PATH=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/freebayes/bin:$PATH
SCR=/data/cephfs-1/scratch/groups/scholl/users/poppb_c; T=$SCR/twopass; A=$SCR/learnjx/h7bA/align
FA=$HOME/work/PULSAR/data/raw/h9_large/GRCh38.fa
PY=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/annotation/bin/python3
W=$T/cand; mkdir -p $W
# fixed = one-pass miss, two-pass HIT (keys: case, junction, frag)
awk -F'\t' 'NR==FNR{if(FNR>1&&$6!="HIT")m[$1"\t"$2"\t"$4]=1;next} FNR>1&&$6=="HIT"&&(($1"\t"$2"\t"$4) in m){print $1"\t"$4}' \
  $SCR/learnjx/h7bA/cmp/pe_diff.tsv $T/h7b_tp/cmp/pe_diff.tsv | sort -u > $W/fixed.tsv
wc -l < $W/fixed.tsv
for c in CASE_01 CASE_02 CASE_03 CASE_04; do
  awk -v c=$c '$1==c{print $2}' $W/fixed.tsv > $W/$c.fixed.names
  [[ -s $W/$c.fixed.names ]] || continue
  echo "== $c fixed fragments"
  samtools view -h -N $W/$c.fixed.names $A/$c.bam | samtools calmd -e - $FA 2>/dev/null | $PY -I $T/scripts/cand.py 12 $W/$c.fixed.names
done
echo "== CASE_01 whole BAM"
samtools calmd -e $A/CASE_01.bam $FA 2>/dev/null | $PY -I $T/scripts/cand.py 12
