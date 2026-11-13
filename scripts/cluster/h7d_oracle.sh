#!/bin/bash
# Oracle split: two-pass (table fixed from chunk 0) vs v0.18.0 one-pass on the H7b pseudoexon fragments.
#SBATCH -p short --exclude=hpc-cpu-43 -c 4 --mem=16G -t 2:00:00 -J tp_oracle -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/twopass/log/oracle.%j.log
set -euo pipefail
export PATH=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/freebayes/bin:$PATH
SCR=/data/cephfs-1/scratch/groups/scholl/users/poppb_c; T=$SCR/twopass; P=$SCR/pxrecall; H=$SCR/h7b
PY=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/annotation/bin/python3
O=$T/h7b_tp; mkdir -p $O/cmp; ln -sfn $H/sim $O/sim
for c in CASE_01 CASE_02 CASE_03 CASE_04; do
  for t in star hisat2; do ln -sf $H/cmp/$c.$t.bam $O/cmp/$c.$t.bam; done; ln -sf $O/align/$c.bam $O/cmp/$c.pulsar.bam
done
echo "== one-pass identity (my build, no flag) vs learnjx/h7bA CASE_01"
for b in $T/h7b_op/align/CASE_01.bam $SCR/learnjx/h7bA/align/CASE_01.bam; do samtools view $b | md5sum; done
$PY -I $P/h7b_count.py $O | tee $O/cmp/pseudoexon_junction_counts.tsv
$PY -I $P/pe_diff.py $O $O/diff > $O/cmp/pe_diff.tsv 2> $O/cmp/pe_diff.buckets
cat $O/cmp/pe_diff.buckets
$PY -I $T/scripts/split.py $SCR/learnjx/h7bA/cmp/pe_diff.tsv $O/cmp/pe_diff.tsv > $O/cmp/oracle_split.txt; tail -4 $O/cmp/oracle_split.txt
