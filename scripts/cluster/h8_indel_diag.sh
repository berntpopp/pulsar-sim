#!/bin/bash
# H8: CIGAR indel-recall diagnosis of PULSAR vs pulsar-sim truth on a ~500k-pair subsample of H7 CTRL_01.
# sbatch -p short -c 8 --mem 32G -t 2:00:00 scripts/cluster/h8_indel_diag.sh
set -euo pipefail
S=/data/cephfs-1/scratch/groups/scholl/users/$USER
D=$S/indel_diag; B=~/work/pulsar_bin; SIM=${SIM:-$HOME/work/pulsar-sim-v0.2-maturity/target/release/pulsar-sim}
T=$S/h7_cohort/sim/CTRL_01; C=$S/h7_cohort/align/CTRL_01.bam
REF=/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/GRCh38.fa
PY=$(dirname "$0")/h8_indel_diag.py
FRAC=42.047   # samtools -s hashes QNAME: the same seed selects the same pairs in both BAMs
mkdir -p "$D/truth_sub" && cd "$D"
for f in "$T"/*; do case $(basename "$f") in truth.bam|truth.sam) ;; *) ln -sf "$f" truth_sub/ ;; esac; done
$B/samtools view -@8 -s $FRAC -b -o truth_sub/truth.bam "$T/truth.bam"
$B/samtools view -h -o truth_sub/truth.sam truth_sub/truth.bam
$B/samtools view -@8 -s $FRAC -b -o cand_sub.bam "$C"
$B/samtools view truth_sub/truth.bam > truth_sub.sam
$B/samtools view cand_sub.bam > cand_sub.sam
$B/samtools collate -u -O truth_sub/truth.bam tmpcol | $B/samtools fastq -1 r1.fq -2 r2.fq -0 /dev/null -s /dev/null -n -
$B/minimap2 -t 8 -ax sr $REF r1.fq r2.fq 2>mm2.log | $B/samtools view -b -o mm2_sub.bam
$B/samtools view mm2_sub.bam > mm2_sub.sam
for x in pulsar:cand_sub mm2:mm2_sub; do
  $SIM score --truth-dir truth_sub --sam ${x#*:}.bam --out score_${x%%:*}.json >/dev/null
  python3 -I "$PY" truth_sub.sam ${x#*:}.sam $REF truth_sub/truth_variants.vcf diag_${x%%:*}.json >/dev/null
done
grep -H indel_recall score_*.json
