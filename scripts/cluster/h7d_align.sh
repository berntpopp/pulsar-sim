#!/bin/bash
#SBATCH -p medium --exclude=hpc-cpu-43 -c 16 --mem=64G -t 6:00:00 -J tp_align -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/twopass/log/align.%x.%a.%j.log
# Align H7b sample (array index -> samples.tsv row 0-based) with the two-pass build.
#   sbatch -a <idx> align.sh <arm: tp|op> <outdir>
set -euo pipefail
export PATH=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/freebayes/bin:$PATH
ARM=$1 OUT=$2
T=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/twopass
H=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/h7b
D=$HOME/work/PULSAR/data/raw/h9_large
PIDX=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/h7_cohort/grch38_gencode_v46.primary.lowmem.pidx
s=$(tail -n +2 $H/sim/cohort/samples.tsv | cut -f1 | sed -n "$((SLURM_ARRAY_TASK_ID+1))p")
mkdir -p $OUT; a=$OUT/$s
flag=(); [[ $ARM == tp ]] && flag=(--two-pass)
/usr/bin/time -v ${PULSAR_BIN:-$T/pulsar_tp} align --fasta $D/GRCh38.fa --gtf $D/gencode.v46.gtf --index $PIDX \
  --fq1 $H/sim/$s/R1.fq.gz --fq2 $H/sim/$s/R2.fq.gz --threads 16 --primary-only --low-mem "${flag[@]}" \
  --out-fraser $a.fraser.tsv --out-bedgraph $a.bedgraph --out-exon-counts $a.exons.tsv \
  --out-counts $a.genes.tsv --out-qc $a.qc.json -o $a.bam 2>$a.time.log
