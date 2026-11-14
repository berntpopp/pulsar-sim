#!/usr/bin/env bash
#SBATCH --job-name=h7c_align
#SBATCH --partition=short
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=3:00:00
#SBATCH --output=%x.%A_%a.log
# H7c/H11: align one simulated cohort sample (array index = row of samples.tsv) with PULSAR
# exactly as pulsar-analyses runs it (no VCF, --primary-only --low-mem), plus IR/DoG coverage.
# Cases and CTRL_01 also write a BAM; cases get a second, genes-only run with the HG002 VCF (ASE).
#
#   H7C_PULSAR=<bin> H7C_TAG=<label> sbatch --array=1-<n> h7c_align.sh <setup_dir> <sr-pe|sr-se|ont-drna|ont-cdna|hifi>
#
# Outputs go to <setup_dir>/align_<tag>/, so another PULSAR build re-runs on the same reads.
set -euo pipefail
SET=${1:?setup dir} MODE=${2:?mode}
PULSAR=${H7C_PULSAR:?set H7C_PULSAR} TAG=${H7C_TAG:?set H7C_TAG}
PIDX=${H7C_PIDX:-/data/cephfs-1/scratch/groups/scholl/users/$USER/h7_cohort/grch38_gencode_v46.primary.lowmem.pidx}
D=$HOME/work/PULSAR/data/raw/h9_large
T=${SLURM_CPUS_PER_TASK:-16}
SAMTOOLS=${H7C_ENV:-/data/cephfs-1/scratch/groups/scholl/users/$USER/h7c/env}/bin/samtools
s=$(awk -v i="${SLURM_ARRAY_TASK_ID:?array index}" 'NR == i + 1 {print $1}' "$SET/sim/cohort/samples.tsv")
A=$SET/align_$TAG && mkdir -p "$A" && a=$A/$s
# H7C_QC=0 drops --out-qc (PULSAR bb780c0 rejects it for reads > 192 bp); genes.tsv then marks completion.
qc=(--out-qc "$a.qc.json") done=$a.qc.json
[[ ${H7C_QC:-1} == 1 ]] || qc=() done=$a.genes.tsv
[[ -s $done ]] && exit 0
case $MODE in
  sr-pe) inp=(--pair "$SET/sim/$s/R1.fq.gz" "$SET/sim/$s/R2.fq.gz") ;;
  sr-se) inp=(--single "$SET/sim/$s/R1.fq.gz") ;;
  *) # long reads: PULSAR emits no count tracks (--out-* need --pair/--single), and --long writes SAM only
    [[ $s == CTRL_01 || $s == CASE_* ]] || exit 0
    [[ -s $a.bam ]] && exit 0
    /usr/bin/time -v "$PULSAR" align --preset "$MODE" --fasta "$D/GRCh38.fa" --gtf "$D/gencode.v46.gtf" --index "$PIDX" \
      --threads "$T" --primary-only --low-mem --long "$SET/sim/$s/R1.fq.gz" -o "$a.sam" 2>"$a.time.log"
    "$SAMTOOLS" view -@4 -b -o "$a.bam" "$a.sam" && rm "$a.sam"
    exit 0 ;;
esac
common=(--fasta "$D/GRCh38.fa" --gtf "$D/gencode.v46.gtf" --index "$PIDX" --threads "$T" --primary-only --low-mem "${inp[@]}")
bam=()
[[ $s == CTRL_01 || $s == CASE_* ]] && bam=(-o "$a.bam")
if [[ $s == CASE_* && ${H7C_ASE:-1} == 1 ]]; then
  "$PULSAR" align "${common[@]}" --vcf "$D/HG002_GRCh38_v4.2.1_phased.vcf.gz" --out-counts "$a.vcf.genes.tsv" \
    2>"$a.vcf.log" || echo "ASE run failed: $s (see $a.vcf.log)"
fi
/usr/bin/time -v "$PULSAR" align "${common[@]}" --out-fraser "$a.fraser.tsv" --out-bedgraph "$a.bedgraph" \
  --out-exon-counts "$a.exons.tsv" --out-counts "$a.genes.tsv" --out-ir "$a.ir.tsv" --out-dog "$a.dog.tsv" \
  "${qc[@]}" "${bam[@]}" 2>"$a.time.log"
