#!/usr/bin/env bash
#SBATCH --job-name=h7b_cmp
#SBATCH --partition=medium
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=8:00:00
#SBATCH --output=%x.%j.log
# H7b comparators: align each case with PULSAR (pulsar-analyses settings), STAR 2-pass and HISAT2
# (H10 commands and indexes) and count fragments on the injected pseudoexon junctions.
#
#   sbatch scripts/cluster/h7b_compare.sh <h7b_out> <pulsar-binary> <pidx>
set -euo pipefail
OUT=${1:?h7b out dir} PULSAR=${2:?pulsar binary} PIDX=${3:?pidx}
SCR=/data/cephfs-1/scratch/groups/scholl/users/$USER
B=$SCR/competitor_bench I=$SCR/competitor_bench/index
D=$HOME/work/PULSAR/data/raw/h9_large
PY=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/annotation/bin/python3
T=${SLURM_CPUS_PER_TASK:-16}
export PATH=$B/env/bin:$PATH
HERE=${H7B_SCRIPTS:-$(cd "$(dirname "$0")" && pwd)}  # sbatch runs a spool copy: set H7B_SCRIPTS to the checkout
mkdir -p "$OUT/cmp"
for s in CASE_01 CASE_02 CASE_03 CASE_04; do
  R1=$OUT/sim/$s/R1.fq.gz R2=$OUT/sim/$s/R2.fq.gz O=$OUT/cmp/$s
  [[ -s $O.pulsar.bam ]] || "$PULSAR" align --fasta "$D/GRCh38.fa" --gtf "$D/gencode.v46.gtf" --index "$PIDX" \
    --fq1 "$R1" --fq2 "$R2" --threads "$T" --primary-only --low-mem -o "$O.pulsar.bam" 2>"$O.pulsar.log"
  if [[ ! -s $O.star.bam ]]; then
    STAR --runThreadN "$T" --genomeDir "$I/star" --readFilesIn "$R1" "$R2" --readFilesCommand zcat \
      --twopassMode Basic --outSAMtype BAM Unsorted --outSAMunmapped Within --outTmpDir "$O.startmp" \
      --outFileNamePrefix "$O.star." >/dev/null && mv "$O.star.Aligned.out.bam" "$O.star.bam"
    rm -rf "$O.startmp" "$O.star._STARgenome" "$O.star._STARpass1"
  fi
  [[ -s $O.hisat2.bam ]] || hisat2 -p "$T" -x "$I/hisat2/grch38" -1 "$R1" -2 "$R2" --rna-strandness RF \
    2>"$O.hisat2.log" | samtools view -@2 -b -o "$O.hisat2.bam"
done
"$PY" -I "$HERE/h7b_count.py" "$OUT" | tee "$OUT/cmp/pseudoexon_junction_counts.tsv"
