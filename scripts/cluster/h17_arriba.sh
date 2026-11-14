#!/usr/bin/env bash
#SBATCH --job-name=h17_arriba
#SBATCH --partition=medium
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=%x.%j.log
# H17: STAR 2.7.11b (Arriba-recommended chimeric settings) + Arriba 2.5.1, blacklist only.
#
#   sbatch h17_arriba.sh <R1.fq.gz> <R2.fq.gz> <out_dir>
set -euo pipefail
R1=${1:?R1} R2=${2:?R2} OUT=${3:?out}
F=/data/cephfs-1/scratch/groups/scholl/users/$USER/fusion
E=$F/env_arriba
IDX=/data/cephfs-1/scratch/groups/scholl/users/$USER/competitor_bench/index/star
D=/data/cephfs-1/scratch/groups/scholl/users/$USER/pulsar_h9/data/raw/h9_large
mkdir -p "$OUT"
cd "$OUT"
"$E/bin/STAR" --runThreadN "${SLURM_CPUS_PER_TASK:-16}" --genomeDir "$IDX" --genomeLoad NoSharedMemory \
  --readFilesIn "$R1" "$R2" --readFilesCommand zcat --outStd BAM_Unsorted --outSAMtype BAM Unsorted \
  --outSAMunmapped Within --outBAMcompression 0 --outFilterMultimapNmax 50 --peOverlapNbasesMin 10 \
  --alignSplicedMateMapLminOverLmate 0.5 --alignSJstitchMismatchNmax 5 -1 5 5 --chimSegmentMin 10 \
  --chimOutType WithinBAM HardClip --chimJunctionOverhangMin 10 --chimScoreDropMax 30 \
  --chimScoreJunctionNonGTAG 0 --chimScoreSeparation 1 --chimSegmentReadGapMax 3 --chimMultimapNmax 50 |
  "$E/bin/arriba" -x /dev/stdin -o fusions.tsv -O fusions.discarded.tsv -a "$D/GRCh38.fa" \
    -g "$D/gencode.v46.gtf" -b "$E/var/lib/arriba/blacklist_hg38_GRCh38_v2.5.1.tsv.gz"
echo ok
