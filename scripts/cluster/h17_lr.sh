#!/usr/bin/env bash
#SBATCH --job-name=h17_lr
#SBATCH --partition=medium
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=%x.%j.log
# H17: CTAT-LR-Fusion (trinityctat/ctat_lr_fusion container) on long reads, black box, defaults.
#
#   sbatch h17_lr.sh <reads.fq.gz> <out_dir>
set -euo pipefail
F=/data/cephfs-1/scratch/groups/scholl/users/$USER/fusion
LIB=$(ls -d "$F"/ref/GRCh38_gencode_v44_CTAT_lib_*/ctat_genome_lib_build_dir)
mkdir -p "$2"
apptainer exec -B /data "$F"/bin/ctat_lr_fusion_latest.sif ctat-LR-fusion -T "$1" \
  --genome_lib_dir "$LIB" --CPU "${SLURM_CPUS_PER_TASK:-16}" -o "$2"
echo ok
