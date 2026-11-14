#!/usr/bin/env bash
#SBATCH --job-name=h17_sf
#SBATCH --partition=medium
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=%x.%j.log
# H17: STAR-Fusion 1.15.1 (CTAT GRCh38 GENCODE v44 plug-n-play lib), black box, default settings.
#
#   sbatch h17_starfusion.sh <R1.fq.gz> <R2.fq.gz> <out_dir>
set -euo pipefail
F=/data/cephfs-1/scratch/groups/scholl/users/$USER/fusion
LIB=$(ls -d "$F"/ref/GRCh38_gencode_v44_CTAT_lib_*/ctat_genome_lib_build_dir)
export PATH=$F/env_sf/bin:$PATH
STAR-Fusion --genome_lib_dir "$LIB" --left_fq "$1" --right_fq "$2" --CPU "${SLURM_CPUS_PER_TASK:-16}" \
  --output_dir "$3"
echo ok
