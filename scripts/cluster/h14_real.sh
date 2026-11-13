#!/usr/bin/env bash
#SBATCH --job-name=h14_real
#SBATCH --partition=medium
#SBATCH --cpus-per-task=16
#SBATCH --mem=200G
#SBATCH --time=24:00:00
#SBATCH --output=%x.%j.log
# H14 real data: h14_real.py on the Geuvadis + MAGE PULSAR fraser.tsv tables.
#   sbatch h14_real.sh <code_dir> <samples.tsv> <align_dir> <rare_dir> <out_prefix>
set -euo pipefail
CODE=${1:?} SAMPLES=${2:?} ALIGN=${3:?} RARE=${4:?} OUT=${5:?}
PY=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/annotation/bin/python3
DBSC=/data/cephfs-1/work/groups/scholl/shared/annotation/hg38/dbscSNV/dbscSNV.hg38.vcf.gz
/usr/bin/time -v "$PY" -I "$CODE/h14_real.py" "$SAMPLES" "$ALIGN" "$RARE" "$DBSC" "$OUT" "${SLURM_CPUS_PER_TASK:-16}"
