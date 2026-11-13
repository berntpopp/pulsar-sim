#!/usr/bin/env bash
#SBATCH --job-name=h14_sim
#SBATCH --partition=short
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=4:00:00
#SBATCH --output=%x.%A_%a.log
# H14: h14_sim.py on line <array index> of a list "<setup_dir> <align_dir> <out_prefix>".
#   sbatch --array=1-<n> h14_sim.sh <list> <code_dir>   (sbatch runs a spool copy: pass the code dir)
set -euo pipefail
LIST=${1:?list} CODE=${2:?code dir}
PY=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/annotation/bin/python3
read -r setup align out < <(sed -n "${SLURM_ARRAY_TASK_ID:?}p" "$LIST")
"$PY" -I "$CODE/h14_sim.py" "$setup" "$align" "$out" "${SLURM_CPUS_PER_TASK:-8}"
