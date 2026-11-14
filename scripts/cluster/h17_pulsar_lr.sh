#!/usr/bin/env bash
#SBATCH --job-name=h17_plr
#SBATCH --partition=medium
#SBATCH --cpus-per-task=32
#SBATCH --mem=160G
#SBATCH --time=24:00:00
#SBATCH --output=%x.%j.log
# H17: PULSAR v0.18.1 long-read split-chain fusion detector via the h17_pulsar_lr example harness.
#
#   sbatch h17_pulsar_lr.sh <reads.fq.gz> <preset> <out.bedpe>
set -euo pipefail
F=/data/cephfs-1/scratch/groups/scholl/users/$USER/fusion
D=/data/cephfs-1/scratch/groups/scholl/users/$USER/pulsar_h9/data/raw/h9_large
PIDX=/data/cephfs-1/scratch/groups/scholl/users/$USER/h7_cohort/grch38_gencode_v46.primary.lowmem.pidx
/usr/bin/time -v "$F/pulsar/target/release/examples/h17_pulsar_lr" "$D/GRCh38.fa" "$D/gencode.v46.gtf" \
  "$PIDX" "$1" "$2" "$3"
