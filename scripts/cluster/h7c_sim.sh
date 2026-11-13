#!/usr/bin/env bash
#SBATCH --job-name=h7c_sim
#SBATCH --partition=medium
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=%x.%j.log
# H7c/H11: simulate one cohort (GRCh38 + GENCODE v46 + HG002; GTEx-fitted NB count model (H12) without
# case/control DE; H7c/H11 runs before H12 used latent_factors = 3, residuals = "t5", expression_outlier_z = 3).
#
#   sbatch h7c_sim.sh <setup_dir> <samples> <cases> <depth> <events.toml> [simulate flags...]
set -euo pipefail
SET=${1:?setup dir} N=${2:?samples} CASES=${3:?cases} DEPTH=${4:?depth} EVENTS=${5:?events toml}
shift 5
SIM=${H7C_SIM:-/data/cephfs-1/scratch/groups/scholl/users/$USER/h7c/target_sim/release/pulsar-sim}
D=$HOME/work/PULSAR/data/raw/h9_large
Q=/data/cephfs-1/scratch/groups/scholl
mkdir -p "$SET"
[[ -s $SET/sim/cohort/truth_splicing_outliers.tsv ]] && exit 0
free_gb=$((($(getfattr --only-values -n ceph.quota.max_bytes $Q) - $(getfattr --only-values -n ceph.dir.rbytes $Q)) / 1000000000))
need_gb=$((N * DEPTH / 10000000 * 9 + 20))
((free_gb > need_gb + 1000)) || { echo "refusing: ${free_gb} GB free on $Q, need ${need_gb} + 1000 reserve" >&2; exit 4; }
cat >"$SET/design.toml" <<EOF
depth = $DEPTH
batches = 2
de_fraction = 0.0
expression_outlier_freq = 1e-3
splicing_outlier_freq = 1e-3
EOF
cat "$EVENTS" >>"$SET/design.toml"
/usr/bin/time -v "$SIM" cohort --samples "$N" --cases "$CASES" --design "$SET/design.toml" "$@" \
  --fasta "$D/GRCh38.fa" --gtf "$D/gencode.v46.gtf" --vcf "$D/HG002_GRCh38_v4.2.1_phased.vcf.gz" \
  --threads "${SLURM_CPUS_PER_TASK:-32}" --gzip --no-sam --seed 42 --out-dir "$SET/sim" 2>"$SET/sim_time.log"
