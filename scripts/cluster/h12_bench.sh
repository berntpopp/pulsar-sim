#!/usr/bin/env bash
#SBATCH --job-name=h12_bench
#SBATCH --partition=short
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=4:00:00
#SBATCH --output=%x.%j.log
# H12: counts-only cohorts (GTEx-fitted model, H11 design: 10M molecules, 2 batches, default baseline
# expression) -> expression-outlier callers (h7c_events.py LOO caller, PULSAR `outrider`).
#
#   sbatch --chdir=<root> h12_bench.sh <scripts/cluster dir> <pulsar-sim bin> <pulsar bin> <template genes.tsv> [<baseline pulsar bin>]
set -euo pipefail
S=${1:?scripts} SIM=${2:?pulsar-sim} PULSAR=${3:?pulsar} TEMPLATE=${4:?genes.tsv template} BASE=${5:-}
PY=${H12_PY:-/data/cephfs-1/work/groups/scholl/users/$USER/miniforge/envs/annotation/bin/python3}
G=$HOME/work/PULSAR/data/raw/h9_large
sim() { # name samples outlier_freq
  [[ -s bench/$1/cohort/truth_counts.tsv ]] && return
  mkdir -p "bench/$1"
  printf 'depth = 10000000\nbatches = 2\nde_fraction = 0.0\nexpression_outlier_freq = %s\nsplicing_outlier_freq = 0.0\n' "$3" >"bench/$1/design.toml"
  "$SIM" cohort --counts-only --samples "$2" --design "bench/$1/design.toml" --fasta "$G/GRCh38.fa" \
    --gtf "$G/gencode.v46.gtf" --seed 42 --threads 8 --out-dir "bench/$1" >"bench/$1/log.txt"
}
sim null16 16 0.0
sim out16 16 0.001
sim out100 100 0.001
for c in null16 out16 out100; do
  "$PY" -I "$S/h12_expr_eval.py" "bench/$c" truth --outrider "$PULSAR" "$TEMPLATE" "bench/$c/outrider" >"bench/$c.eval.json"
  [[ -z $BASE ]] || "$PY" -I "$S/h12_expr_eval.py" "bench/$c" truth --outrider "$BASE" "$TEMPLATE" "bench/$c/outrider_base" >"bench/$c.eval_base.json"
done
echo done
