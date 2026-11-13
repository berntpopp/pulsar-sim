#!/usr/bin/env bash
#SBATCH --job-name=h12_power
#SBATCH --partition=medium
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=%x.%A_%a.log
# H12 power study: counts-only cohorts (GTEx-fitted model, H11 design: 10M molecules, 2 batches,
# 1e-3 mixture outliers per gene x sample, 40 tracers at each |z_resid| 3/5/8/12/20) and matching
# no-injection null cohorts, n in {16 .. 800}, seeds 1-3; callers: h7c_events.py (stratified, per-gene
# modt, per-gene NB) and PULSAR `pulsar outrider` (time -v: wall time, peak RSS).
#
#   sbatch --chdir=<root> --array=0-41%8 h12_power.sh <scripts/cluster> <pulsar-sim> <pulsar> <template genes.tsv>
set -euo pipefail
S=${1:?scripts} SIM=${2:?pulsar-sim} PULSAR=${3:?pulsar} TEMPLATE=${4:?template}
PY=${H12_PY:-/data/cephfs-1/work/groups/scholl/users/$USER/miniforge/envs/annotation/bin/python3}
G=$HOME/work/PULSAR/data/raw/h9_large
NS=(16 32 64 100 200 400 800)
i=${SLURM_ARRAY_TASK_ID:?array index}
n=${NS[$((i / 6))]} seed=$((i % 3 + 1)) kind=$([[ $(((i / 3) % 2)) == 0 ]] && echo inj || echo null)
d=power/${kind}_n${n}_s${seed}
[[ -s $d.json ]] && exit 0
mkdir -p "$d"
if [[ $kind == inj ]]; then
  extra=$'expression_outlier_freq = 0.001\nexpression_tracer_z = [3.0, 5.0, 8.0, 12.0, 20.0]\nexpression_tracers_per_z = 40'
else
  extra='expression_outlier_freq = 0.0'
fi
printf 'depth = 10000000\nbatches = 2\nde_fraction = 0.0\nsplicing_outlier_freq = 0.0\n%s\n' "$extra" >"$d/design.toml"
[[ -s $d/cohort/truth_counts.tsv ]] || "$SIM" cohort --counts-only --samples "$n" --design "$d/design.toml" \
  --fasta "$G/GRCh38.fa" --gtf "$G/gencode.v46.gtf" --seed "$seed" --threads 8 --out-dir "$d" >"$d/sim.log"
/usr/bin/time -v -o "$d/py.time" "$PY" -I "$S/h12_expr_eval.py" "$d" truth \
  --outrider "$PULSAR" "$TEMPLATE" "$d/outrider" >"$d.tmp.json"
mv "$d.tmp.json" "$d.json"
