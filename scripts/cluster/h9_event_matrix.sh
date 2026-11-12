#!/usr/bin/env bash
# H9: every event kind on real GRCh38 genes (chr1 + chr22, GENCODE v46) x every platform.
# Run from the cluster checkout after a release build:
#
#   scripts/cluster_run.sh --cpus 16 --mem 32G --time 1:00:00 -- bash -c 'cargo build --release -q && scripts/cluster/h9_event_matrix.sh'
set -euo pipefail
REF=${FIT_OUT:-/data/cephfs-1/scratch/groups/scholl/users/$USER/fit_platforms}/h4
OUT=${H9_OUT:-/data/cephfs-1/scratch/groups/scholl/users/$USER/h9_event_matrix}
BIN=$PWD/target/release/pulsar-sim
PY=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/annotation/bin/python3
T=${SLURM_CPUS_PER_TASK:-16}
mkdir -p "$OUT" results/raw
"$PY" -I scripts/cluster/h9_event_matrix.py pick "$REF/ref.gtf" "$OUT"
common=(--fasta "$REF/ref.fa" --gtf "$REF/ref.gtf" --events "$OUT/events.toml"
  --expression-tsv "$OUT/expression.tsv" --threads "$T" --seed 42 --no-sam --gzip)
"$BIN" simulate --mode sr --reads 400000 "${common[@]}" --out-dir "$OUT/sr_pe" >/dev/null
"$BIN" simulate --mode sr --single --reads 400000 "${common[@]}" --out-dir "$OUT/sr_se" >/dev/null
for m in ont-drna ont-cdna hifi; do
  "$BIN" simulate --mode "$m" --reads 100000 "${common[@]}" --out-dir "$OUT/$m" >/dev/null
done
"$PY" -I scripts/cluster/h9_event_matrix.py score "$OUT" sr_pe sr_se ont-drna ont-cdna hifi |
  tee results/raw/H9_event_matrix.tsv
