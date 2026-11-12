#!/usr/bin/env bash
# H4 realism for the RNA004 (ont-drna) and Kinnex FLNC (hifi) fits against HELD-OUT real reads
# produced by scripts/cluster/fit_platforms.sh. Run from the cluster checkout after a release build:
#
#   scripts/cluster_run.sh --time 1:00:00 -- bash -c 'cargo build --release && scripts/cluster/h4_fit_platforms.sh'
set -euo pipefail
D=${FIT_OUT:-/data/cephfs-1/scratch/groups/scholl/users/$USER/fit_platforms}
REFDIR=$HOME/work/PULSAR/data/raw/h9_large
BIN=$PWD/target/release/pulsar-sim
SAM=$HOME/work/pulsar_bin/samtools
SEED=42
mkdir -p "$D/h4" results/raw
# Simulated side: chr1 + chr22 of GRCh38 / GENCODE v46 (keeps the emitted reference.fa small).
[[ -s $D/h4/ref.fa ]] || "$SAM" faidx "$REFDIR/GRCh38.fa" chr1 chr22 >"$D/h4/ref.fa"
[[ -s $D/h4/ref.gtf ]] || awk '$1=="chr1"||$1=="chr22"' "$REFDIR/gencode.v46.gtf" >"$D/h4/ref.gtf"
for pair in ont-drna:rna004 hifi:kinnex_flnc; do
  mode=${pair%%:*} real=${pair##*:}
  "$BIN" simulate --mode "$mode" --fasta "$D/h4/ref.fa" --gtf "$D/h4/ref.gtf" --reads 20000 \
    --threads "${SLURM_CPUS_PER_TASK:-8}" --seed $SEED --no-sam --out-dir "$D/h4/sim_$mode"
  "$BIN" realism --mode "$mode" --real-bam "$D/${real}_heldout.bam" --fasta "$REFDIR/GRCh38.fa" \
    --sim-dir "$D/h4/sim_$mode" --out-json "results/raw/H4_realism_${mode}_fit.json"
done
