#!/usr/bin/env bash
#SBATCH --job-name=h7_cohort
#SBATCH --partition=medium
#SBATCH --cpus-per-task=32
#SBATCH --mem=160G
#SBATCH --time=12:00:00
#SBATCH --output=%x.%j.log
# H7: real-genome rare-disease cohort benchmark of PULSAR + pulsar-analyses against pulsar-sim truth.
#
#   sbatch scripts/cluster/h7_cohort_benchmark.sh <events_cases.toml> [samples=24] [cases=4] [depth=10000000]
#
# GRCh38 + GENCODE v46 + GIAB HG002 genotype; NB cohort with latent factors and injected
# OUTRIDER/FRASER-style outliers; each case carries private deep-intronic pseudoexon + PTC events.
# PULSAR runs exactly as pulsar-analyses does (no truth VCF, --primary-only --low-mem).
set -euo pipefail
EVENTS=${1:?usage: h7_cohort_benchmark.sh <events_cases.toml> [samples] [cases] [depth]}
N=${2:-24} CASES=${3:-4} DEPTH=${4:-10000000}
T=${SLURM_CPUS_PER_TASK:-32}
D=$HOME/work/PULSAR/data/raw/h9_large
SIM_REPO=$HOME/work/pulsar-sim-v0.2-maturity
SIM=$SIM_REPO/target/release/pulsar-sim
PULSAR=${H7_PULSAR:-$HOME/work/pulsar-v017/target/release/pulsar}
ANALYSES=${H7_ANALYSES:-$HOME/work/pulsar-analyses}
PY=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/annotation/bin/python3
# Bulk data goes to group scratch: ~/work is the shared group work quota (1 TiB, nearly full).
OUT=${H7_OUT:-/data/cephfs-1/scratch/groups/scholl/users/$USER/h7_cohort}
QUOTA_DIR=${H7_QUOTA_DIR:-/data/cephfs-1/scratch/groups/scholl}
mkdir -p "$OUT/align" "$OUT/scores" "$OUT/analyses"
quota_free() {
  local max used
  max=$(getfattr --only-values -n ceph.quota.max_bytes "$QUOTA_DIR" 2>/dev/null || echo 0)
  used=$(getfattr --only-values -n ceph.dir.rbytes "$QUOTA_DIR" 2>/dev/null || echo 0)
  echo $(((max - used) / 1000000000))
}
# ~7 GB per 10M-fragment sample (FASTQ.gz + truth.bam + truth_reads.tsv) plus alignments.
NEED_GB=$((N * DEPTH / 10000000 * 9 + 20))
FREE_GB=$(quota_free)
if ((FREE_GB < NEED_GB)); then
  echo "refusing to start: $QUOTA_DIR has ${FREE_GB} GB free, need ~${NEED_GB} GB" >&2
  exit 4
fi
export PATH=$HOME/.cargo/bin:$PATH
log() { echo "[$(date +%T)] $*"; }

log "build pulsar-sim $(git -C "$SIM_REPO" rev-parse --short HEAD 2>/dev/null || echo rsync)"
# H7_NO_BUILD=1 reuses the existing binary (other jobs may be running it).
[[ ${H7_NO_BUILD:-0} == 1 ]] || (cd "$SIM_REPO" && CARGO_BUILD_JOBS=$T cargo build --release -q)

PIDX=${H7_PIDX:-$OUT/grch38_gencode_v46.primary.lowmem.pidx}
[[ -s $PIDX ]] || { log "index"; "$PULSAR" index --fasta "$D/GRCh38.fa" --gtf "$D/gencode.v46.gtf" --primary-only --low-mem -o "$PIDX"; }

cat >"$OUT/design.toml" <<EOF
depth = $DEPTH
latent_factors = 3
batches = 2
residuals = "t5"
expression_outlier_freq = 1e-3
expression_outlier_z = 3.0
splicing_outlier_freq = 1e-3
EOF
cat "$EVENTS" >>"$OUT/design.toml"

if [[ ! -s $OUT/sim/cohort/truth_counts.tsv ]]; then
  log "simulate cohort: $N samples ($CASES cases) x $DEPTH fragments"
  /usr/bin/time -v "$SIM" cohort --samples "$N" --cases "$CASES" --design "$OUT/design.toml" \
    --fasta "$D/GRCh38.fa" --gtf "$D/gencode.v46.gtf" --vcf "$D/HG002_GRCh38_v4.2.1_phased.vcf.gz" \
    --threads "$T" --gzip --no-sam --seed 42 --out-dir "$OUT/sim" 2>"$OUT/sim_time.log"
fi

samples=$(tail -n +2 "$OUT/sim/cohort/samples.tsv" | cut -f1)
for s in $samples; do
  a=$OUT/align/$s
  [[ -s $a.qc.json ]] && continue
  log "align $s"
  bam=()
  [[ $s == CTRL_01 || $s == CASE_01 ]] && bam=(-o "$a.bam")
  /usr/bin/time -v "$PULSAR" align --fasta "$D/GRCh38.fa" --gtf "$D/gencode.v46.gtf" --index "$PIDX" \
    --fq1 "$OUT/sim/$s/R1.fq.gz" --fq2 "$OUT/sim/$s/R2.fq.gz" --threads "$T" --primary-only --low-mem \
    --out-fraser "$a.fraser.tsv" --out-bedgraph "$a.bedgraph" --out-exon-counts "$a.exons.tsv" \
    --out-counts "$a.genes.tsv" --out-qc "$a.qc.json" "${bam[@]}" 2>"$a.time.log"
done

log "score per sample"
for s in $samples; do
  "$SIM" score-junction-counts --truth-dir "$OUT/sim/$s" --calls "$OUT/align/$s.fraser.tsv" \
    --outliers "$OUT/sim/cohort/truth_splicing_outliers.tsv" --out "$OUT/scores/$s.junctions.json" >/dev/null || log "junction scoring failed: $s"
  "$SIM" score-counts --truth "$OUT/sim/cohort/truth_counts.tsv" --counts "$OUT/align/$s.genes.tsv" \
    --sample "$s" --out "$OUT/scores/$s.counts.json" >/dev/null || log "count scoring failed: $s"
  if [[ -s $OUT/align/$s.bam ]]; then
    "$SIM" score --truth-dir "$OUT/sim/$s" --sam "$OUT/align/$s.bam" \
      --out "$OUT/scores/$s.alignment.json" >/dev/null || log "alignment scoring failed: $s"
  fi
done

log "pulsar-analyses deep-intronic discovery"
cat >"$OUT/analyses/config.yaml" <<EOF
fasta: "$D/GRCh38.fa"
gtf: "$D/gencode.v46.gtf"
nygc_1kg_base_url: ""
clinvar_vcf: ""
hgmd_vcf: ""
spidex_vcf: ""
dbscsnv_vcf: ""
primary_only: true
low_mem: true
min_intronic_dist_bp: 50
min_split_reads: 3
min_pseudoexon_len_bp: 30
max_pseudoexon_len_bp: 350
max_rare_carriers: 6
cis_window_bp: 200
max_intronic_af: 0.02
EOF
(cd "$ANALYSES" && "$PY" workflow/scripts/discover_deep_intronic.py --config "$OUT/analyses/config.yaml" \
  --align-dir "$OUT/align" --out-qc "$OUT/analyses/qc.tsv" --out-outliers "$OUT/analyses/outliers.tsv" \
  --out-variants "$OUT/analyses/variants.tsv" --out-report "$OUT/analyses/REPORT.md") \
  >"$OUT/analyses/run.log" 2>&1 || log "discover_deep_intronic.py exited non-zero (see analyses/run.log)"
[[ -s $OUT/analyses/outliers.tsv ]] && "$PY" -I "$SIM_REPO/scripts/cluster/score_deep_intronic.py" \
  "$OUT/sim/cohort/truth_sample_events.tsv" "$OUT/analyses/outliers.tsv" >"$OUT/scores/deep_intronic.json"
log "done: $OUT/scores"
