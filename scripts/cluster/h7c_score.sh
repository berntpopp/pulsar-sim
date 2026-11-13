#!/usr/bin/env bash
#SBATCH --job-name=h7c_score
#SBATCH --partition=medium
#SBATCH --cpus-per-task=4  # score-junction-counts needs up to ~20 GB per sample
#SBATCH --mem=160G
#SBATCH --time=12:00:00
#SBATCH --output=%x.%j.log
# H7c/H11 scoring of one setup for one PULSAR run (align_<tag>): per-sample junction/count/alignment
# scores, pulsar-analyses deep-intronic screen, event callers (h7c_events.py), comparator counts.
#
#   H7C_TAG=<label> H7C_SCRIPTS=<checkout>/scripts/cluster sbatch h7c_score.sh <setup_dir> <sr|long>
set -euo pipefail
SET=${1:?setup dir} KIND=${2:?sr|long}
TAG=${H7C_TAG:?set H7C_TAG}
HERE=${H7C_SCRIPTS:?sbatch runs a spool copy: set H7C_SCRIPTS to the scripts/cluster checkout}
SCR=/data/cephfs-1/scratch/groups/scholl/users/$USER
SIM=${H7C_SIM:-$SCR/h7c/target_sim/release/pulsar-sim}
ANALYSES=${H7C_ANALYSES:-$SCR/h7c/src/pulsar-analyses}  # master ca92ce6
PY=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/annotation/bin/python3
export PATH=${H7C_ENV:-$SCR/h7c/env}/bin:$PATH  # samtools for h7c_count.py (own env: STAR 2.7.11b, HISAT2 2.2.1, minimap2 2.31, samtools 1.23)
D=$HOME/work/PULSAR/data/raw/h9_large
A=$SET/align_$TAG S=$SET/scores_$TAG && mkdir -p "$S"
samples=$(tail -n +2 "$SET/sim/cohort/samples.tsv" | cut -f1)
score_sample() {  # one sample's junction/count scores and (CTRL_01, CASE_01) alignment scores
  local s=$1 b t
  if [[ $KIND == sr ]]; then
    [[ -s $S/$s.junctions.json ]] || "$SIM" score-junction-counts --truth-dir "$SET/sim/$s" --calls "$A/$s.fraser.tsv" \
      --outliers "$SET/sim/cohort/truth_splicing_outliers.tsv" --out "$S/$s.junctions.json" >/dev/null || echo "jx fail $s"
    [[ -s $S/$s.counts.json ]] || "$SIM" score-counts --truth "$SET/sim/cohort/truth_counts.tsv" --counts "$A/$s.genes.tsv" \
      --sample "$s" --out "$S/$s.counts.json" >/dev/null || echo "count fail $s"
  fi
  [[ $s == CTRL_01 || $s == CASE_01 ]] || return 0
  for b in "$A/$s.bam" "$SET"/cmp/"$s".*.bam; do
    [[ -s $b ]] || continue
    t=$(basename "$b" .bam)
    [[ $b == "$A/$s.bam" ]] && t=$s.pulsar_$TAG
    [[ -s $S/$t.alignment.json ]] || "$SIM" score --truth-dir "$SET/sim/$s" --sam "$b" \
      --out "$S/$t.alignment.json" >/dev/null || echo "alignment scoring failed: $t"
  done
}
export -f score_sample
export SET A S SIM KIND TAG
echo "$samples" | xargs -P "${SLURM_CPUS_PER_TASK:-8}" -I{} bash -c 'score_sample {}'
if [[ $KIND == sr ]]; then
  O=$SET/analyses_$TAG && mkdir -p "$O"
  sed -e "s|@FA@|$D/GRCh38.fa|" -e "s|@GTF@|$D/gencode.v46.gtf|" "$HERE/h7c_analyses.yaml" >"$O/config.yaml"
  [[ -s $O/outliers.tsv ]] || (cd "$ANALYSES" && "$PY" workflow/scripts/discover_deep_intronic.py --config "$O/config.yaml" \
    --align-dir "$A" --out-qc "$O/qc.tsv" --out-outliers "$O/outliers.tsv" --out-variants "$O/variants.tsv" \
    --out-report "$O/REPORT.md") >"$O/run.log" 2>&1 || echo "discover_deep_intronic.py failed (see $O/run.log)"
  "$PY" -I "$HERE/h7c_events.py" "$SET" "$TAG" "$S/events" >/dev/null || echo "h7c_events.py failed (missing sample outputs?)"
fi
"$PY" -I "$HERE/h7c_count.py" "$SET" "$A" >"$S/event_junction_reads.tsv"
"$PY" -I "$HERE/h7c_summary.py" "$SET" "$TAG" >"$S/summary.md"
echo "done: $S"
