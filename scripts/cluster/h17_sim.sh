#!/usr/bin/env bash
#SBATCH --job-name=h17_sim
#SBATCH --partition=medium
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=24:00:00
#SBATCH --output=%x.%j.log
# H17: whole-genome fusion-panel simulation (GRCh38 + GENCODE v46 + HG002), then truth self-checks.
#
#   sbatch h17_sim.sh <out_dir> <mode> <reads> <events.toml> [simulate flags...]
set -euo pipefail
OUT=${1:?out} MODE=${2:?mode} READS=${3:?reads} EVENTS=${4:?events}
shift 4
F=/data/cephfs-1/scratch/groups/scholl/users/$USER/fusion
SIM=${H17_SIM:-$F/src/target/release/pulsar-sim}
D=/data/cephfs-1/scratch/groups/scholl/users/$USER/pulsar_h9/data/raw/h9_large
mkdir -p "$OUT"
/usr/bin/time -v "$SIM" simulate --mode "$MODE" --reads "$READS" --events "$EVENTS" "$@" \
  --fasta "$D/GRCh38.fa" --gtf "$D/gencode.v46.gtf" --vcf "$D/HG002_GRCh38_v4.2.1_phased.vcf.gz" \
  --threads "${SLURM_CPUS_PER_TASK:-32}" --gzip --no-sam --seed 42 --out-dir "$OUT" 2>"$OUT/sim_time.log"
rm -f "$OUT/reference.fa"  # 3 GB copy of the input FASTA
"$F/env_arriba/bin/samtools" quickcheck -v "$OUT/truth.bam"
"$F/env_arriba/bin/samtools" flagstat -@ 8 "$OUT/truth.bam" >"$OUT/flagstat.txt"
"$SIM" score-fusions --truth "$OUT/truth_fusions.tsv" --calls "$OUT/truth_fusions.tsv" --tolerance 0 \
  --out "$OUT/self_score.json" >/dev/null
echo ok
