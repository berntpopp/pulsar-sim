#!/usr/bin/env bash
#SBATCH --job-name=h20
#SBATCH --partition=short
#SBATCH --exclude=hpc-cpu-43
#SBATCH --output=%x.%j.log
# H20 (experiments/HYPOTHESES.md): library-prep artefacts vs held-out Geuvadis. Work dir $SCR/libprep with
# src/ = this checkout (rsync), real/ = the 8 H16 PULSAR BAMs (train.txt / test.txt), prep/tpm_fit.tsv = H16
# fit-set TPM. One step per call:
#
#   sbatch -c 16 --mem 16G h20_run.sh build
#   sbatch -c 2 --mem 8G h20_run.sh regions
#   sbatch -c 2 --mem 8G h20_run.sh real <individual>
#   sbatch -c 16 --mem 48G -t 4:00:00 h20_run.sh sim <label> <seed> <pairs> <libprep.toml|none> truth|align
set -euo pipefail
SCR=/data/cephfs-1/scratch/groups/scholl/users/$USER
W=$SCR/libprep
D=$HOME/work/PULSAR/data/raw/h9_large # GRCh38 + GENCODE v46 (read only)
export PATH=/data/cephfs-1/work/groups/scholl/users/$USER/miniforge/envs/freebayes/bin:$PATH # samtools
PULSAR=$SCR/deprec/target_pulsar_fix5/release/pulsar # as H16 (fix/outrider-calibration d6cfcab)
PIDX=$SCR/h7_cohort/grch38_gencode_v46.primary.lowmem.pidx
SIM=$W/target/release/pulsar-sim
PY="python3 -I $W/src/scripts/cluster/h20_libprep.py"
T=${SLURM_CPUS_PER_TASK:-16}
cd "$W" && mkdir -p stats sim logs

case ${1:?step} in
  build)
    export PATH=$HOME/.cargo/bin:$PATH CARGO_BUILD_JOBS=$T
    (cd src && cargo build --release --locked -p sim-cli --target-dir "$W/target") ;;
  regions)
    $PY regions "$D/gencode.v46.gtf" >regions.bed
    # GENCODE names unplaced contigs differently from the analysis set: keep contigs the FASTA has.
    awk 'NR == FNR {ok[$1] = 1; next} ok[$1] {printf "%s:%d-%d\n", $1, $2 + 1, $3}' "$D/GRCh38.fa.fai" regions.bed >regions.txt
    samtools faidx "$D/GRCh38.fa" -r regions.txt >regions.fa ;;
  real)
    $PY stats "real/${2:?individual}.bam" regions.fa >"stats/real_$2.json" ;;
  sim)
    label=${2:?} seed=${3:?} pairs=${4:?} lp=${5:?} how=${6:?truth|align} o=sim/$2
    rm -rf "$o" && mkdir -p "$o"
    extra=() && [[ $lp != none ]] && extra=(--libprep "$lp")
    /usr/bin/time -v "$SIM" simulate --fasta "$D/GRCh38.fa" --gtf "$D/gencode.v46.gtf" \
      --expression-tsv prep/tpm_fit.tsv --read-len 75 --frag-mean 185 --frag-sd 90 --strandedness unstranded \
      --reads "$pairs" --threads "$T" --seed "$seed" --sample-id "$label" --gzip --no-sam "${extra[@]}" \
      --out-dir "$o/out" 2>"$o/time.log"
    rm -f "$o/out/reference.fa" "$o/out/transcripts.gtf" "$o/out/aligner.gtf"
    if [[ $how == truth ]]; then
      bam=$o/out/truth.bam
    else
      "$PULSAR" align --fasta "$D/GRCh38.fa" --gtf "$D/gencode.v46.gtf" --index "$PIDX" --threads "$T" \
        --primary-only --low-mem --pair "$o/out/R1.fq.gz" "$o/out/R2.fq.gz" -o "$o/aln.bam" 2>"$o/align.log"
      bam=$o/aln.bam
    fi
    $PY stats "$bam" regions.fa >"stats/sim_$label.json"
    rm -f "$o/out/R1.fq.gz" "$o/out/R2.fq.gz" ;;
  *) echo "unknown step $1" >&2; exit 2 ;;
esac
