#!/usr/bin/env bash
#SBATCH --job-name=h21
#SBATCH --partition=short
#SBATCH --exclude=hpc-cpu-43
#SBATCH --output=logs/%x.%A_%a.log
# H21 (experiments/HYPOTHESES.md): per-sample technical covariates + winner's-curse eQTL correction vs real Geuvadis.
# Run from $C (below) with code/ = scripts/cluster, pulsar_src/ = `git archive v0.19.0` of PULSAR and sim_src/ =
# `git archive <sha>` of pulsar-sim (both extracted with `tar -m`: scratch purges old mtimes). Reuses H16 $G/prep.
#
#   sbatch -c 16 --mem 32G h21_run.sh build
#   sbatch -c 2 --mem 16G h21_run.sh prep
#   sbatch --array=1-80 -c 16 --mem 48G -t 4:00:00 h21_run.sh real fit|eval
#   sbatch --array=1-5 -c 16 --mem 64G -t 4:00:00 h21_run.sh pilot
#   sbatch --array=1-80 -c 2 --mem 8G h21_run.sh qc real_fit|real_eval|aln_B|aln_C      (pilot runs its own QC)
#   sbatch --array=1-80 -c 2 --mem 8G h21_run.sh dups real_eval|aln_B|aln_C   (reported, not gated)
#   sbatch -c 2 --mem 8G h21_run.sh fit
#   sbatch -p medium -t 24:00:00 -c 32 --mem 96G h21_run.sh sim B|C
#   sbatch --array=1-80 -c 16 --mem 48G -t 4:00:00 h21_run.sh align B|C
#   sbatch -c 16 --mem 64G -t 4:00:00 h21_run.sh eval
set -euo pipefail
U=/data/cephfs-1/scratch/groups/scholl/users/$USER
C=$U/confound G=$U/geno
MF=/data/cephfs-1/work/groups/scholl/users/$USER/miniforge/envs
SAMTOOLS=$MF/freebayes/bin/samtools PY=$MF/annotation/bin/python3
PIDX=$U/h7_cohort/grch38_gencode_v46.primary.lowmem.pidx
D=$HOME/work/PULSAR/data/raw/h9_large
PULSAR=$C/target_pulsar/release/pulsar SIM=$C/target_sim/release/pulsar-sim
T=${SLURM_CPUS_PER_TASK:-16}
i=${SLURM_ARRAY_TASK_ID:-0}
cd "$C"
ids() { [[ $1 == fit || $1 == real_fit ]] && cat prep/fit_ids.txt || cat "$G/prep/eval_ids.txt"; }
ind() { ids "$1" | awk -v i="$i" 'NR == i {print}'; }
READS=(--read-len 75 --frag-mean 185 --frag-sd 90 --strandedness unstranded --seed 42 --gzip --no-sam)
# Calibration grid: pre_mrna_fraction degradation_per_kb mt_fraction rrna_fraction
GRID=("0 0 0.01 0" "0.05 0.25 0.05 0.002" "0.1 0.5 0.1 0.01" "0.2 1 0.2 0.03" "0.35 2 0.3 0.08")

align_one() { # <out prefix> <PULSAR input flags...>: genes/fraser tables + sorted, indexed BAM; genes.tsv last
  local o=$1 && shift
  "$PULSAR" align --fasta "$D/GRCh38.fa" --gtf "$D/gencode.v46.gtf" --index "$PIDX" --threads "$T" --primary-only \
    --low-mem "$@" --out-counts "$o.tmp.genes.tsv" --out-fraser "$o.fraser.tsv" -o "$o.unsorted.bam" 2>"$o.log"
  "$SAMTOOLS" sort -@4 -m 1G -o "$o.bam" "$o.unsorted.bam" && "$SAMTOOLS" index "$o.bam" && rm "$o.unsorted.bam"
  mv "$o.tmp.genes.tsv" "$o.genes.tsv"
}

sim_design() { # <arm> [depth]: H16 sim-G design (null cohort, genotypes, GTEx LCL QTLs)
  printf 'samples = 80\ndepth = %s\nde_fraction = 0.0\nexpression_outlier_freq = 0.0\nsplicing_outlier_freq = 0.0\n' \
    "${2:-5000000}"
  printf 'genotype_vcf = "%s/prep/panel.vcf.gz"\nqtl_tsv = "%s/prep/qtl_wc.tsv"\ngenotype_samples = [' "$G" "$C"
  paste -sd, <(sed 's/.*/"&"/' "$G/prep/eval_ids.txt") | tr -d '\n'
  printf ']\n'
}

case ${1:?step} in
  build)
    export PATH=$HOME/.cargo/bin:$PATH CARGO_BUILD_JOBS=$T
    (cd pulsar_src && cargo build --release --locked -p pulsar-cli --target-dir "$C/target_pulsar")
    (cd sim_src && cargo build --release --locked -p sim-cli --target-dir "$C/target_sim") ;;
  prep)
    mkdir -p data prep
    m=$(tar -tf "$G/data/GTEx_Analysis_v8_eQTL.tar" | grep 'EBV-transformed_lymphocytes.v8.egenes.txt.gz')
    tar -xmf "$G/data/GTEx_Analysis_v8_eQTL.tar" -C data "$m"
    sha256sum "data/$m"
    "$PY" -I code/h21_prep.py "$G" "$D/gencode.v46.gtf" "data/$m" prep ;;
  real) # first 6M pairs of the individual's Geuvadis run, aligned like the simulated samples
    s=${2:?fit|eval} n=$(ind "$s") && mkdir -p "real_$s" && a=real_$s/$n
    tsv=prep/fit.tsv && [[ $s == eval ]] && tsv=$G/prep/eval.tsv
    row=$(awk -F'\t' -v n="$n" '$NF == n' "$tsv")
    [[ -s $a.genes.tsv ]] && exit 0
    for m in 1 2; do
      url=$(cut -f$((3 + m)) <<<"$row")
      (curl -fsS --retry 5 --retry-connrefused --retry-delay 30 "$url" || true) | (zcat 2>/dev/null || true) | head -n 24000000 | gzip -1 >"$a.R$m.fq.gz"
    done
    [[ $(zcat "$a.R1.fq.gz" | wc -l) == 24000000 && $(zcat "$a.R2.fq.gz" | wc -l) == 24000000 ]] || { echo "short $n" >&2; exit 3; }
    cut -f1 <<<"$row" >"$a.run"
    align_one "$a" --pair "$a.R1.fq.gz" "$a.R2.fq.gz" && rm "$a.R1.fq.gz" "$a.R2.fq.gz" ;;
  pilot) # one-sample cohort with grid row i; aligned and QC'd like the real libraries
    p=pilot/$i && mkdir -p "$p" && read -r pm dg mt rr <<<"${GRID[$((i - 1))]}"
    printf 'pre_mrna_fraction\tdegradation_per_kb\tmt_fraction\trrna_fraction\n%s\t%s\t%s\t%s\n' "$pm" "$dg" "$mt" "$rr" \
      >"$p/technical.tsv"
    printf 'samples = 1\ndepth = 2000000\nde_fraction = 0.0\nexpression_outlier_freq = 0.0\nsplicing_outlier_freq = 0.0\ntechnical_tsv = "%s"\n' \
      "$C/$p/technical.tsv" >"$p/design.toml"
    "$SIM" cohort --design "$p/design.toml" --fasta "$D/GRCh38.fa" --gtf "$D/gencode.v46.gtf" \
      --expression-tsv "$G/prep/tpm_fit.tsv" "${READS[@]}" --threads "$T" --out-dir "$p/out" 2>"$p/sim.log"
    align_one "$p/aln" --pair "$p/out/CTRL_01/R1.fq.gz" "$p/out/CTRL_01/R2.fq.gz"
    "$PY" -I code/h21_qc.py "$p/aln.bam" prep "$SAMTOOLS" "$p/qc.json" ;;
  qc)
    d=${2:?dir} && n=$(ind "$d") && mkdir -p "qc_${d#*_}"
    "$PY" -I code/h21_qc.py "$d/$n.bam" prep "$SAMTOOLS" "qc_${d#*_}/$n.json" ;;
  dups) # reported only (added after pre-registration): positional duplicate-set sizes
    d=${2:?dir} && n=$(ind "$d") && mkdir -p "dups_${d#*_}"
    "$PY" -I code/h21_dups.py "$d/$n.bam" "dups_${d#*_}/$n.json" ;;
  fit)
    "$PY" -I code/h21_fit.py "$C" technical.tsv fit.json ;;
  sim)
    a=${2:?arm B|C} && mkdir -p "sim_$a"
    if [[ $a == B ]]; then
      sim_design B >"sim_B/design.toml"
    else
      read -r depth sdlog < <("$PY" -I -c 'import json,sys; f=json.load(open(sys.argv[1])); print(f["depth"], f["depth_sdlog"])' fit.json)
      { sim_design C "$depth"; printf 'depth_sdlog = %s\neqtl_winners_curse = true\ntechnical_tsv = "%s/technical.tsv"\n' \
        "$sdlog" "$C"; } >"sim_C/design.toml"
    fi
    /usr/bin/time -v "$SIM" cohort --design "sim_$a/design.toml" --fasta "$D/GRCh38.fa" --gtf "$D/gencode.v46.gtf" \
      --expression-tsv "$G/prep/tpm_fit.tsv" "${READS[@]}" --threads "$T" --out-dir "sim_$a/out" 2>"sim_$a/time.log" ;;
  align)
    a=${2:?arm} n=$(ind eval) s=$(awk -v i="$i" 'NR == i + 1 {print $1}' "sim_$a/out/cohort/samples.tsv")
    mkdir -p "aln_$a" && o=aln_$a/$n
    [[ -s $o.genes.tsv ]] && exit 0
    align_one "$o" --pair "sim_$a/out/$s/R1.fq.gz" "sim_$a/out/$s/R2.fq.gz"
    rm "sim_$a/out/$s/R1.fq.gz" "sim_$a/out/$s/R2.fq.gz" ;;
  eval)
    "$PY" -I code/h21_eval.py "$C" "$G" "$D/gencode.v46.gtf" "$PULSAR" eval/h21.json ;;
  *) echo "unknown step $1" >&2; exit 2 ;;
esac
