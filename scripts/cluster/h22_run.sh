#!/usr/bin/env bash
#SBATCH --job-name=h22
#SBATCH --partition=short
#SBATCH --exclude=hpc-cpu-43
#SBATCH --output=logs/%x.%A_%a.log
# H22 (experiments/HYPOTHESES.md): rRNA / chrM locus contamination, library-size spread, junction-call tail.
# Work dir $R = $SCR/rrna with code/ = scripts/cluster and sim_src-<sha>.tgz = `git archive <sha>` of pulsar-sim.
# PULSAR v0.19.0 = the int191 build (`pulsar --version` 0.19.0). One step per call:
#
#   sbatch --array=1-8%2 -c 16 --mem 48G -t 4:00:00 h22_run.sh real     # H20 split: lines 1-4 train, 5-8 held-out
#   sbatch -c 16 --mem 32G -t 1:00:00 h22_run.sh build <sha>                      # sim_src-<sha>.tgz -> target_<sha>
#   sbatch -p medium -t 24:00:00 -c 32 --mem 96G h22_run.sh csim <arm> <sha> [libprep.toml]   # 80-sample cohort
#   sbatch --array=1-80 -c 16 --mem 48G -t 4:00:00 h22_run.sh calign <arm>
#   sbatch --array=1-80 -c 2 --mem 8G h22_run.sh cqc <arm>                # h21_qc.py + h21_dups.py of aln_<arm>
#   sbatch --array=1-8 -c 2 --mem 16G h22_run.sh rscan                     # h20 stats + h22 scan of real/<ind>.bam
#   sbatch -c 16 --mem 48G -t 4:00:00 h22_run.sh ssim <label> <seed> <libprep.toml> <sha>   # 6M pairs, aligned
#   sbatch -c 2 --mem 8G h22_run.sh fit                                    # fit/loci.toml from train scans + base_601
#   sbatch -c 2 --mem 8G h22_run.sh techfit                                # fit/technical.tsv, fit/tech.json
#   sbatch -c 8 --mem 32G -t 2:00:00 h22_run.sh eval                       # eval/h22.json
# Arms: ssim base_601 / before_<s> with the 7223cc4 preset (src_7223cc4/presets), check_602 with fit/loci.toml,
# after_<s> with fit/preset_h22.toml (= presets/libprep_geuvadis_h22.toml); csim Crep 7223cc4 (empty arm file) and
# csim D <sha> fit/preset_h22_cohort.toml (chrM locus share set to 0), arm_D.toml = exact_library_size = true,
# depth_sdlog = 0.0039, technical_tsv = fit/technical.tsv.
set -euo pipefail
U=/data/cephfs-1/scratch/groups/scholl/users/$USER
R=$U/rrna G=$U/geno C=$U/confound
MF=/data/cephfs-1/work/groups/scholl/users/$USER/miniforge/envs
SAMTOOLS=$MF/freebayes/bin/samtools PY=$MF/annotation/bin/python3
export PATH=$MF/freebayes/bin:$PATH # samtools for h20_libprep.py / h22_loci.py
PIDX=$U/h7_cohort/grch38_gencode_v46.primary.lowmem.pidx
D=$HOME/work/PULSAR/data/raw/h9_large
PULSAR=$U/int191/acc/target-v0190/release/pulsar SIM=$R/target_sim/release/pulsar-sim
T=${SLURM_CPUS_PER_TASK:-16}
i=${SLURM_ARRAY_TASK_ID:-0}
cd "$R"
H20=(HG00285 HG00380 HG00180 NA12399 NA20758 HG00315 HG00123 NA19117)

align_one() { # <out prefix> <PULSAR input flags...>: genes/fraser tables + sorted, indexed BAM; genes.tsv last
  local o=$1 && shift
  "$PULSAR" align --fasta "$D/GRCh38.fa" --gtf "$D/gencode.v46.gtf" --index "$PIDX" --threads "$T" --primary-only \
    --low-mem "$@" --out-counts "$o.tmp.genes.tsv" --out-fraser "$o.fraser.tsv" -o "$o.unsorted.bam" 2>"$o.log"
  "$SAMTOOLS" sort -@4 -m 1G -o "$o.bam" "$o.unsorted.bam" && "$SAMTOOLS" index "$o.bam" && rm "$o.unsorted.bam"
  mv "$o.tmp.genes.tsv" "$o.genes.tsv"
}

case ${1:?step} in
  build)
    export PATH=$HOME/.cargo/bin:$PATH CARGO_BUILD_JOBS=$T
    rm -rf "src_$2" && mkdir -p "src_$2" && tar -xmzf "sim_src-$2.tgz" -C "src_$2"
    (cd "src_$2" && cargo build --release --locked -p sim-cli --target-dir "$R/target_$2") ;;
  csim) # cohort arm: H21 arm C design with the keys of arm_<arm>.toml replaced; optional --libprep <toml>
    a=${2:?arm} && mkdir -p "sim_$a" && keys=$(cut -d' ' -f1 "arm_$a.toml" | paste -sd'|')
    { grep -vE "^(${keys:-@}) " "$C/sim_C/design.toml"; cat "arm_$a.toml"; } >"sim_$a/design.toml"
    lp=() && [[ -n ${4:-} ]] && lp=(--libprep "$4")
    /usr/bin/time -v "$R/target_${3:?sha}/release/pulsar-sim" cohort --design "sim_$a/design.toml" --fasta "$D/GRCh38.fa" \
      --gtf "$D/gencode.v46.gtf" --expression-tsv "$G/prep/tpm_fit.tsv" --read-len 75 --frag-mean 185 --frag-sd 90 \
      --strandedness unstranded --seed 42 --gzip --no-sam --threads "$T" "${lp[@]}" --out-dir "sim_$a/out" 2>"sim_$a/time.log" ;;
  calign)
    a=${2:?arm} n=$(awk -v i="$i" 'NR == i {print}' "$G/prep/eval_ids.txt")
    s=$(awk -v i="$i" 'NR == i + 1 {print $1}' "sim_$a/out/cohort/samples.tsv")
    mkdir -p "aln_$a" && o=aln_$a/$n
    [[ -s $o.genes.tsv ]] && exit 0
    align_one "$o" --pair "sim_$a/out/$s/R1.fq.gz" "sim_$a/out/$s/R2.fq.gz"
    rm "sim_$a/out/$s/R1.fq.gz" "sim_$a/out/$s/R2.fq.gz" ;;
  real) # first 6M pairs of an H20 individual's Geuvadis run, aligned with v0.19.0
    n=${H20[$((i - 1))]} && mkdir -p real && a=real/$n
    [[ -s $a.genes.tsv ]] && exit 0
    row=$(cat "$G/prep/eval.tsv" "$G/prep/fit.tsv" | awk -F'\t' -v n="$n" '$NF == n' | head -1)
    for m in 1 2; do
      url=$(cut -f$((3 + m)) <<<"$row")
      (curl -fsS --retry 8 --retry-all-errors --retry-delay 60 "$url" || true) | (zcat 2>/dev/null || true) | head -n 24000000 | gzip -1 >"$a.R$m.fq.gz"
    done
    [[ $(zcat "$a.R1.fq.gz" | wc -l) == 24000000 && $(zcat "$a.R2.fq.gz" | wc -l) == 24000000 ]] || { echo "short $n" >&2; exit 3; }
    cut -f1 <<<"$row" >"$a.run"
    align_one "$a" --pair "$a.R1.fq.gz" "$a.R2.fq.gz" && rm "$a.R1.fq.gz" "$a.R2.fq.gz" ;;
  cqc)
    a=${2:?arm} n=$(awk -v i="$i" 'NR == i {print}' "$G/prep/eval_ids.txt") && mkdir -p "qc_$a" "dups_$a"
    "$PY" -I code/h21_qc.py "aln_$a/$n.bam" "$C/prep" "$SAMTOOLS" "qc_$a/$n.json"
    "$PY" -I code/h21_dups.py "aln_$a/$n.bam" "dups_$a/$n.json" ;;
  rscan)
    n=${H20[$((i - 1))]} && mkdir -p stats scans
    "$PY" -I code/h20_libprep.py stats "real/$n.bam" "$U/libprep/regions.fa" >"stats/real_$n.json"
    "$PY" -I code/h22_loci.py scan "real/$n.bam" "scans/real_$n.json" ;;
  ssim) # single-sample run as H20 (6M pairs, fit TPM), truth PCR fraction, aligned, stats + scan
    l=${2:?label} seed=${3:?} lp=${4:?} o=ss/$2 && rm -rf "$o" && mkdir -p "$o" stats scans
    /usr/bin/time -v "$R/target_${5:?sha}/release/pulsar-sim" simulate --fasta "$D/GRCh38.fa" --gtf "$D/gencode.v46.gtf" \
      --expression-tsv "$U/libprep/prep/tpm_fit.tsv" --read-len 75 --frag-mean 185 --frag-sd 90 --strandedness unstranded \
      --reads 6000000 --threads "$T" --seed "$seed" --sample-id "$l" --gzip --no-sam --libprep "$lp" --out-dir "$o/out" 2>"$o/time.log"
    "$PY" -I code/h22_loci.py dpcr "$o/out/truth.bam" >"$o/dpcr.txt"
    align_one "$o/aln" --pair "$o/out/R1.fq.gz" "$o/out/R2.fq.gz"
    rm -f "$o"/out/{R1,R2}.fq.gz "$o"/out/{reference.fa,transcripts.gtf,aligner.gtf} "$o/out/truth.bam"
    "$PY" -I code/h20_libprep.py stats "$o/aln.bam" "$U/libprep/regions.fa" >"stats/sim_$l.json"
    "$PY" -I code/h22_loci.py scan "$o/aln.bam" "scans/sim_$l.json" ;;
  fit)
    mkdir -p fit
    "$PY" -I code/h22_loci.py fit "$D/gencode.v46.gtf" src_7223cc4/presets/libprep_geuvadis.toml scans/sim_base_601.json \
      "$(cat ss/base_601/dpcr.txt)" "$C/qc_fit" fit/loci.toml $(printf 'scans/real_%s.json ' "${H20[@]:0:4}") ;;
  eval)
    mkdir -p eval && "$PY" -I code/h22_eval.py "$R" "$C" "$G" eval/h22.json >eval/h22.log ;;
  techfit)
    mkdir -p fit && "$PY" -I code/h21_fit.py "$C" fit/technical.tsv fit/tech.json h22 ;;
  *) echo "unknown step $1" >&2; exit 2 ;;
esac
