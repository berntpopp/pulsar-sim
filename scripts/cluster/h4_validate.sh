#!/usr/bin/env bash
# H4b: score the FROZEN simulator against NEW real samples (other sample / run / lab / instrument)
# and measure the real-vs-real noise floor (fit sample vs each new sample) with the same extractor.
# Needs the fit halves from scripts/cluster/fit_platforms.sh. Run from a checkout with a release build:
#
#   GIT_SHA=$(git rev-parse --short HEAD) sbatch -p short -c 16 --mem 48G -t 4:00:00 scripts/cluster/h4_validate.sh
#
# Never downloads a full run: `curl | ... | head` stops after N_READS reads (see data_manifest.toml).
set -euo pipefail
OUT=${H4B_OUT:-/data/cephfs-1/scratch/groups/scholl/users/$USER/h4b_validate}
FIT=${FIT_OUT:-/data/cephfs-1/scratch/groups/scholl/users/$USER/fit_platforms}
SIM=${PULSAR_SIM:-$PWD/target/release/pulsar-sim}
RAW=$PWD/results/raw
TOOLS=$HOME/work/pulsar_bin
REFDIR=$HOME/work/PULSAR/data/raw/h9_large
REF=$REFDIR/GRCh38.fa
N_READS=${N_READS:-200000}
T=${SLURM_CPUS_PER_TASK:-16}
SEED=42
SHA=${GIT_SHA:-HEAD}
mkdir -p "$OUT" "$RAW" && cd "$OUT"

ONT=https://ont-open-data.s3.amazonaws.com/UHRR_HG002_2026.06/basecalls/dRNA/HAC
PB=https://downloads.pacbcloud.com/public/dataset/Kinnex-full-length-RNA
ENA=https://ftp.sra.ebi.ac.uk/vol1/fastq
# mode id url  (fit sample per mode: ont-drna -> rna004_heldout, hifi -> kinnex_flnc_heldout)
LONG=(
  "ont-drna rna004_hg002_rep2 $ONT/HG002/RNA004/HG002_RNA004_PolyA_2/HG002_RNA004_PolyA_2.bam"
  "ont-drna rna004_uhrr $ONT/UHRR/RNA004/UHRR_RNA004_PolyA_1/UHRR_RNA004_PolyA_1.bam"
  "ont-drna rna004_hek293t $ENA/ERR137/015/ERR13726215/ERR13726215.fastq.gz"
  "ont-drna rna004_vcap $ENA/SRR307/003/SRR30786403/SRR30786403_1.fastq.gz"
  "hifi kinnex_scri_heart $PB/DATA-Revio-SCRI-Sample3-Heart-Control/2-FLNC/flnc.bam"
  "hifi kinnex_uhrr $PB/DATA-Revio-UHRR/2-FLNC/flnc-1.bam"
  "hifi isoseq_sq2_uhrr $PB/DATA-SQ2-UHRR/2-FLNC/flnc-1.bam"
)
declare -A FITBAM=([ont-drna]=$FIT/rna004_heldout.bam [hifi]=$FIT/kinnex_flnc_heldout.bam)
declare -A PRESET=([ont-drna]="-ax splice -uf -k14" [hifi]="-ax splice:hq -uf")

fetch() { # url out.fq.gz
  [[ -s $2 ]] && return 0
  if [[ $1 == *.bam ]]; then curl -sL "$1" | "$TOOLS/samtools" fastq -T '*' - 2>/dev/null
  else curl -sL "$1" | gzip -dc 2>/dev/null; fi | head -n $((4 * N_READS)) | gzip -n >"$2.tmp" || true
  mv "$2.tmp" "$2"
}

realism() { # mode real.bam fasta sim_dir tag
  [[ -s $RAW/H4b_$5.json ]] && return 0
  "$SIM" realism --mode "$1" --real-bam "$2" --fasta "$3" --sim-dir "$4" --git-sha "$SHA" \
    --out-json "$RAW/H4b_$5.json" --out-md "$RAW/H4b_$5.md" >/dev/null
}

# A real BAM posing as a sim dir (truth.bam + reference.fa) gives the real-vs-real distance.
as_simdir() { # real.bam fasta dir
  mkdir -p "$3" && ln -sf "$1" "$3/truth.bam" && ln -sf "$2" "$3/reference.fa"
}

# ---- long reads: simulated side (chr1 + chr22, as h4_fit_platforms.sh) ----
mkdir -p sim
[[ -s sim/ref.fa ]] || "$TOOLS/samtools" faidx "$REF" chr1 chr22 >sim/ref.fa
[[ -s sim/ref.gtf ]] || awk '$1=="chr1"||$1=="chr22"' "$REFDIR/gencode.v46.gtf" >sim/ref.gtf
for mode in ont-drna hifi; do
  [[ -s sim/$mode/truth.bam ]] || "$SIM" simulate --mode "$mode" --fasta sim/ref.fa --gtf sim/ref.gtf \
    --reads 20000 --threads "$T" --seed $SEED --no-sam --out-dir "sim/$mode"
  realism "$mode" "${FITBAM[$mode]}" "$REF" "sim/$mode" "${mode}_sim_vs_fit"
done

# ---- long reads: new samples ----
for row in "${LONG[@]}"; do
  read -r mode id url <<<"$row"
  fetch "$url" "$id.fq.gz"
  if [[ ! -s $id.bam ]]; then
    # shellcheck disable=SC2086 # preset is a word list
    "$TOOLS/minimap2" -t "$T" ${PRESET[$mode]} --secondary=no "$REF" "$id.fq.gz" |
      "$TOOLS/samtools" sort -@4 -o "$id.bam" -
    "$TOOLS/samtools" index "$id.bam"
  fi
  realism "$mode" "$id.bam" "$REF" "sim/$mode" "${mode}_sim_vs_$id"
  as_simdir "${FITBAM[$mode]}" "$REF" "rvr_$id"
  realism "$mode" "$id.bam" "$REF" "rvr_$id" "${mode}_fit_vs_$id"
done

# ---- short reads: Geuvadis chrX subsets, all re-aligned with one STAR command ----
NF=https://raw.githubusercontent.com/nf-core/test-datasets/rnasplice/chrX_subset
mkdir -p sr && cd sr
for f in reference/X.fa.gz reference/genes_chrX.gtf; do [[ -s ${f#*/} ]] || curl -sfL -o "${f#*/}" "$NF/$f"; done
[[ -s X.fa ]] || gzip -dc X.fa.gz >X.fa
[[ -s star/SA ]] || "$TOOLS/STAR" --runMode genomeGenerate --runThreadN "$T" --genomeDir star \
  --genomeFastaFiles X.fa --sjdbGTFfile genes_chrX.gtf --sjdbOverhang 74 --genomeSAindexNbases 12 >/dev/null
for acc in ERR188383 ERR188428 ERR188454 ERR204916; do
  for m in 1 2; do [[ -s ${acc}_$m.fq.gz ]] || curl -sfL -o "${acc}_$m.fq.gz" "$NF/testdata/${acc}_chrX_$m.fastq.gz"; done
  if [[ ! -s $acc.bam ]]; then
    "$TOOLS/STAR" --runThreadN "$T" --genomeDir star --readFilesIn "${acc}_1.fq.gz" "${acc}_2.fq.gz" \
      --readFilesCommand zcat --outSAMtype BAM Unsorted --outSAMattributes NH HI AS nM NM MD \
      --outFileNamePrefix "$acc." >/dev/null
    "$TOOLS/samtools" sort -o "$acc.bam" "$acc.Aligned.out.bam" && rm "$acc.Aligned.out.bam"
  fi
done
sha256sum ./*.fq.gz X.fa.gz genes_chrX.gtf >inputs.sha256
# Log-normal fragments matched to ERR188383's unspliced TLEN (median 164, IQR 130-250 bp; the other
# three subsets have medians 161-174): sigma 0.47 -> arithmetic mean 185, SD 90.
[[ -s sim_sr/truth.bam ]] || "$SIM" simulate --mode sr --fasta X.fa.gz --gtf genes_chrX.gtf --reads 4000 \
  --read-len 75 --frag-mean 185 --frag-sd 90 --threads 4 --seed $SEED --out-dir sim_sr
realism sr ERR188383.bam X.fa sim_sr sr_sim_vs_fit
for acc in ERR188428 ERR188454 ERR204916; do
  realism sr "$acc.bam" X.fa sim_sr "sr_sim_vs_$acc"
  as_simdir "$PWD/ERR188383.bam" "$PWD/X.fa" "rvr_$acc"
  realism sr "$acc.bam" X.fa "rvr_$acc" "sr_fit_vs_$acc"
done
cd "$OUT"

sha256sum ./*.fq.gz >subsets.sha256
ls -l ./*.fq.gz >>subsets.sha256
for b in ./*.bam sr/*.bam; do echo "== $b" && "$TOOLS/samtools" flagstat "$b" | sed -n '1p;7p'; done
