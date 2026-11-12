#!/usr/bin/env bash
# Stream a read SUBSET of public RNA004 dRNA and PacBio Kinnex runs, align with minimap2 (GRCh38),
# and split each into a FIT half and a HELD-OUT half (see data_manifest.toml for provenance).
#
#   sbatch -p short -c 16 --mem 32G -t 2:00:00 scripts/cluster/fit_platforms.sh
#
# Never downloads a full run: `curl | samtools fastq | head` stops after N_READS reads.
set -euo pipefail
OUT=${FIT_OUT:-/data/cephfs-1/scratch/groups/scholl/users/$USER/fit_platforms}
BIN=$HOME/work/pulsar_bin
REF=$HOME/work/PULSAR/data/raw/h9_large/GRCh38.fa
N_READS=${N_READS:-200000}
T=${SLURM_CPUS_PER_TASK:-16}
mkdir -p "$OUT" && cd "$OUT"

ONT=https://ont-open-data.s3.amazonaws.com/UHRR_HG002_2026.06/basecalls/dRNA/HAC/HG002/RNA004/HG002_RNA004_PolyA_1/HG002_RNA004_PolyA_1.bam
PB=https://downloads.pacbcloud.com/public/dataset/Kinnex-full-length-RNA/DATA-Revio-HG002-1

fetch() { # url out.fq.gz
  [[ -s $2 ]] && return 0
  curl -sL "$1" | "$BIN/samtools" fastq -T '*' - 2>/dev/null | head -n $((4 * N_READS)) | gzip -n >"$2.tmp" || true
  mv "$2.tmp" "$2"
}
fetch "$ONT" rna004.fq.gz
fetch "$PB/2-FLNC/flnc.bam" kinnex_flnc.fq.gz
fetch "$PB/1-Sreads/segmented.bam" kinnex_sreads.fq.gz
sha256sum ./*.fq.gz >subsets.sha256
ls -l ./*.fq.gz >>subsets.sha256

align() { # preset-args... -- in.fq.gz out.bam
  local args=() && while [[ $1 != -- ]]; do args+=("$1") && shift; done && shift
  [[ -s $2 ]] && return 0
  "$BIN/minimap2" -t "$T" "${args[@]}" "$REF" "$1" | "$BIN/samtools" sort -@4 -o "$2" -
  "$BIN/samtools" index "$2"
}
align -ax splice -uf -k14 --secondary=no -- rna004.fq.gz rna004.bam
align -ax splice:hq -uf --secondary=no -- kinnex_flnc.fq.gz kinnex_flnc.bam
align -ax splice:hq -uf --secondary=no -- kinnex_sreads.fq.gz kinnex_sreads.bam

# FIT = even read-name hash, HELD-OUT = odd (deterministic, input-order independent).
for s in rna004 kinnex_flnc; do
  for half in fit heldout; do
    [[ -s ${s}_$half.bam ]] && continue
    want=$([[ $half == fit ]] && echo 0 || echo 1)
    "$BIN/samtools" view -h "$s.bam" |
      awk -v w="$want" 'BEGIN{FS="\t"} /^@/{print;next} {h=0; for(i=1;i<=length($1);i++) h=(h*31+index("0123456789abcdefghijklmnopqrstuvwxyz-_/:.ABCDEFGHIJKLMNOPQRSTUVWXYZ",substr($1,i,1)))%1000003; if(h%2==w) print}' |
      "$BIN/samtools" view -b -o "${s}_$half.bam" -
    "$BIN/samtools" index "${s}_$half.bam"
  done
done
for b in ./*.bam; do echo "== $b" && "$BIN/samtools" flagstat "$b" | head -8; done
