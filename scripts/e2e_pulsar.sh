#!/usr/bin/env bash
# H5 end-to-end smoke: simulate every platform/library PULSAR supports, align with PULSAR, score.
#
#   scripts/e2e_pulsar.sh <pulsar-binary> [reads=20000] [out=target/e2e]
#
# Writes results/raw/H5_e2e.json (gitignored); summarise into results/H5_e2e.md.
set -euo pipefail
cd "$(dirname "$0")/.."
PULSAR=${1:?usage: e2e_pulsar.sh <pulsar-binary> [reads] [out]}
READS=${2:-20000}
OUT=${3:-target/e2e}
cargo build -q --release
SIM=target/release/pulsar-sim
mkdir -p "$OUT" results/raw
# ponytail: resource caps are for an interactive workstation; drop systemd-run on the cluster.
cap() { systemd-run --user --scope -q -p MemoryMax=12G -p CPUQuota=800% "$@"; }

run() {
  local name=$1 mode=$2
  shift 2
  local d=$OUT/$name
  rm -rf "$d"
  "$SIM" simulate --mode "$mode" --reads "$READS" --threads 8 --seed 42 --out-dir "$d" "$@" >/dev/null
  local inp ext=sam
  if [[ $mode == sr ]]; then
    ext=bam
    if [[ -f $d/R2.fq ]]; then inp=(--pair "$d/R1.fq" "$d/R2.fq"); else inp=(--single "$d/R1.fq"); fi
  else
    inp=(--long "$d/R1.fq")
  fi
  if ! cap "$PULSAR" align --preset "$mode" --threads 8 --fasta "$d/reference.fa" \
    --gtf "$d/transcripts.gtf" "${inp[@]}" -o "$d/pulsar.$ext" >"$d/align.log" 2>&1; then
    printf '"%s": {"error": %s}' "$name" "$(tail -1 "$d/align.log" | python3 -c 'import json,sys;print(json.dumps(sys.stdin.read().strip()))')"
    return 0
  fi
  "$SIM" score --truth-dir "$d" --sam "$d/pulsar.$ext" --out "$d/score.json" >/dev/null
  printf '"%s": %s' "$name" "$(cat "$d/score.json")"
}

{
  echo "{\"git_sha\": \"$(git rev-parse HEAD)\", \"seed\": 42, \"reads\": $READS, \"pulsar\": \"$("$PULSAR" --version)\", \"runs\": {"
  run sr_reverse sr; echo ,
  run sr_unstranded sr --strandedness unstranded; echo ,
  run sr_single sr --single; echo ,
  run sr_2x250 sr --read-len 250 --frag-mean 500 --frag-sd 80; echo ,
  run ont_drna ont-drna; echo ,
  run ont_drna_rna002 ont-drna --drna-chemistry rna002; echo ,
  run ont_cdna ont-cdna; echo ,
  run hifi hifi
  echo "}}"
} >results/raw/H5_e2e.json
python3 -c "import json; json.load(open('results/raw/H5_e2e.json'))" && echo "wrote results/raw/H5_e2e.json"
