#!/usr/bin/env bash
# H21 gate 1: with no technical_tsv / eqtl_winners_curse / --degradation, every output byte is unchanged.
#   h21_identity.sh <base pulsar-sim> <new pulsar-sim> <workdir> [fasta gtf vcf tpm]
# Synthetic genome (no GRCh38): read cohort, counts-only cohort and a plain `simulate` run, threads 1 and 8.
# With the optional GRCh38 inputs the same is repeated on the real genome. Prints IDENTICAL / DIFFER.
set -euo pipefail
BASE=${1:?} NEW=${2:?} W=${3:?}
mkdir -p "$W" && cd "$W"
printf 'samples = 4\ncases = 1\ndepth = 20000\nexpression_outlier_freq = 0.01\nsplicing_outlier_freq = 0.2\n' >reads.toml
printf 'samples = 20\ncases = 4\ndepth = 2000000\n' >counts.toml
run() { # <bin> <out> <threads> <extra args...>
  local b=$1 o=$2 t=$3 && shift 3
  "$b" cohort --design reads.toml --threads "$t" --seed 42 --gzip "$@" --out-dir "$o/reads" >/dev/null
  "$b" cohort --counts-only --design counts.toml --threads "$t" --seed 42 "$@" --out-dir "$o/counts" >/dev/null
  "$b" simulate --threads "$t" --seed 7 --reads 20000 --gzip "$@" --out-dir "$o/simulate" >/dev/null
}
ref=()
[[ $# -ge 7 ]] && ref=(--fasta "$4" --gtf "$5" --vcf "$6" --expression-tsv "$7")
ok=1
for t in 1 8; do
  for b in base new; do
    bin=$BASE && [[ $b == new ]] && bin=$NEW
    rm -rf "$b.t$t" && run "$bin" "$b.t$t" "$t" "${ref[@]}"
    (cd "$b.t$t" && find . -type f | sort | xargs sha256sum) >"$b.t$t.sha256"
  done
  if cmp -s "base.t$t.sha256" "new.t$t.sha256"; then
    echo "threads $t: IDENTICAL $(wc -l <"new.t$t.sha256") files"
  else
    echo "threads $t: DIFFER" && diff "base.t$t.sha256" "new.t$t.sha256" | head && ok=0
  fi
done
((ok))
