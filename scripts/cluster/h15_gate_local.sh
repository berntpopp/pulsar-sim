#!/usr/bin/env bash
# h15_gate_local.sh <dir>: run each case with bin/base and bin/perf at threads 1 and 8 in the same out dir; compare sha256 of every file. Inputs: in/ = synthetic seed-7 genome (ref.fa.gz, ann.gtf.gz, var.vcf.gz, design.toml), ev.toml = h15_events_syn.toml.
set -u
S=${1:?usage: h15_gate_local.sh <workdir with bin/base bin/perf in/ and ev.toml>}; cd "$S"
IN="--fasta in/ref.fa.gz --gtf in/ann.gtf.gz --vcf in/var.vcf.gz"
declare -A C=(
 [sr_pe_syn_events]="simulate --mode sr --reads 30000 --events ev.toml --aligner-gtf-hide-fraction 0.2"
 [sr_se_ext]="simulate --mode sr --single --reads 30000 $IN --gzip"
 [sr_pe_ext_events]="simulate --mode sr --reads 30000 $IN --events ev.toml --gzip --no-sam"
 [ont_cdna_ext]="simulate --mode ont-cdna --reads 5000 $IN"
 [hifi_ext_events]="simulate --mode hifi --reads 5000 $IN --events ev.toml --gzip"
 [cohort_ext]="cohort --samples 4 --cases 1 --design in/design.toml $IN --gzip"
)
fail=0
for name in $(printf '%s\n' "${!C[@]}" | sort); do
  for t in 1 8; do
    for tag in base perf; do
      rm -rf gate_out; timeout 600 bin/$tag ${C[$name]} --threads $t --seed 7 --out-dir gate_out >/dev/null 2>gate_$tag.err || { echo "RUNFAIL $tag $name t$t"; cat gate_$tag.err; }
      (cd gate_out && find . -type f | sort | xargs sha256sum) > sha_${name}_t${t}_$tag.txt
    done
    n=$(wc -l < sha_${name}_t${t}_base.txt)
    if [ "$n" -gt 0 ] && cmp -s sha_${name}_t${t}_base.txt sha_${name}_t${t}_perf.txt; then echo "IDENTICAL $name t$t ($n files)"; else echo "DIFF $name t$t"; diff sha_${name}_t${t}_base.txt sha_${name}_t${t}_perf.txt; fail=1; fi
  done
done
exit $fail
