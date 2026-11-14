#!/usr/bin/env bash
# H22 gate 1: h22_gate.sh <workdir> with bin/base (7223cc4), bin/perf (H22), in/ (H15 synthetic seed-7 inputs),
# ev.toml (h15_events_syn.toml), preset.toml (presets/libprep_geuvadis.toml at 7223cc4). Unset keys: the H15 cases
# and sr PE / SE with the H20b preset, base vs perf, threads 1 and 8. Keys set (loci, loci_share_sdlog,
# exact_library_size): perf threads 1 vs 8.
set -u
S=${1:?workdir} && cd "$S"
sha() { (cd "$1" && find . -type f | sort | xargs sha256sum); }
bash "$(dirname "$0")/h15_gate_local.sh" .
for c in "simulate --mode sr --reads 30000 --libprep preset.toml" \
  "simulate --mode sr --single --reads 30000 --libprep preset.toml --fasta in/ref.fa.gz --gtf in/ann.gtf.gz"; do
  for t in 1 8; do
    for tag in base perf; do rm -rf o; bin/$tag $c --threads $t --seed 7 --out-dir o >/dev/null 2>&1; sha o >p_$tag.txt; done
    cmp -s p_base.txt p_perf.txt && echo "IDENTICAL preset t$t $(wc -l <p_base.txt) files: $c" || echo "DIFF preset t$t: $c"
  done
done
{ cat preset.toml; printf 'loci_share_sdlog = 0.5\n[[loci]]\nchrom = "chr2"\nstart = 1000\nend = 3000\nshare = 0.05\ntheta = 20\n'
  printf '[[loci]]\nchrom = "chr1"\nstart = 0\nend = 9000\ntheta = 200\n'; } >loci.toml
{ cat in/design.toml; printf 'exact_library_size = true\n'; } >exact.toml
for c in "simulate --mode sr --reads 30000 --libprep loci.toml" \
  "cohort --samples 3 --design exact.toml --libprep loci.toml --fasta in/ref.fa.gz --gtf in/ann.gtf.gz"; do
  for t in 1 8; do rm -rf o; bin/perf $c --threads $t --seed 7 --out-dir o >/dev/null 2>"keys_$t.err"; sha o >n_$t.txt; done
  [[ -s n_1.txt ]] && cmp -s n_1.txt n_8.txt && echo "KEYS_IDENTICAL t1=t8 $(wc -l <n_1.txt) files: $c" || echo "KEYS_DIFF $c"
done
