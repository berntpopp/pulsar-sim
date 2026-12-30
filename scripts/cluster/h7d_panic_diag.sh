#!/bin/bash
#SBATCH -p short --exclude=hpc-node -c 16 --mem=64G -t 3:00:00 -J pe250_diag -o ${SCRATCH:-/tmp/pulsar-scratch}/twopass/log/diag.%j.log
# Diagnostic build: catch_unwind per pair, dump panicking PE250 pairs with a line-table backtrace.
set -euo pipefail
T=${SCRATCH:-/tmp/pulsar-scratch}/twopass; W=$T/pe250diag
export PATH=$HOME/.cargo/bin:$PATH
[[ -d $W/target ]] || cp -r $T/target $W/target
cd $W/src && CARGO_TARGET_DIR=$W/target cargo build --profile profiling -q -p pulsar-cli 2>&1 | grep -v warning | head -5 || true
D=$HOME/work/pulsar/data/raw/h9_large; S=$T/h11_pe250/sim/${1:-CTRL_04}
RUST_BACKTRACE=1 $W/target/profiling/pulsar align --fasta $D/GRCh38.fa --gtf $D/gencode.v46.gtf \
  --index ${SCRATCH:-/tmp/pulsar-scratch}/h7_cohort/grch38_gencode_v46.primary.lowmem.pidx \
  --threads 16 --primary-only --low-mem --pair $S/R1.fq.gz $S/R2.fq.gz --out-counts $W/${1:-CTRL_04}.genes.tsv 2> $W/${1:-CTRL_04}.err
grep -c PANIC_PAIR $W/${1:-CTRL_04}.err || true
