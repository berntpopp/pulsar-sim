#!/bin/bash
#SBATCH -p short --exclude=hpc-node -c 16 --mem=48G -t 2:00:00 -J pe250_build -o ${SCRATCH:-/tmp/pulsar-scratch}/twopass/log/fixbuild.%j.log
# Build fix/pe250-panic (fix/pe250-panic head). Byte identity vs v0.18.0 and thread determinism on H7b CASE_01 (2x150, 11.4M fragments).
set -eo pipefail
T=${SCRATCH:-/tmp/pulsar-scratch}/twopass; W=$T/pe250fix
export PATH=$HOME/.cargo/bin:${WORK_ROOT:-$HOME}/miniforge/envs/freebayes/bin:$PATH
[[ -d $W/target ]] || cp -r $T/target $W/target
(cd $W/src && CARGO_TARGET_DIR=$W/target cargo build --release -q -p pulsar-cli)
cp $W/target/release/pulsar $W/pulsar_fix
echo built
H=${SCRATCH:-/tmp/pulsar-scratch}/h7b/sim/CASE_01; D=$HOME/work/pulsar/data/raw/h9_large
for t in 16 7; do
  $W/pulsar_fix align --fasta $D/GRCh38.fa --gtf $D/gencode.v46.gtf --index ${SCRATCH:-/tmp/pulsar-scratch}/h7_cohort/grch38_gencode_v46.primary.lowmem.pidx \
    --threads $t --primary-only --low-mem --fq1 $H/R1.fq.gz --fq2 $H/R2.fq.gz -o $W/id_t$t.bam 2>/dev/null
  echo "threads $t: $(samtools view $W/id_t$t.bam | md5sum)"
done
echo "v0.18.0 (learnjx h7bA CASE_01): 3b22d856ae9b657ca42d1d9a5421bc7c"
