#!/bin/bash
#SBATCH -p short --exclude=hpc-cpu-43 -c 16 --mem=48G -t 2:00:00 -J pe250_build -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/twopass/log/fixbuild.%j.log
# Build fix/pe250-panic (fix/pe250-panic head). Byte identity vs v0.18.0 and thread determinism on H7b CASE_01 (2x150, 11.4M fragments).
set -eo pipefail
T=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/twopass; W=$T/pe250fix
export PATH=$HOME/.cargo/bin:/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/freebayes/bin:$PATH
[[ -d $W/target ]] || cp -r $T/target $W/target
(cd $W/src && CARGO_TARGET_DIR=$W/target cargo build --release -q -p pulsar-cli)
cp $W/target/release/pulsar $W/pulsar_fix
echo built
H=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/h7b/sim/CASE_01; D=$HOME/work/PULSAR/data/raw/h9_large
for t in 16 7; do
  $W/pulsar_fix align --fasta $D/GRCh38.fa --gtf $D/gencode.v46.gtf --index /data/cephfs-1/scratch/groups/scholl/users/poppb_c/h7_cohort/grch38_gencode_v46.primary.lowmem.pidx \
    --threads $t --primary-only --low-mem --fq1 $H/R1.fq.gz --fq2 $H/R2.fq.gz -o $W/id_t$t.bam 2>/dev/null
  echo "threads $t: $(samtools view $W/id_t$t.bam | md5sum)"
done
echo "v0.18.0 (learnjx h7bA CASE_01): 3b22d856ae9b657ca42d1d9a5421bc7c"
