#!/usr/bin/env bash
# same-node timing: baseline pulsar-sim (97bb1f9) vs gap-fixed build, with and without the new background models
set -eu
B=/data/cephfs-1/scratch/groups/scholl/users/$USER/simbench
export PATH=$HOME/.cargo/bin:$PATH
(cd $B/src/pulsar-sim-fix && CARGO_TARGET_DIR=$B/target_sim cargo build --release -q) && cp $B/target_sim/release/pulsar-sim $B/bin/pulsar-sim-g6
FA=$HOME/work/PULSAR/data/raw/h9_large/GRCh38.fa GTF=/data/cephfs-1/scratch/groups/scholl/users/$USER/competitor_bench/index/gencode.fa_contigs.gtf
T=$B/test/bench; mkdir -p $T; cd $T
hostname; lscpu | grep "Model name"
run() { # tag bin mode extra...
  local tag=$1 bin=$2 mode=$3; shift 3
  local args="--mode $mode --expression-tsv $B/expr/cdna/tpm.tsv --reads 100000"
  [[ $mode == sr ]] && args="--mode sr --expression-tsv $B/expr/sr/quant.sf --reads 2000000 --read-len 75 --frag-mean 185 --frag-sd 90 --strandedness unstranded"
  /usr/bin/time -f "$tag $mode %e s %M KB" $bin simulate $args "$@" --fasta $FA --gtf $GTF --threads 16 --seed 42 --no-sam --gzip --out-dir o >/dev/null
  rm -rf o
}
for rep in 1 2; do
  for mode in sr ont-cdna; do
    run base $B/bin/pulsar-sim $mode
    run new $B/bin/pulsar-sim-g6 $mode
    run new_off $B/bin/pulsar-sim-g6 $mode --splice-noise 0 --pre-mrna 0
  done
done
