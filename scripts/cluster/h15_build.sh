#!/usr/bin/env bash
# H15 (results/H15_performance.md): staged on bih-hpc as $SCR/simperf/h15/{common.sh,build.sbatch,gate_wg.sbatch,time.sbatch,events_wg.toml} (= h15_*.sh / h15_events_wg.toml here).
#SBATCH --job-name=h15build
#SBATCH --partition=short
#SBATCH --exclude=hpc-cpu-43
#SBATCH --cpus-per-task=16
#SBATCH --mem=24G
#SBATCH --time=1:00:00
#SBATCH --output=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/simperf/h15/logs/%x.%j.log
set -euo pipefail
R=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/simperf/h15
export PATH=$HOME/.cargo/bin:$PATH CARGO_BUILD_JOBS=16
for tag in base perf; do
  (cd $R/src/$tag && CARGO_TARGET_DIR=$R/target_$tag cargo build --release --locked -q -p sim-cli)
  cp $R/target_$tag/release/pulsar-sim $R/bin/$tag
done
ls -la $R/bin
