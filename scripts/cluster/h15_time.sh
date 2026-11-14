#!/usr/bin/env bash
# H15 (results/H15_performance.md): staged on bih-hpc as $SCR/simperf/h15/{common.sh,build.sbatch,gate_wg.sbatch,time.sbatch,events_wg.toml} (= h15_*.sh / h15_events_wg.toml here).
#SBATCH --job-name=h15time
#SBATCH --partition=short
#SBATCH --exclude=hpc-cpu-43
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=4:00:00
#SBATCH --output=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/simperf/h15/logs/%x.%j.log
# time.sbatch <sr10m|hifi> <threads>: 3 reps, base/perf interleaved; a 1000-read run per rep = load+plan cost.
set -uo pipefail
source /data/cephfs-1/scratch/groups/scholl/users/poppb_c/simperf/h15/common.sh
case $1 in
  sr10m) A="simulate --mode sr --reads 10000000 --read-len 150 $REF --gzip --no-sam" ;;
  hifi) A="simulate --mode hifi --reads 200000 $REF --gzip --no-sam" ;;
esac
L=$(echo "$A" | sed -E 's/--reads [0-9]+/--reads 1000/')
for rep in 1 2 3; do for tag in base perf; do
  SHA=$([[ $rep == 1 ]] && echo 1 || echo 0) run $tag time_${tag}_$1_t$2_r$rep $2 $A
  run $tag load_${tag}_$1_t$2_r$rep $2 $L
done; done
