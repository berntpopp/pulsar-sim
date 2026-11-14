#!/usr/bin/env bash
# H15 (results/H15_performance.md): staged on bih-hpc as $SCR/simperf/h15/{common.sh,build.sbatch,gate_wg.sbatch,time.sbatch,events_wg.toml} (= h15_*.sh / h15_events_wg.toml here).
#SBATCH --job-name=h15gate
#SBATCH --partition=short
#SBATCH --exclude=hpc-cpu-43
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=4:00:00
#SBATCH --output=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/simperf/h15/logs/%x.%j.log
set -uo pipefail
source /data/cephfs-1/scratch/groups/scholl/users/poppb_c/simperf/h15/common.sh
printf 'depth = 200000\nbatches = 2\n' >$R/design4.toml
export SHA=1
for t in 1 8; do for tag in base perf; do
  run $tag gate_${tag}_srpe_ev_t$t $t simulate --mode sr --reads 200000 $REF --events $R/events_wg.toml --gzip --aligner-gtf-hide-fraction 0.1
  run $tag gate_${tag}_srse_t$t $t simulate --mode sr --single --reads 200000 $REF
  run $tag gate_${tag}_hifi_ev_t$t $t simulate --mode hifi --reads 20000 $REF --events $R/events_wg.toml --gzip
  run $tag gate_${tag}_ontcdna_t$t $t simulate --mode ont-cdna --reads 20000 $REF --gzip --no-sam
  run $tag gate_${tag}_cohort_t$t $t cohort --samples 4 --cases 1 --design $R/design4.toml $REF --gzip --no-sam
done; done
for f in $R/runs/gate_base_*.sha; do g=${f/gate_base_/gate_perf_}; n=$(wc -l <$f)
  if [[ $n -gt 0 ]] && cmp -s $f $g; then echo "IDENTICAL $(basename $f .sha) ($n files)"; else echo "DIFF $(basename $f .sha)"; diff $f $g | head; fi
done
