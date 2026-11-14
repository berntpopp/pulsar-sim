R=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/simperf/h15
# H15 (results/H15_performance.md): staged on bih-hpc as $SCR/simperf/h15/{common.sh,build.sbatch,gate_wg.sbatch,time.sbatch,events_wg.toml} (= h15_*.sh / h15_events_wg.toml here).
D=$HOME/work/PULSAR/data/raw/h9_large
REF="--fasta $D/GRCh38.fa --gtf $D/gencode.v46.gtf --vcf $D/HG002_GRCh38_v4.2.1_phased.vcf.gz"
echo "host $(hostname) $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2) nproc $(nproc)"
# run <tag> <label> <threads> <args...>: time -v one run into $R/runs/<label>, keep sha256 list when SHA=1
run() {
  local tag=$1 label=$2 t=$3; shift 3
  local O=$R/out/$SLURM_JOB_ID/run; rm -rf "$O"; mkdir -p "$(dirname "$O")"
  /usr/bin/time -v -o $R/runs/$label.time $R/bin/$tag "$@" --threads $t --seed 42 --out-dir "$O" >/dev/null 2>$R/runs/$label.err || echo "FAIL $label"
  echo "$label $(grep -E 'Elapsed|Maximum resident|User time|System time' $R/runs/$label.time | awk -F': ' '{printf "%s ", $2}')"
  # same out dir for base and perf so config/provenance files are comparable
  if [[ ${SHA:-0} == 1 ]]; then (cd "$O" && find . -type f | sort | xargs sha256sum) >$R/runs/$label.sha; fi
  rm -rf "$O"
}
