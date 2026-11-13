#!/usr/bin/env bash
# H7c (100-sample stranded 2x150 cohort) and H11 (other library types) on bih-hpc: one SLURM chain per
# setup: simulate -> align array (PULSAR) + comparator array -> score.
#
#   H7C_PULSAR=<bin> H7C_TAG=<label> scripts/cluster/h7c_submit.sh [all|<setup>...]
#
# Re-score with another PULSAR build on the same reads: H7C_NO_SIM=1 H7C_NO_CMP=1 with a new H7C_TAG.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
R=${H7C_ROOT:-/data/cephfs-1/scratch/groups/scholl/users/$USER/h7c}
: "${H7C_PULSAR:?set H7C_PULSAR}" "${H7C_TAG:?set H7C_TAG}"
export H7C_PULSAR H7C_TAG H7C_SCRIPTS=$HERE
SB=(sbatch --parsable --exclude=hpc-cpu-43 --chdir="$R/logs")
# name samples cases depth events align-mode strand | simulate flags
SETUPS="h7c 100 15 10000000 events_h7c.toml sr-pe reverse|
h11_se100 16 4 10000000 events_h11.toml sr-se reverse|--single --read-len 100
h11_pe100u 16 4 10000000 events_h11.toml sr-pe unstranded|--strandedness unstranded --read-len 100
h11_pe250 16 4 10000000 events_h11.toml sr-pe reverse|--read-len 250 --frag-mean 500 --frag-sd 80
h11_ont_drna 16 4 1000000 events_h11.toml ont-drna -|--mode ont-drna
h11_ont_drna002 16 4 1000000 events_h11.toml ont-drna -|--mode ont-drna --drna-chemistry rna002
h11_ont_cdna 16 4 1000000 events_h11.toml ont-cdna -|--mode ont-cdna
h11_hifi 16 4 1000000 events_h11.toml hifi -|--mode hifi"
want=${*:-all}
mkdir -p "$R/logs"
while IFS='|' read -r spec flags; do
  read -r name n cases depth events mode strand <<<"$spec"
  [[ $want == all || " $want " == *" $name "* ]] || continue
  S=$R/$name kind=sr throttle=2 cmp=1
  [[ $mode == sr-* ]] || kind=long
  [[ $name == h7c ]] && throttle=20 cmp=4
  dep=() sim=skip cp=skip
  if [[ ${H7C_NO_SIM:-0} != 1 ]]; then
    # shellcheck disable=SC2086 # $flags are simulate flags
    sim=$("${SB[@]}" -J "sim_$name" "$HERE/h7c_sim.sh" "$S" "$n" "$cases" "$depth" "$R/$events" $flags)
    dep=(--dependency="afterok:$sim")
  fi
  al=$("${SB[@]}" "${dep[@]}" -J "aln_$name" --array="1-$n%$throttle" "$HERE/h7c_align.sh" "$S" "$mode")
  after="afterany:$al"
  if [[ ${H7C_NO_CMP:-0} != 1 ]]; then
    cp=$("${SB[@]}" "${dep[@]}" -J "cmp_$name" --array="1,$((n - cases + 1))-$n%$cmp" "$HERE/h7c_compare.sh" "$S" "$mode" "$strand")
    after="$after,afterany:$cp"
  fi
  sc=$("${SB[@]}" --dependency="$after" -J "score_$name" "$HERE/h7c_score.sh" "$S" "$kind")
  echo "$name sim=$sim align=$al cmp=$cp score=$sc"
done <<<"$SETUPS"
