#!/usr/bin/env bash
# H4c leave-one-out for the RNA004 structure model (experiments/HYPOTHESES.md H4c).
# Stage 1 (always): per-run and pooled fits of the same-lab ONT HAC runs. Stage 2 (VARIANTS set):
# for every variant commit and every held-out run, refit on the OTHER two runs, patch a scratch
# export of the commit, simulate (seed 42) and score against the held-out run.
#
#   sbatch -p short --exclude=hpc-cpu-43 -c 16 --mem 48G -t 4:00:00 scripts/cluster/h4c_loo.sh
#   VARIANTS="base=<sha> c2=<sha> ..." sbatch ... scripts/cluster/h4c_loo.sh   # base is never patched
set -euo pipefail
SRC=${H4C_SRC:-$PWD}
SCR=/data/cephfs-1/scratch/groups/scholl/users/$USER
S=$SCR/h4b_validate FIT=$SCR/fit_platforms L=${H4C_OUT:-$SCR/h4c} RAW=${H4C_RAW:-$SCR/h4c/raw}
TOOLS=$HOME/work/pulsar_bin REF=$HOME/work/PULSAR/data/raw/h9_large/GRCh38.fa GTF=$S/sim/ref.gtf
PY=${PY:-/data/cephfs-1/work/groups/scholl/users/$USER/miniforge/envs/annotation/bin/python3}
T=${SLURM_CPUS_PER_TASK:-16}
mkdir -p "$L/fits" "$RAW" && export PATH=$HOME/.cargo/bin:$PATH CARGO_TARGET_DIR=$L/target

# 1 = HG002 rep1 (fit half trains, held-out half scores), 2 = HG002 rep2, U = UHRR.
declare -A TRAIN=([1]=$FIT/rna004_fit.bam [2]=$S/rna004_hg002_rep2.bam [U]=$S/rna004_uhrr.bam)
declare -A TEST=([1]=$FIT/rna004_heldout.bam [2]=$S/rna004_hg002_rep2.bam [U]=$S/rna004_uhrr.bam)
declare -A FRAC=([1]=25 [2]=12 [U]=12)

for r in 1 2 U; do # 20k primary reads per run (5k of them for the quality copula), chr1+22 coverage
  f=$L/fits/$r
  [[ -s $f.sam ]] || { "$TOOLS/samtools" view -F 0x904 -s "42.${FRAC[$r]}" "${TRAIN[$r]}" | head -n 20000 >"$f.sam" || true; }
  [[ $(wc -l <"$f.sam") -eq 20000 ]]
  [[ -s $f.cov.tsv ]] || "$TOOLS/samtools" view -F 0x904 "${TRAIN[$r]}" chr1 chr22 |
    "$PY" -I "$SRC/scripts/cluster/h4c_cov.py" "$GTF" >"$f.cov.tsv"
  # per read: aligned M, mismatches (NM - I - D bases), indel events, as `realism` counts them
  [[ -s $f.counts.tsv ]] || awk -F'\t' '{m = i = d = e = nm = 0; c = $6
    while (match(c, /[0-9]+[MIDNSH]/)) { n = substr(c, RSTART, RLENGTH - 1) + 0; o = substr(c, RSTART + RLENGTH - 1, 1)
      if (o == "M") m += n; if (o == "I") { i += n; e++ }; if (o == "D") { d += n; e++ }; c = substr(c, RSTART + RLENGTH) }
    for (k = 12; k <= NF; k++) if ($k ~ /^NM:i:/) nm = substr($k, 6) + 0
    print m "\t" (nm - i - d > 0 ? nm - i - d : 0) "\t" e}' "$f.sam" >"$f.counts.tsv"
done
for set in 2U 1U 12 12U; do
  q=$L/fits/q_$set.json && n=$((5000 * ${#set}))
  [[ -s $q ]] || (for ((i = 0; i < ${#set}; i++)); do head -n 5000 "$L/fits/${set:i:1}.sam"; done) |
    "$PY" -I "$SRC/scripts/cluster/fit_platform.py" "$REF" "$n" "$n" 40 >"$q"
  covs=() && for ((i = 0; i < ${#set}; i++)); do covs+=("$L/fits/${set:i:1}.cov.tsv"); done
  [[ -s $L/fits/surv_$set.json ]] || "$PY" -I "$SRC/scripts/cluster/h4c_cov.py" --km "${covs[@]}" >"$L/fits/surv_$set.json"
  [[ -s $L/fits/err_$set.json ]] || "$PY" -I "$SRC/scripts/cluster/h4c_err_fit.py" "${covs[@]/cov/counts}" >"$L/fits/err_$set.json"
done
[[ -n ${VARIANTS:-} ]] || exit 0

score() { # bin real.bam simdir tag
  [[ -s $RAW/H4c_$4.json ]] || "$1" realism --mode ont-drna --real-bam "$2" --fasta "$REF" --sim-dir "$3" \
    --out-json "$RAW/H4c_$4.json" --out-md /dev/null >/dev/null
  [[ -s $RAW/H4c_$4.diag.json ]] || "$TOOLS/samtools" view -F 0x904 "$3/truth.bam" |
    "$PY" -I "$SRC/scripts/cluster/h4c_diag.py" >"$RAW/H4c_$4.diag.json"
}
declare -A TRAINSET=([1]=2U [2]=1U [U]=12)
for v in $VARIANTS; do
  name=${v%%=*} sha=${v#*=}
  for out in 1 2 U; do
    d=$L/$name/$out && bin=$d/pulsar-sim && mkdir -p "$d"
    if [[ ! -x $bin ]]; then
      rm -rf "$d/src" && mkdir -p "$d/src" # $L/tars/<sha>.tar = `git archive <sha>` when SRC has no .git
      if [[ -s $L/tars/$sha.tar ]]; then cat "$L/tars/$sha.tar"; else git -C "$SRC" archive "$sha"; fi | tar -x -C "$d/src"
      if [[ $name != base ]]; then
        set=${TRAINSET[$out]}
        "$PY" -I "$SRC/scripts/cluster/h4c_loo.py" "$d/src" "$L/fits/q_$set.json" "$L/fits/surv_$set.json" "$L/fits/err_$set.json" \
          >"$RAW/H4c_${name}_${out}_params.json"
      fi
      (cd "$d/src" && CARGO_BUILD_JOBS=$T cargo build --release -q -p sim-cli) &&
        cp "$CARGO_TARGET_DIR/release/pulsar-sim" "$bin"
    fi
    [[ -s $d/sim/truth.bam ]] || "$bin" simulate --mode ont-drna --fasta "$S/sim/ref.fa" --gtf "$GTF" \
      --reads 20000 --threads "$T" --seed 42 --no-sam --out-dir "$d/sim"
    score "$bin" "${TEST[$out]}" "$d/sim" "${name}_vs_$out"
  done
done
