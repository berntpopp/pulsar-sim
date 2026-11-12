#!/usr/bin/env bash
# H4b leave-one-out: for each held-out run, pool the parameters of the OTHER independent runs,
# build a patched simulator in scratch, simulate, and score against the held-out run. Needs the
# outputs of fit_platforms.sh and h4_validate.sh. Run from a pristine checkout (never patched):
#
#   sbatch -p short -c 16 --mem 48G -t 4:00:00 scripts/cluster/h4b_loo.sh
set -euo pipefail
SRC=$PWD
S=${H4B_OUT:-/data/cephfs-1/scratch/groups/scholl/users/$USER/h4b_validate}
FIT=${FIT_OUT:-/data/cephfs-1/scratch/groups/scholl/users/$USER/fit_platforms}
L=$S/loo RAW=$SRC/results/raw TOOLS=$HOME/work/pulsar_bin
REF=$HOME/work/PULSAR/data/raw/h9_large/GRCh38.fa
PY=${PY:-/data/cephfs-1/work/groups/scholl/users/$USER/miniforge/envs/annotation/bin/python3}
T=${SLURM_CPUS_PER_TASK:-16}
mkdir -p "$L/q" "$RAW" && export PATH=$HOME/.cargo/bin:$PATH CARGO_TARGET_DIR=$L/target

# HiFi runs: H = HG002 (fit half for training, held-out half for scoring), S = SCRI heart, U = UHRR.
declare -A TRAIN=([H]=$FIT/kinnex_flnc_fit.bam [S]=$S/kinnex_scri_heart.bam [U]=$S/kinnex_uhrr.bam)
declare -A TEST=([H]=$FIT/kinnex_flnc_heldout.bam [S]=$S/kinnex_scri_heart.bam [U]=$S/kinnex_uhrr.bam)
declare -A FRAC=([H]=06 [S]=03 [U]=03)
declare -A ERRFIT=([H]=$FIT/kinnex_flnc.fit.json [S]=$S/fits/kinnex_scri_heart.json [U]=$S/fits/kinnex_uhrr.json)
# RNA004 same-lab runs: 1 = HG002 rep1 (fit), 2 = HG002 rep2, U = UHRR.
declare -A RFIT=([1]=$FIT/rna004.fit.json [2]=$S/fits/rna004_hg002_rep2.json [U]=$S/fits/rna004_uhrr.json)
declare -A RTEST=([1]=$FIT/rna004_heldout.bam [2]=$S/rna004_hg002_rep2.bam [U]=$S/rna004_uhrr.bam)
# Illumina runs: realism JSON whose real side is the run, and the STAR BAM.
declare -A SRJ=([ERR188383]=$RAW/H4b_sr_sim_vs_fit.json)
for a in ERR188428 ERR188454 ERR204916; do SRJ[$a]=$RAW/H4b_sr_sim_vs_$a.json; done

# 5000 primary reads per HiFi run; quality copula fitted on the pooled reads of a training set.
for r in H S U; do
  [[ -s $L/q/$r.sam ]] && continue
  "$TOOLS/samtools" view -F 0x904 -s "42.${FRAC[$r]}" "${TRAIN[$r]}" | head -n 5000 >"$L/q/$r.sam" || true # SIGPIPE
  [[ $(wc -l <"$L/q/$r.sam") -eq 5000 ]]
done
for set in SU HU HS U S HSU; do
  [[ -s $L/q/qual_$set.json ]] && continue
  n=$((5000 * ${#set}))
  (for ((i = 0; i < ${#set}; i++)); do cat "$L/q/${set:i:1}.sam"; done) |
    "$PY" -I "$SRC/scripts/cluster/fit_platform.py" "$REF" "$n" "$n" >"$L/q/qual_$set.json"
done

realism() { # bin mode real.bam fasta simdir tag
  [[ -s $RAW/H4b_loo_$6.json ]] || "$1" realism --mode "$2" --real-bam "$3" --fasta "$4" --sim-dir "$5" \
    --out-json "$RAW/H4b_loo_$6.json" --out-md /dev/null >/dev/null
}
floor() { # mode ref.bam other.bam fasta tag : real-vs-real distance with ref.bam as reference
  local d=$L/floor_$5 && mkdir -p "$d" && ln -sf "$3" "$d/truth.bam" && ln -sf "$4" "$d/reference.fa"
  realism "$S/target/release/pulsar-sim" "$1" "$2" "$4" "$d" "floor_$5"
}

# fold: name | hifi err runs | hifi qual set | hifi held-out | rna004 runs | rna004 held-out | sr held-out
FOLDS=(
  "B1 S,U SU H 2,U 1 ERR188383"
  "B2 H,U HU S 1,U 2 ERR188428"
  "B3 H,S HS U 1,2 U ERR188454"
  "B4 H,U U S - - ERR204916"
  "B5 H,S S U - - -"
)
for fold in "${FOLDS[@]}"; do
  read -r name herr hq hout rtrain rout srout <<<"$fold"
  bin=$L/$name/pulsar-sim && mkdir -p "$L/$name"
  if [[ ! -x $bin ]]; then
    rsync -a --delete --exclude target/ --exclude results/ "$SRC/" "$L/src/"
    args=(--hifi-err) && for r in ${herr//,/ }; do args+=("${ERRFIT[$r]}"); done
    args+=(--hifi-qual "$L/q/qual_$hq.json")
    if [[ $rtrain != - ]]; then args+=(--rna004-del) && for r in ${rtrain//,/ }; do args+=("${RFIT[$r]}"); done; fi
    if [[ $srout != - ]]; then
      args+=(--sr) && for a in "${!SRJ[@]}"; do [[ $a == "$srout" ]] || args+=("${SRJ[$a]}"); done
    fi
    "$PY" -I "$SRC/scripts/cluster/h4b_loo.py" "$L/src" "${args[@]}" >"$RAW/H4b_loo_${name}_params.json"
    (cd "$L/src" && CARGO_BUILD_JOBS=$T cargo build --release -q) && cp "$L/target/release/pulsar-sim" "$bin"
  fi
  sim() { # mode dir extra-args...
    local mode=$1 dir=$2 && shift 2
    [[ -s $dir/truth.bam ]] || "$bin" simulate --mode "$mode" "$@" --threads "$T" --seed 42 --no-sam --out-dir "$dir"
  }
  sim hifi "$L/$name/sim_hifi" --fasta "$S/sim/ref.fa" --gtf "$S/sim/ref.gtf" --reads 20000
  realism "$bin" hifi "${TEST[$hout]}" "$REF" "$L/$name/sim_hifi" "${name}_hifi_vs_$hout"
  if [[ $rtrain != - ]]; then
    sim ont-drna "$L/$name/sim_drna" --fasta "$S/sim/ref.fa" --gtf "$S/sim/ref.gtf" --reads 20000
    realism "$bin" ont-drna "${RTEST[$rout]}" "$REF" "$L/$name/sim_drna" "${name}_ont-drna_vs_$rout"
  fi
  if [[ $srout != - ]]; then
    sim sr "$L/$name/sim_sr" --fasta "$S/sr/X.fa.gz" --gtf "$S/sr/genes_chrX.gtf" --reads 4000 \
      --read-len 75 --frag-mean 450 --frag-sd 150
    realism "$bin" sr "$S/sr/$srout.bam" "$S/sr/X.fa" "$L/$name/sim_sr" "${name}_sr_vs_$srout"
  fi
done

# Real-vs-real floors for every (training run, held-out run) pair not already measured by H4b.
for p in S:H U:H U:S; do floor hifi "${TEST[${p#*:}]}" "${TEST[${p%%:*}]}" "$REF" "hifi_${p%%:*}_vs_${p#*:}"; done
for p in 2:1 U:1 U:2; do floor ont-drna "${RTEST[${p#*:}]}" "${RTEST[${p%%:*}]}" "$REF" "ont-drna_${p%%:*}_vs_${p#*:}"; done
for ref in ERR188383 ERR188428 ERR188454 ERR204916; do
  for oth in ERR188428 ERR188454 ERR204916; do # oth = ERR188383 is H4b's sr_fit_vs_<ref>
    [[ $ref == "$oth" ]] || floor sr "$S/sr/$ref.bam" "$S/sr/$oth.bam" "$S/sr/X.fa" "sr_${oth}_vs_$ref"
  done
done
