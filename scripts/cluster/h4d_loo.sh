#!/usr/bin/env bash
# H4d `sr` leave-one-out over the four Geuvadis chrX subsets. For each held-out run, fit the per-cycle
# quality marginal, the homopolymer slippage law and a gene expression table on the OTHER three
# runs, patch a scratch copy of this tree, simulate four arms x three seeds, and score each against
# the held-out run. Needs the `sr/` inputs of h4_validate.sh. Run from a pristine checkout:
#
#   sbatch -p short -c 8 --mem 16G -t 3:00:00 --exclude=hpc-cpu-43 scripts/cluster/h4d_loo.sh
#
# Arms: base = BASE_REV model, random expression | expr = BASE_REV + LOO expression table |
#       model = patched model, random expression | full = patched model + LOO expression table.
set -euo pipefail
SRC=$PWD
IN=${H4B_OUT:-/data/cephfs-1/scratch/groups/scholl/users/$USER/h4b_validate}/sr
O=${H4D_OUT:-/data/cephfs-1/scratch/groups/scholl/users/$USER/h4d_sr}
BASE_REV=${BASE_REV:-1d1edb3}
PY=${PY:-/data/cephfs-1/work/groups/scholl/users/$USER/miniforge/envs/annotation/bin/python3}
T=${SLURM_CPUS_PER_TASK:-8}
RUNS=(ERR188383 ERR188428 ERR188454 ERR204916)
SEEDS=(42 43 44)
mkdir -p "$O/raw" "$O/fits"
export PATH=$HOME/work/pulsar_bin:$HOME/.cargo/bin:$PATH CARGO_BUILD_JOBS=$T
H4D="$PY -I $SRC/scripts/cluster/h4d_sr.py"

base=$O/bin/pulsar-sim-base
if [[ ! -x $base ]]; then
  rm -rf "$O/src_base" && mkdir -p "$O/src_base" "$O/bin"
  git -C "$SRC" archive "$BASE_REV" | tar -x -C "$O/src_base"
  (cd "$O/src_base" && CARGO_TARGET_DIR=$O/target_base cargo build --release -q)
  cp "$O/target_base/release/pulsar-sim" "$base"
fi

realism() { # simdir held-out tag
  [[ -s $O/raw/$3.json ]] || "$base" realism --mode sr --real-bam "$IN/$2.bam" --fasta "$IN/X.fa" \
    --sim-dir "$1" --out-json "$O/raw/$3.json" --out-md /dev/null >/dev/null
}

# Real-vs-real floors: every ordered pair, the held-out run as reference.
for ref in "${RUNS[@]}"; do
  for oth in "${RUNS[@]}"; do
    [[ $ref == "$oth" ]] && continue
    d=$O/floor/${oth}_vs_$ref && mkdir -p "$d"
    ln -sf "$IN/$oth.bam" "$d/truth.bam" && ln -sf "$IN/X.fa" "$d/reference.fa"
    realism "$d" "$ref" "floor_${oth}_vs_$ref"
  done
done

for held in "${RUNS[@]}"; do
  fq1=() fq2=() bams=()
  for r in "${RUNS[@]}"; do
    [[ $r == "$held" ]] || { fq1+=("$IN/${r}_1.fq.gz") && fq2+=("$IN/${r}_2.fq.gz") && bams+=("$IN/$r.bam"); }
  done
  f=$O/fits/$held && mkdir -p "$f"
  [[ -s $f/q1.json ]] || $H4D quality mate1 "${fq1[@]}" >"$f/q1.json"
  [[ -s $f/q2.json ]] || $H4D quality mate2 "${fq2[@]}" >"$f/q2.json"
  [[ -s $f/slip.json ]] || $H4D slip "$IN/X.fa" "${bams[@]}" >"$f/slip.json"
  [[ -s $f/qerr.json ]] || $H4D qerr "$IN/X.fa" "${bams[@]}" >"$f/qerr.json"
  [[ -s $f/expr.tsv ]] || $H4D expr "$IN/genes_chrX.gtf" "${bams[@]}" >"$f/expr.tsv"
  bin=$O/bin/pulsar-sim-$held
  if [[ ! -x $bin ]]; then
    rsync -a --delete --exclude target/ --exclude results/ "$SRC/" "$O/src_patch/"
    $H4D patch "$O/src_patch" "$f/q1.json" "$f/q2.json" "$f/slip.json" "$f/qerr.json"
    (cd "$O/src_patch" && CARGO_TARGET_DIR=$O/target cargo build --release -q)
    cp "$O/target/release/pulsar-sim" "$bin"
  fi
  for arm in base expr model full; do
    b=$bin && [[ $arm == base || $arm == expr ]] && b=$base
    extra=() && [[ $arm == expr || $arm == full ]] && extra=(--expression-tsv "$f/expr.tsv")
    for seed in "${SEEDS[@]}"; do
      d=$O/sim/${held}_${arm}_$seed
      [[ -s $d/truth.bam ]] || "$b" simulate --mode sr --fasta "$IN/X.fa.gz" --gtf "$IN/genes_chrX.gtf" \
        --reads 4000 --read-len 75 --frag-mean 185 --frag-sd 90 "${extra[@]}" \
        --threads "$T" --seed "$seed" --no-sam --out-dir "$d" >/dev/null
      realism "$d" "$held" "${arm}_${held}_$seed"
    done
  done
done
