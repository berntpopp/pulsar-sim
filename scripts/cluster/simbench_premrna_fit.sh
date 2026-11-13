#!/usr/bin/env bash
# H13 gap 3: fit the per-platform pre-mRNA fraction on the TRAINING run only. Simulate with the
# training-run abundance at --pre-mrna 0 and 0.05 (binary $1, platform $2), measure the intronic share
# of the truth BAM with simbench_metrics.py, and solve for the training run's intronic share (linear).
#
#   SB_OUT=$SCR/simbench scripts/cluster/simbench_premrna_fit.sh <pulsar-sim> <sr|cdna|drna|hifi>
set -eu
B=${SB_OUT:-/data/cephfs-1/scratch/groups/scholl/users/$USER/simbench}
bin=$1 p=$2
FA=$HOME/work/PULSAR/data/raw/h9_large/GRCh38.fa
GTF=/data/cephfs-1/scratch/groups/scholl/users/$USER/competitor_bench/index/gencode.fa_contigs.gtf
O=$B/fit/premrna/$p
mkdir -p "$O" && cd "$O"
case $p in
  sr) args="--mode sr --expression-tsv $B/expr_train/sr/quant.sf --reads 2000000 --read-len 75 --frag-mean 185 --frag-sd 90 --strandedness unstranded" train=ERR188383 ;;
  cdna) args="--mode ont-cdna --expression-tsv $B/expr_train/cdna/tpm.tsv --reads 100000" train=cdna_train ;;
  drna) args="--mode ont-drna --expression-tsv $B/expr_train/drna/tpm.tsv --reads 100000" train=rna004_train ;;
  hifi) args="--mode hifi --expression-tsv $B/expr_train/hifi/tpm.tsv --reads 100000" train=hifi_train ;;
esac
for f in 0 0.05; do
  [[ -s m_$f.json ]] && continue
  $bin simulate $args --pre-mrna $f --fasta "$FA" --gtf "$GTF" --threads 16 --seed 42 --no-sam --gzip --out-dir "s_$f" >/dev/null
  { "$B/env/align/bin/samtools" view -F 0x904 "s_$f/truth.bam" 2>/dev/null |
    "$B/env/main/bin/python3" -I "$B/scripts/simbench_metrics.py" extract "$GTF" >"m_$f.json"; } || true
  rm -rf "s_$f"
done
"$B/env/main/bin/python3" -I - "$B/realism/$p/real_$train.metrics.json" "$p" <<'PY'
import json, sys
share = lambda d: d["region"].get("intronic", 0) / sum(d["region"].values())
s0, s5 = share(json.load(open("m_0.json"))), share(json.load(open("m_0.05.json")))
t = share(json.load(open(sys.argv[1])))
f = max(0.0, (t - s0) / ((s5 - s0) / 0.05))
print(json.dumps({"platform": sys.argv[2], "intronic_p0": s0, "intronic_p05": s5, "train_intronic": t, "pre_mrna_fraction": round(f, 4)}))
PY
