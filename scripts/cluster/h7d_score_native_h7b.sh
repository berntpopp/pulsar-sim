#!/bin/bash
#SBATCH -p medium --exclude=hpc-cpu-43 -c 16 --mem=160G -t 12:00:00 -J ovh_score7b -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/twopass/log/scoreovh.%j.log
# H7b scoring: (A) native PULSAR two-pass over 24 samples, as learnjx/score2.sh did for v0.18.0 one-pass;
# (B) one BAM-based counter for every arm on CTRL_01 + CASE_01..04 (H10 junction counter + featureCounts).
set -euo pipefail
SCR=/data/cephfs-1/scratch/groups/scholl/users/poppb_c; T=$SCR/twopass; H=$SCR/h7b; P=$SCR/pxrecall; L=$SCR/learnjx
SIM=$HOME/work/pulsar-sim-v0.2-maturity/target/release/pulsar-sim
ANALYSES=$T/src_analyses_fix
PY=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/annotation/bin/python3
D=$HOME/work/PULSAR/data/raw/h9_large; GTF=$D/gencode.v46.gtf; FA=$D/GRCh38.fa
export PATH=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/freebayes/bin:$PATH; FC=$SCR/competitor_bench/env/bin/featureCounts
[[ -d $ANALYSES ]] || cp -r $SCR/pulsar-analyses-fix $ANALYSES
export SIM H T L PY GTF FA FC
# (A)
O=$T/${1:-h7b_ovh}; mkdir -p $O/scores $O/analyses
samples=$(tail -n +2 $H/sim/cohort/samples.tsv | cut -f1)
native() { s=$1
  [[ -s $O/scores/$s.junctions.json ]] || $SIM score-junction-counts --truth-dir $H/sim/$s --calls $O/align/$s.fraser.tsv \
    --outliers $H/sim/cohort/truth_splicing_outliers.tsv --out $O/scores/$s.junctions.json >/dev/null
  [[ -s $O/scores/$s.counts.json ]] || $SIM score-counts --truth $H/sim/cohort/truth_counts.tsv --counts $O/align/$s.genes.tsv --sample $s --out $O/scores/$s.counts.json >/dev/null
  if [[ $s == CASE_01 || $s == CTRL_01 ]]; then [[ -s $O/scores/$s.alignment.json ]] || $SIM score --truth-dir $H/sim/$s --sam $O/align/$s.bam --out $O/scores/$s.alignment.json >/dev/null; fi
}
export -f native; export O
echo "$samples" | xargs -P 4 -I{} bash -c 'native {}'
sed "s#$H/align#$O/align#g" $H/analyses/config.yaml > $O/analyses/config.yaml
(cd $ANALYSES && $PY workflow/scripts/discover_deep_intronic.py --config $O/analyses/config.yaml \
  --align-dir $O/align --out-qc $O/analyses/qc.tsv --out-outliers $O/analyses/outliers.tsv \
  --out-variants $O/analyses/variants.tsv --out-report $O/analyses/REPORT.md) >$O/analyses/run.log 2>&1
$PY -I $P/score_deep_intronic.py $H/sim/cohort/truth_sample_events.tsv $O/analyses/outliers.tsv > $O/scores/deep_intronic.json
$PY -I $P/fpj.py $H/sim $L/h7bA/align $O/align > $O/scores/fpj.txt; tail -4 $O/scores/fpj.txt; cat $O/scores/deep_intronic.json
