#!/bin/bash
#SBATCH -p medium --exclude=hpc-cpu-43 -c 16 --mem=160G -t 12:00:00 -J tp_score7b -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/twopass/log/score7b.%j.log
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
O=$T/h7b_tp; mkdir -p $O/scores $O/analyses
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
$PY -I $P/fpj.py $H/sim $L/h7bA/align $O/align > $O/scores/fpj.txt
# (B)
B=$T/h7b_bam; mkdir -p $B; export B
bam_of() { case $2 in pulsar_op) echo $L/h7bA/align/$1.bam ;; pulsar_tp) echo $T/h7b_tp/align/$1.bam ;; *) echo $T/h7b_cmp/$1.$2.bam ;; esac; }
bamscore() { s=$1 a=$2; b=$(bam_of $s $a); x=$B/$s.$a
  [[ -s $x.junctions.tsv ]] || samtools view -F 0x904 $b | $PY -I $T/scripts/simcl/h10_tools.py junctions $s > $x.junctions.tsv
  [[ -s $x.junctions.json ]] || $SIM score-junction-counts --truth-dir $H/sim/$s --calls $x.junctions.tsv \
    --outliers $H/sim/cohort/truth_splicing_outliers.tsv --out $x.junctions.json >/dev/null
  [[ -s $x.fjx ]] || $PY -I $T/scripts/fjx.py $H/sim/$s/truth_junctions.tsv $x.junctions.tsv $FA > $x.fjx
  if [[ ! -s $x.counts_fc.json ]]; then
    $FC -T 4 -p --countReadPairs -s 2 -a $GTF -t exon -g gene_id -o $x.fc $b >/dev/null 2>$x.fc.log
    tail -n +3 $x.fc | cut -f1,7 | sed '1i gene_id\tcount' > $x.genes_fc.tsv
    $SIM score-counts --truth $H/sim/cohort/truth_counts.tsv --counts $x.genes_fc.tsv --sample $s --out $x.counts_fc.json >/dev/null
  fi
  if [[ $s == CASE_01 || $s == CTRL_01 ]]; then [[ -s $x.alignment.json ]] || $SIM score --truth-dir $H/sim/$s --sam $b --out $x.alignment.json >/dev/null; fi
}
export -f bam_of bamscore
for s in CTRL_01 CASE_01 CASE_02 CASE_03 CASE_04; do for a in pulsar_op pulsar_tp star2 star1 hisat2 hisat2_2p; do echo "$s $a"; done; done |
  xargs -P 4 -n 2 bash -c 'bamscore "$0" "$1" || echo "FAIL $0 $1"'
# pseudoexon fragments /348, every arm
C=$T/h7b_all; mkdir -p $C/cmp; ln -sfn $H/sim $C/sim
for c in CASE_01 CASE_02 CASE_03 CASE_04; do for a in pulsar_op pulsar_tp star2 star1 hisat2 hisat2_2p; do ln -sf $(bam_of $c $a) $C/cmp/$c.$a.bam; done; done
sed 's/^TOOLS = .*/TOOLS = ("pulsar_op", "pulsar_tp", "star2", "star1", "hisat2", "hisat2_2p")/' $P/h7b_count.py > $T/scripts/h7b_count_arms.py
$PY -I $T/scripts/h7b_count_arms.py $C > $C/pseudoexon_junction_counts.tsv
cat $C/pseudoexon_junction_counts.tsv
echo done
