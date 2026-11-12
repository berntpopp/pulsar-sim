#!/usr/bin/env bash
# H10: head-to-head benchmark of PULSAR vs STAR / HISAT2 / subjunc / Salmon (short reads) and
# minimap2 (long reads) on pulsar-sim ground truth (GRCh38 + GENCODE v46 + GIAB HG002), bih-hpc.
#
#   scripts/cluster/competitor_bench.sh submit         # sbatch every stage with dependencies
#   scripts/cluster/competitor_bench.sh <stage> [args] # one stage (what the sbatch jobs run)
#
# Stages: setup | index <star|hisat2|subread|salmon|mm2|pulsar_main|pulsar_vcj|pulsar_lsr|pulsar_main_vcf>
#         | sim | align <tool> <dataset> | score <tool> <dataset> | indel <tool> | report
# Every aligner gets the same FASTA/GTF, 16 threads, its documented recommended RNA-seq mode, and runs
# under /usr/bin/time -v. Bulk data lives in group scratch ($B); ~/work is a near-full shared quota.
set -euo pipefail
SCR=/data/cephfs-1/scratch/groups/scholl/users/$USER
B=${H10_OUT:-$SCR/competitor_bench}
D=$HOME/work/PULSAR/data/raw/h9_large
FA=$D/GRCh38.fa GTF=$D/gencode.v46.gtf VCF=$D/HG002_GRCh38_v4.2.1_phased.vcf.gz
H7=$SCR/h7_cohort/sim
ENV=$B/env SIM=$B/bin/pulsar-sim
# sbatch runs a spooled copy of this file, so helper scripts are found via H10_SCRIPTS (copied there by hand).
HERE=${H10_SCRIPTS:-$B/scripts}
TOOLS_PY=$HERE/h10_tools.py
T=${SLURM_CPUS_PER_TASK:-16}
export PATH=$ENV/bin:$HOME/.cargo/bin:$PATH
declare -A PULSAR=([pulsar_main]=$HOME/work/pulsar-v017/target/release/pulsar
  [pulsar_vcj]=$B/src/variant-created-junctions/target/release/pulsar
  [pulsar_lsr]=$B/src/long-short-reads/target/release/pulsar
  [pulsar_main_vcf]=$HOME/work/pulsar-v017/target/release/pulsar)
PLATFORMS="sr_pe sr_se sr_pe250 ont_drna ont_cdna hifi"
H7_SAMPLES="CTRL_01 CASE_01 CASE_02 CASE_03 CASE_04"
SR_TOOLS="pulsar_main pulsar_vcj pulsar_lsr star hisat2 subjunc"
LR_TOOLS="pulsar_main pulsar_vcj pulsar_lsr minimap2"
log() { echo "[$(date +%T)] $*" >&2; }
timed() { # timed <log> <cmd...>: GNU time -v + host/CPU header (bash -c so pipes count as one job)
  { hostname; lscpu | grep 'Model name'; } >"$1"
  /usr/bin/time -v -a -o "$1" bash -c "$2"
}

# dataset -> KIND (pe|se|long), MODE (pulsar preset), R1, R2, TRUTH, STRAND (hisat2)
dataset() {
  local ds=$1
  R2=
  if [[ $H7_SAMPLES == *"$ds"* ]]; then
    KIND=pe MODE=sr TRUTH=$H7/$ds R1=$TRUTH/R1.fq.gz R2=$TRUTH/R2.fq.gz
    return
  fi
  TRUTH=$B/sim/$ds R1=$TRUTH/R1.fq
  case $ds in
    sr_pe | sr_pe250) KIND=pe MODE=sr R2=$TRUTH/R2.fq ;;
    sr_se) KIND=se MODE=sr ;;
    ont_drna | ont_cdna | hifi) KIND=long MODE=${ds//_/-} ;;
    *) echo "unknown dataset $ds" >&2; exit 2 ;;
  esac
}

stage_setup() {
  if [[ ! -x $ENV/bin/STAR ]]; then
    log "conda env"
    CONDA_PKGS_DIRS=$B/pkgs /data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/bin/mamba create -y \
      -p "$ENV" -c conda-forge -c bioconda star=2.7.11b hisat2=2.2.1 subread=2.1.1 salmon=1.10.3 \
      minimap2=2.31 samtools=1.23 gffread=0.12.9
  fi
  for s in pulsar-sim variant-created-junctions long-short-reads; do
    log "build $s"
    (cd "$B/src/$s" && CARGO_BUILD_JOBS=$T cargo build --release -q)
  done
  install -m 755 "$B/src/pulsar-sim/target/release/pulsar-sim" "$SIM"
}

stage_index() {
  local x=$1 I=$B/index
  mkdir -p "$I" && cd "$I"
  case $x in
    star)
      mkdir -p star && timed "$I/star.time" "STAR --runMode genomeGenerate --runThreadN $T --genomeDir star \
        --genomeFastaFiles $FA --sjdbGTFfile $GTF --sjdbOverhang 149 --outTmpDir $I/star_tmp" ;;
    hisat2)
      hisat2_extract_splice_sites.py "$GTF" >hisat2.ss
      hisat2_extract_exons.py "$GTF" >hisat2.exon
      mkdir -p hisat2 && timed "$I/hisat2.time" "hisat2-build -p $T --ss hisat2.ss --exon hisat2.exon $FA hisat2/grch38" ;;
    subread)
      mkdir -p subread && timed "$I/subread.time" "subread-buildindex -o subread/grch38 $FA" ;;
    salmon) # decoy-aware gentrome index (salmon docs); tx2gene for gene-level sums
      # GENCODE names unplaced scaffolds GL000009.2 etc.; the UCSC-named FASTA has no such contigs
      awk -F'\t' 'NR==FNR{c[$1];next} /^#/||($1 in c)' "$FA.fai" "$GTF" >gencode.fa_contigs.gtf
      gffread -w txome.fa -g "$FA" gencode.fa_contigs.gtf
      grep '^>' "$FA" | cut -d' ' -f1 | tr -d '>' >decoys.txt
      cat txome.fa "$FA" >gentrome.fa
      awk -F'\t' '$3=="transcript"{match($9,/transcript_id "[^"]+"/);t=substr($9,RSTART+15,RLENGTH-16);
        match($9,/gene_id "[^"]+"/);print t"\t"substr($9,RSTART+9,RLENGTH-10)}' "$GTF" >tx2gene.tsv
      timed "$I/salmon.time" "salmon index -t gentrome.fa -d decoys.txt -k 31 -p $T -i salmon"
      rm -f gentrome.fa ;;
    mm2) # prebuilt indexes (like every other tool) + GENCODE junction BED (minimap2 docs: --junc-bed)
      paftools.js gff2bed "$GTF" >gencode.junc.bed
      timed "$I/mm2_k15.time" "minimap2 -x splice -t $T -d mm2_k15.mmi $FA"
      timed "$I/mm2_k14.time" "minimap2 -x splice -k14 -t $T -d mm2_k14.mmi $FA" ;;
    pulsar_main_vcf)
      timed "$I/$x.time" "${PULSAR[$x]} index --fasta $FA --gtf $GTF --vcf $VCF --threads $T -o $x.pidx" ;;
    pulsar_*)
      timed "$I/$x.time" "${PULSAR[$x]} index --fasta $FA --gtf $GTF --threads $T -o $x.pidx" ;;
    *) echo "unknown index $x" >&2; exit 2 ;;
  esac
}

stage_sim() {
  local common=(--fasta "$FA" --gtf "$GTF" --vcf "$VCF" --threads "$T" --seed 42 --no-sam --reads 200000)
  mkdir -p "$B/sim"
  run_sim() {
    local ds=$1
    shift
    [[ -s $B/sim/$ds/truth.bam ]] && return
    log "simulate $ds"
    timed "$B/sim/$ds.time" "$SIM simulate ${common[*]} $* --out-dir $B/sim/$ds >/dev/null"
  }
  run_sim sr_pe --mode sr
  run_sim sr_se --mode sr --single
  run_sim sr_pe250 --mode sr --read-len 250 --frag-mean 500 --frag-sd 80
  run_sim ont_drna --mode ont-drna
  run_sim ont_cdna --mode ont-cdna
  run_sim hifi --mode hifi
}

align_cmd() { # prints the aligner command for tool $1 writing $O.bam
  local tool=$1 I=$B/index
  case $tool in
    pulsar_*)
      local vcf=() extra=()
      [[ $tool == pulsar_main_vcf ]] && vcf=(--vcf "$VCF")
      local inp="--fq1 $R1 --fq2 $R2"
      [[ $KIND == se ]] && inp="--single $R1"
      local ext=bam conv=
      # --long only emits SAM: convert inside the timed command, as for minimap2/HISAT2
      [[ $KIND == long ]] && inp="--long $R1" ext=sam conv=" && samtools view -@2 -b -o $O.bam $O.sam && rm $O.sam"
      [[ $H7_SAMPLES == *"$DS"* ]] && extra=(--out-counts "$O.genes.tsv" --out-fraser "$O.fraser.tsv")
      echo "${PULSAR[$tool]} align --preset $MODE --fasta $FA --gtf $GTF ${vcf[*]} --index $I/$tool.pidx $inp \
        --threads $T ${extra[*]} -o $O.$ext$conv" ;;
    star) # STAR manual: per-sample 2-pass for novel junction discovery
      local rc=
      [[ $R1 == *.gz ]] && rc="--readFilesCommand zcat"
      echo "STAR --runThreadN $T --genomeDir $I/star --readFilesIn $R1 $R2 $rc --twopassMode Basic \
        --outSAMtype BAM Unsorted --outSAMunmapped Within --outSAMattributes NH HI AS nM NM MD \
        --outTmpDir $O.startmp --outFileNamePrefix $O. && mv $O.Aligned.out.bam $O.bam" ;;
    hisat2) # dUTP-stranded library; index built with GENCODE --ss/--exon
      local inp="-1 $R1 -2 $R2 --rna-strandness RF"
      [[ $KIND == se ]] && inp="-U $R1 --rna-strandness R"
      echo "hisat2 -p $T -x $I/hisat2/grch38 $inp --new-summary --summary-file $O.summary | samtools view -@2 -b -o $O.bam" ;;
    subjunc)
      local inp="-r $R1 -R $R2"
      [[ $KIND == se ]] && inp="-r $R1"
      echo "subjunc -T $T -i $I/subread/grch38 $inp -a $GTF -F GTF -o $O.bam" ;;
    salmon) # quasi-mapping / selective alignment, gene counts via tx2gene (no BAM)
      echo "salmon quant -i $I/salmon -l A -1 $R1 -2 $R2 -p $T --validateMappings -o $O.salmon" ;;
    minimap2) # minimap2 man page presets per platform, annotated junctions as a bonus
      local x="-ax splice -k14 -uf" mmi=mm2_k14.mmi
      [[ $DS == ont_cdna ]] && x="-ax splice" mmi=mm2_k15.mmi
      [[ $DS == hifi ]] && x="-ax splice:hq -uf" mmi=mm2_k15.mmi
      echo "minimap2 $x --junc-bed $I/gencode.junc.bed -t $T $I/$mmi $R1 | samtools view -@2 -b -o $O.bam" ;;
    *) echo "unknown tool $tool" >&2; exit 2 ;;
  esac
}

stage_align() {
  TOOL=$1 DS=$2
  dataset "$DS"
  mkdir -p "$B/aln/$DS"
  O=$B/aln/$DS/$TOOL
  log "align $TOOL $DS"
  rm -rf "$O.startmp"
  timed "$O.time" "$(align_cmd "$TOOL")"
  rm -rf "$O.startmp" "$O._STARgenome" "$O._STARpass1"
}

stage_score() {
  TOOL=$1 DS=$2
  dataset "$DS"
  local O=$B/aln/$DS/$TOOL S=$B/scores/$DS
  mkdir -p "$S"
  if [[ $TOOL != salmon ]]; then
    "$SIM" score --truth-dir "$TRUTH" --sam "$O.bam" --out "$S/$TOOL.alignment.json" >/dev/null
  fi
  [[ $H7_SAMPLES == *"$DS"* ]] || return 0
  local tc=$H7/cohort/truth_counts.tsv
  if [[ $TOOL == salmon ]]; then
    python3 -I "$TOOLS_PY" salmon2gene "$O.salmon/quant.sf" "$B/index/tx2gene.tsv" >"$O.genes_fc.tsv"
  else # same counter for every BAM: featureCounts, reverse-stranded pairs, unique, gene_id
    featureCounts -T "$T" -p --countReadPairs -s 2 -a "$GTF" -t exon -g gene_id -o "$O.fc" "$O.bam" >/dev/null 2>"$O.fc.log"
    tail -n +3 "$O.fc" | cut -f1,7 | sed '1i gene_id\tcount' >"$O.genes_fc.tsv"
    # same junction counter for every BAM: fragments per intron, primary alignments
    samtools view -F 0x904 "$O.bam" | python3 -I "$TOOLS_PY" junctions "$DS" >"$O.junctions.tsv"
    "$SIM" score-junction-counts --truth-dir "$TRUTH" --calls "$O.junctions.tsv" \
      --outliers "$H7/cohort/truth_splicing_outliers.tsv" --out "$S/$TOOL.junctions.json" >/dev/null
  fi
  "$SIM" score-counts --truth "$tc" --counts "$O.genes_fc.tsv" --sample "$DS" --out "$S/$TOOL.counts_fc.json" >/dev/null
  if [[ -s $O.genes.tsv ]]; then # PULSAR native --out-counts
    "$SIM" score-counts --truth "$tc" --counts "$O.genes.tsv" --sample "$DS" --out "$S/$TOOL.counts_native.json" >/dev/null
  fi
}

stage_truth_junctions() { # truth fragments per intron (pseudoexon table denominators)
  for s in $H7_SAMPLES; do
    mkdir -p "$B/aln/$s"
    samtools view -F 0x904 "$H7/$s/truth.bam" | python3 -I "$TOOLS_PY" junctions "$s" >"$B/aln/$s/truth.junctions.tsv"
  done
}

stage_indel() { # H8-style length-stratified indel recall on the CTRL_01 subsample (same QNAME hash)
  local tool=$1 W=$B/indel FRAC=42.047
  mkdir -p "$W" && cd "$W"
  if [[ ! -s truth_sub.sam ]]; then # several indel jobs may race here: write then rename
    samtools view -@2 -s $FRAC -o "truth_sub.sam.$$" "$H7/CTRL_01/truth.bam" && mv "truth_sub.sam.$$" truth_sub.sam
  fi
  samtools view -@4 -s $FRAC -o "$tool.sam" "$B/aln/CTRL_01/$tool.bam"
  python3 -I "$HERE/h8_indel_diag.py" truth_sub.sam "$tool.sam" "$FA" "$H7/CTRL_01/truth_variants.vcf" \
    "$B/scores/CTRL_01/$tool.indel_diag.json" >/dev/null
  rm -f "$tool.sam"
}

stage_report() {
  python3 -I "$TOOLS_PY" report "$B" "$H7/cohort/truth_sample_events.tsv" "$FA"
}

# ---- submission -------------------------------------------------------------------------------
sb() { # sb <name> <cpus> <mem> <time> <dep|any:dep|-> <stage args...>; prints job id
  local name=$1 c=$2 m=$3 t=$4 dep=$5
  shift 5
  local d=()
  case $dep in
    -) ;;
    any:*) d=(--dependency="afterany:${dep#any:}") ;;
    *) d=(--dependency="afterok:$dep") ;;
  esac
  sbatch --parsable -J "h10_$name" -p "$([[ $t > 04:00:00 ]] && echo medium || echo short)" --exclude=hpc-cpu-43 \
    -c "$c" --mem "$m" -t "$t" "${d[@]}" -o "$B/logs/%x.%j.log" --chdir "$B" --export=ALL "$HERE/competitor_bench.sh" "$@"
}

stage_submit() {
  mkdir -p "$B/logs"
  local setup sim star hisat2 subread salmon mm2 j
  setup=$(sb setup 16 32G 02:00:00 - setup)
  sim=$(sb sim 16 32G 03:00:00 "$setup" sim)
  star=$(sb ix_star 16 64G 03:00:00 "$setup" index star)
  hisat2=$(sb ix_hisat2 16 300G 08:00:00 "$setup" index hisat2)
  subread=$(sb ix_subread 4 32G 03:00:00 "$setup" index subread)
  salmon=$(sb ix_salmon 16 64G 06:00:00 "$setup" index salmon)
  mm2=$(sb ix_mm2 16 64G 02:00:00 "$setup" index mm2)
  declare -A ix=([star]=$star [hisat2]=$hisat2 [subjunc]=$subread [salmon]=$salmon [minimap2]=$mm2)
  for p in pulsar_main pulsar_vcj pulsar_lsr pulsar_main_vcf; do
    ix[$p]=$(sb "ix_$p" 16 64G 02:00:00 "$setup" index "$p")
  done
  local scores=() mem
  for ds in $PLATFORMS $H7_SAMPLES; do
    dataset "$ds"
    local tools=$SR_TOOLS
    [[ $KIND == long ]] && tools=$LR_TOOLS
    [[ $ds == sr_pe ]] && tools+=" pulsar_main_vcf"
    [[ $H7_SAMPLES == *"$ds"* ]] && tools+=" salmon"
    for tool in $tools; do
      mem=48G
      [[ $tool == star ]] && mem=64G
      [[ $tool == pulsar_* ]] && mem=64G
      local dep=${ix[$tool]}
      [[ $H7_SAMPLES == *"$ds"* ]] || dep+=":$sim"
      j=$(sb "${tool}_$ds" 16 "$mem" 03:00:00 "$dep" align "$tool" "$ds")
      scores+=("$(sb "sc_${tool}_$ds" 16 48G 02:00:00 "$j" score "$tool" "$ds")")
      if [[ $ds == CTRL_01 && $tool != salmon ]]; then
        scores+=("$(sb "indel_$tool" 2 32G 03:00:00 "$j" indel "$tool")")
      fi
    done
  done
  scores+=("$(sb truth_junctions 2 8G 02:00:00 "$setup" truth_junctions)")
  sb report 1 8G 00:30:00 "any:$(IFS=:; echo "${scores[*]}")" report
}

stage=${1:?usage: competitor_bench.sh <stage> [args]}
shift
case $stage in
  setup | sim | report | submit | truth_junctions) "stage_$stage" ;;
  index | align | score | indel) "stage_$stage" "$@" ;;
  *) echo "unknown stage $stage" >&2; exit 2 ;;
esac
