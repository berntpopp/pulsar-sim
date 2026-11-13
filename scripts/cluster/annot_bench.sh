#!/usr/bin/env bash
# H18 (aligner.gtf hides annotated isoforms) and H19 (SCN1A poison exon) on GRCh38 + GENCODE v46, bih-hpc.
#
#   A=$SCR/annot; S=$A/src/scripts/cluster
#   sbatch -p short -c 16 --mem 32G $S/annot_bench.sh simA                  # 2M pairs, hide 0.1 -> simA/
#   sbatch -p short -c 4 --mem 16G $S/annot_bench.sh normA                  # renamed FASTQ + truth.tsv
#   sbatch -p medium -c 16 --mem 64G $S/annot_bench.sh index <pulsar|star|hisat2|pulsar_full>
#   sbatch -p short -c 16 --mem 64G $S/annot_bench.sh align <pulsar|star|hisat2>   # -> alnA/<a>.bam
#   sbatch -p short -c 2 --mem 8G $S/annot_bench.sh score <pulsar|star|hisat2>     # -> scoresA/<a>.json
#   sbatch -p short -c 16 --mem 32G $S/annot_bench.sh simB <0|1>            # 0: psi = 0 baseline, 1: preset
#   sbatch -p short -c 16 --mem 64G $S/annot_bench.sh alignB <0|1>          # PULSAR FRASER counts + gene counts
#   python3 -I $S/annot_poison_check.py $A                                  # H19 table
#
# Every aligner gets only simA/aligner.gtf: PULSAR an index built on it, STAR a 2-pass genome with it as
# sjdb, HISAT2 a plain genome index plus its splice sites (as H13b gap 5). Seed 42 throughout.
set -euo pipefail
SCR=/data/cephfs-1/scratch/groups/scholl/users/$USER
A=${ANNOT_ROOT:-$SCR/annot}
SIM=$A/target_sim/release/pulsar-sim PULSAR=$A/target_pulsar/release/pulsar
D=$HOME/work/PULSAR/data/raw/h9_large FA=$D/GRCh38.fa GTF=$D/gencode.v46.gtf
E=$SCR/h7c/env/bin HERE=$A/src/scripts/cluster I=$A/index
export SAMTOOLS=$E/samtools PATH=$E:$PATH
T=${SLURM_CPUS_PER_TASK:-16}
timed() { /usr/bin/time -v -o "$1" bash -c "$2"; }

stage_simA() {
  timed "$A/simA.time" "$SIM simulate --fasta $FA --gtf $GTF --reads 2000000 --aligner-gtf-hide-fraction 0.1 \
    --gzip --no-sam --seed 42 --threads $T --out-dir $A/simA"
}

stage_normA() { python3 -I "$HERE/simbench_truth.py" pulsar "$A/simA/aligner.gtf" "$A/normA" "$A/simA" pe; }

stage_index() {
  mkdir -p "$I" && cd "$I"
  case $1 in
    pulsar) $PULSAR index --fasta "$FA" --gtf "$A/simA/aligner.gtf" --threads "$T" -o pulsar_aligner.pidx >/dev/null ;;
    pulsar_full) $PULSAR index --fasta "$FA" --gtf "$GTF" --threads "$T" -o pulsar_full.pidx >/dev/null ;;
    star) mkdir -p star_aligner && STAR --runMode genomeGenerate --runThreadN "$T" --genomeDir star_aligner \
      --genomeFastaFiles "$FA" --sjdbGTFfile "$A/simA/aligner.gtf" --sjdbOverhang 149 --outTmpDir "$I/star_tmp" >star.log 2>&1 ;;
    hisat2) mkdir -p hisat2_plain && hisat2-build -p "$T" "$FA" hisat2_plain/grch38 >hisat2.log 2>&1 &&
      python3 -I "$E/hisat2_extract_splice_sites.py" "$A/simA/aligner.gtf" >aligner.ss ;;
  esac
}

stage_align() {
  local O=$A/alnA N=$A/normA
  mkdir -p "$O"
  case $1 in
    pulsar) timed "$O/pulsar.time" "$PULSAR align --preset sr --fasta $FA --gtf $A/simA/aligner.gtf \
      --index $I/pulsar_aligner.pidx --pair $N/R1.fq.gz $N/R2.fq.gz --threads $T -o $O/pulsar.bam" ;;
    star) rm -rf "$O/star.startmp"
      timed "$O/star.time" "STAR --runThreadN $T --genomeDir $I/star_aligner --readFilesIn $N/R1.fq.gz $N/R2.fq.gz \
        --readFilesCommand zcat --twopassMode Basic --outSAMtype BAM Unsorted --outSAMunmapped Within \
        --outSAMattributes NH HI AS nM NM MD --outTmpDir $O/star.startmp --outFileNamePrefix $O/star. >/dev/null \
        && mv $O/star.Aligned.out.bam $O/star.bam"
      rm -rf "$O/star.startmp" "$O/star._STARgenome" "$O/star._STARpass1" ;;
    hisat2) timed "$O/hisat2.time" "hisat2 -p $T -x $I/hisat2_plain/grch38 --known-splicesite-infile $I/aligner.ss \
      -1 $N/R1.fq.gz -2 $N/R2.fq.gz 2>$O/hisat2.log | samtools view -@2 -b -o $O/hisat2.bam" ;;
  esac
}

stage_score() {
  mkdir -p "$A/scoresA"
  samtools view -F 0x904 "$A/alnA/$1.bam" | python3 -I "$HERE/simbench_score.py" "$A/normA/truth.tsv" \
    "$A/simA/aligner.gtf" >"$A/scoresA/$1.json"
}

stage_simB() { # SCN1A raised to 2000 TPM on the simA baseline draw so 20N junctions get enough reads
  local O=$A/simB$1 ev=$A/src/presets/poison_exon_scn1a.toml
  mkdir -p "$A/B"
  [[ -s $A/B/tpm.tsv ]] || awk -F'\t' 'NR > 1 {print $1 "\t" ($1 ~ /^ENSG00000144285\./ ? 2000 : $4)}' \
    "$A/simA/truth_de.tsv" >"$A/B/tpm.tsv"
  [[ $1 == 0 ]] && sed -e 's/^psi_h1 = .*/psi_h1 = 0.0/' -e 's/^psi_h2 = .*/psi_h2 = 0.0/' "$ev" >"$A/B/psi0.toml" && ev=$A/B/psi0.toml
  timed "$A/B/simB$1.time" "$SIM simulate --fasta $FA --gtf $GTF --events $ev --expression-tsv $A/B/tpm.tsv \
    --reads 4000000 --pre-mrna 0 --splice-noise 0 --gzip --no-sam --seed 42 --threads $T --out-dir $O"
}

stage_alignB() {
  local O=$A/B/pulsar$1
  timed "$O.time" "$PULSAR align --preset sr --fasta $FA --gtf $GTF --index $I/pulsar_full.pidx --threads $T \
    --pair $A/simB$1/R1.fq.gz $A/simB$1/R2.fq.gz --out-fraser $O.fraser.tsv --out-counts $O.genes.tsv -o $O.bam"
}

stage=${1:?usage: annot_bench.sh <stage> [args]}
shift
"stage_$stage" "$@"
