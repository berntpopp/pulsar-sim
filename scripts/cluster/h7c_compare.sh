#!/usr/bin/env bash
#SBATCH --job-name=h7c_cmp
#SBATCH --partition=medium
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=6:00:00
#SBATCH --output=%x.%A_%a.log
# H7c/H11 comparators for one sample (array index = row of samples.tsv; only CTRL_01 and CASE_*):
# STAR 2-pass + HISAT2 for short reads, minimap2 for long reads, with the H10 commands and indexes.
#
#   sbatch --array=1-<n> h7c_compare.sh <setup_dir> <sr-pe|sr-se|ont-drna|ont-cdna|hifi> <reverse|unstranded>
set -euo pipefail
SET=${1:?setup dir} MODE=${2:?mode} STRAND=${3:-reverse}
SCR=/data/cephfs-1/scratch/groups/scholl/users/$USER
I=$SCR/competitor_bench/index
T=${SLURM_CPUS_PER_TASK:-16}
export PATH=${H7C_ENV:-$SCR/h7c/env}/bin:$PATH  # own env, same versions as H10
s=$(awk -v i="${SLURM_ARRAY_TASK_ID:?array index}" 'NR == i + 1 {print $1}' "$SET/sim/cohort/samples.tsv")
[[ $s == CTRL_01 || $s == CASE_* ]] || exit 0
mkdir -p "$SET/cmp"
O=$SET/cmp/$s R1=$SET/sim/$s/R1.fq.gz R2=$SET/sim/$s/R2.fq.gz
case $MODE in
  sr-pe | sr-se)
    reads=("$R1") h2=(-U "$R1") ss=R
    [[ $MODE == sr-pe ]] && reads=("$R1" "$R2") h2=(-1 "$R1" -2 "$R2") ss=RF
    st=(--rna-strandness "$ss")
    [[ $STRAND == unstranded ]] && st=()
    if [[ ! -s $O.star.bam ]]; then
      STAR --runThreadN "$T" --genomeDir "$I/star" --readFilesIn "${reads[@]}" --readFilesCommand zcat \
        --twopassMode Basic --outSAMtype BAM Unsorted --outSAMunmapped Within --outTmpDir "$O.startmp" \
        --outFileNamePrefix "$O.star." >/dev/null && mv "$O.star.Aligned.out.bam" "$O.star.bam"
      rm -rf "$O.startmp" "$O.star._STARgenome" "$O.star._STARpass1"
    fi
    [[ -s $O.hisat2.bam ]] || hisat2 -p "$T" -x "$I/hisat2/grch38" "${h2[@]}" "${st[@]}" 2>"$O.hisat2.log" |
      samtools view -@2 -b -o "$O.hisat2.bam" ;;
  *) # H10 minimap2 presets: dRNA -k14 -uf, cDNA splice, HiFi splice:hq -uf; all with GENCODE --junc-bed
    x="-ax splice -k14 -uf" mmi=mm2_k14.mmi
    [[ $MODE == ont-cdna ]] && x="-ax splice" mmi=mm2_k15.mmi
    [[ $MODE == hifi ]] && x="-ax splice:hq -uf" mmi=mm2_k15.mmi
    # shellcheck disable=SC2086 # $x holds several minimap2 flags
    [[ -s $O.minimap2.bam ]] || minimap2 $x --junc-bed "$I/gencode.junc.bed" -t "$T" "$I/$mmi" "$R1" 2>"$O.minimap2.log" |
      samtools view -@2 -b -o "$O.minimap2.bam" ;;
esac
