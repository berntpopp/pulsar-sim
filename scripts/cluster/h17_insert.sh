#!/usr/bin/env bash
#SBATCH --job-name=h17_insert
#SBATCH --partition=short
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=4:00:00
#SBATCH --output=%x.%j.log
# H17 realism: read length and insert size of a real pair (STAR on the first 2 M pairs, samtools stats).
#
#   sbatch h17_insert.sh <R1.fq.gz> <R2.fq.gz> <out_dir>
set -euo pipefail
F=/data/cephfs-1/scratch/groups/scholl/users/$USER/fusion
E=$F/env_arriba
IDX=/data/cephfs-1/scratch/groups/scholl/users/$USER/competitor_bench/index/star
mkdir -p "$3" && cd "$3"
"$E/bin/STAR" --runThreadN 16 --genomeDir "$IDX" --readFilesCommand zcat --readFilesIn "$1" "$2" \
  --readMapNumber 2000000 --outSAMtype BAM Unsorted --outFileNamePrefix sub.
"$E/bin/samtools" stats -@ 8 sub.Aligned.out.bam | grep ^SN | cut -f2- >stats.txt
grep -E "average length|maximum length|insert size average|insert size standard" stats.txt
