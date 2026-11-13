#!/usr/bin/env bash
# short-read hidden-junction test indexes: everything built from the SQANTI-SIM reduced GTF only
set -eu
export PATH=/data/cephfs-1/scratch/groups/scholl/users/$USER/simbench/env/align/bin:$PATH
FA=$HOME/work/PULSAR/data/raw/h9_large/GRCh38.fa I=/data/cephfs-1/scratch/groups/scholl/users/$USER/simbench/index
cd $I
case $1 in
  star) mkdir -p star_reduced && STAR --runMode genomeGenerate --runThreadN 16 --genomeDir star_reduced --genomeFastaFiles $FA           --sjdbGTFfile reduced.gtf --sjdbOverhang 74 --outTmpDir $I/star_reduced_tmp > star_reduced.log 2>&1 ;;
  hisat2) mkdir -p hisat2_plain && hisat2-build -p 16 $FA hisat2_plain/grch38 > hisat2_plain.log 2>&1 &&           hisat2_extract_splice_sites.py reduced.gtf > reduced.ss ;;
  pulsar) /data/cephfs-1/scratch/groups/scholl/users/$USER/simbench/bin/pulsar index --fasta $FA --gtf reduced.gtf --threads 16 -o pulsar_reduced.pidx > /dev/null &&           /data/cephfs-1/scratch/groups/scholl/users/$USER/simbench/bin/pulsar index --fasta $FA --gtf /data/cephfs-1/scratch/groups/scholl/users/$USER/competitor_bench/index/gencode.fa_contigs.gtf --threads 16 -o pulsar.pidx > /dev/null ;;
esac
