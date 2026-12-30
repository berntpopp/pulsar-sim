#!/usr/bin/env bash
# short-read hidden-junction test indexes: everything built from the SQANTI-SIM reduced GTF only
set -eu
export PATH=${SCRATCH:-/tmp/pulsar-scratch}/simbench/env/align/bin:$PATH
FA=$HOME/work/pulsar/data/raw/h9_large/GRCh38.fa I=${SCRATCH:-/tmp/pulsar-scratch}/simbench/index
cd $I
case $1 in
  star) mkdir -p star_reduced && STAR --runMode genomeGenerate --runThreadN 16 --genomeDir star_reduced --genomeFastaFiles $FA           --sjdbGTFfile reduced.gtf --sjdbOverhang 74 --outTmpDir $I/star_reduced_tmp > star_reduced.log 2>&1 ;;
  hisat2) mkdir -p hisat2_plain && hisat2-build -p 16 $FA hisat2_plain/grch38 > hisat2_plain.log 2>&1 &&           hisat2_extract_splice_sites.py reduced.gtf > reduced.ss ;;
  pulsar) ${SCRATCH:-/tmp/pulsar-scratch}/simbench/bin/pulsar index --fasta $FA --gtf reduced.gtf --threads 16 -o pulsar_reduced.pidx > /dev/null &&           ${SCRATCH:-/tmp/pulsar-scratch}/simbench/bin/pulsar index --fasta $FA --gtf ${SCRATCH:-/tmp/pulsar-scratch}/competitor_bench/index/gencode.fa_contigs.gtf --threads 16 -o pulsar.pidx > /dev/null ;;
esac
