#!/bin/bash
#SBATCH -p medium --exclude=hpc-cpu-43 -c 16 --mem=64G -t 8:00:00 -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/twopass/log/cmp.%x.%a.%j.log
# One comparator arm on one sample (array index = 0-based samples.tsv row), H10/H7b commands and indexes.
#   sbatch -J <name> -a <idx> cmp.sh <sim_dir> <out_dir> <star2|star1|hisat2|hisat2_2p> <pe|se> <RF|R|none>
set -euo pipefail
SIM=$1 OUT=$2 ARM=$3 LAY=$4 ST=$5
SCR=/data/cephfs-1/scratch/groups/scholl/users/poppb_c; I=$SCR/competitor_bench/index
export PATH=$SCR/h7c/env/bin:$PATH  # STAR 2.7.11b, HISAT2 2.2.1, samtools 1.23 (H10 versions)
T=${SLURM_CPUS_PER_TASK:-16}
s=$(tail -n +2 $SIM/cohort/samples.tsv | cut -f1 | sed -n "$((SLURM_ARRAY_TASK_ID+1))p")
mkdir -p $OUT; O=$OUT/$s.$ARM
[[ -s $O.bam ]] && exit 0
R1=$SIM/$s/R1.fq.gz R2=$SIM/$s/R2.fq.gz
reads=("$R1") h2=(-U "$R1"); [[ $LAY == pe ]] && reads=("$R1" "$R2") h2=(-1 "$R1" -2 "$R2")
st=(--rna-strandness "$ST"); [[ $ST == none ]] && st=()
case $ARM in
  star2|star1)
    tp=(--twopassMode Basic); [[ $ARM == star1 ]] && tp=()
    /usr/bin/time -v STAR --runThreadN $T --genomeDir $I/star --readFilesIn "${reads[@]}" --readFilesCommand zcat \
      "${tp[@]}" --outSAMtype BAM Unsorted --outSAMunmapped Within --outTmpDir $O.startmp \
      --outFileNamePrefix $O. >/dev/null 2>$O.time.log
    mv $O.Aligned.out.bam $O.bam; rm -rf $O.startmp $O._STARgenome $O._STARpass1 ;;
  hisat2)
    /usr/bin/time -v bash -c "hisat2 -p $T -x $I/hisat2/grch38 ${h2[*]} ${st[*]} 2>$O.log | samtools view -@2 -b -o $O.tmp.bam" 2>$O.time.log
    mv $O.tmp.bam $O.bam ;;
  hisat2_2p)  # HISAT2 manual: pass 1 reports novel splice sites, pass 2 reads them back
    /usr/bin/time -v bash -c "hisat2 -p $T -x $I/hisat2/grch38 ${h2[*]} ${st[*]} --novel-splicesite-outfile $O.ss -S /dev/null 2>$O.p1.log && \
      hisat2 -p $T -x $I/hisat2/grch38 ${h2[*]} ${st[*]} --novel-splicesite-infile $O.ss 2>$O.log | samtools view -@2 -b -o $O.tmp.bam" 2>$O.time.log
    mv $O.tmp.bam $O.bam ;;
esac
