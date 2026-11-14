#!/usr/bin/env bash
# H13 cross-simulator benchmark (bih-hpc). pulsar-sim vs Polyester / RSEM / ART / Flux / BEERS2 (short) and
# NanoSim / PBSIM3 / IsoSeqSim / SQANTI-SIM (long): realism vs a held-out real run, speed, and the
# PULSAR / STAR / HISAT2 / minimap2 ranking on every simulator's own truth.
#
#   SB_SCRIPTS=<dir with simbench_*.py> scripts/cluster/simbench.sh <stage> [args]
#
# Stages: prep | real | expr | nanosim_train <plat> | sim <plat> <sim> | norm <plat> <sim>
#         | align <plat> <sim> <aligner> | score <plat> <sim> <aligner> | realism <plat> <sim> | table
# Platforms: sr (Geuvadis 2x75 unstranded) | cdna (SG-NEx PCR cDNA) | drna (RNA004) | hifi (Kinnex FLNC).
# sbatch runs a spooled copy, so helper scripts come from $SB_SCRIPTS (default $B/scripts).
set -euo pipefail
SCR=/data/cephfs-1/scratch/groups/scholl/users/$USER
B=${SB_OUT:-$SCR/simbench}
HERE=${SB_SCRIPTS:-$B/scripts}
FA=$HOME/work/PULSAR/data/raw/h9_large/GRCh38.fa
CB=$SCR/competitor_bench/index # read-only indexes from H10 (same FASTA / GENCODE v46)
GTF=$CB/gencode.fa_contigs.gtf TX=$CB/txome.fa JBED=$CB/gencode.junc.bed
E=$B/env
ST=$E/align/bin/samtools
T=${SLURM_CPUS_PER_TASK:-16}
SEED=42 NSR=2000000 NLR=100000
PY="$E/main/bin/python3 -I"
export PATH=$E/align/bin:$E/main/bin:$PATH SAMTOOLS=$ST
log() { echo "[$(date +%T)] $*" >&2; }
timed() { # timed <log> <cmd>: GNU time -v plus host/CPU header
  { hostname; lscpu | grep 'Model name'; echo "threads_offered $T"; } >"$1"
  /usr/bin/time -v -a -o "$1" bash -c "$2"
}

# platform -> train/test FASTQ stems, aligner presets
plat() {
  case $1 in
    sr) TRAIN=ERR188383 TESTS="ERR188052" MODE=sr ;;
    cdna) TRAIN=cdna_train TESTS="cdna_test" MODE=ont-cdna MM="-ax splice" MMI=$CB/mm2_k15.mmi TXMM=map-ont SEQTECH=ont-cdna ;;
    drna) TRAIN=rna004_train TESTS="rna004_hek rna004_uhrr" MODE=ont-drna MM="-ax splice -k14 -uf" MMI=$CB/mm2_k14.mmi TXMM=map-ont SEQTECH=ont-drna ;;
    hifi) TRAIN=hifi_train TESTS="hifi_test" MODE=hifi MM="-ax splice:hq -uf" MMI=$CB/mm2_k15.mmi TXMM=map-hifi SEQTECH=pac-bio-hifi ;;
    *) echo "unknown platform $1" >&2; exit 2 ;;
  esac
  TEST=${TESTS%% *}
}

stage_prep() {
  mkdir -p "$B/index" && cd "$B/index"
  [[ -s pulsar.pidx ]] || timed pulsar_index.time "$B/bin/pulsar index --fasta $FA --gtf $GTF --threads $T -o pulsar.pidx"
  [[ -s rsem/gencode.transcripts.fa ]] || { mkdir -p rsem && timed rsem_ref.time \
    "rsem-prepare-reference --gtf $GTF --bowtie2 -p $T $FA rsem/gencode >rsem/prep.log 2>&1"; }
  [[ -s txome.fa.fai ]] || { ln -sf "$TX" txome.fa && $ST faidx txome.fa; }
}

star_align() { # star_align <R1> <R2> <out_prefix>
  rm -rf "$3.startmp"
  STAR --runThreadN "$T" --genomeDir "$CB/star" --readFilesIn "$1" "$2" --readFilesCommand zcat --twopassMode Basic \
    --outSAMtype BAM Unsorted --outSAMunmapped Within --outSAMattributes NH HI AS nM NM MD \
    --outTmpDir "$3.startmp" --outFileNamePrefix "$3." >/dev/null
  mv "$3.Aligned.out.bam" "$3.bam" && rm -rf "$3.startmp" "$3._STARgenome" "$3._STARpass1"
}

stage_real() { # aligned real runs (same aligner commands as the simulated reads) + training fits
  local R=$B/real
  cd "$R"
  for r in ERR188383 ERR188052; do
    [[ -s $r.bam ]] || { log "STAR $r"; star_align "${r}_1.fq.gz" "${r}_2.fq.gz" "$r"; }
  done
  for p in cdna drna hifi; do
    plat $p
    for r in $TRAIN $TESTS; do
      [[ -s $r.bam ]] || { log "minimap2 $r"; minimap2 $MM --junc-bed "$JBED" -t "$T" "$MMI" "$r.fq.gz" 2>/dev/null | $ST view -b -o "$r.bam"; }
    done
  done
  # RSEM model on the training run (the classic realistic baseline)
  mkdir -p "$B/fit/rsem" && cd "$B/fit/rsem"
  [[ -s ERR188383.isoforms.results ]] || timed rsem_calc.time "rsem-calculate-expression --paired-end --bowtie2 -p $T \
    --seed $SEED $R/ERR188383_1.fq.gz $R/ERR188383_2.fq.gz $B/index/rsem/gencode ERR188383 >calc.log 2>&1"
  # training-run error summary: fit/acc_<p>.txt = mean per-read identity (1 - NM / aligned read bases, PBSIM3
  # --accuracy-mean); fit/rates_<p>.txt = per-base sub ins del (PBSIM3 --difference-ratio, IsoSeqSim --es/--ei/--ed)
  for p in cdna drna hifi; do
    plat $p
    [[ -s $B/fit/rates_$p.txt ]] || $ST view -F 0x904 "$R/$TRAIN.bam" | awk -F'\t' -v acc="$B/fit/acc_$p.txt" '{c=$6; a=0; i=0; d=0
      while (match(c, /[0-9]+[MIDN=X]/)) { k = substr(c, RSTART, RLENGTH - 1); o = substr(c, RSTART + RLENGTH - 1, 1)
        if (o ~ /[M=X]/) a += k; if (o == "I") { a += k; i += k }; if (o == "D") d += k; c = substr(c, RSTART + RLENGTH) }
      for (k = 12; k <= NF; k++) if ($k ~ /^NM:i:/) nm = substr($k, 6)
      if (a > 0) { s += 1 - nm / a; n++; A += a; I += i; D += d; S += nm - i - d } }
      END { printf "%.4f\n", s / n > acc; printf "%.6f %.6f %.6f\n", S / A, I / A, D / A }' >"$B/fit/rates_$p.txt"
  done
  # pulsar-sim learn-profile on each training BAM (its own fit command)
  mkdir -p "$B/fit/pulsar" && cd "$B/fit/pulsar"
  for p in sr cdna drna hifi; do
    plat $p
    [[ -s $p.profile.toml ]] || $B/bin/pulsar-sim learn-profile --sam "$R/$TRAIN.bam" --out "$p.profile.toml" --name "$TRAIN" >/dev/null
  done
}

stage_expr() { # one abundance table per platform, estimated on the TEST run (all simulators get it)
  local X=$B/expr
  mkdir -p "$X" && cd "$X"
  [[ -s sr/quant.sf ]] || salmon quant -i "$CB/salmon" -l A -1 "$B/real/ERR188052_1.fq.gz" -2 "$B/real/ERR188052_2.fq.gz" \
    -p "$T" --validateMappings -o sr >/dev/null 2>&1
  for p in cdna drna hifi; do
    plat $p
    [[ -s $p/quant.quant ]] || { mkdir -p $p && minimap2 -ax "$TXMM" -N 100 -t "$T" "$B/index/txome.fa" "$B/real/$TEST.fq.gz" 2>/dev/null |
      $ST view -b -o "$p/tx.bam" && oarfish --alignments "$p/tx.bam" --seq-tech "$SEQTECH" --filter-group no-filters \
      -j "$T" -o "$p/quant" && rm -f "$p/tx.bam"; }
  done
  $PY "$HERE/simbench_expr.py" "$X" "$B/index/txome.fa.fai" "$NSR" "$NLR" "$B/fit/rsem/ERR188383.isoforms.results"
}

stage_nanosim_train() { # Trans-NanoSim characterisation of the platform's training run
  plat "$1"
  local O=$B/fit/nanosim/$1
  mkdir -p "$O" && cd "$O"
  local fq=$B/real/$TRAIN.fq.gz
  # FASTQ input + --fastq so that NanoSim also models base qualities (U -> T for direct RNA)
  [[ -s train.fq ]] || zcat "$fq" | awk 'NR%4==1{print $1} NR%4==2{gsub(/U/,"T");print} NR%4==3{print "+"} NR%4==0{print}' >train.fq
  export PATH=$E/nanosim/bin:$PATH
  [[ -s training_base_qualities_model_parameters.tsv ]] || timed train.time "read_analysis.py transcriptome -i train.fq --fastq \
    -rg $FA -rt $TX -annot $GTF -a minimap2 -o training -t $T >train.log 2>&1"
}

stage_sim() { # simulate <plat> <sim>: wall/RSS in sim/<plat>/<sim>.time
  plat "$1"
  local sim=$2 O=$B/sim/$1/$2 X=$B/expr/$1
  mkdir -p "$O" && cd "$O"
  local cmd G=$B/ref/flux_genome
  if [[ $sim == flux ]]; then # Flux wants one FASTA per chromosome (not timed)
    mkdir -p "$G"
    cut -f1 "$FA.fai" | while read -r c; do [[ -s $G/$c.fa ]] || $ST faidx "$FA" "$c" >"$G/$c.fa"; done
  fi
  cmd=$(sim_cmd "$1" "$sim")
  log "simulate $1 $sim"
  timed "$B/sim/$1/$sim.time" "$cmd"
}

sim_cmd() {
  local p=$1 sim=$2 O=$B/sim/$1/$2 X=$B/expr/$1 ps=$B/bin/pulsar-sim
  if [[ $sim == pv_* ]]; then # gap-fix variant: binary bin/pulsar-sim-<tag>, extra flags in SB_PV_ARGS
    ps=$B/bin/pulsar-sim-${sim#pv_} sim=pulsar
  fi
  local srargs="--read-len 75 --frag-mean 185 --frag-sd 90 --strandedness unstranded"
  case $p:$sim in
    sr:pulsar) echo "$ps simulate ${SB_PV_ARGS:-} --mode sr --fasta $FA --gtf $GTF --expression-tsv $X/quant.sf --reads $NSR $srargs \
      --threads $T --seed $SEED --no-sam --gzip --out-dir $O >/dev/null" ;;
    sr:pulsar_fit) echo "$ps simulate --mode sr --profile $B/fit/pulsar/sr.profile.toml --fasta $FA --gtf $GTF \
      --expression-tsv $X/quant.sf --reads $NSR $srargs --threads $T --seed $SEED --no-sam --gzip --out-dir $O >/dev/null" ;;
    *:pulsar) echo "$ps simulate --mode $MODE ${SB_PV_ARGS:-} --fasta $FA --gtf $GTF --expression-tsv $X/tpm.tsv --reads $NLR \
      --threads $T --seed $SEED --no-sam --gzip --out-dir $O >/dev/null" ;;
    *:pulsar_fit) echo "$ps simulate --mode $MODE --profile $B/fit/pulsar/$p.profile.toml --fasta $FA --gtf $GTF \
      --expression-tsv $X/tpm.tsv --reads $NLR --threads $T --seed $SEED --no-sam --gzip --out-dir $O >/dev/null" ;;
    sr:rsem) # RSEM 1.3.3 built from source: the bioconda 1.3.3 binary reads the model type inside an assert()
      # compiled out by NDEBUG and always writes single-end FASTA noise
      echo "$B/src/RSEM-1.3.3/rsem-simulate-reads $B/index/rsem/gencode $B/fit/rsem/ERR188383.stat/ERR188383.model \
      $X/rsem.isoforms.results \$(sed -n 3p $B/fit/rsem/ERR188383.stat/ERR188383.theta | cut -d' ' -f1) $NSR $O/rsem --seed $SEED >$O/log 2>&1" ;;
    sr:polyester) echo "$E/polyester/bin/Rscript $HERE/simbench_polyester.R $X/counts.tsv $B/index/txome.fa $O $SEED >$O/log 2>&1" ;;
    sr:flux) echo "bash $HERE/simbench.sh _flux $O $X" ;;
    sr:beers) echo "bash $HERE/simbench.sh _beers $O $X" ;;
    sr:art) echo "$PY $HERE/simbench_art.py $X/counts.tsv $B/index/txome.fa $O $SEED $T >$O/log 2>&1" ;;
    cdna:nanosim | drna:nanosim) # Trans-NanoSim (env bin on PATH: its scripts use /usr/bin/env python) on its own training profile; same abundance table
      echo "PATH=$E/nanosim/bin:\$PATH simulator.py transcriptome -rt $B/index/txome.fa -rg $FA -c $B/fit/nanosim/$p/training \
        -e $X/nanosim.tsv -n $NLR -b guppy --fastq -o $O/ns -t $T --seed $SEED >$O/log 2>&1" ;;
    cdna:pbsim | drna:pbsim) # PBSIM3 transcript mode, QSHMM, accuracy set to the training run's identity
      local mdl=QSHMM-ONT.model && [[ $p == drna ]] && mdl=QSHMM-ONT-HQ.model
      echo "pbsim --strategy trans --method qshmm --qshmm $E/main/data/$mdl --transcript $X/pbsim.tsv \
        --accuracy-mean \$(cat $B/fit/acc_$p.txt) --difference-ratio \$(awk '{printf \"%d:%d:%d\", 1000*\$1/(\$1+\$2+\$3), 1000*\$2/(\$1+\$2+\$3), 1000*\$3/(\$1+\$2+\$3)}' $B/fit/rates_$p.txt) \
        --seed $SEED --prefix $O/pb >$O/log 2>&1" ;;
    hifi:pbsim) # PBSIM3 multi-pass subreads (ERRHMM-SEQUEL, 10 passes) + ccs, as in the PBSIM3 README. In multi-pass
      # transcript mode PBSIM3 divides each count by --pass-num, so the counts are scaled by 10 first
      echo "awk -F'\\t' -v OFS='\\t' '{\$2*=10; \$3*=10; print}' $X/pbsim.tsv >$O/pbsim10.tsv && pbsim --strategy trans \
        --method errhmm --errhmm $E/main/data/ERRHMM-SEQUEL.model --transcript $O/pbsim10.tsv --pass-num 10 --seed $SEED \
        --prefix $O/pb >$O/log 2>&1 && ccs -j $T $O/pb.bam $O/pb.ccs.fastq.gz >>$O/log 2>&1 && rm -f $O/pb.bam $O/pbsim10.tsv" ;;
    hifi:isoseqsim) echo "bash $HERE/simbench.sh _isoseqsim $O $X" ;;
    *) echo "false # no command for $p:$sim" ;;
  esac
}

stage__isoseqsim() { # <out> <expr>: IsoSeqSim 0.2 normal mode with its NB expression step replaced by the
  # shared counts (it cannot take a profile); Sequel 5'/3' completeness; training-run error rates; no seed option
  local O=$1 X=$2 U=$B/src/IsoSeqSim/utilities ip=$E/isoseqsim/bin/python
  read -r es ei ed <"$B/fit/rates_hifi.txt"
  awk -F'\t' 'NR==FNR{c[$1]=$2;next} match($9,/transcript_id "[^"]+"/){t=substr($9,RSTART+15,RLENGTH-16); if(t in c) print}' \
    "$X/counts.tsv" "$GTF" >"$O/expr.gtf"
  $ip "$U/py_isoseqsim_gtf2gpd.py" -i "$O/expr.gtf" -o "$O/ann.gpd"
  $ip "$U/py_isoseqsim_gpd2fa_normal.py" -a "$FA" -g "$O/ann.gpd" -o "$O/tx.fa"
  awk -F'\t' -v OFS='\t' 'NR==FNR{c[$1]=$2;next} ($2 in c){print $0,c[$2]}' "$X/counts.tsv" "$O/ann.gpd" >"$O/expr.gpd"
  $ip "$U/py_isoseqsim_simulate_reads_normal.py" -g "$O/expr.gpd" -t "$O/tx.fa" -5 "$U/5_end_completeness.PacBio-Sequel.tab" \
    -3 "$U/3_end_completeness.PacBio-Sequel.tab" -o "$O/reads.fa" -s "$es" -i "$ei" -d "$ed" -p "$T" >"$O/log" 2>&1
  rm -f "$O/tx.fa" "$O/expr.gtf"
}

stage__flux() { # <out> <expr>: Flux Simulator 1.2.1; its expression step (-x) runs, then the .pro molecule
  # columns are replaced by the shared Salmon TPM (molecules = NB_MOLECULES * TPM / 1e6) before -l -s
  local O=$1 X=$2
  cd "$O"
  cat >flux.par <<P
REF_FILE_NAME   $GTF
GEN_DIR         $B/ref/flux_genome
NB_MOLECULES    10000000
READ_NUMBER     $((2 * NSR))
READ_LENGTH     76
PAIRED_END      YES
ERR_FILE        76
FASTA           YES
UNIQUE_IDS      YES
FRAG_SUBSTRATE  RNA
FRAG_METHOD     UR
FILTERING       YES
SIZE_DISTRIBUTION N(185,90)
SEED            $SEED
P
  export FLUX_MEM=48G PATH=$E/flux/bin:$PATH
  flux-simulator -p flux.par -x >flux.log 2>&1
  awk -F'\t' -v OFS='\t' 'NR==FNR{if(FNR>1)t[$1]=$4;next} {f=($2 in t)?t[$2]/1e6:0; $5=f; $6=int(10000000*f+0.5); print}' \
    "$X/quant.sf" flux.pro >flux.pro.new && mv flux.pro.new flux.pro
  flux-simulator -p flux.par -l -s >>flux.log 2>&1
  rm -f flux.lib
}

stage__beers() { # <out> <expr>: BEERS2 v1.0 from a CAMPAREE-style sample dir built from GENCODE + Salmon TPM
  local O=$1 X=$2
  [[ -s $B/src/beers_example/baby_mouse_example/baby.config.yaml ]] || { mkdir -p "$B/src/beers_example" &&
    curl -s https://s3.amazonaws.com/itmat.data/BEERS2/examples/baby_mouse_example.tar.gz | tar -xz -C "$B/src/beers_example"; }
  $E/beers/bin/python "$HERE/simbench_beers.py" "$GTF" "$X/quant.sf" "$FA" \
    "$B/src/beers_example/baby_mouse_example/baby.config.yaml" "$O" "${BEERS_PACKETS:-40}" "${BEERS_MOLS:-50000}" "$SEED"
  cd "$O" && PATH=$E/beers/bin:$PATH beers --configfile beers.config.yaml --jobs "$T" >beers.log 2>&1
}

stage_sqsim() { # SQANTI-SIM v0.3.1 (ONT cDNA): classif -> design (novel ISM/NIC/NNC hidden from a reduced GTF,
  # expression bootstrapped from the shared cDNA counts) -> sim with its bundled NanoSim and default pre-trained
  # NA12878 cDNA model (our NanoSim 3.2.3 model pickles do not load in its newer scikit-learn)
  local O=$B/sim/cdna/sqsim S=$B/src/SQANTI-SIM X=$B/expr/cdna
  mkdir -p "$O" && cd "$O"
  export PATH=$E/sqantisim/bin:$PATH
  [[ -s gencode_index.tsv ]] || timed classif.time "python $S/sqanti-sim.py classif --gtf $GTF -o gencode -d $O -k $T >classif.log 2>&1"
  [[ $1 == classif ]] && return
  [[ -s expr3.tsv ]] || awk -F'\t' 'NR==FNR{c[$1]=$2;next} $3=="transcript" && match($9,/transcript_id "[^"]+"/){
      t=substr($9,RSTART+15,RLENGTH-16); match($9,/gene_id "[^"]+"/); g=substr($9,RSTART+9,RLENGTH-10); if(t in c) print g"\t"t"\t"c[t]}' \
      "$X/counts.tsv" "$GTF" | sed '1i gene_id\ttranscript_id\tcounts' >expr3.tsv
  [[ -s design.done ]] || rm -f design_index.tsv
  [[ -s design_index.tsv ]] || timed design.time "python $S/sqanti-sim.py design sample --gtf $GTF -i gencode_index.tsv -o design \
    -d $O --genome $FA --expr_file expr3.tsv --ont --read_type cDNA -nt \$(wc -l <expr3.tsv) --ISM 500 --NIC 1000 --NNC 1000 \
    -k $T -s $SEED >design.log 2>&1" && echo ok >design.done
  timed "$B/sim/cdna/sqsim.time" "python $S/sqanti-sim.py sim --gtf $GTF --genome $FA -i design_index.tsv --ont --read_type cDNA \
    --long_count $NLR -d $O/out -k $T -s $SEED >sim.log 2>&1"
}

stage_norm() { # normalise to R1/R2.fq.gz + truth.tsv (shuffled), then k-mer self-check
  plat "$1"
  local sim=$2 O=$B/sim/$1/$2 N=$B/norm/$1/$2 kind=long
  [[ $1 == sr ]] && kind=pe
  case $sim in
    pulsar* | pv_*) $PY "$HERE/simbench_truth.py" pulsar "$GTF" "$N" "$O" "$kind" ;;
    rsem) $PY "$HERE/simbench_truth.py" rsem "$GTF" "$N" "$B/index/rsem/gencode.transcripts.fa" "$O/rsem" ;;
    polyester) $PY "$HERE/simbench_truth.py" polyester "$GTF" "$N" "$O/sample_01_1.fasta" "$O/sample_01_2.fasta" "$B/index/txome.fa" ;;
    art) $PY "$HERE/simbench_truth.py" art "$GTF" "$N" "$O/art" ;;
    nanosim) $PY "$HERE/simbench_truth.py" nanosim "$GTF" "$N" "$O/ns_aligned_reads.fastq" ;;
    pbsim) if [[ $1 == hifi ]]; then
        $PY "$HERE/simbench_truth.py" pbsim "$GTF" "$N" "$O/pb.ccs.fastq.gz" "$O"/pb*.maf.gz
      else
        $PY "$HERE/simbench_truth.py" pbsim "$GTF" "$N" "$O/pb.fq.gz" "$O/pb.maf.gz"
      fi ;;
    sqsim) $PY "$HERE/simbench_truth.py" nanosim "$GTF" "$N" "$(ls "$O"/out/ONT_simulated*aligned_reads.fastq | grep -v unaligned | head -n 1)" ;;
    isoseqsim) $PY "$HERE/simbench_truth.py" isoseqsim "$GTF" "$N" "$O/reads.fa" ;;
    flux) $PY "$HERE/simbench_truth.py" flux "$GTF" "$N" "$O/flux.fastq" "$O/flux.bed" ;;
    beers) # one FASTQ pair and SAM per lane: concatenate in the same lane order
      local L
      L=$(ls "$O"/results/S1_L*_R1.fastq | sed 's/_R1.fastq//' | sort -V)
      for x in $L; do cat "${x}_R1.fastq"; done >"$O/R1.fastq"
      for x in $L; do cat "${x}_R2.fastq"; done >"$O/R2.fastq"
      for x in $L; do grep -v '^@' "$x.sam"; done >"$O/truth.sam"
      $PY "$HERE/simbench_truth.py" beers "$GTF" "$N" "$O/truth.sam" "$O/R1.fastq" "$O/R2.fastq"
      rm -f "$O/R1.fastq" "$O/R2.fastq" "$O/truth.sam" ;;
    *) echo "unknown sim $sim" >&2; exit 2 ;;
  esac
  $PY "$HERE/simbench_truth.py" check "$N" "$FA" 500 | tee "$N/check.txt"
}

align_cmd() {
  local p=$1 a=$2 N=$3 O=$4
  case $p:$a in
    sr:pulsar) echo "$B/bin/pulsar align --preset sr --fasta $FA --gtf $GTF --index $B/index/pulsar.pidx \
      --fq1 $N/R1.fq.gz --fq2 $N/R2.fq.gz --threads $T -o $O.bam" ;;
    sr:star) echo "star_align $N/R1.fq.gz $N/R2.fq.gz $O" ;;
    sr:hisat2) echo "hisat2 -p $T -x $CB/hisat2/grch38 -1 $N/R1.fq.gz -2 $N/R2.fq.gz --new-summary \
      --summary-file $O.summary 2>/dev/null | $ST view -@2 -b -o $O.bam" ;;
    sr:minimap2) echo "minimap2 -ax splice:sr --junc-bed $JBED -t $T $CB/mm2_k15.mmi $N/R1.fq.gz $N/R2.fq.gz 2>/dev/null \
      | $ST view -@2 -b -o $O.bam" ;;
    *:pulsar) echo "$B/bin/pulsar align --preset $MODE --fasta $FA --gtf $GTF --index $B/index/pulsar.pidx \
      --long $N/R1.fq.gz --threads $T -o $O.sam && $ST view -@2 -b -o $O.bam $O.sam && rm $O.sam" ;;
    *:minimap2) echo "minimap2 $MM --junc-bed $JBED -t $T $MMI $N/R1.fq.gz 2>/dev/null | $ST view -@2 -b -o $O.bam" ;;
    *) echo "false # no aligner $a for $p" ;;
  esac
}

stage_align() {
  plat "$1"
  local N=$B/norm/$1/$2 O=$B/aln/$1/$2/$3
  mkdir -p "$(dirname "$O")"
  log "align $1 $2 $3"
  export -f star_align
  export T CB
  timed "$O.time" "$(align_cmd "$1" "$3" "$N" "$O")"
}

stage_score() {
  local N=$B/norm/$1/$2 O=$B/aln/$1/$2/$3
  mkdir -p "$B/scores/$1/$2"
  $ST view -F 0x904 "$O.bam" | $PY "$HERE/simbench_score.py" "$N/truth.tsv" >"$B/scores/$1/$2/$3.json"
}

stage_realism() { # realism of <sim> (its reads aligned like the real runs) vs every test run and the train run
  plat "$1"
  local sim=$2 R=$B/realism/$1 aln=minimap2
  [[ $1 == sr ]] && aln=star
  mkdir -p "$R/dirs/$sim"
  local bam=$B/aln/$1/$sim/$aln.bam
  [[ $sim == real_* ]] && bam=$B/real/${sim#real_}.bam
  ln -sf "$bam" "$R/dirs/$sim/truth.bam" && ln -sf "$FA" "$R/dirs/$sim/reference.fa"
  for ref in $TESTS; do
    [[ $sim == "real_$ref" ]] && continue
    $B/bin/pulsar-sim realism --mode "$MODE" --real-bam "$B/real/$ref.bam" --fasta "$FA" --sim-dir "$R/dirs/$sim" \
      --out-json "$R/${sim}_vs_$ref.json" --out-md /dev/null >/dev/null
  done
  # extract stops after 200k reads, so samtools gets SIGPIPE: judge by the output, not the pipe status
  [[ -s $R/$sim.metrics.json ]] || { $ST view -F 0x904 "$bam" 2>/dev/null | $PY "$HERE/simbench_metrics.py" extract "$GTF" >"$R/$sim.metrics.json" || true; }
  [[ -s $R/$sim.metrics.json ]]
}

stage_features() { # small runs that check which ground-truth features each tool really emits
  local F=$B/feat H9R=$SCR/fit_platforms/h4 ps=$B/bin/pulsar-sim VCF=$HOME/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz
  mkdir -p "$F" && cd "$F"
  # pulsar-sim: the 10 H9 event kinds + HG002 VCF (ASE / phasing truth), and a 4-sample cohort with DE + outliers
  if [[ ! -s pulsar/sr/truth_events.tsv ]]; then
    mkdir -p pulsar && $PY "$HERE/h9_event_matrix.py" pick "$H9R/ref.gtf" pulsar >/dev/null
    $ps simulate --mode sr --reads 100000 --fasta "$H9R/ref.fa" --gtf "$H9R/ref.gtf" --vcf "$VCF" --events pulsar/events.toml \
      --expression-tsv pulsar/expression.tsv --threads "$T" --seed $SEED --no-sam --out-dir pulsar/sr >/dev/null
    $ps simulate --mode hifi --reads 20000 --fasta "$H9R/ref.fa" --gtf "$H9R/ref.gtf" --vcf "$VCF" --events pulsar/events.toml \
      --expression-tsv pulsar/expression.tsv --threads "$T" --seed $SEED --no-sam --out-dir pulsar/hifi >/dev/null
    printf 'depth = 20000.0\nde_fraction = 0.05\nexpression_outlier_freq = 0.01\nsplicing_outlier_freq = 0.01\n' >pulsar/cohort.toml
    $ps cohort --samples 4 --cases 2 --design pulsar/cohort.toml --fasta "$H9R/ref.fa" --gtf "$H9R/ref.gtf" \
      --threads "$T" --seed $SEED --out-dir pulsar/cohort >/dev/null
  fi
  ls pulsar/sr pulsar/cohort/cohort >pulsar/files.txt
  # Polyester: 2 groups x 2 replicates with fold changes (its DE truth: sim_tx_info.txt)
  if [[ ! -s polyester/sim_tx_info.txt ]]; then
    mkdir -p polyester && head -n 200 "$B/expr/sr/counts.tsv" | cut -f1 >polyester/ids.txt
    $E/polyester/bin/Rscript -e 'suppressMessages({library(polyester);library(Biostrings)});
      ids<-readLines("polyester/ids.txt"); fa<-readDNAStringSet("'"$B"'/index/txome.fa"); names(fa)<-sub(" .*","",names(fa));
      writeXStringSet(fa[ids],"polyester/tx.fa"); fc<-matrix(1,length(ids),2); fc[1:20,1]<-4; fc[21:40,2]<-4;
      simulate_experiment("polyester/tx.fa",reads_per_transcript=rep(50,length(ids)),num_reps=c(2,2),fold_changes=fc,outdir="polyester",seed=42)' \
      >polyester/log 2>&1
  fi
  ls polyester >polyester_files.txt
  # IsoSeqSim modes with truth in the read names / gpd: fusion, apa, ats, ase (chr22 genes of the H9 reference)
  local U=$B/src/IsoSeqSim ip=$E/isoseqsim/bin/python
  export PATH=$E/isoseqsim/bin:$PATH # its utilities run via /usr/bin/env python
  rm -rf isoseqsim
  mkdir -p isoseqsim && awk -F'\t' '$1=="chr22" && n++ < 3000' "$H9R/ref.gtf" >isoseqsim/ann.gtf
  $ST faidx "$H9R/ref.fa" chr22 >isoseqsim/chr22.fa 2>/dev/null || true
  for m in fusion apa ats; do
    [[ -s isoseqsim/$m.fa ]] || $ip "$U/bin/isoseqsim" -m $m -g isoseqsim/chr22.fa -a isoseqsim/ann.gtf \
      --c5 "$U/utilities/5_end_completeness.PacBio-Sequel.tab" --c3 "$U/utilities/3_end_completeness.PacBio-Sequel.tab" \
      -o isoseqsim/$m.fa -t isoseqsim/$m.gpd --tempdir isoseqsim/tmp_$m --fc 5 --cpu 2 >isoseqsim/$m.log 2>&1 || true
  done
  for m in fusion apa ats; do echo "$m reads $(grep -c '>' isoseqsim/$m.fa 2>/dev/null) truth_rows $(wc -l <isoseqsim/$m.gpd 2>/dev/null)"; done >isoseqsim/summary.txt
  rm -f isoseqsim/chr22.fa
}

# ---- submission: sim -> norm -> align (x aligners) -> score; realism after the realism aligner ---------------
sb() { # sb <name> <cpus> <mem> <time> <dep|-> <stage args...>; prints job id
  local name=$1 c=$2 m=$3 t=$4 dep=$5 d=()
  shift 5
  [[ $dep == - ]] || d=(--dependency="afterok:$dep")
  sbatch --parsable -J "sb_$name" -p "$([[ $t > 04:00:00 ]] && echo medium || echo short)" --exclude=hpc-cpu-43 \
    -c "$c" --mem "$m" -t "$t" "${d[@]}" -o "$B/logs/%x.%j.log" --chdir "$B" --export=ALL,SB_SCRIPTS="$HERE" \
    "$HERE/simbench.sh" "$@"
}

stage_submit() { # submit <plat> <sim> [sim_dep|-] [skip_sim]: whole chain for one simulator
  local p=$1 sim=$2 dep=${3:--} j n a sc=() ra=minimap2 alns="pulsar minimap2"
  [[ $p == sr ]] && ra=star alns="pulsar star hisat2 minimap2"
  [[ -n ${SB_ALNS:-} ]] && alns=$SB_ALNS
  mkdir -p "$B/logs"
  if [[ ${4:-} == skip_sim ]]; then j=$dep; else j=$(sb "sim_${p}_$sim" 16 96G 12:00:00 "$dep" sim "$p" "$sim"); fi
  n=$(sb "norm_${p}_$sim" 2 48G 03:00:00 "$j" norm "$p" "$sim")
  for a in $alns; do
    local mem=48G && [[ $a == star || $a == pulsar ]] && mem=64G
    local ja
    ja=$(sb "aln_${p}_${sim}_$a" 16 "$mem" 06:00:00 "$n" align "$p" "$sim" "$a")
    sc+=("$(sb "sc_${p}_${sim}_$a" 2 32G 02:00:00 "$ja" score "$p" "$sim" "$a")")
    [[ $a == "$ra" ]] && sc+=("$(sb "re_${p}_$sim" 2 32G 03:00:00 "$ja" realism "$p" "$sim")")
  done
  echo "$p $sim: sim $j norm $n score/realism ${sc[*]}"
}

stage_novel() { # <plat> <sim>: realign with the SQANTI-SIM reduced GTF (hidden ISM/NIC/NNC transcripts) and score
  # recall of junctions absent from it. PULSAR gets an index built on the reduced GTF, minimap2 its junction BED.
  plat "$1"
  local R=$B/sim/cdna/sqsim/design_modified.gtf I=$B/index N=$B/norm/$1/$2 O=$B/aln_novel/$1/$2
  mkdir -p "$O" "$B/scores_novel/$1/$2"
  [[ -s $I/reduced.gtf ]] || awk -F'\t' 'NR==FNR{c[$1];next} /^#/||($1 in c)' "$FA.fai" "$R" >"$I/reduced.gtf"
  [[ -s $I/pulsar_reduced.pidx ]] || $B/bin/pulsar index --fasta "$FA" --gtf "$I/reduced.gtf" --threads "$T" -o "$I/pulsar_reduced.pidx" >/dev/null
  [[ -s $I/reduced.junc.bed ]] || paftools.js gff2bed "$I/reduced.gtf" >"$I/reduced.junc.bed"
  [[ -s $O/pulsar.bam ]] || { $B/bin/pulsar align --preset "$MODE" --fasta "$FA" --gtf "$I/reduced.gtf" --index "$I/pulsar_reduced.pidx" \
    --long "$N/R1.fq.gz" --threads "$T" -o "$O/pulsar.sam" && $ST view -b -o "$O/pulsar.bam" "$O/pulsar.sam" && rm "$O/pulsar.sam"; }
  [[ -s $O/minimap2.bam ]] || minimap2 $MM --junc-bed "$I/reduced.junc.bed" -t "$T" "$MMI" "$N/R1.fq.gz" 2>/dev/null | $ST view -b -o "$O/minimap2.bam"
  for a in pulsar minimap2; do
    $ST view -F 0x904 "$O/$a.bam" | $PY "$HERE/simbench_score.py" "$N/truth.tsv" "$I/reduced.gtf" >"$B/scores_novel/$1/$2/$a.json"
  done
}

stage_novel_sr() { # <sim> <aligner>: short-read hidden-junction test. Every aligner gets ONLY the SQANTI-SIM
  # reduced GTF (500 ISM / 1,000 NIC / 1,000 NNC transcripts hidden): PULSAR an index built on it, STAR a
  # 2-pass genome with it as sjdb, HISAT2 a plain genome index plus its splice sites at run time.
  local sim=$1 a=$2 I=$B/index N=$B/norm/sr/$1 O=$B/aln_novel/sr/$1
  mkdir -p "$O" "$B/scores_novel/sr/$sim"
  case $a in
    pulsar) timed "$O/$a.time" "$B/bin/pulsar align --preset sr --fasta $FA --gtf $I/reduced.gtf --index $I/pulsar_reduced.pidx \
      --fq1 $N/R1.fq.gz --fq2 $N/R2.fq.gz --threads $T -o $O/pulsar.bam" ;;
    star) rm -rf "$O/star.startmp"
      timed "$O/$a.time" "STAR --runThreadN $T --genomeDir $I/star_reduced --readFilesIn $N/R1.fq.gz $N/R2.fq.gz --readFilesCommand zcat \
        --twopassMode Basic --outSAMtype BAM Unsorted --outSAMunmapped Within --outSAMattributes NH HI AS nM NM MD \
        --outTmpDir $O/star.startmp --outFileNamePrefix $O/star. >/dev/null && mv $O/star.Aligned.out.bam $O/star.bam"
      rm -rf "$O/star.startmp" "$O/star._STARgenome" "$O/star._STARpass1" ;;
    hisat2) timed "$O/$a.time" "hisat2 -p $T -x $I/hisat2_plain/grch38 --known-splicesite-infile $I/reduced.ss -1 $N/R1.fq.gz \
      -2 $N/R2.fq.gz 2>/dev/null | $ST view -@2 -b -o $O/hisat2.bam" ;;
  esac
  $ST view -F 0x904 "$O/$a.bam" | $PY "$HERE/simbench_score.py" "$N/truth.tsv" "$I/reduced.gtf" >"$B/scores_novel/sr/$sim/$a.json"
}

stage_table() {
  $PY "$HERE/simbench_table.py" "$B"
}

stage=${1:?usage: simbench.sh <stage> [args]}
shift
"stage_$stage" "$@"
