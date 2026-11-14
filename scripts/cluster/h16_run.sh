#!/usr/bin/env bash
#SBATCH --job-name=h16
#SBATCH --partition=short
#SBATCH --exclude=hpc-cpu-43
#SBATCH --output=%x.%A_%a.log
# H16 (experiments/HYPOTHESES.md): per-sample cohort genotypes vs real Geuvadis. Run from $SCR/geno with
# prep/ from h16_prep.py, src/ = this checkout (rsync), base/ = `git archive 4a7bca7`. One step per call:
#
#   sbatch -c 16 --mem 16G h16_run.sh build                 # pulsar-sim a9b989f (src) and 4a7bca7 (base)
#   sbatch --array=1-22 -c 2 --mem 4G h16_run.sh panel      # panel subset: 80 individuals, exons + QTL sites
#   sbatch -c 2 --mem 4G h16_run.sh panelcat
#   sbatch -c 16 --mem 64G h16_run.sh identity              # gate 1: unset keys are byte-identical
#   sbatch -p medium -t 24:00:00 -c 32 --mem 96G h16_run.sh sim G|S
#   sbatch --array=1-80 -c 16 --mem 48G -t 4:00:00 h16_run.sh real
#   sbatch --array=1-80 -c 16 --mem 48G -t 4:00:00 h16_run.sh align G|S
#   sbatch --array=1-80 -c 2 --mem 8G h16_run.sh ase real|G
set -euo pipefail
G=/data/cephfs-1/scratch/groups/scholl/users/$USER/geno
SCR=/data/cephfs-1/scratch/groups/scholl/users/$USER
BC=/data/cephfs-1/work/groups/scholl/users/$USER/miniforge/envs/bcftools/bin/bcftools
SAMTOOLS=/data/cephfs-1/work/groups/scholl/users/$USER/miniforge/envs/plasmicheck/bin/samtools
PULSAR=$SCR/deprec/target_pulsar_fix5/release/pulsar # fix/outrider-calibration d6cfcab
PIDX=$SCR/h7_cohort/grch38_gencode_v46.primary.lowmem.pidx
D=$HOME/work/PULSAR/data/raw/h9_large
SIM=$G/target_sim/release/pulsar-sim
T=${SLURM_CPUS_PER_TASK:-16}
i=${SLURM_ARRAY_TASK_ID:-0}
cd "$G"
ind() { awk -v i="$i" 'NR == i {print}' prep/eval_ids.txt; }

align_one() { # <out prefix> <PULSAR input flags...>: genes/fraser tables + sorted, indexed BAM; genes.tsv last
  local o=$1 && shift
  "$PULSAR" align --fasta "$D/GRCh38.fa" --gtf "$D/gencode.v46.gtf" --index "$PIDX" --threads "$T" --primary-only \
    --low-mem "$@" --out-counts "$o.tmp.genes.tsv" --out-fraser "$o.fraser.tsv" -o "$o.unsorted.bam" 2>"$o.log"
  "$SAMTOOLS" sort -@4 -m 1G -o "$o.bam" "$o.unsorted.bam" && "$SAMTOOLS" index "$o.bam" && rm "$o.unsorted.bam"
  mv "$o.tmp.genes.tsv" "$o.genes.tsv"
}

sim_design() { # <arm> -> design.toml for that arm (null cohort; sim-G adds the genotype keys)
  printf 'samples = 80\ndepth = 5000000\nde_fraction = 0.0\nexpression_outlier_freq = 0.0\nsplicing_outlier_freq = 0.0\n'
  if [[ $1 == G ]]; then
    printf 'genotype_vcf = "%s/prep/panel.vcf.gz"\nqtl_tsv = "%s/prep/qtl.tsv"\ngenotype_samples = [' "$G" "$G"
    paste -sd, <(sed 's/.*/"&"/' prep/eval_ids.txt) | tr -d '\n'
    printf ']\n'
  fi
}

case ${1:?step} in
  build)
    export PATH=$HOME/.cargo/bin:$PATH CARGO_BUILD_JOBS=$T
    (cd src && cargo build --release --locked -p sim-cli --target-dir "$G/target_sim")
    (cd base && cargo build --release --locked -p sim-cli --target-dir "$G/target_base") ;;
  panel)
    c=chr$i
    awk -v c="$c" '$1 == c' prep/regions.tsv >"prep/regions.$c.tsv"
    "$BC" view -R "prep/regions.$c.tsv" -S prep/eval_ids.txt -v snps,indels -c 1 \
      "$SCR/jcal/data/1kgp/1kGP_high_coverage_Illumina.$c.filtered.SNV_INDEL_SV_phased_panel.vcf.gz" |
      "$BC" annotate -x INFO -Oz -o "prep/panel.$c.vcf.gz"
    "$BC" index -t "prep/panel.$c.vcf.gz" ;;
  panelcat)
    "$BC" concat -Oz -o prep/panel.vcf.gz $(for c in $(seq 1 22); do echo "prep/panel.chr$c.vcf.gz"; done)
    "$BC" index -t prep/panel.vcf.gz
    "$BC" index -n prep/panel.vcf.gz ;;
  identity) # pulsar-sim 4a7bca7 vs a9b989f without genotype keys: every output byte-identical
    sim_design S | sed 's/samples = 80/samples = 2/; s/depth = 5000000/depth = 50000/' >id_reads.toml
    sim_design S | sed 's/samples = 80/samples = 20/' >id_counts.toml
    for b in base sim; do
      bin=$G/target_$b/release/pulsar-sim
      rm -rf "id_$b" && mkdir -p "id_$b"
      "$bin" cohort --design id_reads.toml --fasta "$D/GRCh38.fa" --gtf "$D/gencode.v46.gtf" \
        --vcf "$D/HG002_GRCh38_v4.2.1_phased.vcf.gz" --threads "$T" --seed 42 --gzip --out-dir "id_$b/reads"
      "$bin" cohort --counts-only --design id_counts.toml --fasta "$D/GRCh38.fa" --gtf "$D/gencode.v46.gtf" \
        --expression-tsv prep/tpm_fit.tsv --threads "$T" --seed 42 --out-dir "id_$b/counts"
      (cd "id_$b" && find . -type f | sort | xargs sha256sum) >"id_$b.sha256"
    done
    if cmp id_base.sha256 id_sim.sha256; then echo "IDENTICAL $(wc -l <id_sim.sha256) files"; else echo DIFFER; fi ;;
  sim)
    a=${2:?arm G|S} && mkdir -p "sim_$a"
    sim_design "$a" >"sim_$a/design.toml"
    vcf=() && [[ $a == S ]] && vcf=(--vcf "$D/HG002_GRCh38_v4.2.1_phased.vcf.gz")
    /usr/bin/time -v "$SIM" cohort --design "sim_$a/design.toml" --fasta "$D/GRCh38.fa" --gtf "$D/gencode.v46.gtf" \
      "${vcf[@]}" --expression-tsv prep/tpm_fit.tsv --read-len 75 --frag-mean 185 --frag-sd 90 \
      --strandedness unstranded --threads "$T" --seed 42 --gzip --no-sam --out-dir "sim_$a/out" 2>"sim_$a/time.log" ;;
  real) # first 6M pairs of the individual's Geuvadis run, aligned like the simulated samples
    row=$(awk -F'\t' -v n="$(ind)" '$NF == n' prep/eval.tsv)
    s=$(cut -f1 <<<"$row") && mkdir -p real && a=real/$(ind)
    [[ -s $a.genes.tsv ]] && exit 0
    for m in 1 2; do
      url=$(cut -f$((3 + m)) <<<"$row")
      (curl -fsS --retry 5 "$url" || true) | (zcat 2>/dev/null || true) | head -n 24000000 | gzip -1 >"$a.R$m.fq.gz"
    done
    [[ $(zcat "$a.R1.fq.gz" | wc -l) == 24000000 && $(zcat "$a.R2.fq.gz" | wc -l) == 24000000 ]] || { echo "short download $s" >&2; exit 3; }
    echo "$s" >"$a.run"
    align_one "$a" --pair "$a.R1.fq.gz" "$a.R2.fq.gz" && rm "$a.R1.fq.gz" "$a.R2.fq.gz" ;;
  align)
    a=${2:?arm} s=$(awk -v i="$i" 'NR == i + 1 {print $1}' "sim_$a/out/cohort/samples.tsv") && mkdir -p "aln_$a"
    o=aln_$a/$(ind)
    [[ -s $o.genes.tsv ]] && exit 0
    align_one "$o" --pair "sim_$a/out/$s/R1.fq.gz" "sim_$a/out/$s/R2.fq.gz" ;;
  ase) # allele counts at the individual's panel het SNVs (phased) in the real or sim-G BAM
    a=${2:?real|G} n=$(ind) && d=$([[ $a == real ]] && echo real || echo "aln_$a") && mkdir -p "ase_$a"
    "$BC" view -s "$n" -v snps -m2 -M2 prep/panel.vcf.gz | "$BC" view -i 'GT="het"' |
      "$BC" query -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT]\n' >"ase_$a/$n.het.tsv"
    cut -f1,2 "ase_$a/$n.het.tsv" >"ase_$a/$n.sites.tsv"
    "$BC" mpileup -f "$D/GRCh38.fa" -T "ase_$a/$n.sites.tsv" -a AD -d 100000 -A -Q 13 --skip-indels \
      "$d/$n.bam" 2>/dev/null | "$BC" query -f '%CHROM\t%POS\t%REF\t%ALT\t[%AD]\n' >"ase_$a/$n.ad.tsv" ;;
  *) echo "unknown step $1" >&2; exit 2 ;;
esac
