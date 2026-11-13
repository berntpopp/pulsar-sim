#!/usr/bin/env bash
#SBATCH --job-name=h12_validate
#SBATCH --partition=short
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=4:00:00
#SBATCH --output=%x.%j.log
# H12: fit the cohort count model to GTEx v8 (LCL, fibroblasts; fit halves), simulate counts-only cohorts
# with the fitted (new) and the H7c (old) model, and compare with the held-out halves.
#
#   sbatch --chdir=<root> h12_validate.sh <scripts dir> <pulsar-sim bin>
# <root>/data holds the data_manifest.toml GTEx files (gene_reads_*_v8_*.gct.gz, annotations).
set -euo pipefail
S=${1:?scripts dir} SIM=${2:?pulsar-sim}
PY=${H12_PY:-/data/cephfs-1/work/groups/scholl/users/$USER/miniforge/envs/annotation/bin/python3}
G=$HOME/work/PULSAR/data/raw/h9_large
A=data/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt P=data/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt
for t in lcl:cells_ebv-transformed_lymphocytes fib:cells_cultured_fibroblasts; do
  [[ -s fit_${t%%:*}/params.json ]] || "$PY" -I "$S/fit_expression.py" "data/gene_reads_2017-06-05_v8_${t#*:}.gct.gz" "$A" "$P" "$G/gencode.v46.gtf" "fit_${t%%:*}" >/dev/null
done
old='latent_factors = 3
latent_sd = 0.2
latent_decay = 1.0
latent_gene_sdlog = 0.0
batch_sd = 0.3
residuals = "t5"
dispersion_a0 = 0.05
dispersion_a1 = 1.5
dispersion_power = 1.0
dispersion_scatter_sd = 0.5
dispersion_hv_frac = 0.0'
sim() { # name tpm n depth batches extra-design
  [[ -s val/$1/cohort/truth_counts.tsv ]] && return
  mkdir -p "val/$1"
  printf 'depth = %s\nbatches = %s\nde_fraction = 0.0\nexpression_outlier_freq = 0.0\nsplicing_outlier_freq = 0.0\n%s\n' "$4" "$5" "$6" >"val/$1/design.toml"
  "$SIM" cohort --counts-only --samples "$3" --design "val/$1/design.toml" --fasta "$G/GRCh38.fa" --gtf "$G/gencode.v46.gtf" \
    --expression-tsv "$2" --seed 42 --threads 8 --out-dir "val/$1" >"val/$1/log.txt"
}
sim lcl_new fit_lcl/fit_gene_tpm.tsv 87 73000000 20 ""
sim lcl_old fit_lcl/fit_gene_tpm.tsv 87 73000000 20 "$old"
sim fib_new fit_fib/fit_gene_tpm.tsv 252 72000000 30 ""
v() { "$PY" -I "$S/validate_expression.py" "$1" "$2" >"val/$3.json"; }
v fit_lcl/holdout_counts.tsv.gz val/lcl_new/cohort/truth_counts.tsv lcl_new
v fit_lcl/holdout_counts.tsv.gz val/lcl_old/cohort/truth_counts.tsv lcl_old
v fit_lcl/holdout_counts.tsv.gz fit_lcl/fit_counts.tsv.gz lcl_real_floor
v fit_fib/holdout_counts.tsv.gz val/fib_new/cohort/truth_counts.tsv fib_new
v fit_fib/holdout_counts.tsv.gz fit_fib/fit_counts.tsv.gz fib_real_floor
echo done
