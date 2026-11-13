#!/usr/bin/env bash
#SBATCH --job-name=h14_1kgp
#SBATCH --partition=short
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=4:00:00
#SBATCH --output=%x.%A_%a.log
# H14: download one 1000G 30x NYGC phased-panel chromosome (array index = chromosome 1-22), check the
# EBI MD5 manifest, record SHA-256 + bytes (data_manifest.toml), and extract rare (INFO/AF < 0.001)
# SNVs/indels inside gene bodies (+-1 kb) with their carriers among the cohort individuals.
#
#   sbatch --array=1-22 h14_fetch_1kgp.sh <out_dir> <individuals.txt> <genes_merged.bed>
set -euo pipefail
OUT=${1:?out dir} INDS=${2:?individuals list} BED=${3:?gene bed}
BC=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/bcftools/bin/bcftools
B=http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV
c=chr${SLURM_ARRAY_TASK_ID:?array index}
f=1kGP_high_coverage_Illumina.$c.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
mkdir -p "$OUT" && cd "$OUT"
[[ -s 20220804_manifest.txt ]] || curl -fsS -o 20220804_manifest.txt "$B/20220804_manifest.txt"
for x in "$f" "$f.tbi"; do
  want=$(awk -v n="$x" '$1 == n {print $2}' 20220804_manifest.txt)
  [[ -s $x ]] && [[ $(md5sum <"$x" | cut -d' ' -f1) == "$want" ]] && continue
  curl -fsS --retry 5 -o "$x" "$B/$x"
  [[ $(md5sum <"$x" | cut -d' ' -f1) == "$want" ]] || { echo "md5 mismatch: $x" >&2; exit 3; }
done
printf '%s\t%s\t%s\n' "$f" "$(sha256sum <"$f" | cut -d' ' -f1)" "$(stat -c %s "$f")" >"$c.sha256.tsv"
awk -v c="$c" '$1 == c' "$BED" >"$c.bed"
"$BC" view -R "$c.bed" -S "$INDS" --force-samples -v snps,indels -i 'INFO/AF<0.001' "$f" 2>/dev/null |
  "$BC" query -i 'GT="alt"' -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/AF\t[%SAMPLE,]\n' >"rare.$c.tsv.tmp"
mv "rare.$c.tsv.tmp" "rare.$c.tsv"
echo "done $c $(wc -l <"rare.$c.tsv") rare sites"
