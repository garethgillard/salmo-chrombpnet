#!/bin/bash
#SBATCH --job-name=eqtl_ld_sets
#SBATCH --partition=orion
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
# Benchmark: the LD-expanded Synchrosmolt gill eQTL sets (scripts/eqtl_ld_sets.py; AGENTS.md, Evaluation, item 5b).
#   1. PLINK 1.9 reads the parents' private whole-genome genotypes in place (config.yaml benchmark.eqtl_ld_vcf, 112
#      fish) and keeps SNPs at parent MAF >= benchmark.eqtl_ld_maf. Its binary files are genotype data: they stay in
#      scratch and are deleted when the job ends (salmo-snp's terms for this file: genotypes are never kept).
#   2. r2 >= benchmark.eqtl_ld_r2 within benchmark.eqtl_ld_window_kb of each fine-mapped SNP (likely and unlikely,
#      eqtl_synchrosmolt/finemap_sets.tsv), and r2 at any value between the likely SNPs and the other fine-mapped SNPs
#      (for the controls' r2 cut, benchmark.eqtl_ld_control_r2).
#   3. The likely and control blocks, their member SNPs and the SNPs to score (eqtl_ld_sets.py; seed 1, as the
#      benchmark's).
# Needs eqtl_synchrosmolt/ (scripts/04_eqtl_sets.sbatch). Fetches the eQTL repository's offspring SNP panel
# (SNPinfo.imputed.txt) at benchmark.eqtl_commit into eqtl_synchrosmolt/source/.
# Output: <results>/<benchmark.dir>/eqtl_ld/sets/ (blocks.tsv, members.tsv, candidates.tsv, summary.tsv): an internal
# test, like the rest of the Synchrosmolt eQTL results (release.include_eqtl: false).
# Submit: scripts/submit.sh scripts/04_eqtl_ld_sets.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
bench=$RESULTS/$(cfg benchmark.dir)
fm=$bench/eqtl_synchrosmolt/finemap_sets.tsv
src=$bench/eqtl_synchrosmolt/source
out=$bench/eqtl_ld/sets
vcf=$(cfg benchmark.eqtl_ld_vcf)
win=$(cfg benchmark.eqtl_ld_window_kb)
threads=${SLURM_CPUS_PER_TASK:-1}
tmp=$SCRATCH/work/eqtl_ld.${SLURM_JOB_ID:-local}
trap 'rm -rf "$tmp"' EXIT
rm -rf "$tmp" && mkdir -p "$tmp" "$out"
[ -s "$fm" ] || { echo "missing $fm (run scripts/04_eqtl_sets.sbatch)" >&2; exit 1; }

panel=SNPinfo.imputed.txt
[ -s "$src/$panel" ] || curl -sS --fail -L --retry 3 -o "$src/$panel" \
  "https://raw.githubusercontent.com/celiand/eQTL_WGD_salmo/$(cfg benchmark.eqtl_commit)/scripts/Data/$panel"
(cd "$src" && sha256sum "$panel")

module load PLINK/1.9b_6.17-x86_64 BCFtools/1.18-GCC-12.3.0
echo "$(date '+%F %T') PLINK reads $vcf (in place); parent MAF >= $(cfg benchmark.eqtl_ld_maf)"
plink --vcf "$vcf" --double-id --allow-extra-chr --maf "$(cfg benchmark.eqtl_ld_maf)" --make-bed \
  --out "$tmp/parents" --threads "$threads" --memory 40000 > /dev/null
grep -E "variants and|pass filters|removed due to" "$tmp/parents.log" || true
awk -F'\t' 'NR > 1 && ($8 == "likely" || $8 == "unlikely") {printf "ssa%02d_%s\n", $3, $4}' "$fm" | sort -u > "$tmp/index.txt"
awk -F'\t' 'NR > 1 && $8 == "likely" {printf "ssa%02d_%s\n", $3, $4}' "$fm" | sort -u > "$tmp/likely.txt"
awk 'NR == FNR {k[$1] = 1; next} ($2 in k) {print $2}' "$tmp/index.txt" "$tmp/parents.bim" > "$tmp/kept.txt"
echo "fine-mapped SNPs (likely or unlikely): $(wc -l < "$tmp/index.txt"); among the parents at the MAF cut: $(wc -l < "$tmp/kept.txt")"

echo "$(date '+%F %T') r2 >= $(cfg benchmark.eqtl_ld_r2) within $win kb of each fine-mapped SNP"
plink --bfile "$tmp/parents" --allow-extra-chr --r2 --ld-snp-list "$tmp/kept.txt" --ld-window-kb "$win" \
  --ld-window 999999 --ld-window-r2 "$(cfg benchmark.eqtl_ld_r2)" --out "$tmp/ld" --threads "$threads" --memory 40000 > /dev/null
echo "$(date '+%F %T') r2 between the likely SNPs and the other fine-mapped SNPs"
plink --bfile "$tmp/parents" --allow-extra-chr --extract "$tmp/kept.txt" --r2 --ld-snp-list "$tmp/likely.txt" \
  --ld-window-kb "$win" --ld-window 999999 --ld-window-r2 0 --out "$tmp/ld_index" --threads "$threads" \
  --memory 40000 > /dev/null
echo "LD pairs at the cut: $(($(wc -l < "$tmp/ld.ld") - 1)); among fine-mapped SNPs: $(($(wc -l < "$tmp/ld_index.ld") - 1))"
rm -f "$tmp"/parents.bed "$tmp"/parents.fam   # the genotype files are no longer needed

bcftools query -f '%ID\t%CHROM\t%POS\t%REF\t%ALT\n' "$vcf" > "$tmp/sites.tsv"   # sites only
echo "$(date '+%F %T') blocks"
in_image python "$REPO/scripts/eqtl_ld_sets.py" "$fm" "$tmp/ld.ld" "$tmp/ld_index.ld" "$tmp/kept.txt" \
  "$tmp/sites.tsv" "$src/$panel" "$out" "$(cfg benchmark.eqtl_ld_controls)" "$(cfg benchmark.eqtl_ld_size_ratio)" \
  "$(cfg benchmark.eqtl_ld_control_r2)" 1
echo "$(date '+%F %T') done: $out"
