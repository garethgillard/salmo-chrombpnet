#!/bin/bash
#SBATCH --job-name=ai_mappability
#SBATCH --partition=orion
#SBATCH --cpus-per-task=32
#SBATCH --mem=48G
# Step 4, allelic imbalance: the in-silico allele mapping check (scripts/ai_insilico.py; G, 2026-11-24) on every het
# site with at least min_reads reads of its two alleles in at least one fish (scripts/04_ai_counts.sbatch), and the
# variant-scorer input for the sites that pass.
#   - Reads: read_length bp, one per offset of the SNP in the read, with each allele, cut from the genome of the BWA
#     index (the same sequences as the nf-core FASTA); mapped single-end with bwa mem -M (module bwa, the version
#     nf-core used); "mapped back" = primary, same chromosome, same start, mapping quality >= mapq.
#   - Output in <results>/<ai dir>/<tissue>/: mappability.tsv (every site: reads made and mapped back per allele, keep)
#     and variants.tsv (kept sites, no header, chrombpnet schema with the chr prefix, variant_id
#     <chrom>_<pos>_<ref>_<alt>).
# Submit: scripts/submit.sh [--dependency=afterok:<counts array>] scripts/04_ai_mappability.sbatch <tissue>
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
tissue=${1:?usage: 04_ai_mappability.sbatch <tissue>}
dir=$RESULTS/$(cfg allelic_imbalance.dir)/$tissue
work=$SCRATCH/work/ai/$tissue/mappability
mkdir -p "$work"
len=$(cfg allelic_imbalance.read_length)
idx=$(cfg allelic_imbalance.bwa_index)
use_module samtools        # the bwa module (GCC 10.2.0) is loaded after faidx: it swaps out samtools' toolchain
echo "in-silico check for $tissue on $(hostname), $(date '+%F %T')"

# sites with enough reads in at least one fish
awk -F'\t' -v m="$(cfg allelic_imbalance.min_reads)" 'FNR > 1 && $7 + $8 >= m && $10 != "0" { print $1 "\t" $2 "\t" $3 "\t" $4 }' \
  "$dir"/counts/*.tsv | sort -u -k1,1V -k2,2n > "$work/sites.tsv"
echo "sites with >= $(cfg allelic_imbalance.min_reads) reads in at least one fish: $(wc -l < "$work/sites.tsv")"
awk -F'\t' -v L="$len" '{ s = $2 - L + 1; if (s < 1) s = 1; print $1 ":" s "-" ($2 + L - 1) }' "$work/sites.tsv" > "$work/regions.txt"
samtools faidx "$idx" -r "$work/regions.txt" > "$work/windows.fa"
use_module bwa

python3 "$REPO/scripts/ai_insilico.py" reads "$work/sites.tsv" "$work/windows.fa" "$len" 2> "$work/reads.err" |
  bwa mem -M -t "${SLURM_CPUS_PER_TASK:-32}" "$idx" /dev/stdin 2> "$work/bwa.log" |
  python3 "$REPO/scripts/ai_insilico.py" check "$len" "$(cfg allelic_imbalance.mapq)" > "$dir/mappability.tsv.part"
mv "$dir/mappability.tsv.part" "$dir/mappability.tsv"
head -n 5 "$work/reads.err"                      # sites whose FASTA base differs from the VCF's ref (expected: none)
awk -F'\t' 'NR > 1 { n++; k += $7; if ($5 < $3 || $6 < $4) lost++ }
  END { printf "sites checked %d, kept %d (%.1f%%); sites where some reads do not map back %d\n", n, k, 100 * k / n, lost }' \
  "$dir/mappability.tsv"

# variant-scorer input: the kept sites
awk -F'\t' -v OFS='\t' -v p="$(cfg genome.prefix)" 'NR == FNR { if (FNR > 1 && $7 == 1) keep[$1 ":" $2] = 1; next }
  ($1 ":" $2) in keep { print p $1, $2, $3, $4, $1 "_" $2 "_" $3 "_" $4 }' "$dir/mappability.tsv" "$work/sites.tsv" \
  > "$dir/variants.tsv"                         # no header: variant-scorer reads none
echo "variants to score: $(wc -l < "$dir/variants.tsv")"
echo "done $(date '+%F %T')"
