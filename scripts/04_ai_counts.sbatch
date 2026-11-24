#!/bin/bash
#SBATCH --job-name=ai_counts
#SBATCH --partition=orion
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
# Step 4, allelic imbalance: one fish's allele counts at its heterozygous sites, in its own ATAC BAM of one tissue.
# Array task N = line N of <results>/<ai dir>/<tissue>/fish.tsv (scripts/ai_fish.sh).
#   - Het sites (G, 2026-11-24): biallelic SNPs of the 12-fish VCF with DR2 >= min_dr2, called heterozygous in this
#     fish with GP(0/1) >= min_gp_het.
#   - Counts: samtools mpileup on the fish's nf-core mergedLibrary BAM (duplicates already removed), reads with
#     mapping quality >= mapq, bases with quality >= baseq, no BAQ, overlapping mates counted once (samtools' default
#     overlap removal), reads flagged UNMAP, SECONDARY, QCFAIL or DUP left out (scripts/ai_pileup_counts.py).
# Output: <results>/<ai dir>/<tissue>/counts/<fish>.tsv (header: chrom pos ref alt dr2 gp_het ref_reads alt_reads
# other_reads ref_base_ok); chromosomes named 1-29, as the BAMs and the VCF.
# Submit: scripts/submit.sh --array=1-12 scripts/04_ai_counts.sbatch <tissue>
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
tissue=${1:?usage: 04_ai_counts.sbatch <tissue>}
dir=$RESULTS/$(cfg allelic_imbalance.dir)/$tissue
read -r fish sample cond rep bam < <(awk -F'\t' -v i="${SLURM_ARRAY_TASK_ID:?array job}" 'NR == i' "$dir/fish.tsv") || true
[ -s "${bam:-}" ] || { echo "no BAM for task $SLURM_ARRAY_TASK_ID in $dir/fish.tsv" >&2; exit 1; }
use_module bcftools
use_module samtools
work=$SCRATCH/work/ai/$tissue
mkdir -p "$work" "$dir/counts"
sites=$work/$fish.sites.tsv
echo "$fish ($sample, $cond $rep): $bam on $(hostname), $(date '+%F %T')"

bcftools view -s "$sample" -m2 -M2 -v snps -i "INFO/DR2>=$(cfg allelic_imbalance.min_dr2)" \
  "$RESULTS/$(cfg allelic_imbalance.vcf)" -Ou |
  bcftools query -i "GT=\"het\" && FMT/GP[0:1]>=$(cfg allelic_imbalance.min_gp_het)" \
    -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/DR2\t[%GP{1}]\n' > "$sites"
echo "het sites: $(wc -l < "$sites")"

printf 'chrom\tpos\tref\talt\tdr2\tgp_het\tref_reads\talt_reads\tother_reads\tref_base_ok\n' > "$dir/counts/$fish.tsv.part"
samtools mpileup -f "$(cfg genome.nfcore_fasta)" -l <(cut -f1,2 "$sites") -q "$(cfg allelic_imbalance.mapq)" \
  -Q "$(cfg allelic_imbalance.baseq)" -B -d 0 --ff UNMAP,SECONDARY,QCFAIL,DUP "$bam" 2> "$work/$fish.mpileup.err" |
  python3 "$REPO/scripts/ai_pileup_counts.py" "$sites" >> "$dir/counts/$fish.tsv.part"
mv "$dir/counts/$fish.tsv.part" "$dir/counts/$fish.tsv"
awk -F'\t' -v m="$(cfg allelic_imbalance.min_reads)" 'NR > 1 { n++; if ($7 + $8 >= m) k++; if ($10 == "0") bad++ }
  END { printf "sites %d, with >= %d reads of the two alleles %d, FASTA base differs from VCF ref %d\n", n, m, k, bad }' \
  "$dir/counts/$fish.tsv"
echo "done $(date '+%F %T')"
