#!/bin/bash
#SBATCH --job-name=reference
#SBATCH --partition=orion
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
# Step 2: reference files in <results>. ChromBPNet's inputs name the chromosomes chr1-chr29 (genome.prefix):
# ChromBPNet reads BED and sizes files with pandas, which turns "1" into the integer 1, and then its fold
# filtering fails and pyfaidx would look sequences up by record index. Scores go back to salmo-snp as 1-29.
#   genome/chrom.sizes                  chr1-chr29 (ChromBPNet uses every chromosome in this file)
#   genome/<fasta_plain> (+ .fai)       chromosomes 1-29 of the Ensembl FASTA, renamed, uncompressed (the image's
#                                       pyfaidx can't read bgzip)
#   genome/AtlanticSalmon_blacklist.bed the AQUA-FAANG blacklist from salmobase, as published (1-29), with checksum
#   genome/<blacklist_chr>              the same, renamed
# The salmo-snp release and its tables: scripts/02_salmosnp.sbatch.
# Writes <results>/genome/reference_check.txt. Submit: scripts/submit.sh scripts/02_reference.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
use_module samtools

gz=$RESULTS/$(cfg genome.fasta)
fa=$RESULTS/$(cfg genome.fasta_plain)
sizes=$RESULTS/$(cfg genome.chrom_sizes)
p=$(cfg genome.prefix)
bl=$RESULTS/$(cfg regions.blacklist)
blc=$RESULTS/$(cfg regions.blacklist_chr)
work=$SCRATCH/work/reference
mkdir -p "$work"
check=$RESULTS/genome/reference_check.txt
: > "$check"
say() { echo "$*" | tee -a "$check"; }
chroms=$(awk '$1 ~ /^([1-9]|1[0-9]|2[0-9])$/ { print $1 }' "$gz.fai" | sort -n | tr '\n' ' ')

# chromosome sizes: chr1-chr29 in numeric order
awk -v OFS='\t' -v p="$p" '$1 ~ /^([1-9]|1[0-9]|2[0-9])$/ { print p $1, $2 }' "$gz.fai" | sort -k1.4,1n > "$sizes"
say "chrom.sizes: $(wc -l < "$sizes") chromosomes ($(cut -f1 "$sizes" | head -n 3 | paste -sd,)...), $(awk '{ s += $2 } END { print s }' "$sizes") bp"

# plain FASTA of chromosomes 1-29, renamed
if [ ! -s "$fa.fai" ]; then
  samtools faidx "$gz" $chroms | sed "s/^>/>$p/" > "$fa.part"
  mv "$fa.part" "$fa"
  samtools faidx "$fa"
fi
if cmp -s <(cut -f1,2 "$fa.fai" | sort) <(sort "$sizes"); then say "plain FASTA: chr1-chr29, same lengths as chrom.sizes"
else say "plain FASTA: FAIL, its .fai differs from chrom.sizes"; exit 1; fi
sq_m5() {  # name <tab> M5 of each @SQ line of a sequence dictionary
  awk -F'\t' '/^@SQ/ { for (i = 2; i <= NF; i++) { if ($i ~ /^SN:/) sn = substr($i, 4); if ($i ~ /^M5:/) m5 = substr($i, 4) }
                        print sn "\t" m5 }'
}
dict_fa=$(samtools dict "$fa" | sq_m5 | sort | md5sum | cut -c1-12)
dict_gz=$(sq_m5 < "$RESULTS/genome/ensembl.dict" | awk -F'\t' -v OFS='\t' -v p="$p" '$1 ~ /^([1-9]|1[0-9]|2[0-9])$/ { print p $1, $2 }' \
          | sort | md5sum | cut -c1-12)
if [ "$dict_fa" = "$dict_gz" ]; then say "plain FASTA: same upper-case MD5 per chromosome as the Ensembl FASTA"
else say "plain FASTA: FAIL, sequence MD5s differ from the Ensembl FASTA"; exit 1; fi
rm -f "$RESULTS/genome/Salmo_salar.Ssal_v3.1.dna_sm.toplevel.fa" "$RESULTS/genome/Salmo_salar.Ssal_v3.1.dna_sm.toplevel.fa.fai"

# blacklist
curl -sS --fail --retry 3 -o "$bl" "$(cfg regions.blacklist_url)"
say "blacklist: $(wc -l < "$bl") regions, $(awk '{ s += $3 - $2 } END { print s }' "$bl") bp, md5 $(md5sum < "$bl" | cut -d' ' -f1)"
awk -F'\t' -v OFS='\t' -v p="$p" '{ $1 = p $1; print }' "$bl" > "$blc"
say "blacklist chromosomes not in chrom.sizes: $(cut -f1 "$blc" | sort -u | grep -v -x -F -f <(cut -f1 "$sizes") | paste -sd, || true)"

echo "done"
