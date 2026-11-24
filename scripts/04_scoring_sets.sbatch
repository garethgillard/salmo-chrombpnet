#!/bin/bash
#SBATCH --job-name=scoring_sets
#SBATCH --partition=orion
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
# Step 4, for question 4 (which variants to score): how many of the public sites (<results>/variants/public_af.parquet,
# the 7,572,808 sites of salmo-snp's release, step 2b) lie in or near accessible chromatin, i.e. within 0, 500 and
# 1,000 bp of a training peak (the MACS2 peak interval, columns 1-3 of samples.tsv peaks) of any of the 27
# conditions. With the measured scoring speed this gives the GPU-hours of each candidate set.
# Output: reports/step4_scoring_sets.tsv (set, sites, share of all public sites).
# Submit: scripts/submit.sh scripts/04_scoring_sets.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
work=$SCRATCH/work/scoring_sets
mkdir -p "$work"
duckdb=$RESULTS/$(cfg tools.duckdb)
p=$(cfg genome.prefix)
"$duckdb" -c "COPY (SELECT '$p' || chrom, \"end\" - 1, \"end\" FROM '$RESULTS/variants/public_af.parquet'
                    ORDER BY '$p' || chrom, \"end\") TO '$work/sites.bed' (HEADER false, DELIMITER '\t')"
all=$(wc -l < "$work/sites.bed")
awk -F'\t' 'NR > 1 { print $17 }' "$REPO/samples.tsv" | xargs cat | cut -f1-3 > "$work/peaks.bed"
out=$REPO/reports/step4_scoring_sets.tsv
printf 'set\tsites\tshare_of_public_sites\n' > "$out"
printf 'all public sites\t%s\t1\n' "$all" >> "$out"
for flank in 0 500 1000; do
  n=$(in_image bash -c 'set -euo pipefail
        bedtools slop -i "$1" -g "$2" -b "$3" | sort -k1,1 -k2,2n | bedtools merge > "$4/near_$3.bed"
        sort -k1,1 -k2,2n "$5" | bedtools intersect -u -sorted -a stdin -b "$4/near_$3.bed" | wc -l' \
        _ "$work/peaks.bed" "$RESULTS/$(cfg genome.chrom_sizes)" "$flank" "$work" "$work/sites.bed")
  awk -v f="$flank" -v n="$n" -v a="$all" 'BEGIN { printf "within %d bp of a peak of any condition\t%d\t%.4f\n", f, n, n / a }' >> "$out"
done
column -t -s $'\t' "$out"
