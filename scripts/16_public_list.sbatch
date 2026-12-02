#!/bin/bash
#SBATCH --job-name=public_list
#SBATCH --partition=orion
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
# Public SNP effects for salmo-snp (G, 2026-12-02: "Yes start the public SNP scoring"; salmo-snp's brief, its
# docs/CHROMBPNET.md "Every model in the portal, and precomputed effects for every public SNP"): the SNP lists.
# - Every single-base SNP of the salmo-snp release (config.yaml public.release, read from the Orion copy of salmobase
#   after checking its SHA256SUMS): the distinct chrom, end (the 1-based position), ref, alt of public_af.parquet and
#   synchrosmolt_af.parquet, the alleles exactly as there; then the SNP rows of catalog/known_loci.tsv not among them.
# - Each SNP against each model's training peaks (release/<version>/<model>/training_peaks.narrowPeak.gz, models in
#   models.tsv order): inside a narrowPeak interval, and within public.summit_flank bp of a summit.
# Output in <results>/<public.dir>/<release.version>/lists/:
#   snps.tsv.gz          chrom pos ref alt source peak_models summit_models, in genome order; *_models are bit masks
#                        over the models in models.tsv order (bit 0 the first), so each model's own SNPs can be taken
#   all.variants.tsv     every SNP in variant-scorer's list format (chr<chrom>, pos, ref, alt, id <chrom>_<pos>_<ref>_<alt>)
#   inpeak.variants.tsv  the SNPs in at least one model's narrowPeak interval, the same format, genome order
#   inpeak.chunk_<c>.tsv that list in pieces of public.chunk SNPs (c from 1), one scoring task each
#   pilot.variants.tsv   every n-th SNP of the in-peak list, public.pilot of them, for the timing pilot
#   counts.tsv           per model: its peaks, and the SNPs in its narrowPeak intervals and within its summit flank
#   check.txt            what was read (sha256), the counts, the alleles that are not A, C, G or T
# Submit: scripts/submit.sh scripts/16_public_list.sbatch  (CPU; no time limit until its run time is known)
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
rel=$(cfg release.salmobase_share)/$(cfg public.release_dir)/$(cfg public.release)
out=$RESULTS/$(cfg public.dir)/$(cfg release.version)/lists
duckdb=$RESULTS/$(cfg tools.duckdb)
flank=$(cfg public.summit_flank)
work=$(mktemp -d "$TMPDIR/public_list.XXXXXX")
trap 'rm -rf "$work"' EXIT
mkdir -p "$out"
check=$out/check.txt
: > "$check"
say() { echo "$*" | tee -a "$check"; }
say "$(date '+%F %T') public SNP lists from salmo-snp release $(cfg public.release) ($rel) on $(hostname)"

# the release files, checked against its SHA256SUMS
files=(public_af.parquet synchrosmolt_af.parquet catalog/known_loci.tsv)
(cd "$rel" && for f in "${files[@]}"; do grep -E "^[0-9a-f]{64}  (\./)?$f\$" SHA256SUMS || { echo "no $f in SHA256SUMS" >&2; exit 1; }; done |
  sha256sum -c --quiet) || { say "FAIL: release files differ from its SHA256SUMS"; exit 1; }
for f in "${files[@]}"; do say "read $f: sha256 $(sha256sum < "$rel/$f" | cut -c1-16)..., matches the release's SHA256SUMS"; done

# known_loci's SNP rows (no type, one-base alleles); column 18 is type
awk -F'\t' -v OFS='\t' 'NR == 1 && $18 != "type" { print "known_loci.tsv: column 18 is not type" > "/dev/stderr"; exit 1 }
  NR > 1 && $18 == "" && length($4) == 1 && length($5) == 1 { print $1, $2, $4, $5 }' "$rel/catalog/known_loci.tsv" \
  > "$work/known.tsv"

# the SNPs, genome order, as BED (chr<chrom>, pos - 1, pos, id, source)
"$duckdb" -c "
COPY (
  WITH af AS (
    SELECT chrom, \"end\" AS pos, ref, alt, 'public' AS src FROM read_parquet('$rel/public_af.parquet')
    UNION ALL
    SELECT chrom, \"end\" AS pos, ref, alt, 'synchrosmolt' AS src FROM read_parquet('$rel/synchrosmolt_af.parquet')),
  s AS (
    SELECT chrom, pos, ref, alt, string_agg(DISTINCT src, ',' ORDER BY src) AS source
    FROM af WHERE length(ref) = 1 AND length(alt) = 1 GROUP BY chrom, pos, ref, alt),
  k AS (
    SELECT CAST(column0 AS VARCHAR) AS chrom, CAST(column1 AS BIGINT) AS pos, column2 AS ref, column3 AS alt,
           'known_loci' AS source
    FROM read_csv('$work/known.tsv', delim = '\t', header = false, all_varchar = true)),
  u AS (
    SELECT * FROM s
    UNION ALL
    SELECT * FROM k WHERE NOT EXISTS (SELECT 1 FROM s WHERE s.chrom = k.chrom AND s.pos = k.pos AND s.ref = k.ref AND s.alt = k.alt))
  SELECT 'chr' || chrom, pos - 1, pos, chrom || '_' || pos || '_' || ref || '_' || alt, source
  FROM u ORDER BY CAST(chrom AS INTEGER), pos, ref, alt
) TO '$work/snps.bed' (FORMAT CSV, DELIMITER '\t', HEADER false)"
n_all=$(wc -l < "$work/snps.bed")
say "SNPs: $n_all ($(cut -f5 "$work/snps.bed" | sort | uniq -c | awk '{printf "%s%s %s", (NR > 1 ? ", " : ""), $1, $2}'))"
say "alleles other than A, C, G, T: $(awk -F'\t' '{ split($4, a, "_"); if (a[3] !~ /^[ACGT]$/ || a[4] !~ /^[ACGT]$/) n++ } END { print n + 0 }' "$work/snps.bed")"
[ "$(cut -f4 "$work/snps.bed" | sort -u | wc -l)" = "$n_all" ] || { say "FAIL: duplicate SNP ids"; exit 1; }

# each model's peaks: narrowPeak intervals, and summit +- flank; one count column per model and measure
models=$(awk -F'\t' 'NR > 1 { print $1 }' "$REPO/models.tsv")
printf 'model\tpeaks\tsnps_in_interval\tsnps_near_summit\n' > "$out/counts.tsv"
cols=()
for m in $models; do
  peaks=$RESULTS/release/$(cfg release.version)/$m/training_peaks.narrowPeak.gz
  [ -s "$peaks" ] || { say "FAIL: no $peaks"; exit 1; }
  zcat "$peaks" | cut -f1-3 > "$work/$m.interval.bed"
  zcat "$peaks" | awk -F'\t' -v OFS='\t' -v f="$flank" '{ s = $2 + $10; a = s - f; if (a < 0) a = 0; print $1, a, s + f }' \
    > "$work/$m.summit.bed"
  for k in interval summit; do
    in_image bedtools intersect -a "$work/snps.bed" -b "$work/$m.$k.bed" -c | cut -f6 > "$work/$m.$k.count"
    [ "$(wc -l < "$work/$m.$k.count")" = "$n_all" ] || { say "FAIL: $m $k: wrong line count"; exit 1; }
  done
  printf '%s\t%s\t%s\t%s\n' "$m" "$(wc -l < "$work/$m.interval.bed")" \
    "$(awk '$1 > 0' "$work/$m.interval.count" | wc -l)" "$(awk '$1 > 0' "$work/$m.summit.count" | wc -l)" >> "$out/counts.tsv"
  cols+=("$work/$m.interval.count" "$work/$m.summit.count")
done
nm=$(wc -w <<< "$models")

# snps.tsv.gz with the bit masks; the lists
paste "$work/snps.bed" "${cols[@]}" | awk -F'\t' -v OFS='\t' -v nm="$nm" -v d="$work" '
  BEGIN { print "chrom", "pos", "ref", "alt", "source", "peak_models", "summit_models" > d "/snps.tsv" }
  { split($4, a, "_"); p = 0; s = 0; b = 1
    for (i = 0; i < nm; i++) { if ($(6 + 2 * i) > 0) p += b; if ($(7 + 2 * i) > 0) s += b; b *= 2 }
    print a[1], a[2], a[3], a[4], $5, p, s > d "/snps.tsv"
    v = "chr" a[1] "\t" a[2] "\t" a[3] "\t" a[4] "\t" $4
    print v > d "/all.variants.tsv"
    if (p > 0) { print v > d "/inpeak.variants.tsv"; ni++ }
    if (s > 0) ns++ }
  END { print ni + 0, ns + 0 > d "/union.txt" }'
read -r n_in n_near < "$work/union.txt"
printf 'any model\t\t%s\t%s\n' "$n_in" "$n_near" >> "$out/counts.tsv"
say "in a narrowPeak interval of at least one model: $n_in; within $flank bp of a summit: $n_near"
gzip -c "$work/snps.tsv" > "$out/snps.tsv.gz.part" && mv "$out/snps.tsv.gz.part" "$out/snps.tsv.gz"
for f in all.variants.tsv inpeak.variants.tsv; do mv "$work/$f" "$out/$f"; done

# chunks and the pilot
rm -f "$out"/inpeak.chunk_*.tsv
split -l "$(cfg public.chunk)" -d -a 3 --additional-suffix=.tsv "$out/inpeak.variants.tsv" "$work/chunk_"
c=0
for f in "$work"/chunk_*.tsv; do c=$((c + 1)); mv "$f" "$out/inpeak.chunk_$c.tsv"; done
step=$(( (n_in + $(cfg public.pilot) - 1) / $(cfg public.pilot) ))
awk -v s="$step" '(NR - 1) % s == 0' "$out/inpeak.variants.tsv" > "$out/pilot.variants.tsv"
say "in-peak chunks: $c of up to $(cfg public.chunk) SNPs; pilot: $(wc -l < "$out/pilot.variants.tsv") SNPs (every ${step}th)"
column -t -s $'\t' "$out/counts.tsv" | tee -a "$check"
(cd "$out" && sha256sum snps.tsv.gz all.variants.tsv inpeak.variants.tsv pilot.variants.tsv inpeak.chunk_*.tsv > SHA256SUMS)
say "$(date '+%F %T') done: $out"
